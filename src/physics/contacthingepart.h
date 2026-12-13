// license:GPLv3+
//
// A part on one horizontal axis as a moving part of the contact system, on the group step (a gate, a spinner; runs/2026-11-02-gate/notes.md). Its shape, stops, friction and switch are a HingeGroup::Part (hingegroup.h, bodypart.h): the engine moves it with the balls in one solve,
// so an island with one always goes to the group. There is no other path: no old-loop contact, no impulse, no stock.
//
// What this class adds to the group part: what the engine needs of any moving part (the probe for engagement and the overlap replay, the energy reach, the saved state), its surfaces, its own steps when no ball is near, and its Hit, switch and stop events.
// Hit: a ball starts touching the part (the contact system keeps the release gap's hysteresis) while the part is near its start angle, read at the step's start: a light part turns several degrees in the step a touch starts in.
// World frame in metres, z up.

#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

#include "physics/contactmovingpart.h"
#include "physics/hingegroup.h"

namespace HingeModel
{
   // what the engine side keeps (PartRecords: part of its state)
   struct EngineState
   {
      bool collidable = true;          // false: the balls pass; it keeps moving under gravity and its drive
      bool idle = false;
      GroupStep::RestWatch rest;       // the rest rule's watch, alone and over its last cycle in a group (RestPose)
   };

   class Engine : public ContactMovingPart, public EngineState
   {
   public:
      explicit Engine(HingeGroup::Part &part) : gp(part) { KeepState<EngineState>(this); }
      HingeGroup::Part &gp;
      RubberContact::BallSI ball;
      long failedSteps = 0, aloneSteps = 0, energySteps = 0;   // the part alone: a step not solved (the detector: rule 8), steps taken (cost), of them taken on energy alone (rule 8)
      int bookMs = 0;                  // the table's time, for the book of a cycle alone

      void SetCollidable(const bool c) { collidable = c; }
      void Wake() { idle = false; }
      // The switch's changes, the spins and the stops' touches as the part's events. The adapter calls it before the host takes the events.
      void Collect()
      {
         for (const char e : gp.swLog)
            events.push_back({ e == 2 ? Event::Spin : e == 1 ? Event::SwitchClosed : Event::SwitchOpened, -1, 0.0 });
         gp.swLog.clear();
         for (const GroupStep::BodyStopEvent &e : gp.stopEvents)
         {
            const int kind = gp.LimitKind(e.stop);
            if (kind != 0)
               events.push_back({ kind > 0 ? Event::LimitEOS : Event::LimitBOS, -1, e.speed * 180.0 / GroupStep::kPi });
         }
         gp.stopEvents.clear();
      }

      // ---- the moving-part interface (contactmovingpart.h) ----
      void SetBall(const RubberContact::BallSI &b) override { ball = b; }
      void SetGravity(const V3 &g) override
      {
         if ((g - gp.g).Length() > 1e-6)
            idle = false;   // (a nudge wakes it)
         gp.g = g;
      }
      V3 Origin() const override { return gp.A; }
      double Reach() const override { return gp.reach; }
      // From its angle to the farther of its stops (a driven stop counted at the far end of its move), as a chord at its reach; a side with no stop: any angle
      double MotionRange() const override
      {
         double lo = INFINITY, hi = -INFINITY;
         for (const GroupStep::BodyStop &s : gp.stops)
            if (s.enabled)
            {
               if (s.side > 0)
                  hi = std::max(hi, s.rate != 0.0 ? std::max(s.at, s.target) : s.at);
               else
                  lo = std::min(lo, s.rate != 0.0 ? std::min(s.at, s.target) : s.at);
            }
         if (!std::isfinite(lo) || !std::isfinite(hi))
            return 2.0 * gp.reach;   // a side with no stop: any angle
         const double sweep = std::max(gp.q - lo, hi - gp.q);
         return sweep >= GroupStep::kPi ? 2.0 * gp.reach : 2.0 * gp.reach * std::sin(0.5 * std::max(sweep, 0.0));
      }
      double EnergyMove(const V3 &c, const double E, const double T, double *const work) const override { return gp.EnergyMove(c, E, T, work); }   // (the energy reach: HingeGroup::Part::TurnRange)
      double CycleRegionDist(const V3 &c, double, double) const override { return gp.RegionDist(c); }   // (its bounding radius about its axis point holds at any angle)
      double EnergyCap(double, double &, double &) const override { return gp.EnergyCap(); }   // (the one-pass bound: HingeGroup::Part::EnergyCap)
      bool ProbeOff() const override { return !collidable; }   // (reads piece 4: Probe's 'no surface' rule, read by Probe and ReachLinks)
      RubberContact::TubeProbe Probe(const V3 &c) const override
      {
         RubberContact::TubeProbe pr;
         if (ProbeOff())   // (the one rule, ReachLinks reads it too)
         {
            pr.dist = INFINITY;
            pr.delta = -INFINITY;
            return pr;
         }
         GroupStep::Hit best;
         int surf = -1;
         for (int sf = 0; sf < gp.Surfaces(); sf++)
         {
            GroupStep::Hit h;
            gp.ProbeSurface(sf, c, ball.R, 0.0, h);
            if (surf < 0 || h.delta > best.delta)
            {
               best = h;
               surf = sf;
            }
         }
         pr.seg = surf;
         pr.normal = best.n;
         pr.dist = ball.R - best.delta;
         pr.point = c - best.n * pr.dist;
         pr.rho = 0.0;
         pr.delta = best.delta;
         pr.overlap = best.delta > 0.0;
         pr.reff = best.reff;
         return pr;
      }
      // the push-out's read at any radius: the nearest piece's true depth over every surface. hinge_piece_sum (its terms, HingeGroup::Part::ProbeTerms): the deepest piece's own
      // depth and normal (terms with s > 0: each wire a capsule, each plate quad its own two triangles; ProbeTerms' bestD), not the union (sum s d^2.5)^0.4, which at R + reach
      // sums every piece in reach. Off: the probe's own answer, already the nearest wire or face. A piece's depth is R - its distance (ProbeTube, ProbeTriangles: exact at any R)
      RubberContact::TubeProbe ProbeNearest(const V3 &c, const double R) const override
      {
         RubberContact::TubeProbe pr;
         if (ProbeOff())   // (the one rule, as Probe)
         {
            pr.dist = INFINITY;
            pr.delta = -INFINITY;
            return pr;
         }
         double bestD = -INFINITY;
         V3 bestN;
         int surf = -1;
         for (int sf = 0; sf < gp.Surfaces(); sf++)
         {
            GroupStep::Hit h;
            double dDeep = -INFINITY;   // (wire_bars: the deepest piece's own depth and normal, ProbeBars; wireplan 3g)
            V3 nDeep;
            gp.ProbeSurface(sf, c, R, 0.0, h, &dDeep, &nDeep);
            double d = gp.wireBars ? dDeep : h.delta;
            V3 n = gp.wireBars ? nDeep : h.n;
            if (h.nt > 0)   // (the union's terms: the deepest piece)
            {
               d = -INFINITY;
               for (int t = 0; t < h.nt; t++)
                  if (h.t[t].s > 0.0 && h.t[t].d > d)
                  {
                     d = h.t[t].d;
                     n = h.t[t].n;
                  }
            }
            if (surf < 0 || d > bestD)
            {
               bestD = d;
               bestN = n;
               surf = sf;
            }
         }
         pr.seg = surf;
         pr.normal = bestN;
         pr.dist = R - bestD;
         pr.point = c - bestN * pr.dist;
         pr.rho = 0.0;
         pr.delta = bestD;
         pr.overlap = bestD > 0.0;
         return pr;
      }
      void SurfaceVelocity(const V3 &point, V3 &v, V3 &w) const override
      {
         w = gp.E * gp.rate;
         v = w.Cross(point - gp.A);
      }
      // The old loop's calls: an island with this part never goes there (GroupPart)

      // ---- the group's calls ----
      GroupStep::Part *GroupPart() override { return &gp; }
      int GroupSurfaces() const override { return gp.Surfaces(); }
      void GroupProbe(const int surface, const V3 &c, const double R, const double *const trial, GroupStep::Hit &h, bool /*startPressed*/) const override
      {
         gp.ProbeSurface(surface, c, R, trial != nullptr ? trial[0] : 0.0, h);
         h.off = false;   // (every read says whether it is off)
         if (!collidable)
         {
            h.delta = -1.0;
            h.off = true;   // (switched off: the far test's infinite gap)
            h.npat = 0;   // (no depth and no patches: no friction group either)
            h.npc = 0;
            h.ne = 0;     // (wire_bars: no entries either)
         }
      }
      // patch_friction (P3): a wire shape's patch geometry is in the body frame (HingeGroup::Part::TermPatches): the ball's centre there at the part's angle moved by move
      bool GroupRestCentre(int, const V3 &c, const double *const move, V3 &out) const override
      {
         if (!gp.Listed())
            return false;
         out = gp.BodyCentre(c, move != nullptr ? move[0] : 0.0);
         return true;
      }
      // link_windows on a wire shape (P3 code 2): the body-frame segment c0b -> c1b (GroupRestCentre at the step's start and end), HingeGroup::Part::LinkWindows (the tubes' kit)
      void GroupLinkWindows(const int surface, const V3 &c0b, const V3 &c1b, const double R, std::vector<RubberContact::LinkWindow> &out) const override
      {
         out.clear();
         if (gp.Listed() && collidable)
            gp.LinkWindows(surface, c0b, c1b, R, out);
      }
      bool GroupCycleNear(const int surface, const V3 &c, const double R, const double reach, double /*move: its pieces are exact at every angle in the range CycleTurn set*/, GroupStep::NearList &list, int &n) const override
      {
         if (!gp.Listed())
            return false;
         list.r = -1.0;   // (exact pieces, no centre)
         list.floorC0 = c;   // (the far test's floor, brief_aftercheck2 rule 5: HingeGroup's ProbeSurface)
         list.floorReach = reach;
         // wire_bars (brief_wireB): the list's centre in the body frame at the cycle's reference angle and the radius it is complete for there (R + reach + the part's swing),
         // the held record's query (GroupStep::Shape::HeldQuery); the union's terms (wire_bars 0): none
         gp.CycleNear(surface, c, R, reach, list.ids, n, gp.wireBars ? &list.c0 : nullptr, gp.wireBars ? &list.r : nullptr);
         return true;
      }
      // compact_contact (brief_wireB): a wire shape read as bars and joints (wire_bars) takes the held record in its body frame (RestCentre): the held set from its cycle list
      // (HingeGroup::Part::HeldSet), each read ProbeBars over it at the trial angle (ProbeHeld). Off (not collidable): none, the full read says so; none pressing: false
      bool GroupHeldWire(int) const override { return gp.wireBars; }
      int GroupHeldSet(const int surface, const V3 &c0, const double R, const double reach, const std::vector<int> &ids, std::vector<int> &held) const override
      {
         held.clear();
         if (!gp.wireBars)
            return -1;
         return gp.HeldSet(surface, c0, R, reach, ids, held);
      }
      bool GroupHeldRead(const int surface, const V3 &c, const double R, const double *const trial, const std::vector<int> &held, GroupStep::Hit &h) const override
      {
         if (!gp.wireBars || !collidable)
            return false;
         gp.ProbeHeld(surface, c, R, trial != nullptr ? trial[0] : 0.0, held, h);
         h.off = false;   // (as GroupProbe)
         return h.delta > 0.0;
      }
      int GroupCycleMisses(const int surface, const V3 &c, const double R, const double dq, const std::vector<int> &list) const override { return gp.CycleMisses(surface, c, R, dq, list); }
      double RegionDist(const V3 &c) const override { return gp.RegionDist(c); }   // (its bounding radius about its axis point, built from its pieces)
      double GroupPathMotion(int, const V3 &P, const double dLen, const double R, const double *const trial) const override { return gp.PathMotion(P, dLen, R, trial != nullptr ? trial[0] : 0.0); }
      const RubberContact::RubberParams *GroupLaw(int, double &layerM) const override
      {
         layerM = 0.0;
         return &gp.rp;
      }
      void CycleBegin() override
      {
         idle = false;
         gp.CycleBegin();
      }
      void TouchBegan(int, const int ballIndex, int, const double vn, const V3 &) override
      {
         if (gp.NearStart(gp.qAtStepStart))
            events.push_back({ Event::Hit, ballIndex, vn });
      }
      bool Sleeping() const override { return idle; }
      // Nothing driven and nothing moved over the last cycle in a group: it stays out of a ball's solve while no ball can reach it. A part out of the solve still moves alone
      bool RestNumbers(double &moveM, double &speedMS) const override
      {
         moveM = rest.CycleMoved(RestPose());
         speedMS = std::fabs(gp.rate) * gp.reach;
         return true;
      }
      bool AtRest() const override
      {
         if (gp.AnyStopMoving())
            return false;
         return idle || rest.Rests(RestPose(), std::fabs(gp.rate) * gp.reach);   // the one rest rule: its move over its last cycle in a group, and its speed now
      }
      GroupStep::RestWatch *Rest() override { return &rest; }
      GroupStep::RestWatch::Pose RestPose() const override { return GroupStep::RestWatch::Pose().Add(gp.q, gp.reach); }   // its one rest pose: the angle at the reach (no coil: no internal state)
      // No ball near: the same group with no balls, asleep while nothing is driven or moving, its state kept as it is
      int AdvanceAlone(const double dt) override
      {
         if (dt <= 0.0 || (idle && !gp.AnyStopMoving()))
            return 0;
         const bool was = idle;
         gp.ClearLoads();
         gp.CycleBegin();
         const int steps = GroupStep::AloneCycle(gp, dt, bookMs, 1, failedSteps, aloneSteps, energySteps);
         idle = rest.Step(RestPose(), std::fabs(gp.rate) * gp.reach, gp.AnyStopMoving(), restTouched, dt);   // the one rest rule: driven while a stop moves
         GroupStep::RestWatch::Book(1, was, idle);
         return steps;
      }

      std::string StateNote() const override
      {
         char buf[200];
         std::snprintf(buf, sizeof buf, "angle %.2f deg at %.2f rad/s, on stop %d, stuck %d, switch %d, asleep %d", gp.q * 180.0 / GroupStep::kPi, gp.rate, gp.PinStop(), (int)gp.Stuck(), (int)gp.switchClosed, (int)idle);
         return buf;
      }
   };
}
