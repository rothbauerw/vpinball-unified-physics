// license:GPLv3+
//
// What every part on one horizontal axis shares as a part of the group step (a gate, a spinner; docs/unified-physics/GateSpinnerDesign.txt sections 3 and 6): its touchable shape (wire capsules and sheet triangles in body coordinates), its stored energy
// (gravity on the centre of mass, a switch blade), the pivot's friction. Its body is a BodyPart (bodypart.h); the moving is the group's. Pure SI, no VPX types.
//
// Frame: the axis through A along E (horizontal). N: the way a ball passes from the front; Z = E x N, up. Body coordinates: x along E, y down at theta = 0, z front at theta = 0; a positive theta swings the lower part toward N.
// Ball contact: an ordinary Item, the steel-on-steel Hertz + viscoelastic law, plus the bend: out of its plane the part bends like a cantilever from the axis, far softer than Hertz, a massless spring in series (Hit::kb), taken when a touch starts and held while it lasts.
// Pivot: Coulomb friction of the pin wire in its hole: |tau| <= mu r_pin |N|, N = the load on the pins (weight, balls, the centre of mass's centripetal force).

#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <mutex>
#include <string>
#include <vector>

#include "physics/bodypart.h"
#include "physics/contacthingebody.h"
#include "physics/contactsettings.h"
#include "physics/coresurfaces.h"
#include "physics/rubbercontact.h"

namespace HingeGroup
{
   using GroupStep::Hit;
   using GroupStep::V3;
   using RubberContact::BallSI;
   using RubberContact::RubberParams;
   using RubberContact::TubeProbe;

   // its own state beside the body's (PartRecords)
   struct HingeState
   {
      V3 g = V3(0.0, 0.0, -9.81); // the gravity the part feels: gravity minus the cabinet acceleration (the owner's, between cycles; kept so a replay runs on the same)
      bool switchClosed = false;
      double prevWrapped = 0.0;   // (a spinner with no switch: where it was against its switch angle)
   };

   class Part : public GroupStep::BodyPart, public HingeState
   {
   public:
      Part()
      {
         KeepState<HingeState>(this);
         KeepQueue(&swLog);
      }
      RubberParams rp;            // ball contact law
      V3 A, E, N, Z;              // axis point and frame
      HingeBody::MassProps mp;
      double rPin = 0.6e-3, muPivot = 0.3, cViscous = 0.0;
      std::vector<HingeBody::Cam> cams;
      double kBlade = 0.0, aBlade = 0.0;   // a one-sided torsion spring: a blade pressed once theta is past aBlade
      std::vector<char> swLog;    // what happened, in order, until the owner reads it: 1 switch closed, 0 opened, 2 a spin

      // ---- what the derived part supplies ----
      virtual double BendKb(double y) const = 0;           // the bend stiffness out of the part's plane at the distance y from the axis
      // the bend out of the part's plane, in series with a touch at pb (body coordinates) along the normal nb: the part's plane holds the axis (out of it: z, N)
      virtual double BendAlongNormal(const V3 &nb, const V3 &pb) const
      {
         const double oop = std::fabs(nb.z);
         return oop > 1e-6 ? BendKb(std::max(std::fabs(pb.y), 1e-4)) / (oop * oop) : 0.0;
      }
      // the bend in series with a touch at pb on wire piece w (-1: a face): along the normal (kb) and across it (ktb, in series with the shear spring; 0 = none).
      // Here: out of the plane only (BendAlongNormal); a wire switch has the whole wire's
      virtual void Bend(const V3 &nb, const V3 &pb, int, double &kb, double &ktb) const
      {
         kb = BendAlongNormal(nb, pb);
         ktb = 0.0;
      }
      virtual bool NearStart(double th) const = 0;         // near its start angle: a Hit fires only then
      virtual int LimitKind(int) const { return 0; }       // a touch of this stop as an event: +1 EOS, -1 BOS, 0 none
      virtual void UpdateSwitches() = 0;                   // after a step

      int Surfaces() const { return surfaces; }
      // Where gravity alone hangs it: on a sloped table not theta 0 (6 deg on a 6 deg table)
      double HangAngle() const { return std::atan2(GravB(), GravA()); }
      double PendulumArm() const { const V3 cm = mp.Cm(); return std::sqrt(cm.y * cm.y + cm.z * cm.z); }
      // The most the stored energy can push it with (the energy reach, TurnRange). The blade's largest torque is at the farthest angle the body can reach, k (theta_max - a): the
      // highest stop on the + side (a driven one at the farther of its place and target); a preloaded blade (a < 0, a wire switch) is pressed over its whole travel. No + stop: half a radian past a.
      double MaxStoredTorque() const
      {
         double thMax = aBlade + 0.5;
         bool bounded = false;
         for (const GroupStep::BodyStop &s : stops)
            if (s.side > 0)
            {
               const double stopAt = s.rate > 0.0 ? std::max(s.at, s.target) : s.at;
               thMax = bounded ? std::max(thMax, stopAt) : stopAt;
               bounded = true;
            }
         double tau = mp.m * g.Length() * PendulumArm() + kBlade * std::max(thMax - aBlade, 0.0);
         for (const HingeBody::Cam &cm : cams)
            tau += (cm.F0 + cm.k * cm.r) * cm.r;
         return tau;
      }
      // One contact's probe: only that side's wires and faces, the part at its angle now + dq
      // deepD, deepN: the deepest piece's own depth and world normal (ProbeNearest's push-out read), else unused
      // build 3 ([Contact] tube_shared_read 1): the side's shape table read in full (ProbeTable); startPressed: FeatureProbe's (StaticSurfaceDesign 11.3 rule c)
      void ProbeSurface(const int surface, const V3 &c, const double R, const double dq, Hit &h, double *const deepD = nullptr, V3 *const deepN = nullptr, const bool startPressed = false) const
      {
         const double th = q + dq;
         const V3 dn = Down(th), fr = Front(th), rel = c - A, cb(rel.Dot(E), rel.Dot(dn), rel.Dot(fr));
         BallSI b;
         b.R = R;
         if (TableOn())
         {
            BuildJoints();
            if (TableCheckOn())   // VPX_TUBE_TABLE_CHECK=1 (build 3 'wire' classes): today's read over every piece of the side first, beside the table's (log only)
            {
               thread_local Hit hT;
               thread_local std::vector<int> all;
               all.clear();
               for (int i = 0; i < (int)pieces[(size_t)surface].size(); i++)
                  all.push_back(i * 4);
               ProbeBars(surface, cb, b, dn, fr, hT, nullptr, nullptr, &all);
               ProbeTable(surface, cb, R, dn, fr, h, deepD, deepN, startPressed);
               TableCheck(surface, cb, R, hT, h);
            }
            else
               ProbeTable(surface, cb, R, dn, fr, h, deepD, deepN, startPressed);
         }
         else
            ProbeBars(surface, cb, b, dn, fr, h, deepD, deepN);
         // the far test's floor (brief_aftercheck2 rule 5), read by it alone: an unlisted piece had PieceDist(c0 in the part frame at cycQ0) - rr > R + reach + move; the ball
         // moved |c - c0| since and the part's chord at it at most move (CycleNear's), so its gap now > reach - |c - c0|
         if (nearNow != nullptr && nearNow->floorReach >= 0.0)
            h.gapFloor = nearNow->floorReach - (c - nearNow->floorC0).Length();
      }

      // FinishShape's note: a wire end lying on a face (its overlap is not taken out of the merged depth; empty if none)
      const std::string &OverlapWarn() const { return overlapWarn; }
      // the pieces, their links and the wires' tube data, built once when the part is set up (not inside a probe)
      void BuildPieces() const { BuildJoints(); }
      // the part finder (runs/2026-11-13-finder-P6/design_reach.md sections 1-3): the turn over the cycle, from the cycle's start. Energy enters only through the drives and
      // the balls: 1/2 I w^2 <= 1/2 I w0^2 + E + I alpha theta, so dtheta <= c T + 1/2 alpha T^2, c^2 = w0^2 + 2 E / I, alpha = MaxStoredTorque / I, w_max = c + alpha T.
      // Clamped at each enabled, armed stop (a driven one at the far end of its move): a Hertz stop squashes at most what the part can carry into it,
      // 2/5 k d^2.5 = 1/2 I w_max^2 at its lever; never past where the part is now
      // the energy reach: the same law, one place (rubbercontact.h EnergyReach): the turn range [lo, hi] over T with E, and the work it can hand on beyond E (its kinetic
      // energy now and its drives' work over the turn, 1/2 I w0^2 + I alpha dtheta). A driven stop moving at s carries the part at up to s: its start speed |w0| + s
      void TurnRange(const double En, const double T, double &lo, double &hi, double *const work) const
      {
         double drive = 0.0;
         for (const GroupStep::BodyStop &s : stops)
            drive = std::max(drive, std::fabs(s.SpeedNow()));
         const double I = mass, alpha = MaxStoredTorque() / I, w0 = std::fabs(rate) + drive;
         double wMax = 0.0;
         const double dth = EnergyReach(w0, En, I, alpha, T, &wMax);
         if (work != nullptr)
            *work = 0.5 * I * w0 * w0 + I * alpha * dth;
         lo = q - dth;
         hi = q + dth;
         for (const GroupStep::BodyStop &st : stops)
         {
            if (!st.enabled || !st.armed)
               continue;
            const double at = st.side > 0 ? (st.rate != 0.0 ? std::max(st.at, st.target) : st.at) : (st.rate != 0.0 ? std::min(st.at, st.target) : st.at);
            const double over = st.k > 0.0 ? std::pow(0.5 * I * wMax * wMax / (0.4 * st.k), 0.4) / st.lever : INFINITY;
            if (st.side > 0)
               hi = std::min(hi, std::max(q, at + over));
            else
               lo = std::max(lo, std::min(q, at - over));
         }
      }
      // the most a point c moves relative to the part over its turn range (in the part's frame c turns about the axis: the chord 2 rho sin(dth / 2), rho its distance from the axis,
      // dth the range's farther end from the angle now, at most pi)
      double EnergyMove(const V3 &c, const double En, const double T, double *const work) const
      {
         double lo = 0.0, hi = 0.0;
         TurnRange(En, T, lo, hi, work);
         const V3 rel = c - A, ax = rel - E * rel.Dot(E);
         const double dth = std::min(GroupStep::kPi, std::max(q - lo, hi - q));
         return 2.0 * ax.Length() * std::sin(0.5 * std::max(dth, 0.0));
      }
      // the one-pass bound (ContactMovingPart::EnergyCap, AGREED items 4b, 5): its energy in the book now (BodyPart::Energy: kinetic + StoredEnergy (weight, blade, cams) + pin), its
      // kinetic energy taken at |w| + s (a driven stop moving at s carries it at up to that, as TurnRange), less StoredEnergy's least over every angle: the blade and cams store >= 0 and
      // GravV's least is -m sqrt(A^2 + B^2) (the pendulum's lowest; no stop is needed below it, so no squash term)
      double EnergyCap() const
      {
         double drive = 0.0;
         for (const GroupStep::BodyStop &s : stops)
            drive = std::max(drive, std::fabs(s.SpeedNow()));
         const double w0 = std::fabs(rate) + drive;
         return Energy(nullptr, 0) - KineticJ() + 0.5 * mass * w0 * w0 + mp.m * std::hypot(GravA(), GravB());
      }
      void CycleTurn(const double En, const double T) override
      {
         TurnRange(En, T, cycLo, cycHi, nullptr);
         cycQ0 = q;
      }
      // the cycle's list of one side for a ball whose centre was c at the cycle's start and can move reach in it (group A): every piece whose exact distance from c, the part at the
      // range's reference angle cycQ0, less the most c moves relative to the part over the range (in the part's frame: the chord 2 rho sin(dth / 2), rho = c's distance from the axis,
      // dth = the range's farther end from cycQ0, at most pi), is within R + reach. The range is a size only (CycleRangeHolds). Order kept
      // brief_wireB: cbOut, limOut (optional) the list's body-frame centre (c at cycQ0) and the radius it is complete for there (R + reach + move): the held record's query
      void CycleNear(const int surface, const V3 &c, const double R, const double reach, std::vector<int> &list, int &nPieces, V3 *const cbOut = nullptr, double *const limOut = nullptr) const
      {
         BuildJoints();
         list.clear();
         const V3 dn = Down(cycQ0), fr = Front(cycQ0), rel = c - A, cb(rel.Dot(E), rel.Dot(dn), rel.Dot(fr));
         const double dth = std::min(GroupStep::kPi, std::max(cycQ0 - cycLo, cycHi - cycQ0)), move = 2.0 * std::hypot(cb.y, cb.z) * std::sin(0.5 * dth), lim = R + reach + move;
         if (TableOn())   // build 3: the side table's features whose box (holding its rounded surface) lies within lim of cb, in id order (CoreSurf::FeatureList, the one list query)
         {
            const CoreSurf::Object &o = tables[(size_t)surface];
            nPieces = o.feat.Count();
            if (nPieces > 0)
               CoreSurf::FeatureList(o, cb, lim, list);
         }
         else
         {
            const std::vector<Piece> &ps = pieces[(size_t)surface];
            nPieces = (int)ps.size();
            for (int i = 0; i < (int)ps.size(); i++)
               if (PieceDist(ps[(size_t)i], cb) - ps[(size_t)i].rr <= lim)
                  list.push_back(i);
         }
         if (cbOut != nullptr)
            *cbOut = cb;
         if (limOut != nullptr)
            *limOut = lim;
      }
      // compact_contact (brief_wireB): the held set of one side, chosen once per cycle (and at a touch or release) from its cycle list ids in the body frame: every listed
      // piece (wire, joint or free end, plate quad, shared line) within R + reach of c0 (the list's body-frame centre at cycQ0; reach its room less R: the cycle's travel plus the
      // part's own swing, CycleNear's chord), in list order; held = id * 4 + role (a wire or shared line kTubeHeldSeg, a joint or free end kTubeHeldJoint, a quad 0: the region).
      // No count limit. The list's length
      int HeldSet(const int surface, const V3 &c0, const double R, const double reach, const std::vector<int> &ids, std::vector<int> &held) const
      {
         BuildJoints();
         held.clear();
         const std::vector<Piece> &ps = pieces[(size_t)surface];
         const double lim = R + reach;
         for (const int id : ids)
         {
            const Piece &pc = ps[(size_t)id];
            if (PieceDist(pc, c0) - pc.rr <= lim)
               held.push_back(id * 4 + (pc.kind == 1 ? (int)RubberContact::kTubeHeldJoint : pc.kind == 2 ? 0 : (int)RubberContact::kTubeHeldSeg));
         }
         return (int)ids.size();
      }
      // compact_contact (brief_wireB): ProbeSurface's answer over the held set alone (ProbeBars' nodes, merge and tail on the held pieces, in list order); its far floor as
      // ProbeSurface's (the list the full read would take here: nearNow, set by the caller as for the full read)
      void ProbeHeld(const int surface, const V3 &c, const double R, const double dq, const std::vector<int> &held, Hit &h) const
      {
         const double th = q + dq;
         const V3 dn = Down(th), fr = Front(th), rel = c - A, cb(rel.Dot(E), rel.Dot(dn), rel.Dot(fr));
         BallSI b;
         b.R = R;
         ProbeBars(surface, cb, b, dn, fr, h, nullptr, nullptr, &held);
         if (nearNow != nullptr && nearNow->floorReach >= 0.0)
            h.gapFloor = nearNow->floorReach - (c - nearNow->floorC0).Length();
      }
      // the part finder, the range check after each solve (group A): the solved angle q + qe[0] inside [cycLo, cycHi]
      bool CycleRangeHolds(const double *qe) const override { return q + qe[0] >= cycLo && q + qe[0] <= cycHi; }
      // a new range: the turn from its state now over T with E (CycleTurn, the reference cycQ0 its angle now) joined to the old range and the solved angle
      void CycleRegrow(const double *qe, const double En, const double T) override
      {
         const double lo = std::min(cycLo, q + qe[0]), hi = std::max(cycHi, q + qe[0]);
         CycleTurn(En, T);
         cycLo = std::min(cycLo, lo);
         cycHi = std::max(cycHi, hi);
      }
      // check mode: the pieces of one side within R of a ball at c, the part at its angle now + dq, that are not on list (exact distances to each piece's core less its radius)
      int CycleMisses(const int surface, const V3 &c, const double R, const double dq, const std::vector<int> &list) const
      {
         BuildJoints();
         const double th = q + dq;
         const V3 dn = Down(th), fr = Front(th), rel = c - A, cb(rel.Dot(E), rel.Dot(dn), rel.Dot(fr));
         if (TableOn())   // build 3: the table's features within R of cb (their surface distance, TableDist) not on the list
         {
            const CoreSurf::Object &o = tables[(size_t)surface];
            int n = 0;
            size_t l = 0;
            for (int i = 0; i < o.feat.Count(); i++)
            {
               if (l < list.size() && list[l] == i)
               {
                  l++;
                  continue;
               }
               if (TableDist(o, i, cb) < R)
                  n++;
            }
            return n;
         }
         const std::vector<Piece> &ps = pieces[(size_t)surface];
         int n = 0;
         size_t l = 0;
         for (int i = 0; i < (int)ps.size(); i++)
         {
            if (l < list.size() && list[l] == i)
            {
               l++;
               continue;
            }
            if (PieceDist(ps[(size_t)i], cb) - ps[(size_t)i].rr < R)
               n++;
         }
         return n;
      }
      // the part finder, the path test's motion term (group A; GroupStep::Shape::PathMotion): a turn by dq about the axis; P's distance from the axis rho, plus dLen / 2, plus R
      // (a point that can touch the ball lies within R of its centre: brief_aftercheck2 rule 6)
      double PathMotion(const V3 &P, const double dLen, const double R, const double dq) const
      {
         const V3 rel = P - A, ax = rel - E * rel.Dot(E);
         return (ax.Length() + 0.5 * dLen + R) * std::fabs(dq);
      }
      // the overlap check of free balls (part finder, group A): |c - A| less the part's bounding radius about A (its pieces' farthest core point plus the piece's radius; built at load
      // with the pieces): a lower bound on the distance at any angle
      double RegionDist(const V3 &c) const
      {
         BuildJoints();
         return (c - A).Length() - boundR;
      }
      // wireplan.md O10, items 2, 3f: the contact as bars and joints, the static tubes' nodes in the body frame over the side's cycle list: a wire its foot inside
      // it (TubeSegNode), a joint or free end its point (TubeJointNode), a plate quad its two triangles (ProbeTriangles), a shared line its capsule of radius l.r; linked a wire to the
      // points at its ends, two points through a wire with no pressed foot (BarsTube's), a shared line to its owners. MergeBars gives the level form's depth D = s25^0.4, its gradient
      // and its patches. The column's slope: every node's depth d_i = S_i - |cb - P_i| turns with cb, dcb/dth = (0, cb.z, -cb.y), so dd_i/dth = (cb x nb_i).x and the merged
      // dD/dth = grad (cb x n).x: the Hit's slope (pb differs from cb along nb only) times grad, the group's rule. One contact (nt 0); the bend in series with it at the deepest
      // piece's wire (today's rule). Nothing pressed: the deepest piece's gap. Entries (step rule only): each listed wire or quad not pressing, its gap, world normal and column slope.
      // A plate's faces write no patches. Open: a wire end lying on a face (overlapWarn)
      // held (brief_wireB): the held set's pieces (id * 4 + role, list order) in place of the list (nearNow) or every piece
      void ProbeBars(const int surface, const V3 &cb, const BallSI &b, const V3 &dn, const V3 &fr, Hit &h, double *const deepD, V3 *const deepN, const std::vector<int> *const held = nullptr) const
      {
         BuildJoints();
         const double R = b.R, S = R + rho;
         h.np = 0;
         h.one.s = 0.0;
         h.ne = 0;
         V3 bestN(0.0, 1.0, 0.0);
         double bestD = -INFINITY, bestReff = 0.0;
         int bestW = -1;   // the deepest piece's wire (-1: a face), for its bend
         double bestDist = 0.0;   // the deepest piece's distance from the centre to its nearest point, and (a face) the triangle it lies on: for its Hessian when nothing presses
         int bestTri = -1;
         const std::vector<Piece> &ps = pieces[(size_t)surface];
         const std::vector<std::array<int, 2>> &pnb = pieceNb[(size_t)surface];
         const std::vector<std::array<int, 2>> &we = wireEnds[(size_t)surface];
         thread_local std::vector<RubberContact::BarNode> nodes;   // (scratch kept per thread: capacity reused)
         thread_local std::vector<std::pair<int, int>> adj;
         thread_local std::vector<int> nodePiece, nodeWire, pieceNode;
         thread_local std::vector<RubberContact::PatchSum> patches;
         nodes.clear();
         adj.clear();
         nodePiece.clear();
         nodeWire.clear();
         if (pieceNode.size() < ps.size())
            pieceNode.resize(ps.size(), -1);
         bool faces = false;
         const auto best = [&](const double d, const V3 &nb, const double reff, const int wi, const double dist, const int tri) {   // (the deepest piece, first in order on a tie)
            if (d > bestD)
            {
               bestD = d;
               bestN = nb;
               bestReff = reff;
               bestW = wi;
               bestDist = dist;
               bestTri = tri;
            }
         };
         const auto entry = [&](const double d, const V3 &nb) {   // a listed wire or quad not pressing: its gap for the step rule (HitEntry), with its column slope
            if (d > 0.0)
               return;
            h.en.Fit(h.ne + 1);
            HitEntryOf(h.en[h.ne++], d, nb, cb, R, dn, fr);
         };
         const int nList = held != nullptr ? (int)held->size() : nearNow != nullptr ? (int)nearNow->ids.size() : (int)ps.size();
         const auto idAt = [&](const int li) { return held != nullptr ? (*held)[(size_t)li] >> 2 : nearNow != nullptr ? nearNow->ids[(size_t)li] : li; };
         RubberContact::BarNode nd;
         for (int li = 0; li < nList; li++)
         {
            const int id = idAt(li);
            const Piece &pc = ps[(size_t)id];
            bool made = false;
            if (pc.kind == 0)
            {
               const Seg &w = wires[(size_t)pc.i];
               const V3 pts[2] = { w.a, w.b };
               GroupStep::envStats.capsules++;
               const TubeProbe pr = RubberContact::ProbeTube(b, pts, 2, rho, cb);
               const double d = pr.seg >= 0 ? S - pr.dist : -S;
               best(d, pr.seg >= 0 ? pr.normal : bestN, pr.seg >= 0 ? pr.reff : 0.0, pc.i, pr.seg >= 0 ? pr.dist : 0.0, -1);
               if (pr.seg >= 0)
                  entry(d, pr.normal);
               made = RubberContact::TubeSegNode(cb, pts, wirePre[(size_t)pc.i], 0, S, nd);
               if (made)
                  nodeWire.push_back(pc.i);
            }
            else if (pc.kind == 1)
            {
               const Joint &j = joints[(size_t)pc.i];
               made = RubberContact::TubeJointNode(cb, j.v, S, nd);
               if (made)
                  nodeWire.push_back(ps[(size_t)j.over[0]].i);   // (its first wire in list order: today's tie)
            }
            else if (pc.kind == 2)
            {
               faces = true;
               const TubeProbe pr = RubberContact::ProbeTriangles(b, tris, quads[(size_t)pc.i].cand, halfT, cb, halfT);
               if (pr.seg >= 0)
               {
                  best(pr.delta, pr.normal, pr.reff, -1, pr.dist, pr.seg);
                  entry(pr.delta, pr.normal);
               }
               if (pr.seg >= 0 && pr.delta > 0.0)
               {
                  nd = RubberContact::BarNode { pr.delta, pr.normal, 0, 0.0 };   // (a flat region: n fixed)
                  made = true;
                  nodeWire.push_back(-1);
               }
               else if (pr.seg < 0)
                  best(-S, bestN, 0.0, -1, 0.0, -1);
            }
            else
            {
               faces = true;
               const Line &l = lines[(size_t)pc.i];
               const V3 pts[2] = { l.a, l.b };
               GroupStep::envStats.capsules++;
               const TubeProbe pr = RubberContact::ProbeTube(b, pts, 2, l.r, cb);
               const double d = pr.seg >= 0 ? R + l.r - pr.dist : -S;
               if (pr.seg >= 0 && d > 0.0 && pr.dist > 1e-12)
               {
                  const V3 ab = l.b - l.a;   // (its line's axis where the foot is inside it, as TubeSegNode's: the turning term's Hessian, T1; at an end a point, t 0)
                  const double L2 = ab.Dot(ab), sf = L2 > 0.0 ? (cb - l.a).Dot(ab) / L2 : 0.0;
                  nd = RubberContact::BarNode { d, pr.normal, 1, pr.dist, sf > 0.0 && sf < 1.0 ? ab * (1.0 / std::sqrt(L2)) : V3() };   // (a hump: it joins its owners)
                  made = true;
                  nodeWire.push_back(-1);
               }
            }
            if (made)
            {
               pieceNode[(size_t)id] = (int)nodes.size();
               nodes.push_back(nd);
               nodePiece.push_back(id);
            }
         }
         for (const std::pair<int, int> &e : barPairs[(size_t)surface])   // the links between pressed nodes
         {
            const int a = pieceNode[(size_t)e.first], c = pieceNode[(size_t)e.second];
            if (a >= 0 && c >= 0)
               adj.emplace_back(a, c);
         }
         for (int li = 0; li < nList; li++)   // two pressed points through a wire with no pressed foot: its depth runs from one to the other without a peak inside
         {
            const int id = idAt(li);
            if (ps[(size_t)id].kind != 0 || pieceNode[(size_t)id] >= 0 || we[(size_t)id][0] < 0 || we[(size_t)id][1] < 0)
               continue;
            const int a = pieceNode[(size_t)we[(size_t)id][0]], c = pieceNode[(size_t)we[(size_t)id][1]];
            if (a >= 0 && c >= 0 && a != c)
               adj.emplace_back(a, c);
         }
         RubberContact::FoldSum sum;
         const bool wantPat = !faces && !nodes.empty();
         if (!nodes.empty())
            RubberContact::MergeBars(nodes, adj, sum, wantPat ? &patches : nullptr);
         if (deepD != nullptr)
         {
            *deepD = bestD;
            *deepN = E * bestN.x + dn * bestN.y + fr * bestN.z;
         }
         TubeProbe u;
         u.delta = bestD;
         u.normal = bestN;
         u.grad = 1.0;
         const bool summed = sum.s25 > 0.0;
         if (summed)
            sum.Finish(u);
         const V3 nb = u.normal;
         h.delta = u.delta;
         h.n = E * nb.x + dn * nb.y + fr * nb.z;
         h.reff = bestReff > 0.0 ? bestReff : R;
         h.curvDist = 0.0;
         h.grad = summed ? u.grad : 1.0;
         const V3 pb = cb - nb * (R - 0.5 * std::max(u.delta, 0.0));
         h.nc = 1;
         h.c[0].Set(0, nb.z * pb.y - nb.y * pb.z, fr * pb.y - dn * pb.z, E);
         Bend(nb, pb, bestW, h.kb, h.ktb);
         // the turning term (to-do 62, turnplan 1 and 4, piece T1): the level form's peaks and passes as MergeBars wrote them (PeakTerms at 2 or more peaks, OnePeak at one: the
         // static tubes' own peak list; each node's r its distance, t its line's axis, a plate face's r 0) turned to world give the merged depth's Hessian on the centre Hw
         // (PeakHessian). Nothing pressed (F1, opening.md 3: a probe gives its slope data at every depth it returns, as the step's force acts over moves that end or pass open):
         // the depth is the deepest piece's signed gap d = S - r, r the centre's distance to its nearest feature, so Hw = -(I - n n^T - t t^T) / r (a wire: t its axis where the
         // foot is inside it, 0 at an end; a face: ProbeTriangles' nearest feature, 0 inside, an edge's axis, 0 at a corner over r; 0 a face's inside). Every node turns rigidly
         // with the body, so TurnHess lifts Hw to (centre, angle): hs, nh 4. The normal's slope tn from it (NormalSlope); the point speed V = E x (p - A), p = c - n (R - D+/2)
         // the speed point (the column's v), its slope tv = E x dp/du, dp/du = [I | 0] - (R - D+/2) tn + n g^T / 2 where D > 0 (g = (-n grad, slope grad)); the spin W = E is
         // constant: tw 0. Slopes only: the depth, force and energy are unchanged
         h.nh = 0;
         const auto toW = [&](const V3 &v) { return E * v.x + dn * v.y + fr * v.z; };
         double Hw[3][3] = {};
         bool hOn = false;
         if (summed)
         {
            const std::vector<RubberContact::PeakTerm> &pt = RubberContact::PeakTerms();
            const RubberContact::PeakTerm &one = RubberContact::OnePeak();
            thread_local GroupStep::HitPeaks pkW;   // (scratch kept per thread: capacity reused)
            int npk = (int)pt.size();
            pkW.Fit(std::max(npk, 1));
            pkW.nOwn = 0;
            for (int j = 0; j < npk; j++)
               pkW[j] = pt[(size_t)j];
            if (npk == 0 && one.s != 0.0)
               pkW[npk++] = one;
            for (int j = 0; j < npk; j++)
            {
               pkW[j].n = toW(pkW[j].n);
               pkW[j].t = toW(pkW[j].t);
               pkW[j].own = -1;
            }
            const double gm[3] = { -h.n.x * h.grad, -h.n.y * h.grad, -h.n.z * h.grad };
            hOn = npk > 0 && h.grad > 0.0 && GroupStep::PeakHessian(pkW, npk, gm, Hw);
         }
         else
         {
            V3 t;   // (body frame)
            double r = 0.0;
            if (bestW >= 0 && bestDist > 1e-12)   // a wire's capsule: its axis where the foot is inside it, else its end (a point)
            {
               const Seg &w = wires[(size_t)bestW];
               const V3 ab = w.b - w.a;
               const double L2 = ab.Dot(ab), sf = L2 > 0.0 ? (cb - w.a).Dot(ab) / L2 : 0.0;
               r = bestDist;
               if (sf > 0.0 && sf < 1.0)
                  t = ab * (1.0 / std::sqrt(L2));
            }
            else if (bestTri >= 0 && bestDist > 1e-12)   // a face: ProbeTriangles' nearest feature on its triangle (kind 0 inside, 1 an edge, 2 a corner)
            {
               const RubberContact::SurfaceTri &tr = tris[(size_t)bestTri];
               int kind = 0;
               const V3 p = RubberContact::ClosestOnTriangle(tr, cb, kind);
               if (kind != 0)
                  r = bestDist;
               if (kind == 1)   // (the edge the point lies on: the nearest of the three lines)
               {
                  const V3 e[3][2] = { { tr.a, tr.b }, { tr.b, tr.c }, { tr.c, tr.a } };
                  double bestOff = INFINITY;
                  for (int k = 0; k < 3; k++)
                  {
                     const V3 ab = e[k][1] - e[k][0];
                     const double L = ab.Length();
                     if (L <= 0.0)
                        continue;
                     const double off = (p - e[k][0]).Cross(ab).Length() / L;
                     if (off < bestOff)
                     {
                        bestOff = off;
                        t = ab * (1.0 / L);
                     }
                  }
               }
            }
            if (r > 0.0)
            {
               const V3 tw = toW(t);
               const double n[3] = { h.n.x, h.n.y, h.n.z }, a[3] = { tw.x, tw.y, tw.z };
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                     Hw[p][q] = -((p == q ? 1.0 : 0.0) - n[p] * n[q] - a[p] * a[q]) / r;
            }
            hOn = true;
         }
         if (hOn)
         {
            GroupStep::TurnHess(Hw, h.n, h.grad, E, V3(), toW(cb), h.hs);   // (c - A = the body-frame centre turned to world)
            GroupStep::NormalSlope(h, 4);
            const double lev = R - 0.5 * std::max(h.delta, 0.0), gq = h.c[0].slope * h.grad;
            for (int p = 0; p < 4; p++)
            {
               V3 dp = V3(h.tn[0][p], h.tn[1][p], h.tn[2][p]) * -lev;
               if (p < 3)
                  dp = dp + V3(p == 0 ? 1.0 : 0.0, p == 1 ? 1.0 : 0.0, p == 2 ? 1.0 : 0.0);
               if (h.delta > 0.0)
                  dp = dp + h.n * (0.5 * (p == 0 ? -h.n.x * h.grad : p == 1 ? -h.n.y * h.grad : p == 2 ? -h.n.z * h.grad : gq));
               const V3 dV = E.Cross(dp);
               h.tv[0][0][p] = dV.x; h.tv[0][1][p] = dV.y; h.tv[0][2][p] = dV.z;
               h.tw[0][0][p] = h.tw[0][1][p] = h.tw[0][2][p] = 0.0;
            }
            h.nh = 4;
         }
         h.npat = 0;
         h.npc = 0;
         if (wantPat)   // each patch (MergeBars' order, its first peak): its own level form, its world normal, its deepest node's wire (body frame); its nodes' pieces in node order
         {
            const std::vector<int> &np = RubberContact::NodePatch();
            const int npat = (int)patches.size(), m = (int)nodes.size();
            h.npat = npat;
            h.pat.Fit(npat);
            h.npc = m;
            h.pc.Fit(m);
            h.pd.Fit(m);
            int o = 0;
            for (int p = 0; p < npat; p++)
            {
               GroupStep::HitPatch &P = h.pat[p];
               P.p0 = o;
               for (int x = 0; x < m; x++)
               {
                  if (np[(size_t)x] != p)
                     continue;
                  const int id = nodePiece[(size_t)x];
                  h.pc[o] = id;
                  RubberContact::PieceData &pd = h.pd[o];
                  pd = RubberContact::PieceData();
                  pd.d = nodes[(size_t)x].d;
                  pd.n = nodes[(size_t)x].n;
                  const Piece &pc = ps[(size_t)id];
                  if (pc.kind == 0)
                  {
                     pd.g.kind = 1;
                     pd.g.a = wires[(size_t)pc.i].a;
                     pd.g.b = wires[(size_t)pc.i].b;
                  }
                  else   // (a joint or free end: no faces on this path)
                  {
                     pd.g.kind = 2;
                     pd.g.a = joints[(size_t)pc.i].v;
                  }
                  pd.nbA = pnb[(size_t)id][0];
                  pd.nbB = pnb[(size_t)id][1];
                  o++;
               }
               P.pn = o - P.p0;
               const int dx = patches[(size_t)p].deep, bW = nodeWire[(size_t)dx];
               TubeProbe pu;
               pu.delta = nodes[(size_t)dx].d;
               pu.normal = nodes[(size_t)dx].n;
               pu.grad = 1.0;
               const RubberContact::FoldSum &ps1 = patches[(size_t)p].sum;
               if (ps1.s25 > 0.0)
                  ps1.Finish(pu);
               P.d = pu.delta;
               P.n = E * pu.normal.x + dn * pu.normal.y + fr * pu.normal.z;
               P.grad = ps1.s25 > 0.0 ? pu.grad : 1.0;
               P.gk = bW >= 0 ? 1 : 2;
               P.ga = bW >= 0 ? wires[(size_t)bW].a : V3();
               P.gb = bW >= 0 ? wires[(size_t)bW].b : V3();
            }
         }
         for (const int id : nodePiece)
            pieceNode[(size_t)id] = -1;
         if (ProbeNoteOn())
            snprintf(probeNote, sizeof probeNote, "bars nodes %d links %d deepest piece %.4g um -> depth %.4g um n (%.3f %.3f %.3f) slope %.4g summed %d patches %d entries %d", (int)nodes.size(),
                     (int)adj.size(), bestD * 1e6, h.delta * 1e6, nb.x, nb.y, nb.z, h.c[0].slope * h.grad, summed ? 1 : 0, h.npat, h.ne);
      }
      // an entry's gap d, world normal and column slope (nb.z pb.y - nb.y pb.z at pb = cb - nb R: (cb x nb).x, as a term's)
      void HitEntryOf(GroupStep::HitEntry &en, const double d, const V3 &nb, const V3 &cb, const double R, const V3 &dn, const V3 &fr) const
      {
         const V3 pb = cb - nb * R;
         en.d = d;
         en.n = E * nb.x + dn * nb.y + fr * nb.z;
         en.slope = nb.z * pb.y - nb.y * pb.z;
         en.own = true;
      }

      // ---- build 3 (runs/2026-12-13-lead29/brief_b3.md; HeldReadDesign 3, 6 Q5): [Contact] tube_shared_read 1: each side is read through its shape table (BuildTables, once at
      // load in the body frame) by the one path of the meshes and rubbers: the full read FeatureProbe over the side's cycle list, the held round (HeldSetReach, HeldMeshRead: the
      // engine's SurfaceShape over GroupHeldMesh), FeatureStepPieces, FeatureNearestProbe; the hinge's own extras after the one tail (TableHit). 0: today's ProbeBars ----
      static bool TableOn() { return ContactSettings::Get().tubeSharedRead; }
      static int &TableLastDeep()   // (the check's example: this thread's last table read's deepest feature)
      {
         thread_local int d = -1;
         return d;
      }
      static bool TableCheckOn() { static const bool on = []() { const char *const e = getenv("VPX_TUBE_TABLE_CHECK"); return e != nullptr && e[0] == '1'; }(); return on; }
      const CoreSurf::Object &Table(const int surface) const
      {
         BuildJoints();
         return tables[(size_t)surface];
      }
      double TableMs() const { return tableMs; }   // (the load's cost of the side tables, ms)
      // the full read at cb (body frame at the trial angle, frame dn, fr): FeatureProbe over the cycle list (nearNow: its features, centre and room; none: the table's tree), then the
      // extras (TableHit). deepD, deepN (the push-out's read): the nearest feature's own depth and world normal (FeatureNearestProbe, exact within R; none: -inf)
      void ProbeTable(const int surface, const V3 &cb, const double R, const V3 &dn, const V3 &fr, Hit &h, double *const deepD, V3 *const deepN, const bool startPressed) const
      {
         const CoreSurf::Object &o = tables[(size_t)surface];
         BallSI b;
         b.R = R;
         if (deepD != nullptr)
         {
            const TubeProbe nr = CoreSurf::FeatureNearestProbe(o, b, cb, 0.0, nullptr, V3(), 0.0);
            *deepD = nr.seg >= 0 ? nr.delta : -INFINITY;
            *deepN = E * nr.normal.x + dn * nr.normal.y + fr * nr.normal.z;
         }
         RubberContact::PeakTerms().clear();   // (the thread's read state, as ProbePatches: the read writes what it finds)
         RubberContact::OnePeak().s = 0.0;
         RubberContact::OwnTerms().clear();
         RubberContact::PatchPieces().Clear();
         thread_local std::vector<TubeProbe> plist;   // (scratch kept per thread: capacity reused)
         const std::vector<int> *const list = nearNow != nullptr ? &nearNow->ids : nullptr;
         const TubeProbe pr = CoreSurf::FeatureProbeShared(o, b, cb, 0.0, &plist, startPressed, list, list != nullptr ? nearNow->c0 : V3(), list != nullptr ? nearNow->r : 0.0);
         TableHit(surface, cb, dn, fr, pr, plist, R, h, list, false);
      }
      // the held round's extras (GroupHeldColumns, after CoreSurf::HeldMeshRead at the body-frame centre cb at angle q + dq): TableHit over the held set; the far floor as ProbeHeld's
      void TableColumns(const int surface, const V3 &cb, const double dq, const TubeProbe &pr, const std::vector<TubeProbe> &plist, const double R, Hit &h, const std::vector<int> &held) const
      {
         const double th = q + dq;
         const V3 dn = Down(th), fr = Front(th);
         TableHit(surface, cb, dn, fr, pr, plist, R, h, &held, true);
         if (nearNow != nullptr && nearNow->floorReach >= 0.0)
            h.gapFloor = nearNow->floorReach - (A + E * cb.x + dn * cb.y + fr * cb.z - nearNow->floorC0).Length();
      }
      // the hinge's own extras after the one tail, unchanged in law (ProbeBars' tail): from the read pr (body frame; pressed: the merged answer, its peaks in PeakTerms / OnePeak,
      // its patches plist with PatchPieces; open: the nearest feature, seg -1 none) the world normal, the column (cb x n).x at pb = cb - n (R - D+/2), the bend at the deepest
      // feature's wire (featWire: an edge its wire, a joint its first wire, else -1), the turning term's Hessian at every depth (PeakHessian pressed; open the nearest feature's
      // -(I - n n^T - t t^T) / r: an edge its axis where the foot is inside it, a corner a point, a plate's face 0), TurnHess, NormalSlope, tv, tw; patches only on a side whose
      // ids hold no plate face or shared line (today's rule: a plate's faces write none), their normals world, gk the deepest feature's wire (1) or none (2); the step-start entries
      // from FeatureStepPieces over ids (held: id * 4 + role, humps left out) with each one's column slope (HitEntryOf)
      void TableHit(const int surface, const V3 &cb, const V3 &dn, const V3 &fr, const TubeProbe &pr, const std::vector<TubeProbe> &plist, const double R, Hit &h,
                    const std::vector<int> *const ids, const bool heldIds) const
      {
         const CoreSurf::Object &o = tables[(size_t)surface];
         const CoreSurf::Features &ft = o.feat;
         const std::vector<int> &fw = featWire[(size_t)surface];
         const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
         const auto toW = [&](const V3 &v) { return E * v.x + dn * v.y + fr * v.z; };
         const auto featOf = [](const int pc) { return pc >= CoreSurf::kFeatPiece && pc != RubberContact::PatchPieceList::kNoPiece ? pc - CoreSurf::kFeatPiece : -1; };
         h.np = 0;
         h.one.s = 0.0;
         h.ne = 0;
         const bool pressed = pr.overlap;
         const int deep = featOf(pr.seg);
         const V3 nb = pressed || deep >= 0 ? pr.normal : V3(0.0, 1.0, 0.0);
         h.delta = pr.delta;
         h.n = toW(nb);
         h.reff = pr.reff > 0.0 ? pr.reff : R;
         h.curvDist = 0.0;
         h.grad = pressed ? pr.grad : 1.0;
         const V3 pb = cb - nb * (R - 0.5 * std::max(h.delta, 0.0));
         h.nc = 1;
         h.c[0].Set(0, nb.z * pb.y - nb.y * pb.z, fr * pb.y - dn * pb.z, E);
         Bend(nb, pb, deep >= 0 ? fw[(size_t)deep] : -1, h.kb, h.ktb);
         h.nh = 0;
         double Hw[3][3] = {};
         bool hOn = false;
         if (pressed)
         {
            const std::vector<RubberContact::PeakTerm> &pt = RubberContact::PeakTerms();
            const RubberContact::PeakTerm &one = RubberContact::OnePeak();
            thread_local GroupStep::HitPeaks pkW;   // (scratch kept per thread: capacity reused)
            int npk = (int)pt.size();
            pkW.Fit(std::max(npk, 1));
            pkW.nOwn = 0;
            for (int j = 0; j < npk; j++)
               pkW[j] = pt[(size_t)j];
            if (npk == 0 && one.s != 0.0)
               pkW[npk++] = one;
            for (int j = 0; j < npk; j++)
            {
               pkW[j].n = toW(pkW[j].n);
               pkW[j].t = toW(pkW[j].t);
               pkW[j].own = -1;
            }
            const double gm[3] = { -h.n.x * h.grad, -h.n.y * h.grad, -h.n.z * h.grad };
            hOn = npk > 0 && h.grad > 0.0 && GroupStep::PeakHessian(pkW, npk, gm, Hw);
         }
         else
         {
            V3 t;   // (body frame)
            double r = 0.0;
            if (deep >= NR && deep < NR + NE)   // an edge (a wire, a plate's edge): its axis where the foot is inside it, else its end (a point)
            {
               const CoreSurf::EdgeFeat &ef = ft.edges[(size_t)(deep - NR)];
               const V3 &a = o.vtx[(size_t)ef.v0], ab = o.vtx[(size_t)ef.v1] - a;
               const double L2 = ab.Dot(ab), sf = L2 > 0.0 ? (cb - a).Dot(ab) / L2 : 0.0;
               r = (cb - RubberContact::SegNearest(a, o.vtx[(size_t)ef.v1], cb)).Length();
               if (sf > 0.0 && sf < 1.0)
                  t = ab * (1.0 / std::sqrt(L2));
            }
            else if (deep >= NR + NE && deep < ft.GrooveBase())   // a corner (a joint, a free end, a plate's corner): a point
               r = (cb - o.vtx[(size_t)ft.corners[(size_t)(deep - NR - NE)]]).Length();
            if (r > 1e-12)
            {
               const V3 tw = toW(t);
               const double n[3] = { h.n.x, h.n.y, h.n.z }, a[3] = { tw.x, tw.y, tw.z };
               for (int p = 0; p < 3; p++)
                  for (int qq = 0; qq < 3; qq++)
                     Hw[p][qq] = -((p == qq ? 1.0 : 0.0) - n[p] * n[qq] - a[p] * a[qq]) / r;
            }
            hOn = true;
         }
         if (hOn)
         {
            GroupStep::TurnHess(Hw, h.n, h.grad, E, V3(), toW(cb), h.hs);   // (c - A = the body-frame centre turned to world)
            GroupStep::NormalSlope(h, 4);
            const double lev = R - 0.5 * std::max(h.delta, 0.0), gq = h.c[0].slope * h.grad;
            for (int p = 0; p < 4; p++)
            {
               V3 dp = V3(h.tn[0][p], h.tn[1][p], h.tn[2][p]) * -lev;
               if (p < 3)
                  dp = dp + V3(p == 0 ? 1.0 : 0.0, p == 1 ? 1.0 : 0.0, p == 2 ? 1.0 : 0.0);
               if (h.delta > 0.0)
                  dp = dp + h.n * (0.5 * (p == 0 ? -h.n.x * h.grad : p == 1 ? -h.n.y * h.grad : p == 2 ? -h.n.z * h.grad : gq));
               const V3 dV = E.Cross(dp);
               h.tv[0][0][p] = dV.x; h.tv[0][1][p] = dV.y; h.tv[0][2][p] = dV.z;
               h.tw[0][0][p] = h.tw[0][1][p] = h.tw[0][2][p] = 0.0;
            }
            h.nh = 4;
         }
         bool faces = false;   // (a plate face or a shared line among the read's ids: today's 'faces', no patches)
         if (ids != nullptr)
         {
            for (const int x : *ids)
            {
               const int f = heldIds ? x >> 2 : x;
               faces = faces || f < NR || (f < NR + NE && ft.IsLine(f - NR));
            }
         }
         else
            faces = ft.plate;
         const RubberContact::PatchPieceList &pl = RubberContact::PatchPieces();
         h.npat = 0;
         h.npc = 0;
         if (pressed && !faces && !plist.empty() && pl.off.size() == plist.size() + 1)
         {
            const int npat = (int)plist.size(), m = (int)pl.id.size();
            h.npat = npat;
            h.pat.Fit(npat);
            h.npc = m;
            h.pc.Fit(m);
            h.pd.Fit(m);
            for (int j = 0; j < m; j++)
            {
               h.pc[j] = pl.id[(size_t)j];
               h.pd[j] = pl.pd.size() == pl.id.size() ? pl.pd[(size_t)j] : RubberContact::PieceData();
            }
            for (int p = 0; p < npat; p++)
            {
               GroupStep::HitPatch &P = h.pat[p];
               const TubeProbe &t = plist[(size_t)p];
               P.p0 = pl.off[(size_t)p];
               P.pn = pl.off[(size_t)p + 1] - pl.off[(size_t)p];
               P.d = t.overlap ? t.delta : -1.0;
               P.n = toW(t.normal);
               P.grad = t.grad;
               const int df = featOf(t.seg), bW = df >= 0 ? fw[(size_t)df] : -1;
               P.gk = bW >= 0 ? 1 : 2;
               P.ga = bW >= 0 ? wires[(size_t)bW].a : V3();
               P.gb = bW >= 0 ? wires[(size_t)bW].b : V3();
               P.gc = nullptr;
               P.ktW = P.ktS = 0.0;
               P.ktG = -1;
            }
         }
         // the step-start entries (FeatureStepPieces: each feature not pressed whose nearest point is its own, its gap and normal; the ridges and passes about to let go), each with
         // its column slope (HitEntryOf: the frame's turn applies to an entry too)
         thread_local RubberContact::RidgeStart rs;
         thread_local std::vector<int> eid;
         thread_local std::vector<RubberContact::StepPiece> ent;
         rs.pieces.Clear();
         rs.passes.clear();
         if (pressed && pl.off.size() == plist.size() + 1)
         {
            rs.pieces.off.assign(pl.off.begin(), pl.off.end());
            rs.pieces.id.assign(pl.id.begin(), pl.id.end());
            rs.passes.assign(RubberContact::PeakTerms().begin(), RubberContact::PeakTerms().end());
         }
         const std::vector<int> *eids = ids;
         if (heldIds && ids != nullptr)
         {
            eid.clear();
            for (const int x : *ids)
               if ((x & 3) != CoreSurf::kHeldHump)
                  eid.push_back(x >> 2);
            eids = &eid;
         }
         CoreSurf::FeatureStepPiecesShared(o, R, cb, pr.seg, rs, eids, ent);
         for (const RubberContact::StepPiece &e : ent)
         {
            if (e.d > 0.0)
               continue;
            h.en.Fit(h.ne + 1);
            HitEntryOf(h.en[h.ne++], e.d, e.n, cb, R, dn, fr);
         }
         TableLastDeep() = deep;
         if (ProbeNoteOn())
            snprintf(probeNote, sizeof probeNote, "table nodes %s feature %d -> depth %.4g um n (%.3f %.3f %.3f) slope %.4g patches %d entries %d", pressed ? "pressed" : "open", deep,
                     h.delta * 1e6, nb.x, nb.y, nb.z, h.c[0].slope * h.grad, h.npat, h.ne);
      }
      // a feature's surface distance from p (CycleMisses, check mode): a region where it holds p's foot (else its outline's edges answer), an edge's segment, a corner's point, less
      // its rounding
      static double TableDist(const CoreSurf::Object &o, const int i, const V3 &p)
      {
         const CoreSurf::Features &ft = o.feat;
         const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
         if (i < NR)
            return CoreSurf::RegionHolds(o, i, p) ? std::fabs(ft.regions[(size_t)i].n.Dot(p) - ft.regions[(size_t)i].d) - ft.Round(i) : INFINITY;
         if (i < NR + NE)
            return SegDist(o.vtx[(size_t)ft.edges[(size_t)(i - NR)].v0], o.vtx[(size_t)ft.edges[(size_t)(i - NR)].v1], p) - ft.Round(i);
         return (p - o.vtx[(size_t)ft.corners[(size_t)(i - NR - NE)]]).Length() - ft.Round(i);
      }
      // VPX_TUBE_TABLE_CHECK=1 (build 3, diagnostics only): a full read's table answer h beside today's (ProbeBars over every piece of the side, hT) by class: 0 wire one node,
      // 1 wire several, 2 wire open (neither presses: the nearest's gap), 3 plate (a side with a plate face or a shared line: different by design, counted apart), 4 press differs,
      // 5 the table's 'not there' (none listed and the room at least R: delta -1, the far test reads the floor; not compared).
      // Differences: depth, reff over 1e-12 R; normal, grad over 1e-12; column slope over 1e-12 R; kb over 1e-12 relative. Running totals at 1, 2, 4, ... reads, worst per class,
      // the plate's worst depth difference with one example
      void TableCheck(const int surface, const V3 &cb, const double R, const Hit &hT, const Hit &h) const
      {
         struct Stats
         {
            std::mutex m;
            long long reads = 0, cls[6] = {}, diff[6] = {};
            double worst[6] = {};
            char ex[240] = "";
         };
         static Stats s;
         const CoreSurf::Features &ft = tables[(size_t)surface].feat;
         const bool plate = ft.plate;
         const bool pT = hT.delta > 0.0, pN = h.delta > 0.0;
         const int cls = h.delta == -1.0 && TableLastDeep() < 0 ? 5 : pT != pN ? 4 : plate ? 3 : !pN ? 2 : RubberContact::PeakTerms().empty() && RubberContact::OnePeak().s != 0.0 ? 0 : 1;
         double w = std::fabs(h.delta - hT.delta) / R;
         w = std::max(w, (h.n - hT.n).Length());
         if (pN && pT)
         {
            w = std::max(w, std::fabs(h.reff - hT.reff) / R);
            w = std::max(w, std::fabs(h.grad - hT.grad));
            w = std::max(w, std::fabs(h.c[0].slope - hT.c[0].slope) / R);
            w = std::max(w, std::fabs(h.kb - hT.kb) / std::max(std::fabs(hT.kb), 1e-300));
         }
         if (cls == 5 || (!pN && !pT && !(hT.delta > -1e9)))
            w = 0.0;   // (the table's 'not there', or today's no piece found: no gap to compare)
         const std::lock_guard<std::mutex> lk(s.m);
         const long long n = ++s.reads;
         s.cls[cls]++;
         if (w > 1e-12)
         {
            s.diff[cls]++;
            if (w > s.worst[cls])
            {
               s.worst[cls] = w;
               if (cls == 3)
                  snprintf(s.ex, sizeof s.ex, "side %d cb (%.3f %.3f %.3f) mm: today depth %.4g um n (%.3f %.3f %.3f), table %.4g um n (%.3f %.3f %.3f) deepest feature %c%d", surface,
                           cb.x * 1e3, cb.y * 1e3, cb.z * 1e3, hT.delta * 1e6, hT.n.x, hT.n.y, hT.n.z, h.delta * 1e6, h.n.x, h.n.y, h.n.z,
                           CoreSurf::FeatKind(tables[(size_t)surface], TableLastDeep()), TableLastDeep());
            }
         }
         if ((n & (n - 1)) == 0)
         {
            static const char *const nm[6] = { "wire one node", "wire several", "wire open", "plate", "press differs", "table not there (not compared)" };
            std::string o = "Tube table check (build 3, hinge sides): reads " + std::to_string(n);
            for (int k = 0; k < 6; k++)
            {
               char b[160];
               snprintf(b, sizeof b, "; %s %lld (differences > 1e-12 %lld, worst %.3g)", nm[k], s.cls[k], s.diff[k], s.worst[k]);
               o += b;
            }
            o += std::string("; plate worst example: ") + s.ex;
            PLOGI << o;
         }
      }

      // The per-patch friction on a wire shape (P3, to-do 1.33; runs/2026-11-23-hinge-patch q0..q4): ProbeBars' patches, their geometry in the body frame (the frame of
      // RestCentre: FrictionGroups' plane and link windows compare there). A shape with plate faces writes none (plates unchanged)
      // the ball's centre in the body frame at angle q + dq (the probe's own cb): the rest frame of the patch geometry (Shape::RestCentre)
      V3 BodyCentre(const V3 &c, const double dq) const
      {
         const double th = q + dq;
         const V3 dn = Down(th), fr = Front(th), rel = c - A;
         return V3(rel.Dot(E), rel.Dot(dn), rel.Dot(fr));
      }
      // link_windows (rule T) on a wire shape (P3 code 2): c0b -> c1b the ball's centre in the body frame at the step's start and end (RestCentre), taken straight between (the chord
      // of the true body-frame path, which the turn bends). The static tubes' kit: each joint within reach R + rho (the wire's radius)
      // of the segment links it to each wire it joins (RubberContact::LinkWinPt), ids as the probe's (piece index in the side's list)
      void LinkWindows(const int surface, const V3 &c0b, const V3 &c1b, const double R, std::vector<RubberContact::LinkWindow> &out) const
      {
         out.clear();
         BuildJoints();
         if (surface < 0 || surface >= (int)pieces.size() || R <= 0.0)
            return;
         const V3 m = c1b - c0b;
         if (TableOn())   // build 3: the side table's joint corners (their edges bare wires) to their wires, ids as the read's (kFeatPiece + feature id)
         {
            const CoreSurf::Object &o = tables[(size_t)surface];
            const CoreSurf::Features &ft = o.feat;
            const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
            for (int k = 0; k < (int)ft.corners.size(); k++)
            {
               const int x0 = ft.links.cOff[(size_t)k], x1 = ft.links.cOff[(size_t)k + 1];
               if (x0 >= x1 || ft.edges[(size_t)(ft.links.cEdge[(size_t)x0] - NR)].ra >= 0)
                  continue;   // (a plate's corner: none, as today)
               double t0, t1;
               if (!RubberContact::LinkWinPt(c0b, m, o.vtx[(size_t)ft.corners[(size_t)k]], R + rho, t0, t1))
                  continue;
               for (int x = x0; x < x1; x++)
                  out.push_back({ CoreSurf::kFeatPiece + NR + NE + k, CoreSurf::kFeatPiece + ft.links.cEdge[(size_t)x], t0, t1 });
            }
            return;
         }
         const std::vector<Piece> &ps = pieces[(size_t)surface];
         for (int id = 0; id < (int)ps.size(); id++)
         {
            if (ps[(size_t)id].kind != 1)
               continue;
            const Joint &j = joints[(size_t)ps[(size_t)id].i];
            double t0, t1;
            if (!RubberContact::LinkWinPt(c0b, m, j.v, R + rho, t0, t1))
               continue;
            for (const int w : j.over)
               out.push_back({ id, w, t0, t1 });
         }
      }

      // ---- the body's terms ----
      double Viscous() const override { return cViscous; }
      double StoredEnergy(const double th) const override
      {
         double e = GravV(th);
         const double x = th - aBlade;
         if (kBlade > 0.0 && x > 0.0)
            e += 0.5 * kBlade * x * x;
         for (const HingeBody::Cam &cm : cams)
            e += cm.V(cm.Delta(th));
         return e;
      }
      double StoredForce(const double th) const override
      {
         double tau = -GravVp(th);
         const double x = th - aBlade;
         if (kBlade > 0.0 && x > 0.0)
            tau -= kBlade * x;
         for (const HingeBody::Cam &cm : cams)
            tau += cm.F(cm.Delta(th)) * cm.r * std::sin(th - cm.phase);
         return tau;
      }
      double StoredChord(const double th, const double dq, const double h, double &slope, double &lossF, double &lossSlope) const override
      {
         // gravity: closed form, no cancellation (sin a - sin b = 2 cos((a + b) / 2) sin((a - b) / 2))
         const double half = 0.5 * dq, thm = th + half, sinc = std::fabs(half) > 1e-4 ? std::sin(half) / half : 1.0 - half * half / 6.0;
         double chord = GravVp(thm) * sinc;
         slope = 0.5 * GravVpp(thm);
         lossF = lossSlope = 0.0;
         if (kBlade > 0.0)
         {
            // the linear spring's chord in closed form, k (x0 + dq / 2), while both ends are past the free angle: (V1 - V0) / dq with x1 = x0 + dq loses ulp(x0) / dq to rounding,
            // which froze the solve of a ball resting on a wire switch (dq ~ 1e-12 rad). Across the free angle one end is 0, so the difference form has no cancellation.
            const double x0 = th - aBlade, x1 = x0 + dq;
            if (x0 > 0.0 && x1 > 0.0)
               chord += kBlade * (x0 + 0.5 * dq);
            else if (x0 > 0.0 || x1 > 0.0)
            {
               const double a0 = std::max(x0, 0.0), a1 = std::max(x1, 0.0);
               chord += 0.5 * kBlade * (a1 * a1 - a0 * a0) / dq;
            }
            if (x0 > 0.0 || x1 > 0.0)
               slope += 0.5 * kBlade;
         }
         for (const HingeBody::Cam &cm : cams)
         {
            const double d0 = cm.Delta(th), d1 = cm.Delta(th + dq);
            if (d0 <= 0.0 && d1 <= 0.0)
               continue;
            const double sn = std::sin(thm - cm.phase), ddt = -cm.r * sn;   // d delta / d theta at mid-step
            const double dd = ddt * sinc;                                    // (d1 - d0) / dq in closed form (cos a - cos b = -2 sin((a + b) / 2) sin((a - b) / 2))
            const double Fm = cm.F(std::max(0.5 * (d0 + d1), 0.0));
            chord += cm.MeanF(d0, d1) * dd;
            slope += 0.5 * (cm.k + (cm.F0 > 0.0 ? cm.F0 / cm.rampM : 0.0)) * ddt * ddt;
            if (cm.c > 0.0)
            {
               // the damper on the part of the move inside the zone: continuous in the move, and its work has one sign; never pulling.
               // Inside the zone at both ends the move in it is dd dq (closed form); entering or leaving, one end is 0 (no cancellation)
               const bool in = d0 > 0.0 && d1 > 0.0;
               const double p0 = std::max(d0, 0.0), p1 = std::max(d1, 0.0), dp = in ? dd * dq : p1 - p0;
               double Fd = cm.c * dp / h;
               if (Fd < -Fm)
                  Fd = -Fm;
               if (std::fabs(dq) > 1e-12)
               {
                  lossF += Fd * (in ? dd : dp / dq);
                  lossSlope += cm.c * ddt * ddt / h;
               }
            }
         }
         return chord;
      }
      double FrictionLimit(const double th, const double om, const V3 &ballForce) const override { return muPivot * rPin * PinLoad(th, om, ballForce); }
      // its slope on the ball force: |pin| with pin = P (-m om^2 rcm - (m g + F)), P across the axis, so d|pin| / dF = -pin / |pin| (pin already across the axis)
      V3 FrictionLimitSlope(const double th, const double om, const V3 &ballForce) const override
      {
         const V3 pin = PinVector(th, om, ballForce);
         const double L = pin.Length();
         return L > 0.0 ? pin * (-muPivot * rPin / L) : V3();
      }
      // the pin on its hole wall: Mindlin's sideways spring 8 G* a of the Hertz patch, times r^2 (steel on steel, E* 115 GPa, G* 23.8 GPa)
      double PinStiffness(const double th, const double om, const V3 &ballForce) const override
      {
         const double N = PinLoad(th, om, ballForce), a = std::cbrt(3.0 * N * rPin / (4.0 * 115e9));
         return 8.0 * 23.8e9 * a * rPin * rPin;
      }
      // its slope on the ball force: K ~ N^(1/3), so dK/dN = K / (3 N), with dN / dF = -pin / |pin| (as FrictionLimitSlope)
      V3 PinStiffnessSlope(const double th, const double om, const V3 &ballForce) const override
      {
         const V3 pin = PinVector(th, om, ballForce);
         const double L = pin.Length();
         return L > 0.0 ? pin * (-PinStiffness(th, om, ballForce) / (3.0 * L * L)) : V3();
      }
      double PinLoad(const double th, const double om, const V3 &ballForce) const { return PinVector(th, om, ballForce).Length(); }   // the hole's force on the pin, across the axis, N
      V3 PinVector(const double th, const double om, const V3 &ballForce) const
      {
         const V3 cm = mp.Cm(), rcm = Down(th) * cm.y + Front(th) * cm.z, load = g * mp.m + ballForce;
         V3 pin = rcm * (-mp.m * om * om) - load;
         return pin - E * pin.Dot(E);
      }
      void AfterMove() override { UpdateSwitches(); }
      std::string StartNote() const override
      {
         HingeState sv;
         std::memcpy(&sv, SavedState() + sizeof(GroupStep::BodyState), sizeof sv);   // (its second state record)
         char s[200];
         snprintf(s, sizeof s, " switch %d wrapped %.17g g %.17g %.17g %.17g", (int)sv.switchClosed, sv.prevWrapped, sv.g.x, sv.g.y, sv.g.z);
         return BodyPart::StartNote() + s;
      }
      // diagnostics (VPX_GROUP_HISTORY_TRACE): the body's note and the blade's share of the stored energy (uJ)
      std::string HistoryNote() const override
      {
         const double x = q - aBlade;
         char s[120];
         snprintf(s, sizeof s, " blade %.9g uJ switch %d", kBlade > 0.0 && x > 0.0 ? 0.5 * kBlade * x * x * 1e6 : 0.0, (int)switchClosed);
         return BodyPart::HistoryNote() + s;
      }
      // diagnostics (VPX_GROUP_CONTACT_TRACE): the body's note, the blade's share of the stored torque at mid-move
      std::string ContactNote(const double *x, const int off, const double h, const double *Res) const override
      {
         const double qm = q + 0.5 * (NumDof() == 1 ? x[off] : 0.0);
         char s[200];
         snprintf(s, sizeof s, " | blade %.5g (k %.4g a %.4f deg) switch %d", kBlade > 0.0 && qm > aBlade ? -kBlade * (qm - aBlade) : 0.0, kBlade, aBlade * 57.29577951308232, (int)switchClosed);
         return BodyPart::ContactNote(x, off, h, Res) + s;
      }

   protected:
      struct Seg { V3 a, b; int surface; V3 m; double half; };   // m, half: its middle and half length (the probe's nearest-first bound)
      mutable char probeNote[480] = "";       // diagnostics (VPX_GROUP_ROUND_TRACE): ProbeSurface's last probe, its pieces (LastProbeNote)
      static bool ProbeNoteOn() { static const bool on = []() { const char *const e = getenv("VPX_GROUP_ROUND_TRACE"); return e != nullptr && atoi(e) != 0; }(); return on; }

   public:
      std::string LastProbeNote() const override { return probeNote; }

   protected:
      void Begin(const V3 &axisPoint, const V3 &front, const V3 &gravity)
      {
         g = gravity;
         mp = HingeBody::MassProps();
         stops.clear();
         cams.clear();
         wires.clear();
         joints.clear();
         jointsBuilt = false;
         tris.clear();
         cand.clear();
         quads.clear();
         lines.clear();
         overlapWarn.clear();
         q = rate = 0.0;
         A = axisPoint;
         N = front / front.Length();
         Z = V3(0.0, 0.0, 1.0);
         E = N.Cross(Z);
         E = E / E.Length();
         N = Z.Cross(E);
         surfaces = 1;
         surfaceNow = 0;
         kBlade = aBlade = 0.0;
         switchClosed = false;
      }
      void AddWire(const V3 &p, const V3 &u, const double lambda, const bool touchable)
      {
         mp.AddWire(p, u, lambda);
         if (touchable)
            wires.push_back({ p, u, surfaceNow, (p + u) * 0.5, 0.5 * (u - p).Length() });
      }
      void AddPlate(const V3 &a, const V3 &b, const V3 &c, const V3 &d, const double sigma)
      {
         mp.AddQuad(a, b, c, d, sigma);
         tris.push_back(RubberContact::MakeSurfaceTri(a, b, c));
         tris.push_back(RubberContact::MakeSurfaceTri(a, c, d));
         Quad qd;
         qd.p[0] = a; qd.p[1] = b; qd.p[2] = c; qd.p[3] = d;
         qd.cand = { (int)tris.size() - 2, (int)tris.size() - 1 };
         quads.push_back(qd);
      }
      // the shape is complete: the faces' list, the body's inertia and reach
      void FinishShape(const double reachM)
      {
         cand.resize(tris.size());
         for (size_t i = 0; i < tris.size(); i++)
            cand[i] = (int)i;
         // the shared lines: two quads with two corners in common (a fold edge, radius halfT); a touchable wire along a quad's edge (the stretch
         // they share, the smaller radius). A wire end lying on a face is not a line: its overlap would count twice, so it is named (overlapWarn).
         lines.clear();
         overlapWarn.clear();
         for (size_t i = 0; i < quads.size(); i++)
         {
            const Quad &qa = quads[i];
            for (size_t j = i + 1; j < quads.size(); j++)
            {
               V3 sh[2];
               int ns = 0;
               for (const V3 &p : qa.p)
                  for (const V3 &o : quads[j].p)
                     if ((p - o).Length() < 1e-9 && ns < 2)
                        sh[ns++] = p;
               if (ns == 2)
                  lines.push_back({ sh[0], sh[1], halfT, (int)i, (int)j, -1 });
            }
            for (const Seg &w : wires)
            {
               const int wi = (int)(&w - wires.data());   // (the line's owner)
               const V3 u = w.b - w.a;
               const double L2 = u.Dot(u);
               if (w.surface != 0 || L2 <= 0.0)
                  continue;
               for (int e = 0; e < 4; e++)
               {
                  const V3 &p = qa.p[e], &o = qa.p[(e + 1) % 4];
                  const double tp = (p - w.a).Dot(u) / L2, to = (o - w.a).Dot(u) / L2;
                  if ((p - w.a - u * tp).Length() > 1e-9 || (o - w.a - u * to).Length() > 1e-9)
                     continue;
                  const double t0 = std::max(0.0, std::min(tp, to)), t1 = std::min(1.0, std::max(tp, to));
                  if ((t1 - t0) * std::sqrt(L2) > 1e-9)
                     lines.push_back({ w.a + u * t0, w.a + u * t1, std::min(rho, halfT), (int)i, -1, wi });
               }
            }
         }
         for (const Seg &w : wires)
            for (const V3 &v : { w.a, w.b })
               for (const Quad &qd : quads)
               {
                  if (w.surface != 0)
                     continue;
                  BallSI pt;
                  pt.R = 0.0;
                  const TubeProbe pr = RubberContact::ProbeTriangles(pt, tris, qd.cand, halfT, v, halfT);
                  if (pr.seg < 0 || pr.dist >= rho + halfT)
                     continue;
                  bool onLine = false;
                  for (const Line &l : lines)
                  {
                     const V3 lu = l.b - l.a;
                     const double s = std::min(std::max((v - l.a).Dot(lu) / std::max(lu.Dot(lu), 1e-300), 0.0), 1.0);
                     onLine = onLine || (v - l.a - lu * s).Length() < 1e-9;
                  }
                  if (!onLine)
                  {
                     char s[200];
                     snprintf(s, sizeof s, "a wire end at (%.2f %.2f %.2f) mm is %.3f mm from a plate face: their overlap counts twice", v.x * 1e3, v.y * 1e3, v.z * 1e3, pr.dist * 1e3);
                     overlapWarn = s;
                  }
               }
         mass = mp.I;
         reach = reachM;
      }
      // the ball contact law: steel on steel (E* of the pair in the law's single-body form), restitution of the part at 1 m/s on a fixed surface
      void SetContactLaw(const double elasticity, const double friction, const BallSI &b)
      {
         rp = RubberParams();
         rp.nu = 0.3;
         rp.eMpa = GroupStep::kSteelEstar * (1.0 - 0.3 * 0.3) * 1e-6;
         rp.betaLayer = 0.0;
         rp.mu = friction;
         rp.twist = true;
         rp.tanDelta = 0.0;
         rp.normalLoss = false;
         rp.gammaKK = RubberContact::CalibrateKK(rp, b.R, b.m, 1.0, std::min(0.99, std::max(0.05, elasticity)));
      }
      std::vector<Seg> wires;
      struct Joint { V3 v; int surface, weight; std::vector<int> over; };   // a point shared by weight + 1 touchable pieces of one side (a free wire end: weight 0);
                                                                          // over: those pieces' ids in the side's list
      mutable std::vector<Joint> joints;
      mutable bool jointsBuilt = false;
      void BuildJoints() const
      {
         if (jointsBuilt)
            return;
         jointsBuilt = true;
         joints.clear();
         for (const Seg &w : wires)
            for (const V3 &v : { w.a, w.b })
            {
               int m = 0;
               for (const Seg &o : wires)
                  if (o.surface == w.surface && ((o.a - v).Length() < 1e-9 || (o.b - v).Length() < 1e-9))
                     m++;
               bool known = false;
               for (const Joint &j : joints)
                  known = known || (j.surface == w.surface && (j.v - v).Length() < 1e-9);
               if (m >= 1 && !known)   // (a free wire end is a point piece too, weight 0: ProbeBars' end node)
                  joints.push_back({ v, w.surface, m - 1 });
            }
         // the pieces of each side in their order: wires, joints, then (side 0) the faces' quads and shared lines. Each with a ball's
         // distance bound: its middle m, half its extent, its own radius rr (the ball touches it only within R + rr + half of m)
         pieces.assign((size_t)std::max(surfaces, 1), std::vector<Piece>());
         for (int sf = 0; sf < surfaces; sf++)
         {
            std::vector<Piece> &ps = pieces[(size_t)sf];
            for (int i = 0; i < (int)wires.size(); i++)
               if (wires[i].surface == sf)
                  ps.push_back({ 0, i, wires[i].m, wires[i].half, rho });
            for (int i = 0; i < (int)joints.size(); i++)
               if (joints[i].surface == sf)
               {
                  ps.push_back({ 1, i, joints[i].v, 0.0, rho });
                  for (int id = 0; id < (int)ps.size(); id++)   // (the wires come first in the list: the ones with an end on this joint)
                     if (ps[(size_t)id].kind == 0)
                     {
                        const Seg &w = wires[(size_t)ps[(size_t)id].i];
                        if ((w.a - joints[i].v).Length() < 1e-9 || (w.b - joints[i].v).Length() < 1e-9)
                           joints[i].over.push_back(id);
                     }
               }
            if (sf != 0)
               continue;
            for (int i = 0; i < (int)quads.size(); i++)
            {
               const Quad &qd = quads[i];
               const V3 m = (qd.p[0] + qd.p[1] + qd.p[2] + qd.p[3]) * 0.25;
               double half = 0.0;
               for (const V3 &c : qd.p)
                  half = std::max(half, (c - m).Length());
               ps.push_back({ 2, i, m, half, halfT });
            }
            for (int i = 0; i < (int)lines.size(); i++)
               ps.push_back({ 3, i, (lines[i].a + lines[i].b) * 0.5, 0.5 * (lines[i].b - lines[i].a).Length(), lines[i].r });
         }
         // level_stiffness (P3 code 2): each piece's merge-tree neighbours from the joints' over lists (a wire: the joints at its ends; a joint: its first two wires; kNoPiece none)
         pieceNb.assign(pieces.size(), std::vector<std::array<int, 2>>());
         for (size_t sf = 0; sf < pieces.size(); sf++)
         {
            const std::vector<Piece> &ps = pieces[sf];
            std::vector<std::array<int, 2>> &nbs = pieceNb[sf];
            nbs.assign(ps.size(), { RubberContact::PatchPieceList::kNoPiece, RubberContact::PatchPieceList::kNoPiece });
            for (int id = 0; id < (int)ps.size(); id++)
               if (ps[(size_t)id].kind == 1)
                  for (const int w : joints[(size_t)ps[(size_t)id].i].over)
                  {
                     std::array<int, 2> &a = nbs[(size_t)w], &b = nbs[(size_t)id];
                     (a[0] == RubberContact::PatchPieceList::kNoPiece ? a[0] : a[1]) = id;
                     if (b[0] == RubberContact::PatchPieceList::kNoPiece)
                        b[0] = w;
                     else if (b[1] == RubberContact::PatchPieceList::kNoPiece)
                        b[1] = w;
                  }
         }
         // ProbeBars: each wire's tube data (TubeSegNode's), each side's static node links by piece id (a wire and each point at its ends; a shared line and its
         // two owners, quad and quad or quad and wire) and each wire piece's two end points (the link between them where the wire has no pressed foot, BarsTube's)
         barPairs.assign(pieces.size(), std::vector<std::pair<int, int>>());
         wireEnds.assign(pieces.size(), std::vector<std::array<int, 2>>());
         wirePre.clear();
         wirePre.resize(wires.size());
         for (size_t i = 0; i < wires.size(); i++)
         {
            const V3 pts[2] = { wires[i].a, wires[i].b };
            RubberContact::BuildTubePre(wirePre[i], pts, 2);
         }
         for (size_t sf = 0; sf < pieces.size(); sf++)
         {
            const std::vector<Piece> &ps = pieces[sf];
            std::vector<std::pair<int, int>> &pr = barPairs[sf];
            std::vector<std::array<int, 2>> &we = wireEnds[sf];
            we.assign(ps.size(), { -1, -1 });
            std::vector<int> quadId(quads.size(), -1), wireId(wires.size(), -1);
            for (int id = 0; id < (int)ps.size(); id++)
            {
               if (ps[(size_t)id].kind == 0)
                  wireId[(size_t)ps[(size_t)id].i] = id;
               else if (ps[(size_t)id].kind == 2)
                  quadId[(size_t)ps[(size_t)id].i] = id;
            }
            for (int id = 0; id < (int)ps.size(); id++)
            {
               if (ps[(size_t)id].kind == 1)
               {
                  for (const int w : joints[(size_t)ps[(size_t)id].i].over)
                  {
                     pr.emplace_back(w, id);
                     const Seg &sw = wires[(size_t)ps[(size_t)w].i];
                     const V3 &v = joints[(size_t)ps[(size_t)id].i].v;
                     if ((sw.a - v).Length() < 1e-9)
                        we[(size_t)w][0] = id;
                     if ((sw.b - v).Length() < 1e-9)
                        we[(size_t)w][1] = id;
                  }
               }
               else if (ps[(size_t)id].kind == 3)
               {
                  const Line &l = lines[(size_t)ps[(size_t)id].i];
                  const int oa = l.qa >= 0 ? quadId[(size_t)l.qa] : -1, ob = l.qb >= 0 ? quadId[(size_t)l.qb] : l.w >= 0 ? wireId[(size_t)l.w] : -1;
                  if (oa >= 0)
                     pr.emplace_back(oa, id);
                  if (ob >= 0)
                     pr.emplace_back(ob, id);
               }
            }
         }
         BuildTables();
         // part finder: the bounding radius about A (body coordinates are about A), from each piece's core as built
         boundR = 0.0;
         for (size_t sf = 0; sf < pieces.size(); sf++)
            for (const Piece &pc : pieces[sf])
            {
               double fp = 0.0;
               if (pc.kind == 0)
                  fp = std::max(wires[(size_t)pc.i].a.Length(), wires[(size_t)pc.i].b.Length());
               else if (pc.kind == 1)
                  fp = joints[(size_t)pc.i].v.Length();
               else if (pc.kind == 2)
                  for (int e = 0; e < 4; e++)
                     fp = std::max(fp, quads[(size_t)pc.i].p[e].Length());
               else
                  fp = std::max(lines[(size_t)pc.i].a.Length(), lines[(size_t)pc.i].b.Length());
               boundR = std::max(boundR, fp + pc.rr);
            }
      }
      // build 3 (runs/2026-12-13-lead29/brief_b3.md, trace.md 5): each side's shape table in the body frame, from its pieces (BuildJoints), once at load. Ids: regions (the side's
      // plate quads, piece order), edges (its wires, piece order: bare edges rounded rho, as a rubber's segments; then each quad's outline a -> b -> c -> d -> a rounded halfT; then
      // its shared lines, rounded l.r, read in their hump role, owners the quads' regions or the wire's edge), corners (its joints and free ends, joint order, rounded rho, linked to
      // their wires in list order; then each quad's four corners rounded halfT, linked to their two outline edges). Each quad is a two-sided region rounded halfT (S = R + halfT - |h|)
      // with its own outline: no triangles, no diagonal (user Q5). Per edge the tube's along-size data of its two points (BuildTubePre, as a rubber's), per region its plain
      // geometry (RegionShape), per feature its merge-tree neighbours (today's pieceNb) and its wire (featWire); the box tree over every feature. Cost in tableMs
      void BuildTables() const
      {
         const auto t0 = std::chrono::steady_clock::now();
         tables.clear();
         tables.resize(pieces.size());
         featWire.assign(pieces.size(), std::vector<int>());
         for (size_t sf = 0; sf < pieces.size(); sf++)
         {
            const std::vector<Piece> &ps = pieces[sf];
            CoreSurf::Object &o = tables[sf];
            CoreSurf::Features &ft = o.feat;
            o.name = "hinge side " + std::to_string(sf);
            o.kind = "hinge part";
            o.mesh = false;
            std::vector<int> wP, jP, qP, lP;   // (piece ids by kind, in list order)
            for (int id = 0; id < (int)ps.size(); id++)
               (ps[(size_t)id].kind == 0 ? wP : ps[(size_t)id].kind == 1 ? jP : ps[(size_t)id].kind == 2 ? qP : lP).push_back(id);
            const int NW = (int)wP.size(), NJ = (int)jP.size(), NQ = (int)qP.size(), NL = (int)lP.size();
            const int NR = NQ, NE = NW + 4 * NQ + NL, NC = NJ + 4 * NQ;
            o.vtx.clear();
            for (const int j : jP)
               o.vtx.push_back(joints[(size_t)ps[(size_t)j].i].v);
            for (const int qd : qP)
               for (const V3 &p : quads[(size_t)ps[(size_t)qd].i].p)
                  o.vtx.push_back(p);
            for (const int l : lP)
            {
               o.vtx.push_back(lines[(size_t)ps[(size_t)l].i].a);
               o.vtx.push_back(lines[(size_t)ps[(size_t)l].i].b);
            }
            const auto jointVtx = [&](const V3 &v) {   // (a wire end's joint: BuildJoints' 1e-9 weld)
               for (int k = 0; k < NJ; k++)
                  if ((o.vtx[(size_t)k] - v).Length() < 1e-9)
                     return k;
               return -1;
            };
            ft.regions.resize((size_t)NR);
            for (int k = 0; k < NQ; k++)
            {
               const Quad &qd = quads[(size_t)ps[(size_t)qP[(size_t)k]].i];
               CoreSurf::Region &rg = ft.regions[(size_t)k];
               V3 nrm = (qd.p[2] - qd.p[0]).Cross(qd.p[3] - qd.p[1]);
               nrm = nrm / nrm.Length();
               rg.n = nrm;
               rg.d = nrm.Dot(qd.p[0]);
               CoreSurf::Basis(rg.n, rg.e1, rg.e2);
               const int b = NJ + 4 * k;
               rg.loops.assign(1, std::vector<int> { b, b + 1, b + 2, b + 3 });
               rg.lo = rg.hi = qd.p[0];
               for (const V3 &p : qd.p)
               {
                  rg.lo = V3(std::min(rg.lo.x, p.x), std::min(rg.lo.y, p.y), std::min(rg.lo.z, p.z));
                  rg.hi = V3(std::max(rg.hi.x, p.x), std::max(rg.hi.y, p.y), std::max(rg.hi.z, p.z));
               }
            }
            ft.edges.assign((size_t)NE, CoreSurf::EdgeFeat());
            ft.line.assign((size_t)NE, 0);
            ft.lineOwn.assign((size_t)NE, { -1, -1 });
            for (int k = 0; k < NW; k++)
            {
               const Seg &w = wires[(size_t)ps[(size_t)wP[(size_t)k]].i];
               ft.edges[(size_t)k].v0 = jointVtx(w.a);
               ft.edges[(size_t)k].v1 = jointVtx(w.b);
            }
            for (int k = 0; k < NQ; k++)
               for (int e = 0; e < 4; e++)
               {
                  CoreSurf::EdgeFeat &ef = ft.edges[(size_t)(NW + 4 * k + e)];
                  ef.v0 = NJ + 4 * k + e;
                  ef.v1 = NJ + 4 * k + (e + 1) % 4;
                  ef.ra = k;
                  ef.na = ft.regions[(size_t)k].n;
               }
            for (int k = 0; k < NL; k++)
            {
               const int e = NW + 4 * NQ + k;
               const Line &l = lines[(size_t)ps[(size_t)lP[(size_t)k]].i];
               ft.edges[(size_t)e].v0 = NJ + 4 * NQ + 2 * k;
               ft.edges[(size_t)e].v1 = NJ + 4 * NQ + 2 * k + 1;
               ft.line[(size_t)e] = 1;
               const auto regionOf = [&](const int quad) {
                  for (int x = 0; x < NQ; x++)
                     if (ps[(size_t)qP[(size_t)x]].i == quad)
                        return x;
                  return -1;
               };
               int wEdge = -1;
               for (int x = 0; x < NW && l.w >= 0; x++)
                  if (ps[(size_t)wP[(size_t)x]].i == l.w)
                     wEdge = NR + x;
               ft.lineOwn[(size_t)e] = { l.qa >= 0 ? regionOf(l.qa) : -1, l.qb >= 0 ? regionOf(l.qb) : wEdge };
            }
            ft.freeEdges = NW;
            ft.corners.resize((size_t)NC);
            for (int k = 0; k < NC; k++)
               ft.corners[(size_t)k] = k;   // (joints' points first, then the quads' corners: corner k is vertex k)
            CoreSurf::FeatLinks &L = ft.links;
            L.cOff.assign(1, 0);
            L.cEdge.clear();
            for (int k = 0; k < NJ; k++)
            {
               for (const int w : joints[(size_t)ps[(size_t)jP[(size_t)k]].i].over)   // (its wires in list order; a wire piece id is its edge index: wires first)
                  L.cEdge.push_back(NR + w);
               L.cOff.push_back((int)L.cEdge.size());
            }
            for (int k = 0; k < NQ; k++)
               for (int e = 0; e < 4; e++)
               {
                  L.cEdge.push_back(NR + NW + 4 * k + (e + 3) % 4);
                  L.cEdge.push_back(NR + NW + 4 * k + e);
                  L.cOff.push_back((int)L.cEdge.size());
               }
            L.vCorner.assign(o.vtx.size(), -1);
            for (int k = 0; k < NC; k++)
               L.vCorner[(size_t)ft.corners[(size_t)k]] = NR + NE + k;
            L.vEdge.assign(o.vtx.size(), -1);
            L.tA.assign((size_t)NE, V3());
            L.tB.assign((size_t)NE, V3());
            L.tG.assign((size_t)NE, V3());
            L.gEdge.assign((size_t)NE, -1);
            L.gCorner.assign((size_t)NC, -1);
            for (int k = 0; k < NQ; k++)   // (a plate edge's t: in its region's plane, normal to it, into the quad)
            {
               const V3 mid = (o.vtx[(size_t)(NJ + 4 * k)] + o.vtx[(size_t)(NJ + 4 * k + 1)] + o.vtx[(size_t)(NJ + 4 * k + 2)] + o.vtx[(size_t)(NJ + 4 * k + 3)]) * 0.25;
               for (int e = 0; e < 4; e++)
               {
                  const CoreSurf::EdgeFeat &ef = ft.edges[(size_t)(NW + 4 * k + e)];
                  V3 t = ft.regions[(size_t)k].n.Cross(o.vtx[(size_t)ef.v1] - o.vtx[(size_t)ef.v0]);
                  t = t / t.Length();
                  if ((mid - o.vtx[(size_t)ef.v0]).Dot(t) < 0.0)
                     t = t * -1.0;
                  L.tA[(size_t)(NW + 4 * k + e)] = t;
               }
            }
            L.built = true;
            const int N = ft.Count();
            ft.round.assign((size_t)N, 0.0);
            for (int i = 0; i < N; i++)
            {
               const int e = i - NR, k = i - NR - NE;
               ft.round[(size_t)i] = i < NR ? halfT : e < NW ? rho : e < NW + 4 * NQ ? halfT : e < NE ? lines[(size_t)ps[(size_t)lP[(size_t)(e - NW - 4 * NQ)]].i].r : k < NJ ? rho : halfT;
               ft.roundMax = std::max(ft.roundMax, ft.round[(size_t)i]);
            }
            ft.bend.assign((size_t)NE, CoreSurf::Features::EdgeBend());
            for (int e = 0; e < NE; e++)   // (each edge a two-point tube: ProbeTube's law over its own points, as a rubber's segment)
            {
               const V3 pts[2] = { o.vtx[(size_t)ft.edges[(size_t)e].v0], o.vtx[(size_t)ft.edges[(size_t)e].v1] };
               RubberContact::TubePre pre;
               RubberContact::BuildTubePre(pre, pts, 2);
               CoreSurf::Features::EdgeBend &bd = ft.bend[(size_t)e];
               bd.k = 0.5 * (pre.kap[0] + pre.kap[1]);
               bd.dnx = pre.dnx[0];
               bd.dny = pre.dny[0];
               bd.ok = pre.dnOk[0] != 0;
            }
            ft.shapes.resize((size_t)NR);
            for (int k = 0; k < NR; k++)
            {
               CoreSurf::Region &rg = ft.regions[(size_t)k];
               CoreSurf::BuildOutline2D(rg, o.vtx);
               RubberContact::RegionShape &sh = ft.shapes[(size_t)k];
               sh.n = rg.n;
               sh.e1 = rg.e1;
               sh.e2 = rg.e2;
               sh.d = rg.d;
               sh.out = &rg.out2;
               sh.over = &rg.over;
            }
            ft.partTable = true;
            ft.plate = NQ > 0 || NL > 0;
            ft.ownerOf.assign((size_t)N, -1);   // (a quad's region, its 4 outline edges and 4 corners: owner the region)
            for (int k = 0; k < NQ; k++)
            {
               ft.ownerOf[(size_t)k] = k;
               for (int e = 0; e < 4; e++)
               {
                  ft.ownerOf[(size_t)(NR + NW + 4 * k + e)] = k;
                  ft.ownerOf[(size_t)(NR + NE + NJ + 4 * k + e)] = k;
               }
            }
            ft.nbOf.assign((size_t)N, { -1, -1 });
            std::vector<int> &fw = featWire[sf];
            fw.assign((size_t)N, -1);
            for (int k = 0; k < NW; k++)
               fw[(size_t)(NR + k)] = ps[(size_t)wP[(size_t)k]].i;
            for (int k = 0; k < NJ; k++)   // (today's pieceNb: a wire its joints in joint order, a joint its first two wires)
            {
               const std::vector<int> &ov = joints[(size_t)ps[(size_t)jP[(size_t)k]].i].over;
               const int c = NR + NE + k;
               if (!ov.empty())
                  fw[(size_t)c] = ps[(size_t)ov[0]].i;
               for (const int w : ov)
               {
                  std::array<int, 2> &a = ft.nbOf[(size_t)(NR + w)], &b = ft.nbOf[(size_t)c];
                  (a[0] < 0 ? a[0] : a[1]) = c;
                  if (b[0] < 0)
                     b[0] = NR + w;
                  else if (b[1] < 0)
                     b[1] = NR + w;
               }
            }
            ft.order.resize((size_t)N);
            for (int i = 0; i < N; i++)
               ft.order[(size_t)i] = i;
            if (N > 0)
               RubberContact::BuildTree(ft.nodes, ft.order, [&o](const int i, V3 &lo, V3 &hi) { CoreSurf::FeatureBox(o, i, lo, hi); }, 0, N, 4);
         }
         CoreSurf::FeatEpoch()++;   // (a region test kept from before this build is not reused)
         tableMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
         int nf = 0;
         for (const CoreSurf::Object &o : tables)
            nf += o.feat.Count();
         PLOGI << "hinge part shape tables (build 3): " << tables.size() << " sides, " << nf << " features, built in " << tableMs << " ms";
      }
      struct Piece { int kind, i; V3 m; double half, rr; };   // kind 0 wire, 1 joint, 2 quad, 3 shared line
      mutable std::vector<std::vector<Piece>> pieces;
      mutable std::vector<std::vector<std::array<int, 2>>> pieceNb;   // per side, per piece: its merge-tree neighbours (BuildJoints; ProbeBars' PieceData)
      mutable double boundR = 0.0;   // part finder: the bounding radius about A (BuildJoints), for the overlap check
      mutable std::vector<std::vector<std::pair<int, int>>> barPairs;   // per side, the static node links by piece id (BuildJoints)
      mutable std::vector<std::vector<std::array<int, 2>>> wireEnds;    // per side, per wire piece, the piece ids of the points at its ends a, b (-1 none)
      mutable std::vector<RubberContact::TubePre> wirePre;             // each wire's tube data (TubeSegNode)
      mutable std::vector<CoreSurf::Object> tables;                     // build 3: per side its shape table in the body frame (BuildTables; read at [Contact] tube_shared_read 1)
      mutable std::vector<std::vector<int>> featWire;                   // build 3: per side, per feature id: its wire (an edge: its own; a joint: its first in list order, today's tie), -1 none
      mutable double tableMs = 0.0;                                     // build 3: the load's cost of the side tables, ms
      double cycQ0 = 0.0, cycLo = 0.0, cycHi = 0.0;   // part finder: the angle at the cycle's start and the ends of its turn range over the cycle (CycleTurn; set every cycle, not kept state)
      static double SegDist(const V3 &a, const V3 &b, const V3 &p)   // point to segment
      {
         const V3 u = b - a;
         const double L2 = u.Dot(u), t = L2 > 0.0 ? std::min(1.0, std::max(0.0, (p - a).Dot(u) / L2)) : 0.0;
         return (p - a - u * t).Length();
      }
      // check mode: the exact distance from p (body coordinates) to a piece's core (a wire's or shared line's segment, a joint's point, a flat quad)
      double PieceDist(const Piece &pc, const V3 &p) const
      {
         if (pc.kind == 0)
            return SegDist(wires[(size_t)pc.i].a, wires[(size_t)pc.i].b, p);
         if (pc.kind == 1)
            return (p - joints[(size_t)pc.i].v).Length();
         if (pc.kind == 3)
            return SegDist(lines[(size_t)pc.i].a, lines[(size_t)pc.i].b, p);
         const Quad &qd = quads[(size_t)pc.i];
         V3 nrm = (qd.p[2] - qd.p[0]).Cross(qd.p[3] - qd.p[1]);
         const double nl = nrm.Length();
         double d = INFINITY;
         for (int e = 0; e < 4; e++)
            d = std::min(d, SegDist(qd.p[e], qd.p[(e + 1) % 4], p));
         if (nl > 0.0)
         {
            nrm = nrm / nl;
            const double h = (p - qd.p[0]).Dot(nrm);
            const V3 pp = p - nrm * h;
            bool pos = true, neg = true;
            for (int e = 0; e < 4; e++)
            {
               const double cr = (qd.p[(e + 1) % 4] - qd.p[e]).Cross(pp - qd.p[e]).Dot(nrm);
               pos = pos && cr >= 0.0;
               neg = neg && cr <= 0.0;
            }
            if (pos || neg)
               d = std::min(d, std::fabs(h));
         }
         return d;
      }
      std::vector<RubberContact::SurfaceTri> tris;
      std::vector<int> cand;
      struct Quad { V3 p[4]; std::vector<int> cand; };   // an AddPlate face: its corners and its two triangles (ProbeBars' quad nodes)
      struct Line { V3 a, b; double r; int qa = -1, qb = -1, w = -1; };   // a line two touchable elements share (ProbeBars' capsule node); its owners, quad qa and quad qb or wire w
      std::vector<Quad> quads;
      std::vector<Line> lines;
      std::string overlapWarn;                          // FinishShape: a wire end on a face (the owner warns at load)
      double rho = 0.0, halfT = 0.0;
      int surfaces = 1, surfaceNow = 0;   // a wire shape's separate contacts: split where a ball can touch two wires at once (the V of a wire W): nearest-only has a force step there, no root

   private:
      V3 Down(const double th) const { return Z * -std::cos(th) + N * std::sin(th); }
      V3 Front(const double th) const { return N * std::cos(th) + Z * std::sin(th); }
      // gravity on the centre of mass, V = -m g . r(theta) = -m (A cos theta + B sin theta) + const
      double GravA() const { const V3 cm = mp.Cm(); return -cm.y * g.Dot(Z) + cm.z * g.Dot(N); }
      double GravB() const { const V3 cm = mp.Cm(); return cm.y * g.Dot(N) + cm.z * g.Dot(Z); }
      double GravV(const double th) const { return -mp.m * (GravA() * std::cos(th) + GravB() * std::sin(th)); }
      double GravVp(const double th) const { return -mp.m * (-GravA() * std::sin(th) + GravB() * std::cos(th)); }
      double GravVpp(const double th) const { return mp.m * (GravA() * std::cos(th) + GravB() * std::sin(th)); }
   };

   // One side of a part, a surface it carries (the offline bench's; the engine has its own, on the same probe)
   class Shape : public GroupStep::Shape
   {
   public:
      const Part *owner = nullptr;
      int surface = 0;
      void Probe(const V3 &c, const double R, Hit &h, bool /*startPressed*/) const override { owner->ProbeSurface(surface, c, R, trial != nullptr ? trial[0] : 0.0, h); }
      bool RestCentre(const V3 &c, const double *const move, V3 &out) const override   // (patch_friction, P3: the body frame, as the engine's GroupRestCentre)
      {
         out = owner->BodyCentre(c, move != nullptr ? move[0] : 0.0);
         return true;
      }
      bool CycleNear(const V3 &c, const double R, const double reach, GroupStep::NearList &list, int &n) const override
      {
         list.r = -1.0;   // (step 2b: exact pieces, no centre)
         list.floorC0 = c;   // (the far test's floor, brief_aftercheck2 rule 5: ProbeSurface)
         list.floorReach = reach;
         owner->CycleNear(surface, c, R, reach, list.ids, n);
         return true;
      }
      int CycleMisses(const V3 &c, const double R, const double dq, const std::vector<int> &list) const override { return owner->CycleMisses(surface, c, R, dq, list); }
      double PathMotion(const V3 &P, const double dLen, const double R) const override { return owner->PathMotion(P, dLen, R, trial != nullptr ? trial[0] : 0.0); }
   };
}
