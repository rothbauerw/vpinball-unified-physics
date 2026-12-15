// license:GPLv3+
//
// One body on one coordinate as a part of the group step: its mass, its speed, its hard stops and its pivot's friction. What is shared by a body that a ball can push (a gate today; a spinner, a disc next). The derived part says only
// what is its own: stored energy, viscous loss, a held drive, the friction's limit, the surfaces it carries. Pure SI, no VPX types.
//
// One unknown: the move dq over a step. Its row is m (2 dq / h - 2 rate) = h Q, so with the solve done the energy closes at any step:
//   stored     V(q), exact difference (the derived part)
//   losses     a viscous c on the mid-step rate; Coulomb friction at its limit, against the step's direction; the derived part's own damper on the move
//   drives     a held force whose work is counted, the push of a driven stop
// Hard things are events of the step (Group::Step), not terms of the equation:
//   stops      the step ends on the stop; the impact law of the stop's own Hertz + damping contact gives the rebound, a loss. A body whose rebound would not leave the squash its pressing force holds (1/2 m v^2 <= 2/5 F d(F)) rests: no unknown while there
//   stick      a body the friction stops: the step ends where the speed is zero; while the other forces stay within the friction limit it has no unknown. So friction never pushes: its work has one sign
//   leaving    a body with no unknown that the step's forces take off has one, and the step is solved again
//   driven     a stop that moves: a body resting on it moves with it, CoordInfo::given; the stop pays for the stored energy and the friction, the group books its work on the balls

#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>
#include <vector>

#include "physics/groupstep.h"
#include "physics/partrecords.h"
#include "physics/rubbercontact.h"
#include "physics/materials.h"

namespace GroupStep
{
   // A stop: side +1 blocks q above at, side -1 blocks q below it; touched at a lever from the axis (1 for a body that slides). A driven stop moves at toward target at rate. Part of the body's state (plain bytes);
   // its restitution table is a setting the body keeps beside it (BodyStopLaw)
   struct BodyStop
   {
      double at = 0.0;
      int side = 1;
      double lever = 1.0;
      double k = 0.0;          // Hertz stiffness at the lever, N / m^1.5
      bool enabled = true;
      bool armed = true;       // engages only from its free side: one placed while the body is past it waits until the body is on its free side
      bool touching = false;
      double target = 0.0, rate = 0.0;   // rate 0 = fixed
      double speed = 0.0;                // its own rate over the step being solved
      double EffMass(const double m) const { return m / (lever * lever); }
      double HeldEnergy(const double F) const { return F > 0.0 && k > 0.0 ? 0.4 * F * std::pow(F / k, 2.0 / 3.0) : 0.0; }   // the squash a pressing force holds: 2/5 F d, with k d^1.5 = F
      double SpeedNow() const { return rate > 0.0 && at != target ? (target > at ? rate : -rate) : 0.0; }
      double AfterStep(const double h) const
      {
         if (speed == 0.0)
            return at;
         const double a = at + speed * h;
         return speed > 0.0 ? std::min(a, target) : std::max(a, target);
      }
   };
   // the restitution of the stop's contact by the closing speed at the lever (the viscoelastic law: it falls slowly with speed); log-spaced from kEV0, a factor kEFac apart
   struct BodyStopLaw
   {
      static constexpr int kE = 12;
      static constexpr double kEV0 = 1e-4, kEFac = 3.0;
      double eTab[kE] = {};
      double Restitution(const double v) const
      {
         const double u = v > kEV0 ? std::log(v / kEV0) / std::log(kEFac) : 0.0;
         const int i = std::min((int)u, kE - 2);
         const double f = std::min(u - i, 1.0);
         return eTab[i] + (eTab[i + 1] - eTab[i]) * f;
      }
   };
   // a stop as its owner places it: the stop and its law
   struct BodyStopPlace : BodyStop
   {
      BodyStopLaw law;
      // k and the restitution table: the stop's material row (materials.h: stop_steel, or the wire switch's spring_stop_steel; E* with nu 0) at the effective radius reff,
      // restitution e at the reference speed vRef (m/s at the lever; the part's stop_e, else the row's), for the body's mass at the lever. kind: the part kind, for the dump only
      void Setup(const double mass, const double reff, const double e, const double vRef, const char *kind = "steel stop", const int row = Materials::StopSteel)
      {
         RubberContact::RubberParams rp;
         rp.nu = Materials::LawNu(row);   // ImpactRestitutionKK uses E / (1 - nu^2) as E*
         rp.eMpa = Materials::LawEMpa(row);
         rp.normalLoss = false;
         const double estarPa = Materials::EstarPa(row);   // the row's E*, Pa (materials.h: computed once, out of line)
         k = (4.0 / 3.0) * estarPa * std::sqrt(reff);
         const double mEff = mass / (lever * lever), gamma = RubberContact::CalibrateKK(rp, reff, mEff, vRef, e);
         if (Materials::DumpOn())   // VPX_MATERIAL_DUMP (diagnostic, load only)
         {
            Materials::DumpValue(kind, "", "stop", "eMpa", rp.eMpa);
            Materials::DumpValue(kind, "", "stop", "nu", rp.nu);
            Materials::DumpValue(kind, "", "stop", "e", e);
            Materials::DumpValue(kind, "", "stop", "vRef", vRef);
            Materials::DumpValue(kind, "", "stop", "gamma", gamma);
            Materials::DumpValue(kind, "", "stop", "k", k);
         }
         double v = BodyStopLaw::kEV0;
         for (int i = 0; i < BodyStopLaw::kE; i++, v *= BodyStopLaw::kEFac)
            law.eTab[i] = RubberContact::ImpactRestitutionKK(rp, reff, mEff, gamma, v);
      }
   };

   struct BodyStopEvent
   {
      int stop;
      double speed;   // |rate| at the touch
      int axis = 0;   // which of its part's axes touched (BodyAxis::axisIndex; 0 for a part with one)
   };

   struct BodyBooks
   {
      double driveJ = 0.0, viscousJ = 0.0, frictionJ = 0.0, stopJ = 0.0;
      long stopHits = 0, rests = 0, leaves = 0;
   };

   // The body's values by lifetime (PartRecords): its state, what one step keeps over its attempts, what one attempt keeps
   struct BodyState
   {
      static constexpr int kMaxStops = 4;
      double q = 0.0, rate = 0.0;
      double qAtStepStart = 0.0;
      FixedList<BodyStop, kMaxStops> stops;
      BodyBooks bk;
      int pinStop = -1;
      bool pinHolds = false;
      double pinS = 0.0, pinK = 0.0;   // the pin's spring: its twist (rad) and stiffness at the end of the last step (pivot_model 1)
      double gGiven = 0.0, pendDrive = 0.0, pendLoss = 0.0;
      double gBallQ = 0.0;   // the balls' load at the last evaluation: the next cycle's CycleBegin reads it before any Loads
      bool gPinnedInStep = false;   // PinOnStop put it on its stop in this step: not freed again in the same step (an energy step that turns back leaves it for the next step, which reads it)
      double aLast = 0.0;    // the coordinate's acceleration over the last step taken (the next step's first guess, part_guess_accel; kept across cycles)
      V3 gBallF;
   };
   struct BodyAttemptWork
   {
      double gH = 1e-3, gDrive = 0.0, gViscous = 0.0, gFriction = 0.0;
      double gQ = 0.0;   // the force of the last Eval
      double rowT[10] = {};   // the wire row's terms at the last evaluation (pivot_model 1), each as it enters Res (N m s): inertia, stored (spring + gravity), viscous, pin, balls; the pin's K, static limit, holds, s1; dq
      mutable int gExcessStop = -1;   // what the last StopExcess found, for ArrivingAtStop and PinOnStop
      mutable double gDqLast = 0.0;
      mutable double gExcessLast = -INFINITY;   // how far the last StopExcess found it past that stop (-inf: none): its part picks the axis that is furthest past (BodyAxes)
   };

   // What an axis asks of the part that holds it: its forces, by its index among the part's axes (the part answers with its other coordinates as they are now)
   class BodyAxisOwner
   {
   public:
      virtual double AxisStoredEnergy(int axis, double at) const = 0;   // V with this coordinate at `at`
      virtual double AxisStoredChord(int axis, double at, double dq, double h, double &slope, double &lossF, double &lossSlope) const = 0;   // as BodyPart::StoredChord
      virtual double AxisStoredForce(int axis, double at) const = 0;    // -dV / dq
      virtual double AxisViscous(int axis) const = 0;
      virtual double AxisDriveForce(int axis) const = 0;               // a held force, its work counted
      virtual double AxisFrictionLimit(int axis, double at, double r, const V3 &load) const = 0;   // load: the balls' force on the part
      virtual V3 AxisFrictionLimitSlope(int axis, double at, double r, const V3 &load) const = 0;   // d AxisFrictionLimit / d load
      virtual double AxisPinStiffness(int axis, double at, double r, const V3 &load) const = 0;   // the pin's stick spring, Nm/rad
      virtual V3 AxisPinStiffnessSlope(int axis, double at, double r, const V3 &load) const = 0;   // d AxisPinStiffness / d load

   protected:
      ~BodyAxisOwner() = default;
   };

   // One coordinate with its hard stops: its state, its attempt's work, its settings, and the stop law (impact, rest, pin, freeing, driven stops) and its pin's friction.
   // Its forces are its owner's (BodyAxisOwner). It is not a part: the part that holds it registers its BodyState, BodyAttemptWork and stopEvents with its own records and
   // forwards the group's calls (BodyAxes). A BodyPart is one; a part with several coordinates holds several (to-do 1.27).
   class BodyAxis : public BodyState, public BodyAttemptWork
   {
   public:
      BodyAxisOwner *axisOwner = nullptr;   // who answers its forces: the part that holds it (set in that part's constructor)
      int axisIndex = 0;                    // its index among its part's axes (BodyAxes::Add sets it): the owner's callbacks and its stop events carry it
      double mass = 1.0;
      double reach = 0.05;      // m: the lever that turns the rate into a speed, for the solver's units
      double maxMove = 0.05;    // a Newton round moves it at most this
      BodyStopLaw stopLaw[kMaxStops];   // each stop's restitution (a setting)
      std::vector<BodyStopEvent> stopEvents;   // until the owner reads them
      // the pin's law: a stick spring in its hole (it holds to the static limit, slides at dynRatio times it)
      double dynRatio = 0.85;   // [Contact] mu_dynamic_ratio
      bool pinMemory = true;    // [Contact] pin_memory: the step's friction limit is the static one if the pin held at the end of the last step (pinHolds), else dynRatio times it (PinStep); false = chosen at each guess
      const double *gLoadDF = nullptr;   // AxisLoadSlope: gBallF's slope for this evaluation (null: none), its stride and columns
      int gLoadStride = 0, gLoadNU = 0;
      // the owner, at the table's start: a part at rest there holds (pin_memory 1; pin_design.md 2.5); 0 as before (not holding)
      void SetPinMemory(const bool on)
      {
         pinMemory = on;
         pinHolds = on && rate == 0.0;
      }

      // Between cycles, after the owner moved a driven stop or changed the gravity: who has an unknown now
      void CycleBegin()
      {
         for (BodyStop &s : stops)
            s.speed = s.SpeedNow();
         Decide();
         DrivenTouch(pendDrive, pendLoss);
         gGiven = 0.0;
      }
      int PlaceStop(const BodyStopPlace &p)
      {
         BodyStop s = p;
         s.touching = false;
         s.armed = s.side * (q - s.at) <= 0.0;
         stopLaw[stops.size()] = p.law;
         stops.push_back(s);
         return (int)stops.size() - 1;
      }
      // the owner moves a driven stop toward a new place. A body resting on it no longer does: if the stop comes back at it, that is an impact (CycleBegin)
      void DriveStop(const int i, const double target, const double r)
      {
         stops[i].target = target;
         stops[i].rate = std::abs(r);
         if (pinStop == i)
            pinStop = -1;
      }
      // the owner places stop i at `at` (fixed there) and turns it on or off, between cycles: armed as PlaceStop arms it; a body resting on it is let go and keeps its rate
      // (a hand that takes hold of or lets go of the part: the plunger's hold and push stops)
      void SetStop(const int i, const double at, const bool enabled)
      {
         BodyStop &s = stops[i];
         s.at = s.target = at;
         s.rate = s.speed = 0.0;
         s.enabled = enabled;
         s.touching = false;
         s.armed = s.side * (q - s.at) <= 0.0;
         if (pinStop == i)
            pinStop = -1;
      }
      void ClearLoads()   // no ball now: what the last one pressed with is gone
      {
         gBallQ = 0.0;
         gBallF = V3();
      }
      bool AnyStopMoving() const
      {
         for (const BodyStop &s : stops)
            if (s.rate > 0.0 && s.at != s.target)
               return true;
         return false;
      }
      bool Pinned() const { return pinStop >= 0; }
      bool Stuck() const { return pinHolds; }   // (the pin's spring holds)
      int PinStop() const { return pinStop; }
      double PinSpringJ() const { return 0.5 * pinK * pinS * pinS; }
      // with the Jacobian, the slope of the balls' force on the part (gBallF) over every unknown (rows x, y, z, stride, nU columns), as the group's LoadSlope gives it; read by the next AxisEval only
      void AxisLoadSlope(const double *dF, const int stride, const int nU)
      {
         gLoadDF = dF;
         gLoadStride = stride;
         gLoadNU = nU;
      }
      // the one-pass bound's Hertz stops (one-pass bound, design.md AGREED item 5b): past a stop the force that presses the body onto it at its touch, F (its stored force there: weight
      // and springs' preload, at the lever), squashes it by d <= (5 E / (2 k))^0.4 and gives F d; the body is on one stop at a time, so the largest F (5 / (2 k))^0.4 of its stops (J^0.6)
      double HertzSquashA() const
      {
         double a = 0.0;
         for (const BodyStop &s : stops)
            if (s.enabled && s.k > 0.0)
               if (const double F = s.side * axisOwner->AxisStoredForce(axisIndex, s.at) / s.lever; F > 0.0)
                  a = std::max(a, F * std::pow(2.5 / s.k, 0.4));
         return a;
      }

      // ---- what its part forwards from the group (BodyAxes); d: its unknown's place in x (read only while it has one) ----
      int AxisDof() const { return pinStop >= 0 ? 0 : 1; }
      CoordInfo AxisCoord() const
      {
         CoordInfo c;
         c.rate = rate;
         c.given = AxisDof() == 0 ? gGiven : 0.0;
         c.invM = 1.0 / mass;
         c.invMFree = 1.0 / mass;
         c.reach = reach;
         c.maxMove = maxMove;
         c.blockedSide = pinStop >= 0 ? stops[pinStop].side : 0;
         return c;
      }
      double AxisKineticJ() const { return 0.5 * mass * rate * rate; }
      double AxisPendingNetJ() const { return pendDrive - pendLoss; }
      void AxisBeginStep(const double h, double *x, const int d, const bool guessAccel)
      {
         gH = h;
         for (BodyStop &s : stops)
            s.speed = s.SpeedNow();
         gGiven = pinStop >= 0 ? stops[pinStop].AfterStep(h) - stops[pinStop].at : 0.0;
         if (AxisDof() == 1)
            x[d] = guessAccel ? (rate + 0.5 * aLast * h) * h : rate * h;   // ([Contact] part_guess_accel: the last step's acceleration carried on, as a ball's guess does)
         gDrive = gViscous = gFriction = 0.0;
         gBallQ = 0.0;
         gBallF = V3();
      }
      void AxisLoads(const double qf, const V3 &F)   // qf: the balls' load on this coordinate; F: their force on the part
      {
         gBallQ = qf;
         gBallF = F;
      }
      void AxisEval(const double *x, const int d, const double h, double *Res, Jac J)
      {
         gDrive = gViscous = gFriction = 0.0;
         const double *const dF = gLoadDF;   // (this evaluation's only)
         gLoadDF = nullptr;
         if (AxisDof() == 0)
            return;
         const double dq = x[d], r = dq / h, qm = q + 0.5 * dq;
         double slope = 0.0, lossF = 0.0, lossSlope = 0.0;
         const double Vp = axisOwner->AxisStoredChord(axisIndex, q, dq, h, slope, lossF, lossSlope);
         const double cv = axisOwner->AxisViscous(axisIndex), Fd = axisOwner->AxisDriveForce(axisIndex);
         const PinMove pm = PinStep(dq, h);
         Res[d] = InertiaRow(dq, rate, mass, h) - h * (-Vp - lossF - cv * r + Fd + pm.M);
         gQ = -Vp - lossF - cv * r + Fd + pm.M + gBallQ;
         rowT[0] = InertiaRow(dq, rate, mass, h); rowT[1] = h * (Vp + lossF); rowT[2] = h * cv * r; rowT[3] = -h * pm.M; rowT[4] = -h * gBallQ; rowT[5] = pm.K; rowT[6] = axisOwner->AxisFrictionLimit(axisIndex, qm, r, gBallF); rowT[7] = pm.holds ? 1.0 : 0.0; rowT[8] = pm.s1; rowT[9] = dq;
         if (J)
            J[d][d] += InertiaSlope(mass, h) + h * slope + h * lossSlope + cv + (pm.holds ? h * 0.5 * pm.K + pm.c : 0.0);
         // the pin sliding: Coulomb's limit at a journal, M = dMdLim lim(load), lim = mu rPin |R| with R the hole's reaction, which takes the balls' force on the part;
         // its slope over every unknown u is dMdLim (dlim/dload) . (dload/du), the row's -h dM/du. The pin holding: Mindlin's spring K takes the same load
         // (K ~ N^(1/3) for the hinge), so dM/du = dMdK (dK/dload) . (dload/du)
         if (J && dF && (pm.dMdLim != 0.0 || pm.dMdK != 0.0))
         {
            const V3 gl = pm.dMdLim != 0.0 ? axisOwner->AxisFrictionLimitSlope(axisIndex, qm, r, gBallF) * (-h * pm.dMdLim)
                                           : axisOwner->AxisPinStiffnessSlope(axisIndex, qm, r, gBallF) * (-h * pm.dMdK);
            if (gl.x != 0.0 || gl.y != 0.0 || gl.z != 0.0)
               for (int u = 0; u < gLoadNU; u++)
                  J[d][u] += gl.x * dF[u] + gl.y * dF[gLoadStride + u] + gl.z * dF[2 * gLoadStride + u];
         }
         gViscous = cv * r * dq + lossF * dq;
         gFriction = pm.loss;
         gDrive = Fd * dq;
      }
      // > 0: the move carries the body past a stop (how far).
      // With no move (the group's test of where the step starts): a body leaving a stop isn't on it, and how far off it counts by its rate, so the search for the next arrival does not start at the stop it left (the jet bumper's ring does the same)
      // stops: bit i its stop i (the last bit for any beyond), within the axis's 8 bits of its part's mask
      static unsigned StopBit(const int i) { return 1u << std::min(i, 7); }
      double AxisStopExcess(const double *x, const int d, const unsigned mask) const
      {
         gExcessStop = -1;
         gExcessLast = -INFINITY;
         if (AxisDof() == 0)
            return -INFINITY;
         const double dq = x[d], q1 = q + dq;
         double e = -INFINITY;
         for (int i = 0; i < (int)stops.size(); i++)
         {
            const BodyStop &s = stops[i];
            if (!s.enabled || !s.armed || !(mask & StopBit(i)))
               continue;
            const double ex = s.side * (q1 - (dq == 0.0 ? s.at : s.AfterStep(gH)));
            if (ex > e)
            {
               e = ex;
               gExcessStop = i;
            }
         }
         gDqLast = dq;
         gExcessLast = e;
         return e;
      }
      // touch_predict piece 3 (design 3.2a): its armed stops at the step's start (StopNow, its own units: m or rad): gap > 0, closing rate side (rate - the stop's speed), the
      // closing acceleration side acc (acc: its coordinate's start acceleration, PartAccel), mass at the stop its own (mass or inertia), k the stop's Hertz k at the lever as the
      // coordinate takes it (k lever^2.5), id its StopBit in the part's mask (shift: 8 x the axis). None with no unknown (on a stop: pinned)
      int AxisStopsNow(const double acc, const int coord, const unsigned shift, StopNow *out, const int max) const
      {
         int n = 0;
         if (AxisDof() == 0)
            return 0;
         for (int i = 0; i < (int)stops.size() && i <= 7 && n < max; i++)
         {
            const BodyStop &s = stops[i];
            const double gap = -s.side * (q - s.at);
            if (!s.enabled || !s.armed || !(gap > 0.0))
               continue;
            StopNow &o = out[n++];
            o.gap = gap;
            o.vs = s.side * s.SpeedNow();
            o.v = s.side * rate - o.vs;
            o.a = s.side * acc;
            o.m = mass;
            o.k = s.k * std::pow(s.lever, 2.5);
            o.coord = coord;
            o.side = s.side;
            o.id = StopBit(i) << shift;
         }
         return n;
      }
      // touch_predict piece 3 (design 3.5, P7): a driven stop of a body with an unknown reaches its target in this time (its place has a kink there): the earliest, inf none
      double AxisDrivenArrival() const
      {
         double t = INFINITY;
         if (AxisDof() == 0)
            return t;
         for (const BodyStop &s : stops)
            if (s.enabled && s.armed && s.rate > 0.0 && s.at != s.target)
               t = std::min(t, std::fabs(s.target - s.at) / s.rate);
         return t;
      }
      double tpNear = 0.0;   // touch_predict: > 0 only while its part accepts a step that ended within d of a predicted stop, or pins on a crossed stop it started within d of: that d, read for 'at the stop' (StopOrTurn, UpdateStops, AxisPinOnStop) instead of -1e-8 and kNearStop (design 2.4)
      unsigned AxisCrossingStops(const double *x, const int d) const
      {
         const int stop = gExcessStop;   // (what the last StopExcess found stays for ArrivingAtStop and PinOnStop)
         const double dqLast = gDqLast, excessLast = gExcessLast;
         unsigned m = 0u;
         for (int i = 0; i < (int)stops.size() && i <= 7; i++)
         {
            if (AxisStopExcess(x, d, StopBit(i)) > 0.0)
               m |= StopBit(i);
         }
         gExcessStop = stop;
         gDqLast = dqLast;
         gExcessLast = excessLast;
         return m;
      }
      bool AxisArriving() const
      {
         if (gExcessStop < 0)
            return true;
         const BodyStop &s = stops[gExcessStop];
         return s.side * (EndRate(gDqLast, rate, gH) - s.speed) > 0.0;
      }
      // The free step passed a stop, and the body is already there: it stays for this step, and the step is solved again as it is
      bool AxisPinOnStop()
      {
         if (AxisDof() == 0)
            return false;
         if (gExcessStop < 0)
            return false;
         BodyStop &s = stops[gExcessStop];
         if (s.side * (q - s.at) < -(tpNear > 0.0 ? tpNear : kNearStop))   // (touch_predict: the stop's d at the step's start, design 2.4)
            return false;
         if (!s.touching)
            stopEvents.push_back({ gExcessStop, std::fabs(rate), axisIndex });
         s.touching = true;
         const double r1 = EndRate(gDqLast, rate, gH), f = mass * (r1 - rate) / gH;
         const double vRel = std::fabs(rate - s.speed) * s.lever, F = s.side * f > 0.0 ? std::fabs(f) / s.lever : 0.0;
         if (tpNear > 0.0 || 0.5 * s.EffMass(mass) * vRel * vRel > s.HeldEnergy(F))   // (touch_predict: rule 1, design 3.2d: the impact law decides, its rebound's rise against d)
         {
            // on the stop and closing on it: the impact law at once (a rebound, or a rest), as DrivenTouch takes it between steps
            Impact(gExcessStop, F, pendDrive, pendLoss);
            if (pinStop >= 0)
            {
               gGiven = stops[pinStop].AfterStep(gH) - stops[pinStop].at;
               gPinnedInStep = true;
            }
            return true;
         }
         pendLoss += 0.5 * mass * (rate * rate - s.speed * s.speed);
         bk.stopJ += 0.5 * mass * (rate * rate - s.speed * s.speed);
         if (s.speed != 0.0)   // what the stop gave it is the stop's work: nothing here is lost beyond the book above, whose sign the drive's share closes
         {
            pendDrive += mass * (s.speed - rate) * s.speed;
            pendLoss += mass * (s.speed - rate) * s.speed;
            bk.stopJ += mass * (s.speed - rate) * s.speed;
         }
         rate = s.speed;
         pinStop = gExcessStop;
         ReleasePin(pendLoss);
         bk.rests++;
         gGiven = stops[pinStop].AfterStep(gH) - stops[pinStop].at;
         gPinnedInStep = true;
         return true;
      }
      // The step just solved left the body with no unknown, and its forces take it off: it moves in this step. (Not a body that the free step has just put there: that answer is already in.)
      bool AxisFreedByStep()
      {
         if (AxisDof() == 1 || gPinnedInStep)
            return false;
         const double net = NetForce(), lim = axisOwner->AxisFrictionLimit(axisIndex, q, rate, gBallF);
         const bool leaves = pinStop >= 0 ? stops[pinStop].side * net < -lim : std::fabs(net) > lim;
         if (!leaves)
            return false;
         pinStop = -1;
         bk.leaves++;
         gGiven = 0.0;
         return true;
      }
      // the step taken: its move, its books, its stops (the part's AfterMove is the part's, after all its axes)
      void AxisAccept(const double *x, const int d, const double h, const bool onStop, double &driveJ, double &lossJ)
      {
         gPinnedInStep = false;
         PinMove pm;
         if (AxisDof() == 1)
         {
            pm = PinStep(x[d], h);   // (the solved move's: the spring's end state and its loss)
            gFriction = pm.loss;
         }
         driveJ = pendDrive + gDrive;
         lossJ = pendLoss + gViscous + gFriction;
         pendDrive = pendLoss = 0.0;
         bk.viscousJ += gViscous;
         bk.frictionJ += gFriction;
         bk.driveJ += gDrive;
         const double r0 = rate;
         qAtStepStart = q;
         if (AxisDof() == 1)
         {
            const double dq = x[d];
            rate = EndRate(dq, rate, h);
            q += dq;
            aLast = gQ / mass;   // the next step's first guess: the force of the move taken (Eval's at it, the balls' load included), not (r1 - r0) / h (the ball's aLast says why)
            pinS = pm.s1;
            pinK = pm.K;
            pinHolds = pm.holds;
         }
         else
            aLast = 0.0;
         if (AxisDof() == 0 && gGiven != 0.0)
         {
            // carried by its driven stop: the stop pays for the stored energy and the friction; its work on the balls is the group's book
            const double dq = gGiven, V0 = axisOwner->AxisStoredEnergy(axisIndex, q);
            const double lim = axisOwner->AxisFrictionLimit(axisIndex, q + 0.5 * dq, rate, gBallF), cv = axisOwner->AxisViscous(axisIndex);
            q += dq;
            const double loss = lim * std::fabs(dq) + cv * rate * dq, dd = axisOwner->AxisStoredEnergy(axisIndex, q) - V0 + loss;
            driveJ += dd;
            lossJ += loss;
            bk.driveJ += dd;
            bk.frictionJ += loss;
         }
         for (BodyStop &s : stops)
         {
            s.at = s.AfterStep(h);
            s.speed = s.SpeedNow();
         }
         if (onStop)
            StopOrTurn(r0, h, driveJ, lossJ);
         UpdateStops();
         Decide();
         DrivenTouch(driveJ, lossJ);
      }
      void AxisScaleSpeeds(const double f) { if (pinStop < 0) rate *= f; }   // a carried body's speed is its stop's (given, as a held ball's)
      void AxisExplicitMove(const double *Res, const int d, const double h, double *x) const
      {
         if (AxisDof() == 1)
            x[d] -= Res[d] * h / (2.0 * mass);
      }

      static constexpr double kNearStop = 1e-9;   // a body this close to a stop's place is at it
      double NetForce() const { return axisOwner->AxisStoredForce(axisIndex, q) - axisOwner->AxisViscous(axisIndex) * rate + axisOwner->AxisDriveForce(axisIndex) + gBallQ; }
      // The pin's stick spring over the move dq (pivot_model 1): the pin's twist s in its hole, Mindlin's patch spring K (the part's PinStiffness) with the contact's
      // damper c = shearTan sqrt(K I) beside it (steel 0.4, as the ball's shear spring), stepped as the rolling spring is (trapezoid torque on the trial s0 + dq, the
      // damper on the mid-step rate). Spring and damper hold while their torque is within the static limit, else they slide at dynRatio times it.
      // A linear spring under the trapezoid rule gives back what it took; the damper loses c ds^2 / h, slip |M| |trial - s1|, a softer spring (K falls, or rises with
      // s scaled by K0 / K1) the stored energy it can no longer hold.
      static constexpr double kPinShearTan = 0.4;
      struct PinMove { double M = 0.0, s1 = 0.0, K = 0.0, c = 0.0, loss = 0.0, dMdLim = 0.0, dMdK = 0.0; bool holds = false; };   // dMdLim: sliding, M's slope on the static limit (its sign and share); 0 holding. dMdK: holding, M's slope on K (c = c(K), s0's rescale); 0 sliding
      PinMove PinStep(const double dq, const double h) const
      {
         PinMove pm;
         const double qm = q + 0.5 * dq, r = dq / h, held0 = PinSpringJ();
         pm.K = axisOwner->AxisPinStiffness(axisIndex, qm, r, gBallF);
         if (pm.K <= 0.0)
         {
            pm.loss = held0;
            return pm;
         }
         const double lim = axisOwner->AxisFrictionLimit(axisIndex, qm, r, gBallF);
         pm.c = kPinShearTan * std::sqrt(pm.K * mass);
         const double s0 = pm.K > pinK ? pinS * (pinK / pm.K) : pinS, sTr = s0 + dq, mTr = -0.5 * pm.K * (s0 + sTr) - pm.c * dq / h;
         pm.loss = held0 - 0.5 * pm.K * s0 * s0;
         // pin_memory 1: one limit for the whole step, the static one if the pin held at the end of the last step, else the sliding one; it holds within it, else slides at it
         // (the torque bends at the limit, no jump between guesses). 0: holds within the static limit, slides at dynRatio times it
         const double slideF = pinMemory && pinHolds ? 1.0 : dynRatio;   // the sliding limit's share of the static one
         const double holdLim = pinMemory ? slideF * lim : lim, slideLim = slideF * lim;
         if (std::fabs(mTr) <= holdLim)
         {
            pm.M = mTr;
            pm.s1 = sTr;
            pm.holds = true;
            pm.loss += pm.c * dq * dq / h;
            // M = -K s0 - K dq / 2 - c dq / h with dc/dK = c / (2 K); rescaled (K > pinK) K s0 = pinS pinK does not move with K, else s0 = pinS does
            pm.dMdK = -0.5 * dq - 0.5 * pm.c / pm.K * dq / h - (pm.K > pinK ? 0.0 : s0);
         }
         else
         {
            pm.M = mTr > 0.0 ? slideLim : -slideLim;
            pm.dMdLim = mTr > 0.0 ? slideF : -slideF;
            pm.s1 = (-pm.M - s0 * (0.5 * pm.K - pm.c / h)) / (0.5 * pm.K + pm.c / h);   // -M = 0.5 K (s0 + s1) + c (s1 - s0) / h
            pm.loss += std::fabs(pm.M * (sTr - pm.s1)) + pm.c * (pm.s1 - s0) * (pm.s1 - s0) / h;
         }
         return pm;
      }
      // the body rests on a stop: the pin's spring lets go, its energy lost
      void ReleasePin(double &lossJ)
      {
         lossJ += PinSpringJ();
         bk.frictionJ += PinSpringJ();
         pinS = pinK = 0.0;
         pinHolds = pinMemory;   // (pin_memory 1: let go from the stop, it starts holding, pin_design.md 2.5)
      }

   private:
      // a stop placed with the body past it waits for the free side; a touch is one event
      void UpdateStops()
      {
         for (BodyStop &s : stops)
         {
            const double gap = s.side * (q - s.at);
            if (!s.armed && gap <= 0.0)
               s.armed = true;
            if (s.touching && gap < -(tpNear > 0.0 ? tpNear : kNearStop))
               s.touching = false;
         }
      }
      // The step ended on a stop (the impact law), or where the friction brought the speed to zero
      void StopOrTurn(const double r0, const double h, double &driveJ, double &lossJ)
      {
         int hit = -1;
         double best = tpNear > 0.0 ? -tpNear : -1e-8;
         for (int i = 0; i < (int)stops.size(); i++)
         {
            const BodyStop &s = stops[i];
            if (!s.enabled || !s.armed)
               continue;
            const double gap = s.side * (q - s.at);
            if (gap >= best && s.side * (rate - s.speed) > 0.0)
            {
               best = gap;
               hit = i;
            }
         }
         if (hit < 0)
         {
            return;
         }
         const double f = mass * (rate - r0) / h;
         const BodyStop &s = stops[hit];
         Impact(hit, s.side * f > 0.0 ? std::fabs(f) / s.lever : 0.0, driveJ, lossJ);
      }
      // The impact on stop i at the closing speed now: rebound by the stop's own contact, or rest if it would not leave the squash its pressing force F holds
      void Impact(const int i, const double F, double &driveJ, double &lossJ)
      {
         BodyStop &s = stops[i];
         const double vr = rate - s.speed, vClose = std::fabs(vr) * s.lever;
         if (!s.touching)
            stopEvents.push_back({ i, std::fabs(rate), axisIndex });
         s.touching = true;
         const double e = stopLaw[i].Restitution(vClose), vOut = e * vClose;
         double rNew = s.speed - e * vr;
         // a fixed stop with a fixed stop facing it at its place (opposite side, within kNearStop): the zero-gap bounce series (zero time, zero distance) ends at rest
         // with all its kinetic energy lost: its own limit, not a cutoff
         bool closed = false;
         for (const BodyStop &o : stops)
            if (s.speed == 0.0 && o.enabled && o.armed && o.side == -s.side && o.speed == 0.0 && std::fabs(o.at - s.at) <= kNearStop)
               closed = true;
         // stop rule 1 (bounce), runs/2026-11-22-touch-predict/design.md 3.2d (touch_predict: tpNear > 0, the stop's d): a rebound whose rise against the force pressing it
         // back, rOut^2 / (2 aIn), is within d stays on the stop; aIn = F lever / mass, the axis's acceleration toward the stop (no pressing force: aIn 0, it leaves)
         const double rOut = e * std::fabs(vr), aIn = F * s.lever / mass;
         const bool rests = tpNear > 0.0 ? rOut * rOut <= 2.0 * aIn * tpNear : 0.5 * s.EffMass(mass) * vOut * vOut <= s.HeldEnergy(F);
         if (closed || rests)
         {
            rNew = s.speed;
            pinStop = i;
            ReleasePin(lossJ);
            bk.rests++;
         }
         const double work = mass * (rNew - rate) * s.speed;   // the stop's push, against its own speed
         const double loss = 0.5 * mass * rate * rate + work - 0.5 * mass * rNew * rNew;
         driveJ += work;
         lossJ += loss;
         bk.driveJ += work;
         bk.stopJ += loss;
         bk.stopHits++;
         rate = rNew;
      }
      // A driven stop that has come up against a body not moving away: the impact at once, between steps
      void DrivenTouch(double &driveJ, double &lossJ)
      {
         for (int i = 0; i < (int)stops.size(); i++)
         {
            BodyStop &s = stops[i];
            if (i == pinStop || s.speed == 0.0 || !s.enabled || !s.armed || s.side * (q - s.at) < -1e-12 || s.side * (rate - s.speed) <= 0.0)
               continue;
            pinStop = -1;
            Impact(i, 0.0, driveJ, lossJ);
         }
      }
      // Who has an unknown in the next step, from the forces at the end of this one
      void Decide()
      {
         const double net = NetForce(), lim = axisOwner->AxisFrictionLimit(axisIndex, q, rate, gBallF);
         if (pinStop >= 0)
         {
            const BodyStop &s = stops[pinStop];
            // its stop has arrived (the body keeps the speed it had: it flies on, and lands if it is pressed), or the force takes it off the stop
            const bool arrived = rate != 0.0 && s.SpeedNow() == 0.0;
            if (arrived || s.side * net < -lim)
            {
               pinStop = -1;
               bk.leaves++;
            }
         }
      }
   };

   // A part's axes as the group sees them: its unknowns are its free axes' in order from off, its coordinates its axes; its stop mask 8 bits an axis (axis x 8 + stop).
   // The part forwards the group's calls here (the part keeps its Energy, StepFacts, AfterMove and notes). Holds no state of its own (the axes' records hold it all).
   class BodyAxes
   {
   public:
      static constexpr int kMaxAxes = 4;   // 4 axes of 8 stop bits fill the 32-bit mask
      void Add(BodyAxis *a)
      {
         assert(n < kMaxAxes);
         a->axisIndex = n;
         ax[n++] = a;
      }
      int Count() const { return n; }
      int NumDof() const
      {
         int d = 0;
         for (int k = 0; k < n; k++)
            d += ax[k]->AxisDof();
         return d;
      }
      int DofOf(const int c) const   // -1: coordinate c has no unknown now
      {
         if (ax[c]->AxisDof() == 0)
            return -1;
         int d = 0;
         for (int k = 0; k < c; k++)
            d += ax[k]->AxisDof();
         return d;
      }
      CoordInfo Coord(const int c) const { return ax[c]->AxisCoord(); }
      double KineticJ() const
      {
         double e = ax[0]->AxisKineticJ();
         for (int k = 1; k < n; k++)
            e += ax[k]->AxisKineticJ();
         return e;
      }
      double PendingNetJ() const
      {
         double e = ax[0]->AxisPendingNetJ();
         for (int k = 1; k < n; k++)
            e += ax[k]->AxisPendingNetJ();
         return e;
      }
      double PinSpringJ() const
      {
         double e = ax[0]->PinSpringJ();
         for (int k = 1; k < n; k++)
            e += ax[k]->PinSpringJ();
         return e;
      }
      void BeginStep(const double h, double *x, const int off, const bool guessAccel)
      {
         int d = off;
         for (int k = 0; k < n; k++)
         {
            ax[k]->AxisBeginStep(h, x, d, guessAccel);
            d += ax[k]->AxisDof();
         }
      }
      void Loads(const double *qf, const V3 &F)   // qf: one load per coordinate (the group's coordOff)
      {
         for (int k = 0; k < n; k++)
            ax[k]->AxisLoads(qf[k], F);
      }
      void LoadSlope(const double *dF, const int stride, const int nU)   // F's slope (Part::LoadSlope): every axis takes the whole part's load
      {
         for (int k = 0; k < n; k++)
            ax[k]->AxisLoadSlope(dF, stride, nU);
      }
      void Eval(const double *x, const int off, const double h, double *Res, Jac J)
      {
         int d = off;
         for (int k = 0; k < n; k++)
         {
            ax[k]->AxisEval(x, d, h, Res, J);
            d += ax[k]->AxisDof();
         }
      }
      // the largest excess over the axes (the first axis on a tie)
      double StopExcess(const double *x, const int off, const unsigned mask) const
      {
         double e = -INFINITY;
         int d = off;
         for (int k = 0; k < n; k++)
         {
            const double ek = ax[k]->AxisStopExcess(x, d, (mask >> (8 * k)) & 0xffu);
            if (ek > e)
               e = ek;
            d += ax[k]->AxisDof();
         }
         return e;
      }
      int StopsNow(const double *acc, StopNow *out, const int max) const
      {
         int cnt = 0;
         for (int k = 0; k < n; k++)
            cnt += ax[k]->AxisStopsNow(acc != nullptr ? acc[k] : 0.0, k, 8u * (unsigned)k, out + cnt, max - cnt);
         return cnt;
      }
      double DrivenArrival() const
      {
         double t = INFINITY;
         for (int k = 0; k < n; k++)
            t = std::min(t, ax[k]->AxisDrivenArrival());
         return t;
      }
      void SetNear(const double d)
      {
         for (int k = 0; k < n; k++)
            ax[k]->tpNear = d;
      }
      unsigned CrossingStops(const double *x, const int off) const
      {
         unsigned m = 0u;
         int d = off;
         for (int k = 0; k < n; k++)
         {
            m |= ax[k]->AxisCrossingStops(x, d) << (8 * k);
            d += ax[k]->AxisDof();
         }
         return m;
      }
      // the axis the last StopExcess found furthest past (-1: none), as StopExcess chose it
      int Furthest() const
      {
         int w = -1;
         double e = -INFINITY;
         for (int k = 0; k < n; k++)
            if (ax[k]->gExcessLast > e)
            {
               e = ax[k]->gExcessLast;
               w = k;
            }
         return w;
      }
      bool ArrivingAtStop() const
      {
         const int w = Furthest();
         return w < 0 ? true : ax[w]->AxisArriving();
      }
      // every axis the move passes a stop of and that is on it stays there (all before the step is solved again, not the first only: design.md 2.4)
      bool PinOnStop()
      {
         const int w = Furthest();
         bool any = false;
         for (int k = 0; k < n; k++)
            if (k == w || ax[k]->gExcessLast > 0.0)
               if (ax[k]->AxisPinOnStop())
                  any = true;
         return any;
      }
      bool FreedByStep()   // each axis at most once a step (its gPinnedInStep)
      {
         bool any = false;
         for (int k = 0; k < n; k++)
            if (ax[k]->AxisFreedByStep())
               any = true;
         return any;
      }
      void Accept(const double *x, const int off, const double h, const bool onStop, double &driveJ, double &lossJ, bool &through)
      {
         through = false;
         int d = off;
         for (int k = 0; k < n; k++)
         {
            const int dk = ax[k]->AxisDof();   // (its unknown before the step's stops change it)
            double dJ = 0.0, lJ = 0.0;
            ax[k]->AxisAccept(x, d, h, onStop, dJ, lJ);
            if (k == 0)
            {
               driveJ = dJ;
               lossJ = lJ;
            }
            else
            {
               driveJ += dJ;
               lossJ += lJ;
            }
            d += dk;
         }
      }
      void ScaleSpeeds(const double f)
      {
         for (int k = 0; k < n; k++)
            ax[k]->AxisScaleSpeeds(f);
      }
      void ExplicitMove(const double *Res, const int off, const double h, double *x) const
      {
         int d = off;
         for (int k = 0; k < n; k++)
         {
            ax[k]->AxisExplicitMove(Res, d, h, x);
            d += ax[k]->AxisDof();
         }
      }

   private:
      BodyAxis *ax[kMaxAxes] = {};
      int n = 0;
   };

   // One body on one coordinate: a part with one axis (itself), its forces from the derived part's single-coordinate callbacks
   class BodyPart : public Part, public BodyAxis, public BodyAxisOwner
   {
   public:
      BodyPart()
      {
         KeepState<BodyState>(this);
         pinHolds = pinMemory;   // (at rest at the start: holds under pin_memory 1; the owner's SetPinMemory sets it from the setting)
         WipeEachAttempt<BodyAttemptWork>(this);
         KeepQueue(&stopEvents);
         axisOwner = this;
         axes.Add(this);
      }

      // ---- what the derived part supplies ----
      virtual double StoredEnergy(double at) const = 0;
      // (V(at + dq) - V(at)) / dq and its slope with dq; lossF: its own dampers over the move (they only remove energy), and their slope
      virtual double StoredChord(double at, double dq, double h, double &slope, double &lossF, double &lossSlope) const = 0;
      virtual double StoredForce(double at) const = 0;              // -dV / dq
      virtual double Viscous() const { return 0.0; }
      virtual double DriveForce() const { return 0.0; }             // a held force, its work counted
      virtual double FrictionLimit(double at, double r, const V3 &load) const = 0;   // load: the balls' force on the part
      // d FrictionLimit / d load (its slope in Newton's rows while the pin slides). 0: a limit that does not take the load (the plunger rod's bore load: to-do, piece P4)
      virtual V3 FrictionLimitSlope(double, double, const V3 &) const { return V3(); }
      virtual double PinStiffness(double, double, const V3 &) const { return 0.0; }   // the pin's stick spring in its hole, Nm/rad
      // d PinStiffness / d load (its slope in Newton's rows while the pin holds). 0: a stiffness that does not take the load (the disc's shaft; the plunger rod's bore: P4)
      virtual V3 PinStiffnessSlope(double, double, const V3 &) const { return V3(); }
      virtual void AfterMove() {}                                   // a step was taken: switches

      // ---- its one axis's forces: the callbacks above ----
      double AxisStoredEnergy(int, const double at) const override { return StoredEnergy(at); }
      double AxisStoredChord(int, const double at, const double dq, const double h, double &slope, double &lossF, double &lossSlope) const override { return StoredChord(at, dq, h, slope, lossF, lossSlope); }
      double AxisStoredForce(int, const double at) const override { return StoredForce(at); }
      double AxisViscous(int) const override { return Viscous(); }
      double AxisDriveForce(int) const override { return DriveForce(); }
      double AxisFrictionLimit(int, const double at, const double r, const V3 &load) const override { return FrictionLimit(at, r, load); }
      V3 AxisFrictionLimitSlope(int, const double at, const double r, const V3 &load) const override { return FrictionLimitSlope(at, r, load); }
      double AxisPinStiffness(int, const double at, const double r, const V3 &load) const override { return PinStiffness(at, r, load); }
      V3 AxisPinStiffnessSlope(int, const double at, const double r, const V3 &load) const override { return PinStiffnessSlope(at, r, load); }

      // ---- the group's interface ----
      int NumDof() const override { return axes.NumDof(); }
      int MaxDof() const override { return axes.Count(); }
      int NumCoords() const override { return axes.Count(); }
      int DofOf(const int c) const override { return axes.DofOf(c); }
      CoordInfo Coord(const int c) const override { return axes.Coord(c); }
      double KineticJ() const override { return axes.KineticJ(); }
      double PendingNetJ() const override { return axes.PendingNetJ(); }
      double Energy(const Ball *, int) const override { return KineticJ() + StoredEnergy(q) + PinSpringJ(); }
      void StepFacts(const Ball *, int, const Settings &, StepFactList &f) override
      {
         if (std::fabs(rate) > 1e-9)
            f.Turn(1.0, std::fabs(rate), 1);   // at most the group's turn limit per step
         if (f.predictOn)   // touch_predict piece 3 (design 3.5): a driven stop reaches its target (its place's kink) at the step's end, known exactly
            if (const double t = axes.DrivenArrival(); t < INFINITY)
               f.TimeLeft(t, 8);
      }
      bool BeginStep(const Ball *, int, const double h, double *x, const int off) override
      {
         axes.BeginStep(h, x, off, guessAccel);
         return true;
      }
      void Loads(const double *qf, const V3 &F) override { axes.Loads(qf, F); }
      void LoadSlope(const double *dF, const int stride, const int nU) override { axes.LoadSlope(dF, stride, nU); }
      bool Eval(const double *x, const int off, const double h, V3 *, V3 *, double *Res, Jac J) override
      {
         axes.Eval(x, off, h, Res, J);
         return true;
      }
      double StopExcess(const double *x, const int off, const unsigned mask = ~0u) const override { return axes.StopExcess(x, off, mask); }
      unsigned CrossingStops(const double *x, const int off) const override { return axes.CrossingStops(x, off); }
      bool ArrivingAtStop() const override { return axes.ArrivingAtStop(); }
      // stop rule 1 (bounce), runs/2026-11-22-touch-predict/design.md 3.2d: within d at the start it is on the stop (AxisPinOnStop, no start-rate test); an arrival
      // rebounds by its stop's law and stays when the rebound's rise is within d (Impact)
      bool PinOnStop(const double *, int) override
      {
         axes.SetNear(stopNear);   // (touch_predict: the crossed stop's d, 0 otherwise)
         const bool pinned = axes.PinOnStop();
         axes.SetNear(0.0);
         return pinned;
      }
      bool FreedByStep() override { return axes.FreedByStep(); }
      int StopsNow(const double *acc, StopNow *out, const int max) const override { return axes.StopsNow(acc, out, max); }
      void Accept(const double *x, const int off, const double h, const bool onStop, double &driveJ, double &lossJ, bool &through) override
      {
         axes.SetNear(stopNear);   // (touch_predict: the taken stop's d, 0 otherwise)
         axes.Accept(x, off, h, onStop, driveJ, lossJ, through);
         axes.SetNear(0.0);
         AfterMove();
      }
      // after an energy step: the state it saved at the step's start, full precision (for an exact replay; rad, rad/s, the ball load in N m and N). The books are left out (counted, never read by a step).
      std::string StartNote() const override
      {
         BodyState sv;
         std::memcpy(&sv, SavedState(), sizeof sv);   // (its first state record)
         char s[700];
         snprintf(s, sizeof s, "q %.17g rate %.17g qStart %.17g pendDrive %.17g pendLoss %.17g ballQ %.17g ballF %.17g %.17g %.17g given %.17g pin %d pinnedInStep %d pinHolds %d pinS %.17g pinK %.17g stops %d",
            sv.q, sv.rate, sv.qAtStepStart, sv.pendDrive, sv.pendLoss, sv.gBallQ, sv.gBallF.x, sv.gBallF.y, sv.gBallF.z, sv.gGiven, sv.pinStop, (int)sv.gPinnedInStep, (int)sv.pinHolds,
            sv.pinS, sv.pinK, (int)sv.stops.size());
         std::string msg = s;
         for (int i = 0; i < sv.stops.size(); i++)
         {
            const BodyStop &t = sv.stops[i];
            snprintf(s, sizeof s, " {stop %d side %d at %.17g target %.17g rate %.17g speed %.17g enabled %d armed %d touching %d}", i, t.side, t.at, t.target, t.rate, t.speed, (int)t.enabled, (int)t.armed, (int)t.touching);
            msg += s;
         }
         return msg;
      }
      double EndResidual() const override { return 1e-8; }   // a noise stop can land past a steep onset (a light body's first touch): 0.45 uJ, runs/2026-10-31-gate-spinner-disc
      void ScaleSpeeds(const double f) override { axes.ScaleSpeeds(f); }
      void ExplicitMove(const double *Res, const int off, const double h, double *x) const override { axes.ExplicitMove(Res, off, h, x); }

   protected:
      BodyAxes axes;   // its one axis: itself
      std::string RowNote() const override
      {
         char line[300];
         snprintf(line, sizeof line, "row: inertia %.4g stored %.4g visc %.3g pin %.4g balls %.4g (sum %.3g) | pin K %.4g lim %.4g holds %d s1 %.6g dq %.4g gBallF %.5g",
                  rowT[0], rowT[1], rowT[2], rowT[3], rowT[4], rowT[0] + rowT[1] + rowT[2] + rowT[3] + rowT[4], rowT[5], rowT[6], (int)rowT[7], rowT[8], rowT[9], gBallF.Length());
         return line;
      }
      // diagnostics (VPX_GROUP_HISTORY_TRACE): after an accepted step (energies in uJ)
      std::string HistoryNote() const override
      {
         char line[300];
         snprintf(line, sizeof line, "q %.6f deg rate %.5g rad/s KE %.5g stored %.9g pinJ %.5g uJ pinS %.4g holds %d pinStop %d", q * 57.29577951308232, rate, KineticJ() * 1e6, StoredEnergy(q) * 1e6,
                  PinSpringJ() * 1e6, pinS, pinHolds ? 1 : 0, pinStop);
         return line;
      }
      // diagnostics (VPX_GROUP_CONTACT_TRACE): the move x over h as this round evaluated it (read only; torques in N m, the ball load as the last Loads gave it), its stops, its residual
      std::string ContactNote(const double *x, const int off, const double h, const double *Res) const override
      {
         const int dof = NumDof();
         const double dq = dof == 1 ? x[off] : 0.0, r = dq / h, qm = q + 0.5 * dq;
         char line[600];
         int n = snprintf(line, sizeof line, "q %.6f deg rate %.4g rad/s dq %.4g rad dof %d stuck %d pinStop %d | ballQ %.5g ballF %.4g N", q * 57.29577951308232, rate, dq, dof,
                          Stuck() ? 1 : 0, pinStop, gBallQ, gBallF.Length());
         if (dof == 1)
         {
            double slope = 0.0, lossF = 0.0, lossSlope = 0.0;
            const double Vp = StoredChord(q, dq, h, slope, lossF, lossSlope), lim = FrictionLimit(qm, r, gBallF);
            n += snprintf(line + n, sizeof line - n, " stored %.5g visc %.4g drive %.4g", -Vp - lossF, -Viscous() * r, DriveForce());
            const PinMove pm = PinStep(dq, h);
            n += snprintf(line + n, sizeof line - n, " pin %.5g lim %.5g holds %d (K %.4g s0 %.4g s1 %.4g)", pm.M, lim, pm.holds ? 1 : 0, pm.K, pinS, pm.s1);
            n += snprintf(line + n, sizeof line - n, " | res %.5g N m s (%.4g m/s)", Res[off], Res[off] / mass * reach);
         }
         std::string note = line;
         for (int i = 0; i < stops.size(); i++)
         {
            const BodyStop &s = stops[i];
            snprintf(line, sizeof line, " {stop %d side %d at %.5f deg excess %.4g deg en %d armed %d touching %d}", (int)i, s.side, s.at * 57.29577951308232, s.side * (q + dq - s.at) * 57.29577951308232,
                     (int)s.enabled, (int)s.armed, (int)s.touching);
            note += line;
         }
         return note;
      }
      std::string SearchNote(const double *x, const int off, const double h) const override
      {
         if (NumDof() != 1)
            return std::string();
         const double dq = x[off];
         const PinMove pm = PinStep(dq, h);
         char line[300];
         snprintf(line, sizeof line, "q0 %.6g deg rate0 %.4g dq %.4g q1 %.6g deg rate1 %.4g pin %d | pin spring s0 %.4g s1 %.4g K %.4g M %.4g holds %d | stop excess %.4g | ball force %.4g N",
                  q * 57.29577951308232, rate, dq, (q + dq) * 57.29577951308232, EndRate(dq, rate, h), pinStop, pinS, pm.s1, pm.K, pm.M, pm.holds ? 1 : 0, StopExcess(x, off), gBallF.Length());
         return line;
      }
   };
}
