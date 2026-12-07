// license:GPLv3+
//
// The jet bumper as a part of the group step (runs/2026-10-31-bumper-design/design.md sections 5, 6, 7: skirt, ring and coil, in its three drive modes). Geometry, masses and materials are contactbumper.h's; the moving is the group's.
// Two skirt models ([Bumpers] skirt_massless, JetBumper::Params): with mass (0), below; massless (1, JetBumperDesign 2.2R): the skirt's tilt one rotation R(w), w = (thx, thy),
// about its top centre, no height and no inertia: its own rows the balance of the tilt's resistance V(w) (from skirt_threshold_n, skirt_full_tilt_n) and its damper
// (skirt_damping_ns_per_m) against the balls' contacts, a rigid stop at the full tilt beta_f where the rim meets the playfield (the size held, the direction free), no seats,
// no springs, no spoon; the switch from the stem's follower D at the tilt (MlRows, PinOnStop, FollowerD). The ring, its stops and coil are the same in both.
// With mass: coordinates: the skirt's height z and its two tilts thx, thy (R = Rx(thx) Ry(thy)), always unknowns; the ring's drop dr (down positive; with its rods, yoke and plunger), an unknown except on a stop. The spoon has none: a massless spring on the follower distance D(q).
// The ring's stops are impacts (step ends on the stop, e from the settings, the e(v) table is open), and a rebound shorter than the stop's own contact time never left it. Its coil is the only drive: the circuit and its force over the solved move, in the solve (CoilModel::Over), so what the coil gives the ring is what the circuit supplied, at any step length.
// Stored energy, each in closed form with its own discrete gradient, so the step keeps its energy at any length: gravity from the shared g, the conical spring, the seat at the lip, the seat at the rim on the playfield, the spoon.
// Losses, each only removing energy: the seats' and the spoon's dampers act on the part of the move inside them and push only; the skirt's viscous loss on its mid-step rates.
// A seat's damper works on its equivalent depth s, V = 1/2 k s^2: the same form as a ball's contact (N = max(0, fe + fd), fe = (V1 - V0) / (s1 - s0), fd = c (s1 - s0) / h). Its force along the discrete gradient of V is that gradient times 1 + fd / fe. Pure SI.

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "physics/contactbumper.h"
#include "physics/groupstep.h"

namespace BumperGroup
{
   using GroupStep::V3;
   using GroupStep::Ball;
   using GroupStep::Hit;
   namespace JB = JetBumper;

   // The effective radius of a ball on a surface of revolution
   inline double KappaEff(const double R, const JB::Revolve::Near &nr)
   {
      double inv = 1.0 / R;
      if (nr.edge)
         inv += 1.0 / nr.rr;
      if (nr.rs > 1e-4)
         inv += nr.nr / nr.rs;
      return 1.0 / std::max(inv, 1.0 / (50.0 * R));
   }
   // The profile's distance Hessian over the query point q (3 x 3, in the frame the profile turns about; e_r = (cb, sb, 0) at radius rb), from Closest's own fields (paper 29;
   // paper 33 for the ring and body): g_r (I - e_r e_r^T) / rb (the turn round the axis), plus on an end circle (a vertex, a round) Jrz^T (I - u u^T) / |p - v| Jrz in the
   // meridian (r, z). The depth delta = R - g has -Hqq. One rule for every bumper surface: the skirt's probe (ProbeSkirtRv) and the ring's and centre body's (RevolveShape)
   // The turn's term g_r / rb is exactly 0 where g_r = 0 (a flat across the axis: the centre body's cap), the axis included: 0 there, not 0 x 1 / rb. g_r != 0 at rb = 0 is a point on
   // the turn's focal line (the depth has a cone point there, no Hessian): taken as 0 too, so no division by zero; a profile piece that reaches the axis with a radial normal is told at
   // load (AxisRadialNormal); a probe point on the axis away from every piece (skirt, ring) is out of contact (INFERRED: the pieces' radii there exceed the ball's)
   inline void ProfileHqq(const JB::Revolve::Near &nr, const double rb, const double cb, const double sb, double Hqq[3][3])
   {
      const double er[3] = { cb, sb, 0.0 }, tr = nr.gr == 0.0 || !(rb > 0.0) ? 0.0 : nr.gr / rb;
      for (int i = 0; i < 3; i++)
         for (int j = 0; j < 3; j++)
            Hqq[i][j] = i < 2 && j < 2 ? tr * ((i == j ? 1.0 : 0.0) - er[i] * er[j]) : 0.0;
      if (nr.edge && nr.dc > 0.0)   // (a vertex, the rim round: the distance to a point, (I - u u^T) / |p - v| in the meridian (r, z))
      {
         const double u[2] = { nr.nr, nr.nz }, jr[2][3] = { { er[0], er[1], 0.0 }, { 0.0, 0.0, 1.0 } };
         for (int a = 0; a < 2; a++)
            for (int bb = 0; bb < 2; bb++)
            {
               const double mm = ((a == bb ? 1.0 : 0.0) - u[a] * u[bb]) / nr.dc;
               for (int i = 0; i < 3; i++)
                  for (int j = 0; j < 3; j++)
                     Hqq[i][j] += jr[a][i] * mm * jr[bb][j];
            }
      }
   }
   // The normal's slope from the depth Hessian's centre rows (Hit::hs, written first in its nh columns): dn = -(I - n n^T) H_c / |g| (papers 30, 33). One rule for every
   // probe that writes hs (the skirt, the jet ring, the centre body)
   inline void NormalSlope(Hit &h, const int nh)
   {
      for (int p = 0; p < nh; p++)
      {
         const double hc[3] = { h.hs[0][p], h.hs[1][p], h.hs[2][p] }, nd = h.n.x * hc[0] + h.n.y * hc[1] + h.n.z * hc[2], nv[3] = { h.n.x, h.n.y, h.n.z };
         for (int i = 0; i < 3; i++)
            h.tn[i][p] = -(hc[i] - nv[i] * nd) / h.grad;
      }
   }
   // The load check of ProfileHqq's axis rule: true when a vertex on the axis (r <= 0) has a segment that is not a flat across it (dz 0, one sweep radius: its normal (0, 1), g_r
   // exactly 0 on the whole piece). Such a piece reaches the axis with a radial normal and the depth's Hessian there is not defined (no jet profile has one: the body's cap is flat)
   inline bool AxisRadialNormal(const JB::Revolve &p)
   {
      for (size_t i = 0; i < p.v.size(); i++)
      {
         if (p.v[i].r > 0.0)
            continue;
         for (size_t a = i > 0 ? i - 1 : i; a <= i && a + 1 < p.v.size(); a++)   // (the segments into and out of the vertex)
         {
            const JB::Revolve::Vtx &va = p.v[a], &vb = p.v[a + 1];
            if (!(vb.z == va.z && vb.rr == va.rr && vb.r != va.r))
               return true;
         }
      }
      return false;
   }

   struct PartBooks
   {
      double lipJ = 0.0, floorJ = 0.0, spoonJ = 0.0, springJ = 0.0, viscousJ = 0.0;
      double ringStopJ = 0.0, ringViscousJ = 0.0;                 // the ring's losses
      double coilJ = 0.0, elecJ = 0.0, resistJ = 0.0;              // coil: work on the ring (the drive), electrical energy delivered, lost in its resistance
      long restHits = 0, coilHits = 0;                             // ring impacts
      double tFirstCoilHit = -1.0, tLastCoilHit = -1.0, tFirstRestHit = -1.0, tLastRestHit = -1.0, vFirstCoilHit = 0.0, vFirstRestHit = 0.0;
      double tPulseStart = -1.0, tPulseEnd = -1.0;
      long pulses = 0;
   };

   struct StepLosses { double lip = 0.0, rim = 0.0, spoon = 0.0, spring = 0.0, viscous = 0.0; };

   // The part's values by lifetime (PartRecords): its state, what one step keeps over its attempts, what one attempt keeps
   struct BumperState
   {
      PartBooks bk;
      double z = 0.0, thx = 0.0, thy = 0.0, vz = 0.0, wx = 0.0, wy = 0.0;
      double t = 0.0;           // s, the time the part has been stepped
      bool closed = false;      // the switch
      int closures = 0;
      double tClose = -1.0;     // the first closure
      double dr = 0.0, vr = 0.0;   // the ring's drop and rate, down positive
      int ringStop = -1;        // -1 on the rest stop (no unknown), +1 on the coil stop (no unknown), 0 free
      double iCoil = 0.0;       // A
      bool pulseActive = false, pulseArmed = true;
      double pulseLeft = 0.0;
      bool pulsePending = false;   // a jet's pulse at a cycle's start: a closure armed a pulse that starts at a cycle's start (CycleStart), pendingS after the next cycle's start
      double pendingS = 0.0;
      bool extOn = false;       // external drive: the script's command
      double extVolts = -1.0, extDuty = 1.0;
      double coilOnS = 0.0, coilOnMaxS = 0.0;   // how long the coil has been commanded on, this episode and the longest (a detector's)
      double gPendingStopJ = 0.0;   // the ring's energy a stop took in PinOnStop, booked by the next Accept (a retake's Accept books it too)
      bool sStop = false;   // the massless skirt on its rigid stop (JetBumperDesign 2.2R d): the tilt's size held at sB, its direction the one unknown
      double sB = 0.0;      // the held tilt size on the stop (rad): beta_f exactly (2.2R d2: pinned whatever the start size, the arrival step's size moving to it, given)
      long sEnter = 0, sLeave = 0;   // diagnostics: the skirt's stop entries and leaves
      // pinned on its stop from a free start (2.2R d2, PinOnStop): b0 = |w0|, the tilt's size at the arrival step's start, the size's move sB - b0 still to make and book; -1: none
      // (b0 = sB). State, not step work: kept by SaveState / RestoreState and the snapshot, so an energy step or a retake after the pin starts from the pinned pose with that
      // move still to book; set by PinOnStop, cleared by Accept (the move made): -1 between steps unless a step ended with no Accept after the pin (an energy step's turn-back)
      double gArrB0 = -1.0;
   };
   struct BumperStepWork
   {
      bool gTriedFree = false;   // FreedByStep freed the ring in this step: once a step
      bool gTriedFreeS = false;  // FreedByStep freed the skirt from its stop in this step: once a step
      bool gSeatOut[2] = { false, false };   // touch_predict design 3.8f: the seat (0 lip, 1 rim) left out of this step's solve (SpringsOut, from the start state; SpringIn puts it back)
      double gArrDphi = 0.0;     // with it: the direction's move of the free solve that crossed beta_f (PinOnStop), the re-solve's first guess (BeginStep)
   };
   struct BumperAttemptWork
   {
      CoilModel::OverMove gCoil;
      bool gCoilOn = false;
      mutable bool gArriving = true;
      double gLoadRad = 0.0;   // the massless skirt on its stop: the balls' moment along the tilt (the radial coordinate's generalised force, Loads), N m
      double gStopP = 0.0;     // the massless skirt on its stop: the playfield's push P on the size at this evaluation (MlRows, 2.2R d2), N m; FreedByStep: P < 0 frees it
      double gSizeW = 0.0;     // with it: the balls' work on the size's given move db, Q_b db (J): received by the part (Accept's drive), as the group books it as a drive on the balls
      double gLoad = 0.0;   // the balls' load on the ring at this attempt's evaluation (Loads); a step alone has no ball, so none (as a hinge's ClearLoads)
      double gH = 1e-6, gVolts = 0.0, gFCoil = 0.0, gDrive = 0.0, gRingLoss = 0.0;
      double gD0 = 0.0, gLip0 = 0.0, gRim0 = 0.0, gALip0 = 0.0, gCz0 = 1.0, gA20 = 0.0;
      double gCx0 = 1.0, gSx0 = 0.0, gCy0 = 1.0;   // the tilts' cosines and sine at the step's start (MoveOf)
      double gCtcQ[3] = { 0.0, 0.0, 0.0 };         // diagnostics (VPX_SKIRT_ROW_TRACE): the balls' generalised forces on z, thx, thy at this evaluation (Loads)
      StepLosses gLoss;
   };

   class Part : public GroupStep::Part, public BumperState, protected BumperStepWork, protected BumperAttemptWork
   {
   public:
      Part()
      {
         KeepState<BumperState>(this);
         WipeEachStep<BumperStepWork>(this);
         WipeEachAttempt<BumperAttemptWork>(this);
         KeepQueue(&swLog);
      }
      static constexpr int kZ = 0, kThx = 1, kThy = 2, kR = 3;   // the coordinates
      JB::Bumper cfg;           // its geometry, masses and materials
      double reach = 0.05;      // m, the lever that turns a tilt rate into a speed
      double TiltInertia() const { return I; }   // the skirt's tilt inertia about its pivot, kg m^2 (the energy reach)
      bool coilEnabled = true;  // the table's (between cycles)
      std::vector<char> swLog;  // the switch's changes in order, until the owner reads them: 1 closed, 0 opened
      struct CoilStepBook { bool free = false; double dx = 0.0, v0 = 0.0, v1 = 0.0, i0 = 0.0, i1 = 0.0, h = 0.0, load = 0.0, elec = 0.0, res = 0.0, dField = 0.0, work = 0.0; };
      CoilStepBook cb;          // the last step's coil balance (a diagnostic)

      // The settings. coneRoundMm: the spoon cone's rounded tip (estimated by eye, design section 5). gs: the group's settings, for the shared g
      void Configure(const JB::Params &prm, const GroupStep::Settings &gs, const double coneRoundMm = 0.25)
      {
         cfg.Configure(prm);
         set = &gs;
         const JB::Params &p = cfg.p;
         m = p.skirtMass;
         I = cfg.mThetaEff;
         cmZ = cfg.cmZ;
         tIn = p.skirtTInnerMm * JB::MM;
         zRest = cfg.zRest;
         zBase = cfg.zBase;
         rLip = 0.5 * p.lipDiaMm * JB::MM;
         rRim = JB::SkirtRimR(p);
         Lt = (p.stemLenMm - p.tipRadiusMm) * JB::MM;
         kSpring = p.skirtKNPerM;
         fSpring = p.skirtPreloadN;
         aSpring = p.springRadiusMm * JB::MM;
         kSeat = p.skirtStopKNPerM;
         cSeat = 2.0 * p.skirtStopZeta * std::sqrt(kSeat * m);
         kSpoon = p.spoonKNPerM;
         fSpoon = p.spoonPreloadN;
         cSpoon = 2.0 * p.spoonZeta * std::sqrt(kSpoon * p.spoonMass);   // the old spoon's damper value; its mass is not a mass here (design section 5)
         cZ = 2.0 * p.skirtZeta * std::sqrt(kSpring * m);
         taWall = p.coneDepthMm / p.coneRadiusMm;
         const double wall = std::atan(taWall);
         w = coneRoundMm * JB::MM * (1.0 / std::cos(wall) - 1.0) / taWall;   // puts D's wall line where a round of this radius puts it (0.414 x the round at 45 deg)
         dClose = p.switchCloseMm * JB::MM;
         dOpen = (p.switchCloseMm - p.switchHystMm) * JB::MM;
         // The tilt's damper, zeta of a viscous damper on the tilt mode's own stiffness: the spring's 0.5 k a^2 plus the spoon's kSpoon s^2, s = D's slope per tilt where the tilt alone brings D to the closing distance
         // (the cone's rounded tip makes the slope 0 at its apex, so the closing point; in the wall the slope stays within 1 % of it, runs/2026-11-02-bumper-kick/notes.md)
         {
            const auto DOfTilt = [&](const double th) {
               const double dq[4] = { 0.0, 0.0, th, 0.0 };
               const Pose q = PoseAt(dq);
               return D(q) - zRest + q.z;
            };
            double lo = 1e-6, hi = 0.3;
            for (int i = 0; i < 80; i++)
            {
               const double mid = 0.5 * (lo + hi);
               (DOfTilt(mid) < dClose ? lo : hi) = mid;
            }
            const double thClose = 0.5 * (lo + hi), e = 1e-7;
            const double s = (DOfTilt(thClose + e) - DOfTilt(thClose - e)) / (2.0 * e);
            const double kTilt = kSpring * aSpring * aSpring * 0.5 + kSpoon * s * s;
            cTilt = 2.0 * p.skirtZeta * std::sqrt(kTilt * I);
         }
         invM[0] = 1.0 / m;
         invM[1] = invM[2] = 1.0 / I;
         omLip = std::max(std::sqrt(kSeat / m), std::sqrt(kSeat * rLip * rLip * 0.5 / I));
         omRim = std::max(std::sqrt(kSeat / m), std::sqrt(kSeat * rRim * rRim * 0.5 / I));
         reach = std::max(rRim, Lt);
         mR = p.ringMass;
         invM[3] = 1.0 / mR;
         stroke = p.ringStrokeMm * JB::MM;
         bobbin = p.coil.bobbinMm * JB::MM;
         fReturn = p.returnPreloadN;
         kReturn = p.returnKNPerM;
         cRing = p.ringViscousNsPerM;
         // the massless skirt (JetBumperDesign 2.2R c, b2-4c/d, b2-9): its resistance V(w) from the two settings, the full tilt where the rim's flat bottom meets the playfield (d)
         massless = p.skirtMassless != 0;
         if (massless)
         {
            mlFt = p.skirtThresholdN;
            mlBf = JB::SkirtBetaF(p);   // beta_f (d: 5.8 deg at 1/8 in)
            mlKF = JB::SkirtKF(p);      // (the settings' check, PartsIni::LoadBumper, keeps it above 0)
            mlCt = p.skirtDampingNsPerM * rRim * rRim;   // c_t, N m s/rad: skirt_damping_ns_per_m at the rim (b2-9; 1.885e-3 at the defaults)
            // the tilts' weight: the skirt's own tilt inertia I (mThetaEff from its geometry and mass: 1.874e-6 kg m^2 at the defaults, 4.1 % above the design's 1.8e-6), the closure
            // weight and the measure only (b2-4c/d: no inertia in the motion)
            invM[1] = invM[2] = 1.0 / I;
            dOpen = dClose;   // (2.2R e: no hysteresis, the massless skirt has no swing to cross the gap twice)
         }
         // ProfileHqq's axis rule (the turn term 0 where g_r = 0): a profile piece on the axis with a radial normal is told (DevelopmentRules 8; none in the jet's three)
         const JB::Revolve *const prof[3] = { &cfg.skirt0, &cfg.ring0, &cfg.body0 };
         static const char *const profName[3] = { "skirt", "ring", "centre body" };
         for (int k = 0; k < 3; k++)
            if (AxisRadialNormal(*prof[k]))
               ContactSystem::NoticeRetired(std::string("Jet bumper: the ") + profName[k] + " profile reaches the axis with a piece that is not flat there: its depth's Hessian on the axis is taken without the turn's term (exact only for a flat)");
         Reset();
      }
      // At rest on its seat, on the shared g: the lip pressed by the springs less the weight, no tilt. Nothing to settle
      void Reset()
      {
         const double a = (fSpring + fSpoon + m * set->g.z) / (kSeat + kSpring + kSpoon);
         z = massless ? zRest : zRest + a;   // (massless: no height, held at rest)
         thx = thy = vz = wx = wy = t = 0.0;
         sStop = false;
         sB = 0.0;
         gArrB0 = -1.0;
         sEnter = sLeave = 0;
         closed = false;
         closures = 0;
         tClose = -1.0;
         bk = PartBooks();
         dr = vr = iCoil = pulseLeft = 0.0;
         ringStop = -1;
         pulseActive = false;
         pulseArmed = true;
         pulsePending = false;
         pendingS = 0.0;
         extOn = false;
         extVolts = -1.0;
         extDuty = 1.0;
         coilOnS = coilOnMaxS = 0.0;
         swLog.clear();
         gTriedFree = false;
         gPendingStopJ = 0.0;
         restJ = Energy(nullptr, 0);   // (one-pass bound: RestJ)
      }
      // One pulse now, as the table's or a test's solenoid command
      void FirePulse()
      {
         pulseActive = true;
         pulseLeft = cfg.p.pulseMs * 1e-3;
         pulseArmed = false;
         if (bk.tPulseStart < 0.0)
            bk.tPulseStart = t;
         bk.pulses++;
      }
      // a jet's pulse at a cycle's start (the sling's form, hitsling.h): between cycles, a pending pulse starts at this cycle's start once the bumper's delay (jet_coil_delay_ms) has
      // passed; cycleS: the cycle about to start. So the coil's state for a cycle is known at its start (ContactBumperPart::EnergyMove)
      void CycleStart(const double cycleS)
      {
         if (!pulsePending)
            return;
         if (pendingS > 1e-12)
         {
            pendingS -= cycleS;
            return;
         }
         pulsePending = false;
         FirePulse();
      }
      // The coil's command now, by drive mode: held follows the switch, pulse its timer, external the script. It changes between steps only
      bool CoilOn() const { return cfg.p.mode == JB::DriveMode::Held ? coilEnabled && closed : cfg.p.mode == JB::DriveMode::External ? extOn : pulseActive; }
      double CoilVolts() const { return !CoilOn() ? 0.0 : cfg.p.mode == JB::DriveMode::External ? (extVolts > 0.0 ? extVolts : cfg.p.coil.vSupply) * extDuty : cfg.p.coil.vSupply; }
      double RingDrop(const double *const trial) const { return dr + (trial != nullptr ? trial[kR] : 0.0); }
      double FieldJ() const { return 0.5 * InductanceH(Frac(dr)) * iCoil * iCoil; }
      // massless (2.2R e): D = L (sin beta + cos beta - 1), L the stem tip below the top-centre pivot (stem less tip radius, plus the centre thickness: 44.89 mm at the defaults),
      // beta the tilt at the step's end; cos beta - 1 = -2 sin^2(beta / 2) (no cancellation at a small tilt)
      double FollowerD() const
      {
         if (!massless)
            return D(PoseAt(nullptr));
         const double b = TiltNow(), sh = std::sin(0.5 * b);
         return (Lt + tIn) * (std::sin(b) - 2.0 * sh * sh);
      }
      double TiltDeg() const { return std::sqrt(thx * thx + thy * thy) / JB::DEG; }
      // ---- the massless skirt (JetBumperDesign 2.2R, piece i3 1a) for the engine side (contactbumperpart.h) and the readouts (bumper.cpp) ----
      bool Massless() const { return massless; }
      double PivotH() const { return z + tIn; }    // the pivot (its top centre) above the playfield, m
      double SkirtTIn() const { return tIn; }      // the skirt's centre thickness: the pivot above the profile's origin (the flat bottom's centre), m
      double TiltNow() const { return std::hypot(thx, thy); }   // the tilt's size now, rad
      double BetaF() const { return mlBf; }   // the massless skirt's full tilt beta_f, rad (2.2R d; the reach's geometric bound, 2.2R d3)
      // on the stop (2.2R d2): the tilt's size at the step's start b0 (pinned in this step from a free start: |w0|, PinOnStop; else sB) and the size's given move db = sB - b0
      double StopB0() const { return gArrB0 >= 0.0 ? gArrB0 : sB; }
      double StopDb() const { return gArrB0 >= 0.0 ? sB - gArrB0 : 0.0; }
      // the skirt's pose as the renderer's two angles (rad; world = Rx(ax) Ry(ay) body). The tilt is one rotation R(w), w = (thx, thy) (2.2R b2-1a), its size |w| the tilt exactly;
      // read from R(w)'s entries as Rx(ax) Ry(ay)'s: ay = atan2(M_02, M_00), ax = atan2(M_21, M_11). Not the same rotation: Rx Ry has M_01 = 0 where R(w) has T u v, so the drawn
      // skirt is off the model's by about 0.08 mm at a diagonal full tilt (audit1 #18, INFERRED); exact along either axis
      void TiltAngles(double &ax, double &ay) const
      {
         const Pose q = PoseAt(nullptr);
         if (!q.rv)
         {
            ax = thx;
            ay = thy;
            return;
         }
         ax = std::atan2(q.M[2][1], q.M[1][1]);
         ay = std::atan2(q.M[0][2], q.M[0][0]);
      }
      // the resistance (2.2R c): V(w) = r_rim [F_t (s - beta_s) + K_F beta^2 / 2], s = sqrt(beta^2 + beta_s^2); its gradient r_rim (F_t / s + K_F) w and Hessian
      // r_rim [(F_t / s + K_F) I - F_t w w^T / s^3]. s - beta_s = beta^2 / (s + beta_s): no cancellation near w = 0
      // (beta_s: JB::kSkirtBetaS; r_rim: rRim, from the params; c_t: mlCt, skirt_damping_ns_per_m)
      static constexpr double kBetaS = JB::kSkirtBetaS;
      double MlV(const double u, const double v) const
      {
         const double b2 = u * u + v * v, s = std::sqrt(b2 + kBetaS * kBetaS);
         return rRim * (mlFt * b2 / (s + kBetaS) + 0.5 * mlKF * b2);
      }
      void MlGrad(const double u, const double v, double g[2], double H[2][2]) const
      {
         const double s = std::sqrt(u * u + v * v + kBetaS * kBetaS), a = rRim * (mlFt / s + mlKF), c = rRim * mlFt / (s * s * s), w[2] = { u, v };
         for (int i = 0; i < 2; i++)
         {
            g[i] = a * w[i];
            if (H != nullptr)
               for (int j = 0; j < 2; j++)
                  H[i][j] = (i == j ? a : 0.0) - c * w[i] * w[j];
         }
      }

      // the part finder, the path test's motion term of the skirt (group A; GroupStep::Shape::PathMotion), P in the bumper's frame: it turns about its pivot (0, 0, z) by at most
      // sqrt(dthx^2 + dthy^2) (Ry Rx: two poses differ by one turn of at most that, paper_groupA.txt) and the pivot slides |dz|: (|P - pivot at the middle| + dLen / 2) |dtilt| + |dz|.
      // Its probe (ProbeSkirt: JB::Revolve::Closest in its own frame) is the profile's distance at any range
      double SkirtMotion(const V3 &P, const double dLen, const double *const trial) const
      {
         if (trial == nullptr)
            return 0.0;
         const double zm = z + 0.5 * trial[kZ] + (massless ? tIn : 0.0);   // (the pivot)
         // (on the stop the tilt's path is at most sB |dphi| + |db|, db the size's given move: 0, or the arrival step's, 2.2R d2)
         return (std::sqrt(P.x * P.x + P.y * P.y + (P.z - zm) * (P.z - zm)) + 0.5 * dLen) * (sStop ? sB * std::fabs(trial[kThx]) + std::fabs(trial[kThy]) : std::hypot(trial[kThx], trial[kThy])) + std::fabs(trial[kZ]);
      }
      // The skirt's top for a ball centre and radius, the coordinates moved by trial (null = where they are): depth, normal, radius, and how its point moves with each coordinate
      void ProbeSkirt(const V3 &c, const double R, const double *const trial, Hit &h) const
      {
         const Pose q = PoseAt(trial);
         const V3 b = q.ToBody(c);
         const double rb = std::sqrt(b.x * b.x + b.y * b.y);
         const double cb = rb > 1e-9 ? b.x / rb : 1.0, sb = rb > 1e-9 ? b.y / rb : 0.0;
         const JB::Revolve::Near nr = cfg.skirt0.Closest(rb, b.z, cfg.p.edgeMinMm * JB::MM);
         h.delta = R - nr.g;
         // the depth's gradient: the exact sweep's unit normal (Closest, paper 31), its length 1 to the rounding
         h.grad = std::sqrt(nr.gr * nr.gr + nr.gz * nr.gz);
         h.n = q.Rotate(V3(nr.gr * cb, nr.gr * sb, nr.gz) * (1.0 / h.grad));
         h.reff = KappaEff(R, nr);
         h.curvDist = rb;
         h.nh = 0;
         if (q.rv)   // massless: the tilt one rotation R(w) (2.2R b2-1a), and the depth's Hessian for the turning term (i3 piece 2)
         {
            ProbeSkirtRv(c, q, b, rb, cb, sb, nr, R, h);
            return;
         }
         // how a body point moves with each coordinate: the surface's point for its speed, the ball's centre for the depth's slope (the body turning moves the centre in its frame; the two agree where the gradient is the normal)
         const auto cols = [&q](const V3 &bq, V3 &vx, V3 &vy) {
            const V3 a(q.cy * bq.x + q.sy * bq.z, bq.y, -q.sy * bq.x + q.cy * bq.z);
            const V3 da(-q.sy * bq.x + q.cy * bq.z, 0.0, -q.cy * bq.x - q.sy * bq.z);
            vx = V3(0.0, -q.sx * a.y - q.cx * a.z, q.cx * a.y - q.sx * a.z);
            vy = V3(da.x, -q.sx * da.z, q.cx * da.z);
         };
         V3 vx, vy, cx, cy;
         const V3 piv(0.0, 0.0, q.off);   // (the levers from the pivot)
         cols(b - V3(nr.nr * cb, nr.nr * sb, nr.nz) * nr.g - piv, vx, vy);
         cols(b - piv, cx, cy);
         const V3 up(0.0, 0.0, 1.0);
         if (sStop)   // (on the stop: the direction phi and the size, each the tilts' columns times the tilts' change with it: d(tx, ty)/dphi = (-ty, tx), d/dsize = the pose's direction (ux, uy), 2.2R d2)
         {
            const double ex = -q.ty, ey = q.tx, rx = q.ux, ry = q.uy;
            const V3 ax(1.0, 0.0, 0.0), ay(0.0, q.cx, q.sx);
            h.nc = 2;
            h.c[0].Set(kThx, ex * h.n.Dot(cx) + ey * h.n.Dot(cy), vx * ex + vy * ey, ax * ex + ay * ey);
            h.c[1].Set(kThy, rx * h.n.Dot(cx) + ry * h.n.Dot(cy), vx * rx + vy * ry, ax * rx + ay * ry);
            return;
         }
         if (massless)   // (no height: the two tilts only)
         {
            h.nc = 2;
            h.c[0].Set(kThx, h.n.Dot(cx), vx, V3(1.0, 0.0, 0.0));
            h.c[1].Set(kThy, h.n.Dot(cy), vy, V3(0.0, q.cx, q.sx));
            return;
         }
         h.nc = 3;
         h.c[0].Set(kZ, h.n.Dot(up), up, V3());
         h.c[1].Set(kThx, h.n.Dot(cx), vx, V3(1.0, 0.0, 0.0));
         h.c[2].Set(kThy, h.n.Dot(cy), vy, V3(0.0, q.cx, q.sx));
      }

      // ---- the group's interface ----
      int NumDof() const override { return (ringStop == 0 ? 4 : 3) - (massless ? 1 : 0) - (sStop ? 1 : 0); }
      int MaxDof() const override { return massless ? 3 : 4; }
      int NumCoords() const override { return 4; }
      int DofOf(const int c) const override { return c != kR || ringStop == 0 ? Unk(c) : -1; }
      // the coordinate's place among its unknowns with the ring free: massless, the height has none (2.2R piece 1a: the two tilts only), so the rest move down one
      // On the stop (2.2R d) kThx carries the direction phi (its unknown) and kThy the size, held (no unknown, given 0)
      int Unk(const int c) const { return !massless ? c : c == kZ ? -1 : !sStop ? c - 1 : c == kThx ? 0 : c == kThy ? -1 : c - 2; }
      GroupStep::CoordInfo Coord(const int c) const override
      {
         GroupStep::CoordInfo q;
         if (c == kR)
         {
            q.rate = vr;
            q.invM = invM[kR];
            q.invMFree = q.invM;
            q.reach = 1.0;
            q.maxMove = 2e-3;
            q.blockedSide = ringStop;   // the rest stop blocks a smaller drop, the coil stop a larger one
            return q;
         }
         if (sStop && c != kZ)   // (on the stop: kThx the direction phi, measured as the tilt's turn at the held size sB: invM 1 / (I sB^2), reach r_rim sB; kThy the size, no
         {                       //  unknown, its given move db = sB - b0 over the arrival step (2.2R d2), 0 after: the group books the balls' work on it, groupstep.h Eval's given move)
            const double b2 = sB * sB, b0 = StopB0();
            q.rate = c == kThx ? (b0 > 0.0 ? (thx * wy - thy * wx) / (b0 * b0) : 0.0) : 0.0;   // (w0 x w0' / |w0|^2; a zero tilt has no direction to turn: 0)
            q.given = c == kThy ? StopDb() : 0.0;
            q.invM = c == kThx ? invM[kThx] / b2 : invM[kThy];
            q.invMFree = q.invM;
            q.reach = c == kThx ? rRim * sB : rRim;
            q.maxMove = c == kThx ? 0.05 / sB : 0.05;
            return q;
         }
         q.rate = c == kZ ? vz : c == kThx ? wx : wy;
         q.invM = massless && c == kZ ? 0.0 : invM[c];   // (massless: the height has no unknown, held at rest, given 0: no body a ball pushes off)
         q.invMFree = q.invM;
         q.reach = c == kZ ? 1.0 : massless ? rRim : reach;
         q.maxMove = c == kZ ? 2e-3 : 0.05;
         return q;
      }
      // the one-pass bound (ContactMovingPart::EnergyCap, ContactBumperPart, design.md AGREED item 4b): RestJ: the book's Energy at the rest Reset places it in (on its seat, springs
      // against the weight, no tilt, the ring up, still), the least of its stored energy (INFERRED: the rest is that least; the table's slope tilts the true least by micro-joules);
      // SeatK: the skirt seat's linear stiffness (N/m) for the squash term past it
      double RestJ() const { return restJ; }
      double SeatK() const { return kSeat; }
      double KineticJ() const override { return massless ? 0.5 * mR * vr * vr : 0.5 * m * vz * vz + 0.5 * I * (wx * wx + wy * wy) + 0.5 * mR * vr * vr; }
      double Energy(const Ball *, int) const override
      {
         if (massless)   // (2.2R: the skirt holds V(w) only)
            return KineticJ() + MlV(thx, thy) + mR * set->g.z * dr + fReturn * dr + 0.5 * kReturn * dr * dr;
         const Pose q = PoseAt(nullptr);
         const double dq = D(q), s = zRest - z;
         return KineticJ() + VSmooth(q) + fSpring * s + 0.5 * kSpring * s * s + Seat(ALip(q), rLip * std::sqrt(q.A2)).V + Seat(-z, rRim * std::sqrt(q.A2)).V + fSpoon * dq + 0.5 * kSpoon * dq * dq + mR * set->g.z * dr + fReturn * dr + 0.5 * kReturn * dr * dr;
      }
      // The step's facts, from the state now (accuracy only): the group holds the factors
      void StepFacts(const Ball *, int, const GroupStep::Settings &gs, GroupStep::StepFactList &f) override
      {
         const Pose q = PoseAt(nullptr);
         const double tw = std::sqrt(wx * wx + wy * wy), b = std::sqrt(q.A2);
         const auto seat = [&](const bool lip, const double a, const double r, const double om, const int whyIn, const int whyGap) {
            const double rate = std::fabs(vz) + r * tw;
            if (a > -r * b)
               f.Stiffness(om, rate <= gs.vSteady, whyIn);
            else if (f.predictOn)   // (touch_predict design 3.8f: within d at the start engaged; else left out of the step's solve, SpringsOut: no limit)
            {
               double vc, gap;
               SeatNow(q, lip, gap, vc);
               f.Spring(gap, vc, om, whyGap);
            }
            else if (rate > 1e-9)
               f.Approach(-a - r * b, rate, om, whyGap);   // (touch_predict 0: today's bound)
         };
         if (!massless)   // (massless: no seats)
         {
            seat(true, ALip(q), rLip, omLip, 1, 2);
            seat(false, -z, rRim, omRim, 3, 4);
         }
         if (tw > 1e-6 && !massless)   // (massless: no turn fact; its tilt has no inertia to carry a turn, the damper's time below sets its step)
            f.Turn(kTurnRadius, tw, 5);
         if (massless)   // (2.2R b2-9: the tilt damper's time constant c_t / H over V's stiffest direction at the tilt now: V's Hessian's larger eigenvalue r_rim (F_t / s + K_F),
         {               //  across w; along w r_rim (F_t beta_s^2 / s^3 + K_F) is the softer. 4.0 ms flat at the defaults)
            const double s = std::sqrt(thx * thx + thy * thy + kBetaS * kBetaS);
            f.TimeConstant(mlCt / (rRim * (mlFt / s + mlKF)), 9);
         }
         // the coil: the pulse's end, the current's own time, the steep field on a moving ring
         if (pulseActive)
            f.TimeLeft(pulseLeft, 6);
         const JB::Params &p = cfg.p;
         const double fr = Frac(dr), dLdx = cfg.coilD.b / (p.coil.bobbinMm * (fr + p.coil.x0) * (fr + p.coil.x0));
         const double target = CoilVolts() / p.coil.rOhm;
         if (std::fabs(iCoil - target) > 1e-3 * cfg.coilD.iss)
            f.TimeConstant(InductanceH(fr) / (p.coil.rOhm + dLdx * std::fabs(vr)), 7);
         if (ringStop == 0 && iCoil > 0.0)
            f.Field((fr + p.coil.x0) * bobbin, std::fabs(vr), CoilModel::Force(p.coil, cfg.coilD, fr, iCoil) / mR, 8);
      }
      bool BeginStep(const Ball *, int, const double h, double *x, const int off) override
      {
         if (!massless)
            x[off + kZ] = vz * h;
         if (sStop)   // (on the stop: the direction's move at its rate; pinned in this step (2.2R d2): the direction the free solve reached, PinOnStop)
            x[off + Unk(kThx)] = gArrB0 >= 0.0 ? gArrDphi : (thx * wy - thy * wx) / (sB * sB) * h;
         else
         {
            x[off + Unk(kThx)] = wx * h;
            x[off + Unk(kThy)] = wy * h;
         }
         if (ringStop == 0)
            x[off + Unk(kR)] = vr * h;
         gH = h;
         gCoilOn = CoilOn();
         gVolts = CoilVolts();
         if (massless)   // (the step-start values below are the skirt with mass's: seats, spoon and the tilts' move identities, MoveOf; the massless rows read none)
            return true;
         const Pose q = PoseAt(nullptr);
         gD0 = D(q);
         gLip0 = Seat(ALip(q), rLip * std::sqrt(q.A2)).V;
         gRim0 = Seat(-z, rRim * std::sqrt(q.A2)).V;
         gALip0 = ALip(q);
         gCz0 = q.Cz;
         gA20 = q.A2;
         gCx0 = q.cx;
         gSx0 = q.sx;
         gCy0 = q.cy;
         return true;
      }
      bool Eval(const double *x, const int off, const double h, V3 *, V3 *, double *Res, GroupStep::Jac J) override
      {
         double r[3];
         if (massless)
         {
            MlRows(x, off, h, r, J);
         }
         else if (J)   // its own block by differences of its own rows: closed forms, so they are cheap, and the seats are C1 only. (A shared analytic form is a cost matter, rule 9)
         {
            double xp[3] = { x[off], x[off + 1], x[off + 2] }, rp[3], rm[3];
            StepLosses ignore;
            for (int c = 0; c < 3; c++)
            {
               const double e = (c == kZ ? 1e-9 : 1e-8) + 1e-6 * std::fabs(x[off + c]);
               xp[c] = x[off + c] + e;
               RowsTerms(xp, h, rp, ignore, &rtP);   // (the terms traced: copies only, the halved line's slopes)
               xp[c] = x[off + c] - e;
               RowsTerms(xp, h, rm, ignore, &rtM);
               xp[c] = x[off + c];
               for (int a = 0; a < 3; a++)
                  J[off + a][off + c] += (rp[a] - rm[a]) / (2.0 * e);
               eNow[c] = e;
               for (int k = 0; k < 6; k++)
                  for (int a = 0; a < 3; a++)
                     slopeNow[c][k][a] = (TermOf(rtP, k)[a] - TermOf(rtM, k)[a]) / (2.0 * e);
            }
            slopeSet = true;
         }
         if (!massless)
            Rows(x + off, h, r, gLoss);
         if (!massless)   // (the halved line's history: this evaluation, copies only; the skirt with mass's terms: the massless rows keep none)
         {
            HistE &he = hist[histN % kHist];
            he.t = rt;
            he.hasSlope = slopeSet;
            std::memcpy(he.slope, slopeNow, sizeof slopeNow);
            std::memcpy(he.e, eNow, sizeof eNow);
            if (++histN > (1 << 30))
               histN = kHist + histN % kHist;
         }
         for (int a = 0; a < 3; a++)
            if (Unk(a) >= 0)
               Res[off + Unk(a)] = r[a];
         // the ring: weight, return spring and viscous loss over the move; the coil and its force over the same move
         gDrive = gRingLoss = 0.0;
         const double dx = ringStop == 0 ? x[off + Unk(kR)] : 0.0;
         double dF = 0.0;   // the coil force's exact slope over the move, d force / d dx (N/m; CoilOver, only with the ring free and a Jacobian asked)
         gCoil = CoilOver(dx, h, J && ringStop == 0 ? &dF : nullptr);
         gFCoil = gCoil.force;
         if (ringStop != 0)
            return true;
         const double fe = fReturn + kReturn * (dr + 0.5 * dx) + mR * set->g.z;
         Res[off + Unk(kR)] = GroupStep::InertiaRow(dx, vr, mR, h) + h * (fe - gFCoil) + cRing * dx;
         gDrive = gFCoil * dx;
         gRingLoss = cRing * dx * dx / h;
         if (J)   // (the coil's term exact from its own circuit step (2.2R d3, audit1 #4): the magnet's pull, a negative stiffness, the inductance's change and the back EMF)
            J[off + Unk(kR)][off + Unk(kR)] += GroupStep::InertiaSlope(mR, h) + 0.5 * h * kReturn + cRing - h * dF;
         return true;
      }
      void Loads(const double *q, const V3 &) override
      {
         gLoad = q[kR];
         gLoadRad = sStop ? q[kThy] : 0.0;   // (Q_b: the size column is the pose's direction, ProbeSkirtRv)
         for (int a = 0; a < 3; a++)   // (diagnostics: the row terms' ctc)
            gCtcQ[a] = q[a];
      }
      // diagnostics (VPX_SKIRT_ROW_TRACE=1, with VPX_GROUP_ROUND_TRACE): the skirt's three rows term by term at the round's last evaluation, in the round trace's units (m/s: the row x invM x reach),
      // with the move, the step-start tilt, and each function's chord: its change df (MoveOf) and the mismatch df - g . dq
      static bool SkirtRowTraceOn() { static const bool on = []() { const char *const e = getenv("VPX_SKIRT_ROW_TRACE"); return e != nullptr && atoi(e) != 0; }(); return on; }
      std::string RowNote() const override
      {
         if (!SkirtRowTraceOn())
            return std::string();
         return TermsNote(-1);
      }
      // the halved line (GroupStep::Group::LogHalved): each failed attempt's skirt rows term by term at its last round, the format of RowNote
      void KeepFailNote(const int slot, const double *, const int) override
      {
         if (slot >= 0 && slot < GroupStep::Group::kHalveDiag)
         {
            failRt[slot] = rt;
            const int n = std::min(histN, kHist);
            failHistN[slot] = n;
            for (int i = 0; i < n; i++)   // oldest first
               failHist[slot][i] = hist[(histN - n + i) % kHist];
         }
         histN = 0;
      }
      std::string FailNote(const int slot) const override { return slot >= 0 && slot < GroupStep::Group::kHalveDiag ? TermsNote(slot) + HistNote(slot) : std::string(); }
      // the failed attempt's last evaluations, each against the one before: the move per coordinate (m, rad), the branches (lip on/Abar/Cbar/mu0, rim the same, spring, spoon),
      // and per row and term its change d against its slope x the move p (m/s as RowNote; the slope of the latest Jacobian before; ctc: its change only)
      std::string HistNote(const int slot) const
      {
         std::string o;
         char s[200];
         static const char *const tn[6] = { "inert", "grav", "spring", "seat", "spoon", "damp" }, *const rn[3] = { "z", "thx", "thy" };
         const HistE *const H = failHist[slot];
         if (failHistN[slot] > 0)
         {
            snprintf(s, sizeof s, " || jac e z %.3g m thx %.3g thy %.3g rad", H[failHistN[slot] - 1].e[0], H[failHistN[slot] - 1].e[1], H[failHistN[slot] - 1].e[2]);
            o += s;
         }
         for (int i = 1; i < failHistN[slot]; i++)
         {
            const HistE &e0 = H[i - 1], &e1 = H[i];
            double d[3];
            for (int c = 0; c < 3; c++)
               d[c] = e1.t.dq[c] - e0.t.dq[c];
            char st0[11], st1[11];
            for (int k = 0; k < 10; k++)
            {
               st0[k] = (char)('0' + e0.t.st[k]);
               st1[k] = (char)('0' + e1.t.st[k]);
            }
            st0[10] = st1[10] = 0;
            snprintf(s, sizeof s, " || ev%d move z %.3g thx %.3g thy %.3g st %s>%s", i, d[0], d[1], d[2], st0, st1);
            o += s;
            for (int a = 0; a < 3; a++)
            {
               const double sc = invM[a] * (a == kZ ? 1.0 : reach);
               o += std::string(" | ") + rn[a] + ":";
               for (int k = 0; k < 6; k++)
               {
                  const double dt = (TermOf(e1.t, k)[a] - TermOf(e0.t, k)[a]) * sc;
                  double p = 0.0;
                  for (int c = 0; c < 3; c++)
                     p += e0.slope[c][k][a] * d[c];
                  p *= sc;
                  if (dt == 0.0 && p == 0.0)
                     continue;
                  snprintf(s, sizeof s, " %s d %.4g p %.4g", tn[k], dt, e0.hasSlope ? p : 0.0);
                  o += s;
               }
               snprintf(s, sizeof s, " ctc d %.4g own %.4g", (e1.t.ctc[a] - e0.t.ctc[a]) * sc, (e1.t.own[a] + e1.t.ctc[a]) * sc);
               o += s;
            }
            // each seat's force (SeatForceAt, sd): V0 and V1 - V0; the branch taken (ch chord, md midpoint) with the chord's and the midpoint's estimated errors; da, dA;
            // dVa and dVb; Abar and Cbar with the midpoint's; mu and s1 - s0; then each one's change from the evaluation before and its share of the seat term's thx change (m/s as
            // above: h mu dAbar tiltA cz, h mu dCbar ca, h dmu (Abar tiltA cz + Cbar ca)) and the seat's whole thx change
            static const char *const sn[2] = { "lip", "rim" };
            for (int j = 0; j < 2; j++)
            {
               const double *const a0 = e0.t.sd[j], *const a1 = e1.t.sd[j];
               if (e1.t.st[4 * j] == 0 && e0.t.st[4 * j] == 0)
                  continue;
               char w[700];
               const double sc = invM[kThx] * reach;
               const auto X = [](const double *v) { return v[20] * v[13] * (v[9] * v[15] * v[16] + v[11] * v[18]); };
               snprintf(w, sizeof w, " | %s V0 %.17g V1-V0 %.4g %s ech %.3g emd %.3g da %.4g dA %.4g dVa %.6g dVb %.6g A %.9g Am %.9g C %.9g Cm %.9g mu %.12g ds %.4g"
                                     " | ch dV0 %.3g ddVa %.3g ddVb %.3g dAbar %.3g dCbar %.3g dmu %.3g thx A %.3g C %.3g mu %.3g seat %.3g",
                        sn[j], a1[0], a1[1] - a1[0], a1[8] != 0.0 ? "ch" : "md", a1[2], a1[3], a1[4], a1[5], a1[6], a1[7],
                        a1[9], a1[10], a1[11], a1[12], a1[13], a1[14],
                        a1[0] - a0[0], a1[6] - a0[6], a1[7] - a0[7], a1[9] - a0[9], a1[11] - a0[11], a1[13] - a0[13],
                        a1[20] * a1[13] * (a1[9] - a0[9]) * a1[15] * a1[16] * sc, a1[20] * a1[13] * (a1[11] - a0[11]) * a1[18] * sc,
                        a1[20] * (a1[13] - a0[13]) * (a0[9] * a0[15] * a0[16] + a0[11] * a0[18]) * sc, (X(a1) - X(a0)) * sc);
               o += w;
            }
         }
         return o;
      }
      std::string TermsNote(const int slot) const   // (slot -1: the last evaluation's terms)
      {
         const auto &t = slot < 0 ? rt : failRt[slot];
         char line[2400];
         int n = snprintf(line, sizeof line, "skirt dq z %.6g thx %.6g thy %.6g th0 %.9g %.9g |", t.dq[0], t.dq[1], t.dq[2], thx, thy);
         static const char *const gn[4] = { "Vs", "Cz", "A2", "D" };
         for (int k = 0; k < 4; k++)
            n += snprintf(line + n, sizeof line - n, " %s df %.6g mis %.4g;", gn[k], t.df[k], t.mis[k]);
         static const char *const rn[3] = { "z", "thx", "thy" };
         for (int a = 0; a < 3; a++)
         {
            const double s = invM[a] * (a == kZ ? 1.0 : reach);
            n += snprintf(line + n, sizeof line - n, " | %s: inert %.15g grav %.15g spring %.15g seat %.15g spoon %.15g damp %.15g ctc %.15g own %.6g own+ctc %.6g", rn[a], t.inert[a] * s, t.grav[a] * s,
                          t.spring[a] * s, t.seat[a] * s, t.spoon[a] * s, t.damp[a] * s, t.ctc[a] * s, t.own[a] * s, (t.own[a] + t.ctc[a]) * s);
         }
         return line;
      }
      // The ring past a stop over the move. With no move (the group's test of where the step starts): a ring leaving a stop isn't on it, and how far off it counts by its rate, so the search for the next arrival doesn't start at the stop it left
      // stops: bit 0 the ring's rest, bit 1 the end of its stroke
      double StopExcess(const double *x, const int off, const unsigned mask = ~0u) const override
      {
         double e = -INFINITY, es = -INFINITY;
         bool arrR = true, arrS = true;
         if (ringStop == 0)
         {
            const double dx = x[off + Unk(kR)], x1 = dr + dx;
            const bool nearRest = x1 < 0.5 * stroke;
            arrR = nearRest ? GroupStep::EndRate(dx, vr, gH) < 0.0 : GroupStep::EndRate(dx, vr, gH) > 0.0;
            if (mask & 1u)
               e = std::max(e, -x1);
            if (mask & 2u)
               e = std::max(e, x1 - stroke);
         }
         // bit 2: the massless skirt's rigid stop (2.2R d), |w1| - beta_f; arriving while the size still grows at the move's end (w1 . dw > 0)
         if (massless && !sStop && (mask & 4u))
         {
            const double dx = x[off + Unk(kThx)], dy = x[off + Unk(kThy)], w1x = thx + dx, w1y = thy + dy;
            es = std::hypot(w1x, w1y) - mlBf;
            arrS = w1x * dx + w1y * dy > 0.0;
         }
         gArriving = es > e ? arrS : arrR;
         return std::max(e, es);
      }
      // touch_predict piece 3 (design 3.2a): the same stops at the step's start (bit 0 the rest, bit 1 the stroke's end) on dr, the ring's mass, each stop's own Hertz k
      // (contactbumper.h: cfg.kRest the rest's rubber, cfg.kCoil the stroke end's steel; the values its contact time takes) for d. None while on a stop (no unknown)
      int StopsNow(const double *acc, GroupStep::StopNow *out, const int max) const override
      {
         if (ringStop != 0 || max < 2)
            return 0;
         int n = 0;
         const double ar = acc != nullptr ? acc[kR] : 0.0;
         const auto add = [&](const double gap, const double v, const double a, const double k, const int side, const unsigned id) {
            if (!(gap > 0.0))
               return;
            GroupStep::StopNow &o = out[n++];
            o.gap = gap, o.v = v, o.a = a, o.vs = 0.0, o.m = mR, o.k = k, o.coord = kR, o.side = side, o.id = id;
         };
         add(dr, -vr, -ar, cfg.kRest, -1, 1u);
         add(stroke - dr, vr, ar, cfg.kCoil, 1, 2u);
         return n;
      }
      unsigned CrossingStops(const double *x, const int off) const override
      {
         const bool arriving = gArriving;   // (what the last StopExcess found stays for ArrivingAtStop)
         unsigned m = 0u;
         for (unsigned b = 1u; b <= 4u; b <<= 1)
            if (StopExcess(x, off, b) > 0.0)
               m |= b;
         gArriving = arriving;
         return m;
      }
      bool ArrivingAtStop() const override { return gArriving; }
      // bit 2, the massless skirt's rigid stop (2.2R d2): its tilt has no inertia, so reaching beta_f is no impact; the ring's stops (bits 0, 1) are impacts
      bool StopsMassless(const unsigned mask) const override { return massless && mask != 0u && (mask & ~4u) == 0u; }
      // On its stop and the move just solved would take it past: it stays, the small speed it had goes. Stop rule 1 (bounce), runs/2026-11-22-touch-predict/design.md 3.2d:
      // within d at the start (touch_predict: stopNear > 0) it is on the stop whatever its start rate
      bool PinOnStop(const double *x, const int off) override
      {
         // every move read out of x first, in the layout the solve used (Unk changes with sStop); the state changes after, and only these locals are used then
         const bool freeS = massless && !sStop, pastR = ringStop == 0 && StopExcess(x, off, 3u) > 0.0;
         const double dx = freeS ? x[off + Unk(kThx)] : 0.0, dy = freeS ? x[off + Unk(kThy)] : 0.0, dxR = ringStop == 0 ? x[off + Unk(kR)] : 0.0;
         bool pinS = false;
         // (2.2R d2: a free move that ends past beta_f is on the stop whatever its start size: no inertia, no impact; the same step is solved again on it, the size moving
         //  from b0 = |w0| to beta_f, given (Coord), the direction the unknown, first guessed where this solve took it. Freed by FreedByStep in this step and past again: it stays)
         if (freeS && std::hypot(thx + dx, thy + dy) > mlBf)
         {
            sStop = true;
            sB = mlBf;
            gArrB0 = std::hypot(thx, thy);
            gArrDphi = std::remainder(std::atan2(thy + dy, thx + dx) - std::atan2(thy, thx), 2.0 * GroupStep::kPi);
            sEnter++;
            pinS = true;
         }
         const bool pinR = pastR && PinRing(dxR);   // (the ring only when the move takes it past its own stop)
         return pinR || pinS;
      }
      bool PinRing(const double dx)   // dx: the ring's move, read from x before any state changed
      {
         if (ringStop != 0)
            return false;
         const bool rest = dr + dx < 0.5 * stroke;
         if (!(stopNear > 0.0) && !gTriedFree && (rest ? vr > 0.0 : vr < 0.0))
            return false;
         gPendingStopJ += 0.5 * mR * vr * vr;
         vr = 0.0;
         ringStop = rest ? -1 : 1;
         return true;
      }
      // On a stop, and the step's forces (coil, weight, spring, the ball) take it off: it has an unknown, and the step is solved again. Once a step: if that move presses it back, it stays for this step (PinOnStop)
      bool FreedByStep() override
      {
         bool freedS = false;
         if (sStop && !gTriedFreeS)   // (2.2R d2: the playfield's push P on the size, as the solve just found it (MlRows); P < 0: off the stop, solved again free. Once a step)
         {
            if (gStopP < 0.0)
            {
               sStop = false;
               gTriedFreeS = true;
               sLeave++;
               freedS = true;
            }
         }
         return FreeRing() || freedS;
      }
      bool FreeRing()
      {
         if (ringStop == 0 || gTriedFree)
            return false;
         const double net = RingNetDown();
         if (ringStop < 0 ? net <= 0.0 : net >= 0.0)
            return false;
         ringStop = 0;
         vr = 0.0;
         gTriedFree = true;
         return true;
      }
      void Accept(const double *x, const int off, const double h, const bool onStop, double &driveJ, double &lossJ, bool &through) override
      {
         // every move read out of x first, in the layout the solve used (Unk changes with sStop below); only these locals are used after
         const double dzM = massless ? 0.0 : x[off + kZ], dxR = ringStop == 0 ? x[off + Unk(kR)] : 0.0;
         // (massless: no inertia, the step's mean rate, the next step's first guess; the height has no unknown and stays)
         double dtx = x[off + Unk(kThx)], dty = sStop ? 0.0 : x[off + Unk(kThy)];
         if (sStop)   // (on the stop: the direction's move to w1 = sB e(phi0 + dphi), from w0 whatever its size: the arrival step's too, 2.2R d2)
         {
            const double ph = std::atan2(thy, thx) + dtx;
            dtx = sB * std::cos(ph) - thx;
            dty = sB * std::sin(ph) - thy;
         }
         vz = massless ? 0.0 : GroupStep::EndRate(dzM, vz, h);
         wx = massless ? dtx / h : GroupStep::EndRate(dtx, wx, h);
         wy = massless ? dty / h : GroupStep::EndRate(dty, wy, h);
         if (!massless)
            z += dzM;
         thx += dtx;
         thy += dty;
         gArrB0 = -1.0;   // (the arrival's given move is done, |w| = sB now: the queries between steps (Coord, PoseAt, BeginStep) read b0 = sB, never this step's start)
         t += h;
         cb.free = ringStop == 0;
         cb.dx = dxR;
         cb.v0 = vr;
         cb.i0 = iCoil;
         cb.h = h;
         cb.load = gLoad;
         cb.dField = -FieldJ();
         double stopJ = gPendingStopJ;
         gPendingStopJ = 0.0;
         if (ringStop == 0)
         {
            const double dx = dxR;
            double v1 = GroupStep::EndRate(dx, vr, h);
            dr += dx;
            const bool rest = dr < 0.5 * stroke;
            if (onStop && (rest ? dr : stroke - dr) < (stopNear > 0.0 ? stopNear : 1e-7))   // (touch_predict: the taken stop's d, design 2.4)   // the impact: the rate reverses by the restitution; a rebound that would be back within the stop's own contact time never left it
            {
               const double vimp = std::fabs(v1), e = rest ? cfg.p.ringRestE : cfg.p.ringCoilE, vAfter = e * vimp;
               const double net = RingNetDown(), aIn = (rest ? -net : net) / mR;
               const double kStop = rest ? cfg.kRest : cfg.kCoil;
               // stop rule 1 (bounce), runs/2026-11-22-touch-predict/design.md 3.2d (touch_predict: stopNear > 0, the taken stop's d): a rebound whose rise against the
               // ring's net force toward the stop, vAfter^2 / (2 aIn), is within d stays on it
               const bool stays = aIn > 0.0 && (stopNear > 0.0 ? vAfter * vAfter <= 2.0 * aIn * stopNear
                                                               : vAfter <= 1e-12 || 2.0 * vAfter / aIn < 2.94 * std::pow(1.25 * mR / kStop, 0.4) * std::pow(vAfter, -0.2));
               stopJ += 0.5 * mR * (stays ? vimp * vimp : vimp * vimp - vAfter * vAfter);
               if (rest)
               {
                  bk.restHits++;
                  if (bk.tFirstRestHit < 0.0)
                  {
                     bk.tFirstRestHit = t;
                     bk.vFirstRestHit = vimp;
                  }
                  bk.tLastRestHit = t;
               }
               else
               {
                  bk.coilHits++;
                  if (bk.tFirstCoilHit < 0.0)
                  {
                     bk.tFirstCoilHit = t;
                     bk.vFirstCoilHit = vimp;
                  }
                  bk.tLastCoilHit = t;
               }
               v1 = stays ? 0.0 : (rest ? vAfter : -vAfter);
               if (stays)
                  ringStop = rest ? -1 : 1;
            }
            vr = v1;
         }
         gTriedFree = false;
         iCoil = gCoil.i1;
         // the step's coil balance, a diagnostic: what the circuit supplied, the field's change and the work
         {
            const JB::Params &pc = cfg.p;
            cb.dField += FieldJ();
            cb.elec = gVolts * gCoil.meanI * h;
            cb.res = pc.coil.rOhm * gCoil.meanI2 * h;
            cb.work = gDrive;
            cb.i1 = iCoil;
            cb.v1 = vr;
         }
         bk.elecJ += gVolts * gCoil.meanI * h;
         bk.resistJ += cfg.p.coil.rOhm * gCoil.meanI2 * h;
         bk.coilJ += gDrive;
         bk.ringStopJ += stopJ;
         bk.ringViscousJ += gRingLoss;
         bk.lipJ += gLoss.lip;
         bk.floorJ += gLoss.rim;
         bk.spoonJ += gLoss.spoon;
         bk.springJ += gLoss.spring;
         bk.viscousJ += gLoss.viscous;
         // the coil's work; and the balls' work on the skirt's size over its given move (2.2R d2, gSizeW = Q_b db), which the group books as a drive on the balls
         // (groupstep.h Eval: driveW -= qF qEnd for a coordinate with no unknown): it arrives here and goes into V, the damper and the stop (gLoss), so the size's move is no drive
         driveJ = gDrive + gSizeW;
         lossJ = gLoss.lip + gLoss.rim + gLoss.spoon + gLoss.spring + gLoss.viscous + stopJ + gRingLoss;
         through = false;
         coilOnS = gCoilOn ? coilOnS + h : 0.0;
         coilOnMaxS = std::max(coilOnMaxS, coilOnS);
         // the pulse's clock, then the switch at the step's end; in pulse mode a closure fires one pulse, re-armed when the pulse is over and the switch has opened
         if (gCoilOn && pulseActive)
         {
            pulseLeft -= h;
            if (pulseLeft <= 1e-12)
            {
               pulseActive = false;
               bk.tPulseEnd = t;
            }
         }
         const double d = FollowerD();
         if (!closed && d >= dClose)
         {
            closed = true;
            closures++;
            if (tClose < 0.0)
               tClose = t;
            swLog.push_back(1);
            if (cfg.p.mode == JB::DriveMode::Pulse && coilEnabled && pulseArmed && !pulseActive && !pulsePending)
            {
               pulsePending = true;   // armed here, started at a cycle's start (CycleStart)
               pulseArmed = false;
               pendingS = cfg.p.coilDelayMs * 1e-3;
            }
         }
         else if (closed && d <= dOpen)
         {
            closed = false;
            swLog.push_back(0);
         }
         if (!pulseActive && !pulsePending && !closed)
            pulseArmed = true;
      }
      void ScaleSpeeds(const double f) override { vz *= f; wx *= f; wy *= f; vr *= f; }
      void ExplicitMove(const double *Res, const int off, const double h, double *x) const override
      {
         for (int c = 0; c < NumCoords(); c++)
            if (const int d = DofOf(c); d >= 0 && !(massless && (c == kThx || c == kThy)))   // (massless: the tilts have no inertia to move them, b2-4c: no move here; the next solve finds their balance)
               x[off + d] -= Res[off + d] * h * Coord(c).invM * 0.5;
      }

   private:
      // the coil's place: 0 with the ring on its coil stop
      double Frac(const double drop) const { return std::max(0.0, (stroke - drop) / bobbin + cfg.p.plungerClosedFrac); }
      double InductanceH(const double fr) const { return (cfg.coilD.a + cfg.coilD.b / (fr + cfg.p.coil.x0)) * 1e-3; }
      // the circuit and the force over the move dx, from the step's start; dF (if not null): the force's exact slope d force / d dx (CoilModel::OverLoop's chain, 2.2R d3),
      // the move's end place Frac(dr + dx) = max(0, (stroke - dr - dx) / bobbin + closed) moving at -1 / bobbin where it is above 0, held (slope 0) where max holds it at 0
      CoilModel::OverMove CoilOver(const double dx, const double h, double *const dF = nullptr) const
      {
         const double f1Raw = (stroke - (dr + dx)) / bobbin + cfg.p.plungerClosedFrac;   // (Frac's own expression, before its max)
         return CoilModel::Over(cfg.p.coil, cfg.coilD, Frac(dr), Frac(dr + dx), dx, gVolts, iCoil, h, f1Raw > 0.0 ? -1.0 / bobbin : 0.0, dF);
      }
      // the net force on the ring without its stops, this step's coil and ball, down positive
      double RingNetDown() const { return gFCoil - mR * set->g.z - (fReturn + kReturn * dr) + gLoad; }
      static constexpr double kTurnRadius = 0.125;   // with the group's turn limit of 2 deg: the skirt turns at most 0.25 deg a step (the design's first value)
      // ---- the massless skirt's tilt as one rotation (2.2R b2-1a): w = (u, v, 0), R(w) x = C x + S w x x + T w (w.x), C, S, T of b^2 = |w|^2 and their two b^2-derivatives,
      // the series below b^2 1e-6 (runs/2026-12-04-skirt-paper/p24b.py CST, Rot, dRot, d2Rot)
      static void RvCST(const double q, double C[3], double S[3], double T[3])
      {
         if (q < 1e-6)
         {
            C[0] = 1.0 - q / 2.0 + q * q / 24.0 - q * q * q / 720.0; C[1] = -0.5 + q / 12.0 - q * q / 240.0; C[2] = 1.0 / 12.0 - q / 120.0;
            S[0] = 1.0 - q / 6.0 + q * q / 120.0 - q * q * q / 5040.0; S[1] = -1.0 / 6.0 + q / 60.0 - q * q / 1680.0; S[2] = 1.0 / 60.0 - q / 840.0;
            T[0] = 0.5 - q / 24.0 + q * q / 720.0 - q * q * q / 40320.0; T[1] = -1.0 / 24.0 + q / 360.0 - q * q / 13440.0; T[2] = 1.0 / 360.0 - q / 6720.0;
            return;
         }
         const double b = std::sqrt(q), c = std::cos(b), Sv = std::sin(b) / b;
         C[0] = c; C[1] = -Sv / 2.0;
         S[0] = Sv; S[1] = (c - Sv) / (2.0 * q);
         C[2] = -S[1] / 2.0;
         S[2] = (C[1] - S[1]) / (2.0 * q) - (c - Sv) / (2.0 * q * q);
         T[0] = (1.0 - c) / q; T[1] = (Sv / 2.0 - T[0]) / q; T[2] = (S[1] / 2.0 - T[1]) / q - (Sv / 2.0 - T[0]) / q / q;
      }
      static V3 RvRot(const double wu, const double wv, const V3 &x)
      {
         double C[3], S[3], T[3];
         RvCST(wu * wu + wv * wv, C, S, T);
         const V3 w(wu, wv, 0.0);
         return x * C[0] + w.Cross(x) * S[0] + w * (T[0] * w.Dot(x));
      }
      // d(R(w) x)/dw_k, k = 0, 1
      static void RvDRot(const double wu, const double wv, const V3 &x, V3 out[2])
      {
         double C[3], S[3], T[3];
         RvCST(wu * wu + wv * wv, C, S, T);
         const V3 w(wu, wv, 0.0), base = x * C[1] + w.Cross(x) * S[1] + w * (T[1] * w.Dot(x));
         const double wk[2] = { wu, wv }, xk[2] = { x.x, x.y };
         for (int k = 0; k < 2; k++)
         {
            const V3 e(k == 0 ? 1.0 : 0.0, k == 1 ? 1.0 : 0.0, 0.0);
            out[k] = base * (2.0 * wk[k]) + e.Cross(x) * S[0] + (e * w.Dot(x) + w * xk[k]) * T[0];
         }
      }
      // d2(R(w) x)/dw_k dw_l
      static void RvD2Rot(const double wu, const double wv, const V3 &x, V3 out[2][2])
      {
         double C[3], S[3], T[3];
         RvCST(wu * wu + wv * wv, C, S, T);
         const V3 w(wu, wv, 0.0), b1 = x * C[1] + w.Cross(x) * S[1] + w * (T[1] * w.Dot(x)), b2 = x * C[2] + w.Cross(x) * S[2] + w * (T[2] * w.Dot(x));
         const double wk[2] = { wu, wv }, xk[2] = { x.x, x.y };
         const V3 E[2] = { V3(1.0, 0.0, 0.0), V3(0.0, 1.0, 0.0) };
         for (int k = 0; k < 2; k++)
            for (int l = 0; l < 2; l++)
            {
               V3 v = b1 * (k == l ? 2.0 : 0.0) + b2 * (4.0 * wk[k] * wk[l]);
               v = v + (E[l].Cross(x) * S[1] + (E[l] * w.Dot(x) + w * xk[l]) * T[1]) * (2.0 * wk[k]);
               v = v + (E[k].Cross(x) * S[1] + (E[k] * w.Dot(x) + w * xk[k]) * T[1]) * (2.0 * wk[l]);
               out[k][l] = v + (E[k] * xk[l] + E[l] * xk[k]) * T[0];
            }
      }
      struct Pose
      {
         double z, cx, sx, cy, sy, Cz, A2;   // A2: the tilt's sine squared; Cz its cosine (with mass: the two angles' cosines and sines)
         double tx = 0.0, ty = 0.0;          // the two angles (with mass); massless the rotation w = (tx, ty)
         double off = 0.0;                   // the pivot above the profile's origin in the body: 0 with mass (the flat bottom's centre), tIn massless (its top centre, 2.2R b2-1)
         double ux = 1.0, uy = 0.0;          // massless on the stop: the tilt's direction e(phi) at this pose, d w / d size (2.2R d2; the size column, ProbeSkirtRv)
         bool rv = false;                    // massless: the tilt is one rotation R(w) (2.2R b2-1a), M its matrix (body to world, column j = R e_j)
         double M[3][3] = {};
         V3 ToBody(const V3 &p) const
         {
            if (rv)
            {
               const V3 r(p.x, p.y, p.z - z - off);
               return V3(M[0][0] * r.x + M[1][0] * r.y + M[2][0] * r.z, M[0][1] * r.x + M[1][1] * r.y + M[2][1] * r.z, M[0][2] * r.x + M[1][2] * r.y + M[2][2] * r.z + off);
            }
            const V3 r(p.x, p.y, p.z - z - off), a(r.x, cx * r.y + sx * r.z, -sx * r.y + cx * r.z);
            return V3(cy * a.x - sy * a.z, a.y, sy * a.x + cy * a.z + off);
         }
         V3 Rotate(const V3 &b) const
         {
            if (rv)
               return V3(M[0][0] * b.x + M[0][1] * b.y + M[0][2] * b.z, M[1][0] * b.x + M[1][1] * b.y + M[1][2] * b.z, M[2][0] * b.x + M[2][1] * b.y + M[2][2] * b.z);
            const V3 a(cy * b.x + sy * b.z, b.y, -sy * b.x + cy * b.z);
            return V3(a.x, cx * a.y - sx * a.z, sx * a.y + cx * a.z);
         }
      };
      // The pose with the coordinates moved by dq (null = where they are); s scales the move (0.5: mid-step)
      Pose PoseAt(const double *const dq, const double s = 1.0) const
      {
         Pose q;
         double tx = thx + (dq != nullptr ? s * dq[kThx] : 0.0), ty = thy + (dq != nullptr ? s * dq[kThy] : 0.0);
         if (sStop)   // (on the stop: dq[kThx] the direction's move, dq[kThy] the size's given move (Coord: db = sB - b0 over the arrival step, else 0; 2.2R d2);
         {            //  the size sB - (db - s dq[kThy]): sB exactly at the end, b0 at the start; the direction phi0 + s dq[kThx]; the state now (dq null): w0, its direction)
            const double ph = std::atan2(thy, thx) + (dq != nullptr ? s * dq[kThx] : 0.0);
            q.ux = std::cos(ph);
            q.uy = std::sin(ph);
            if (dq != nullptr)
            {
               const double b = sB - (StopDb() - s * dq[kThy]);
               tx = b * q.ux;
               ty = b * q.uy;
            }
         }
         q.tx = tx;
         q.ty = ty;
         q.z = z + (dq != nullptr ? s * dq[kZ] : 0.0);
         q.off = massless ? tIn : 0.0;
         if (massless)   // (one rotation R(w): M = C I + S [w]x + T w w^T, w_z = 0; Cz = M_zz = C, A2 = 1 - C^2 = sin^2 |w|)
         {
            double C[3], S[3], T[3];
            const double b2 = tx * tx + ty * ty;
            RvCST(b2, C, S, T);
            q.rv = true;
            q.M[0][0] = C[0] + T[0] * tx * tx; q.M[0][1] = T[0] * tx * ty;        q.M[0][2] = S[0] * ty;
            q.M[1][0] = T[0] * tx * ty;        q.M[1][1] = C[0] + T[0] * ty * ty; q.M[1][2] = -S[0] * tx;
            q.M[2][0] = -S[0] * ty;            q.M[2][1] = S[0] * tx;             q.M[2][2] = C[0];
            q.Cz = C[0];
            q.A2 = S[0] * S[0] * b2;
            q.cx = q.cy = 1.0;
            q.sx = q.sy = 0.0;
            return q;
         }
         q.cx = std::cos(tx);
         q.sx = std::sin(tx);
         q.cy = std::cos(ty);
         q.sy = std::sin(ty);
         q.Cz = q.cx * q.cy;
         q.A2 = q.cx * q.cx * q.sy * q.sy + q.sx * q.sx;
         return q;
      }
      // ProbeSkirt with the tilt one rotation w (massless, 2.2R b2-1a): the columns d(R(w) x)/dw_k (x the ball's centre from the pivot for the slope, the surface point for its
      // speed), the spin per unit rate of w_k A(w) e_k = S e_k + T w x e_k + U w w_k (U = (1 - S) / b^2), and the depth's Hessian over (centre, columns) (2.2R i3 piece 2; paper
      // 24b term 5 with paper 29's profile: H = -(Jq^T Hqq Jq + sum_i gq_i d2q_i), q = R(-w)(c - P); Hqq = gr Hr (the taper's round cone: nc_r Hr, its meridian flat, paper 31 item 1;
      // lip flat: 0) plus on a vertex or the rim round Jrz^T (I - u u^T) / |p - v| Jrz; the piece the probe chose fixes the side at a boundary).
      // The speed point is on the force's line (paper 30b): xs = q - nb (R - max(delta, 0) / 2) in the body frame from the pivot (q = b - piv, nb the probe's unit normal there),
      // the point the shared law's lever reaches (groupstep.h: rA = -n (R - dm+ / 2)). The friction half's slopes over the same (centre, columns) (papers 30, 30b; Hit::tn, tv, tw):
      // dn = -(I - n n^T) H_c / |g| (H_c the Hessian's centre rows); dV_k = d2R_kl(w) xs dw_l + dR_k(w) dxs, dxs = Jq - (R - dm+ / 2) dnb + nb ddelta^T / 2 (delta > 0),
      // dnb = (I - nb nb^T) Hqq Jq / |gq|, ddelta = -Jq^T gq; dom_k / dw_l = 2 w_l (S' e_k + T' w x e_k + U' w w_k) + T e_l x e_k + U (e_l w_k + w d_kl), U' = -(S' + U) / b^2.
      // On the stop each through w = sB (cos phi, sin phi), as the Hessian
      void ProbeSkirtRv(const V3 &c, const Pose &q, const V3 &b, const double rb, const double cb, const double sb, const JB::Revolve::Near &nr, const double R, Hit &h) const
      {
         const V3 piv(0.0, 0.0, q.off), xb = b - piv;
         const V3 nb = V3(nr.gr * cb, nr.gr * sb, nr.gz) * (1.0 / h.grad);   // (the probe's unit normal in the body frame)
         const double lev = R - 0.5 * std::max(h.delta, 0.0);   // (the lever from the ball's centre to the speed point)
         const V3 xs = xb - nb * lev;
         const double wu = q.tx, wv = q.ty, b2 = wu * wu + wv * wv;
         V3 cR[2], vR[2];
         RvDRot(wu, wv, xb, cR);
         RvDRot(wu, wv, xs, vR);
         double C[3], S[3], T[3];
         RvCST(b2, C, S, T);
         const double U = b2 < 1e-6 ? 1.0 / 6.0 - b2 / 120.0 + b2 * b2 / 5040.0 : (1.0 - S[0]) / b2;
         const V3 w(wu, wv, 0.0), E[2] = { V3(1.0, 0.0, 0.0), V3(0.0, 1.0, 0.0) };
         V3 om[2];
         for (int k = 0; k < 2; k++)
            om[k] = E[k] * S[0] + w.Cross(E[k]) * T[0] + w * (U * (k == 0 ? wu : wv));
         // the depth's Hessian over y = (c, w): q = R(-w) x, x = c - P (world, from the pivot)
         const V3 x(c.x, c.y, c.z - q.z - q.off);
         V3 dq[2], d2q[2][2], dqe[3][2];
         RvDRot(-wu, -wv, x, dq);
         RvD2Rot(-wu, -wv, x, d2q);
         for (int j = 0; j < 3; j++)
            RvDRot(-wu, -wv, V3(j == 0 ? 1.0 : 0.0, j == 1 ? 1.0 : 0.0, j == 2 ? 1.0 : 0.0), dqe[j]);
         double Jq[3][5];   // d q / d y: R(-w) = M^T on the centre, -dRot(-w, x) on w
         for (int i = 0; i < 3; i++)
         {
            for (int j = 0; j < 3; j++)
               Jq[i][j] = q.M[j][i];
            for (int k = 0; k < 2; k++)
               Jq[i][3 + k] = -(i == 0 ? dq[k].x : i == 1 ? dq[k].y : dq[k].z);
         }
         const double gq[3] = { nr.gr * cb, nr.gr * sb, nr.gz };
         double Hqq[3][3];
         ProfileHqq(nr, rb, cb, sb, Hqq);   // (the profile's own Hessian: the rule the ring and body share)
         double Hy[5][5];
         for (int p = 0; p < 5; p++)
            for (int r = 0; r < 5; r++)
            {
               double a = 0.0;
               for (int i = 0; i < 3; i++)
                  for (int j = 0; j < 3; j++)
                     a += Jq[i][p] * Hqq[i][j] * Jq[j][r];
               // sum_i gq_i d2q_i: centre-centre 0; centre j, w k: -dRot(-w, e_j)_k; w k, w l: d2Rot(-w, x)_kl
               double s2 = 0.0;
               if (p < 3 && r >= 3)
                  s2 = -(gq[0] * dqe[p][r - 3].x + gq[1] * dqe[p][r - 3].y + gq[2] * dqe[p][r - 3].z);
               else if (p >= 3 && r < 3)
                  s2 = -(gq[0] * dqe[r][p - 3].x + gq[1] * dqe[r][p - 3].y + gq[2] * dqe[r][p - 3].z);
               else if (p >= 3 && r >= 3)
                  s2 = gq[0] * d2q[p - 3][r - 3].x + gq[1] * d2q[p - 3][r - 3].y + gq[2] * d2q[p - 3][r - 3].z;
               Hy[p][r] = -(a + s2);
            }
         // the friction half's slopes over y = (c, w) (papers 30, 30b): the speed point dxs, the columns' point speeds dV_k, their spins dOm_k (the centre: none)
         V3 dV[2][5], dOm[2][5];
         {
            const double nbv[3] = { nb.x, nb.y, nb.z };
            double dxs[3][5];
            for (int p = 0; p < 5; p++)
            {
               double HJ[3], nHJ = 0.0;   // Hqq Jq's column p, nb . of it
               for (int i = 0; i < 3; i++)
               {
                  HJ[i] = Hqq[i][0] * Jq[0][p] + Hqq[i][1] * Jq[1][p] + Hqq[i][2] * Jq[2][p];
                  nHJ += nbv[i] * HJ[i];
               }
               const double gy = -(gq[0] * Jq[0][p] + gq[1] * Jq[1][p] + gq[2] * Jq[2][p]);   // (d delta / dy_p)
               for (int i = 0; i < 3; i++)
                  dxs[i][p] = Jq[i][p] - lev * (HJ[i] - nbv[i] * nHJ) / h.grad + (h.delta > 0.0 ? 0.5 * nbv[i] * gy : 0.0);
            }
            V3 d2s[2][2];
            RvD2Rot(wu, wv, xs, d2s);
            const double U1 = b2 < 1e-6 ? -1.0 / 120.0 + 2.0 * b2 / 5040.0 : -(S[1] + U) / b2;   // (dU / d b^2)
            const double wk[2] = { wu, wv };
            for (int p = 0; p < 5; p++)
            {
               V3 o[2];
               RvDRot(wu, wv, V3(dxs[0][p], dxs[1][p], dxs[2][p]), o);
               for (int k = 0; k < 2; k++)
               {
                  dV[k][p] = p < 3 ? o[k] : o[k] + d2s[k][p - 3];
                  if (p < 3)
                     dOm[k][p] = V3();
                  else
                  {
                     const int l = p - 3;
                     dOm[k][p] = (E[k] * S[1] + w.Cross(E[k]) * T[1] + w * (U1 * wk[k])) * (2.0 * wk[l]) + E[l].Cross(E[k]) * T[0] + (E[l] * wk[k] + (k == l ? w : V3())) * U;
                  }
               }
            }
         }
         // the normal's slope from the Hessian's centre rows (hs, written below in the probe's own columns): dn = -(I - n n^T) H_c / |g| (NormalSlope, the shared rule)
         if (sStop)   // (on the stop: w = b (cos phi, sin phi), b the pose's size (sB, or over the arrival step between b0 and sB, 2.2R d2); columns phi and the size:
         {            //  dw = Tm d(phi, size), Tm = [t, u], t = (-wv, wu), u = (cos phi, sin phi) the pose's direction (no division by b: b0 may be 0); second order gw . d2w)
            const double tm[2][2] = { { -wv, q.ux }, { wu, q.uy } };   // tm[k][a]: d w_k / d col_a
            double gw[2];
            for (int k = 0; k < 2; k++)
               gw[k] = gq[0] * (k == 0 ? dq[0].x : dq[1].x) + gq[1] * (k == 0 ? dq[0].y : dq[1].y) + gq[2] * (k == 0 ? dq[0].z : dq[1].z);   // d depth / dw_k = -gq . Jq_w = gq . dRot(-w, x)_k
            const double d2w[2][2][2] = { { { -wu, -wv }, { -q.uy, q.ux } }, { { -q.uy, q.ux }, { 0.0, 0.0 } } };   // d2w / dcol_a dcol_b (k last): -w, u' = (-uy, ux), 0
            double Hc[5][5];
            for (int p = 0; p < 5; p++)
               for (int r = 0; r < 5; r++)
               {
                  double a = 0.0;
                  if (p < 3 && r < 3)
                     a = Hy[p][r];
                  else if (p < 3)
                     a = Hy[p][3] * tm[0][r - 3] + Hy[p][4] * tm[1][r - 3];
                  else if (r < 3)
                     a = Hy[3][r] * tm[0][p - 3] + Hy[4][r] * tm[1][p - 3];
                  else
                  {
                     for (int k = 0; k < 2; k++)
                        for (int l = 0; l < 2; l++)
                           a += tm[k][p - 3] * Hy[3 + k][3 + l] * tm[l][r - 3];
                     a += gw[0] * d2w[p - 3][r - 3][0] + gw[1] * d2w[p - 3][r - 3][1];
                  }
                  Hc[p][r] = a;
               }
            for (int p = 0; p < 5; p++)
               for (int r = 0; r < 5; r++)
                  h.hs[p][r] = Hc[p][r];
            NormalSlope(h, 5);
            // the columns' V_a = sum_k V_k tm[k][a] and W_a the same: over the centre sum_k dV_k tm[k][a]; over column b sum_kl dV_k/dw_l tm[l][b] tm[k][a] + sum_k V_k d2w_k/da db
            for (int a = 0; a < 2; a++)
               for (int p = 0; p < 5; p++)
               {
                  V3 sv, sw;
                  if (p < 3)
                     for (int k = 0; k < 2; k++)
                     {
                        sv = sv + dV[k][p] * tm[k][a];
                        sw = sw + dOm[k][p] * tm[k][a];
                     }
                  else
                  {
                     const int bc = p - 3;
                     for (int k = 0; k < 2; k++)
                     {
                        for (int l = 0; l < 2; l++)
                        {
                           sv = sv + dV[k][3 + l] * (tm[l][bc] * tm[k][a]);
                           sw = sw + dOm[k][3 + l] * (tm[l][bc] * tm[k][a]);
                        }
                        sv = sv + vR[k] * d2w[a][bc][k];
                        sw = sw + om[k] * d2w[a][bc][k];
                     }
                  }
                  h.tv[a][0][p] = sv.x; h.tv[a][1][p] = sv.y; h.tv[a][2][p] = sv.z;
                  h.tw[a][0][p] = sw.x; h.tw[a][1][p] = sw.y; h.tw[a][2][p] = sw.z;
               }
            const double ex = -wv, ey = wu, rx = q.ux, ry = q.uy;
            h.nc = 2;
            h.nh = 5;
            h.c[0].Set(kThx, ex * h.n.Dot(cR[0]) + ey * h.n.Dot(cR[1]), vR[0] * ex + vR[1] * ey, om[0] * ex + om[1] * ey);
            h.c[1].Set(kThy, rx * h.n.Dot(cR[0]) + ry * h.n.Dot(cR[1]), vR[0] * rx + vR[1] * ry, om[0] * rx + om[1] * ry);
            return;
         }
         for (int p = 0; p < 5; p++)
            for (int r = 0; r < 5; r++)
               h.hs[p][r] = Hy[p][r];
         NormalSlope(h, 5);
         for (int k = 0; k < 2; k++)
            for (int p = 0; p < 5; p++)
            {
               h.tv[k][0][p] = dV[k][p].x; h.tv[k][1][p] = dV[k][p].y; h.tv[k][2][p] = dV[k][p].z;
               h.tw[k][0][p] = dOm[k][p].x; h.tw[k][1][p] = dOm[k][p].y; h.tw[k][2][p] = dOm[k][p].z;
            }
         h.nc = 2;
         h.nh = 5;
         h.c[0].Set(kThx, h.n.Dot(cR[0]), vR[0], om[0]);
         h.c[1].Set(kThy, h.n.Dot(cR[1]), vR[1], om[1]);
      }
      double ALip(const Pose &q) const { return q.z + q.Cz * tIn - zBase; }
      // touch_predict (K2-K4, runs/2026-11-23-touch-p3paper/s_paper.py): a seat's gap (m, > 0 open), lip: -ALip - rLip b, rim: z - rRim b, b = sqrt(A2) (StepFacts' own form).
      // The skirt with mass only (its pivot the flat bottom's centre): the massless skirt has no seats (2.2R d; its rim meets the playfield through its stop at beta_f)
      double SeatGap(const Pose &q, const bool lip) const { return lip ? -ALip(q) - rLip * std::sqrt(q.A2) : q.z - rRim * std::sqrt(q.A2); }
      // its signed closing rate vc = -(grad g . qdot) and closing acceleration ac = -(grad g . qddot + qdot' H qdot) in the coordinates (z, thx, thy); v, a: qdot, qddot.
      // g = -sz z - tL Cz - r b (+ const), sz +1 lip / -1 rim, tL = tIn lip / 0 rim; Cz = cx cy, b = sqrt(1 - Cz^2) (A2 = 1 - Cz^2 identically). With c_k = dCz/dth_k:
      // b_k = -Cz c_k / b, b_kl = -(c_k c_l + Cz c_kl) / b - Cz^2 c_k c_l / b^3 (the tilt cone's curvature r (|w|^2 - (u.w)^2) / b, paper S1)
      void SeatClosing(const Pose &q, const bool lip, const double v[3], const double a[3], double &vc, double &ac) const
      {
         const double sz = lip ? 1.0 : -1.0, tL = lip ? tIn : 0.0, r = lip ? rLip : rRim, b = std::sqrt(q.A2), c = q.Cz;
         if (!(b > 0.0))   // the cone point (no tilt): one-sided, b' = |w| (never the central 0, paper S2), b'' = w.alpha / |w| (|alpha| at w = 0), Cz'' = -|w|^2
         {
            const double tw = std::sqrt(v[1] * v[1] + v[2] * v[2]), ta = std::sqrt(a[1] * a[1] + a[2] * a[2]);
            vc = sz * v[0] + r * tw;
            ac = sz * a[0] - tL * tw * tw + r * (tw > 0.0 ? (v[1] * a[1] + v[2] * a[2]) / tw : ta);
            return;
         }
         const double ck[2] = { -q.sx * q.cy, -q.cx * q.sy };                               // dCz/dthx, dCz/dthy
         const double ckl[2][2] = { { -c, q.sx * q.sy }, { q.sx * q.sy, -c } };              // d2Cz
         double gk[2], vHv = 0.0;
         for (int k = 0; k < 2; k++)
            gk[k] = -tL * ck[k] + r * c * ck[k] / b;                                         // dg/dth_k = -tL c_k - r b_k
         for (int k = 0; k < 2; k++)
            for (int l = 0; l < 2; l++)
            {
               const double bkl = -(ck[k] * ck[l] + c * ckl[k][l]) / b - c * c * ck[k] * ck[l] / (b * b * b);
               vHv += v[1 + k] * (-tL * ckl[k][l] - r * bkl) * v[1 + l];                    // H_kl = -tL c_kl - r b_kl (z enters g linearly: no H row)
            }
         vc = sz * v[0] - gk[0] * v[1] - gk[1] * v[2];                                       // -(grad g . qdot), dg/dz = -sz
         ac = sz * a[0] - gk[0] * a[1] - gk[1] * a[2] - vHv;                                 // -(grad g . qddot + qdot' H qdot)
      }
      // lasting_rule (brief2): each seat (lip, rim) on or inside at the state now (gap <= 0) holds each of z, thx, thy whose steady acceleration (no seat reaction) closes it:
      // that coordinate's closing acceleration alone, SeatClosing with no rate (at the cone point any tilt acceleration closes), > 0: held, 0. One opening it keeps its own
      void SteadyHold(double *acc) const override
      {
         if (massless)   // (2.2R d: the massless skirt has no seats; the playfield is its rigid stop, through the stop interface)
            return;
         const Pose q = PoseAt(nullptr);
         const double v3[3] = {};
         bool hold[3] = { false, false, false };
         for (int s = 0; s < 2; s++)
         {
            const bool lip = s == 0;
            if (SeatGap(q, lip) > 0.0)
               continue;
            for (int c = 0; c < 3; c++)
            {
               double a3[3] = {}, vc, ac;
               a3[c] = acc[c];
               SeatClosing(q, lip, v3, a3, vc, ac);
               hold[c] = hold[c] || ac > 0.0;
            }
         }
         for (int c = 0; c < 3; c++)
            if (hold[c])
               acc[c] = 0.0;
      }
      // a seat's gap and signed closing rate at the step's start (the state now)
      void SeatNow(const Pose &q, const bool lip, double &gap, double &vc) const
      {
         const double v3[3] = { vz, wx, wy }, a3[3] = {};
         double ac;
         gap = SeatGap(q, lip);
         SeatClosing(q, lip, v3, a3, vc, ac);
      }
      // touch_predict design 3.8f: a seat (why 2 lip, 4 rim: StepFacts' whyGap) open by more than d at the step's start (d = SpringD(gap, rate, 0, omega), as StepFacts'
      // Spring) is left out of this step's solve (gSeatOut: its force and Jacobian zero; step work)
      int SpringsOut(GroupStep::SpringOut *out, const int max) override
      {
         if (NumDof() == 0 || massless)   // (massless: no seats, 2.2R d. Left on, the rim seat's gap z - rRim sin|w| is 0 exactly at beta_f under the single rotation and its go-back cut every step at the stop to ~1e-9 us)
            return 0;
         const Pose q = PoseAt(nullptr);
         int n = 0;
         for (int s = 0; s < 2 && n < max; s++)
         {
            const bool lip = s == 0;
            const double om = lip ? omLip : omRim;
            double gap, vc;
            SeatNow(q, lip, gap, vc);
            if (!(om > 0.0) || !(gap > GroupStep::StepFactList::SpringD(gap, vc, 0.0, om)))
               continue;
            gSeatOut[s] = true;
            out[n].id = lip ? 2 : 4;
            out[n].gap = gap;
            out[n].v = vc;
            out[n].omega = om;
            n++;
         }
         return n;
      }
      void SpringIn(const int id) override
      {
         for (int s = 0; s < 2; s++)
            if (id < 0 || id == (s == 0 ? 2 : 4))
               gSeatOut[s] = false;
      }
      // the seat's exact gap and signed closing rate at the solved end (why 2 lip, 4 rim: StepFacts' whyGap)
      bool SpringGapEnd(const int why, const double *const dq, const double *const rate, double &gap, double &closing) const override
      {
         if (massless || (why != 2 && why != 4))   // (massless: no seats, 2.2R d)
            return false;
         const Pose q = PoseAt(dq);
         const double v3[3] = { rate[kZ], rate[kThx], rate[kThy] }, a3[3] = {};
         double ac;
         gap = SeatGap(q, why == 2);
         SeatClosing(q, why == 2, v3, a3, closing, ac);
         return true;
      }
      // The seat: a flat ring on an elastic rim, integrated exactly round the circle (design section 5). a: pressing depth at the centre, b: radius x tilt. Va = dV/da, VbB = (dV/db) / b
      struct SeatE { double V, Va, VbB; };
      SeatE Seat(const double a, const double b) const { return SeatAt(kSeat, a, a + b, b); }
      // The partial seat in theta = acos(-a / b), the half-angle of the rim's pressed arc (r = a / b = -cos theta, so acos(-r) = theta, sqrt(1 - r^2) = sin theta):
      // V = k b^2 / (2 pi) F, Va = k b / pi G, VbB = k / pi H, with F = theta + theta/2 cos 2theta - 3/4 sin 2theta, G = sin theta - theta cos theta, H = theta/2 - sin(2 theta)/4
      // (the forms in r, rewritten). Near lift-off (theta -> 0) the closed forms cancel down to theta^5, theta^3, theta^3: relative error about eps / theta^2 (at e = 1 + r = 1e-6
      // V had the wrong sign). Below kThSeries the three come from their Taylor series (entire functions; coefficients exact fractions, correctly rounded):
      // F = sum_{n>=2} (-1)^n 4^n (n-1) / (2n+1)! theta^(2n+1), G = sum_{n>=1} (-1)^(n+1) 2n / (2n+1)! theta^(2n+1), H = sum_{n>=1} (-1)^(n+1) 2^(2n-1) / (2n+1)! theta^(2n+1),
      // 13 terms each (truncation below 1e-20 relative at the switch). The switch is where both forms are within 2 eps of the true value (offline test,
      // runs/2026-11-21-halvings/fix_results.md). At the full side (theta -> pi) nothing cancels.
      struct SeatShape { double F, G, H; };
      static constexpr double kThSeries = 1.5;
      static SeatShape ShapeOf(const double th)
      {
         if (th >= kThSeries)
         {
            const double s2 = std::sin(2.0 * th), c2 = std::cos(2.0 * th);
            return { th + 0.5 * th * c2 - 0.75 * s2, std::sin(th) - th * std::cos(th), 0.5 * th - 0.25 * s2 };
         }
         static constexpr double cF[13] = { 0.13333333333333333, -0.025396825396825397, 0.0021164021164021165, -0.00010261343594676929, 3.2888921777810667e-06, -7.517467834928152e-08,
            1.2897616383455163e-09, -1.7239921648728706e-11, 1.84713446236379e-13, -1.622428161935696e-15, 1.1897806520861771e-17, -7.395683929051606e-20, 3.94679355819667e-22 };
         static constexpr double cG[13] = { 0.3333333333333333, -0.03333333333333333, 0.0011904761904761906, -2.2045855379188714e-05, 2.505210838544172e-07, -1.9270852604185937e-09,
            1.0706029224547743e-11, -4.498331606952833e-14, 1.4797143443923793e-16, -3.9145882126782523e-19, 8.509974375387505e-22, -1.5472680682522736e-24, 2.387759364586842e-27 };
         static constexpr double cH[13] = { 0.3333333333333333, -0.06666666666666667, 0.006349206349206349, -0.0003527336860670194, 1.282667949334616e-05, -3.2888921777810664e-07,
            6.264556529106794e-09, -9.212583131039402e-11, 1.0774951030455441e-12, -1.0261858124243278e-14, 8.11214080967848e-17, -5.408093873118987e-19, 3.081534970438169e-21 };
         const double x = th * th;
         double f = cF[12], g = cG[12], hh = cH[12];
         for (int n = 11; n >= 0; n--)
         {
            f = f * x + cF[n];
            g = g * x + cG[n];
            hh = hh * x + cH[n];
         }
         const double t3 = th * x;
         return { f * t3 * x, g * t3, hh * t3 };
      }
      // theta from the depth a, the sum a + b (formed by the caller from its own parts, where it cancels) and b > 0: on the lift-off side by 2 asin(sqrt(e / 2)),
      // e = (a + b) / b = 1 - cos theta, which keeps e's digits (acos(-r) loses them in r = a / b). As sqrt(a + b) / sqrt(2 b): /fp:fast formed (a + b) / b as a / b + 1,
      // which threw those digits away again (offline test: V off by 6e14 eps at e = 1e-15)
      static double ThetaOf(const double a, const double apb, const double b) { return a < 0.0 ? 2.0 * std::asin(std::sqrt(apb) / std::sqrt(2.0 * b)) : std::acos(-a / b); }
      // The seat (k its stiffness): full (a >= b), partial, or off (a + b <= 0, the rim lifted)
      static SeatE SeatAt(const double k, const double a, const double apb, const double b)
      {
         if (a >= b)
            return { 0.5 * k * (a * a + 0.5 * b * b), k * a, 0.5 * k };
         if (apb <= 0.0)
            return { 0.0, 0.0, 0.0 };
         const SeatShape f = ShapeOf(ThetaOf(a, apb, b));
         return { k / (2.0 * GroupStep::kPi) * b * b * f.F, k / GroupStep::kPi * b * f.G, k / GroupStep::kPi * f.H };
      }
      // The seat energy's change over the straight move (a0, b0) -> (a0 + da, b0 + db) as Ia da + Ib db, (Ia, Ib) its gradient in the two lengths at the rim, the depth a and
      // the tilt's lift b. Two ways to form it, one law: each call takes the one whose estimated error is the smaller (no threshold).
      // - Midpoint: (Ia, Ib) = (Va, VbB b) at the move's middle. Its error comes from the force's curvature (order move^3) and is estimated from the values at hand as
      //   |trapezoid - midpoint| / 3, the trapezoid being the mean of the end forces times the move (the midpoint's leading error is -1/2 the trapezoid's). Exact for the full seat,
      //   whose force is linear in a and b, and free of V's rounding: over a small move it gives the true force where V1 - V0 does not (design.md 1.2, the bottom jet).
      // - Chord: Ia da + Ib db = V1 - V0 exactly, the midpoint force corrected along the move (Gonzalez's discrete gradient, a and b with one weight, both lengths).
      //   Its error is V's rounding, eps max(V0, V1) (V from the theta form is a few eps, also near lift-off), plus the end's: a1 and b1 are known to eps of themselves,
      //   which moves V1 by eps (|Va1 a1| + VbB1 b1^2); near lift-off, where Va a / V ~ 1 / theta^2, that term is the larger (offline test: with eps max(V0, V1) alone
      //   the chord was taken at 1e-20 m moves and its force was 45 % off). Over a move it is a force error of that over the move: the chord wins over a large move,
      //   where the midpoint's curvature error is the larger.
      // e1: the seat at the move's end (the caller's a1, b1, whose V1 also feeds the damper). a + b at the middle is formed from a0 + b0 (exact near lift-off) and da + db.
      struct SeatGrad { double Ia, Ib, Iam, Ibm, errChord, errMid; bool chord; };
      static SeatGrad SeatGradOf(const double k, const double a0, const double b0, const double da, const double db, const double V0, const SeatE &e1, const double b1)
      {
         const SeatE e0 = SeatAt(k, a0, a0 + b0, b0), em = SeatAt(k, a0 + 0.5 * da, (a0 + b0) + 0.5 * (da + db), b0 + 0.5 * db);
         SeatGrad g;
         g.Iam = em.Va;
         g.Ibm = em.VbB * (b0 + 0.5 * db);
         const double mid = g.Iam * da + g.Ibm * db, trap = 0.5 * ((e0.Va + e1.Va) * da + (e0.VbB * b0 + e1.VbB * b1) * db), qq = da * da + db * db;
         g.errMid = std::fabs(trap - mid) / 3.0;
         g.errChord = 2.220446049250313e-16 * (std::max(V0, e1.V) + std::fabs(e1.Va * (a0 + da)) + e1.VbB * b1 * b1);
         g.chord = g.errChord < g.errMid && qq > 1e-300;
         const double cf = g.chord ? (e1.V - V0 - mid) / qq : 0.0;
         g.Ia = g.Iam + cf * da;
         g.Ib = g.Ibm + cf * db;
         return g;
      }
      // the gravity and the spring's tilt part; the spring's axial part goes on its own, exact
      double VSmooth(const Pose &q) const
      {
         const V3 g = set->g;
         return 0.25 * kSpring * aSpring * aSpring * q.A2 - m * (g.x * q.sy * cmZ - g.y * q.sx * q.cy * cmZ + g.z * (q.z + q.Cz * cmZ));
      }
      // The follower: the spoon's place if the tip stays on the cone wall (design section 5), with no cancellation at a small tilt
      double D(const Pose &q) const
      {
         const double rho2 = Lt * Lt * q.A2;
         return zRest - q.z - Lt * q.A2 / (1.0 + q.Cz) + taWall * rho2 / (std::sqrt(rho2 + w * w) + w);
      }
      // Gonzalez over the three coordinates: g + (df - g . dq) / (dq^T W dq) W dq, so that the result . dq = df exactly; a mismatch within the rounding of f is left out
      void Discrete(const double *g, const double df, const double noise, const double *dq, double *o) const
      {
         double gdq = 0.0, qq = 0.0;
         for (int a = 0; a < 3; a++)
         {
            gdq += g[a] * dq[a];
            qq += dq[a] * invM[a] * dq[a];
         }
         const double cf = qq > 1e-300 && std::fabs(df - gdq) > noise ? (df - gdq) / qq : 0.0;
         for (int a = 0; a < 3; a++)
            o[a] = g[a] + cf * invM[a] * dq[a];
      }
      static constexpr double kEps16 = 16.0 * 2.220446049250313e-16;
      // The chord of a function of the tilts over their move: g + (df - g . dq) dq / (dq . dq), so that the result . dq = df exactly. The two tilts have one weight, so nothing comes in from another coordinate; a mismatch within the rounding of f is left out
      static void TiltChord(const double g[2], const double df, const double noise, const double *dq, double o[2])
      {
         const double dx = dq[kThx], dy = dq[kThy], qq = dx * dx + dy * dy, mis = df - (g[0] * dx + g[1] * dy);
         const double cf = qq > 1e-300 && std::fabs(mis) > noise ? mis / qq : 0.0;
         o[0] = g[0] + cf * dx;
         o[1] = g[1] + cf * dy;
      }
      // A seat's force over the move, added into Q: the discrete gradient of its energy times the damper's multiplier. Returns the loss, positive or zero.
      // V is a function of two scalars, the depth a and the tilt's A2 (b = r sqrt(A2)), so its gradient is taken in those: dV = Abar da + Cbar dA2, from the gradient in (a, b)
      // along the straight move (SeatGradOf: the midpoint force or the chord V1 - V0, whichever has the smaller estimated error).
      // Each then goes onto the coordinates by its own chord. A 3-coordinate Gonzalez here spreads V's mismatch by the mass weight, and near the seat's onset, where the move is as large as the overlap, the tilt, 3,700 times lighter, took a steep false force from a z move.
      // a1, A21: the depth and A2 at the move's end; da, dA: their changes over the move (from MoveOf)
      double SeatForceAt(const double a0, const double a1, const double da, const double dadz, const double tiltA, const double r, const double V0, const double A21, const double dA,
                       const double cz[2], const double ca[2], const double h, double *Q, int *const st = nullptr, double *const sd = nullptr) const
      {
         const double sA0 = std::sqrt(gA20), sA1 = std::sqrt(A21), sAs = sA0 + sA1, b0 = r * sA0, b1 = r * sA1;
         const SeatE e1 = Seat(a1, b1);
         const double V1 = e1.V;
         if (st != nullptr)   // (diagnostics, the halved line: the seat's branches, on / chord taken / - / mu clamped at 0)
            st[0] = st[1] = st[2] = st[3] = 0;
         if (sd != nullptr)   // (diagnostics, the halved line: the seat's inputs and outputs, RowTrace::sd; copies only)
            std::fill(sd, sd + kSd, 0.0);
         // both ends off (a + b <= 0, a half-plane): the whole move is off
         if (V0 <= 0.0 && V1 <= 0.0)
            return 0.0;
         // the move in b from dA by the identity b1 - b0 = r (A21 - A20) / (sqrt A21 + sqrt A20); with no tilt at either end b stays 0
         const double db = sAs > 0.0 ? r * dA / sAs : 0.0;
         const SeatGrad g = SeatGradOf(kSeat, a0, b0, da, db, V0, e1, b1);
         // dV = Abar da + Cbar dA: Abar = Ia; Cbar dA = Ib db, so Cbar = Ib r / (sqrt A21 + sqrt A20). With no tilt at either end, dV/dA2 at b = 0: VbB r^2 / 2.
         const double Cb0 = sAs > 0.0 ? 0.0 : 0.5 * r * r * Seat(a0 + 0.5 * da, 0.0).VbB;
         const double Abar = g.Ia, Cbar = sAs > 0.0 ? g.Ib * r / sAs : Cb0, dV = Abar * da + Cbar * dA;
         const double s0 = std::sqrt(2.0 * V0 / kSeat), s1 = std::sqrt(2.0 * V1 / kSeat), sum = s0 + s1;
         // 1 + fd / fe with fe = k (s0 + s1) / 2, fd = c (s1 - s0) / h: pushes only
         const double mu = sum > 0.0 ? std::max(0.0, 1.0 + 2.0 * cSeat * (s1 - s0) / (h * kSeat * sum)) : 1.0;
         if (st != nullptr)
         {
            st[0] = 1;
            st[1] = g.chord ? 1 : 0;
            st[3] = mu == 0.0 ? 1 : 0;
         }
         if (sd != nullptr)   // slots 2, 3: the chord's and the midpoint's estimated errors; 8: 1 if the chord was taken; 10, 12: the midpoint's Abar, Cbar
         {
            const double v[kSd] = { V0, V1, g.errChord, g.errMid, da, dA, Abar * da, Cbar * dA, g.chord ? 1.0 : 0.0, Abar, g.Iam, Cbar, sAs > 0.0 ? g.Ibm * r / sAs : Cb0, mu, s1 - s0,
                                    tiltA, cz[0], cz[1], ca[0], ca[1], h, dadz };
            std::copy(v, v + kSd, sd);
         }
         Q[kZ] -= mu * Abar * dadz;
         Q[kThx] -= mu * (Abar * tiltA * cz[0] + Cbar * ca[0]);
         Q[kThy] -= mu * (Abar * tiltA * cz[1] + Cbar * ca[1]);
         return (mu - 1.0) * dV;
      }
      // The part's own rows over the move dq (RowsTerms), with VPX_SKIRT_ROW_TRACE its terms for the trace
      // (the terms are kept at every main evaluation, not the Jacobian's differences: a failed attempt's last round goes to the halved line, KeepFailNote; copies only)
      void Rows(const double *dq, const double h, double *r, StepLosses &l) const { RowsTerms(dq, h, r, l, &l == &gLoss ? &rt : nullptr); }
      // the massless skirt's own rows (JetBumperDesign 2.2R b2-4b, b2-9; piece i3 1a; on its stop, 2.2R d, the direction's row alone, first branch below): free, the tilts' rows h [gradbar V(w0, w1) + c_t (w1 - w0) / h], no inertia
      // row; the balls' contacts are added by the group through the shared path. gradbar V: Gonzalez's discrete gradient, V's mid-step slope closed along the move to V's exact
      // change (its work over the move is exactly V1 - V0), the closure dropped inside V's rounding (the band's guard, cordfixed.h 3088-3089). Its EXACT slope (paper 24b term 2):
      // Hm/2 + dw (g1 - gm - Hm dw/2)^T / |dw|^2 + sV (I / |dw|^2 - 2 dw dw^T / |dw|^4), sV = dV - gm.dw; the damper c_t I. The height has no unknown (lead's decision 2,
      // 12-07: no unneeded unknowns): r[kZ] is 0 and goes nowhere. The damper's loss c_t |dw|^2 / h is booked as the part's loss (gLoss.viscous)
      void MlRows(const double *x, const int off, const double h, double *r, GroupStep::Jac J)
      {
         const int u = off + Unk(kThx);   // (the two tilts' unknowns, in a row; on the stop the direction's alone)
         if (sStop)   // (2.2R d, d2: on the stop w(s) = b(s) e(phi0 + s dphi), b from b0 = |w0| to sB = beta_f (given; b0 = sB once on it), dphi the unknown; w1 = sB e(phi1).
         {            //  V has no direction part: the direction's row is the damper's moment c_t (w1 - w0) / h on w1's turn sB t1, (w1 - w0) . sB t1 = sB b0 sin dphi;
                      //  its slope c_t sB b0 cos dphi (exact). The size's row is the playfield: P = Q_b - (V(sB) - V(b0)) / db - c_t (w1 - w0) . e1 / h, (w1 - w0) . e1 =
                      //  sB - b0 cos dphi = db + 2 b0 sin^2(dphi / 2) (no cancellation); (V(sB) - V(b0)) / db = r_rim (sB + b0) [F_t / (s1 + s0) + K_F / 2], s = sqrt(b^2 + beta_s^2)
                      //  (MlRows' dV divided through: no division by db; at db = 0 V's derivative at beta_f). The rows' work: the damper c_t (sB b0 sin dphi dphi + (db + 2 b0
                      //  sin^2(dphi / 2)) db) / h (each >= 0), the stop P db (its loss, >= 0 while it holds), so the balls' work Q_phi dphi + Q_b db = dV + the losses exactly)
            const double dp = x[u], b0 = StopB0(), db = StopDb(), sh = std::sin(0.5 * dp), rad = db + 2.0 * b0 * sh * sh;
            const double s0 = std::sqrt(b0 * b0 + kBetaS * kBetaS), s1 = std::sqrt(sB * sB + kBetaS * kBetaS);
            const double dVdb = rRim * (sB + b0) * (mlFt / (s1 + s0) + 0.5 * mlKF);
            r[kZ] = r[kThy] = 0.0;
            r[kThx] = mlCt * (sB * b0) * std::sin(dp);
            gStopP = gLoadRad - dVdb - mlCt * rad / h;
            gSizeW = gLoadRad * db;
            gLoss = StepLosses();
            gLoss.viscous = (mlCt * (sB * b0) * std::sin(dp) * dp + mlCt * rad * db) / h;
            gLoss.rim = gStopP * db;   // (the stop's loss: the rim on the playfield)
            if (J)
               J[u][u] += mlCt * (sB * b0) * std::cos(dp);
            return;
         }
         gStopP = gSizeW = 0.0;
         const double dq[3] = { 0.0, x[u], x[u + 1] };
         const double w0[2] = { thx, thy }, dw[2] = { dq[kThx], dq[kThy] }, wm[2] = { thx + 0.5 * dw[0], thy + 0.5 * dw[1] }, w1[2] = { thx + dw[0], thy + dw[1] };
         double gm[2], Hm[2][2], g1[2];
         MlGrad(wm[0], wm[1], gm, Hm);
         MlGrad(w1[0], w1[1], g1, nullptr);
         // V's change without cancellation: s1 - s0 = (b1^2 - b0^2) / (s1 + s0), b1^2 - b0^2 = dw . (2 w0 + dw)
         const double db2 = dw[0] * (2.0 * w0[0] + dw[0]) + dw[1] * (2.0 * w0[1] + dw[1]);
         const double s0 = std::sqrt(w0[0] * w0[0] + w0[1] * w0[1] + kBetaS * kBetaS), s1 = std::sqrt(w1[0] * w1[0] + w1[1] * w1[1] + kBetaS * kBetaS);
         const double dV = rRim * (mlFt * db2 / (s1 + s0) + 0.5 * mlKF * db2);
         const double V0 = MlV(w0[0], w0[1]), V1 = V0 + dV;
         const double gmdw = gm[0] * dw[0] + gm[1] * dw[1], sV = dV - gmdw, dn = dw[0] * dw[0] + dw[1] * dw[1];
         const double roundV = std::numeric_limits<double>::epsilon() * (std::fabs(V1) + std::fabs(V0) + 2.0 * std::hypot(gm[0], gm[1]) * std::hypot(wm[0], wm[1]));   // (the terms' size: |gm||wm|, not gm.dw, which cancels for a move across w)
         const bool closeOn = dn > 1e-24 && std::fabs(sV) > roundV;
         const double cl = closeOn ? sV / dn : 0.0;
         r[kZ] = 0.0;
         for (int a = 0; a < 2; a++)
            r[kThx + a] = h * (gm[a] + cl * dw[a]) + mlCt * dw[a];
         gLoss = StepLosses();
         gLoss.viscous = mlCt * dn / h;
         if (!J)
            return;
         for (int a = 0; a < 2; a++)
            for (int b = 0; b < 2; b++)
            {
               double d = 0.5 * Hm[a][b];
               if (closeOn)
               {
                  const double hdw = 0.5 * (Hm[b][0] * dw[0] + Hm[b][1] * dw[1]);
                  d += dw[a] * (g1[b] - gm[b] - hdw) / dn + sV * ((a == b ? 1.0 : 0.0) / dn - 2.0 * dw[a] * dw[b] / (dn * dn));
               }
               J[u + a][u + b] += h * d + (a == b ? mlCt : 0.0);
            }
      }
      // the step's change of each function of the tilt the rows take a difference of, from the move by exact identities, so each carries the rounding of its own
      // size and not of the near-1 value it is the change of (Cz = cos thx cos thy is 1 - 9e-5 at 0.78 deg: one ulp of it is a tilt move of 8e-15 rad; bumper2/results.md W1):
      // cos a - cos b = -2 sin((a + b) / 2) sin((a - b) / 2), sin a - sin b = 2 cos((a + b) / 2) sin((a - b) / 2) (the mean angle is the mid-step pose's), a1 b1 - a0 b0 =
      // ((a1 - a0)(b1 + b0) + (b1 - b0)(a1 + a0)) / 2, and A2 = 1 - Cz^2 so dA2 = -dCz (Cz1 + Cz0)
      struct TiltMove { double dCz = 0.0, dA2 = 0.0, dSy = 0.0, dSxCy = 0.0; };
      TiltMove MoveOf(const double *dq, const Pose &qm, const Pose &q1) const
      {
         const double shx = std::sin(0.5 * dq[kThx]), shy = std::sin(0.5 * dq[kThy]);
         const double dCx = -2.0 * qm.sx * shx, dSx = 2.0 * qm.cx * shx, dCy = -2.0 * qm.sy * shy;
         TiltMove t;
         t.dCz = 0.5 * (dCx * (q1.cy + gCy0) + dCy * (q1.cx + gCx0));
         t.dA2 = -t.dCz * (q1.Cz + gCz0);
         t.dSy = 2.0 * qm.cy * shy;
         t.dSxCy = 0.5 * (dSx * (q1.cy + gCy0) + dCy * (q1.sx + gSx0));
         return t;
      }
      // diagnostics (VPX_SKIRT_ROW_TRACE): the rows' terms at the last evaluation (row units: inertia row, -h x each force), the move, the four chords (Vs, Cz, A2, D)
      // st: the branches (lip on, chord taken, -, mu at 0; rim the same; spring N > 0; spoon N > 0)
      // sd: per seat (0 lip, 1 rim) SeatForceAt's inputs and outputs (V0, V1, chord's est. error, midpoint's est. error, da, dA, dVa, dVb, chord taken, Abar, midpoint Abar, Cbar, midpoint Cbar, mu, s1 - s0,
      // tiltA, cz, ca, h, dadz), for the halved line's seat chord note (HistNote; to-do 1.42, which of Abar / Cbar / mu carries the seat term's noise)
      static constexpr int kSd = 22;
      struct RowTrace { double inert[3], grav[3], spring[3], seat[3], spoon[3], damp[3], ctc[3], own[3], dq[3], df[4], mis[4]; int st[10]; double sd[2][kSd]; };
      mutable RowTrace rt = {}, rtP = {}, rtM = {};
      // the halved line's history (diagnostics, copies only): the last kHist main evaluations' terms, move and branches, and the terms' slopes (per coordinate,
      // central differences as the Jacobian takes them) of the latest Jacobian before each
      static constexpr int kHist = 4;
      struct HistE { RowTrace t; double slope[3][6][3]; double e[3]; bool hasSlope; };
      mutable double slopeNow[3][6][3] = {}, eNow[3] = {};
      mutable bool slopeSet = false;
      mutable HistE hist[kHist] = {};
      mutable int histN = 0;
      HistE failHist[GroupStep::Group::kHalveDiag][kHist] = {};
      int failHistN[GroupStep::Group::kHalveDiag] = {};
      static const double *TermOf(const RowTrace &t, const int k) { const double *const p[6] = { t.inert, t.grav, t.spring, t.seat, t.spoon, t.damp }; return p[k]; }
      RowTrace failRt[GroupStep::Group::kHalveDiag] = {};   // each failed attempt's rt at its last round (KeepFailNote)
      // The part's own rows over the move dq: the shared inertia row (2 M dq / h - 2 M v) - h Q, and the losses
      void RowsTerms(const double *dq, const double h, double *r, StepLosses &l, RowTrace *const trTo) const
      {
         const bool tr = trTo != nullptr;   // (trace: the terms go to *trTo, the member rt or the Jacobian's differences rtP / rtM)
         RowTrace &rt = tr ? *trTo : this->rt;
         const Pose qm = PoseAt(dq, 0.5), q1 = PoseAt(dq);
         double Q[3] = { 0.0, 0.0, 0.0 };
         const double dCz[2] = { -qm.sx * qm.cy, -qm.cx * qm.sy };
         const double dA2[2] = { 2.0 * qm.sx * qm.cx * qm.cy * qm.cy, 2.0 * qm.cx * qm.cx * qm.sy * qm.cy };
         const TiltMove tm = MoveOf(dq, qm, q1);
         const double A21 = gA20 + tm.dA2;   // A2 at the move's end, as the seats take it
         double Qt[3] = { 0.0, 0.0, 0.0 };   // (trace: Q before a term)
         const auto mark = [&]() { for (int a = 0; a < 3; a++) Qt[a] = Q[a]; };
         const auto took = [&](double *o) { for (int a = 0; a < 3; a++) o[a] = -h * (Q[a] - Qt[a]); };
         const auto chord = [&](const int k, const double *g, const int n0, const double df) {   // (trace: a chord's change df and its mismatch df - g . dq)
            double gdq = 0.0;
            for (int a = n0; a < 3; a++)
               gdq += g[a - n0] * dq[a];
            rt.df[k] = df;
            rt.mis[k] = df - gdq;
         };
         if (tr)
            mark();
         // gravity and the spring's tilt
         {
            const V3 g = set->g;
            const double k4 = 0.25 * kSpring * aSpring * aSpring, gm = m * cmZ;
            const double gr[3] = { -m * g.z, k4 * dA2[0] - gm * (-g.y * qm.cx * qm.cy + g.z * dCz[0]), k4 * dA2[1] - gm * (g.x * qm.cy + g.y * qm.sx * qm.sy + g.z * dCz[1]) };
            double gd[3];
            const double dVs = k4 * tm.dA2 - m * (g.x * cmZ * tm.dSy - g.y * cmZ * tm.dSxCy + g.z * (dq[kZ] + cmZ * tm.dCz));
            Discrete(gr, dVs, 0.0, dq, gd);
            if (tr)
               chord(0, gr, 0, dVs);
            for (int a = 0; a < 3; a++)
               Q[a] -= gd[a];
         }
         if (tr)
         {
            took(rt.grav);
            mark();
         }
         // the spring's axial part: exact, along z only; it pushes, with its damper
         {
            const double ds = -dq[kZ], fe = fSpring + kSpring * (zRest - z + 0.5 * ds), N = std::max(0.0, fe + cZ * ds / h);
            if (tr)
               rt.st[8] = fe + cZ * ds / h > 0.0 ? 1 : 0;
            Q[kZ] += N;
            l.spring = (N - fe) * ds;
         }
         if (tr)
         {
            took(rt.spring);
            mark();
         }
         // the seats, on the chords of the tilt's two functions
         {
            double cz[2], ca[2];
            TiltChord(dCz, tm.dCz, 0.0, dq, cz);
            TiltChord(dA2, tm.dA2, 0.0, dq, ca);
            const double daLip = dq[kZ] + tIn * tm.dCz;
            l.lip = gSeatOut[0] || steadyOnly ? 0.0 : SeatForceAt(gALip0, gALip0 + daLip, daLip, 1.0, tIn, rLip, gLip0, A21, tm.dA2, cz, ca, h, Q, tr ? rt.st : nullptr, tr ? rt.sd[0] : nullptr);   // (touch_predict design 3.8f: a left-out seat: no force)
            l.rim = gSeatOut[1] || steadyOnly ? 0.0 : SeatForceAt(-z, -z - dq[kZ], -dq[kZ], -1.0, 0.0, rRim, gRim0, A21, tm.dA2, cz, ca, h, Q, tr ? rt.st + 4 : nullptr, tr ? rt.sd[1] : nullptr);
            if (tr)
            {
               chord(1, dCz, 1, tm.dCz);
               chord(2, dA2, 1, tm.dA2);
            }
         }
         if (tr)
         {
            took(rt.seat);
            mark();
         }
         // the spoon: a spring on D with its damper, along D's discrete gradient (D = zRest - z - Lt (1 - Cz) + taWall (sqrt(rho2 + w^2) - w), rho2 = Lt^2 A2, so its change is
         // -dz + Lt dCz + taWall Lt^2 dA2 / (root1 + root0))
         {
            const double rho2 = Lt * Lt * qm.A2, root = std::sqrt(rho2 + w * w), wallK = taWall * Lt * Lt * 0.5 / root;
            const double dD = -dq[kZ] + Lt * tm.dCz + taWall * Lt * Lt * tm.dA2 / (std::sqrt(Lt * Lt * gA20 + w * w) + std::sqrt(Lt * Lt * A21 + w * w));
            const double gr[3] = { -1.0, Lt * dCz[0] + wallK * dA2[0], Lt * dCz[1] + wallK * dA2[1] };
            double gd[3];
            Discrete(gr, dD, 0.0, dq, gd);
            if (tr)
               chord(3, gr, 0, dD);
            const double fe = fSpoon + kSpoon * (gD0 + 0.5 * dD), N = std::max(0.0, fe + cSpoon * dD / h);
            if (tr)
               rt.st[9] = fe + cSpoon * dD / h > 0.0 ? 1 : 0;
            for (int a = 0; a < 3; a++)
               Q[a] -= N * gd[a];
            l.spoon = (N - fe) * dD;
         }
         if (tr)
         {
            took(rt.spoon);
            mark();
         }
         // the skirt's viscous loss on its tilts' mid-step rates (the axial one is with the spring)
         Q[kThx] -= cTilt * dq[kThx] / h;
         Q[kThy] -= cTilt * dq[kThy] / h;
         l.viscous = cTilt * (dq[kThx] * dq[kThx] + dq[kThy] * dq[kThy]) / h;
         const double v[3] = { vz, wx, wy }, M[3] = { m, I, I };
         for (int a = 0; a < 3; a++)
            r[a] = GroupStep::InertiaRow(dq[a], v[a], M[a], h) - h * Q[a];
         if (tr)
         {
            took(rt.damp);
            for (int a = 0; a < 3; a++)
            {
               rt.inert[a] = GroupStep::InertiaRow(dq[a], v[a], M[a], h);
               rt.ctc[a] = -h * gCtcQ[a];
               rt.own[a] = r[a];
               rt.dq[a] = dq[a];
            }
         }
      }

      const GroupStep::Settings *set = nullptr;
      double invM[4] = { 0.0, 0.0, 0.0, 0.0 };
      bool massless = false;                          // skirt_massless (JetBumperDesign 2.2R)
      double mlFt = 0.0, mlKF = 0.0, mlBf = 0.0;      // F_t (N), K_F (N/rad), beta_f (rad): 2.2R c, d
      double mlCt = 0.0;                              // c_t (N m s/rad): the tilt damper, skirt_damping_ns_per_m x r_rim^2 (b2-9)
      double mR = 0.0, stroke = 0.0, bobbin = 0.0, fReturn = 0.0, kReturn = 0.0, cRing = 0.0;
      double restJ = 0.0;   // Energy at Reset's rest (one-pass bound: RestJ)
      double m = 0.0, I = 0.0, cmZ = 0.0, tIn = 0.0, zRest = 0.0, zBase = 0.0, rLip = 0.0, rRim = 0.0, Lt = 0.0, kSpring = 0.0, fSpring = 0.0, aSpring = 0.0, kSeat = 0.0, cSeat = 0.0, kSpoon = 0.0, fSpoon = 0.0, cSpoon = 0.0, cZ = 0.0, cTilt = 0.0, taWall = 1.0, w = 0.0, dClose = 0.0, dOpen = 0.0, omLip = 0.0, omRim = 0.0;
   };

   // The skirt's top: a surface the part carries
   class SkirtShape : public GroupStep::Shape
   {
   public:
      const Part *owner = nullptr;
      void Probe(const V3 &c, const double R, Hit &h) const override { owner->ProbeSkirt(c, R, trial, h); }
   };
   // the part finder (group A): the farthest point of a solid of revolution's profile from its frame's origin (each vertex's |(r, z)| plus its sweep radius: along a segment
   // |core| + rr is convex, so its largest is at a vertex), for the overlap check's bounding radius
   inline double FarR(const JB::Revolve &p)
   {
      double f = 0.0;
      for (const JB::Revolve::Vtx &v : p.v)
         f = std::max(f, std::hypot(v.r, v.z) + v.rr);
      return f;
   }
   // A surface of revolution round the bumper's axis: the centre body, fixed; the ring, carried by the part along its drop (one column, down)
   class RevolveShape : public GroupStep::Shape
   {
   public:
      const JB::Revolve *prof = nullptr;
      double edgeMin = 0.0;
      const Part *owner = nullptr;   // null = fixed
      void Probe(const V3 &c, const double R, Hit &h) const override
      {
         const double rho = std::sqrt(c.x * c.x + c.y * c.y);
         const double cphi = rho > 1e-9 ? c.x / rho : 1.0, sphi = rho > 1e-9 ? c.y / rho : 0.0;
         const JB::Revolve::Near nr = prof->Closest(rho, c.z + (owner != nullptr ? owner->RingDrop(trial) : 0.0), edgeMin);
         h.delta = R - nr.g;
         h.n = V3(nr.nr * cphi, nr.nr * sphi, nr.nz);
         h.reff = KappaEff(R, nr);
         h.curvDist = rho;
         h.grad = 1.0;
         // the depth's Hessian and the normal's slope (paper 33, runs/2026-12-04-skirt-paper sum33; Hit::nh, hs, tn): the query point q = (c.x, c.y, c.z + drop) moves with
         // the centre and, along z, with the ring's drop (q linear in them: E = [I3 | e_z], no second-order term), so hs = -E^T Hqq E over (centre, drop), nh 4 (the drop's
         // row and column repeat z's); the fixed body hs = -Hqq over the centre, nh 3. tn = -(I - n n^T) hs_c / |g|. Every entry the hit's nh covers is written here
         double Hqq[3][3];
         ProfileHqq(nr, rho, cphi, sphi, Hqq);
         const int nh = owner != nullptr ? 4 : 3;
         for (int p = 0; p < nh; p++)
            for (int r = 0; r < nh; r++)
               h.hs[p][r] = -Hqq[p < 3 ? p : 2][r < 3 ? r : 2];   // (E's column 3 is e_z)
         NormalSlope(h, nh);
         h.nh = nh;
         if (owner != nullptr)
         {
            const V3 down(0.0, 0.0, -1.0);
            h.nc = 1;
            h.c[0].Set(Part::kR, h.n.Dot(down), down, V3());
            // the drop is a translation: its point speed V = down and spin W = 0 are the same at every point and every state, so their slopes are zero (sum33 item 4)
            for (int i = 0; i < 3; i++)
               for (int p = 0; p < nh; p++)
                  h.tv[0][i][p] = h.tw[0][i][p] = 0.0;
         }
      }
   };
}
