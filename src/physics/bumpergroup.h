// license:GPLv3+
//
// The jet bumper as a part of the group step (runs/2026-10-31-bumper-design/design.md sections 5, 6, 7: skirt, ring and coil, in its three drive modes). Geometry, masses and materials are contactbumper.h's; the moving is the group's.
// The skirt (JetBumperDesign 2.2R): massless, its tilt one rotation R(w), w = (thx, thy), about its top centre, no height and no inertia: its own rows the balance of the tilt's
// resistance V(w) (from skirt_threshold_n, skirt_full_tilt_n) and its damper (skirt_damping_ns_per_m) against the balls' contacts, a rigid stop at the full tilt beta_f where the
// rim meets the playfield (the size held, the direction free); the switch from the stem's follower D at the tilt (MlRows, PinOnStop, FollowerD).
// Coordinates: kZ the skirt's height, held at rest (no unknown, given 0: it keeps the coordinates' layout); its two tilts thx, thy; the ring's drop dr (down positive; with its
// rods, yoke and plunger), an unknown except on a stop.
// The ring's stops are impacts (step ends on the stop, e from the settings, the e(v) table is open), and a rebound shorter than the stop's own contact time never left it. Its coil is the only drive: the circuit and its force over the solved move, in the solve (CoilModel::Over), so what the coil gives the ring is what the circuit supplied, at any step length.
// Losses, each only removing energy: the tilt's damper, the playfield's stop on the tilt's size (2.2R d2), the ring's viscous loss and stops. Pure SI.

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
   // meridian (r, z). The depth delta = R - g has -Hqq. One rule for every bumper surface: the skirt's probe (ProbeSkirtRv) and the ring's (RevolveShape)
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
   using GroupStep::NormalSlope;   // (the shared rule, groupstep.h: ring contact R4 uses it too)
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
      double floorJ = 0.0, viscousJ = 0.0;                        // the skirt's losses: the playfield's stop on the tilt's size (2.2R d2), the tilt's damper (b2-9)
      double ringStopJ = 0.0, ringViscousJ = 0.0;                 // the ring's losses
      double coilJ = 0.0, elecJ = 0.0, resistJ = 0.0;              // coil: work on the ring (the drive), electrical energy delivered, lost in its resistance
      long restHits = 0, coilHits = 0;                             // ring impacts
      double tFirstCoilHit = -1.0, tLastCoilHit = -1.0, tFirstRestHit = -1.0, tLastRestHit = -1.0, vFirstCoilHit = 0.0, vFirstRestHit = 0.0;
      double tPulseStart = -1.0, tPulseEnd = -1.0;
      long pulses = 0;
   };

   struct StepLosses { double rim = 0.0, viscous = 0.0; };   // one evaluation's skirt losses (MlRows): the stop's on the size (rim on the playfield), the tilt's damper

   // The part's values by lifetime (PartRecords): its state, what one step keeps over its attempts, what one attempt keeps
   struct BumperState
   {
      PartBooks bk;
      double thx = 0.0, thy = 0.0, wx = 0.0, wy = 0.0;   // the skirt's tilt w = (thx, thy) (rad) and its last step's mean rate (rad/s: the next step's first guess)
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
      bool sStop = false;   // the skirt on its rigid stop (JetBumperDesign 2.2R d): the tilt's size held at sB, its direction the one unknown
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
      double gArrDphi = 0.0;     // with it: the direction's move of the free solve that crossed beta_f (PinOnStop), the re-solve's first guess (BeginStep)
   };
   struct BumperAttemptWork
   {
      CoilModel::OverMove gCoil;
      bool gCoilOn = false;
      mutable bool gArriving = true;
      double gLoadRad = 0.0;   // the skirt on its stop: the balls' moment along the tilt (the radial coordinate's generalised force, Loads), N m
      double gStopP = 0.0;     // the skirt on its stop: the playfield's push P on the size at this evaluation (MlRows, 2.2R d2), N m; FreedByStep: P < 0 frees it
      double gSizeW = 0.0;     // with it: the balls' work on the size's given move db, Q_b db (J): received by the part (Accept's drive), as the group books it as a drive on the balls
      double gLoad = 0.0;   // the balls' load on the ring at this attempt's evaluation (Loads); a step alone has no ball, so none (as a hinge's ClearLoads)
      double gH = 1e-6, gVolts = 0.0, gFCoil = 0.0, gDrive = 0.0, gRingLoss = 0.0;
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
      static constexpr int kZ = 0, kThx = 1, kThy = 2, kR = 3;   // the coordinates (kZ the skirt's height: held at rest, no unknown, given 0)
      JB::Bumper cfg;           // its geometry, masses and materials
      double reach = 0.05;      // m, the lever that turns a tilt rate into a speed (the rest watch: RestPose, RestSpeed)
      double TiltInertia() const { return I; }   // the skirt's tilt inertia about its pivot, kg m^2: the tilts' weight (2.2R b2-4c/d), for the load log
      bool coilEnabled = true;  // the table's (between cycles)
      std::vector<char> swLog;  // the switch's changes in order, until the owner reads them: 1 closed, 0 opened
      struct CoilStepBook { bool free = false; double dx = 0.0, v0 = 0.0, v1 = 0.0, i0 = 0.0, i1 = 0.0, h = 0.0, load = 0.0, elec = 0.0, res = 0.0, dField = 0.0, work = 0.0; };
      CoilStepBook cb;          // the last step's coil balance (a diagnostic)

      // The settings. gs: the group's settings, for the shared g
      void Configure(const JB::Params &prm, const GroupStep::Settings &gs)
      {
         cfg.Configure(prm);
         set = &gs;
         const JB::Params &p = cfg.p;
         I = cfg.mThetaEff;
         tIn = p.skirtTInnerMm * JB::MM;
         zRest = cfg.zRest;
         rRim = JB::SkirtRimR(p);
         Lt = (p.stemLenMm - p.tipRadiusMm) * JB::MM;
         dClose = p.switchCloseMm * JB::MM;
         reach = std::max(rRim, Lt);
         mR = p.ringMass;
         invM[3] = 1.0 / mR;
         stroke = p.ringStrokeMm * JB::MM;
         bobbin = p.coil.bobbinMm * JB::MM;
         fReturn = p.returnPreloadN;
         kReturn = p.returnKNPerM;
         cRing = p.ringViscousNsPerM;
         // the skirt (JetBumperDesign 2.2R c, b2-4c/d, b2-9): its resistance V(w) from the two settings, the full tilt where the rim's flat bottom meets the playfield (d)
         mlFt = p.skirtThresholdN;
         mlBf = JB::SkirtBetaF(p);   // beta_f (d: 5.8 deg at 1/8 in)
         mlKF = JB::SkirtKF(p);      // (the settings' check, PartsIni::LoadBumper, keeps it above 0)
         mlCt = p.skirtDampingNsPerM * rRim * rRim;   // c_t, N m s/rad: skirt_damping_ns_per_m at the rim (b2-9; 1.885e-3 at the defaults)
         // the tilts' weight: the skirt's own tilt inertia I (mThetaEff from its geometry and mass: 1.874e-6 kg m^2 at the defaults, 4.1 % above the design's 1.8e-6), the closure
         // weight and the measure only (b2-4c/d: no inertia in the motion)
         invM[1] = invM[2] = 1.0 / I;
         // ProfileHqq's axis rule (the turn term 0 where g_r = 0): a profile piece on the axis with a radial normal is told (DevelopmentRules 8; none in the jet's two)
         const JB::Revolve *const prof[2] = { &cfg.skirt0, &cfg.ring0 };
         static const char *const profName[2] = { "skirt", "ring" };
         for (int k = 0; k < 2; k++)
            if (AxisRadialNormal(*prof[k]))
               ContactSystem::NoticeRetired(std::string("Jet bumper: the ") + profName[k] + " profile reaches the axis with a piece that is not flat there: its depth's Hessian on the axis is taken without the turn's term (exact only for a flat)");
         Reset();
      }
      // At rest: no tilt, the ring up and still, the coil off. Nothing to settle
      void Reset()
      {
         thx = thy = wx = wy = t = 0.0;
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
      // the follower (2.2R e): D = L (sin beta + cos beta - 1), L the stem tip below the top-centre pivot (stem less tip radius, plus the centre thickness: 44.89 mm at the
      // defaults), beta the tilt at the step's end; cos beta - 1 = -2 sin^2(beta / 2) (no cancellation at a small tilt)
      double FollowerD() const
      {
         const double b = TiltNow(), sh = std::sin(0.5 * b);
         return (Lt + tIn) * (std::sin(b) - 2.0 * sh * sh);
      }
      // ---- the skirt (JetBumperDesign 2.2R, piece i3 1a) for the engine side (contactbumperpart.h) and the readouts (bumper.cpp) ----
      double PivotH() const { return zRest + tIn; }    // the pivot (its top centre) above the playfield, m (the flat bottom held at rest, zRest)
      double SkirtTIn() const { return tIn; }      // the skirt's centre thickness: the pivot above the profile's origin (the flat bottom's centre), m
      double TiltNow() const { return std::hypot(thx, thy); }   // the tilt's size now, rad
      double BetaF() const { return mlBf; }   // the skirt's full tilt beta_f, rad (2.2R d; the reach's geometric bound, 2.2R d3)
      // on the stop (2.2R d2): the tilt's size at the step's start b0 (pinned in this step from a free start: |w0|, PinOnStop; else sB) and the size's given move db = sB - b0
      double StopB0() const { return gArrB0 >= 0.0 ? gArrB0 : sB; }
      double StopDb() const { return gArrB0 >= 0.0 ? sB - gArrB0 : 0.0; }
      // the skirt's pose as the renderer's two angles (rad; world = Rx(ax) Ry(ay) body). The tilt is one rotation R(w), w = (thx, thy) (2.2R b2-1a), its size |w| the tilt exactly;
      // read from R(w)'s entries as Rx(ax) Ry(ay)'s: ay = atan2(M_02, M_00), ax = atan2(M_21, M_11). Not the same rotation: Rx Ry has M_01 = 0 where R(w) has T u v, so the drawn
      // skirt is off the model's by about 0.08 mm at a diagonal full tilt (audit1 #18, INFERRED); exact along either axis
      void TiltAngles(double &ax, double &ay) const
      {
         const Pose q = PoseAt(nullptr);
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

      // the part finder, the path test's motion term of the skirt (group A; GroupStep::Shape::PathMotion), P in the bumper's frame: it turns about its pivot (0, 0, zRest + tIn), its
      // top centre, by at most |dw| (one rotation R(w): two poses differ by one turn of at most that, paper_groupA.txt): (|P - pivot| + dLen / 2 + R) |dw| (a point that can touch the
      // ball lies within R of its centre: brief_aftercheck2 rule 6).
      // Its probe (ProbeSkirt: JB::Revolve::Closest in its own frame) is the profile's distance at any range
      double SkirtMotion(const V3 &P, const double dLen, const double R, const double *const trial) const
      {
         if (trial == nullptr)
            return 0.0;
         const double zm = zRest + tIn;   // (the pivot)
         // (on the stop the tilt's path is at most sB |dphi| + |db|, db the size's given move: 0, or the arrival step's, 2.2R d2)
         return (std::sqrt(P.x * P.x + P.y * P.y + (P.z - zm) * (P.z - zm)) + 0.5 * dLen + R) * (sStop ? sB * std::fabs(trial[kThx]) + std::fabs(trial[kThy]) : std::hypot(trial[kThx], trial[kThy]));
      }
      // kept gap (StepListDesign 8.3; JetBumper::GroupKeptFrame): the ball's centre c in the skirt's body frame at its pose now, ProbeSkirt's frame (PoseAt, ToBody), where its
      // fixed profile skirt0 stands still
      V3 SkirtFrame(const V3 &c) const { return PoseAt(nullptr).ToBody(c); }
      // The skirt's top for a ball centre and radius, the coordinates moved by trial (null = where they are): depth, normal, radius, and how its point moves with each coordinate
      // (the tilt one rotation R(w), 2.2R b2-1a, and the depth's Hessian for the turning term, i3 piece 2: ProbeSkirtRv)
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
         ProbeSkirtRv(c, q, b, rb, cb, sb, nr, R, h);
      }

      // ---- the group's interface ----
      int NumDof() const override { return (ringStop == 0 ? 4 : 3) - 1 - (sStop ? 1 : 0); }
      int MaxDof() const override { return 3; }
      int NumCoords() const override { return 4; }
      int DofOf(const int c) const override { return c != kR || ringStop == 0 ? Unk(c) : -1; }
      // the coordinate's place among its unknowns with the ring free: the height has none (2.2R piece 1a: the two tilts only), so the rest move down one
      // On the stop (2.2R d) kThx carries the direction phi (its unknown) and kThy the size, held (no unknown, given 0)
      int Unk(const int c) const { return c == kZ ? -1 : !sStop ? c - 1 : c == kThx ? 0 : c == kThy ? -1 : c - 2; }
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
            q.noInertia = true;   // (the skirt's tilts: no inertia in the motion, JetBumperDesign 2.2R b2-4c/d; invM the weight only; PartAccel gives 0, jetacc.md)
            return q;
         }
         q.rate = c == kZ ? 0.0 : c == kThx ? wx : wy;
         q.invM = c == kZ ? 0.0 : invM[c];   // (the height has no unknown, held at rest, given 0: no body a ball pushes off)
         q.invMFree = q.invM;
         q.reach = c == kZ ? 1.0 : rRim;
         q.maxMove = c == kZ ? 2e-3 : 0.05;
         q.noInertia = c != kZ;   // (the skirt's tilts: no inertia in the motion, JetBumperDesign 2.2R b2-4c/d; invM the weight only; PartAccel gives 0, jetacc.md)
         return q;
      }
      // the one-pass bound (ContactMovingPart::EnergyCap, ContactBumperPart, design.md AGREED item 4b): RestJ: the book's Energy at the rest Reset places it in (no tilt, the
      // ring up, still), the least of its stored energy (INFERRED: the rest is that least; the table's slope tilts the true least by micro-joules)
      double RestJ() const { return restJ; }
      double KineticJ() const override { return 0.5 * mR * vr * vr; }   // (the skirt has no mass: the ring's only)
      double Energy(const Ball *, int) const override   // (2.2R: the skirt holds V(w) only; the ring its kinetic energy, weight and return spring)
      {
         return KineticJ() + MlV(thx, thy) + mR * set->g.z * dr + fReturn * dr + 0.5 * kReturn * dr * dr;
      }
      // The step's facts, from the state now (accuracy only): the group holds the factors
      void StepFacts(const Ball *, int, const GroupStep::Settings &, GroupStep::StepFactList &f) override
      {
         // (2.2R b2-9: the tilt damper's time constant c_t / H over V's stiffest direction at the tilt now: V's Hessian's larger eigenvalue r_rim (F_t / s + K_F), across w;
         //  along w r_rim (F_t beta_s^2 / s^3 + K_F) is the softer. 4.0 ms flat at the defaults. No turn fact: the tilt has no inertia to carry a turn)
         {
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
         return true;
      }
      bool Eval(const double *x, const int off, const double h, V3 *, V3 *, double *Res, GroupStep::Jac J) override
      {
         double r[3];
         MlRows(x, off, h, r, J);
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
         // bit 2: the skirt's rigid stop (2.2R d), |w1| - beta_f; arriving while the size still grows at the move's end (w1 . dw > 0)
         if (!sStop && (mask & 4u))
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
      // bit 2, the skirt's rigid stop (2.2R d2): its tilt has no inertia, so reaching beta_f is no impact; the ring's stops (bits 0, 1) are impacts
      bool StopsMassless(const unsigned mask) const override { return mask != 0u && (mask & ~4u) == 0u; }
      // On its stop and the move just solved would take it past: it stays, the small speed it had goes. Stop rule 1 (bounce), runs/2026-11-22-touch-predict/design.md 3.2d:
      // within d at the start (touch_predict: stopNear > 0) it is on the stop whatever its start rate
      bool PinOnStop(const double *x, const int off) override
      {
         // every move read out of x first, in the layout the solve used (Unk changes with sStop); the state changes after, and only these locals are used then
         const bool freeS = !sStop, pastR = ringStop == 0 && StopExcess(x, off, 3u) > 0.0;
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
         const double dxR = ringStop == 0 ? x[off + Unk(kR)] : 0.0;
         // (the tilt: no inertia, the step's mean rate, the next step's first guess; the height has no unknown and stays at rest)
         double dtx = x[off + Unk(kThx)], dty = sStop ? 0.0 : x[off + Unk(kThy)];
         if (sStop)   // (on the stop: the direction's move to w1 = sB e(phi0 + dphi), from w0 whatever its size: the arrival step's too, 2.2R d2)
         {
            const double ph = std::atan2(thy, thx) + dtx;
            dtx = sB * std::cos(ph) - thx;
            dty = sB * std::sin(ph) - thy;
         }
         wx = dtx / h;
         wy = dty / h;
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
         bk.floorJ += gLoss.rim;
         bk.viscousJ += gLoss.viscous;
         // the coil's work; and the balls' work on the skirt's size over its given move (2.2R d2, gSizeW = Q_b db), which the group books as a drive on the balls
         // (groupstep.h Eval: driveW -= qF qEnd for a coordinate with no unknown): it arrives here and goes into V, the damper and the stop (gLoss), so the size's move is no drive
         driveJ = gDrive + gSizeW;
         lossJ = gLoss.rim + gLoss.viscous + stopJ + gRingLoss;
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
         else if (closed && d <= dClose)   // (2.2R e: no hysteresis, the massless skirt has no swing to cross the gap twice)
         {
            closed = false;
            swLog.push_back(0);
         }
         if (!pulseActive && !pulsePending && !closed)
            pulseArmed = true;
      }
      void ScaleSpeeds(const double f) override { wx *= f; wy *= f; vr *= f; }
      void ExplicitMove(const double *Res, const int off, const double h, double *x) const override
      {
         // (the ring only: the tilts have no inertia to move them, b2-4c: no move here, the next solve finds their balance; the height has no unknown)
         if (const int d = DofOf(kR); d >= 0)
            x[off + d] -= Res[off + d] * h * Coord(kR).invM * 0.5;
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
      // ---- the skirt's tilt as one rotation (2.2R b2-1a): w = (u, v, 0), R(w) x = C x + S w x x + T w (w.x), C, S, T of b^2 = |w|^2 and their two b^2-derivatives,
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
         double z = 0.0;                     // the skirt's flat bottom above the playfield: held at rest (zRest)
         double tx = 0.0, ty = 0.0;          // the tilt, the rotation w = (tx, ty) (2.2R b2-1a)
         double off = 0.0;                   // the pivot above the profile's origin in the body: tIn, its top centre (2.2R b2-1)
         double ux = 1.0, uy = 0.0;          // on the stop: the tilt's direction e(phi) at this pose, d w / d size (2.2R d2; the size column, ProbeSkirtRv)
         double M[3][3] = {};                // R(w), body to world, column j = R e_j
         V3 ToBody(const V3 &p) const
         {
            const V3 r(p.x, p.y, p.z - z - off);
            return V3(M[0][0] * r.x + M[1][0] * r.y + M[2][0] * r.z, M[0][1] * r.x + M[1][1] * r.y + M[2][1] * r.z, M[0][2] * r.x + M[1][2] * r.y + M[2][2] * r.z + off);
         }
         V3 Rotate(const V3 &b) const
         {
            return V3(M[0][0] * b.x + M[0][1] * b.y + M[0][2] * b.z, M[1][0] * b.x + M[1][1] * b.y + M[1][2] * b.z, M[2][0] * b.x + M[2][1] * b.y + M[2][2] * b.z);
         }
      };
      // The pose with the coordinates moved by dq (null = where they are)
      Pose PoseAt(const double *const dq) const
      {
         Pose q;
         double tx = thx + (dq != nullptr ? dq[kThx] : 0.0), ty = thy + (dq != nullptr ? dq[kThy] : 0.0);
         if (sStop)   // (on the stop: dq[kThx] the direction's move, dq[kThy] the size's given move (Coord: db = sB - b0 over the arrival step, else 0; 2.2R d2);
         {            //  the size sB - (db - dq[kThy]): sB exactly at the end; the direction phi0 + dq[kThx]; the state now (dq null): w0, its direction)
            const double ph = std::atan2(thy, thx) + (dq != nullptr ? dq[kThx] : 0.0);
            q.ux = std::cos(ph);
            q.uy = std::sin(ph);
            if (dq != nullptr)
            {
               const double b = sB - (StopDb() - dq[kThy]);
               tx = b * q.ux;
               ty = b * q.uy;
            }
         }
         q.tx = tx;
         q.ty = ty;
         q.z = zRest;   // (the height has no unknown and its given move is 0)
         q.off = tIn;
         // one rotation R(w): M = C I + S [w]x + T w w^T, w_z = 0
         double C[3], S[3], T[3];
         const double b2 = tx * tx + ty * ty;
         RvCST(b2, C, S, T);
         q.M[0][0] = C[0] + T[0] * tx * tx; q.M[0][1] = T[0] * tx * ty;        q.M[0][2] = S[0] * ty;
         q.M[1][0] = T[0] * tx * ty;        q.M[1][1] = C[0] + T[0] * ty * ty; q.M[1][2] = -S[0] * tx;
         q.M[2][0] = -S[0] * ty;            q.M[2][1] = S[0] * tx;             q.M[2][2] = C[0];
         return q;
      }
      // ProbeSkirt with the tilt one rotation w (2.2R b2-1a): the columns d(R(w) x)/dw_k (x the ball's centre from the pivot for the slope, the surface point for its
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
      // the skirt's own rows (JetBumperDesign 2.2R b2-4b, b2-9; piece i3 1a; on its stop, 2.2R d, the direction's row alone, first branch below): free, the tilts' rows h [gradbar V(w0, w1) + c_t (w1 - w0) / h], no inertia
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

      const GroupStep::Settings *set = nullptr;
      double invM[4] = { 0.0, 0.0, 0.0, 0.0 };        // per coordinate: kZ none (0), the tilts 1 / I (their weight, 2.2R b2-4c/d), the ring 1 / its mass
      double mlFt = 0.0, mlKF = 0.0, mlBf = 0.0;      // F_t (N), K_F (N/rad), beta_f (rad): 2.2R c, d
      double mlCt = 0.0;                              // c_t (N m s/rad): the tilt damper, skirt_damping_ns_per_m x r_rim^2 (b2-9)
      double mR = 0.0, stroke = 0.0, bobbin = 0.0, fReturn = 0.0, kReturn = 0.0, cRing = 0.0;   // the ring: mass (kg), stroke, coil bobbin (m), return spring preload (N) and rate (N/m), viscous loss (N s/m)
      double restJ = 0.0;   // Energy at Reset's rest (one-pass bound: RestJ)
      double I = 0.0, tIn = 0.0, zRest = 0.0, rRim = 0.0, Lt = 0.0, dClose = 0.0;   // the skirt: tilt weight (kg m^2), centre thickness, flat bottom at rest, rim round's radius, stem tip below its bottom, switch gap (m)
   };

   // The skirt's top: a surface the part carries
   class SkirtShape : public GroupStep::Shape
   {
   public:
      const Part *owner = nullptr;
      void Probe(const V3 &c, const double R, Hit &h, bool /*startPressed*/) const override { owner->ProbeSkirt(c, R, trial, h); }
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
   // A surface of revolution round the bumper's axis: the ring, carried by the part along its drop (one column, down)
   class RevolveShape : public GroupStep::Shape
   {
   public:
      const JB::Revolve *prof = nullptr;
      double edgeMin = 0.0;
      const Part *owner = nullptr;   // the part that carries it (set at Build)
      // the ball's centre c in the profile's frame, the ring dropped by its drop with the coordinates moved by tr (null = where it is now): Probe's frame, and the kept gap's
      // (StepListDesign 8.3; JetBumper::GroupKeptFrame), where the profile stands still
      V3 Frame(const V3 &c, const double *const tr) const { return V3(c.x, c.y, c.z + owner->RingDrop(tr)); }
      void Probe(const V3 &c, const double R, Hit &h, bool /*startPressed*/) const override
      {
         const V3 q = Frame(c, trial);
         const double rho = std::sqrt(q.x * q.x + q.y * q.y);
         const double cphi = rho > 1e-9 ? q.x / rho : 1.0, sphi = rho > 1e-9 ? q.y / rho : 0.0;
         const JB::Revolve::Near nr = prof->Closest(rho, q.z, edgeMin);
         h.delta = R - nr.g;
         h.n = V3(nr.nr * cphi, nr.nr * sphi, nr.nz);
         h.reff = KappaEff(R, nr);
         h.curvDist = rho;
         h.grad = 1.0;
         // the depth's Hessian and the normal's slope (paper 33, runs/2026-12-04-skirt-paper sum33; Hit::nh, hs, tn): the query point q = (c.x, c.y, c.z + drop) moves with
         // the centre and, along z, with the ring's drop (q linear in them: E = [I3 | e_z], no second-order term), so hs = -E^T Hqq E over (centre, drop), nh 4 (the drop's
         // row and column repeat z's). tn = -(I - n n^T) hs_c / |g|. Every entry the hit's nh covers is written here
         double Hqq[3][3];
         ProfileHqq(nr, rho, cphi, sphi, Hqq);
         const int nh = 4;
         for (int p = 0; p < nh; p++)
            for (int r = 0; r < nh; r++)
               h.hs[p][r] = -Hqq[p < 3 ? p : 2][r < 3 ? r : 2];   // (E's column 3 is e_z)
         NormalSlope(h, nh);
         h.nh = nh;
         const V3 down(0.0, 0.0, -1.0);
         h.nc = 1;
         h.c[0].Set(Part::kR, h.n.Dot(down), down, V3());
         // the drop is a translation: its point speed V = down and spin W = 0 are the same at every point and every state, so their slopes are zero (sum33 item 4)
         for (int i = 0; i < 3; i++)
            for (int p = 0; p < nh; p++)
               h.tv[0][i][p] = h.tw[0][i][p] = 0.0;
      }
   };
}
