// license:GPLv3+
//
// Jet bumper (docs/unified-physics/JetBumperDesign.txt): a skirt that rocks on its base rim, a stem that pushes a spoon switch down, and a steel ring driven by the AE-23-800 coil.
//
// The settings, the shapes, the masses and the materials, pure SI with no VPX types. The moving is the group step's: BumperGroup::Part (bumpergroup.h), JetBumper::EnginePart (contactbumperpart.h).
//
// Frame: the bumper axis is vertical through the origin; z is up from the playfield top. Lengths are metres inside; Params are in mm where the name says Mm.

#pragma once

#include <cmath>
#include <vector>
#include <algorithm>

#include "physics/rubbercontact.h"
#include "physics/coilmodel.h"
#include "physics/coresurfaces.h"

namespace JetBumper
{
   using RubberContact::V3;
   using RubberContact::RubberParams;

   constexpr double MM = 1e-3;
   constexpr double DEG = M_PI / 180.0;

   enum class DriveMode { Held, Pulse, External };

   // ---- settings. [user] stated by the user, [derived] from user numbers, [guess] mine, unverified (design section 5) ----
   struct Params
   {
      // geometry, mm
      double bodyDiaMm = 38.0;             // [user: typically]
      double bodyTopMm = 40.0;             // [guess]
      double skirtOdMm = 63.5;             // [user]
      double skirtInnerDiaMm = 44.9;       // [skirt.obj at OD 63.5]
      double skirtTInnerMm = 2.27;         // [skirt.obj]
      double skirtTEdgeMm = 0.5;           // [user: finite rim]
      double skirtClearanceMm = 3.18;      // [user: 1/8 in "for now"]
      double lipDiaMm = 38.0;              // the skirt's inner lip meets the base rim here
      double stemLenMm = 45.0;             // [user: below the skirt]
      double stemDiaMm = 4.76;             // [user: 3/16 in]
      double tipRadiusMm = 2.38;           // [assumed: full round of the stem]
      double coneRadiusMm = 6.35;          // [user: 1/2 in across]
      double coneDepthMm = 6.35;           // [user: 1/4 in deep]
      double ringOdMm = 63.5, ringIdMm = 45.0;   // [user]
      double ringSheetMm = 1.9;            // vertical thickness [stock ring mesh]
      double ringRiseMm = 7.7;             // [stock ring mesh]
      double ringMidRestMm = 26.9875;      // [user: the mid-face of the sloped top is at the top of the ball at rest]
      double ringStrokeMm = 10.0;          // [user]
      // masses, kg [guess, accepted by the user]
      double skirtMass = 7e-3, ringMass = 105e-3, spoonMass = 1e-3;
      double plasticDensity = 1100.0;      // kg/m^3 [guess], splits the skirt mass between wafer and stem
      // springs [guess, tuned by feel]
      double skirtKNPerM = 50.0, skirtPreloadN = 0.08, springRadiusMm = 8.0, skirtZeta = 0.3;   // [user 2026-11-02: hair-trigger; a ball at rest on the high side of a 6 deg slope must fire, about 0.085 N down at the rim available; the old 0.4 / 0.15 N needed 0.42 N and held a ball there; guess, not measured]
      double spoonKNPerM = 30.0, spoonPreloadN = 0.02, spoonZeta = 0.3;
      double returnKNPerM = 100.0, returnPreloadN = 1.6, ringViscousNsPerM = 0.5;
      // stops [guess]
      double ringStopReffMm = 5.0, ringRestE = 0.4, ringCoilE = 0.3, ringRestEMpa = 30.0;   // ring stops: Hertz contact at this effective radius; rest stop rubber (E), coil stop steel on steel
      double skirtStopKNPerM = 5e5, skirtStopZeta = 0.3;
      // switch
      double switchCloseMm = 0.79375;      // [user 2026-11-02: 1/32 in]
      double switchHystMm = 0.1;           // [guess]
      // coil: AE-23-800 as the sling code has it
      DriveMode mode = DriveMode::Pulse;
      double coilDelayMs = 0.0;            // jet_coil_delay_ms (a jet's pulse at a cycle's start): from the switch's closure to the pulse's start, counted from the next cycle's start (0 = that start). ASSUMED: no measured jet latency (PartData)
      double pulseMs = 40.0;              // [user 2026-11-02: 20 was too short in play; the ring doesn't reach its stop on slow hits] (was 20 ms [user 2026-10-26: 15 ms first, 20 ms after the first play test])
      CoilSettings coil;                   // AE-23-800 defaults; vSupply 28 V [user], x0 0.3 [user accepted]
      double plungerClosedFrac = 0.0;      // plunger position fraction when the ring is fully down (0 = plunger fully in) [guess]
      // contact materials: Young's modulus of the soft partner [guess], restitution at 0.5 m/s (plasticE, steelRingE: literature, PartData 3 'Elasticity'; was 0.5 / 0.6 with no source), friction [guess]
      double plasticEMpa = 2500.0, plasticNu = 0.35, plasticE = 0.9, plasticMu = 0.3;
      double steelRingE = 0.85, steelMu = 0.35;
      double ballRadiusM = 0.5 * 1.0625 * 0.0254, ballMassKg = 0.080;
      double edgeMinMm = 0.2;              // smallest rounding radius of a profile vertex
      // the massless skirt (JetBumperDesign 2.2R; [Bumpers] skirt_massless, 1 while it is tested, DevelopmentRules 6): 1 = the skirt's two tilts about its top centre, its own rows
      // the resistance V of 2.2R c and the tilt damper (b2-9), no height, no inertia row (BumperGroup::Part, massless). 0 = the skirt with mass (height, tilts, seats, springs), unchanged
      int skirtMassless = 1;               // skirt_massless
      double skirtThresholdN = 0.02;       // skirt_threshold_n: the force down at the rim (31.5 mm from the axis) at which the skirt starts to tilt (2.2R c F_t) [AGREED 12-06: feel value, no data]
      double skirtFullTiltN = 0.38;        // skirt_full_tilt_n: the force down at the rim at the full tilt (2.2R c F_full) [AGREED 12-06: from the parts, 0.85 mm wire + one 0.2 mm blade]
      double skirtDampingNsPerM = 1.9;     // skirt_damping_ns_per_m: the tilt damper (2.2R b2-9) as the force at the rim per rim speed, N s/m; its moment per tilt rate c_t = this x r_rim^2 [TUNED: half of critical, not measured; user 12-07]
   };

   // the massless skirt's resistance V(w) (JetBumperDesign 2.2R c, d), one rule for the part (BumperGroup::Part::Configure) and the settings' check (PartsIni::LoadBumper):
   // r_rim the rim round's centre from the axis, beta_f = asin(clearance / r_rim) the full tilt, K_F = (F_full - F_t beta_f / sqrt(beta_f^2 + beta_s^2)) / beta_f
   constexpr double kSkirtBetaS = 0.1 * DEG;   // beta_s: the seat's give, 0.1 deg [ASSUMED, FIXED in code, 2.2R c]
   inline double SkirtRimR(const Params &p) { return 0.5 * p.skirtOdMm * MM - 0.5 * p.skirtTEdgeMm * MM; }
   inline double SkirtBetaF(const Params &p) { return std::asin(std::min(1.0, p.skirtClearanceMm * MM / SkirtRimR(p))); }
   inline double SkirtKF(const Params &p)
   {
      const double bf = SkirtBetaF(p);
      return (p.skirtFullTiltN - p.skirtThresholdN * bf / std::sqrt(bf * bf + kSkirtBetaS * kSkirtBetaS)) / bf;
   }

   // ---- a surface of revolution: a polyline in (rho, z) swept by a radius rr that varies along it (a thin sheet with rounded edges) ----
   struct Revolve
   {
      struct Vtx { double r, z, rr; };
      std::vector<Vtx> v;
      struct Near
      {
         double g = 1e9;          // distance from the query point to the surface (negative inside)
         double nr = 0, nz = 1;   // unit normal in the meridian plane, surface -> point
         double rs = 0;           // radius of the surface point
         bool edge = false;       // the nearest point is a vertex (a rounded edge), not the flat of a segment
         double rr = 0;
         double gr = 0, gz = 1;   // the distance's exact gradient in the meridian plane: the unit normal (the exact sweep below is a true distance, its gradient unit everywhere)
         double dc = 0;           // the distance to the core's nearest point (a vertex: the round's centre; the cone: along its normal, dl / cos al); the depth's Hessian takes it on a vertex (skirt turning term, paper 29)
      };
      // The exact distance to the swept polyline (paper 31, runs/2026-12-04-skirt-paper p31.py closest_code): each segment a -> b (length L, sweep radii a.rr, b.rr) sweeps the round
      // cone tangent to its two end circles, sin al = (b.rr - a.rr) / L: its line's normal n = nl cos al - dhat sin al (nl from the core line to the point, dhat along a -> b), the
      // core point the point reaches along -n at tc = t + (d / L) tan al (t the projection, d the distance to the core line). 0 < tc < 1: g = d cos al - (t L) sin al - a.rr, the
      // normal n (unit), the surface point c(tc) + rr(tc) n; else the end circle |p - c| - rr. A segment with |b.rr - a.rr| >= L (or no length): one end circle holds the other,
      // the sweep is the larger circle alone. A constant radius (sin al 0, cos al 1) repeats the plain segment's arithmetic bit for bit (paper 31 item 6)
      Near Closest(double rho, double z, double edgeMin) const
      {
         Near best;
         for (size_t i = 0; i + 1 < v.size(); i++)
         {
            const Vtx &a = v[i], &b = v[i + 1];
            const double dr = b.r - a.r, dz = b.z - a.z, len2 = dr * dr + dz * dz, len = std::sqrt(len2), drr = b.rr - a.rr;
            // an end circle (t 0: a, 1: b): the distance to it, the normal from its centre
            const auto circle = [&](const double t) {
               const double cr = a.r + t * dr, cz = a.z + t * dz, rr = a.rr + t * drr;
               const double qr = rho - cr, qz = z - cz, d = std::sqrt(qr * qr + qz * qz);
               const double g = d - rr;
               if (g < best.g)
               {
                  best.g = g;
                  if (d > 1e-12) { best.nr = qr / d; best.nz = qz / d; }
                  else if (len > 0.0) { best.nr = -dz / len; best.nz = dr / len; }   // on the line: the normal to the left of the direction of travel
                  best.rs = cr + rr * best.nr;
                  best.edge = true;
                  best.dc = d;
                  best.rr = std::max(rr, edgeMin);
                  best.gr = best.nr;
                  best.gz = best.nz;
               }
            };
            if (!(std::fabs(drr) < len))   // (one end circle inside the other, or no length: the larger circle, a's when they are equal; no cone, no division by cos al)
            {
               circle(drr > 0.0 ? 1.0 : 0.0);
               continue;
            }
            const double sa = drr / len, ca = std::sqrt(1.0 - sa * sa);
            const double tu = ((rho - a.r) * dr + (z - a.z) * dz) / len2;
            const double qrl = rho - (a.r + tu * dr), qzl = z - (a.z + tu * dz), dl = std::sqrt(qrl * qrl + qzl * qzl);
            const double tc = tu + (dl / len) * (sa / ca);
            if (tc > 0.0 && tc < 1.0)   // the cone's line
            {
               const double g = dl * ca - (tu * len) * sa - a.rr;
               if (g < best.g)
               {
                  double nlr = -dz / len, nlz = dr / len;   // (on the core line: the normal to the left of the direction of travel)
                  if (dl > 1e-12) { nlr = qrl / dl; nlz = qzl / dl; }
                  const double nr = nlr * ca - sa * (dr / len), nz = nlz * ca - sa * (dz / len), rr = a.rr + tc * drr;
                  best.g = g;
                  best.nr = nr;
                  best.nz = nz;
                  best.rs = (a.r + tc * dr) + rr * nr;
                  best.edge = false;
                  best.dc = dl / ca;
                  best.rr = std::max(rr, edgeMin);
                  best.gr = nr;
                  best.gz = nz;
               }
            }
            else
               circle(tc <= 0.0 ? 0.0 : 1.0);
         }
         return best;
      }
   };

   // What the settings give: the skirt's mass properties, the three surfaces, the materials, the coil's constants, the ring stops' stiffness. No state.
   class Bumper
   {
   public:
      Params p;
      double zRest = 0.0, zBase = 0.0;     // skirt centre height at rest; height of the base rim the lip rests against
      double cmZ = 0.0, mThetaEff = 0.0;   // skirt centre of mass (body frame z), inertia about x/y of the skirt about the rim-plane centre
      Revolve skirt0, ring0, body0;        // skirt in its own frame, ring at rest, body fixed
      RubberParams skirtMat, ringMat, bodyMat;
      CoilDerived coilD;
      double kRest = 0.0, kCoil = 0.0;     // ring stops: k (N/m^1.5)

      void Configure(const Params &prm)
      {
         p = prm;
         const double R = p.ballRadiusM;
         // --- skirt mass properties from the profile: flat bottom, top from tInner (to the inner dia) tapering to tEdge at the rim ---
         const double rOut = 0.5 * p.skirtOdMm * MM, rIn = 0.5 * p.skirtInnerDiaMm * MM, tIn = p.skirtTInnerMm * MM, tEd = p.skirtTEdgeMm * MM;
         const double rStem = 0.5 * p.stemDiaMm * MM, lStem = p.stemLenMm * MM;
         double mWafer = 0.0, iWaferDiam = 0.0, zWaferMoment = 0.0;
         const int n = 400;
         for (int i = 0; i < n; i++)
         {
            const double r = (i + 0.5) * rOut / n;
            const double th = r <= rIn ? tIn : tIn + (tEd - tIn) * (r - rIn) / (rOut - rIn);
            const double dm = p.plasticDensity * 2.0 * M_PI * r * th * (rOut / n);
            mWafer += dm;
            iWaferDiam += dm * 0.5 * r * r + dm * th * th / 12.0;
            zWaferMoment += dm * 0.5 * th;
         }
         // scale the densities so the total is the stated skirt mass (wafer + stem)
         const double stemFull = p.plasticDensity * M_PI * rStem * rStem * lStem;
         const double sc = p.skirtMass / (mWafer + stemFull);
         mWafer *= sc; iWaferDiam *= sc; zWaferMoment *= sc;
         const double mStem = stemFull * sc;
         const double zWaferCm = zWaferMoment / mWafer, zStemCm = -0.5 * lStem;
         cmZ = (mWafer * zWaferCm + mStem * zStemCm) / p.skirtMass;
         const double iStemAboutPlane = mStem * (lStem * lStem / 12.0 + zStemCm * zStemCm) + mStem * rStem * rStem / 4.0;
         const double iWaferAboutPlane = iWaferDiam + mWafer * zWaferCm * zWaferCm;
         mThetaEff = iWaferAboutPlane + iStemAboutPlane;                        // about the diameter through the centre of the bottom plane: the tilt coordinate turns about the plane centre
         zRest = p.skirtClearanceMm * MM;
         zBase = zRest + tIn;

         // --- profiles ---
         // skirt top surface (body frame, origin at the centre of the flat bottom): inner lip (r = lip radius) -> inner dia -> rim, as a variable-radius sweep ending in a round rim
         const double rLip = 0.5 * p.lipDiaMm * MM, rRim = SkirtRimR(p);
         skirt0.v = { { rLip, tIn, 0.0 }, { rIn, tIn, 0.0 }, { rRim, 0.5 * tEd, 0.5 * tEd } };
         // ring: the top face is the line from (ID/2, zTopIn) to (OD/2, zTopIn + rise); mid-face at ringMidRest at rest; the sheet is swept 0.5 * sheet (normal) below it
         {
            const double rI = 0.5 * p.ringIdMm * MM, rO = 0.5 * p.ringOdMm * MM, rise = p.ringRiseMm * MM;
            const double slope = std::atan2(rise, rO - rI);
            const double rrSheet = 0.5 * p.ringSheetMm * MM * std::cos(slope);   // half the sheet measured along the normal
            const double zTopIn = p.ringMidRestMm * MM - 0.5 * rise;
            const double down = 0.5 * p.ringSheetMm * MM;                         // the centreline is the top face moved down by half the vertical thickness (same ID and OD)
            ring0.v = { { rI, zTopIn - down, rrSheet }, { rO, zTopIn + rise - down, rrSheet } };
         }
         body0.v = { { 0.5 * p.bodyDiaMm * MM, zBase, 0.5 * MM }, { 0.5 * p.bodyDiaMm * MM, p.bodyTopMm * MM, 0.5 * MM }, { 0.0, p.bodyTopMm * MM, 0.5 * MM } };
         CoreSurf::NoteProfile("jet bumper skirt", skirt0.v);   // core piece 2: the load-time convexity check (core_surfaces on only)
         CoreSurf::NoteProfile("jet bumper ring", ring0.v);
         CoreSurf::NoteProfile("jet bumper body", body0.v);

         // --- materials ---
         const double steelEstarMpa = 200e9 / (2.0 * (1.0 - 0.3 * 0.3)) * 1e-6;   // steel on steel: E* = E / (2 (1 - nu^2))
         {
            RubberParams rp;
            rp.eMpa = p.plasticEMpa; rp.nu = p.plasticNu; rp.thicknessMm = 100.0; rp.betaLayer = 0.0; rp.mu = p.plasticMu; rp.twist = true; rp.normalLoss = false;
            rp.gammaKK = RubberContact::CalibrateKK(rp, R, p.ballMassKg, 0.5, p.plasticE);
            skirtMat = rp;
            bodyMat = rp;
         }
         {
            RubberParams rp;
            rp.eMpa = steelEstarMpa; rp.nu = 0.0;   // E* itself (as HingeBody::SetupStop)
            rp.thicknessMm = 100.0; rp.betaLayer = 0.0; rp.mu = p.steelMu; rp.twist = true; rp.normalLoss = false;
            rp.gammaKK = RubberContact::CalibrateKK(rp, R, p.ballMassKg, 0.5, p.steelRingE);
            ringMat = rp;
         }
         // ring stops: the Hertz stiffness of each, for the stop's contact time
         {
            const double sq = std::sqrt(p.ringStopReffMm * MM);
            kCoil = (4.0 / 3.0) * steelEstarMpa * 1e6 * sq;
            kRest = (4.0 / 3.0) * (p.ringRestEMpa * 1e6 / (1.0 - 0.25)) * sq;
         }
         // coil constants (the sling's law)
         CoilModel::Derive(p.coil, coilD);
      }
   };
}
