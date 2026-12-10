// license:GPLv3+
//
// Ball / rubber contact force model (unified engine).
//
// Pure SI maths with no VPX types, so the same code runs inside VPX and in the standalone test harness
// (runs/2026-10-04-rubber/rubber_harness.cpp). It is a direct port of the contact loop of
// runs/2026-10-04-rubber/rubber_contact.py; the two must stay in step. See DESIGN_engine_integration.md.
//
// Model (all constants are in RubberParams and meant to be edited; the defaults are unverified guesses):
//   geometry  the flipper outline (base circle, end circle, two tangent faces) is the OUTER SURFACE of the rubber, extruded
//             between zLo and zHi above the playfield. The contact point is the nearest point of that surface to the
//             ball centre, so the normal is fully 3D (it is horizontal while the ball centre is inside [zLo, zHi]).
//   patch     a = sqrt(Reff * delta); Reff = R*sqrt(r/(R+r)) on a curved surface of horizontal radius r, R on a flat face
//             (sphere on a vertical cylinder, circular-patch approximation of the elliptical contact)
//   normal    F = (4/3) E* a^3/Reff * (1 + beta (a/h)^3) * (1 + 1.5 alpha ddot), never pulling
//             Hertz + thin bonded layer stiffening + Hunt-Crossley damping (rebound ratio ~ 1 - alpha v)
//   shear     Mindlin spring kt = 8 G* a times shearScale (the sideways stiffness: < 1 where the rubber itself gives way, a tube on a post, a strip on a bat), a damper
//             shearTan sqrt(kt mt), spring and damper together within mu Fn. Mindlin-Deresiewicz: a patch that grows holds the force, one that shrinks holds the stretch.
//             The stretch xi is kept in RubberState and re-seated at the cap on the spring's force alone
//   twist     drilling-friction torque (3 pi/16) mu a Fn opposing spin about the contact normal
//   rolling   hysteresis rolling resistance: a ball rolling on rubber compresses the rubber ahead and the rubber behind
//             recovers with a lag, which moves the pressure centre ahead of the ball centre. Torque on the ball
//             T = mu_rr R Fn opposing the ball's rolling relative to the bat, with the equal and opposite torque on the bat.
//             mu_rr = 2.34 (p_a / E) tan(delta), p_a = Fn / (pi a^2)   (Persson, arXiv 1008.4493, hard sphere on a
//             viscoelastic solid at low speed). Evaluated every step from the contact state, so the only input is the
//             rubber's loss tangent. tan(delta) is PROVISIONAL (a typical elastomer, 0.1-0.3; not measured for flipper
//             rubber) and is taken constant; it really depends on frequency (~ v/a, 100-150 Hz here). 0 switches it off.
//             The roll axis is the vertical one (the way a ball rolls along a vertical rubber face), and the rolling
//             rate is the ball's spin relative to the bat's own rotation.
//
// Coordinates: the caller passes everything relative to the flipper pivot (pivot at the origin, z up from the playfield),
// angles in radians, forces in N, torques in N m, lengths in m.

#pragma once

#include <cmath>
#include <algorithm>
#include <vector>
#include <array>
#include <map>
#include <utility>
#include <cstring>
#include <cstdint>
#include <cstdlib>
#include <atomic>
#include <memory>
#include <string>
#include "contactprof.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// The reach of a ball over one cycle (to-do N5, the one reach rule; shared finder design.md section 3): how far its centre can move in dt from its speed and its
// acceleration, reach = speed x dt + 1/2 x accel x dt^2 (m; speed m/s, accel m/s^2, dt s). Used by the shared finder's per-cycle query (to-do 1.34 P2a) and the
// group step's part finder lists (P6a). Here, not in contactsurface.h, so the group step needs no VPX types (ModelStandards 2e).
inline double ContactReachM(const double speed, const double accel, const double dt) { return speed * dt + 0.5 * accel * dt * dt; }
// the energy reach (runs/2026-11-13-finder-P6/design_reach.md sections 1, 4b; to-do N5's one reach rule): how far a body (a ball, a part's turn or travel) can get in T.
// Energy enters only through the drives and what feeds it: 1/2 m v^2 <= 1/2 m v0^2 + E + m a x, so dx/dt <= sqrt(c^2 + 2 a x), c^2 = v0^2 + 2 E / m:
// x <= c T + 1/2 a T^2, v_max = c + a T (m and v0 in the body's own units: kg and m/s, or kg m^2 and rad/s; E J; a the largest drive acceleration). E 0: the reach rule above
inline double EnergyReach(const double v0, const double E, const double m, const double a, const double T, double *const vMax = nullptr)
{
   const double c = std::sqrt(v0 * v0 + 2.0 * std::max(E, 0.0) / m);
   if (vMax != nullptr)
      *vMax = c + a * T;
   return c * T + 0.5 * a * T * T;
}
// the drive-capped move (design_reach.md section 1; one law for every part's EnergyMove): the energy reach above, and at most what the body makes in T with all its energy as speed:
// its kinetic energy, the feed E and its drives' work bound D (J, the drives' largest work over the move): sqrt(v0^2 + 2 (E + D) / m) T, plus add (a term the caller's law adds, e.g.
// gravity's 1/2 g T^2 on a part it pulls beyond its drives' bound; 0 none). a: the largest drive acceleration (+infinity: none known, the cap alone decides)
inline double DriveCappedReach(const double v0, const double E, const double m, const double a, const double D, const double T, const double add = 0.0)
{
   return std::min(EnergyReach(v0, E, m, a, T), std::sqrt(v0 * v0 + 2.0 * (std::max(E, 0.0) + D) / m) * T + add);
}

namespace RubberContact
{
   // VPX_EVAL_PROF (diagnostic, brief2; nothing reads it for the physics): groupstep.h's lap inside one probe read (lap set by GroupStep::EP; in: a read's scope is open) and the
   // read's counters. Section ids = GroupStep::EpSec's (static_assert there). reads: static end, mid; part end, mid
   enum { kEpNear = 29, kEpFaces, kEpFacePass, kEpEdge, kEpMerge, kEpPatch, kEpTube, kEpHit };
   struct EvalProfHook
   {
      void (*lap)(int) = nullptr;
      bool in = false;
      long long reads[4] = {}, mesh = 0, cand = 0, early = 0, cutB = 0, full = 0, pressed = 0, edgeNodes = 0, patches = 0, tube = 0;
   };
   inline EvalProfHook &EpHook()
   {
      static EvalProfHook h;
      return h;
   }
   inline void EpProbeLap(const int s)
   {
      if (EpHook().in)
         EpHook().lap(s);
   }
   struct V3
   {
      double x = 0.0, y = 0.0, z = 0.0;
      V3() = default;
      V3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
      V3 operator+(const V3 &o) const { return V3(x + o.x, y + o.y, z + o.z); }
      V3 operator-(const V3 &o) const { return V3(x - o.x, y - o.y, z - o.z); }
      V3 operator*(double s) const { return V3(x * s, y * s, z * s); }
      V3 operator/(double s) const { return V3(x / s, y / s, z / s); }
      double Dot(const V3 &o) const { return x * o.x + y * o.y + z * o.z; }
      V3 Cross(const V3 &o) const { return V3(y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x); }
      double Length() const { return std::sqrt(Dot(*this)); }
   };
   // step 3a (runs/2026-12-08-surface-split/brief_prep.md): a per-ball feature list's completeness, one rule for every such list (GroupStep::NearList, a moving mesh's;
   // contactsurfacehost.cpp FinderBallQ, the static finder's). The list holds every feature whose box lies within r of c0, so at a centre c it is complete for a radius rho
   // when rho <= r - |c - c0| (Room: the radius it is complete for at c). NearList: r < 0 = exact pieces, no centre (the hinge)
   struct ListReach
   {
      V3 c0;            // the query's centre, m
      double r = 0.0;   // the radius the list is complete for around c0, m
      double Room(const V3 &c) const { return r - (c - c0).Length(); }
      bool Complete(const V3 &c, const double rho) const { return rho <= Room(c); }
   };

   struct RubberParams
   {
      double eMpa = 12.0;            // effective Young's modulus (rubber_e_mpa)
      double nu = 0.5;               // Poisson ratio: fixed, solid rubber is ~incompressible (not an ini setting)
      double thicknessMm = 3.2;      // rubber layer thickness
      double alphaSPerM = 0.05;      // normal damping; rebound ratio ~ 1 - alpha*v
      double gammaKK = 0.0;          // > 0: viscoelastic (Kuwabara-Kono) normal damping instead of alpha: Fd = gamma a v_n (a = contact radius), N s / m^2. The rebound ratio then falls only as v^(1/5), close to a constant restitution; see CalibrateKK
      double betaLayer = 0.33;       // thin-layer stiffening coefficient (approximation, unchecked)
      double mu = 0.8;               // rubber / steel friction (black / white rubber; user, 2026-10-30)
      double shearScale = 1.0;       // the sideways stiffness, a multiplier on Mindlin's 8 G* a. 1 = a thick solid body (steel, plastic, wood). Rubbers: [Rubbers] sideways_stiffness, [Flippers] rubber_sideways_stiffness
      double shearTan = 0.4;         // loss tangent of the sideways spring: damper c = shearTan sqrt(kt mt), a damping ratio of shearTan / 2. A rubber's is its own tan_delta (the same material; for nu 0.5, E = 3 G at every frequency). This default is for contacts that are not rubber (steel, plastic, wood; the old damping ratio 0.2, a guess): it stands in for their micro-slip
      bool twist = true;             // drilling friction on/off
      double tanDelta = 0.0;         // loss tangent for the rolling resistance (0 = off); see the header comment
      double rollingMu = 0.0;        // floor of the rolling-resistance coefficient of a static surface (the playfield: [Contact] rolling_resistance); 0 = none
      bool normalLoss = false;       // tanDelta also damps the normal force: a dashpot c = tanDelta sqrt(k m) (damping ratio tanDelta / 2 at the contact's own natural frequency), so a ball at rest settles; off for the flipper bat
      double zLoMm = 0.36 * 25.4;    // rubber bottom above the playfield surface (adjustable)
      double heightMm = 0.44 * 25.4; // rubber height
   };

   struct BallSI
   {
      double R = 25.0 * 0.53975e-3;  // radius, m
      double m = 0.080;              // mass, kg
      double Inertia() const { return 0.4 * m * R * R; }
   };

   // Flipper outline in the horizontal plane. rb: base circle radius (at the pivot), re: end circle radius, Lc: centre-to-centre.
   struct Outline
   {
      double rb = 0.0, re = 0.0, Lc = 0.0;

      struct Nearest
      {
         double px, py;       // nearest point on the outline
         double nx, ny;       // outward unit normal there
         double radius;       // horizontal radius of curvature: rb, re, or INFINITY on a face
      };

      Nearest NearestPoint(double qx, double qy, double phi) const
      {
         const double nu = (rb - re) / Lc;
         const double nv = std::sqrt(std::max(0.0, 1.0 - nu * nu));
         const double ux = std::cos(phi), uy = std::sin(phi);
         const double vx = -std::sin(phi), vy = std::cos(phi);
         const double ex = Lc * ux, ey = Lc * uy;
         Nearest best{};
         double bestD = INFINITY;
         auto consider = [&](double px, double py, double nx, double ny, double rad) {
            const double d = std::sqrt((qx - px) * (qx - px) + (qy - py) * (qy - py));
            if (d < bestD)
            {
               bestD = d;
               best = Nearest{ px, py, nx, ny, rad };
            }
         };

         // two faces
         for (int k = 0; k < 2; k++)
         {
            const double side = (k == 0) ? 1.0 : -1.0;
            const double nx = nu * ux + side * nv * vx, ny = nu * uy + side * nv * vy;
            const double ax = rb * nx, ay = rb * ny;
            const double bx = ex + re * nx, by = ey + re * ny;
            const double tx = bx - ax, ty = by - ay;
            const double L2 = tx * tx + ty * ty;
            const double s = std::min(std::max(((qx - ax) * tx + (qy - ay) * ty) / L2, 0.0), 1.0);
            consider(ax + s * tx, ay + s * ty, nx, ny, INFINITY);
         }
         // base circle: valid where the outward normal m satisfies m.u <= nu
         {
            const double dx = qx, dy = qy;
            const double dn = std::sqrt(dx * dx + dy * dy);
            if (dn > 1e-12)
            {
               const double mx = dx / dn, my = dy / dn;
               if (mx * ux + my * uy <= nu)
                  consider(rb * mx, rb * my, mx, my, rb);
               else
                  for (int k = 0; k < 2; k++)
                  {
                     const double side = (k == 0) ? 1.0 : -1.0;
                     const double nx = nu * ux + side * nv * vx, ny = nu * uy + side * nv * vy;
                     consider(rb * nx, rb * ny, nx, ny, rb);
                  }
            }
         }
         // end circle: valid where m.u >= nu
         {
            const double dx = qx - ex, dy = qy - ey;
            const double dn = std::sqrt(dx * dx + dy * dy);
            if (dn > 1e-12)
            {
               const double mx = dx / dn, my = dy / dn;
               if (mx * ux + my * uy >= nu)
                  consider(ex + re * mx, ey + re * my, mx, my, re);
               else
                  for (int k = 0; k < 2; k++)
                  {
                     const double side = (k == 0) ? 1.0 : -1.0;
                     const double nx = nu * ux + side * nv * vx, ny = nu * uy + side * nv * vy;
                     consider(ex + re * nx, ey + re * ny, nx, ny, re);
                  }
            }
         }
         return best;
      }
   };

   // Hertz effective radius of a sphere (radius R) on a vertical cylinder of horizontal radius r (INFINITY = flat face)
   inline double EffectiveRadius(double R, double r)
   {
      if (!std::isfinite(r))
         return R;
      const double Rx = 1.0 / (1.0 / R + 1.0 / r);
      return std::sqrt(Rx * R);
   }

   struct Probe
   {
      bool overlap = false;  // the ball (radius R) penetrates the rubber surface
      V3 point;              // nearest point on the rubber surface (outline extruded over [zLo, zHi])
      double dist = 0.0;     // distance from the ball centre to that point
      double delta = 0.0;    // penetration depth R - dist (positive = overlapping), m
      double reff = 0.0;     // Hertz effective radius at that point, m
   };

   // Pure geometry, no state: nearest point of the 3D rubber surface to the ball centre c (pivot frame, m).
   // Works for balls that already overlap (delta > 0); the outline is the outer surface of the rubber, extruded
   // between zLo and zHi, so the normal tilts above and below the rubber and is horizontal in between.
   inline Probe ProbeSurface(const RubberParams &rp, const BallSI &ball, const Outline &ol, double phi, const V3 &c)
   {
      const double zLo = rp.zLoMm * 1e-3, zHi = (rp.zLoMm + rp.heightMm) * 1e-3;
      const Outline::Nearest nn = ol.NearestPoint(c.x, c.y, phi);
      Probe pr;
      pr.point = V3(nn.px, nn.py, std::min(std::max(c.z, zLo), zHi));
      pr.reff = EffectiveRadius(ball.R, nn.radius);
      pr.dist = (c - pr.point).Length();
      pr.delta = ball.R - pr.dist;
      pr.overlap = pr.delta > 0.0;
      return pr;
   }

   // The rolling and twist stick springs' angles at a contact (group step, [Contact] roll_model 1): th in the contact plane (rolling), tw about the normal (twist), rad
   struct RollAngle
   {
      V3 th;
      double tw = 0.0;
   };

   struct RubberState
   {
      V3 xi;                 // shear spring state (tangent plane), m; zero when not in contact
      RollAngle ra;          // rolling and twist springs (group step, roll_model 1); zero when not in contact
      bool lasting = false;  // lasting_rule: the contact was lasting at the last step (GroupStep::Item::lasting); false when not in contact
      void Reset() { xi = V3(); ra = RollAngle(); lasting = false; }
   };

   struct ContactResult
   {
      bool inContact = false;
      V3 force;              // force on the ball, N
      V3 torqueOnBall;       // torque on the ball about its centre, N m
      double torqueOnBat = 0.0; // torque on the bat about the vertical axis through the pivot, N m (closing = +phi direction)
      V3 normal;             // contact normal, pointing from the rubber surface to the ball centre
      V3 point;              // nearest point on the rubber surface
      double delta = 0.0;    // compression, m
      double patchA = 0.0;   // contact patch radius, m
      double fn = 0.0;       // normal force magnitude, N
      double reff = 0.0;     // effective radius used, m
      double dist = 0.0;     // distance from the ball centre to the rubber surface point, m (set even when not in contact)
   };

   // The restitution of a normal impact at speed v0 of a ball (radius R, mass m) on a flat surface with the Hertz law (contactlaw.h) and viscoelastic damping gamma (no layer, no friction).
   inline double ImpactRestitutionKK(const RubberParams &rp, double R, double m, double gamma, double v0)
   {
      const double Estar = rp.eMpa * 1e6 / (1.0 - rp.nu * rp.nu);
      const double tc = 2.9 * std::pow(m * m / (R * Estar * Estar * v0), 0.2);   // Hertz contact time
      const double dt = tc / 4000.0;
      double d = 0.0, vd = v0;   // compression and its rate (approach speed positive)
      for (int i = 0; i < 40000; i++)
      {
         const double a = std::sqrt(R * std::max(d, 0.0));
         const double Fe = (4.0 / 3.0) * Estar * std::pow(std::max(d, 0.0), 1.5) * std::sqrt(R);
         double Fd = gamma * a * vd;
         if (rp.normalLoss && rp.tanDelta > 0.0 && d > 0.0)   // the loss tangent's dashpot is part of the contact too
            Fd += rp.tanDelta * std::sqrt(1.5 * Fe * m / std::max(d, 1e-9)) * vd;
         const double Fn = std::max(0.0, Fe + Fd);
         vd -= Fn / m * dt;
         d += vd * dt;
         if (d <= 0.0 && i > 0)
            return std::max(0.0, -vd) / v0;
      }
      return 0.0;
   }

   // The gamma that gives the restitution eTarget at speed vRef (bisection in log gamma; the rebound falls with gamma). eTarget >= 0.995 gives 0 (an elastic impact).
   inline double CalibrateKK(const RubberParams &rp, double R, double m, double vRef, double eTarget)
   {
      if (eTarget >= 0.995)
         return 0.0;
      double lo = 1.0, hi = 1e9;
      for (int i = 0; i < 48; i++)
      {
         const double mid = std::sqrt(lo * hi);
         if (ImpactRestitutionKK(rp, R, m, mid, vRef) > eTarget)
            lo = mid;
         else
            hi = mid;
      }
      return std::sqrt(lo * hi);
   }

   // ---- Static rubber objects (posts, wall rubbers): a tube of circular cross-section swept along a polyline centreline ----

   struct TubeProbe
   {
      bool overlap = false;
      int ktG = -1;          // brief_ring2 S3: a ring node's patch: its index into KtGrads() (the slopes of ktW and ktS on the ball's centre); -1 every other patch (in the padding)
      V3 point;              // nearest point on the centreline
      V3 normal;             // surface -> ball centre (unit)
      double dist = 0.0;     // ball centre to centreline, m
      double delta = 0.0;    // R + rho - dist, m
      double reff = 0.0;     // Hertz effective radius, m
      double rho = 0.0;      // tube radius, m
      int seg = -1;          // segment index of the nearest point
      double grad = 1.0;     // ProbePatch: the length of the depth's gradient along normal (below 1 where the patch spans a fold)
      double ktW = 0.0;      // ring contact (StaticSurfaceDesign 8 R5): a patch that is one node of a ring: its line grip stiffness per shear modulus, 2 sqrt(2) sqrt(reff / R) W (m); 0 unset
      double ktS = 0.0;      // ring contact: the sum of ktW over its span's nodes (the damper shared by stiffness, E_ring_fric.py: ct_k = ShearC(Gs ktS) ktW / ktS); 0 unset
   };

   // Two parts of one surface pressing a ball (the arms of a fold, a concave corner of a mesh) are two Hertz contacts: their stored energies add, as one depth d = (dA^2.5 + dB^2.5)^0.4 with gradient
   // (dA^1.5 nA + dB^1.5 nB) / d^1.5 (MergeBars' level form fills s25 and g)
   struct FoldSum
   {
      double s25 = 0.0;
      V3 g;
      void Finish(TubeProbe &pr) const
      {
         const double d = std::pow(s25, 0.4);
         const V3 gr = g / (d * std::sqrt(d));
         const double gl = gr.Length();
         pr.delta = d;
         if (gl > 1e-6)
         {
            pr.normal = gr / gl;
            pr.grad = gl;
         }
      }
   };

   // Surface curvature along the tube at the contact (signed, 1/m, > 0 convex), the torus's curvature along its parallel (Meusnier): for a centreline of curvature k,
   // cos/(1/k + rho cos), cosang the 3D cosine between the contact's unit normal and the centreline's in-plane normal pointing away from its centre of curvature
   // (+1 the outer equator, -1 the inner one, 0 the top: a normal along the binormal sees no bend along the tube).
   inline double TubeAlongCurvature(double k, double rho, double cosang)
   {
      if (k < 1e-9)
         return 0.0;
      return cosang / (1.0 / k + rho * cosang);
   }

   // What a static centreline gives for free on every probe: the bend at each vertex and the segment bounds. Built once (BuildTubePre); ProbeTube(..., &pre) then returns
   // exactly what ProbeTube without it does, minus the acos / sqrt per probe and with most segments rejected by their bounding sphere.
   struct TubePre
   {
      std::vector<V3> t;                 // segment i: pts[i+1] - pts[i]
      std::vector<double> L2;            // |t|^2 (0 = degenerate, skipped)
      std::vector<V3> mid;               // bounding sphere of the segment
      std::vector<double> rad;
      std::vector<V3> gmid;              // bounding sphere of each group of kGroup segments
      std::vector<double> grad;
      std::vector<double> kap;           // turning curvature at vertex j (0 at the ends)
      std::vector<double> dnx, dny;      // horizontal unit direction of the change of heading at vertex j
      std::vector<char> dnOk;            // dn long enough to normalise
      static constexpr int kGroup = 8;
      mutable int hint = 0;              // segment that was nearest last time: its distance is the first bound
   };

   inline double TubeKappa(const V3 *pts, int n, int j)
   {
      if (j < 1 || j > n - 2)
         return 0.0;
      const V3 t0 = pts[j] - pts[j - 1], t1 = pts[j + 1] - pts[j];
      const double l0 = t0.Length(), l1 = t1.Length();
      if (l0 <= 0.0 || l1 <= 0.0)
         return 0.0;
      return std::acos(std::min(std::max(t0.Dot(t1) / (l0 * l1), -1.0), 1.0)) / (0.5 * (l0 + l1));
   }

   inline void BuildTubePre(TubePre &pre, const V3 *pts, int n)
   {
      const int ns = std::max(0, n - 1);
      pre.t.assign(ns, V3());
      pre.L2.assign(ns, 0.0);
      pre.mid.assign(ns, V3());
      pre.rad.assign(ns, 0.0);
      for (int i = 0; i < ns; i++)
      {
         pre.t[i] = pts[i + 1] - pts[i];
         pre.L2[i] = pre.t[i].Dot(pre.t[i]);
         pre.mid[i] = pts[i] + pre.t[i] * 0.5;
         pre.rad[i] = 0.5 * std::sqrt(pre.L2[i]);
      }
      const int ng = (ns + TubePre::kGroup - 1) / TubePre::kGroup;
      pre.gmid.assign(ng, V3());
      pre.grad.assign(ng, 0.0);
      for (int g = 0; g < ng; g++)
      {
         const int i0 = g * TubePre::kGroup, i1 = std::min(ns, i0 + TubePre::kGroup);   // vertices i0 .. i1
         V3 sum;
         for (int i = i0; i <= i1; i++)
            sum = sum + pts[i];
         pre.gmid[g] = sum / (double)(i1 - i0 + 1);
         double r2 = 0.0;
         for (int i = i0; i <= i1; i++)
            r2 = std::max(r2, (pts[i] - pre.gmid[g]).Dot(pts[i] - pre.gmid[g]));
         pre.grad[g] = std::sqrt(r2);
      }
      pre.kap.assign(n, 0.0);
      pre.dnx.assign(n, 0.0);
      pre.dny.assign(n, 0.0);
      pre.dnOk.assign(n, 0);
      for (int j = 0; j < n; j++)
      {
         pre.kap[j] = TubeKappa(pts, n, j);
         if (j >= 1 && j <= n - 2 && pre.kap[j] > 1e-9)
         {
            const V3 t0 = pts[j] - pts[j - 1], t1 = pts[j + 1] - pts[j];
            V3 dn = t1 / t1.Length() - t0 / t0.Length();
            dn.z = 0.0;
            const double dl = dn.Length();
            if (dl > 1e-12)
            {
               pre.dnx[j] = dn.x / dl;
               pre.dny[j] = dn.y / dl;
               pre.dnOk[j] = 1;
            }
         }
      }
      pre.hint = 0;
   }

   // pts: n+1 centreline vertices (pivot-free world frame, m). Tilted rubbers work because the points are taken after the rubber transform.
   // pre: optional, built from the same points (a static centreline); the result is the same.
   // segs (shared_finder P5, needs pre): the segments to read, in index order (the ball's query); the nearest of them, the same arithmetic and tie rule (the first in index order)
   inline TubeProbe ProbeTube(const BallSI &ball, const V3 *pts, int n, double rho, const V3 &c, const TubePre *pre = nullptr, const std::vector<int> *segs = nullptr)
   {
      TubeProbe pr;
      pr.rho = rho;
      double bestD2 = INFINITY;   // squared: the nearest segment is found without a square root per segment
      V3 bestP;
      int bestI = -1;
      if (pre != nullptr && segs != nullptr)
      {
         for (const int i : *segs)
         {
            const double L2 = pre->L2[i];
            if (L2 <= 0.0)
               continue;
            const V3 dm = c - pre->mid[i];
            const double lim = std::sqrt(bestD2) * (1.0 + 1e-9) + 1e-12 + pre->rad[i];
            if (dm.Dot(dm) > lim * lim)
               continue;
            const V3 &t = pre->t[i];
            const double s = std::min(std::max((c - pts[i]).Dot(t) / L2, 0.0), 1.0);
            const V3 p = pts[i] + t * s;
            const V3 dv = c - p;
            const double d2 = dv.Dot(dv);
            if (d2 < bestD2)
            {
               bestD2 = d2;
               bestP = p;
               bestI = i;
            }
         }
      }
      else if (pre != nullptr && n >= 2)
      {
         // upper bound on the nearest distance from last time's nearest segment; a segment whose bounding sphere is farther cannot be the nearest
         double ubD = INFINITY;
         const int h = std::min(pre->hint, n - 2);
         if (pre->L2[h] > 0.0)
         {
            const double s = std::min(std::max((c - pts[h]).Dot(pre->t[h]) / pre->L2[h], 0.0), 1.0);
            const V3 dv = c - (pts[h] + pre->t[h] * s);
            ubD = std::sqrt(dv.Dot(dv)) * (1.0 + 1e-9) + 1e-12;
         }
         for (int i = 0; i + 1 < n; i++)
         {
            if (i % TubePre::kGroup == 0)
            {
               const int g = i / TubePre::kGroup;
               const V3 dg = c - pre->gmid[g];
               const double glim = std::min(ubD, std::sqrt(bestD2) * (1.0 + 1e-9) + 1e-12) + pre->grad[g] * (1.0 + 1e-9);
               if (dg.Dot(dg) > glim * glim)
               {
                  i += TubePre::kGroup - 1;   // the whole group is farther than the best so far
                  continue;
               }
            }
            const double L2 = pre->L2[i];
            if (L2 <= 0.0)
               continue;
            const V3 dm = c - pre->mid[i];
            const double lim = std::min(ubD, std::sqrt(bestD2) * (1.0 + 1e-9) + 1e-12) + pre->rad[i];
            if (dm.Dot(dm) > lim * lim)
               continue;
            const V3 &t = pre->t[i];
            const double s = std::min(std::max((c - pts[i]).Dot(t) / L2, 0.0), 1.0);
            const V3 p = pts[i] + t * s;
            const V3 dv = c - p;
            const double d2 = dv.Dot(dv);
            if (d2 < bestD2)
            {
               bestD2 = d2;
               bestP = p;
               bestI = i;
            }
         }
         if (bestI >= 0)
            pre->hint = bestI;
      }
      else
      for (int i = 0; i + 1 < n; i++)
      {
         const V3 t = pts[i + 1] - pts[i];
         const double L2 = t.Dot(t);
         if (L2 <= 0.0)
            continue;
         const double s = std::min(std::max((c - pts[i]).Dot(t) / L2, 0.0), 1.0);
         const V3 p = pts[i] + t * s;
         const V3 dv = c - p;
         const double d2 = dv.Dot(dv);
         if (d2 < bestD2)
         {
            bestD2 = d2;
            bestP = p;
            bestI = i;
         }
      }
      const double bestD = std::sqrt(bestD2);
      if (bestI < 0 || bestD <= 1e-12)
         return pr;
      pr.point = bestP;
      pr.seg = bestI;
      pr.dist = bestD;
      pr.normal = (c - bestP) / bestD;
      pr.delta = ball.R + rho - bestD;
      pr.overlap = pr.delta > 0.0;

      // turning curvature around the segment (mean of its two end vertices) and where the normal sits relative to the centre of curvature
      auto kap = [&](int j) { return pre != nullptr ? pre->kap[j] : TubeKappa(pts, n, j); };
      const double k = 0.5 * (kap(bestI) + kap(bestI + 1));
      double kLong = 0.0;
      if (k > 1e-9)
      {
         const int j = std::min(std::max(bestI, 1), n - 2);
         double dnx, dny;
         bool ok;
         if (pre != nullptr)
         {
            dnx = pre->dnx[j];
            dny = pre->dny[j];
            ok = pre->dnOk[j] != 0;
         }
         else
         {
            const V3 t0 = pts[j] - pts[j - 1], t1 = pts[j + 1] - pts[j];
            V3 dn = t1 / t1.Length() - t0 / t0.Length();
            dn.z = 0.0;
            const double dl = dn.Length();
            ok = dl > 1e-12;
            dnx = ok ? dn.x / dl : 0.0;
            dny = ok ? dn.y / dl : 0.0;
         }
         if (ok)   // (the 3D cosine between the unit normal and the horizontal unit dn: Meusnier, TubeAlongCurvature)
            kLong = TubeAlongCurvature(k, rho, -(pr.normal.x * dnx + pr.normal.y * dny));
      }
      const double R1 = 1.0 / (1.0 / ball.R + 1.0 / rho);
      // concave bends tighter than the ball would give a zero or negative radius; keep the along-tube radius within 20 ball radii
      const double R2 = 1.0 / std::max(1.0 / ball.R + kLong, 0.05 / ball.R);
      pr.reff = std::sqrt(R1 * R2);
      return pr;
   }


   // ---- Rubber faces: walls and primitives flagged as rubber. A triangle soup (world frame, metres); the ball meets a face, an edge or a corner. ----

   struct SurfaceTri
   {
      V3 a, b, c;            // vertices
      V3 n;                  // unit normal of the face (either orientation: the ball side is taken from where the ball is)
      V3 lo, hi;             // bounding box
      bool area;             // false: zero area (three points on a line), no face of its own
   };

   inline SurfaceTri MakeSurfaceTri(const V3 &a, const V3 &b, const V3 &c)
   {
      SurfaceTri t;
      t.a = a;
      t.b = b;
      t.c = c;
      const V3 cr = (b - a).Cross(c - a);
      const double l = cr.Length();
      t.area = l > 0.0;
      t.n = t.area ? cr / l : V3(0.0, 0.0, 1.0);
      t.lo = V3(std::min({ a.x, b.x, c.x }), std::min({ a.y, b.y, c.y }), std::min({ a.z, b.z, c.z }));
      t.hi = V3(std::max({ a.x, b.x, c.x }), std::max({ a.y, b.y, c.y }), std::max({ a.z, b.z, c.z }));
      return t;
   }

   // Closest point of a triangle to p (Ericson, Real-Time Collision Detection 5.1.5). kind: 0 face, 1 edge, 2 vertex.
   inline V3 ClosestOnTriangle(const SurfaceTri &t, const V3 &p, int &kind)
   {
      const V3 ab = t.b - t.a, ac = t.c - t.a, ap = p - t.a;
      const double d1 = ab.Dot(ap), d2 = ac.Dot(ap);
      kind = 2;
      if (d1 <= 0.0 && d2 <= 0.0)
         return t.a;
      const V3 bp = p - t.b;
      const double d3 = ab.Dot(bp), d4 = ac.Dot(bp);
      if (d3 >= 0.0 && d4 <= d3)
         return t.b;
      const double vc = d1 * d4 - d3 * d2;
      if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0)
      {
         kind = 1;
         return t.a + ab * (d1 / (d1 - d3));
      }
      const V3 cp = p - t.c;
      const double d5 = ab.Dot(cp), d6 = ac.Dot(cp);
      if (d6 >= 0.0 && d5 <= d6)
         return t.c;
      const double vb = d5 * d2 - d1 * d6;
      if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0)
      {
         kind = 1;
         return t.a + ac * (d2 / (d2 - d6));
      }
      const double va = d3 * d6 - d5 * d4;
      if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0)
      {
         kind = 1;
         return t.b + (t.c - t.b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
      }
      kind = 0;
      const double denom = 1.0 / (va + vb + vc);
      return t.a + ab * (vb * denom) + ac * (vc * denom);
   }

   // ---- The path kit (the path test; runs/2026-11-13-finder-exactpath/design.md section 2): exact squared distances from a ball centre's straight move in a step,
   // the segment s + u d (u in [0, 1]; the solver's own model of the move), to a straight piece. One place, shared by every shape that has straight pieces.
   // to a point (a ball pair: the relative move against the other centre)
   inline double PathPointD2(const V3 &s, const V3 &d, const V3 &p)
   {
      const double dd = d.Dot(d);
      const double u = dd > 0.0 ? std::min(std::max((p - s).Dot(d) / dd, 0.0), 1.0) : 0.0;
      const V3 q = s + d * u - p;
      return q.Dot(q);
   }
   // to a segment p2 + w d2 (an edge, a tube's centreline segment): closest points of two segments (Ericson, Real-Time Collision Detection 5.1.9)
   inline double PathSegD2(const V3 &p1, const V3 &d1, const V3 &p2, const V3 &d2)
   {
      const V3 r = p1 - p2;
      const double a = d1.Dot(d1), e = d2.Dot(d2), f = d2.Dot(r);
      double s = 0.0, t = 0.0;
      if (a <= 0.0 && e <= 0.0)
         return r.Dot(r);
      if (a <= 0.0)
         t = std::min(std::max(f / e, 0.0), 1.0);
      else
      {
         const double c = d1.Dot(r);
         if (e <= 0.0)
            s = std::min(std::max(-c / a, 0.0), 1.0);
         else
         {
            const double b = d1.Dot(d2), den = a * e - b * b;
            s = den > 0.0 ? std::min(std::max((b * f - c * e) / den, 0.0), 1.0) : 0.0;   // (parallel: any s; 0, then t is clamped below)
            t = (b * s + f) / e;
            if (t < 0.0)
            {
               t = 0.0;
               s = std::min(std::max(-c / a, 0.0), 1.0);
            }
            else if (t > 1.0)
            {
               t = 1.0;
               s = std::min(std::max((b - c) / a, 0.0), 1.0);
            }
         }
      }
      const V3 q = p1 + d1 * s - (p2 + d2 * t);
      return q.Dot(q);
   }
   // to a triangle (a mesh face with its edges and corners, as ProbeTriangles measures it): the segment and the triangle are convex, so apart from a crossing the nearest
   // pair has the segment's end or a triangle edge in it: both ends (ClosestOnTriangle, the probe's own function), the three edges, and the point where the segment crosses the face's plane
   inline double PathTriD2(const V3 &s, const V3 &d, const SurfaceTri &t)
   {
      int kind = 0;
      const V3 e = s + d;
      V3 q = s - ClosestOnTriangle(t, s, kind);
      double best = q.Dot(q);
      q = e - ClosestOnTriangle(t, e, kind);
      best = std::min(best, q.Dot(q));
      best = std::min(best, PathSegD2(s, d, t.a, t.b - t.a));
      best = std::min(best, PathSegD2(s, d, t.b, t.c - t.b));
      best = std::min(best, PathSegD2(s, d, t.c, t.a - t.c));
      if (t.area)
      {
         const double ds = (s - t.a).Dot(t.n), de = (e - t.a).Dot(t.n);
         if (ds != de && ((ds <= 0.0 && de >= 0.0) || (ds >= 0.0 && de <= 0.0)))
         {
            const V3 x = s + d * (ds / (ds - de));
            q = x - ClosestOnTriangle(t, x, kind);
            best = std::min(best, q.Dot(q));
         }
      }
      return best;
   }
   // within reach: the piece's depth (reach - distance, the probe's form) is above 0 somewhere on the path. The band 1e-9 x reach only widens it (a rounding guard against the
   // probes' own arithmetic at the ends: a re-run more, never one less)
   inline bool PathWithin(const double d2, const double reach) { return reach - std::sqrt(d2) > -1e-9 * reach; }
   // a box against the path's box grown by reach (lo, hi of the path's ends)
   inline bool PathBoxApart(const V3 &lo, const V3 &hi, const V3 &plo, const V3 &phi, const double reach)
   {
      return lo.x > phi.x + reach || hi.x < plo.x - reach || lo.y > phi.y + reach || hi.y < plo.y - reach || lo.z > phi.z + reach || hi.z < plo.z - reach;
   }
   // counters of the path test (VPX_CHECK_PROFILE=1 only; diagnostics, logged with the finder's once-a-second totals): skipped contacts tested by the path, by the two probes (a curved or moving
   // shape); cleared at the object box (a), at every piece box (b), by the exact distance (c); exact kit tests; reached; FarStillFar calls with a skipped contact, their time (ns) and worst
   // Build 2, per kind of curved shape (0 post, 1 bumper body, 2 disc): tested, reached, reached only inside the cover's sagitta band (the cover's distance
   // within reach + sagitta but not within reach: an upper bound on the re-runs the cover adds, the true curve not measured);
   // pieces passed over by their box (boxSkip) against the kit tests above (kit)
   struct PathStats
   {
      uint64_t tested = 0, twoPoint = 0, clearA = 0, clearB = 0, clearC = 0, kit = 0, reached = 0, reachedTwo = 0;
      uint64_t calls = 0, ns = 0, nsWorst = 0;
      uint64_t kTested[3] = {}, kReached[3] = {}, kBand[3] = {}, boxSkip = 0;
   };
   inline PathStats pathStats;
   // The covers' self-check (VPX_FINDER_CHECK=1; diagnostics only, no bit changes; groupstep.h PathSelfCheck): per kind as PathStats, the checks made and the disagreements, and the first
   // disagreement's numbers for the log's WARN (logged with "Path test totals")
   inline bool PathCheckOn()
   {
      static const bool on = [] { const char *e = std::getenv("VPX_FINDER_CHECK"); return e != nullptr && e[0] == '1'; }();
      return on;
   }
   struct PathCheck
   {
      uint64_t n[3] = {}, bad[3] = {};
      bool warned[3] = {}, logged[3] = {};
      std::string first[3];
   };
   inline PathCheck pathCheck;

   // ---- Covers of curved pieces (the path test, build 2; design.md sections 2 and 2b) ----
   // A curved centre line or surface is replaced, for the path test only, by straight chords or flat facets inscribed in it, built once with the shape. Each lies within its sagitta s of the true
   // curve and the curve within s of it (a two-way bound), so the path's distance to the curve >= its distance to the cover - s: a cover farther than reach + s clears the piece exactly.
   // kPathSagittaM: the largest sagitta of a cover (m). A COST setting, not physics: fewer chords mean fewer kit tests and more re-runs for a path that passes inside the band (a re-run only
   // puts the contact in the solve; it adds no force unless the ball touches). 20 um: about 32 chords on a 4 mm ring (design.md 2b, paper/chords.txt).
   constexpr double kPathSagittaM = 20e-6;
   // the chords of a circle of radius r that keep the sagitta r (1 - cos(pi / N)) at or under kPathSagittaM (at least 8)
   inline int PathChords(const double r)
   {
      if (r <= kPathSagittaM)
         return 8;
      return std::max(8, (int)std::ceil(3.14159265358979323846 / std::acos(1.0 - kPathSagittaM / r)));
   }
   // A profile in (rho, z) about the vertical axis through o, revolved (a post ring: one vertex, its circle; a bumper body or a disc: a polyline, each segment a band of flat facets, a
   // frustum or a flat ring). Each vertex has a sweep radius rr (the surface lies rr from the revolved line; a post's tube, a bumper sheet's half thickness). Reach of a segment: R + its larger rr.
   struct PathRevolve
   {
      struct Seg
      {
         int first = 0, count = 0;   // its pieces: chords (pts[first + k] to pts[first + k + 1]) for a ring, else facets (tris[first + k])
         bool ring = false;
         double rr = 0.0, sag = 0.0;   // the larger sweep radius, the sagitta at the larger radius
         V3 lo, hi;                    // the pieces' box
      };
      std::vector<Seg> seg;
      std::vector<V3> pts;
      std::vector<SurfaceTri> tris;
      double MaxSag() const
      {
         double s = 0.0;
         for (const Seg &g : seg)
            s = std::max(s, g.sag);
         return s;
      }
      void Build(const V3 &o, const double *r, const double *z, const double *rr, const int n)
      {
         seg.clear();
         pts.clear();
         tris.clear();
         const auto at = [&](const double rv, const double zv, const double ph) { return V3(o.x + rv * std::cos(ph), o.y + rv * std::sin(ph), o.z + zv); };
         const auto boxOf = [](Seg &g, const V3 &p) {
            g.lo = V3(std::min(g.lo.x, p.x), std::min(g.lo.y, p.y), std::min(g.lo.z, p.z));
            g.hi = V3(std::max(g.hi.x, p.x), std::max(g.hi.y, p.y), std::max(g.hi.z, p.z));
         };
         const double twoPi = 2.0 * 3.14159265358979323846;
         if (n == 1)   // a ring: N chords of the circle
         {
            Seg g;
            g.ring = true;
            g.rr = rr[0];
            const int N = PathChords(r[0]);
            g.sag = r[0] * (1.0 - std::cos(0.5 * twoPi / N));
            g.first = 0;
            g.count = N;
            g.lo = g.hi = at(r[0], z[0], 0.0);
            for (int k = 0; k <= N; k++)
            {
               pts.push_back(at(r[0], z[0], twoPi * (k % N) / N));
               boxOf(g, pts.back());
            }
            seg.push_back(g);
            return;
         }
         for (int i = 0; i + 1 < n; i++)   // a band of N facets per segment, each a flat trapezoid (two parallel chords at the two ends' heights) as two triangles
         {
            Seg g;
            const double rMax = std::max(r[i], r[i + 1]);
            const int N = PathChords(rMax);
            g.rr = std::max(rr[i], rr[i + 1]);
            g.sag = rMax * (1.0 - std::cos(0.5 * twoPi / N));
            g.first = (int)tris.size();
            g.lo = g.hi = at(r[i], z[i], 0.0);
            for (int k = 0; k < N; k++)
            {
               const double p0 = twoPi * k / N, p1 = twoPi * ((k + 1) % N) / N;
               const V3 a0 = at(r[i], z[i], p0), a1 = at(r[i], z[i], p1), b0 = at(r[i + 1], z[i + 1], p0), b1 = at(r[i + 1], z[i + 1], p1);
               if (r[i] > 0.0)   // (an end on the axis: its chord is a point, one triangle)
                  tris.push_back(MakeSurfaceTri(a0, a1, b1));
               if (r[i + 1] > 0.0)
                  tris.push_back(MakeSurfaceTri(a0, b1, b0));
               for (const V3 &p : { a0, a1, b0, b1 })
                  boxOf(g, p);
            }
            g.count = (int)tris.size() - g.first;
            seg.push_back(g);
         }
      }
      // 1 = a piece of the cover comes within its reach + sagitta of the path s -> s + d (a re-run), 0 = none (exact: the true surface is clear). band: reached only inside the sagitta band.
      int Reach(const V3 &s, const V3 &d, const double R, const bool prof, bool &band) const
      {
         PathStats &ps = pathStats;
         band = false;
         const V3 e = s + d;
         const V3 plo(std::min(s.x, e.x), std::min(s.y, e.y), std::min(s.z, e.z)), phi(std::max(s.x, e.x), std::max(s.y, e.y), std::max(s.z, e.z));
         for (const Seg &g : seg)
         {
            const double reach = R + g.rr, lim = reach + g.sag;
            if (PathBoxApart(g.lo, g.hi, plo, phi, lim))
            {
               if (prof)
                  ps.boxSkip += (uint64_t)g.count;
               continue;
            }
            for (int k = 0; k < g.count; k++)
            {
               double d2;
               if (g.ring)
               {
                  const V3 &a = pts[g.first + k], &b = pts[g.first + k + 1];
                  if (PathBoxApart(V3(std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)), V3(std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)), plo, phi, lim))
                  {
                     if (prof)
                        ps.boxSkip++;
                     continue;
                  }
                  d2 = PathSegD2(s, d, a, b - a);
               }
               else
               {
                  const SurfaceTri &t = tris[g.first + k];
                  if (PathBoxApart(t.lo, t.hi, plo, phi, lim))
                  {
                     if (prof)
                        ps.boxSkip++;
                     continue;
                  }
                  d2 = PathTriD2(s, d, t);
               }
               if (prof)
                  ps.kit++;
               if (PathWithin(d2, reach))
               {
                  band = false;
                  return 1;
               }
               if (PathWithin(d2, lim))
               {
                  band = true;
                  if (!prof)
                     return 1;   // (profile only: look on for a piece within reach itself, so the band count is not inflated; the answer is 1 either way)
               }
            }
         }
         return band ? 1 : 0;
      }
   };

   // Which triangles can touch a ball of radius R centred within `reach` of c (indices into tris)
   inline void SurfaceCandidates(const std::vector<SurfaceTri> &tris, const V3 &c, double reach, std::vector<int> &out)
   {
      out.clear();
      for (size_t i = 0; i < tris.size(); i++)
      {
         const SurfaceTri &t = tris[i];
         if (c.x + reach < t.lo.x || c.x - reach > t.hi.x || c.y + reach < t.lo.y || c.y - reach > t.hi.y || c.z + reach < t.lo.z || c.z - reach > t.hi.z)
            continue;
         out.push_back((int)i);
      }
   }

   // The nearest point on the faces in `cand`. A contact on a face is flat (effective radius R). On an edge or a corner, where the direction to the ball is
   // more than ~5 deg off the face normal, the rubber counts as rounded to edgeRho (the effective radius falls toward that of a ball on a tube of radius
   // edgeRho, fully at 15 deg), so a knife edge has a contact patch. The depth is measured from the sharp geometry. The result has rho = 0.

   // One candidate face as the probe measured it: its nearest point to the ball centre, the kind of that point, the squared distance.
   struct FaceHit
   {
      int i;
      int kind;
      V3 p;
      double d2;
   };

   // shared_finder P3a (to-do 1.34; runs/2026-11-11-finder/design.md section 4, R6): one measurement per face per ball position. One table per ball and static mesh object, keyed by the
   // ball centre (exact bits) and the ball's query version (a re-query or a rebind starts a new table). A slot per position in the object's query list holds the face's closest point,
   // its kind and the squared distance, filled on first request, so no face loop measures a face it did not measure before. check: every read of a filled slot also measures fresh and
   // counts any bit difference (diagnostics only, VPX_FINDER_CHECK=1).
   struct FaceTable
   {
      struct Slot
      {
         V3 p;
         double d2;
         int kind;
         uint32_t gen;
      };
      std::vector<Slot> s;
      uint32_t gen = 0;   // the table's generation: a slot is filled when its gen equals it
      uint64_t ver = ~0ull;
      double cx = 0.0, cy = 0.0, cz = 0.0;
      bool check = false;
      uint64_t fills = 0, reads = 0, mism = 0;   // faces measured, table reads, check-mode mismatches (summed by the owner)
      int lastMismJ = -1;
      uint64_t cyc = ~0ull;   // the counters: the cycle of the last contact check and the checks in it (contactsurfacehost.cpp TabCheck)
      uint32_t nCyc = 0;
      bool count = false;    // P3a's per-read counters (fills, reads): check or profile mode only
      int tag = -1;          // the counters: 1 = a rubber corner timed apart (design.md section 7), 0 = not, -1 = not yet known
      // shared_finder P3b (design.md section 4; list pass runs/2026-11-12-listpass/brief.md): the faces within R, found once per table (ball position) by one pass over the query list.
      // inJ / inI: the faces within R of c, in load order (query-list positions, face indices); useNear: the loops read them (false: the whole query list, check mode's comparison).
      uint32_t nearGen = 0;
      bool useNear = false;
      std::vector<int> inJ, inI;
      // the query list's index for the edge slots (EdgeSlot), rebuilt once per query version: idx by face id gives the face's list position (stamped, never cleared)
      struct Idx
      {
         uint32_t stamp;
         int j;
      };
      std::vector<Idx> idx;
      uint32_t idxStamp = 0;
      bool idxOk = false;
      // P3c: the faces' edge measurements (BarsTriangles), slot 3 j + e for edge e of the face at list position j, filled on first request at this ball position. A shared edge has one slot,
      // its lower face id's (when that face is in the query list): both faces measure it from its lower welded-vertex end, and welded vertices are the same floats, so the bits are the same.
      // check: every read of a filled slot also measures fresh and counts any bit difference (emism).
      struct ESlot
      {
         V3 n;          // unit direction from the edge's nearest point to the ball centre (0 when the centre lies on the edge)
         double dist;   // the centre's distance to the edge
         uint32_t gen;
      };
      std::vector<ESlot> es;
      uint64_t efills = 0, ereads = 0, emism = 0;   // edges measured, edge reads (every request), check-mode mismatches (counted in check or profile mode)
      uint64_t cbMism = 0;   // cut B check mode: calls the rule would skip whose full law ended with more than one peak (summed by the owner)
      int ListPos(const int i) const   // a face's query-list position from the index (-1: no index for this query list, or not in it)
      {
         return idxOk && i >= 0 && i < (int)idx.size() && idx[i].stamp == idxStamp ? idx[i].j : -1;
      }
      ESlot *EdgeSlot(const int t, const int e, const std::vector<std::array<int, 3>> &nb)   // null: no slot (measure directly)
      {
         const int j = ListPos(t);
         if (j < 0 || 3 * (size_t)j + 2 >= es.size())
            return nullptr;
         const int o = nb[t][e];
         if (o >= 0 && o < t)   // shared with a lower face: its slot
         {
            const int jo = ListPos(o);
            if (jo >= 0)
               for (int f = 0; f < 3; f++)
                  if (nb[o][f] == t)
                     return &es[3 * (size_t)jo + f];
         }
         return &es[3 * (size_t)j + e];
      }
      void *objStats = nullptr;   // P3b2 counters (check or profile mode): the owner's per-object entry, looked up once
      uint64_t nearMiss = 0, nearBox = 0, nearVisit = 0;   // check mode: faces within R the pass did not hand over; box tests and faces past the box (measured through the table) (counted with fills)
      int lastMissJ = -1;
      static double BoxD2(const SurfaceTri &t, const V3 &c)   // squared distance from c to the face's box: a lower bound of its distance
      {
         const double dx = std::max(std::max(t.lo.x - c.x, c.x - t.hi.x), 0.0), dy = std::max(std::max(t.lo.y - c.y, c.y - t.hi.y), 0.0), dz = std::max(std::max(t.lo.z - c.z, c.z - t.hi.z), 0.0);
         return dx * dx + dy * dy + dz * dz;
      }
      static constexpr double kBoxSlack = 1e-9;   // relative: the box bound and a measured d2 are each rounded, so a face is dropped only when clearly farther (a rounding guard, never a cutoff)
      Slot &Get(const int j, const SurfaceTri &t, const V3 &c)   // the slot, measured on first request
      {
         Slot &x = s[j];
         if (x.gen != gen)
         {
            x.p = ClosestOnTriangle(t, c, x.kind);
            const V3 dv = c - x.p;
            x.d2 = dv.Dot(dv);
            x.gen = gen;
            if (count)
               fills++;
         }
         return x;
      }
      // the faces within R: one pass over the query list in list order (load order); a face is dropped when its box is farther than R (an exact lower bound of its distance), else
      // measured through the table. list: the object's query list (face indices, ascending). nb: only for the edge slots' index (built when the faces are linked).
      void NearPass(const std::vector<SurfaceTri> &tris, const std::vector<std::array<int, 3>> &nb, const std::vector<int> &list, const V3 &c, const double R2)
      {
         if (nearGen == gen)
            return;
         nearGen = gen;
         inJ.clear();
         if (!idxOk && nb.size() == tris.size())   // a new query list: index it (once per query version)
         {
            idxOk = true;
            if (++idxStamp == 0)
            {
               for (Idx &x : idx)
                  x.stamp = 0;
               idxStamp = 1;
            }
            if (idx.size() < tris.size())
               idx.resize(tris.size(), Idx { 0, -1 });
            for (size_t j = 0; j < list.size(); j++)
               idx[list[j]] = Idx { idxStamp, (int)j };
         }
         const double boxR2 = R2 * (1.0 + kBoxSlack);
         for (size_t j = 0; j < list.size(); j++)
         {
            const int i = list[j];
            if (count)
               nearBox++;
            if (BoxD2(tris[i], c) > boxR2)
               continue;
            if (count)
               nearVisit++;
            if (Get((int)j, tris[i], c).d2 < R2)
               inJ.push_back((int)j);
         }
         inI.resize(inJ.size());
         for (size_t k = 0; k < inJ.size(); k++)
            inI[k] = list[inJ[k]];
         if (check)   // every face of the list measured fresh: one within R that the pass did not hand over is a miss
            for (size_t j = 0; j < list.size(); j++)
            {
               int k = 0;
               const V3 dv = c - ClosestOnTriangle(tris[list[j]], c, k);
               if (dv.Dot(dv) < R2 && !std::binary_search(inJ.begin(), inJ.end(), (int)j))
               {
                  nearMiss++;
                  lastMissJ = (int)j;
               }
            }
      }
      void Begin(const V3 &c, const uint64_t v, const size_t n)
      {
         if (gen == 0 || v != ver || std::memcmp(&c.x, &cx, sizeof(double)) != 0 || std::memcmp(&c.y, &cy, sizeof(double)) != 0 || std::memcmp(&c.z, &cz, sizeof(double)) != 0)
         {
            if (++gen == 0)   // wrapped: every slot empty again
            {
               for (Slot &x : s)
                  x.gen = 0;
               for (ESlot &x : es)
                  x.gen = 0;
               gen = 1;
            }
            if (v != ver)
               idxOk = false;   // P3b2: a new query list
            ver = v;
            cx = c.x;
            cy = c.y;
            cz = c.z;
         }
         if (s.size() < n)
            s.resize(n, Slot { V3(), 0.0, 0, 0 });
         if (es.size() < 3 * n)
            es.resize(3 * n, ESlot { V3(), 0.0, 0 });
      }
      const Slot &At(const int j, const SurfaceTri &t, const V3 &c)
      {
         Slot &x = s[j];
         if (count)
            reads++;
         if (x.gen != gen)
            Get(j, t, c);
         else if (check)
         {
            int k = 0;
            const V3 p = ClosestOnTriangle(t, c, k);
            const V3 dv = c - p;
            const double d2 = dv.Dot(dv);
            if (std::memcmp(&p.x, &x.p.x, sizeof(double)) != 0 || std::memcmp(&p.y, &x.p.y, sizeof(double)) != 0 || std::memcmp(&p.z, &x.p.z, sizeof(double)) != 0 || k != x.kind
                || std::memcmp(&d2, &x.d2, sizeof(double)) != 0)
            {
               mism++;
               lastMismJ = j;
            }
         }
         return x;
      }
   };
   // What a face loop reads: the table (null: measure as before) and the query-list positions of the loop's faces (null: the loop's own index, the loop runs over the query list itself)
   struct FaceRead
   {
      FaceTable *t = nullptr;
      const int *pos = nullptr;
      bool prune = false;   // P3b: the probe with no face within R: the nearest of the whole list, a face skipped when its box is strictly farther than the best so far (exact lower bound)
      mutable FaceTable::Slot tmp {};
      const FaceTable::Slot &At(const size_t j, const SurfaceTri &tri, const V3 &c) const
      {
         if (t == nullptr)   // no table: measured directly
         {
            tmp.p = ClosestOnTriangle(tri, c, tmp.kind);
            const V3 dv = c - tmp.p;
            tmp.d2 = dv.Dot(dv);
            return tmp;
         }
         return t->At(pos != nullptr ? pos[j] : (int)j, tri, c);
      }
   };

   // halfThick > 0: the faces are the mid-surface of a sheet of thickness 2 halfThick (a gate plate): the surface is everything within halfThick of the faces
   // (flat on both sides, edges rounded to radius halfThick), so the depth is R + halfThick - distance. Pass edgeRho = halfThick for such a sheet.
   // hits (optional): every candidate's measurement, in candidate order, for a caller that needs the other faces too (BarsTriangles), so each face is measured once.
   inline TubeProbe ProbeTriangles(const BallSI &ball, const std::vector<SurfaceTri> &tris, const std::vector<int> &cand, double edgeRho, const V3 &c,
                                   double halfThick = 0.0, std::vector<FaceHit> *hits = nullptr, const FaceRead *fr = nullptr)
   {
      TubeProbe pr;
      double bestD2 = INFINITY;
      V3 bestP;
      int bestI = -1, bestKind = 0;
      { const ContactProf::LoopTicks profLoop(cand.size());   // P3a profile (diagnostics only)
      for (size_t j = 0; j < cand.size(); j++)
      {
         const int i = cand[j];
         if (fr != nullptr && fr->prune && bestI >= 0 && FaceTable::BoxD2(tris[i], c) > (bestD2 + 1e-18) * (1.0 + FaceTable::kBoxSlack))
            continue;   // P3b: cannot be nearer than the best so far nor tie with it (exact lower bound; the 1e-18 tie band kept)
         int kind = 0;
         V3 p;
         const FaceTable::Slot *sl = nullptr;
         if (fr != nullptr)   // shared_finder P3a: the table's measurement
         {
            sl = &fr->At(j, tris[i], c);
            p = sl->p;
            kind = sl->kind;
         }
         else
            p = ClosestOnTriangle(tris[i], c, kind);
         const V3 dv = c - p;
         const double d2 = sl != nullptr ? sl->d2 : dv.Dot(dv);
         if (hits != nullptr)
            hits->push_back({ i, kind, p, d2 });
         // on a tie prefer the face over an edge or a corner (the diagonal of a flat face is an "edge" of both its triangles)
         if (d2 < bestD2 - 1e-18 || (d2 < bestD2 + 1e-18 && kind < bestKind))
         {
            bestD2 = d2;
            bestP = p;
            bestI = i;
            bestKind = kind;
         }
      }
      }
      if (bestI < 0)
         return pr;
      const double d = std::sqrt(bestD2);
      pr.point = bestP;
      pr.seg = bestI;
      pr.dist = d;
      pr.delta = ball.R + halfThick - d;
      pr.overlap = pr.delta > 0.0;
      const SurfaceTri &t = tris[bestI];
      V3 nf = t.n;
      if ((c - bestP).Dot(nf) < 0.0)
         nf = nf * -1.0;
      if (bestKind == 0 || d <= 1e-12)
         pr.normal = nf;
      else
         pr.normal = (c - bestP) / d;
      double edgeW = 0.0;   // 0 flat .. 1 fully rounded
      if (bestKind != 0 && d > 1e-12)
      {
         const double ang = std::acos(std::min(1.0, std::max(-1.0, pr.normal.Dot(nf))));
         edgeW = std::min(1.0, std::max(0.0, (ang - 5.0 * M_PI / 180.0) / (10.0 * M_PI / 180.0)));
      }
      const double R1 = 1.0 / ((1.0 - edgeW) / ball.R + edgeW * (1.0 / ball.R + 1.0 / edgeRho));
      pr.reff = std::sqrt(R1 * ball.R);
      return pr;
   }

   // ---- Every part of one surface that presses the ball is its own Hertz bar (to-do 1.33, piece 2) ----
   // The depth over the surface, d(x) = R + rho - dist(c, x), has a peak on each part pressing the ball. Two peaks joined over the surface by a path that stays pressed are one
   // contact up to the lowest point of the best such path (the hump, a shared edge or a joint): the stored energy is the level form E = sum over peaks of V(d) - V(pass), pass the
   // hump where the peak joins a deeper one (0 if it never does), V the Hertz potential ~ d^2.5. For Hertz it is one depth with the same energy, the generalised fold sum
   // s25 = sum (d^2.5 - pass^2.5), g = sum (d^1.5 n - pass^1.5 n'), delta = s25^0.4, n = g / |g|, grad = |g| / s25^0.6 (FoldSum::Finish), n' the hump's normal.
   // The peaks and humps come from a union-find over the pieces taken deepest first (a merge tree): a piece with no pressed neighbour starts a peak; a piece that touches two
   // groups joins them at its own depth, the shallower group's peak passing there. A piece that joins a deeper group passes at its own depth: d = pass, it adds exactly nothing.
   struct BarNode
   {
      double d;      // depth, m
      V3 n;          // the depth's gradient direction at the piece (surface -> ball centre)
      int order;     // on equal depths: pieces (0) before the humps that join them (1)
      double r = 0.0;   // peak_slope: the distance from the ball's centre to the piece's nearest point, about which n turns as the ball moves (0: a face's inside, n fixed); piece 5a:
                        // signed, < 0 inside a concave surface (a groove's cylinder: -rho, the turn about its axis on the ball's side: Hessian +(I - n n^T - t t^T) / rho)
      V3 t;             // patch_friction (C4): a line piece's unit axis (tube segment, mesh edge inside its ends): n turns by (I - n n^T - t t^T) / r; 0 a joint or vertex
      double k2 = 0.0;  // static_curves (surface bundle A): the distance's curvature along t, k2' = k2 / (1 + f k2) (k2 the touched surface's principal curvature along t, + convex
                        // toward the ball; f the distance): the distance's Hessian (I - n n^T - t t^T) / r [r != 0] + k2' t t^T. 0: none (every producer before static_curves)
      int own = -1;     // ring contact (StaticSurfaceDesign 8 R4): >= 0 a node that is a summed contact with its own depth gradient length and Hessian (OwnTerms()[own]); r, t, k2 unused
   };
   // ring contact (StaticSurfaceDesign 8 R4): a node whose depth D is a sum's (0.4 kH D^2.5 = V, the line law summed over its span's Gauss nodes): g = |grad D| (below 1: the
   // span's normals spread), m the sum's M = Hess(D^2.5) / 2.5 on the ball's centre: brief_ringgrad, the exact second derivative of the stored energy (symmetric): m[3 i + j] =
   // d G_i / d c_j (G = grad(D^2.5) / 2.5; PeakHessian's form). Written by the read beside its nodes (coresurfaces.h FeatureRead), read by MergeBars; thread-local, capacity reused
   struct OwnTerm
   {
      double g = 1.0;
      double m[9] = {};
      double reff = 0.0;   // brief_ringgrad 1: the span's fade radius (today's edge blend at its deepest node): the read's reff when it is the top, held per touch with the hit's
   };
   inline std::vector<OwnTerm> &OwnTerms()
   {
      thread_local std::vector<OwnTerm> v;
      return v;
   }
   // brief_ring2 S3: the ring nodes' grip slopes of the last patch list (TubeProbe::ktG): d ktW / dc (0 .. 2), d ktS / dc (3 .. 5) and (brief_ringpatch) the patch depth's
   // d dk / dc (6 .. 8); thread-local, capacity reused; copied into the hit's own store by GroupStep::OwnTake
   inline std::vector<std::array<double, 9>> &KtGrads()
   {
      thread_local std::vector<std::array<double, 9>> v;
      return v;
   }

   // peak_slope (runs/2026-11-22-per-peak plan 2.5a): every node that enters the level form's sum (s = +1 a peak, -1 its pass), for the elastic push's Newton slope taken per
   // peak. MergeBars writes it when it finds 2 or more peaks and empties it otherwise; thread-local, capacity reused (no allocation per step once grown).
   struct PeakTerm
   {
      double s, d, r;   // sign, depth (m), turning distance (m, 0 none)
      V3 n;
      V3 t;             // a line piece's unit axis (BarNode::t), 0 none
      double k2 = 0.0;  // static_curves: the distance's curvature along t (BarNode::k2), 0 none
      int own = -1;     // ring contact (R4): >= 0 a summed contact whose M = Hess(d^2.5) / 2.5 replaces the r, t, k2 form (PeakHessian): in the thread-local list an index into
                        // OwnTerms(), in a Hit into its HitPeaks' own store (GroupStep::OwnTake copies it there); -1 every other term
   };
   inline std::vector<PeakTerm> &PeakTerms()
   {
      thread_local std::vector<PeakTerm> v;
      return v;
   }
   // push_average: the single peak when MergeBars finds exactly one (s = 1; s = 0 none): its turning distance r and line axis t give the depth's Hessian on the ball's centre
   // (0 a face's inside, -(I - n n^T - t t^T) / r an edge or a vertex) for the averaged push's Newton slope. Thread-local, written beside PeakTerms
   inline PeakTerm &OnePeak()
   {
      thread_local PeakTerm v { 0.0, 0.0, 0.0, V3(), V3(), 0.0 };
      return v;
   }

   // patch_friction (plan 2.1, piece 2b-1): each patch's pressed pieces (permanent ids: a mesh face t, a shared edge -(1 + 3 t + e) of its lower face t; a tube segment i, a joint
   // -(j + 1)), patch p's ids id[off[p]] .. id[off[p + 1] - 1]. Written by BarsTriangles / BarsTube beside their patch list; thread-local, capacity reused.
   // Each patch also names its deepest piece's signed geometry (plan 2.5 C1: a patch not pressed at the step's middle is evaluated there from it): kind 0 a face's plane (its
   // depth d - n . (c' - c)), 1 a segment a-b (a shared edge, a tube segment), 2 a point a (a joint, a face's rim point): depth d + dist(c) - dist(c')
   // ---- surface bundle B (static_curves; runs/2026-12-08-surface-bundle/brief.md B, lead decisions D1-D3; lead B-a 12-08: only arcs of radius a >= the ball's R, where one
   // nearest point is the contact; a cone and a smaller arc, where the ball conforms to the curve along a line, keep the polygon until that law is decided): a curved static
   // feature read as its declared shape (coresurfaces.h builds them from the cuts' declared rims, meshholes.h DrawnHole::curves). The cut's top is the plane z = const, its walls
   // vertical. Per kind:
   // 0 a circle edge: centre c (its plane z = c.z), radius a, the arc from angle a0 counter-clockwise by da (>= 2 pi: whole); foot q = c + a e_rho(phi) of c's plan angle phi (in the
   //   arc; outside it the arc's end is an edge's end); sharp across (r = f), along it the surface curvature k2 = -kappa (n . N) = n_rho / a (D1), k2' = n_rho / rho_c. Its sides
   //   (nSide, up to 2): each the unit direction into that face normal to the edge as (e_rho, z) components sr, sz (the normal-cone rule: it presses where (c - q) . side <= 0 for
   //   each), and that face's normal toward the open side (nr, nz) for the blend across it. rPoly: the polygon the cut emitted there, its vertices' radius (a tangent polygon's > a):
   //   the top region's outline is decided by the true circle within it (CurveDecides)
   // 1 a hole wall: the concave vertical cylinder about c's vertical, radius a, from z0 to z1, the arc's angles; it holds c where c's angle is in the arc and z0 <= c.z <= z1: distance
   //   a - rho, normal -e_rho, the groove's form r = -rho, t = z, k2' = 0
   // 4 a rim loop (brief_ring2 L1): the closed loop *loop (RimLoop, below): lines and circle arcs, each segment's sides its own (LoopSeg); read as a ring (LoopSpansOf), its point
   //   foot the loop's nearest point (sharp, the segment's sides), the top region's outline decided by it (CurveDecides). c, a, a0, da, sr .. nz unused
   struct RimLoop;
   struct CurveShape
   {
      int kind = 0;
      V3 c;
      double a = 0.0, a0 = 0.0, da = 0.0, z0 = 0.0, z1 = 0.0, rPoly = 0.0;
      double ai = 0.0;   // kind 2 (brief_ring2 K): the cone's inner radius at z0 (a the outer at z1)
      int nSide = 0;
      double sr[2] = { 0.0, 0.0 }, sz[2] = { 0.0, 0.0 }, nr[2] = { 0.0, 0.0 }, nz[2] = { 0.0, 0.0 };
      V3 lo, hi;   // its box (the tree's), with a 0.1 mm margin
      // part G2: a circle edge's frame: its plane's unit normal u and in-plane axes e1, e2 (angles from e1 toward e2); (e_rho, z) components above are on (e_rho, u). The cuts'
      // rims: the world's (z up). A border chain's arc (an exact author shape meeting a flat region): the region's plane. regionOut: the region the arc bounds lies outside the
      // circle (+1, a cut's top) or inside it (-1). bLo > 0: CurveDecides' band in radius is [bLo, bHi] (a chain arc: from its chord, a cos(da / 2), to a); 0: up to rPoly (a cut)
      V3 u = V3(0.0, 0.0, 1.0), e1 = V3(1.0, 0.0, 0.0), e2 = V3(0.0, 1.0, 0.0);
      int regionOut = 1;
      double bLo = 0.0, bHi = 0.0;
      std::shared_ptr<const RimLoop> loop;   // kind 4 (brief_ring2 L1): its loop (built at load, shared by copies; never changed after)
   };
   // a curved feature's foot at c: q its nearest point, f = |c - q| (a wall: a - rho), n (surface -> c), the node's r, t and k2' (BarNode), the surface's principal curvatures for
   // the Hertz radius (k1s across, k2s along, + convex toward the ball; a sharp edge's across left to the caller's blend over the side normals nf[0 .. nSide)), cone: c inside its
   // normal cone (an edge: every side's test; a wall: on its open side)
   struct CurveFoot
   {
      V3 q, n, t;
      double f = 0.0, r = 0.0, k2 = 0.0, k1s = 0.0, k2s = 0.0;
      bool cone = false, sharp = false;
      int nSide = 0;
      V3 nf[2];
   };
   inline double CurveAngOff(const double phi, const double a0)   // phi - a0 in [0, 2 pi)
   {
      constexpr double k2Pi = 6.283185307179586;
      double d = std::fmod(phi - a0, k2Pi);
      return d < 0.0 ? d + k2Pi : d;
   }
   // ---- rim loop (brief_ring2 L1, L2; StaticSurfaceDesign 8 R1, R2): a cut's rim as ONE closed loop of segments in the horizontal plane z, counter-clockwise around the hole (the
   // hole on its left): straight sides (lines) and circle arcs (rounded corners, slot ends, the slot ramp's parabola as a chain of arcs). At each point: tg the direction of travel,
   // out = (tg.y, -tg.x, 0) the unit plan normal into the top, z up; each segment's sides (up to 2) as (out, z) components (as CurveShape's sr, sz, nr, nz on (e_rho, u))
   struct LoopSeg
   {
      int kind = 0;   // 0 a line from p0 along the unit t, 1 a circle arc: centre cc (z the loop's), radius r, from angle a0 by the signed sweep da (+ counter-clockwise)
      V3 p0, t, cc;
      double r = 0.0, a0 = 0.0, da = 0.0, len = 0.0, s0 = 0.0;   // len its length, s0 its start's arc length on the loop
      int nSide = 0;
      double sr[2] = { 0.0, 0.0 }, sz[2] = { 0.0, 0.0 }, nr[2] = { 0.0, 0.0 }, nz[2] = { 0.0, 0.0 };
   };
   struct RimLoop
   {
      std::vector<LoopSeg> seg;
      double z = 0.0, len = 0.0, band = 0.0;           // its plane, its length, CurveDecides' band (the cut's polygon lies within band of it)
      double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0;   // its plan box
   };
   inline V3 LoopOut(const V3 &tg) { return V3(tg.y, -tg.x, 0.0); }
   // segment g's point at u (0 .. len along it) and its direction of travel
   inline void LoopSegAt(const LoopSeg &g, const double z, const double u, V3 &q, V3 &tg)
   {
      if (g.kind == 0)
      {
         q = g.p0 + g.t * u;
         tg = g.t;
         return;
      }
      const double sg = g.da >= 0.0 ? 1.0 : -1.0, th = g.a0 + sg * u / g.r, ct = std::cos(th), st = std::sin(th);
      q = V3(g.cc.x + g.r * ct, g.cc.y + g.r * st, z);
      tg = V3(-st * sg, ct * sg, 0.0);
   }
   // the loop's point at arc length s (modulo its length): its segment's index
   inline int LoopAt(const RimLoop &L, double s, V3 &q, V3 &tg)
   {
      s = std::fmod(s, L.len);
      if (s < 0.0)
         s += L.len;
      int i = 0;
      const int n = (int)L.seg.size();
      while (i + 1 < n && s >= L.seg[(size_t)i + 1].s0)
         i++;
      const LoopSeg &g = L.seg[(size_t)i];
      LoopSegAt(g, L.z, std::min(std::max(s - g.s0, 0.0), g.len), q, tg);
      return i;
   }
   // segment g's nearest point to c over u in [u0, u1]: its u (closed form: a line's projection, an arc's angle; else the nearer end)
   inline double LoopSegNearest(const LoopSeg &g, const double z, const V3 &c, const double u0, const double u1)
   {
      if (g.kind == 0)
         return std::min(std::max((c - g.p0).Dot(g.t), u0), u1);
      const double dx = c.x - g.cc.x, dy = c.y - g.cc.y;
      if (dx * dx + dy * dy > 1e-24)
      {
         const double sg = g.da >= 0.0 ? 1.0 : -1.0, off = CurveAngOff(sg * (std::atan2(dy, dx) - g.a0), 0.0) * g.r;
         if (off >= u0 && off <= u1)
            return off;
      }
      V3 q0, q1, tg;
      LoopSegAt(g, z, u0, q0, tg);
      LoopSegAt(g, z, u1, q1, tg);
      return (c - q0).Dot(c - q0) <= (c - q1).Dot(c - q1) ? u0 : u1;
   }
   // the loop's nearest point to c: segment, u, point, direction
   inline int LoopNearest(const RimLoop &L, const V3 &c, double &u, V3 &q, V3 &tg)
   {
      int best = -1;
      double bd = INFINITY;
      for (int i = 0; i < (int)L.seg.size(); i++)
      {
         const LoopSeg &g = L.seg[(size_t)i];
         const double ui = LoopSegNearest(g, L.z, c, 0.0, g.len);
         V3 qi, ti;
         LoopSegAt(g, L.z, ui, qi, ti);
         if (const double d2 = (c - qi).Dot(c - qi); d2 < bd)
         {
            bd = d2;
            best = i;
            u = ui;
            q = qi;
            tg = ti;
         }
      }
      return best;
   }
   constexpr double kRingAxis = 1e-9;   // (brief_ring2 S1) m: below it the azimuth slope e_phi / rho is replaced by its limit at the axis (brief_axis: CurveFootOf's foot at e1)
   // c's foot on the shape (false: none: a wall not holding c, or with ends false an edge's foot off its arc). ends: an edge's foot off its arc taken at the arc's
   // nearer end (the nearest point: PieceGeo and FeatureNearest). brief_axis: c within kRingAxis of the axis: the foot at the frame's e1 (azimuth 0), as the ring read's axis
   // limit (every azimuth at one distance there, so the choice does not change f)
   inline bool CurveFootOf(const CurveShape &s, const V3 &c, CurveFoot &o, const bool ends = false)
   {
      constexpr double k2Pi = 6.283185307179586;
      o = CurveFoot();
      if (s.kind == 4)   // brief_ring2 L1: a rim loop: its nearest point, sharp, the segment's sides (the normal-cone rule at the foot)
      {
         const RimLoop &L = *s.loop;
         double u = 0.0;
         V3 tg;
         const int i = LoopNearest(L, c, u, o.q, tg);
         if (i < 0)
            return false;
         const LoopSeg &g = L.seg[(size_t)i];
         const V3 dv = c - o.q;
         o.f = dv.Length();
         if (!(o.f > 1e-12))
            return false;
         o.n = dv / o.f;
         o.t = tg;
         o.r = o.f;
         o.sharp = true;
         if (g.kind == 1)   // (an arc: the curvature along it, as kind 0's)
         {
            const V3 er = V3(o.q.x - g.cc.x, o.q.y - g.cc.y, 0.0) / g.r;
            const double nRho = o.n.Dot(er), rhoC = g.r + o.f * nRho;
            o.k2s = nRho / g.r;
            o.k2 = std::abs(rhoC) > 1e-12 ? nRho / rhoC : o.k2s / (1.0 + o.f * o.k2s);
         }
         const V3 out = LoopOut(tg), ez(0.0, 0.0, 1.0);
         o.cone = true;
         o.nSide = g.nSide;
         for (int k = 0; k < g.nSide; k++)
         {
            o.cone = o.cone && dv.Dot(out * g.sr[k] + ez * g.sz[k]) <= 0.0;
            o.nf[k] = out * g.nr[k] + ez * g.nz[k];
         }
         return true;
      }
      const V3 dc = c - s.c;
      const double dx = dc.Dot(s.e1), dy = dc.Dot(s.e2), rho = std::sqrt(dx * dx + dy * dy);   // (part G2: in its frame; the world's for a cut)
      double phi = rho > kRingAxis ? std::atan2(dy, dx) : 0.0;   // (brief_axis: on the axis every azimuth at one distance: e1's)
      if (s.da < k2Pi - 1e-12 && CurveAngOff(phi, s.a0) > s.da)
      {
         if (!ends || s.kind != 0)
            return false;
         const double off = CurveAngOff(phi, s.a0);
         phi = off - s.da < k2Pi - off ? s.a0 + s.da : s.a0;   // (the nearer end)
      }
      const V3 er = s.e1 * std::cos(phi) + s.e2 * std::sin(phi), ep = s.e2 * std::cos(phi) - s.e1 * std::sin(phi), ez = s.u;
      if (s.kind == 0)
      {
         o.q = V3(s.c.x, s.c.y, s.c.z) + er * s.a;
         const V3 dv = c - o.q;
         o.f = dv.Length();
         if (!(o.f > 1e-12))
            return false;
         o.n = dv / o.f;
         o.t = ep;
         o.r = o.f;
         o.sharp = true;
         const double nRho = o.n.Dot(er), rhoC = s.a + o.f * nRho;
         o.k2s = nRho / s.a;
         o.k2 = std::abs(rhoC) > 1e-12 ? nRho / rhoC : o.k2s / (1.0 + o.f * o.k2s);
         o.cone = true;
         o.nSide = s.nSide;
         for (int k = 0; k < s.nSide; k++)
         {
            o.cone = o.cone && dv.Dot(er * s.sr[k] + ez * s.sz[k]) <= 0.0;
            o.nf[k] = er * s.nr[k] + ez * s.nz[k];
         }
         return true;
      }
      if (s.kind == 2)   // brief_ring2 K: a cone: the foot on its generator in c's half-plane (holds where it lies on the segment, c on the open side); r 0 across, along it k2s = m_rho / rq
      {
         const double gr = s.a - s.ai, gz = s.z1 - s.z0, gl = std::sqrt(gr * gr + gz * gz), tr = (rho - s.ai) * gr + (c.z - s.z0) * gz, spf = tr / (gl * gl);
         if (!(gl > 0.0) || spf < 0.0 || spf > 1.0)
            return false;
         const double rq = s.ai + spf * gr, zq = s.z0 + spf * gz, mr = -gz / gl, mz = gr / gl;
         o.q = V3(s.c.x, s.c.y, 0.0) + er * rq + V3(0.0, 0.0, zq);
         o.f = (rho - rq) * mr + (c.z - zq) * mz;
         o.n = er * mr + V3(0.0, 0.0, mz);
         o.t = ep;
         o.r = 0.0;
         o.k2s = mr / rq;
         o.k2 = mr / rho;
         o.cone = o.f > 1e-12;
         return true;
      }
      if (c.z < s.z0 || c.z > s.z1)   // kind 1, a wall
         return false;
      o.q = V3(s.c.x, s.c.y, c.z) + er * s.a;
      o.f = s.a - rho;
      o.n = er * -1.0;
      o.t = ez;
      o.r = -rho;
      o.k1s = -1.0 / s.a;
      o.cone = o.f > 1e-12;
      return true;
   }
   inline V3 CurveNearest(const CurveShape &s, const V3 &c)   // the nearest point (PieceGeo kind 6): its foot, an edge's off its arc at the nearer end; none: the shape's centre
   {
      CurveFoot f;
      if (CurveFootOf(s, c, f, true))
         return f.q;
      if (s.kind == 4)   // (c on the loop)
      {
         double u;
         V3 q, tg;
         return LoopNearest(*s.loop, c, u, q, tg) >= 0 ? q : c;
      }
      if (s.kind == 0)   // ring contact: c on a circle edge's axis: every point of the circle at one distance (its arc's start taken)
         return s.c + (s.e1 * std::cos(s.a0) + s.e2 * std::sin(s.a0)) * s.a;
      return s.c;
   }
   // the one copy of the top outline's curve rule (lead 24's circle rule, D3; RegionHoldsEval and RegionNearest): within a top rim's band, a circle edge's arc angles inside its
   // polygon's vertex radius, the true circle and not the cut's polygon decides: holds where |p - centre| >= a; true: c lies in the band (holds set)
   inline bool CurveDecides(const CurveShape &s, const V3 &c, bool &holds)
   {
      if (s.kind == 4)   // brief_ring2 L1: a rim loop: within its band (plan distance) the loop decides: the top holds outside it (the side of every segment's out; at a corner any)
      {
         const RimLoop &L = *s.loop;
         if (c.x < L.x0 - L.band || c.x > L.x1 + L.band || c.y < L.y0 - L.band || c.y > L.y1 + L.band)
            return false;
         const V3 p(c.x, c.y, L.z);
         double bd = INFINITY, dot = -INFINITY;
         for (const LoopSeg &g : L.seg)
         {
            V3 q, tg;
            LoopSegAt(g, L.z, LoopSegNearest(g, L.z, p, 0.0, g.len), q, tg);
            const double d = (p - q).Length(), dt = (p - q).Dot(LoopOut(tg));
            if (d < bd - 1e-15)
            {
               bd = d;
               dot = dt;
            }
            else if (d <= bd + 1e-15)
               dot = std::max(dot, dt);
         }
         if (bd > L.band)
            return false;
         holds = dot >= 0.0;
         return true;
      }
      const V3 dc = c - s.c;
      const double dx = dc.Dot(s.e1), dy = dc.Dot(s.e2), rho = std::sqrt(dx * dx + dy * dy);   // (part G2: in its frame)
      if (s.kind != 0 || (s.bLo > 0.0 ? rho < s.bLo || rho > s.bHi : rho > s.rPoly) || (s.da < 6.283185307179586 - 1e-12 && CurveAngOff(std::atan2(dy, dx), s.a0) > s.da))
         return false;
      holds = s.regionOut > 0 ? rho >= s.a : rho <= s.a;   // (part G2: a region inside the arc holds within it)
      return true;
   }
   // ---- ring contact (StaticSurfaceDesign 8 R1, R2; P6Design 2 out of hold; paper runs/2026-12-05-ring/ring_core.py Ring.nodes): a circle edge (CurveShape kind 0) read as a
   // line, not a point. Its touching span in closed form: |c - q(phi)|^2 = rho^2 + a^2 + dz^2 - 2 a rho cos(phi - phi_c) < R^2 where cos(phi - phi_c) > cm = (rho^2 + a^2 + dz^2 - R^2)
   // / (2 a rho) (cm <= -1 or rho 0 with the whole circle within R: every azimuth), cut to the edge's arc (a whole circle: one span; an arc: its part of the span, two pieces when
   // the span wraps past the arc's gap). Each connected span is one contact with 3 Gauss nodes over each half of its arc length (below; q its point, n = (c - q) / |c - q|, W its length, delta =
   // R - |c - q|). The ring presses only while c is inside the edge's normal cone at c's own azimuth (the point read's rule at the foot (CurveFootOf); on the axis every azimuth
   // is the foot): the top region holds c beyond the circle (CurveDecides), the ring inside it, the wall below it, so each pressing direction is read once
   struct RingNode
   {
      V3 q, n;
      double W = 0.0, f = 0.0, delta = 0.0;   // its arc length (m), |c - q|, R - |c - q|
      double th = 0.0;   // its parameter: a circle's angle, a loop's arc length (brief_ring2 S: its slope)
      int seg = -1;      // a loop's segment (its sides), -1 a circle
      V3 o;              // a loop's out at it (the unit plan normal into the top)
      V3 gen;            // a cone's (brief_ring2 K): the unit generator at it (the foot slides along it: n turns by (I - n n^T - gen gen^T) / f); 0 a circle or a loop
      // its place in its interval [A, B] (the parameter's: a circle's or cone's angle, a loop segment's u): th = (A + B) / 2 + hw g_q, W = hw w_q J (gq the Gauss node 0 .. 2;
      // J the length per parameter: a circle's radius, a loop's 1, a cone's rq); dA, dB the ends' slopes on the centre and hA, hB their second derivatives (3 x 3, symmetric;
      // brief_ringgrad: 0 a fixed end)
      double hw = 0.0, u = 0.0;   // (u: a loop node's parameter on its segment)
      int gq = 0;
      V3 dA, dB;
      double hA[9] = {}, hB[9] = {};
   };
   struct RingSpan
   {
      static constexpr int kN = 6;            // (a circle's and a cone's nodes per span: 3 on each side of the ball's azimuth)
      int n0 = 0, nn = 0;                     // its nodes in the read's node list (RingSpansOf's nodes)
      double lo = 0.0, mid = 0.0, hi = 0.0;   // (brief_ring2 S) its parameter's ends and the split between its halves (the ball's azimuth, a loop's deepest point)
      bool closed = false;                    // the whole loop or circle touching
   };
   constexpr int kRingSpans = 4;   // a read's spans of one ring at most (a circle or an arc: 2; a loop: its separate spans, the first 4 in loop order)
   // brief_ringgrad: a ring node's local function at its parameter th (a circle's or cone's angle, a loop segment's u) and the centre c: h = |c - q(th)|^2 (a cone: c's squared
   // distance to its generator line at th) and the length per parameter J, with their first and second partials in (th, c) (J's second in c is 0 for every kind)
   struct RingLoc
   {
      double h = 0.0, hT = 0.0, hTT = 0.0, J = 1.0, JT = 0.0, JTT = 0.0;
      V3 hC, hCT, JC, JCT;
      double hCC[9] = {};
   };
   inline double V3c(const V3 &v, const int i) { return i == 0 ? v.x : i == 1 ? v.y : v.z; }
   inline void RingLocAt(const CurveShape &s, const int seg, const double th, const V3 &c, RingLoc &L)
   {
      const double ct = std::cos(th), st = std::sin(th);
      const V3 er = s.e1 * ct + s.e2 * st, ep = s.e2 * ct - s.e1 * st;
      for (int e = 0; e < 9; e++)
         L.hCC[e] = e % 4 == 0 ? 2.0 : 0.0;
      if (s.kind == 2)   // a cone: d = c - P0(th) (P0 its generator's start), g its unit generator, p = d . g; h = d . d - p^2, J = rq = ai + p gr / gl
      {
         const double gr = s.a - s.ai, gz = s.z1 - s.z0, gl = std::sqrt(gr * gr + gz * gz), k = gr / gl;
         const V3 ez(0.0, 0.0, 1.0), d = c - (V3(s.c.x, s.c.y, s.z0) + er * s.ai), g = (er * gr + ez * gz) / gl;
         const V3 dT = ep * -s.ai, dTT = er * s.ai, gT = ep * k, gTT = er * -k;
         const double p = d.Dot(g), pT = dT.Dot(g) + d.Dot(gT), pTT = dTT.Dot(g) + 2.0 * dT.Dot(gT) + d.Dot(gTT);
         L.h = d.Dot(d) - p * p;
         L.hC = (d - g * p) * 2.0;
         for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
               L.hCC[3 * a + b] -= 2.0 * V3c(g, a) * V3c(g, b);
         L.hT = 2.0 * d.Dot(dT) - 2.0 * p * pT;
         L.hCT = (dT - g * pT - gT * p) * 2.0;
         L.hTT = 2.0 * (dT.Dot(dT) + d.Dot(dTT)) - 2.0 * (pT * pT + p * pTT);
         L.J = s.ai + p * k;
         L.JC = g * k;
         L.JT = pT * k;
         L.JCT = gT * k;
         L.JTT = pTT * k;
         return;
      }
      V3 q, qt, qtt;
      L.J = 1.0;
      if (s.kind == 4)
      {
         const LoopSeg &g = s.loop->seg[(size_t)seg];
         LoopSegAt(g, s.loop->z, th, q, qt);
         if (g.kind == 1)
            qtt = V3(g.cc.x - q.x, g.cc.y - q.y, 0.0) / (g.r * g.r);
      }
      else
      {
         q = s.c + er * s.a;
         qt = ep * s.a;
         qtt = er * -s.a;
         L.J = s.a;
      }
      const V3 d = c - q;
      L.h = d.Dot(d);
      L.hC = d * 2.0;
      L.hT = -2.0 * d.Dot(qt);
      L.hCT = qt * -2.0;
      L.hTT = 2.0 * qt.Dot(qt) - 2.0 * d.Dot(qtt);
      L.JT = L.JTT = 0.0;
      L.JC = L.JCT = V3();
   }
   // brief_ringgrad: a span end's slope D and second derivative D2 on the ball's centre (0 a fixed end). Free (where phi(th, c) = 0: the depth's zero, h = R^2, or a cone's foot
   // limit, J = ai): implicit, D = -phi_c / phi_t, D2 = -(phi_cc + phi_ct D^T + D phi_ct^T + phi_tt D D^T) / phi_t. The ball's azimuth: D = e_phi / rho, D2 = -(e_r e_phi^T +
   // e_phi e_r^T) / rho^2
   struct RingEnd
   {
      V3 D;
      double D2[9] = {};
   };
   inline RingEnd RingEndFree(const CurveShape &s, const int seg, const double th, const V3 &c, const bool foot)
   {
      RingEnd e;
      RingLoc L;
      RingLocAt(s, seg, th, c, L);
      const double fT = foot ? L.JT : L.hT, fTT = foot ? L.JTT : L.hTT;
      const V3 fC = foot ? L.JC : L.hC, fCT = foot ? L.JCT : L.hCT;
      if (!(std::abs(fT) > 1e-300))
         return e;
      e.D = fC * (-1.0 / fT);
      for (int a = 0; a < 3; a++)
         for (int b = 0; b < 3; b++)
            e.D2[3 * a + b] = -((foot ? 0.0 : L.hCC[3 * a + b]) + V3c(fCT, a) * V3c(e.D, b) + V3c(e.D, a) * V3c(fCT, b) + fTT * V3c(e.D, a) * V3c(e.D, b)) / fT;
      return e;
   }
   inline RingEnd RingEndAzimuth(const V3 &e1, const V3 &e2, const V3 &dc)
   {
      RingEnd e;
      const double x = dc.Dot(e1), y = dc.Dot(e2), rho = std::sqrt(x * x + y * y);
      if (!(rho > 1e-12))
         return e;
      const V3 er = (e1 * x + e2 * y) / rho, ep = (e2 * x - e1 * y) / rho;
      e.D = ep / rho;
      for (int a = 0; a < 3; a++)
         for (int b = 0; b < 3; b++)
            e.D2[3 * a + b] = -(V3c(er, a) * V3c(ep, b) + V3c(ep, a) * V3c(er, b)) / (rho * rho);
      return e;
   }
   inline RingEnd RingEndMean(const RingEnd &a, const RingEnd &b)
   {
      RingEnd e;
      e.D = (a.D + b.D) * 0.5;
      for (int k = 0; k < 9; k++)
         e.D2[k] = 0.5 * (a.D2[k] + b.D2[k]);
      return e;
   }
   inline void RingNodeEnds(RingNode &nd, const RingEnd &A, const RingEnd &B)
   {
      nd.dA = A.D;
      nd.dB = B.D;
      for (int k = 0; k < 9; k++)
      {
         nd.hA[k] = A.D2[k];
         nd.hB[k] = B.D2[k];
      }
   }
   inline int LoopSpansOf(const CurveShape &s, const V3 &c, const double R, RingSpan *sp, std::vector<RingNode> &nds);
   inline int ConeSpansOf(const CurveShape &s, const V3 &c, const double R, RingSpan *sp, std::vector<RingNode> &nds, bool &fail);
   // each span's nodes appended to nds (RingSpan n0, nn); fail: a cone's guard (ConeSpansOf)
   inline int RingSpansOf(const CurveShape &s, const V3 &c, const double R, RingSpan *sp, std::vector<RingNode> &nds, bool &fail)
   {
      constexpr double k2Pi = 6.283185307179586, kPi = 3.141592653589793;
      fail = false;
      if (s.kind == 4)
         return LoopSpansOf(s, c, R, sp, nds);
      if (s.kind == 2)
         return ConeSpansOf(s, c, R, sp, nds, fail);
      if (s.kind != 0)
         return 0;
      const V3 dc = c - s.c;
      const double dx = dc.Dot(s.e1), dy = dc.Dot(s.e2), dz = dc.Dot(s.u), rho = std::sqrt(dx * dx + dy * dy);   // (part G2: in its frame)
      const bool axis = !(rho > 1e-12);
      const double phiC = axis ? s.a0 : std::atan2(dy, dx);
      const bool whole = s.da >= k2Pi - 1e-12;
      if (!whole && CurveAngOff(phiC, s.a0) > s.da && !axis)
         return 0;   // (c's azimuth off the arc: as the point read, the arc's neighbours read it)
      {
         const V3 er = s.e1 * std::cos(phiC) + s.e2 * std::sin(phiC), ez = s.u, dv = c - (V3(s.c.x, s.c.y, s.c.z) + er * s.a);
         for (int k = 0; k < s.nSide; k++)   // the normal cone at c's own azimuth
            if (dv.Dot(er * s.sr[k] + ez * s.sz[k]) > 0.0)
               return 0;
      }
      const double A = rho * rho + s.a * s.a + dz * dz, B = 2.0 * s.a * rho;
      double half;   // the span's half angle about phi_c
      if (axis || A - R * R <= -B)
         half = kPi;
      else
      {
         const double cm = (A - R * R) / B;
         if (cm >= 1.0)
            return 0;
         half = std::acos(cm);
      }
      double lo[2], hi[2];   // spans in angle off a0 (an arc) or about phi_c (a whole circle)
      int ns = 0;
      if (whole)
      {
         lo[0] = phiC - half;
         hi[0] = phiC + half;
         ns = 1;
      }
      else if (half >= kPi)
      {
         lo[0] = s.a0;
         hi[0] = s.a0 + s.da;
         ns = 1;
      }
      else
      {
         const double oc = axis ? 0.0 : CurveAngOff(phiC, s.a0);
         const double l0 = std::max(0.0, oc - half), h0 = std::min(s.da, oc + half);
         if (h0 > l0)
         {
            lo[ns] = s.a0 + l0;
            hi[ns] = s.a0 + h0;
            ns++;
         }
         // the span's part past the arc's gap, wrapped by 2 pi (below 0 or above 2 pi; never both, the span being shorter than 2 pi): a second, separate span
         double l1 = 0.0, h1 = 0.0;
         if (oc - half < 0.0)
         {
            l1 = oc - half + k2Pi;
            h1 = s.da;
         }
         else if (oc + half > k2Pi)
         {
            l1 = 0.0;
            h1 = std::min(s.da, oc + half - k2Pi);
         }
         if (h1 > l1)
         {
            lo[ns] = s.a0 + l1;
            hi[ns] = s.a0 + h1;
            ns++;
         }
      }
      // brief_ringgrad: the ends' slopes and second derivatives (RingEnd): phi_c's (0 on the axis); a span's own end (the depth's zero, inside the arc) by its implicit form; an
      // arc's end fixed
      const RingEnd eAz = axis ? RingEnd() : RingEndAzimuth(s.e1, s.e2, dc);
      // the nodes: ring_core's form (Ring.nodes: 3 Gauss nodes over the half span on each side of the ball's azimuth, its mirror twins), so the node set of a whole ring is the
      // same for phi_c and phi_c + pi (no jump of the sum as c crosses the axis; a 3-node rule over the whole span jumped there: coder's check of these formulas against central
      // differences, 5 % of the push sideways at the centre) and a cos(phi - phi_c) term integrates exactly. A span cut by its arc: each side its own length; a wrapped span (not
      // holding phi_c): split at its middle
      static const double gt[3] = { -0.7745966692414834, 0.0, 0.7745966692414834 }, gw[3] = { 5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0 };
      for (int j = 0; j < ns; j++)
      {
         double sp0 = 0.5 * (lo[j] + hi[j]);
         if (whole)
            sp0 = phiC;
         else if (!axis)
         {
            const double oc = CurveAngOff(phiC, s.a0), l = lo[j] - s.a0, h = hi[j] - s.a0;
            if (oc >= l && oc <= h)
               sp0 = s.a0 + oc;
         }
         sp[j].lo = lo[j];
         sp[j].mid = sp0;
         sp[j].hi = hi[j];
         sp[j].closed = whole && half >= kPi;
         RingEnd eLo, eMid, eHi;
         {   // (the ends: a whole circle's phi_c -+ half; an arc's end where the span's own (inside the arc), else fixed; the split phi_c where it holds it)
            const double oc = axis ? 0.0 : CurveAngOff(phiC, s.a0), l = lo[j] - s.a0, h = hi[j] - s.a0;
            if (whole)
            {
               eLo = half < kPi ? RingEndFree(s, -1, lo[j], c, false) : eAz;
               eHi = half < kPi ? RingEndFree(s, -1, hi[j], c, false) : eAz;
               eMid = eAz;
            }
            else
            {
               if (half < kPi && l > 0.0)
                  eLo = RingEndFree(s, -1, lo[j], c, false);
               if (half < kPi && h < s.da)
                  eHi = RingEndFree(s, -1, hi[j], c, false);
               eMid = !axis && oc >= l && oc <= h ? eAz : RingEndMean(eLo, eHi);
            }
         }
         sp[j].n0 = (int)nds.size();
         sp[j].nn = RingSpan::kN;
         for (int k = 0; k < RingSpan::kN; k++)
         {
            nds.emplace_back();
            RingNode &nd = nds.back();
            const double a = k < 3 ? lo[j] : sp0, b = k < 3 ? sp0 : hi[j], hw = 0.5 * (b - a);   // (its half: lo .. split, split .. hi)
            const double ph = 0.5 * (a + b) + hw * gt[k % 3];
            nd.hw = hw;
            nd.gq = k % 3;
            RingNodeEnds(nd, k < 3 ? eLo : eMid, k < 3 ? eMid : eHi);
            nd.q = s.c + (s.e1 * std::cos(ph) + s.e2 * std::sin(ph)) * s.a;
            const V3 dv = c - nd.q;
            const double f2 = dv.Dot(dv);
            nd.f = std::sqrt(f2);
            nd.delta = (R * R - f2) / (R + nd.f);   // (no cancellation)
            nd.n = nd.f > 1e-300 ? dv / nd.f : V3(0.0, 0.0, 1.0);
            nd.W = hw * gw[k % 3] * s.a;
            nd.th = ph;
            nd.seg = -1;
         }
      }
      return ns;
   }
   // brief_ring2 L2: a rim loop's touching spans (CurveShape kind 4). Per segment in closed form (a line: the quadratic |c - p0 - t u|^2 < R^2; an arc: cos(phi - phi_c) > cm, as
   // the circle's), each piece flagged where the depth is positive at the segment's start or end; pieces joined across a segment end where both are (and across the loop's start).
   // Each connected span one contact: the normal-cone rule at its deepest point (the nearest point of its pieces, closed form per piece; the point read's rule at the foot).
   // Its nodes (lead 12-08, the composite rule): each piece (a segment's touched interval: its ends where the depth is 0 by the closed form, or the segment's own ends) carries
   // 3 Gauss nodes of its own; an interval end moves continuously (ds/dc = n / (n . tg) where the depth is 0; a segment's end is fixed), a piece appearing has zero length; a
   // closed span (the whole loop touching) needs no anchor
   inline int LoopSpansOf(const CurveShape &s, const V3 &c, const double R, RingSpan *sp, std::vector<RingNode> &nds)
   {
      constexpr double k2Pi = 6.283185307179586;
      const RimLoop &L = *s.loop;
      const int n = (int)L.seg.size();
      if (n == 0 || !(L.len > 0.0))
         return 0;
      struct Piece
      {
         int seg;
         double u0, u1;
         bool atS, atE;
      };
      thread_local std::vector<Piece> pc;
      pc.clear();
      for (int i = 0; i < n; i++)
      {
         const LoopSeg &g = L.seg[(size_t)i];
         if (g.kind == 0)
         {
            const V3 w = c - g.p0;
            const double b = w.Dot(g.t), disc = b * b - (w.Dot(w) - R * R);
            if (!(disc > 0.0))
               continue;
            const double sq = std::sqrt(disc), lo = b - sq, hi = b + sq, u0 = std::max(0.0, lo), u1 = std::min(g.len, hi);
            if (u1 > u0)
               pc.push_back({ i, u0, u1, lo < 0.0, hi > g.len });
            continue;
         }
         const double dx = c.x - g.cc.x, dy = c.y - g.cc.y, dz = c.z - L.z, rho = std::sqrt(dx * dx + dy * dy), A = rho * rho + g.r * g.r + dz * dz, B = 2.0 * g.r * rho;
         const double D = std::abs(g.da);
         if (!(rho > 1e-12) || A - R * R <= -B)
         {
            if (A - R * R < B)   // (every point of the arc within R)
               pc.push_back({ i, 0.0, g.len, true, true });
            continue;
         }
         const double cm = (A - R * R) / B;
         if (cm >= 1.0)
            continue;
         const double h = std::acos(cm), sg = g.da >= 0.0 ? 1.0 : -1.0, oc = CurveAngOff(sg * (std::atan2(dy, dx) - g.a0), 0.0);
         const double l0 = std::max(0.0, oc - h), h0 = std::min(D, oc + h);
         double l1 = 0.0, h1 = 0.0;
         if (oc - h < 0.0)
         {
            l1 = oc - h + k2Pi;
            h1 = D;
         }
         else if (oc + h > k2Pi)
         {
            l1 = 0.0;
            h1 = std::min(D, oc + h - k2Pi);
         }
         // (pieces in order along the arc; the two never meet, the span being shorter than 2 pi: the wrapped one starts the arc (its start touching) or ends it (its end touching))
         if (h1 > l1 && l1 <= 0.0)
            pc.push_back({ i, 0.0, h1 >= D ? g.len : h1 * g.r, true, oc + h - k2Pi > D });
         if (h0 > l0)
            pc.push_back({ i, l0 * g.r, h0 >= D ? g.len : h0 * g.r, oc - h < 0.0, oc + h > D });
         if (h1 > l1 && l1 > 0.0)
            pc.push_back({ i, l1 * g.r, g.len, false, true });
      }
      if (pc.empty())
         return 0;
      // spans: runs of pieces joined across segment ends (piece index ranges, the last wrapping to the first)
      thread_local std::vector<std::pair<int, int>> run;
      run.clear();
      for (int k = 0; k < (int)pc.size(); k++)
      {
         if (!run.empty())
         {
            const Piece &p = pc[(size_t)run.back().second];
            if (p.atE && pc[(size_t)k].atS && pc[(size_t)k].seg == p.seg + 1 && p.u1 >= L.seg[(size_t)p.seg].len && pc[(size_t)k].u0 <= 0.0)
            {
               run.back().second = k;
               continue;
            }
         }
         run.emplace_back(k, k);
      }
      const Piece &pf = pc.front(), &pl = pc.back();
      const bool wrap = pf.seg == 0 && pf.atS && pf.u0 <= 0.0 && pl.seg == n - 1 && pl.atE && pl.u1 >= L.seg[(size_t)n - 1].len;
      bool closed = false;
      if (wrap && run.size() == 1)
         closed = true;
      else if (wrap)   // (the last run continues into the first across the loop's start: one span)
      {
         run.front().first = run.back().first;
         run.pop_back();
      }
      int ns = 0;
      static const double gt[3] = { -0.7745966692414834, 0.0, 0.7745966692414834 }, gw[3] = { 5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0 };
      for (const std::pair<int, int> &rr : run)
      {
         if (ns >= kRingSpans)
            break;
         const int k0 = rr.first, k1 = rr.second;
         // its pieces k0 .. k1 (wrapping past the end): arc lengths, those before the loop's start shifted down by its length
         const bool wrapped = k0 > k1;
         const auto sOf = [&](const int k, const double u) { return L.seg[(size_t)pc[(size_t)k].seg].s0 + u - (wrapped && k >= k0 ? L.len : 0.0); };
         double best = INFINITY, sBest = 0.0;
         for (int k = k0;; k = (k + 1) % (int)pc.size())
         {
            const Piece &p = pc[(size_t)k];
            const LoopSeg &g = L.seg[(size_t)p.seg];
            const double u = LoopSegNearest(g, L.z, c, p.u0, p.u1);
            V3 q, tg;
            LoopSegAt(g, L.z, u, q, tg);
            if (const double d2 = (c - q).Dot(c - q); d2 < best)
            {
               best = d2;
               sBest = sOf(k, u);
            }
            if (k == k1)
               break;
         }
         double lo = sOf(k0, pc[(size_t)k0].u0), hi = sOf(k1, pc[(size_t)k1].u1);
         if (closed)
         {
            lo = sBest - 0.5 * L.len;
            hi = sBest + 0.5 * L.len;
         }
         {   // the normal cone at the deepest point
            V3 q, tg;
            const LoopSeg &g = L.seg[(size_t)LoopAt(L, sBest, q, tg)];
            const V3 dv = c - q, out = LoopOut(tg), ez(0.0, 0.0, 1.0);
            bool in = true;
            for (int k = 0; k < g.nSide && in; k++)
               in = dv.Dot(out * g.sr[k] + ez * g.sz[k]) <= 0.0;
            if (!in)
               continue;
         }
         RingSpan &S = sp[ns++];
         S.lo = lo;
         S.mid = sBest;
         S.hi = hi;
         S.closed = closed;
         S.n0 = (int)nds.size();
         // an interval end's slope and second derivative (brief_ringgrad, RingEnd): a segment's end fixed (0); where the depth is 0 (inside the segment) its implicit form
         const auto endOf = [&](const int sg, const double u) { return u <= 0.0 || u >= L.seg[(size_t)sg].len ? RingEnd() : RingEndFree(s, sg, u, c, false); };
         for (int k = k0;; k = (k + 1) % (int)pc.size())
         {
            const Piece &p = pc[(size_t)k];
            const LoopSeg &g = L.seg[(size_t)p.seg];
            int pj = 0;   // (its place among its segment's pieces)
            for (int x = k - 1; x >= 0 && pc[(size_t)x].seg == p.seg; x--)
               pj++;
            const RingEnd eA = endOf(p.seg, p.u0), eB = endOf(p.seg, p.u1);
            const double hw = 0.5 * (p.u1 - p.u0);
            for (int q = 0; q < 3; q++)
            {
               nds.emplace_back();
               RingNode &nd = nds.back();
               const double u = 0.5 * (p.u0 + p.u1) + hw * gt[q];
               V3 tg;
               LoopSegAt(g, L.z, u, nd.q, tg);
               nd.seg = p.seg;
               nd.o = LoopOut(tg);
               nd.th = g.s0 + u;
               const V3 dv = c - nd.q;
               const double f2 = dv.Dot(dv);
               nd.f = std::sqrt(f2);
               nd.delta = (R * R - f2) / (R + nd.f);
               nd.n = nd.f > 1e-300 ? dv / nd.f : V3(0.0, 0.0, 1.0);
               nd.W = hw * gw[q];
               nd.u = u;
               nd.hw = hw;
               nd.gq = q;
               RingNodeEnds(nd, eA, eB);
            }
            if (k == k1)
               break;
         }
         S.nn = (int)nds.size() - S.n0;
      }
      return ns;
   }
   // brief_ring2 K (StaticSurfaceDesign 8 R3): a chamfer's cone (CurveShape kind 2: axis u through c, radius ai at z0 to a at z1, the solid outside and below) read as a ring.
   // Per azimuth phi (Delta = phi - phi_c, x = cos Delta) the nearest point of the generator line: c's distance^2 to it f(x) = dp(x)^2 + rho^2 (1 - x^2), dp(x) = (rho x - ai) mr
   // + (zc - z0) mz (m = (mr, mz) the cone's unit normal toward the open side), its foot at sp(x) = ((rho x - ai) gr + (zc - z0) gz) / gl^2 along the generator. The cone presses where
   // the foot lies inside its generator segment (sp in [0, 1]; its rims, part L, outside it) and f < R^2: at c's azimuth (x = 1) the foot inside and c on the open side, then
   // |Delta| < h with cos h the larger of the foot's limit (sp = 0) and the root of f = R^2 in x (lead 12-08: closed form: f - R^2 = (alpha x + beta)^2 + rho^2 (1 - x^2) - R^2, a
   // quadratic concave in x (alpha = rho mr, beta = -ai mr + (zc - z0) mz), its larger root; a negative discriminant or a root outside [xL, 1], which should not happen, is a
   // failure: fail set, the root clamped; FeatureRead counts, logs and shows it once). Nodes: 3 Gauss nodes on each side of c's azimuth (the circle's mirrored form), each at
   // its azimuth's foot, its length the parallel's there (rq dphi), its generator gen (the line law along the parallels; across the straight generator the point law: c at reff R)
   inline int ConeSpansOf(const CurveShape &s, const V3 &c, const double R, RingSpan *sp, std::vector<RingNode> &nds, bool &fail)
   {
      constexpr double kPi = 3.141592653589793;
      fail = false;
      const V3 dc = c - s.c;
      const double dx = dc.Dot(s.e1), dy = dc.Dot(s.e2), zc = c.z, rho = std::sqrt(dx * dx + dy * dy);
      const double gr = s.a - s.ai, gz = s.z1 - s.z0, gl = std::sqrt(gr * gr + gz * gz);
      if (!(gl > 0.0) || !(gr > 0.0))
         return 0;
      const double mr = -gz / gl, mz = gr / gl;
      const auto dp = [&](const double x) { return (rho * x - s.ai) * mr + (zc - s.z0) * mz; };
      const auto spOf = [&](const double x) { return ((rho * x - s.ai) * gr + (zc - s.z0) * gz) / (gl * gl); };
      const auto f = [&](const double x) { const double d = dp(x); return d * d + rho * rho * (1.0 - x * x); };
      const double sp1 = spOf(1.0);
      if (sp1 < 0.0 || sp1 > 1.0 || !(dp(1.0) > 1e-12) || !(f(1.0) < R * R))
         return 0;
      double xL = -1.0;   // the foot's limit (sp falls with x: gr > 0)
      if (rho > 1e-12)
         xL = std::max(-1.0, (s.ai * gr - (zc - s.z0) * gz) / (rho * gr));
      double x0;
      if (!(rho > 1e-12) || f(xL) < R * R)
         x0 = xL;
      else
      {
         const double al = rho * mr, be = -s.ai * mr + (zc - s.z0) * mz, qa = al * al - rho * rho, qb = 2.0 * al * be, qc = be * be + rho * rho - R * R, disc = qb * qb - 4.0 * qa * qc;
         double x = 1.0;
         if (!(disc >= 0.0) || qa == 0.0)
            fail = true;
         else
         {
            const double sq = std::sqrt(disc), qq = -0.5 * (qb + (qb >= 0.0 ? sq : -sq));   // (the stable pair of roots: qq / qa, qc / qq)
            const double r1 = qq / qa, r2 = qq != 0.0 ? qc / qq : r1;
            x = std::max(r1, r2);
            if (!(x >= xL && x <= 1.0))
               fail = true;
         }
         x0 = std::min(1.0, std::max(xL, x));
      }
      const double half = rho > 1e-12 ? std::acos(std::min(1.0, std::max(-1.0, x0))) : kPi;
      if (!(half > 0.0))
         return 0;
      const double phiC = rho > 1e-12 ? std::atan2(dy, dx) : 0.0;
      // brief_ring2 S1: the slopes of phi_c (e_phi / rho) and of the half angle (-dx0 / sin(half)): x0 the foot's limit xL (dxL = -(gz / (rho gr)) z - (xL / rho) e_rho) or the
      // root of f = R^2 (dx0 = -(df/dc) / (df/dx), df/dc = (2 dp x mr + 2 rho (1 - x^2)) e_rho + 2 dp mz z, df/dx = 2 dp rho mr - 2 rho^2 x); 0 where the whole cone touches
      // brief_ringgrad: the ends (RingEnd): phi_c's; a free end by its implicit form: the root of f = R^2 (h = R^2) or the foot's limit (sp = 0: J = ai); 0 .. where the whole
      // cone touches (the ends phi_c -+ pi)
      const RingEnd eAz = rho > 1e-12 ? RingEndAzimuth(s.e1, s.e2, dc) : RingEnd();
      RingEnd eLo = eAz, eHi = eAz;
      static const double gt[3] = { -0.7745966692414834, 0.0, 0.7745966692414834 }, gw[3] = { 5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0 };
      RingSpan &S = sp[0];
      S.n0 = (int)nds.size();
      S.nn = RingSpan::kN;
      S.lo = phiC - half;
      S.mid = phiC;
      S.hi = phiC + half;
      S.closed = half >= kPi;
      if (rho > 1e-12 && half < kPi && x0 > -1.0)
      {
         eLo = RingEndFree(s, -1, S.lo, c, x0 == xL);
         eHi = RingEndFree(s, -1, S.hi, c, x0 == xL);
      }
      for (int k = 0; k < RingSpan::kN; k++)
      {
         nds.emplace_back();
         RingNode &nd = nds.back();
         const double a = k < 3 ? S.lo : phiC, b = k < 3 ? phiC : S.hi, hw = 0.5 * (b - a), ph = 0.5 * (a + b) + hw * gt[k % 3];
         nd.hw = hw;
         nd.gq = k % 3;
         RingNodeEnds(nd, k < 3 ? eLo : eAz, k < 3 ? eAz : eHi);
         const double spk = std::min(1.0, std::max(0.0, spOf(std::cos(ph - phiC)))), rq = s.ai + spk * gr, zq = s.z0 + spk * gz;
         const V3 er = s.e1 * std::cos(ph) + s.e2 * std::sin(ph);
         nd.q = V3(s.c.x, s.c.y, 0.0) + er * rq + V3(0.0, 0.0, zq);
         nd.gen = (er * gr + V3(0.0, 0.0, gz)) / gl;
         const V3 dv = c - nd.q;
         const double f2 = dv.Dot(dv);
         nd.f = std::sqrt(f2);
         nd.delta = (R * R - f2) / (R + nd.f);
         nd.n = nd.f > 1e-300 ? dv / nd.f : V3(0.0, 0.0, 1.0);
         nd.W = hw * gw[k % 3] * rq;
         nd.th = ph;
         nd.seg = -1;
      }
      return 1;
   }
   // ---- surface bundle C (static_curves; runs/2026-12-08-surface-bundle/brief.md C, design Q1, D9): an author mesh's curve (coresurfaces.h CurveGroups: faces joined by small folds of
   // one sign) read as a smooth surface through its vertices and their shared normals: per triangle the PN cubic (Vlachos 2001: the control net from the corners and their normals),
   // a group edge on a real edge (a region's, or open) straight (its two edge points on the chord: it meets the region's polygon outline and edge feature exactly); an edge inside the
   // group the PN cubic both patches share (G0). The read: the nearest point over the group's closed surface (each patch's inside by Newton in (u, v) from the flat triangle's foot,
   // each edge by Newton in one variable, each vertex), patches taken nearest box first. Accepted: tangential residual |(q - c) - n n . (q - c)| below 1 nm (kNewtonTol); a Newton that
   // neither converges nor leaves the patch is a failed read (counted: SmoothShape::failed)
   // ---- part G (StaticSurfaceDesign 8 R7; runs/2026-12-08-surface-bundle/brief_ring.md G1): an author curve's exact shape, fitted at load (coresurfaces.h MarkSmoothFaces) and used
   // where every vertex lies on it within the object's float band. kind 0 none, 1 sphere (centre c, radius r), 2 cylinder (axis through c along unit u, radius r), 3 cone (apex c,
   // unit axis u into the nappe the vertices lie on, half angle alpha), 4 torus (centre c, unit axis u, major radius Rm, tube radius r)
   struct ExactShape
   {
      int kind = 0;
      V3 c, u;
      double r = 0.0, Rm = 0.0, alpha = 0.0;
   };
   // part G2: x's signed distance to an exact shape (+ on the side away from the axis or centre; a cone: + outside its nappe; 0 none)
   inline double ExactDist(const ExactShape &e, const V3 &x)
   {
      const V3 v = x - e.c;
      if (e.kind == 1)
         return v.Length() - e.r;
      const double a = v.Dot(e.u), rho = (v - e.u * a).Length();
      if (e.kind == 2)
         return rho - e.r;
      if (e.kind == 3)
         return -a * std::sin(e.alpha) + rho * std::cos(e.alpha);
      if (e.kind == 4)
         return std::sqrt((rho - e.Rm) * (rho - e.Rm) + a * a) - e.r;
      return 0.0;
   }
   struct SmoothShape
   {
      ExactShape ex;                              // part G: the exact shape read inside the group in place of its PN patches (kind 0: none; set only where the group has no border, below)
      std::vector<V3> P, N;                       // the group's vertices (local ids) and their unit normals (oriented to one side)
      std::vector<std::array<int, 3>> tri;        // per patch: its corners (local vertex ids), in the order the net uses (w: 0, u: 1, v: 2)
      std::vector<std::array<V3, 10>> cp;         // per patch: the cubic net b300 b030 b003 b210 b120 b201 b102 b021 b012 b111 (w u v exponents)
      std::vector<std::array<int8_t, 3>> edge;    // per patch edge (0: corners 0-1, v = 0; 1: corners 1-2, w = 0; 2: corners 2-0, u = 0): 0 inside the group (the lower patch owns it, 3 the
                                                  // higher's copy, not read twice), 1 on a region's edge (the region's edge feature reads it), 2 open (no face across: read here)
      std::vector<char> vInside;                  // per vertex: 1 every edge at it inside the group (read here), 0 on its boundary (a region's corner or an open end: read as an edge end)
      std::vector<V3> lo, hi;                     // per patch: its net's box
      mutable std::atomic<long long> failed { 0 };
      SmoothShape() = default;
      SmoothShape(const SmoothShape &x) : ex(x.ex), P(x.P), N(x.N), tri(x.tri), cp(x.cp), edge(x.edge), vInside(x.vInside), lo(x.lo), hi(x.hi), failed(x.failed.load()) { }
      SmoothShape &operator=(const SmoothShape &x)
      {
         ex = x.ex; P = x.P; N = x.N; tri = x.tri; cp = x.cp; edge = x.edge; vInside = x.vInside; lo = x.lo; hi = x.hi; failed = x.failed.load();
         return *this;
      }
   };
   constexpr double kNewtonTol = 1e-9;   // the smooth read's tangential residual (m) under which a Newton foot is accepted
   // the net's 10 points' exponents (i on w, j on u, k on v) and multinomial factors, in SmoothShape::cp order
   inline const int (&SmoothExp())[10][4]
   {
      static const int e[10][4] = { { 3, 0, 0, 1 }, { 0, 3, 0, 1 }, { 0, 0, 3, 1 }, { 2, 1, 0, 3 }, { 1, 2, 0, 3 }, { 2, 0, 1, 3 }, { 1, 0, 2, 3 }, { 0, 2, 1, 3 }, { 0, 1, 2, 3 }, { 1, 1, 1, 6 } };
      return e;
   }
   // the PN net's centre b111 from its six edge points (Vlachos: E + (E - V) / 2); part H1: also after a border's shared cubic replaced two of them
   inline void SmoothNetCentre(const V3 (&p)[3], std::array<V3, 10> &b)
   {
      const V3 E = (b[3] + b[4] + b[5] + b[6] + b[7] + b[8]) / 6.0, Vc = (p[0] + p[1] + p[2]) / 3.0;
      b[9] = E + (E - Vc) * 0.5;      // b111
   }
   // the PN net of a triangle (corners p, unit normals n; straight[e]: edge e straight, its points on the chord)
   inline void SmoothNet(const V3 (&p)[3], const V3 (&n)[3], const bool (&straight)[3], std::array<V3, 10> &b)
   {
      const auto ep = [&](const int i, const int j, const bool st) { return st ? (p[i] * 2.0 + p[j]) / 3.0 : (p[i] * 2.0 + p[j] - n[i] * (p[j] - p[i]).Dot(n[i])) / 3.0; };
      b[0] = p[0];
      b[1] = p[1];
      b[2] = p[2];
      b[3] = ep(0, 1, straight[0]);   // b210
      b[4] = ep(1, 0, straight[0]);   // b120
      b[5] = ep(0, 2, straight[2]);   // b201
      b[6] = ep(2, 0, straight[2]);   // b102
      b[7] = ep(1, 2, straight[1]);   // b021
      b[8] = ep(2, 1, straight[1]);   // b012
      SmoothNetCentre(p, b);
   }
   // the patch at (u, v) (w = 1 - u - v): S and its first and second derivatives
   inline void SmoothEval(const std::array<V3, 10> &b, const double u, const double v, V3 &S, V3 &Su, V3 &Sv, V3 &Suu, V3 &Suv, V3 &Svv)
   {
      const double w = 1.0 - u - v;
      const auto pw = [](const double x, const int e) { return e < 0 ? 0.0 : e == 0 ? 1.0 : e == 1 ? x : e == 2 ? x * x : x * x * x; };
      S = Su = Sv = Suu = Suv = Svv = V3();
      for (int m = 0; m < 10; m++)
      {
         const int i = SmoothExp()[m][0], j = SmoothExp()[m][1], k = SmoothExp()[m][2];
         const double c = SmoothExp()[m][3];
         const double f = c * pw(w, i) * pw(u, j) * pw(v, k);
         const double fu = c * (j * pw(u, j - 1) * pw(w, i) * pw(v, k) - i * pw(w, i - 1) * pw(u, j) * pw(v, k));
         const double fv = c * (k * pw(v, k - 1) * pw(w, i) * pw(u, j) - i * pw(w, i - 1) * pw(u, j) * pw(v, k));
         const double fuu = c * (j * (j - 1) * pw(u, j - 2) * pw(w, i) * pw(v, k) - 2.0 * i * j * pw(w, i - 1) * pw(u, j - 1) * pw(v, k) + i * (i - 1) * pw(w, i - 2) * pw(u, j) * pw(v, k));
         const double fvv = c * (k * (k - 1) * pw(v, k - 2) * pw(w, i) * pw(u, j) - 2.0 * i * k * pw(w, i - 1) * pw(v, k - 1) * pw(u, j) + i * (i - 1) * pw(w, i - 2) * pw(u, j) * pw(v, k));
         const double fuv = c * (j * k * pw(u, j - 1) * pw(v, k - 1) * pw(w, i) - i * j * pw(w, i - 1) * pw(u, j - 1) * pw(v, k) - i * k * pw(w, i - 1) * pw(u, j) * pw(v, k - 1)
                                 + i * (i - 1) * pw(w, i - 2) * pw(u, j) * pw(v, k));
         S = S + b[m] * f;
         Su = Su + b[m] * fu;
         Sv = Sv + b[m] * fv;
         Suu = Suu + b[m] * fuu;
         Suv = Suv + b[m] * fuv;
         Svv = Svv + b[m] * fvv;
      }
   }
   // the smooth read's answer: q the nearest point, f = |c - q|, n (surface -> c), the node's r, t, k2' (D1) and the surface's principal curvatures (k1s across the larger, k2s along t,
   // + convex toward the ball); where: 0 a patch's inside, 1 an edge (sharp across: r = f), 2 a vertex (r = f, t = 0); onBoundary: the nearest point lies on a region's edge or
   // corner (that feature reads it; the group does not press); nf the patch normal there (toward c), for the blend
   struct SmoothFoot
   {
      V3 q, n, t, nf;
      double f = INFINITY, r = 0.0, k2 = 0.0, k1s = 0.0, k2s = 0.0;
      int where = -1;
      bool onBoundary = false;
   };
   // part G1: c's nearest point on an exact shape (the whole analytic surface; the caller decides that it lies inside the group): q, f = |c - q|, n = (c - q) / f, nf the surface
   // normal on c's side (= n), the principal curvatures (+ convex toward the ball, k1s the larger |k|, k2s the other along t; an umbilic t = 0), r = f + 1/k1s (0: k1s = 0), k2 =
   // k2s / (1 + f k2s) (BarNode's forms, as the PN inside's). False: c on the shape's axis or centre (no unique nearest point) or the cone's apex side
   inline bool ExactFootOf(const ExactShape &e, const V3 &c, SmoothFoot &o)
   {
      const double kTiny = 1e-12;
      V3 q, tA, tB;   // (the foot, the directions of the curvatures kA, kB)
      double kA = 0.0, kB = 0.0;   // (signed for an outward normal: + where the ball is outside, so convex)
      bool umb = false;
      if (e.kind == 1)
      {
         const V3 v = c - e.c;
         const double L = v.Length();
         if (!(L > kTiny))
            return false;
         q = e.c + v * (e.r / L);
         kA = kB = (L >= e.r ? 1.0 : -1.0) / e.r;
         umb = true;
      }
      else if (e.kind == 2 || e.kind == 4)
      {
         const V3 v = c - e.c;
         const double a = v.Dot(e.u);
         const V3 w = v - e.u * a;
         const double rho = w.Length();
         if (!(rho > kTiny))
            return false;
         const V3 wh = w / rho;
         if (e.kind == 2)
         {
            q = e.c + e.u * a + wh * e.r;
            kA = (rho >= e.r ? 1.0 : -1.0) / e.r;   // (across, about the axis)
            tA = e.u.Cross(wh);
            tB = e.u;   // (along the axis: straight)
         }
         else
         {
            const V3 m = e.c + wh * e.Rm, d = c - m;
            const double L = d.Length();
            if (!(L > kTiny))
               return false;
            const V3 dh = d / L;
            q = m + dh * e.r;
            const double sg = L >= e.r ? 1.0 : -1.0, cth = dh.Dot(wh), rq = e.Rm + e.r * cth;
            kA = sg / e.r;   // (the tube's meridian)
            kB = std::abs(rq) > kTiny ? sg * cth / rq : 0.0;   // (the parallel: Meusnier, its circle of radius rq with the normal at cos theta to its plane's)
            tB = e.u.Cross(wh);
            tA = dh.Cross(tB);
         }
      }
      else if (e.kind == 3)
      {
         const V3 v = c - e.c;
         const double a = v.Dot(e.u);
         const V3 w = v - e.u * a;
         const double rho = w.Length(), ca = std::cos(e.alpha), sa = std::sin(e.alpha), sgen = a * ca + rho * sa;
         if (!(rho > kTiny) || !(sgen > kTiny))
            return false;
         const V3 wh = w / rho, g = e.u * ca + wh * sa;   // (the generator through c's azimuth)
         q = e.c + g * sgen;
         const double rq = sgen * sa, sd = -a * sa + rho * ca;   // (the foot's parallel radius; c's signed distance, + outside)
         kB = rq > kTiny ? (sd >= 0.0 ? 1.0 : -1.0) * ca / rq : 0.0;   // (the parallel)
         tA = g;   // (along the generator: straight)
         kA = 0.0;
         tB = e.u.Cross(wh);
         std::swap(kA, kB);   // (kA the curved one, across the generator; tA its direction)
         std::swap(tA, tB);
      }
      else
         return false;
      const V3 dv = c - q;
      o = SmoothFoot();
      o.q = q;
      o.f = dv.Length();
      if (!(o.f > kTiny))
         return false;
      o.n = dv / o.f;
      o.nf = o.n;
      o.where = 0;
      const bool aFirst = std::abs(kA) >= std::abs(kB);
      o.k1s = aFirst ? kA : kB;
      o.k2s = aFirst ? kB : kA;
      o.r = std::abs(o.k1s) > 0.0 ? o.f + 1.0 / o.k1s : 0.0;
      if (!umb && std::abs(o.k1s - o.k2s) > 1e-9 * std::max(std::abs(o.k1s), 1e-3))
      {
         const V3 t = aFirst ? tB : tA;
         const double tl = t.Length();
         if (tl > 0.0)
         {
            o.t = t / tl;
            o.k2 = o.k2s / (1.0 + o.f * o.k2s);
         }
      }
      return true;
   }
   // the nearest point of the group's closed surface to c (patches nearest box first; one whose box lies farther than the best so far is skipped). False: no patch
   inline bool SmoothFootOf(const SmoothShape &s, const V3 &c, SmoothFoot &o)
   {
      o = SmoothFoot();
      const int np = (int)s.tri.size();
      if (np == 0)
         return false;
      thread_local std::vector<std::pair<double, int>> ord;
      ord.clear();
      for (int p = 0; p < np; p++)
      {
         const V3 &l = s.lo[p], &h = s.hi[p];
         const double dx = std::max({ l.x - c.x, 0.0, c.x - h.x }), dy = std::max({ l.y - c.y, 0.0, c.y - h.y }), dz = std::max({ l.z - c.z, 0.0, c.z - h.z });
         ord.emplace_back(dx * dx + dy * dy + dz * dz, p);
      }
      std::sort(ord.begin(), ord.end());
      double best2 = INFINITY;
      int bp = -1, bwhere = -1, bedge = -1, bvert = -1;
      double bu = 0.0, bv = 0.0;
      const auto take = [&](const V3 &q, const int p, const int where, const int e, const int vtx, const double u, const double v) {
         const double d2 = (q - c).Dot(q - c);
         if (d2 < best2)
         {
            best2 = d2;
            bp = p;
            bwhere = where;
            bedge = e;
            bvert = vtx;
            bu = u;
            bv = v;
         }
      };
      for (const auto &[bd2, p] : ord)
      {
         if (bd2 >= best2)
            break;
         const std::array<V3, 10> &b = s.cp[p];
         V3 S, Su, Sv, Suu, Suv, Svv;
         // its inside: Newton on 1/2 |S - c|^2 from the flat triangle's foot
         {
            const V3 &A = b[0], e1 = b[1] - A, e2 = b[2] - A;
            const double d11 = e1.Dot(e1), d12 = e1.Dot(e2), d22 = e2.Dot(e2), r1 = (c - A).Dot(e1), r2 = (c - A).Dot(e2), det = d11 * d22 - d12 * d12;
            double u = det != 0.0 ? (r1 * d22 - r2 * d12) / det : 1.0 / 3.0, v = det != 0.0 ? (r2 * d11 - r1 * d12) / det : 1.0 / 3.0;
            bool ok = false, out = false;
            for (int it = 0; it < 16 && !ok && !out; it++)
            {
               SmoothEval(b, u, v, S, Su, Sv, Suu, Suv, Svv);
               const V3 dq = S - c;
               V3 nn = Su.Cross(Sv);
               const double nl = nn.Length();
               if (nl > 0.0 && (dq - nn * (dq.Dot(nn) / (nl * nl))).Length() < kNewtonTol)
               {
                  ok = true;
                  break;
               }
               const double g1 = dq.Dot(Su), g2 = dq.Dot(Sv), h11 = Su.Dot(Su) + dq.Dot(Suu), h12 = Su.Dot(Sv) + dq.Dot(Suv), h22 = Sv.Dot(Sv) + dq.Dot(Svv), hd = h11 * h22 - h12 * h12;
               if (!(std::abs(hd) > 0.0))
                  break;
               u -= (g1 * h22 - g2 * h12) / hd;
               v -= (g2 * h11 - g1 * h12) / hd;
               out = u < -0.5 || v < -0.5 || u + v > 1.5;   // (left the patch far: its foot lies on another piece)
            }
            if (ok)
            {
               if (u >= 0.0 && v >= 0.0 && u + v <= 1.0)
                  take(S, p, 0, -1, -1, u, v);
            }
            else if (!out)
               s.failed.fetch_add(1);
         }
         // its edges (each once: a shared inside edge by its lower patch), by Newton in one variable; then its corners
         for (int e = 0; e < 3; e++)
         {
            if (s.edge[p][e] == 3)
               continue;
            const auto uvOf = [e](const double t, double &u, double &v) { if (e == 0) { u = t; v = 0.0; } else if (e == 1) { u = 1.0 - t; v = t; } else { u = 0.0; v = 1.0 - t; } };
            double t = 0.5;
            bool ok = false;
            for (int it = 0; it < 16 && !ok; it++)
            {
               double u, v;
               uvOf(t, u, v);
               SmoothEval(b, u, v, S, Su, Sv, Suu, Suv, Svv);
               const V3 C1 = e == 0 ? Su : e == 1 ? Sv - Su : Sv * -1.0, C2 = e == 0 ? Suu : e == 1 ? Suu - Suv * 2.0 + Svv : Svv;
               const V3 dq = S - c;
               const double g = dq.Dot(C1), h = C1.Dot(C1) + dq.Dot(C2), cl = C1.Length();
               if (cl > 0.0 && std::abs(g) / cl < kNewtonTol)
               {
                  ok = true;
                  break;
               }
               if (!(h > 0.0))
                  break;   // (no minimum along it from here: its ends decide)
               t -= g / h;
               if (t < -0.5 || t > 1.5)
                  break;
            }
            if (ok && t > 0.0 && t < 1.0)
            {
               double u, v;
               uvOf(t, u, v);
               take(S, p, 1, e, -1, u, v);
            }
         }
         for (int k = 0; k < 3; k++)
            take(b[k], p, 2, -1, s.tri[p][k], k == 1 ? 1.0 : 0.0, k == 2 ? 1.0 : 0.0);
      }
      if (bp < 0)
         return false;
      const std::array<V3, 10> &b = s.cp[bp];
      V3 S, Su, Sv, Suu, Suv, Svv;
      SmoothEval(b, bu, bv, S, Su, Sv, Suu, Suv, Svv);
      o.q = bwhere == 2 ? s.P[bvert] : S;
      const V3 dv = c - o.q;
      o.f = dv.Length();
      if (!(o.f > 1e-12))
         return false;
      o.n = dv / o.f;
      V3 nn = Su.Cross(Sv);
      const double nl = nn.Length();
      o.nf = nl > 0.0 ? nn / nl : o.n;
      if (o.nf.Dot(o.n) < 0.0)
         o.nf = o.nf * -1.0;
      o.where = bwhere;
      if (bwhere == 0 && s.ex.kind > 0)   // part G1: the exact shape inside the group (the PN patch only placed the foot inside it); its read fails: the PN's below
      {
         SmoothFoot ef;
         if (ExactFootOf(s.ex, c, ef))
         {
            o = ef;
            return true;
         }
      }
      if (bwhere == 0)   // the inside: the principal curvatures from the shape operator (II against I), + convex toward the ball: k = -kappa(n)
      {
         const double E = Su.Dot(Su), F = Su.Dot(Sv), G = Sv.Dot(Sv), L = Suu.Dot(o.n), M = Suv.Dot(o.n), Nn = Svv.Dot(o.n);
         const double a2 = E * G - F * F, a1 = -(E * Nn + G * L - 2.0 * F * M), a0 = L * Nn - M * M, disc = std::sqrt(std::max(0.0, a1 * a1 - 4.0 * a2 * a0));
         const double ka = a2 > 0.0 ? (-a1 + disc) / (2.0 * a2) : 0.0, kb = a2 > 0.0 ? (-a1 - disc) / (2.0 * a2) : 0.0;   // (kappa: det(II - kappa I) = 0)
         // k1 the larger |k| (r = f + 1/k1 across, finite), k2 the other along t (its direction: the kernel (x, y) of [[L - kE, M - kF], [M - kF, N - kG]] at its kappa, the
         // tangent x Su + y Sv; (M - kF, -(L - kE)) or (N - kG, -(M - kF)), the longer). An umbilic (k1 = k2, a sphere's): t = 0, (I - n n) / r takes every direction
         const bool aFirst = std::abs(ka) >= std::abs(kb);
         const double k1 = aFirst ? -ka : -kb, k2 = aFirst ? -kb : -ka, kap2 = aFirst ? kb : ka;
         o.k1s = k1;
         o.k2s = k2;
         o.r = std::abs(k1) > 0.0 ? o.f + 1.0 / k1 : 0.0;
         if (std::abs(k1 - k2) > 1e-9 * std::max(std::abs(k1), 1e-3))
         {
            const double x1 = M - kap2 * F, y1 = -(L - kap2 * E), x2 = Nn - kap2 * G, y2 = -(M - kap2 * F);
            const V3 t = std::abs(x1) + std::abs(y1) >= std::abs(x2) + std::abs(y2) ? Su * x1 + Sv * y1 : Su * x2 + Sv * y2;
            const double tl = t.Length();
            if (tl > 0.0)
            {
               o.t = t / tl;
               o.k2 = k2 / (1.0 + o.f * k2);
            }
         }
      }
      else if (bwhere == 1)   // an edge: sharp across (r = f), along it the curve's curvature (D1): k2 = -kappa (n . N), k2' = k2 / (1 + f k2)
      {
         const int e = bedge;
         const V3 C1 = e == 0 ? Su : e == 1 ? Sv - Su : Sv * -1.0, C2 = e == 0 ? Suu : e == 1 ? Suu - Suv * 2.0 + Svv : Svv;
         const double cl = C1.Length();
         o.r = o.f;
         if (cl > 0.0)
         {
            o.t = C1 / cl;
            const V3 acc = (C2 - o.t * C2.Dot(o.t)) / (cl * cl);   // (kappa N)
            o.k2s = -acc.Dot(o.n);
            o.k2 = o.k2s / (1.0 + o.f * o.k2s);
         }
         o.onBoundary = s.edge[bp][e] == 1;
      }
      else
      {
         o.r = o.f;
         o.onBoundary = !s.vInside[bvert];
         const V3 &vn = s.N[bvert];
         o.nf = vn.Dot(o.n) < 0.0 ? vn * -1.0 : vn;
      }
      return true;
   }
   inline V3 SmoothNearest(const SmoothShape &s, const V3 &c)   // the nearest point (PieceGeo kind 7); none: the first vertex
   {
      SmoothFoot f;
      return SmoothFootOf(s, c, f) ? f.q : (s.P.empty() ? c : s.P[0]);
   }
   struct RegionShape;
   struct PieceGeo
   {
      int kind = 0;
      V3 a, b;
      V3 c;   // level_stiffness (fault B2): kind 3, a mesh face's own triangle a-b-c (PieceData only; its depth elsewhere from its closest point, ClosestOnTriangle)
      const RegionShape *reg = nullptr;   // static features piece 4: kind 4, a flat region (PieceData only): its nearest point RegionNearest (the plane's foot inside the outline, else the outline's nearest point)
                                          // piece 5a: kind 5, a groove's cylinder (piece and patch): a its axis point, b its unit axis times its radius; nearest point GrooveNearest
      const CurveShape *cur = nullptr;    // surface bundle B: kind 6, a curved feature (piece and patch): its nearest point CurveNearest
      const SmoothShape *smooth = nullptr;   // surface bundle C: kind 7, an author curve's smooth surface (piece and patch): its nearest point SmoothNearest
   };
   // level_stiffness (B-lin, plan 2.4b): one pressed piece beside its id: its depth (as a probe's delta), its normal (the depth's gradient direction), its own
   // signed geometry (PieceGeo, as above for the piece itself; a mesh face: kind 3, its triangle) and its two neighbours in the merge tree (static from the ids: a mesh edge -(1 + 3 t + e) joins faces t and
   // nb[t][e]; a tube segment i joins joints -(i + 1), -(i + 2); a joint -(j + 1) joins segments j - 1 and j (a ring's joint 0: n - 2 and 0); kNoPiece none, a face has none)
   struct PieceData
   {
      double d = -1.0;
      V3 n;
      PieceGeo g;
      int nbA = 0x7fffffff, nbB = 0x7fffffff;
      int nbC = 0x7fffffff, nbD = 0x7fffffff;   // a tube joint: the joints before and after it (through segments nbA, nbB); MergeBars links two pressed ones when that segment has no pressed foot
   };
   struct PatchPieceList
   {
      std::vector<int> off, id;
      std::vector<PieceGeo> geo;
      std::vector<PieceData> pd;   // level_stiffness: per id (parallel to id)
      void Clear() { off.assign(1, 0); id.clear(); geo.clear(); pd.clear(); }
      void One(const int piece, const double d, const V3 &n)   // the probe's nearest piece alone (d raw, n its normal)
      {
         Clear();
         if (piece != kNoPiece)
         {
            id.push_back(piece);
            PieceData p;
            p.d = d;
            p.n = n;
            pd.push_back(p);
         }
         off.push_back((int)id.size());
         geo.push_back(PieceGeo());
      }
      static constexpr int kNoPiece = 0x7fffffff;
   };
   // patch_friction (plan 2.1): one piece's memory, its patch's shear stretch and rolling and twist angles at the last accepted step's end
   struct PieceMem
   {
      int id;
      V3 xi;
      RollAngle ra;
      double kt = 0.0, kr = 0.0, kw = 0.0;   // plan 2.4's memory rule: its group's end stiffness the stretch and angles were stored at (shear, rolling, twist), 0 none
      int sg = -1;                           // that group's index at that step (the pieces of one stored group share it)
   };
   // patch_friction (plan 3.6): the ridge arrival's input, the item's step-start probe (the group step's Hit, valid while its positions are): its patches' pieces (off, id) and its
   // level form's passes and peaks (PeakTerm); a copy the caller fills (thread-local, capacity reused)
   struct RidgeStart
   {
      PatchPieceList pieces;
      std::vector<PeakTerm> passes;
   };
   // step pieces (runs/2026-11-22-ringcap design 2.4, 2.7): one entry of a static surface's step-start lookup for the shared step rule: another convex piece in reach, or a ridge
   struct StepPiece
   {
      double d;      // its depth (> 0 pressed, < 0 the gap): a piece's R (+ a tube's radius) - distance; a ridge's the pass's depth or the edge's gap
      V3 n;          // its normal (surface -> ball centre): the closing speed is -v . n
   };
   // link_windows (rule T, to-do 1.33; runs/2026-11-23-link-rule brief_code.md, rule_t.py): one link of a static surface pressed during the step's straight move c(t) = c0 + t (c1 - c0):
   // the pieces it joins (ids as the probe's: face t, tube segment i, tube joint -(j + 1)) and the part of the move [t0, t1] (0 <= t0 <= t1 <= 1) where it is within reach of the centre
   struct LinkWindow
   {
      int a, b;
      double t0, t1;
   };
   // VPX_PATCH_CHECK=1 (diagnostics, read once): cut B's pressed faces from the probe's hits are also compared with each face probed alone (BarsTriangles): [0] shortcut calls
   // compared, [1] calls whose pressed set differs; logged on the patch check's totals line
   inline bool PatchCheckEnv()
   {
      static const bool on = [] { const char *e = std::getenv("VPX_PATCH_CHECK"); return e != nullptr && e[0] == '1'; }();
      return on;
   }
   inline std::atomic<long long> *CutBCheck()   // [2] calls whose listed pieces (faces and pressed shared edges) give more than one peak through MergeBars: the shortcut fell back to the full law (always counted)
   {
      static std::atomic<long long> c[3] { { 0 }, { 0 }, { 0 } };
      return c;
   }
   // VPX_PATCH_CHECK=1 (diagnostics): the friction groups' held spring energy at a step's start (as Eval's friction block takes it) against the item's book energy there
   // (Group::Energy's ShearE + rolling terms): [0] attempts compared, [1] |difference| > 1e-12 J, [2] book per-step rises > 1e-9 J (VPX_GROUP_BOOK_STEPS); on the patch check's line
   inline std::atomic<long long> *HeldCheck()
   {
      static std::atomic<long long> c[6] { { 0 }, { 0 }, { 0 }, { 0 }, { 0 }, { 0 } };   // [4] B-lin lev1 checked, [5] lev1 vs the end probe's level form, rel > 1e-12   // [3] kind C: a group's start stiffness k0 differs from its stored ks (relative > 1e-9)
      return c;
   }
   inline PatchPieceList &PatchPieces()
   {
      thread_local PatchPieceList v;
      return v;
   }
   // MergeBars' node -> its patch (entry in patches; -1 none), written when patches is asked for
   inline std::vector<int> &NodePatch()
   {
      thread_local std::vector<int> v;
      return v;
   }
   // level_stiffness (B2): a mesh face's own geometry, its triangle (kind 3)
   inline PieceGeo FaceGeo(const SurfaceTri &t)
   {
      PieceGeo g;
      g.kind = 3;
      g.a = t.a;
      g.b = t.b;
      g.c = t.c;
      return g;
   }
   // the pieces of each patch from MergeBars' NodePatch (np patches) and each node's piece id
   inline void FillPatchPieces(const std::vector<int> &nodePiece, const std::vector<PieceData> &nodePd, const int np)
   {
      PatchPieceList &pl = PatchPieces();
      const std::vector<int> &npch = NodePatch();
      pl.off.assign(np + 1, 0);
      pl.id.clear();
      pl.geo.clear();
      pl.pd.clear();
      for (int p = 0; p < np; p++)
      {
         for (size_t x = 0; x < nodePiece.size(); x++)
            if (npch[x] == p)
            {
               pl.id.push_back(nodePiece[x]);
               pl.pd.push_back(nodePd[x]);
            }
         pl.off[p + 1] = (int)pl.id.size();
      }
   }
   // one patch holding every node (one peak, or several peaks in one patch)
   inline void AllPatchPieces(const std::vector<int> &nodePiece, const std::vector<PieceData> &nodePd)
   {
      PatchPieceList &pl = PatchPieces();
      pl.Clear();
      pl.id.assign(nodePiece.begin(), nodePiece.end());
      pl.pd.assign(nodePd.begin(), nodePd.end());
      pl.off.push_back((int)pl.id.size());
   }
   // the deepest of the nodes (MergeBars' order: depth, then index)
   inline int DeepestNode(const std::vector<BarNode> &nodes)
   {
      int best = -1;
      for (int x = 0; x < (int)nodes.size(); x++)
         if (best < 0 || nodes[x].d > nodes[best].d)
            best = x;
      return best;
   }

   // patch_contacts (runs/2026-11-22-per-peak plan 3.1): one pressed patch (a merge tree's root: every piece joined to it by a path that stays pressed), its own fold sum over its own
   // peaks (pass terms included) and its deepest node (the root)
   struct PatchSum
   {
      FoldSum sum;
      int deep = -1;
   };

   // nodes: the pieces pressing the ball (d > 0); adj: pairs of nodes that touch on the surface. Returns the number of peaks; sum holds their s25 and g.
   // patches (optional): one entry per patch, in the order of its first peak; sum itself is unchanged (the same additions in the same order).
   inline int MergeBars(const std::vector<BarNode> &nodes, const std::vector<std::pair<int, int>> &adj, FoldSum &sum, std::vector<PatchSum> *patches = nullptr)
   {
      const int m = (int)nodes.size();
      thread_local std::vector<int> ord, parent, peak, first, nbr, fill;   // scratch kept per thread: capacity reused, no heap use per call
      ord.resize(m);
      parent.resize(m);
      peak.resize(m);
      first.assign(m + 1, 0);
      nbr.resize(adj.size() * 2);
      for (int i = 0; i < m; i++)
         ord[i] = parent[i] = peak[i] = i;
      std::sort(ord.begin(), ord.end(), [&](const int a, const int b) {
         if (nodes[a].d != nodes[b].d)
            return nodes[a].d > nodes[b].d;
         return nodes[a].order != nodes[b].order ? nodes[a].order < nodes[b].order : a < b;
      });
      for (const auto &e : adj)
      {
         first[e.first + 1]++;
         first[e.second + 1]++;
      }
      for (int i = 0; i < m; i++)
         first[i + 1] += first[i];
      {
         fill.assign(first.begin(), first.end() - 1);
         for (const auto &e : adj)
         {
            nbr[fill[e.first]++] = e.second;
            nbr[fill[e.second]++] = e.first;
         }
      }
      thread_local std::vector<char> on, passed;
      on.assign(m, 0);
      passed.assign(m, 0);
      const auto find = [&](int x) { while (parent[x] != x) x = parent[x] = parent[parent[x]]; return x; };
      thread_local std::vector<double> pass;
      thread_local std::vector<V3> passN;
      pass.assign(m, 0.0);
      passN.assign(m, V3());
      thread_local std::vector<double> passR;   // peak_slope: the pass node's turning distance
      passR.assign(m, 0.0);
      thread_local std::vector<V3> passT;   // its line axis (C4)
      passT.assign(m, V3());
      thread_local std::vector<double> passK2;   // static_curves: its curvature along the axis
      passK2.assign(m, 0.0);
      std::vector<PeakTerm> &terms = PeakTerms();
      terms.clear();
      const auto deeper = [&](const int pa, const int pb) { return nodes[pa].d != nodes[pb].d ? nodes[pa].d > nodes[pb].d : pa < pb; };
      for (const int x : ord)
      {
         on[x] = 1;
         for (int k = first[x]; k < first[x + 1]; k++)
         {
            const int y = nbr[k];
            if (!on[y])
               continue;
            const int rx = find(x), ry = find(y);
            if (rx == ry)
               continue;
            int keep = rx, lose = ry;   // the group whose peak is shallower passes at x
            if (deeper(peak[ry], peak[rx]))
               std::swap(keep, lose);
            const int pl = peak[lose];
            pass[pl] = nodes[x].d;
            passN[pl] = nodes[x].n;
            passR[pl] = nodes[x].r;
            passT[pl] = nodes[x].t;
            passK2[pl] = nodes[x].k2;
            passed[pl] = 1;
            parent[lose] = keep;
         }
      }
      thread_local std::vector<int> slot;   // patch_contacts: root -> its entry in patches, -1 none yet
      if (patches != nullptr)
      {
         patches->clear();
         slot.assign(m, -1);
      }
      int peaks = 0;
      for (int i = 0; i < m; i++)
      {
         if (peak[i] != i || (passed[i] && pass[i] == nodes[i].d))
            continue;   // not a peak (every node starts as its own peak; one that joins at its own depth adds nothing)
         if (!passed[i] && find(i) != i)
            continue;
         const double d = nodes[i].d, d15 = nodes[i].own >= 0 ? d * std::sqrt(d) * OwnTerms()[nodes[i].own].g : d * std::sqrt(d);   // (ring contact: its gradient's length)
         sum.s25 += nodes[i].own >= 0 ? d * d * std::sqrt(d) : d * d15;
         sum.g = sum.g + nodes[i].n * d15;
         terms.push_back({ 1.0, d, nodes[i].r, nodes[i].n, nodes[i].t, nodes[i].k2 });
         terms.back().own = nodes[i].own;   // (ring contact: its index into OwnTerms(); -1 every other node)
         if (passed[i] && pass[i] > 0.0)
         {
            const double p = pass[i], p15 = p * std::sqrt(p);
            sum.s25 -= p * p15;
            sum.g = sum.g - passN[i] * p15;
            terms.push_back({ -1.0, p, passR[i], passN[i], passT[i], passK2[i] });
         }
         if (patches != nullptr)   // the same terms into the peak's own patch (a root is its group's deepest node: the deeper group always keeps its root)
         {
            const int r = find(i);
            if (slot[r] < 0)
            {
               slot[r] = (int)patches->size();
               patches->push_back(PatchSum());
               patches->back().deep = r;
            }
            FoldSum &ps = (*patches)[slot[r]].sum;
            ps.s25 += nodes[i].own >= 0 ? d * d * std::sqrt(d) : d * d15;
            ps.g = ps.g + nodes[i].n * d15;
            if (passed[i] && pass[i] > 0.0)
            {
               const double p = pass[i], p15 = p * std::sqrt(p);
               ps.s25 -= p * p15;
               ps.g = ps.g - passN[i] * p15;
            }
         }
         peaks++;
      }
      if (patches != nullptr)   // patch_friction: each node's patch
      {
         std::vector<int> &np = NodePatch();
         np.resize(m);
         for (int x = 0; x < m; x++)
            np[x] = slot[find(x)];
      }
      OnePeak() = peaks == 1 && terms.size() == 1 ? terms[0] : PeakTerm { 0.0, 0.0, 0.0, V3(), V3(), 0.0 };   // (push_average: the one peak's geometry)
      if (peaks <= 1)
         terms.clear();   // one peak: today's slope, no list
      return peaks;
   }

   // The nearest point of segment p0 -> p1 (the ends exactly at a clamp, so two pieces that meet at a corner report the same bits there)
   inline V3 SegNearest(const V3 &p0, const V3 &p1, const V3 &c)
   {
      const V3 t = p1 - p0;
      const double L2 = t.Dot(t);
      if (L2 <= 0.0)
         return p0;
      const double s = (c - p0).Dot(t) / L2;
      return s <= 0.0 ? p0 : s >= 1.0 ? p1 : p0 + t * s;
   }
   // static features piece 4 (StaticSurfaceDesign 7.3): a flat region's outline in its plane's 2-D frame (e1, e2), built once at load (coresurfaces.h BuildOutline2D): each outline
   // edge a -> b, loop by loop (holes allowed), from the loop's previous vertex to its vertex; past 16 edges a row index: the y range (widened by kRowPad) cut in as many rows as
   // edges, row k listing the edges whose own y range (widened by kRowPad) meets it, edges rowEdge[rowOff[k] .. rowOff[k + 1]) in edge order (empty: no index, every edge walked).
   // The one copy of the region's 'holds' rule (Holds: the read, the step pieces, the nearest read and the group step's region piece all take it)
   struct Outline2D
   {
      struct Edge
      {
         double ax, ay, bx, by;
      };
      // the closed test's tolerance (1e-12 m in the plane), squared: a point within it of an outline edge is on the outline; the pad that widens each edge's y range in the row
      // index (any point within the tolerance of an edge lies inside its padded range, rounding included: the index never leaves out an edge that can hold or cross the row)
      static constexpr double kOn2 = 1e-24, kRowPad = 1e-9;
      std::vector<Edge> e;
      std::vector<int> rowOff, rowEdge;
      double rowY0 = 0.0, rowInvH = 0.0;
      int RowOf(const double y) const
      {
         const int rows = (int)rowOff.size() - 1;
         const double t = std::floor((y - rowY0) * rowInvH);
         return t < 0.0 ? 0 : t >= (double)(rows - 1) ? rows - 1 : (int)t;
      }
      void Index()   // the row index over e (at load; none for 16 edges or fewer)
      {
         rowOff.clear();
         rowEdge.clear();
         const int n = (int)e.size();
         if (n <= 16)
            return;
         double y0 = INFINITY, y1 = -INFINITY;
         for (const Edge &E : e)
         {
            y0 = std::min(y0, std::min(E.ay, E.by));
            y1 = std::max(y1, std::max(E.ay, E.by));
         }
         y0 -= kRowPad;
         y1 += kRowPad;
         rowY0 = y0;
         rowInvH = (double)n / (y1 - y0);   // (n rows)
         rowOff.assign(n + 1, 0);
         for (int pass = 0; pass < 2; pass++)   // count, then fill
         {
            std::vector<int> at(rowOff.begin(), rowOff.end() - 1);
            for (int k = 0; k < n; k++)
            {
               const Edge &E = e[k];
               const int r0 = RowOf(std::min(E.ay, E.by) - kRowPad), r1 = RowOf(std::max(E.ay, E.by) + kRowPad);
               for (int r = r0; r <= r1; r++)
                  if (pass == 0)
                     rowOff[r + 1]++;
                  else
                     rowEdge[at[r]++] = k;
            }
            if (pass == 0)
            {
               for (int r = 0; r < n; r++)
                  rowOff[r + 1] += rowOff[r];
               rowEdge.assign(rowOff[n], 0);
            }
         }
      }
      // the region holds the point (qx, qy) of its plane (closed: on the outline counts as inside, by squared distance): even-odd over the edges; with a row index only the edges
      // of its row (an edge out of it can neither cross the row nor come within the tolerance)
      bool Holds(const double qx, const double qy) const
      {
         const Edge *const ed = e.data();
         const int *ix = nullptr;
         int n = (int)e.size();
         if (!rowOff.empty())
         {
            const int r = RowOf(qy);
            ix = rowEdge.data() + rowOff[r];
            n = rowOff[r + 1] - rowOff[r];
         }
         bool in = false;
         for (int k = 0; k < n; k++)
         {
            const Edge &E = ix != nullptr ? ed[ix[k]] : ed[k];
            const double ax = E.ax, ay = E.ay, bx = E.bx, by = E.by;
            const double dx = bx - ax, dy = by - ay, l2 = dx * dx + dy * dy;
            const double s = l2 > 0.0 ? std::clamp(((qx - ax) * dx + (qy - ay) * dy) / l2, 0.0, 1.0) : 0.0;
            const double ex = qx - (ax + dx * s), ey = qy - (ay + dy * s);
            if (ex * ex + ey * ey <= kOn2)
               return true;   // on the outline
            if ((ay > qy) != (by > qy) && qx < ax + (qy - ay) * dx / dy)
               in = !in;
         }
         return in;
      }
      // the outline's nearest point (x, y) to (qx, qy), by squared distance over every edge (the first of equal ones)
      void Nearest(const double qx, const double qy, double &x, double &y) const
      {
         double best = INFINITY;
         x = qx;
         y = qy;
         for (const Edge &E : e)
         {
            const double dx = E.bx - E.ax, dy = E.by - E.ay, l2 = dx * dx + dy * dy;
            const double s = l2 > 0.0 ? std::clamp(((qx - E.ax) * dx + (qy - E.ay) * dy) / l2, 0.0, 1.0) : 0.0;
            const double px = E.ax + dx * s, py = E.ay + dy * s, d2 = (qx - px) * (qx - px) + (qy - py) * (qy - py);
            if (d2 < best)
            {
               best = d2;
               x = px;
               y = py;
            }
         }
      }
   };
   // static features piece 4: a flat region's plain geometry (coresurfaces.h Region, built once at load, kept for the table): its plane n . x = d, its 2-D frame e1, e2 (with n
   // orthonormal: Basis) and its stored 2-D outline
   struct RegionShape
   {
      V3 n, e1, e2;
      double d = 0.0;
      const Outline2D *out = nullptr;
      const std::vector<const CurveShape *> *over = nullptr;   // surface bundle B: the cut's top rims on its outline (coresurfaces.h Region::over; CurveDecides): within one's band the true circle decides
   };
   // piece 5a: a groove's cylinder (PieceGeo kind 5: a0 a point of its axis, uR its unit axis times its radius Rg): the surface point toward c, f + (c - f) Rg / rho (f c's foot on
   // the axis, rho = |c - f|; on the axis: f + Rg along any normal, none chosen: f itself). Its held range is the read's (CoreSurf::GrooveFeat), not tested here
   inline V3 GrooveNearest(const V3 &a0, const V3 &uR, const V3 &c)
   {
      const double Rg = uR.Length();
      if (!(Rg > 0.0))
         return a0;
      const V3 u = uR / Rg, f = a0 + u * (c - a0).Dot(u), r = c - f;
      const double rho = r.Length();
      return rho > 1e-12 ? f + r * (Rg / rho) : f;
   }
   // a region's nearest point to c, closed form on the region's own geometry (a plane polygon): c's foot on the plane where the region holds c's projection (Outline2D::Holds, the
   // read's rule), else the outline's nearest point in the plane (the foot being outside the region), so the two meet on the outline
   inline V3 RegionNearest(const RegionShape &r, const V3 &c)
   {
      const double qx = c.Dot(r.e1), qy = c.Dot(r.e2), h = r.n.Dot(c) - r.d;
      if (r.over != nullptr)   // surface bundle B: within a top rim's band the true circle decides (CurveDecides, the read's rule): its foot, else the circle's nearest point in the plane
         for (const CurveShape *s : *r.over)
            if (bool holds; CurveDecides(*s, c, holds))
               return holds ? c - r.n * h : CurveNearest(*s, c);
      if (r.out->Holds(qx, qy))
         return c - r.n * h;
      double x, y;
      r.out->Nearest(qx, qy, x, y);
      return c - r.e1 * (qx - x) - r.e2 * (qy - y) - r.n * h;
   }

   // link_windows (rule T; runs/2026-11-23-link-rule rule_t.py win_seg, win_pt): the window [t0, t1] of t in [0, 1] where the centre c0 + t m is within r of the segment p -> q (of the
   // point p), closed form: the squared distance is a quadratic in t on each region (the foot inside, the end p, the end q), the distance is convex in t so the window is one interval.
   // False: none. A crossing the roots miss at a region's border (rounding) is found by bisection on the distance (both ends known on opposite sides of r)
   inline int LinkQuadRoots(const double a, const double b, const double c, const double aMin, double *r)
   {
      if (a <= aMin)   // (the move along the region's level lines: no crossing inside it; its ends are tested apart)
         return 0;
      const double D = b * b - 4.0 * a * c;
      if (D < 0.0)
         return 0;
      const double s = std::sqrt(D);
      r[0] = (-b - s) / (2.0 * a);
      r[1] = (-b + s) / (2.0 * a);
      return 2;
   }
   template <class Dist> inline bool LinkWinFinish(const Dist &dist, const double r, const double *cand, const int nc, double &t0, double &t1)
   {
      const bool in0 = dist(0.0) < r, in1 = dist(1.0) < r;
      double lo = 2.0, hi = -1.0;
      for (int i = 0; i < nc; i++)
      {
         lo = std::min(lo, cand[i]);
         hi = std::max(hi, cand[i]);
      }
      if (nc == 0 && !in0 && !in1)
         return false;
      const auto bisect = [&](double a, double b) {   // dist(a) < r <= dist(b) or the reverse: the crossing
         const bool ina = dist(a) < r;
         for (int it = 0; it < 60; it++)
         {
            const double m = 0.5 * (a + b);
            ((dist(m) < r) == ina ? a : b) = m;
         }
         return 0.5 * (a + b);
      };
      t0 = in0 ? 0.0 : nc > 0 ? lo : bisect(1.0, 0.0);
      t1 = in1 ? 1.0 : nc > 0 ? hi : bisect(0.0, 1.0);
      return t0 <= t1;
   }
   inline bool LinkWinPt(const V3 &c0, const V3 &m, const V3 &p, const double r, double &t0, double &t1)
   {
      const V3 w = c0 - p;
      const double mm = m.Dot(m);
      double rt[2], cand[2];
      int nc = 0;
      const int n = LinkQuadRoots(mm, 2.0 * w.Dot(m), w.Dot(w) - r * r, 0.0, rt);
      for (int i = 0; i < n; i++)
         if (rt[i] >= 0.0 && rt[i] <= 1.0)
            cand[nc++] = rt[i];
      return LinkWinFinish([&](const double t) { return (w + m * t).Length(); }, r, cand, nc, t0, t1);
   }
   inline bool LinkWinSeg(const V3 &c0, const V3 &m, const V3 &p, const V3 &q, const double r, double &t0, double &t1)
   {
      const V3 u = q - p;
      const double L2 = u.Dot(u);
      if (L2 <= 0.0)
         return LinkWinPt(c0, m, p, r, t0, t1);
      const V3 w0 = c0 - p, w1 = c0 - q;
      const double mu = m.Dot(u), w0u = w0.Dot(u), mm = m.Dot(m), aMin = 1e-12 * mm;
      const auto sOf = [&](const double t) { return (w0u + t * mu) / L2; };
      double rt[2], cand[6];
      int nc = 0;
      int n = LinkQuadRoots(mm - mu * mu / L2, 2.0 * (w0.Dot(m) - w0u * mu / L2), w0.Dot(w0) - w0u * w0u / L2 - r * r, aMin, rt);   // the foot inside
      for (int i = 0; i < n; i++)
         if (rt[i] >= 0.0 && rt[i] <= 1.0 && sOf(rt[i]) >= 0.0 && sOf(rt[i]) <= 1.0)
            cand[nc++] = rt[i];
      n = LinkQuadRoots(mm, 2.0 * w0.Dot(m), w0.Dot(w0) - r * r, 0.0, rt);   // the end p
      for (int i = 0; i < n; i++)
         if (rt[i] >= 0.0 && rt[i] <= 1.0 && sOf(rt[i]) <= 0.0)
            cand[nc++] = rt[i];
      n = LinkQuadRoots(mm, 2.0 * w1.Dot(m), w1.Dot(w1) - r * r, 0.0, rt);   // the end q
      for (int i = 0; i < n; i++)
         if (rt[i] >= 0.0 && rt[i] <= 1.0 && sOf(rt[i]) >= 1.0)
            cand[nc++] = rt[i];
      return LinkWinFinish([&](const double t) { const V3 c = c0 + m * t; return (c - SegNearest(p, q, c)).Length(); }, r, cand, nc, t0, t1);
   }

   // A tube (centreline pts, n points; a closed ring repeats its first point at the end, the two are one joint): the pieces are the segments' inside nearest points and the joints.
   // One peak: ProbeTube's result unchanged. More: the level form above, reff and the nearest point kept from the deepest (held reff, piece 2).
   // segs, pr0 (shared_finder P5): the segments to read, in index order, and their probe (ProbeTube's result, given by the caller); null: all, probed here
   inline TubeProbe BarsTube(const BallSI &ball, const V3 *pts, const int n, const double rho, const V3 &c, const TubePre &pre, const std::vector<int> *segs = nullptr,
                             const TubeProbe *pr0 = nullptr, std::vector<TubeProbe> *patchesOut = nullptr)
   {
      TubeProbe pr = pr0 != nullptr ? *pr0 : ProbeTube(ball, pts, n, rho, c, &pre);
      bool pcs = false;   // patch_friction: the patch pieces written (else one() takes the probe's nearest piece)
      const auto one = [&]() {   // patch_contacts: one patch (or none): today's answer is its single entry
         if (patchesOut != nullptr)
         {
            patchesOut->clear();
            patchesOut->push_back(pr);
            if (!pcs)
               PatchPieces().One(pr.overlap && pr.seg >= 0 ? pr.seg : PatchPieceList::kNoPiece, pr.delta, pr.normal);
         }
         return pr;
      };
      if (!pr.overlap || pr.seg < 0 || pr.reff <= 0.0 || pr.delta <= 0.0 || n < 3)
         return one();
      const double S = ball.R + rho;
      const bool ring = pts[0].x == pts[n - 1].x && pts[0].y == pts[n - 1].y && pts[0].z == pts[n - 1].z;
      const int nv = ring ? n - 1 : n;   // joints: point n-1 of a ring is joint 0
      thread_local std::vector<BarNode> nodes;   // scratch kept per thread
      thread_local std::vector<std::pair<int, int>> adj;
      thread_local std::vector<int> jointNode;
      thread_local std::vector<int> nodeSeg;   // patch_contacts: node -> its piece (segment i, or joint j as -(j + 1))
      nodes.clear();
      adj.clear();
      nodeSeg.clear();
      jointNode.assign(nv, -2);   // -2 not looked at, -1 not pressed
      const auto joint = [&](int j) {
         if (j >= nv)
            j = 0;
         if (jointNode[j] == -2)
         {
            const V3 dv = c - pts[j];
            const double dist = dv.Length();
            const double d = S - dist;
            jointNode[j] = -1;
            if (d > 0.0 && dist > 1e-12)
            {
               jointNode[j] = (int)nodes.size();
               nodes.push_back({ d, dv / dist, 1, dist });
               nodeSeg.push_back(-(j + 1));
            }
         }
         return jointNode[j];
      };
      const int cnt = segs != nullptr ? (int)segs->size() : n - 1;
      for (int k = 0; k < cnt; k++)
      {
         const int i = segs != nullptr ? (*segs)[k] : k;
         const V3 dm = c - pre.mid[i];
         const double lim = S + pre.rad[i];
         if (dm.Dot(dm) > lim * lim)
            continue;
         const int j0 = joint(i), j1 = joint(i + 1);
         const double s = pre.L2[i] > 0.0 ? (c - pts[i]).Dot(pre.t[i]) / pre.L2[i] : 0.0;
         if (s > 0.0 && s < 1.0)
         {
            const V3 dv = c - (pts[i] + pre.t[i] * s);
            const double dist = dv.Length();
            const double d = S - dist;
            if (d > 0.0 && dist > 1e-12)
            {
               const int k = (int)nodes.size();
               nodes.push_back({ d, dv / dist, 0, dist, pre.t[i] * (1.0 / std::sqrt(pre.L2[i])) });
               nodeSeg.push_back(i);
               if (j0 >= 0)
                  adj.emplace_back(k, j0);
               if (j1 >= 0)
                  adj.emplace_back(k, j1);
               continue;
            }
         }
         if (j0 >= 0 && j1 >= 0)   // the segment's depth runs from one joint to the other without a peak inside: the joints touch along it
            adj.emplace_back(j0, j1);
      }
      FoldSum sum;
      thread_local std::vector<PatchSum> patches;
      const auto tubeGeo = [&](const int x) {   // patch_friction: a node's piece geometry (PieceGeo)
         PieceGeo g;
         const int s = x >= 0 ? nodeSeg[x] : 0;
         if (x < 0)
            return g;
         if (s >= 0)
         {
            g.kind = 1;
            g.a = pts[s];
            g.b = pts[s + 1];
         }
         else
         {
            g.kind = 2;
            g.a = pts[-s - 1];
         }
         return g;
      };
      thread_local std::vector<PieceData> nodePd;   // level_stiffness: each node's piece data (PieceData), filled where the pieces are written
      const auto tubePd = [&]() {
         nodePd.resize(nodes.size());
         for (size_t x = 0; x < nodes.size(); x++)
         {
            PieceData &p = nodePd[x];
            p.d = nodes[x].d;
            p.n = nodes[x].n;
            p.g = tubeGeo((int)x);
            const int s = nodeSeg[x];
            if (s >= 0)   // a segment: its two joints (a ring's point n - 1 is joint 0)
            {
               p.nbA = -(s + 1);
               p.nbB = -((s + 1 >= nv ? 0 : s + 1) + 1);
            }
            else   // a joint: the segments that meet there
            {
               const int j = -s - 1;
               p.nbA = j > 0 ? j - 1 : ring ? n - 2 : PatchPieceList::kNoPiece;
               p.nbB = j < n - 1 ? j : PatchPieceList::kNoPiece;
               p.nbC = j > 0 ? -j : ring ? -nv : PatchPieceList::kNoPiece;                          // (the joint before: j - 1; a ring's joint 0: nv - 1)
               p.nbD = j < n - 1 ? -((j + 1 >= nv ? 0 : j + 1) + 1) : PatchPieceList::kNoPiece;   // (the joint after: j + 1; a ring's last: joint 0)
            }
         }
      };
      if (MergeBars(nodes, adj, sum, patchesOut != nullptr ? &patches : nullptr) <= 1)
      {
         if (patchesOut != nullptr)
         {
            tubePd();
            AllPatchPieces(nodeSeg, nodePd);
            PatchPieces().geo.assign(1, tubeGeo(DeepestNode(nodes)));
            pcs = true;
         }
         return one();
      }
      const TubeProbe base = pr;   // the deepest piece's probe (reff, point, seg)
      sum.Finish(pr);
      if (patchesOut != nullptr)
      {
         if (patches.size() <= 1)
         {
            tubePd();
            AllPatchPieces(nodeSeg, nodePd);   // (every node is in the one patch)
            PatchPieces().geo.assign(1, tubeGeo(DeepestNode(nodes)));
            pcs = true;
            return one();   // one patch: today's merged answer
         }
         patchesOut->clear();
         int top = patches[0].deep;   // the deepest node of all (MergeBars' tie rule): its patch keeps the probe's reff, point and seg
         for (const PatchSum &p : patches)
            if (nodes[p.deep].d > nodes[top].d || (nodes[p.deep].d == nodes[top].d && p.deep < top))
               top = p.deep;
         thread_local std::vector<int> one1;
         for (const PatchSum &p : patches)
         {
            TubeProbe q = base;
            if (p.deep != top)   // the patch's deepest piece probed alone: a segment, or a joint as the segments that meet there (index order)
            {
               const int s = nodeSeg[p.deep];
               one1.clear();
               if (s >= 0)
                  one1.push_back(s);
               else
               {
                  const int j = -s - 1;
                  if (j > 0)
                     one1.push_back(j - 1);
                  if (j < n - 1)
                     one1.push_back(j);
                  if (ring && j == 0)
                     one1.push_back(n - 2);
               }
               const int hint = pre.hint;
               q = ProbeTube(ball, pts, n, rho, c, &pre, &one1);
               pre.hint = hint;
            }
            p.sum.Finish(q);
            patchesOut->push_back(q);
         }
         tubePd();
         FillPatchPieces(nodeSeg, nodePd, (int)patches.size());
         for (const PatchSum &p : patches)
            PatchPieces().geo.push_back(tubeGeo(p.deep));
      }
      return pr;
   }

   // The height of p above face A's plane, and its flat band (LinkFaces' cut B fold test; local_hit's one-plane test, ContactSurfaceHost::OnePlane): every stored coordinate is a
   // float32, rounded by at most 2^-24 of its size, so each vertex is off by at most dv = sqrt(3) 2^-24 M (M the largest coordinate size of A's vertices and p); the height of a
   // point above a plane through three such vertices is then off by at most dv (1 + |l0| + |l1| + |l2|), l the point's barycentric coordinates in the face
   inline double FlatHeight(const SurfaceTri &A, const V3 &p, double &band)
   {
      double M = 0.0;
      for (const V3 *q : { &A.a, &A.b, &A.c, &p })
         M = std::max({ M, std::abs(q->x), std::abs(q->y), std::abs(q->z) });
      const V3 v0 = A.b - A.a, v1 = A.c - A.a, v2 = p - A.a;
      const double d00 = v0.Dot(v0), d01 = v0.Dot(v1), d11 = v1.Dot(v1), d20 = v2.Dot(v0), d21 = v2.Dot(v1), den = d00 * d11 - d01 * d01;
      const double l1 = den != 0.0 ? (d11 * d20 - d01 * d21) / den : INFINITY, l2 = den != 0.0 ? (d00 * d21 - d01 * d20) / den : INFINITY, l0 = 1.0 - l1 - l2;
      band = std::sqrt(3.0) * std::ldexp(M, -24) * (1.0 + std::abs(l0) + std::abs(l1) + std::abs(l2));
      return (p - A.a).Dot(A.n);
   }

   // A mesh's links for BarsTriangles, from its faces and their welded vertex ids (vid: vertices equal in all three float32 bits of the VPX-unit vertex are one): nb[t][e] the face
   // across edge e = (vertex e, vertex e+1), -1 none; fold[t][e] that edge's fold (0 flat, 1 / -1 the other face's third vertex above / below this face's plane, 2 degenerate).
   // Static meshes (RubberSurface::Link) and translating ones (SlideMesh, contactmovingpart.h) build them here. Returns the number of faces left unlinked on an edge of three or more
   inline int LinkFaces(const std::vector<SurfaceTri> &tris, const std::vector<std::array<int, 3>> &vid, std::vector<std::array<int, 3>> &nb, std::vector<std::array<int8_t, 3>> &fold)
   {
      nb.assign(tris.size(), { -1, -1, -1 });
      std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> edges;   // (lower id, higher id) -> every (face, edge) on it, in face order
      for (int t = 0; t < (int)tris.size(); t++)
         for (int e = 0; e < 3; e++)
         {
            const int a = vid[t][e], b = vid[t][(e + 1) % 3];
            if (a != b)
               edges[std::make_pair(std::min(a, b), std::max(a, b))].emplace_back(t, e);
         }
      // An edge on two faces joins them. On three or more (a flat surface running on past a wall's foot, user 2026-11-16): the two faces that continue each other most nearly
      // flat are joined, greedily (the in-face directions away from the edge most nearly opposite), so the surface a ball rolls over stays one; the others stay unlinked
      const auto away = [&tris](int t, int e) {   // unit direction in face t, square to its edge e, from the edge into the face
         const V3 *v[3] = { &tris[t].a, &tris[t].b, &tris[t].c };
         const V3 p = *v[e], d = *v[(e + 1) % 3] - p, w = *v[(e + 2) % 3] - p;
         const double dd = d.Dot(d);
         const V3 s = dd > 0.0 ? w - d * (w.Dot(d) / dd) : w;
         const double l = std::sqrt(s.Dot(s));
         return l > 0.0 ? s / l : s;
      };
      int over = 0;
      for (const auto &[key, list] : edges)
      {
         if (list.size() == 2)
         {
            if (list[0].first != list[1].first)
            {
               nb[list[0].first][list[0].second] = list[1].first;
               nb[list[1].first][list[1].second] = list[0].first;
            }
            else
               over++;   // one face twice
            continue;
         }
         if (list.size() < 2)
            continue;
         std::vector<bool> used(list.size(), false);
         for (;;)
         {
            int bi = -1, bj = -1;
            double best = 2.0;
            for (size_t i = 0; i < list.size(); i++)
               for (size_t j = i + 1; j < list.size(); j++)
                  if (!used[i] && !used[j] && list[i].first != list[j].first)
                     if (const double c = away(list[i].first, list[i].second).Dot(away(list[j].first, list[j].second)); c < best)
                     {
                        best = c;
                        bi = (int)i;
                        bj = (int)j;
                     }
            if (bi < 0)
               break;
            used[bi] = used[bj] = true;
            nb[list[bi].first][list[bi].second] = list[bj].first;
            nb[list[bj].first][list[bj].second] = list[bi].first;
         }
         for (size_t i = 0; i < list.size(); i++)
            over += !used[i];   // a face left unlinked on an edge of three or more
      }
      // cut B: each shared edge's fold, from both faces. Flat band (derived, not tuned): every stored coordinate is a float32, rounded by at most 2^-24 of its size, so each vertex is off by
      // at most dv = sqrt(3) 2^-24 M (M the largest coordinate size of the four vertices; the SI scale adds 2^-53, neglected); the height of a point above a plane through three such vertices
      // is then off by at most dv (1 + |l0| + |l1| + |l2|), l the point's barycentric coordinates in the face. A fold whose two heights are both inside their bounds is flat.
      fold.assign(tris.size(), { 0, 0, 0 });
      const auto height = [](const SurfaceTri &A, const V3 &p, double &band) { return FlatHeight(A, p, band); };
      for (int t = 0; t < (int)tris.size(); t++)
         for (int e = 0; e < 3; e++)
         {
            const int o = nb[t][e];
            if (o < t)   // each shared edge once, from its lower face
               continue;
            int f = -1;
            for (int k = 0; k < 3; k++)
               if (nb[o][k] == t)
                  f = k;
            if (f < 0)
               continue;
            const SurfaceTri &A = tris[t], &B = tris[o];
            if (!A.area || !B.area)
            {
               fold[t][e] = fold[o][f] = 2;
               continue;
            }
            const V3 *va[3] = { &A.a, &A.b, &A.c }, *vb[3] = { &B.a, &B.b, &B.c };
            double bandA, bandB;
            const double hB = height(A, *vb[(f + 2) % 3], bandB);   // B's third vertex above A's plane
            const double hA = height(B, *va[(e + 2) % 3], bandA);   // A's third vertex above B's plane
            if (std::abs(hB) <= bandB && std::abs(hA) <= bandA)
               continue;   // flat
            fold[t][e] = hB > 0.0 ? 1 : hB < 0.0 ? -1 : 2;
            fold[o][f] = hA > 0.0 ? 1 : hA < 0.0 ? -1 : 2;
         }
      return over;
   }

   // link_windows (rule T) on a triangle mesh, one copy (the static mesh, ContactSurfaceHost::LinkWindows; a translating mesh, SlideMesh::LinkWindows on the relative segment): each
   // shared edge between two faces of the list L (nb's links), from its lower face, both faces with area, with the t in [0, 1] of the straight move c0 -> c1 where the edge is
   // within r of the centre (LinkWinSeg, closed form). Pure SI; scratch per thread, capacity reused
   inline void LinkWindowsMesh(const std::vector<SurfaceTri> &tris, const std::vector<std::array<int, 3>> &nb, const std::vector<int> &L, const V3 &c0, const V3 &c1, const double r,
                               std::vector<LinkWindow> &out)
   {
      thread_local std::vector<uint32_t> mark;   // stamp: a face in the list
      thread_local uint32_t stamp = 0;
      if (mark.size() < tris.size())
         mark.resize(tris.size(), 0u);
      if (++stamp == 0)
      {
         std::fill(mark.begin(), mark.end(), 0u);
         stamp = 1;
      }
      const V3 m = c1 - c0;
      double t0, t1;
      for (const int i : L)
         mark[i] = stamp;
      for (const int t : L)
      {
         const SurfaceTri &T = tris[t];
         if (!T.area)
            continue;
         const V3 *v[3] = { &T.a, &T.b, &T.c };
         for (int e = 0; e < 3; e++)
         {
            const int o = nb[t][e];
            if (o <= t || mark[o] != stamp || !tris[o].area)
               continue;
            if (LinkWinSeg(c0, m, *v[e], *v[(e + 1) % 3], r, t0, t1))
               out.push_back({ t, o, t0, t1 });
         }
      }
   }

   // A triangle mesh with shared-edge neighbours (nb[t][e] the triangle across edge e = (v e, v e+1), -1 none; vid the welded vertex ids): the pieces are the pressed triangles
   // (a face's inside nearest point, or the deepest of its edges where the nearest point is on the rim) and the shared edges between two of them (the humps).
   // One peak: ProbeTriangles' result unchanged. More: the level form, reff and the nearest point kept from the deepest.
   inline TubeProbe BarsTriangles(const BallSI &ball, const std::vector<SurfaceTri> &tris, const std::vector<std::array<int, 3>> &vid, const std::vector<std::array<int, 3>> &nb,
                                  const std::vector<int> &cand, const double edgeRho, const V3 &c, const FaceRead *fr = nullptr,
                                  const std::vector<std::array<int8_t, 3>> *fold = nullptr, std::vector<TubeProbe> *patchesOut = nullptr)
   {
      EpProbeLap(kEpFaces);   // (VPX_EVAL_PROF: the face distance loop; counts)
      if (EpHook().in)
      {
         EpHook().mesh++;
         EpHook().cand += (long long)cand.size();
      }
      const ContactProf::Ticks profBars(fr != nullptr && fr->t != nullptr && fr->t->tag == 1 ? ContactProf::CD().barsCorner : ContactProf::CD().bars);   // P3c profile (diagnostics only): the whole call, the probe inside included; the rubber corners apart
      if (ContactProf::CheckOn())
         ContactProf::CD().barsN++;
      // mc-cost profile (diagnostics only): stamps between the parts; the object's entry (named once its table has made its near pass)
      const bool profS = ContactProf::CheckOn();
      ContactProf::ObjBars *const profObj = profS && fr != nullptr && fr->t != nullptr ? ContactProf::ObjBarsOf(fr->t->objStats) : nullptr;
      struct ProfEnd
      {
         const bool on;
         ContactProf::ObjBars *const obj;
         const uint64_t t0;
         uint64_t cand = 0, nodes = 0;
         ~ProfEnd()
         {
            if (!on)
               return;
            const uint64_t dt = __rdtsc() - t0;
            ContactProf::CD().rowBarsN++;
            ContactProf::CD().rowBars += dt;
            if (obj != nullptr)
            {
               obj->t += dt;
               obj->n++;
               obj->cand += cand;
               obj->nodes += nodes;
            }
         }
      } profEnd { profS, profObj, profS ? __rdtsc() : 0 };
      profEnd.cand = cand.size();
      thread_local std::vector<FaceHit> hits;   // each candidate measured once, by the probe (scratch kept per thread)
      hits.clear();
      TubeProbe pr = ProbeTriangles(ball, tris, cand, edgeRho, c, 0.0, &hits, fr);
      EpProbeLap(kEpFacePass);   // (VPX_EVAL_PROF)
      bool pcs = false;   // patch_friction: the patch pieces written (else one() takes the probe's nearest piece)
      const auto one = [&]() {   // patch_contacts: one patch (or none): today's answer is its single entry
         EpProbeLap(kEpPatch);   // (VPX_EVAL_PROF)
         if (patchesOut != nullptr)
         {
            patchesOut->clear();
            patchesOut->push_back(pr);
            if (!pcs)
            {
               PatchPieces().One(pr.overlap && pr.seg >= 0 ? pr.seg : PatchPieceList::kNoPiece, pr.delta, pr.normal);
               PatchPieceList &pl1 = PatchPieces();
               if (!pl1.pd.empty() && pr.seg >= 0 && pr.seg < (int)tris.size())   // (level_stiffness, B2: the face's triangle)
                  pl1.pd[0].g = FaceGeo(tris[pr.seg]);
            }
         }
         return pr;
      };
      uint64_t profT = profS ? __rdtsc() : 0;
      if (profS)
         ContactProf::CD().bProbe += profT - profEnd.t0;
      const auto profStamp = [&](uint64_t &to) {
         if (!profS)
            return;
         const uint64_t t = __rdtsc();
         to += t - profT;
         profT = t;
      };
      if (!pr.overlap || pr.seg < 0 || pr.reff <= 0.0 || pr.delta <= 0.0 || cand.size() < 2 || nb.size() != tris.size())
      {
         if (EpHook().in)
            EpHook().early++;
         if (profS)
            ContactProf::CD().bRetProbe++;
         return one();
      }
      if (profS)
         ContactProf::CD().bCand += cand.size();
      // cut B (runs/2026-11-12-mc-cutB/brief_build.md): the probe's result is the law's answer (one peak) when the faces within R (the near pass's set, cand) are one set joined through shared
      // edges and no shared edge between two of them is concave toward c (b on c's side of plane A and a on c's side of plane B; fold built at load, RubberSurface::Link). Then the face
      // pass, edge pass and merge are skipped, if the listed pieces give one peak (the one-peak test below). Check mode (VPX_FINDER_CHECK=1) runs the full law on every skippable call and counts any that ends with more than one peak.
      bool cbSkip = false;
      if (fold != nullptr && fold->size() == tris.size() && fr != nullptr && fr->t != nullptr && fr->t->useNear && &cand == &fr->t->inI)
      {
         thread_local std::vector<uint32_t> mark;   // stamp: in the set; stamp + 1: reached
         thread_local std::vector<int> st;
         thread_local uint32_t stamp = 0;
         if (mark.size() < tris.size())
            mark.resize(tris.size(), 0u);
         stamp += 2;
         if (stamp < 2)
         {
            std::fill(mark.begin(), mark.end(), 0u);
            stamp = 2;
         }
         for (const int i : cand)
            mark[i] = stamp;
         cbSkip = true;
         for (size_t k = 0; k < cand.size() && cbSkip; k++)
         {
            const int i = cand[k];
            const SurfaceTri &A = tris[i];
            const double sA = (c - A.a).Dot(A.n);
            for (int e = 0; e < 3; e++)
            {
               const int o = nb[i][e];
               if (o <= i || mark[o] != stamp)
                  continue;
               const int fi = (*fold)[i][e];
               if (fi == 0)
                  continue;   // flat
               int fo = 2;
               for (int f = 0; f < 3; f++)
                  if (nb[o][f] == i)
                     fo = (*fold)[o][f];
               const double sB = (c - tris[o].a).Dot(tris[o].n);
               if (fi == 2 || fo == 2 || (fi * sA >= 0.0 && fo * sB >= 0.0))
               {
                  cbSkip = false;   // concave toward c (or unknown): a second patch is possible
                  break;
               }
            }
         }
         if (cbSkip)   // one set: everything reached from the first face through shared edges
         {
            st.clear();
            st.push_back(cand[0]);
            mark[cand[0]] = stamp + 1;
            size_t reached = 1;
            while (!st.empty())
            {
               const int i = st.back();
               st.pop_back();
               for (int e = 0; e < 3; e++)
               {
                  const int o = nb[i][e];
                  if (o >= 0 && mark[o] == stamp)
                  {
                     mark[o] = stamp + 1;
                     reached++;
                     st.push_back(o);
                  }
               }
            }
            cbSkip = reached == cand.size();
         }
      }
      const bool cbCheck = cbSkip && fr->t->check;
      if (profS)
      {
         if (cbSkip && !cbCheck)
            ContactProf::CD().cbSkip++;
         else
         {
            ContactProf::CD().cbFull++;
            if (profObj != nullptr)
               profObj->full++;
         }
      }
      // an edge's nearest point from its lower-id end, so both triangles on it get the same bits
      const auto edgeMeasure = [&](const int t, const int e, V3 &nOut) {
         const SurfaceTri &T = tris[t];
         const V3 *v[3] = { &T.a, &T.b, &T.c };
         const int a = e, b = (e + 1) % 3;
         const bool fwd = vid[t][a] < vid[t][b];
         const V3 q = fwd ? SegNearest(*v[a], *v[b], c) : SegNearest(*v[b], *v[a], c);
         const V3 dv = c - q;
         const double dist = dv.Length();
         nOut = dist > 1e-12 ? dv / dist : V3();
         return dist;
      };
      const auto edgeAxis = [&](const int t, const int e) {   // patch_friction (C4): edge e's unit axis when its nearest point to c lies inside it (n turns about it), else 0 (a vertex)
         const SurfaceTri &T = tris[t];
         const V3 *v[3] = { &T.a, &T.b, &T.c };
         const V3 ab = *v[(e + 1) % 3] - *v[e];
         const double l2 = ab.Dot(ab), s = l2 > 0.0 ? (c - *v[e]).Dot(ab) / l2 : 0.0;
         return s > 0.0 && s < 1.0 ? ab * (1.0 / std::sqrt(l2)) : V3();
      };
      FaceTable *const ft = fr != nullptr && fr->t != nullptr ? fr->t : nullptr;   // P3c: the edges' slots (no table: measured directly)
      const bool prof = ContactProf::CheckOn();
      const auto edgeDepth = [&](const int t, const int e, V3 &nOut) {
         FaceTable::ESlot *const sl = ft != nullptr ? ft->EdgeSlot(t, e, nb) : nullptr;
         if (prof)
            ContactProf::CD().eReads++;
         double dist;
         if (sl == nullptr)
         {
            dist = edgeMeasure(t, e, nOut);
            if (prof)
               ContactProf::CD().eFills++;
         }
         else
         {
            if (ft->count)
               ft->ereads++;
            if (sl->gen != ft->gen)
            {
               sl->dist = edgeMeasure(t, e, sl->n);
               sl->gen = ft->gen;
               if (ft->count)
                  ft->efills++;
               if (prof)
                  ContactProf::CD().eFills++;
            }
            else if (ft->check)
            {
               V3 n2;
               const double d2 = edgeMeasure(t, e, n2);
               if (std::memcmp(&d2, &sl->dist, sizeof(double)) != 0 || std::memcmp(&n2.x, &sl->n.x, sizeof(double)) != 0 || std::memcmp(&n2.y, &sl->n.y, sizeof(double)) != 0
                   || std::memcmp(&n2.z, &sl->n.z, sizeof(double)) != 0)
                  ft->emism++;
            }
            dist = sl->dist;
            nOut = sl->n;
         }
         return dist > 1e-12 ? ball.R - dist : -1.0;
      };
      // a probed face's node: its depth d (<= 0: not pressed), normal nn, and the rim's deepest edge rimE (-1 the face's inside); the face pass and cut B
      const auto faceNode = [&](const FaceHit &fh, double &d, V3 &nn, int &rimE) {
         const SurfaceTri &T = tris[fh.i];
         d = -1.0;
         rimE = -1;
         if (std::abs((c - T.a).Dot(T.n)) >= ball.R)
            return;   // every point of the face and its edges is at least the plane distance away: depth <= 0
         if (!T.area)
            return;   // zero area: no face (MakeSurfaceTri)
         if (fh.kind == 0)
         {
            const V3 dv = c - fh.p;
            const double dist = std::sqrt(fh.d2);   // = dv.Length()
            if (dist <= 1e-12)
               return;
            d = ball.R - dist;
            nn = dv.Dot(T.n) < 0.0 ? T.n * -1.0 : T.n;
         }
         else
         {
            d = -1.0;   // the nearest point is on the rim: the deepest of the three edges
            for (int e = 0; e < 3; e++)
            {
               V3 ne;
               const double de = edgeDepth(fh.i, e, ne);
               if (de > d)
               {
                  d = de;
                  nn = ne;
                  rimE = e;
               }
            }
         }
      };
      if (cbSkip && !cbCheck)
      {
         EpProbeLap(kEpPatch);   // (VPX_EVAL_PROF: cut B's pieces)
         if (EpHook().in)
            EpHook().cutB++;
         // (listed on every call: the one-peak test below needs them) patch_friction (plan 2.1, 3.1): the shortcut still reports its pieces: the near set's PRESSED faces, from the probe's hits (each candidate measured once) by the face pass's depth (one patch, cut B's own test)
         {
            thread_local std::vector<int> pressed;
            thread_local std::vector<PieceData> pressedPd;
            pressed.clear();
            pressedPd.clear();
            for (const FaceHit &fh : hits)
            {
               double d;
               V3 nn;
               int rimE;
               faceNode(fh, d, nn, rimE);
               if (d <= 0.0)
                  continue;
               PieceData p;
               p.d = d;
               p.n = nn;
               p.g = FaceGeo(tris[fh.i]);   // (B2: its triangle)
               pressed.push_back(fh.i);
               pressedPd.push_back(p);
            }
            // the pressed shared edges between two pressed faces, by the edge pass's own rule and data (edgeDepth: the face table), from the lower face: the merge tree's humps,
            // so B-lin's adjacency joins the faces (level_stiffness); the same PieceData as meshPd's edge node
            const size_t nFace = pressed.size();
            for (size_t x = 0; x < nFace; x++)
            {
               const int t = pressed[x];
               for (int e = 0; e < 3; e++)
               {
                  const int o = nb[t][e];
                  if (o <= t)
                     continue;
                  bool oOn = false;
                  for (size_t y = 0; y < nFace && !oOn; y++)
                     oOn = pressed[y] == o;
                  if (!oOn)
                     continue;
                  V3 ne;
                  const double de = edgeDepth(t, e, ne);
                  if (de <= 0.0)
                     continue;
                  const V3 *v[3] = { &tris[t].a, &tris[t].b, &tris[t].c };
                  PieceData p;
                  p.d = de;
                  p.n = ne;
                  p.g.kind = 1;
                  p.g.a = *v[e];
                  p.g.b = *v[(e + 1) % 3];
                  p.nbA = t;
                  p.nbB = o;
                  pressed.push_back(-(1 + 3 * t + e));
                  pressedPd.push_back(p);
               }
            }
            // One-peak test: the shortcut's answer is the law's only when its listed pieces give ONE peak through MergeBars (the full law's own nodes and links: faces by
            // faceNode, shared edges pressed between two pressed faces). A flat joined set can still give two: a ball on a playfield hole's rim polygon presses two rim edges
            // beside a corner that lies further away (runs/2026-11-23-lead17/cutb: the second peak up to 0.77 of the first's energy, dropped by the shortcut). Then the full law runs.
            {
               thread_local std::vector<BarNode> cn;
               thread_local std::vector<std::pair<int, int>> ca;
               thread_local std::vector<PeakTerm> keepTerms;
               cn.clear();
               ca.clear();
               for (size_t x = 0; x < pressed.size(); x++)
               {
                  const PieceData &p = pressedPd[x];
                  cn.push_back({ p.d, p.n, x < nFace ? 0 : 1 });
                  for (size_t y = 0; y < x; y++)
                     if (p.nbA == pressed[y] || p.nbB == pressed[y] || pressedPd[y].nbA == pressed[x] || pressedPd[y].nbB == pressed[x])
                        ca.emplace_back((int)x, (int)y);
               }
               keepTerms = PeakTerms();   // (MergeBars writes the thread's peak list: the probe's own stays as it was)
               const PeakTerm keepOne = OnePeak();
               FoldSum cs;
               if (MergeBars(cn, ca, cs) > 1)
               {
                  CutBCheck()[2]++;
                  cbSkip = false;
               }
               PeakTerms() = keepTerms;
               OnePeak() = keepOne;
            }
            if (cbSkip && patchesOut != nullptr && PatchCheckEnv())   // VPX_PATCH_CHECK=1: against each near face probed alone (the set, any order)
            {
               thread_local std::vector<int> old, one1, a, b;
               old.clear();
               for (const int i : cand)
               {
                  one1.assign(1, i);
                  const TubeProbe q = ProbeTriangles(ball, tris, one1, edgeRho, c);
                  if (q.overlap && q.delta > 0.0)
                     old.push_back(i);
               }
               a.assign(pressed.begin(), pressed.begin() + (std::ptrdiff_t)nFace);   // (the faces only)
               b.assign(old.begin(), old.end());
               std::sort(a.begin(), a.end());
               std::sort(b.begin(), b.end());
               CutBCheck()[0]++;
               if (a != b)
                  CutBCheck()[1]++;
            }
            if (cbSkip && patchesOut != nullptr)
            {
               if (EpHook().in)
                  EpHook().pressed += (long long)pressed.size();
               AllPatchPieces(pressed, pressedPd);
               PatchPieces().geo.assign(1, PieceGeo());
               pcs = true;
            }
         }
         if (cbSkip)
            return one();
      }
      thread_local std::vector<BarNode> nodes;   // scratch kept per thread
      thread_local std::vector<std::pair<int, int>> adj;
      thread_local std::vector<std::pair<int, int>> triNode;   // (triangle, node)
      thread_local std::vector<int> triIdx;   // triangle -> its node, -1 none; every entry set here is put back to -1 before return
      thread_local std::vector<int> nodeTri;   // patch_contacts: node -> its triangle (a shared edge's node: its lower triangle)
      thread_local std::vector<int> nodePc;    // patch_friction: node -> its piece id (PatchPieceList)
      nodePc.clear();
      nodes.clear();
      adj.clear();
      triNode.clear();
      nodeTri.clear();
      if (triIdx.size() < tris.size())
         triIdx.resize(tris.size(), -1);
      for (const FaceHit &fh : hits)
      {
         const int i = fh.i;
         double d;
         V3 nn;
         int rimE;   // C4: the rim's deepest edge (its axis)
         faceNode(fh, d, nn, rimE);
         if (d <= 0.0)
            continue;
         if (triIdx[i] < 0)
            triIdx[i] = (int)nodes.size();   // the first node of a triangle (as the search it replaces)
         triNode.emplace_back(i, (int)nodes.size());
         nodes.push_back({ d, nn, 0, fh.kind == 0 ? 0.0 : ball.R - d, rimE >= 0 ? edgeAxis(i, rimE) : V3() });   // (the rim: the edge's distance, edgeDepth's d = R - dist)
         nodeTri.push_back(i);
         nodePc.push_back(i);
      }
      profStamp(ContactProf::CD().bFace);
      EpProbeLap(kEpEdge);   // (VPX_EVAL_PROF)
      if (EpHook().in)
      {
         EpHook().full++;
         EpHook().pressed += (long long)nodes.size();
      }
      if (profS)
      {
         ContactProf::CD().bFaceNodes += nodes.size();
         profEnd.nodes = nodes.size();
      }
      const auto meshGeo = [&](const int x) {   // patch_friction: a node's piece geometry (PieceGeo)
         PieceGeo g;
         if (x < 0)
            return g;
         const int p = nodePc[x];
         if (p >= 0)
         {
            if (nodes[x].r > 0.0)   // a face's rim: its nearest point
            {
               g.kind = 2;
               g.a = c - nodes[x].n * nodes[x].r;
            }
            return g;
         }
         const int t = (-p - 1) / 3, e = (-p - 1) % 3;
         const V3 *v[3] = { &tris[t].a, &tris[t].b, &tris[t].c };
         g.kind = 1;
         g.a = *v[e];
         g.b = *v[(e + 1) % 3];
         return g;
      };
      thread_local std::vector<PieceData> nodePd;   // level_stiffness: each node's piece data (PieceData), filled where the pieces are written
      const auto meshPd = [&]() {
         nodePd.resize(nodes.size());
         for (size_t x = 0; x < nodes.size(); x++)
         {
            PieceData &p = nodePd[x];
            p.d = nodes[x].d;
            p.n = nodes[x].n;
            const int q = nodePc[x];
            p.g = q >= 0 ? FaceGeo(tris[q]) : meshGeo((int)x);   // (B2: a face its triangle; an edge its segment)
            p.nbA = p.nbB = PatchPieceList::kNoPiece;
            if (q < 0)   // a shared edge: its two faces
            {
               const int t = (-q - 1) / 3, e = (-q - 1) % 3;
               p.nbA = t;
               p.nbB = nb[t][e];
            }
         }
      };
      if (nodes.size() < 2)
      {
         if (patchesOut != nullptr)
         {
            meshPd();
            AllPatchPieces(nodePc, nodePd);
            PatchPieces().geo.assign(1, meshGeo(DeepestNode(nodes)));
            pcs = true;
         }
         for (const auto &tn : triNode)
            triIdx[tn.first] = -1;
         if (profS)
            ContactProf::CD().bRetNodes++;
         return one();
      }
      const auto nodeOf = [&](const int t) { return triIdx[t]; };
      for (const auto &tn : triNode)
         for (int e = 0; e < 3; e++)
         {
            const int o = nb[tn.first][e];
            if (o <= tn.first)   // each shared edge once (from its lower triangle)
               continue;
            const int on = nodeOf(o);
            if (on < 0)
               continue;
            V3 ne;
            const double de = edgeDepth(tn.first, e, ne);
            if (de <= 0.0)
               continue;   // the edge between them is not pressed: two separate contacts
            const int k = (int)nodes.size();
            nodes.push_back({ de, ne, 1, ball.R - de, edgeAxis(tn.first, e) });
            nodeTri.push_back(tn.first);
            nodePc.push_back(-(1 + 3 * tn.first + e));
            adj.emplace_back(k, tn.second);
            adj.emplace_back(k, on);
         }
      for (const auto &tn : triNode)
         triIdx[tn.first] = -1;
      profStamp(ContactProf::CD().bEdge);
      EpProbeLap(kEpMerge);   // (VPX_EVAL_PROF)
      if (EpHook().in)
         EpHook().edgeNodes += (long long)nodes.size();   // (all nodes; minus the pressed faces: the edge nodes)
      if (profS)
         ContactProf::CD().bNodes += nodes.size();
      FoldSum sum;
      thread_local std::vector<PatchSum> patches;
      const int profPeaks = MergeBars(nodes, adj, sum, patchesOut != nullptr ? &patches : nullptr);
      profStamp(ContactProf::CD().bMerge);
      EpProbeLap(kEpPatch);   // (VPX_EVAL_PROF)
      if (profPeaks <= 1)
      {
         if (patchesOut != nullptr)
         {
            meshPd();
            AllPatchPieces(nodePc, nodePd);
            PatchPieces().geo.assign(1, meshGeo(DeepestNode(nodes)));
            pcs = true;
         }
         if (profS)
            ContactProf::CD().bOnePeak++;
         return one();
      }
      if (cbCheck)   // cut B check mode: the rule would have returned the probe's single answer here
         fr->t->cbMism++;
      const TubeProbe base = pr;   // the deepest piece's probe (reff, point, seg)
      sum.Finish(pr);
      profStamp(ContactProf::CD().bFinish);
      if (profS)
         ContactProf::CD().bMulti++;
      if (patchesOut != nullptr)
      {
         if (patches.size() <= 1)
         {
            meshPd();
            AllPatchPieces(nodePc, nodePd);   // (every node is in the one patch)
            PatchPieces().geo.assign(1, meshGeo(DeepestNode(nodes)));
            pcs = true;
            return one();   // one patch: today's merged answer
         }
         patchesOut->clear();
         int top = patches[0].deep;   // the deepest node of all (MergeBars' tie rule): its patch keeps the probe's reff, point and seg
         for (const PatchSum &p : patches)
            if (nodes[p.deep].d > nodes[top].d || (nodes[p.deep].d == nodes[top].d && p.deep < top))
               top = p.deep;
         thread_local std::vector<int> one1;
         for (const PatchSum &p : patches)
         {
            TubeProbe q = base;
            if (p.deep != top)   // the patch's deepest piece probed alone (its triangle)
            {
               one1.assign(1, nodeTri[p.deep]);
               q = ProbeTriangles(ball, tris, one1, edgeRho, c);
            }
            p.sum.Finish(q);
            patchesOut->push_back(q);
         }
         meshPd();
         FillPatchPieces(nodePc, nodePd, (int)patches.size());
         for (const PatchSum &p : patches)
            PatchPieces().geo.push_back(meshGeo(p.deep));
      }
      return pr;
   }

   // The box tree (shared_finder P1, runs/2026-11-11-finder/design.md sections 1-2; static features piece 1, coresurfaces.h): one node of a tree over items with boxes, built
   // once at load (BuildTree) and read by QueryTree. Plain SI (m).
   struct FinderNode
   {
      V3 lo, hi;                    // the box over its items' boxes, m
      int left = -1, right = -1;    // children (inner node); left < 0 = a leaf
      int first = 0, count = 0;     // a leaf's items: order[first .. first + count)
   };
   inline double BoxD2(const V3 &lo, const V3 &hi, const V3 &c)
   {
      const double dx = std::max(std::max(lo.x - c.x, c.x - hi.x), 0.0), dy = std::max(std::max(lo.y - c.y, c.y - hi.y), 0.0), dz = std::max(std::max(lo.z - c.z, c.z - hi.z), 0.0);
      return dx * dx + dy * dy + dz * dz;
   }
   // A box tree over items with boxes (box(i, lo, hi)): split at the median of the box centres along the longest side of the node's box, ties by item index; leafSize items per leaf.
   template <class BoxOf> int BuildTree(std::vector<FinderNode> &nodes, std::vector<int> &order, const BoxOf &box, const int first, const int count, const int leafSize)
   {
      FinderNode n;
      n.lo = V3(INFINITY, INFINITY, INFINITY);
      n.hi = V3(-INFINITY, -INFINITY, -INFINITY);
      for (int k = first; k < first + count; k++)
      {
         V3 lo, hi;
         box(order[k], lo, hi);
         n.lo = V3(std::min(n.lo.x, lo.x), std::min(n.lo.y, lo.y), std::min(n.lo.z, lo.z));
         n.hi = V3(std::max(n.hi.x, hi.x), std::max(n.hi.y, hi.y), std::max(n.hi.z, hi.z));
      }
      const int self = (int)nodes.size();
      nodes.push_back(n);
      if (count <= leafSize)
      {
         nodes[self].first = first;
         nodes[self].count = count;
         return self;
      }
      const V3 ext = n.hi - n.lo;
      const int axis = ext.x >= ext.y && ext.x >= ext.z ? 0 : ext.y >= ext.z ? 1 : 2;
      const auto comp = [](const V3 &v, const int a) { return a == 0 ? v.x : a == 1 ? v.y : v.z; };
      auto key = [&](const int i) { V3 lo, hi; box(i, lo, hi); return comp(lo, axis) + comp(hi, axis); };
      const int mid = first + count / 2;
      std::nth_element(order.begin() + first, order.begin() + mid, order.begin() + first + count, [&](const int a, const int b) { const double ka = key(a), kb = key(b); return ka < kb || (ka == kb && a < b); });
      const int l = BuildTree(nodes, order, box, first, mid - first, leafSize);
      const int r = BuildTree(nodes, order, box, mid, first + count - mid, leafSize);
      nodes[self].left = l;
      nodes[self].right = r;
      return self;
   }
   // The items whose box lies within r of c (r2 = r^2: an exact box distance, a true lower bound on the item's distance), appended to out in tree order
   template <class BoxOf> void QueryTree(const std::vector<FinderNode> &nodes, const std::vector<int> &order, const BoxOf &box, const V3 &c, const double r2, std::vector<int> &out)
   {
      if (nodes.empty())
         return;
      int stack[128];
      int sp = 0;
      stack[sp++] = 0;
      while (sp > 0)
      {
         const FinderNode &n = nodes[stack[--sp]];
         if (BoxD2(n.lo, n.hi, c) > r2)
            continue;
         if (n.left < 0)
         {
            for (int k = n.first; k < n.first + n.count; k++)
            {
               V3 lo, hi;
               box(order[k], lo, hi);
               if (BoxD2(lo, hi, c) <= r2)
                  out.push_back(order[k]);
            }
         }
         else if (sp + 2 <= 128)
         {
            stack[sp++] = n.right;
            stack[sp++] = n.left;
         }
      }
   }
}
