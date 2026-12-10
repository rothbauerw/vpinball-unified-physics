#pragma once
// The one contact law on plain data (EngineDesign 8.3, 8.9 (1); core build piece 1, runs/2026-12-04-core/piece1): every ball contact's law, ball-surface, ball-part
// and ball-ball alike, in SI units (m, N, kg, s); no VPX or engine type. Today's engine calls it (groupstep.h: Item is a Law, LhSolve / LhPair hold copies of its
// values) and the core will. Two kinds of entry:
// - by depth d (V, F, K, Chord, A, Kt, ...): stand-alone, they read only the held values (any Law, e.g. one filled for a single V);
// - by depth point (Pt) and step path (Path), shaped for the step (EngineDesign 8.5): the constants of a contact computed once (Prep, after the values are set);
//   per round ONE square root of the depth and its own root (s = sqrt(u), q = sqrt(s), u = Uc(d)) feed every term: Hertz and its slope, the patch from depth, the
//   damping, grip, rolling and twist; each step mean over the depth path d0 -> d1 by the exact closed forms in q (the same law as the integral difference and the
//   3-point Gauss they replace, to rounding: runs/2026-12-04-core/piece1/quad_vs_closed2.py, out_quad_vs_closed2.txt; worst 1.2e-15 of the mean, 1.5e-14 of its
//   slope against a 50-digit reference, with and without the bend in series). With a bend in series (kb > 0) s = sqrt(Uc(d)) is the bend's own Newton in s (no root per
//   iteration, from the last point's s; piece 1d). Per round and contact the roots left (piece 1d, piece1d.md): the new end depth's s and q, the patch at the mean
//   force's cube root (PatchOfForce: not the same quantity as any power of the path), push_average's probed mid depth (its s), and the bend across's damper (ktb > 0).
#include <algorithm>
#include <cmath>

namespace ContactLaw
{
   constexpr double kTwistK = 16.0 / 3.0 * 0.35 * 0.75;                  // Ktw / Kr of a Hertz patch: torsion (16/3) G* over tilting (4/3) E*, G* = E* (1 - nu) / 2, nu 0.3
   constexpr double kTwistLim = 3.0 * 3.14159265358979323846 / 16.0;    // the twist limit per mu a N: torsional Coulomb over a Hertz pressure (3 pi / 16)
   constexpr double kPiLaw = 3.14159265358979323846;
   // Upper bound on the rolling-resistance coefficient. Persson's expression is a small-pressure limit (p_a << E); this keeps it from running away if a very soft
   // rubber or a hard hit pushes p_a/E up.
   constexpr double kRollingMuMax = 0.3;
   // [Contact] law_fixes (ContactSettings::lawFixes, set by ContactSettings::ToStep; default 1): 1 = piece 1b's three fixes of the law's forms (piece1b.md item 4: the chord's
   // slope from its closed forms; no 1e-13 m mid-force branch on a pressed path; W's series below d / hL 0.3) and piece 1d's (DepthOfForce with a layer from the smaller of
   // its two one-term depths: today's start did not converge past f ~ kH hL^1.5); 0 = today's forms (build 5): the slope (F(d1) - fe) / dd (K / 2 under 1e-13 m), F at the
   // mid depth for a move under 1e-13 m, W's 5-term series below 0.01, DepthOfForce from the Hertz depth
   inline bool g_lawFixes = true;
   // One contact: ball a on shape s, or ball a on ball b. Its law is taken when a touch starts and held while it lasts.
   struct Law
   {
      // the held law
      double kH = 0.0, cL = 0.0, hL = 0.0, reff = 0.0, ktPerA = 0.0, E = 0.0, mRed = 0.0, mt = 0.0;
      double alpha = 0.0, gammaKK = 0.0, tanDelta = 0.0, shearTan = 0.0, mu = 0.0, rollingMu = 0.0;
      bool normalLoss = false, twist = false;
      double kb = 0.0;                // the surface's bend in series with the contact (0 = none): V(d) = min over u of Hertz(u) + 1/2 kb (d - u)^2, kH u^1.5 = kb (d - u)
      double ktb = 0.0;               // the surface's bend across the normal in series with the shear spring (0 = none): Kt = Kc kt_b / (Kc + kt_b), Kc the patch's ktPerA a
      // the contact's constants (Prep, once per contact after its values are set; the Pt / Path entries read them): sqrt(reff); the loss tangent's dashpot per u^0.25,
      // tanDelta sqrt(1.5 kH mRed); the rolling spring per a^3, kH / sqrt(reff)
      double sqrtReff = 0.0, lossC = 0.0, krA = 0.0;
      // piece 1d: the dampers' masses (the tilt spring's 1.4 mRed, the twist spring's 0.4 mRed, per R^2) and the dampers per power of u, shearTan sqrt(k m) with k = KtU u^0.5,
      // KrU u^1.5, KtwU u^1.5: cShearU (per u^0.25), cRollU and cTwistU (per R u^0.75)
      double mRoll = 0.0, mTwist = 0.0, cShearU = 0.0, cRollU = 0.0, cTwistU = 0.0;
      void Prep()
      {
         sqrtReff = std::sqrt(reff);
         lossC = tanDelta * std::sqrt(1.5 * kH * mRed);
         krA = reff > 0.0 ? kH / sqrtReff : 0.0;
         mRoll = 1.4 * mRed;
         mTwist = 0.4 * mRed;
         cShearU = Damper(shearTan, KtU(), mt);
         cRollU = Damper(shearTan, KrU(), mRoll);
         cTwistU = Damper(shearTan, KtwU(), mTwist);
         memo[0].d = memo[1].d = -1.0;   // (the held points belong to the values before)
      }
      // the contact's share of the depth
      double Uc(const double d) const
      {
         if (kb <= 0.0 || d <= 0.0)
            return d;
         const double s = UcS(d, 0.0);
         return s * s;
      }
      // with the bend in series: s = sqrt(Uc(d)) by Newton in s on g(s) = kH s^3 + kb (s^2 - d) (a polynomial: no root per iteration; convex and rising for s > 0, so Newton from
      // below lands above the root and from above comes down to it). Start: a hint s > 0 (a nearby point's, piece 1d), else the smaller of sqrt(d) and cbrt(kb d / kH)
      // (both above the root). No bend: sqrt(d)
      double UcS(const double d, const double hint) const
      {
         if (d <= 0.0)
            return 0.0;
         if (kb <= 0.0)
            return std::sqrt(d);
         double s = hint > 0.0 ? hint : std::min(std::sqrt(d), std::cbrt(kb * d / kH));
         for (int i = 0; i < 60; i++)
         {
            const double ds = ((kH * s + kb) * s * s - kb * d) / ((3.0 * kH * s + 2.0 * kb) * s);
            s -= ds;
            if (std::fabs(ds) <= 5e-15 * s)
               break;
         }
         return s;
      }
      // integral of x^3 / (h - x)^3 from 0 to d. Below s = d / hL 0.3 its series hL sum_n (n+1)(n+2)/2 s^(n+4) / (n+4), terms to s^n under 1e-17 (the closed form cancels
      // there: 2e-7 of W at s 0.01, 1e-11 at 0.1, 2e-14 at 0.3; the series to 5 terms below 0.01 left 1e-9; piece 1b, out_w_series.txt)
      double W(double d) const
      {
         const double s = d / hL;
         if (!g_lawFixes && s < 0.01)   // (law_fixes 0: today's 5-term series below 0.01, the closed form above it)
         {
            const double s4 = s * s * s * s;
            return hL * s4 * (0.25 + s * (0.6 + s * (1.0 + s * (10.0 / 7.0 + s * (15.0 / 8.0)))));
         }
         if (g_lawFixes && s < 0.3)
         {
            const int nTop = s < 0.01 ? 9 : s < 0.1 ? 18 : 34;
            double acc = 0.0;
            for (int n = nTop; n >= 0; n--)
               acc = acc * s + (n + 1) * (n + 2) / (2.0 * (n + 4));
            const double s4 = s * s * s * s;
            return hL * s4 * acc;
         }
         const double u = hL - d;
         return 1.5 * hL + 3.0 * hL * std::log(hL / u) + hL * hL * hL / (2.0 * u * u) - 3.0 * hL * hL / u + u;
      }
      double V(double d) const
      {
         if (kb > 0.0 && d > 0.0)
         {
            const double u = Uc(d);
            return 0.4 * kH * u * u * std::sqrt(u) + 0.5 * kb * (d - u) * (d - u);
         }
         return d > 0.0 ? 0.4 * kH * d * d * std::sqrt(d) + (cL > 0.0 ? cL * W(d) : 0.0) : 0.0;
      }
      double F(double d) const
      {
         if (d <= 0.0)
            return 0.0;
         if (kb > 0.0)
         {
            const double u = Uc(d);
            return kH * u * std::sqrt(u);
         }
         double f = kH * d * std::sqrt(d);
         if (cL > 0.0)
         {
            const double x = d / (hL - d);
            f += cL * x * x * x;
         }
         return f;
      }
      double K(double d) const
      {
         if (d <= 0.0)
            return 0.0;
         if (kb > 0.0)
         {
            const double kc = 1.5 * kH * std::sqrt(Uc(d));
            return kc * kb / (kc + kb);
         }
         double k = 1.5 * kH * std::sqrt(d);
         if (cL > 0.0)
         {
            const double u = hL - d, x = d / u;
            k += cL * 3.0 * x * x * (1.0 / u + d / (u * u));
         }
         return k;
      }
      // (V(d1) - V(d0)) / (d1 - d0), without the cancellation of the Hertz part (ChordP on the path of its two depths)
      double Chord(double d0, double d1) const { return ChordP(PathOf(At(d0), At(d1))); }
      // the layer's part of the chord, cL (W(d1) - W(d0)) / (d1 - d0); a short move by 3-point Gauss (x^3 / (h - x)^3 is no power of the depth: no closed form in s)
      double LayerChord(const double d0, const double d1) const
      {
         if (cL <= 0.0)
            return 0.0;
         if (d0 > 0.0 && d1 > 0.0 && std::fabs(d1 - d0) < 0.01 * (hL - std::max(d0, d1)))
         {
            const double dm = 0.5 * (d0 + d1), g = 0.3872983346207417 * (d1 - d0);
            const double q0 = (dm - g) / (hL - dm + g), q1 = dm / (hL - dm), q2 = (dm + g) / (hL - dm - g);
            return cL * (5.0 * q0 * q0 * q0 + 8.0 * q1 * q1 * q1 + 5.0 * q2 * q2 * q2) / 18.0;
         }
         return cL * ((d1 > 0.0 ? W(d1) : 0.0) - (d0 > 0.0 ? W(d0) : 0.0)) / (d1 - d0);
      }
      double A(double d) const { return d > 0.0 ? std::sqrt(reff * Uc(d)) : 0.0; }   // contact patch radius
      double ASlope(double d) const   // da/dd = 1/2 sqrt(reff / Uc) Uc'(d), Uc' = kb / (kc + kb) with the bend in series (kc = 1.5 kH sqrt(Uc)), else 1
      {
         if (d <= 0.0)
            return 0.0;
         const double u = Uc(d);
         if (u <= 0.0)
            return 0.0;
         return kb > 0.0 ? 0.5 * std::sqrt(reff / u) * kb / (1.5 * kH * std::sqrt(u) + kb) : 0.5 * std::sqrt(reff / u);
      }
      double Kt(double d) const { return KtOfA(A(d)); }
      // build 3: the patch springs from the patch radius a = A(d) (Kt, Kr, Ktw call them; a local step reads A once for the three)
      double KtOfA(const double a) const
      {
         const double k = ktPerA * a;
         return ktb > 0.0 && k > 0.0 ? k * ktb / (k + ktb) : k;
      }
      // with the bend across (ktb > 0): the integral of Kt over the depth from 0, for its mean over a step (patch_path; Kt is no power of u then). With x = Kc / kt_b = ktU s / kt_b,
      // s = sqrt(u), ktU = ktPerA sqrt(reff), dd = (1 + b s) 2 s ds, b = 1.5 kH / kb (0 with no bend): 2 kt_b^3 / ktU^2 (F2(x) + beta F3(x)), beta = b kt_b / ktU,
      // F2 = x^2/2 - x + ln(1 + x), F3 = x^3/3 - x^2/2 + x - ln(1 + x); below x 0.05 by their series (the closed forms cancel there)
      double KtIntegral(const double d) const
      {
         if (d <= 0.0 || ktPerA <= 0.0)
            return 0.0;
         const double ktU = ktPerA * std::sqrt(reff), x = ktU * std::sqrt(Uc(d)) / ktb, beta = (kb > 0.0 ? 1.5 * kH / kb : 0.0) * ktb / ktU;
         double f2, f3;
         if (x < 0.05)
         {
            f2 = f3 = 0.0;
            double xp = x * x * x, sg = 1.0;   // F2 = sum (-1)^k x^(k+3) / (k+3), F3 = sum (-1)^k x^(k+4) / (k+4)
            for (int k = 0; k < 12; k++, sg = -sg)
            {
               f2 += sg * xp / (k + 3);
               f3 += sg * xp * x / (k + 4);
               xp *= x;
            }
         }
         else
         {
            const double l = std::log1p(x);
            f2 = x * x / 2.0 - x + l;
            f3 = x * x * x / 3.0 - x * x / 2.0 + x - l;
         }
         return 2.0 * ktb * ktb * ktb / (ktU * ktU) * (f2 + beta * f3);
      }
      // the rolling and twist springs of the patch (roll_model 1): tilting (4/3) E* a^3 and torsion (16/3) G* a^3 of a Hertz contact, G* = E* (1 - nu) / 2 with nu 0.3
      // (E* = 3 kH / (4 sqrt(reff)): the normal law's own contact modulus, a pair's compliances added)
      double Kr(double d) const { return KrOfA(A(d)); }
      double Ktw(double d) const { return KtwOfA(A(d)); }
      double KrOfA(const double a) const { return kH / std::sqrt(reff) * a * a * a; }
      double KtwOfA(const double a) const { return kTwistK * kH / std::sqrt(reff) * a * a * a; }
      // the patch springs per power of the contact's compression u (a = sqrt(reff u)): Kt = KtU u^0.5, Kr = KrU u^1.5, Ktw = KtwU u^1.5 (patch_path's means, B-lin's level
      // form; Prep first)
      double KtU() const { return ktPerA * sqrtReff; }
      double KrU() const { return kH * reff; }
      double KtwU() const { return kTwistK * (kH * reff); }
      // ---- the patch springs' dampers and limits (piece 1c: every caller's one form) ----
      // a spring's damper beside it: the loss tangent tn on the mass (or inertia) m the spring moves, c = tn sqrt(k m), a damping ratio tn / 2; 0 with no spring.
      // Its slope in k: dc/dk = c / (2 k) = tn sqrt(m / k) / 2
      static double Damper(const double tn, const double k, const double m) { return k > 0.0 ? tn * std::sqrt(k * m) : 0.0; }
      static double DamperSlope(const double tn, const double k, const double m) { return k > 0.0 ? 0.5 * tn * std::sqrt(m / k) : 0.0; }
      // the grip spring's on the contact's mass mt; the tilt (rolling) spring's on the ball's inertia about its contact point, I + m R^2 = 1.4 mRed R^2; the twist
      // spring's on its inertia about its centre, 0.4 mRed R^2 (R the ball's radius); all with the law's shearTan. Of any stiffness k (its own root; Prep first): the
      // end depth's spring with patch_path 0, B-lin's level forms, the bend across's Kt (no power of u)
      double ShearC(const double k) const { return Damper(shearTan, k, mt); }
      double ShearCSlope(const double k) const { return DamperSlope(shearTan, k, mt); }
      double RollC(const double k, const double R) const { return R * Damper(shearTan, k, mRoll); }
      double TwistC(const double k, const double R) const { return R * Damper(shearTan, k, mTwist); }
      double TwistCSlope(const double k, const double R) const { return R * DamperSlope(shearTan, k, mTwist); }
      double RollCSlope(const double k, const double R) const { return R * DamperSlope(shearTan, k, mRoll); }   // (fix2b piece 1b: the rolling damper's slope in k, as the twist's)
      // piece 1d: per power of u (patch_path's means take them: the damper's mean is cU times the mean of u^p), Prep's constants: no root
      double ShearCU() const { return cShearU; }
      double RollCU(const double R) const { return cRollU * R; }
      double TwistCU(const double R) const { return cTwistU * R; }
      // the limits, per unit of the normal force N: the grip Coulomb's mu; the twist the torsional Coulomb of a Hertz patch of radius a, 3 pi/16 mu a (its slope in a
      // 3 pi/16 mu); rolling muRr R, muRr = 2.34 (pa / E) tanDelta of the patch's pressure pa = N / (pi a^2) (the law's own value muP; 0 with no patch) between its floor
      // rollingMu and its cap kRollingMuMax
      double ShearLimC() const { return mu; }
      double TwistLimC(const double a) const { return kTwistLim * mu * a; }
      double TwistLimCSlope() const { return kTwistLim * mu; }
      double RollMuP(const double N, const double a) const { return a > 0.0 ? 2.34 * (N / (kPiLaw * a * a) / E) * tanDelta : 0.0; }
      double RollMu(const double muP) const { return std::max(std::min(muP, kRollingMuMax), rollingMu); }
      double RollLimC(const double N, const double a, const double R) const { return RollMu(RollMuP(N, a)) * R; }
      // the rolling limit lim = muRr R N's slopes in N and in a: between the floor and the cap muRr ~ N / a^2, dlim/dN = 2 muRr R, dlim/da = -2 muRr R N / a; at
      // either muRr is held: muRr R, 0
      void RollLimSlopes(const double muP, const double N, const double a, const double R, double &dN, double &da) const
      {
         const double muRr = RollMu(muP);
         if (muP < kRollingMuMax && muP > rollingMu && a > 0.0)
         {
            dN = 2.0 * muRr * R;
            da = -2.0 * muRr * R * N / a;
            return;
         }
         dN = muRr * R;
         da = 0.0;
      }
      double KtSlope(double d) const
      {
         if (d <= 0.0)
            return 0.0;
         double sl;
         if (kb > 0.0)
         {
            const double u = Uc(d), kc = 1.5 * kH * std::sqrt(u);
            sl = u > 0.0 ? 0.5 * ktPerA * std::sqrt(reff / u) * kb / (kc + kb) : 0.0;
         }
         else
            sl = 0.5 * ktPerA * std::sqrt(reff / d);
         if (ktb > 0.0)   // the bend across in series: dKt/dKc = (kt_b / (Kc + kt_b))^2
         {
            const double r = ktb / (ktPerA * A(d) + ktb);
            sl *= r * r;
         }
         return sl;
      }
      // Viscoelastic damping: Kuwabara-Kono F = gamma a(d) d_dot (as Hunt-Crossley, the law's own integral at a steady rate over a step: runs/2026-10-31-gate-spinner-disc/
      // patch_gs_rotor.py); the rate per gamma at depth d is a(d) Uc'(d) = dG/dd, G = 2/3 sqrt(reff) Uc^1.5, the bend in series taking its share
      double KKIntegral(const double d) const   // 2/3 sqrt(reff) d^1.5, 0 for no touch
      {
         if (d <= 0.0)
            return 0.0;
         const double u = Uc(d);
         return 2.0 / 3.0 * std::sqrt(reff) * u * std::sqrt(u);
      }
      double KKRate(const double d) const { return A(d) * (kb > 0.0 ? kb / (kb + 1.5 * kH * std::sqrt(Uc(d))) : 1.0); }
      // [Contact] damping_integral 0: the committed form (the chord for a long move, the coefficient at the mid depth dm for a short one)
      double KKStepMid(const double d0, const double d1, const double dm, double &jacTerm) const
      {
         const double top = std::max(std::fabs(d0), std::fabs(d1));
         jacTerm = gammaKK * (d1 > 0.0 ? A(d1) * (kb > 0.0 ? kb / (kb + 1.5 * kH * std::sqrt(Uc(d1))) : 1.0) : 0.0);
         if (std::fabs(d1 - d0) > 1e-3 * top && top > 0.0)
            return gammaKK * (KKIntegral(d1) - KKIntegral(d0)) / (d1 - d0);
         double c = gammaKK * A(dm);
         if (kb > 0.0 && dm > 0.0)
            c *= kb / (kb + 1.5 * kH * std::sqrt(Uc(dm)));
         return c;
      }
      // the mean of a depth-dependent coefficient c(d) over a move d0 -> d1 at a steady rate, (W(d1) - W(d0)) / (d1 - d0), W its integral from 0 (rate: c(d), integral: W(d),
      // both 0 for no touch); a short move (both touching, the change under 1 % of the depth) by 3-point Gauss quadrature (no cancellation). Left only for a coefficient
      // that is no power of u: Kt through the bend across (ktb > 0, patch_path). MeanSlope: the mean's exact change with d1, (c(d1) - mean) / (d1 - d0), a short move's
      // from the quadrature's own nodes (rateSlope: dc/dd)
      static bool ShortMove(const double d0, const double d1) { return d0 > 0.0 && d1 > 0.0 && std::fabs(d1 - d0) < 0.01 * std::max(d0, d1); }
      template <class Rate, class Integral> static auto MeanOver(const double d0, const double d1, const Rate &rate, const Integral &integral) -> decltype(rate(d0))
      {
         if (d0 <= 0.0 && d1 <= 0.0)
            return decltype(rate(d0))();
         if (ShortMove(d0, d1))
         {
            const double dm = 0.5 * (d0 + d1), g = 0.3872983346207417 * (d1 - d0);
            return (5.0 * rate(dm - g) + 8.0 * rate(dm) + 5.0 * rate(dm + g)) / 18.0;
         }
         return (integral(d1) - integral(d0)) / (d1 - d0);
      }
      template <class Rate, class RateSlope, class T> static T MeanSlope(const double d0, const double d1, const Rate &rate, const RateSlope &rateSlope, const T &mean)
      {
         if (d0 <= 0.0 && d1 <= 0.0)
            return T();
         if (ShortMove(d0, d1))   // d/dd1 of the nodes dm -+ g: 1/2 -+ 0.3873
         {
            const double dm = 0.5 * (d0 + d1), g = 0.3872983346207417 * (d1 - d0);
            return (5.0 * (0.5 - 0.3872983346207417) * rateSlope(dm - g) + 4.0 * rateSlope(dm) + 5.0 * (0.5 + 0.3872983346207417) * rateSlope(dm + g)) / 18.0;
         }
         return (rate(d1) - mean) / (d1 - d0);
      }
      // [Contact] patch_path: the patch-sized coefficients go as powers of the contact's compression u = Uc(d) (a = sqrt(reff u)): Kt = ktPerA sqrt(reff) u^0.5, its damper
      // shearTan sqrt(Kt mt) ~ u^0.25, Ktw and Kr ~ a^3 ~ u^1.5, their dampers ~ u^0.75. Pows holds the four (p05, p025, p15, p075)
      struct Pows
      {
         double p05 = 0.0, p025 = 0.0, p15 = 0.0, p075 = 0.0;
         friend Pows operator*(const double s, const Pows &a) { Pows r; r.p05 = s * a.p05; r.p025 = s * a.p025; r.p15 = s * a.p15; r.p075 = s * a.p075; return r; }
         friend Pows operator+(const Pows &a, const Pows &b) { Pows r; r.p05 = a.p05 + b.p05; r.p025 = a.p025 + b.p025; r.p15 = a.p15 + b.p15; r.p075 = a.p075 + b.p075; return r; }
         friend Pows operator-(const Pows &a, const Pows &b) { Pows r; r.p05 = a.p05 - b.p05; r.p025 = a.p025 - b.p025; r.p15 = a.p15 - b.p15; r.p075 = a.p075 - b.p075; return r; }
         friend Pows operator/(const Pows &a, const double s) { Pows r; r.p05 = a.p05 / s; r.p025 = a.p025 / s; r.p15 = a.p15 / s; r.p075 = a.p075 / s; return r; }
      };
      Pows PowRate(const double d) const { return PowRateP(At(d)); }   // u^p at depth d (0 for no touch)
      double UcSlope(const double d) const { return d > 0.0 && kb > 0.0 ? kb / (kb + 1.5 * kH * std::sqrt(Uc(d))) : 1.0; }   // dUc/dd: the contact's share of a depth change
      // the loss tangent's dashpot on the contact's own compression u = Uc(d): c(u) = tanDelta sqrt(1.5 kH m) u^(1/4) (= tanDelta sqrt(1.5 F m / u), Hertz), per unit of d c(Uc) Uc'
      double LossRate(const double d) const { return d > 0.0 ? tanDelta * std::sqrt(1.5 * kH * mRed) * std::sqrt(std::sqrt(Uc(d))) * UcSlope(d) : 0.0; }
      // Hunt-Crossley 1.5 alpha F on the contact's own compression through a bend in series: per unit of d 1.5 alpha F_c(Uc) Uc' (the contact's stored energy, not the bend's)
      double HCBendRate(const double d) const { if (d <= 0.0) return 0.0; const double u = Uc(d); return 1.5 * alpha * kH * u * std::sqrt(u) * UcSlope(d); }
      // [Contact] damping_integral: the patch of the depth dE whose elastic force is f, F(dE) = f (the law's own inverse), a = A(dE), and its slope da/df = A'(dE) / K(dE).
      // Hertz with or without a bend: Uc = (f / kH)^(2/3), a = sqrt(reff Uc), da/df = a / (3 f). With the layer (cL > 0): dE by Newton on the convex F from the Hertz depth above it.
      // (f is the step's mean elastic force, kH M(1.5) over the path: its cube root is no polynomial in q, so the cube root stays; piece 1b. It is not the path's patch
      // either: a(fe)^2 / reff = M(1.5)^(2/3), not M(1/2) nor u at either end, but for a vanishing move; piece 1d, patch_vs_closed.py. Prep first: sqrt(reff) held)
      void PatchOfForce(const double f, double &a, double &dadf) const
      {
         a = dadf = 0.0;
         if (f <= 0.0)
            return;
         if (cL <= 0.0 || kb > 0.0)   // (the bend's law has no layer: F = kH Uc^1.5)
         {
            a = sqrtReff * std::cbrt(f / kH);
            dadf = a / (3.0 * f);
            return;
         }
         if (g_lawFixes)   // the layer by its s (piece 1d): a = sqrt(reff) s, da/df = (1/2 sqrt(reff) / s) / K(d), K from s and x (no root)
         {
            const double s = LayerS(f), d = s * s, w = 1.0 / (hL - d), x = d * w;
            a = sqrtReff * s;
            dadf = 0.5 * sqrtReff / (s * (1.5 * kH * s + 3.0 * cL * x * x * hL * w * w));
            return;
         }
         const double d = DepthOfForce(f);
         a = A(d);
         const double k = K(d);
         dadf = k > 0.0 ? ASlope(d) / k : 0.0;
      }
      // the law's own inverse: the depth d whose elastic force is f, F(d) = f. Hertz: Uc = (f / kH)^(2/3), d = Uc + f / kb through a bend; with the layer (cL > 0) by
      // Newton (the cord's patch takes it too): law_fixes 1 in s (LayerS); 0 today's, in d from the Hertz depth (it ran out of its 60 steps past f ~ kH hL^1.5: twice the
      // depth at d / hL 0.5; piece 1d, out_harness1d.txt)
      double DepthOfForce(const double f) const
      {
         if (f <= 0.0)
            return 0.0;
         const double c = std::cbrt(f / kH), u = c * c;   // (f / kH)^(2/3): the cube root squared, not pow (piece 1d)
         if (cL <= 0.0 || kb > 0.0)
            return kb > 0.0 ? u + f / kb : u;
         if (g_lawFixes)
         {
            const double s = LayerS(f);
            return s * s;
         }
         double d = std::min(u, hL * (1.0 - 1e-9));
         for (int i = 0; i < 60; i++)
         {
            const double k = K(d);
            if (k <= 0.0)
               break;
            const double dd = (F(d) - f) / k;
            d = std::max(d - dd, 0.5 * d);
            if (std::fabs(dd) <= 1e-14 * d)
               break;
         }
         return d;
      }
      // with the layer (no bend): s = sqrt(d) of F(d) = kH s^3 + cL x^3 = f, x = s^2 / (hL - s^2), by Newton in s (rational in s: no root per step; convex and rising in s,
      // so from above it comes down to the root). Start: the smaller of the two one-term roots, both above it: Hertz alone cbrt(f / kH), the layer alone sqrt(hL xL / (1 + xL)),
      // xL = cbrt(f / cL)
      double LayerS(const double f) const
      {
         const double xL = std::cbrt(f / cL);
         double s = std::min(std::cbrt(f / kH), std::sqrt(hL * xL / (1.0 + xL)));
         for (int i = 0; i < 60; i++)
         {
            const double d = s * s, w = 1.0 / (hL - d), x = d * w;
            const double ds = (kH * d * s + cL * x * x * x - f) / (3.0 * kH * d + 6.0 * cL * x * x * s * hL * w * w);   // g / (dg/ds), dx/ds = 2 s hL / (hL - d)^2
            s -= ds;
            if (std::fabs(ds) <= 5e-15 * s)
               break;
         }
         return s;
      }
      // hit_law_end (HitCostDesign E1): the normal damping coefficient at depth d, force per depth rate: the rates whose integrals over a move damping_integral takes
      // (Kuwabara-Kono gamma a(d) Uc'(d), Hunt-Crossley 1.5 alpha F (through a bend: on the contact's own compression), the loss tangent's dashpot)
      double RateC(const double d) const
      {
         if (d <= 0.0)
            return 0.0;
         double c = gammaKK > 0.0 ? gammaKK * KKRate(d) : kb > 0.0 ? HCBendRate(d) : 1.5 * alpha * F(d);
         if (normalLoss && tanDelta > 0.0)
            c += LossRate(d);
         return c;
      }
      // [Contact] damping_integral 0 (the committed forms) and the cord's stretch: the normal damping coefficient at the mid-step depth d and mean spring force fMean
      double DampC(const double d, const double fMean) const
      {
         double c = gammaKK > 0.0 ? (d > 0.0 ? gammaKK * A(d) : 0.0) : 1.5 * alpha * fMean;
         if (kb > 0.0 && d > 0.0)   // the contact takes its share of the approach rate
            c *= kb / (kb + 1.5 * kH * std::sqrt(Uc(d)));
         if (d > 0.0 && normalLoss && tanDelta > 0.0)
            c += tanDelta * std::sqrt(1.5 * F(d) * mRed / d);
         return c;
      }

      // ---- the step's entries (EngineDesign 8.5): a depth point and a step path, then every term from them (Prep first) ----
      // a depth point: d, the contact's share u = Uc(d) (with no bend u = d), s = sqrt(u) (the round's one square root of the depth), q = sqrt(s); us = dUc/dd
      struct Pt
      {
         double d = 0.0, u = 0.0, s = 0.0, q = 0.0, us = 1.0;
      };
      // a point at any depth, held nowhere (a depth not the contact's own: a level piece's, the probed mid depth, a hinge term's); hint: a nearby s for the bend's Newton;
      // wantQ false: no q (its root) for a point that needs only u and s
      Pt PtOf(const double d, const double hint = 0.0, const bool wantQ = true) const
      {
         Pt p;
         p.d = d;
         if (d > 0.0)
         {
            p.s = UcS(d, hint);
            p.u = kb > 0.0 ? p.s * p.s : d;
            p.q = wantQ ? std::sqrt(p.s) : 0.0;
            if (kb > 0.0)
               p.us = kb / (kb + 1.5 * kH * p.s);
         }
         return p;
      }
      Pt At(const double d) const { return PtOf(d); }   // a point, held nowhere (the squash solve's iterates, a local hit's rounds: their caller holds the start)
      // the contact's own path points with the bend in series (piece 1d; Item::Elastic, the squash solve's start): the last two depths' points are held (memo), so a step's start point is computed once, as
      // the last step's end, and each round computes only its new end depth: s = sqrt(u) and q = sqrt(s), the round's one root (the depth's fourth root); with the bend s by
      // Newton from the last point's s. A depth equal to a held one (to the bit) gives the held point; Prep (after any of the law's values change) drops them
      mutable Pt memo[2];
      mutable int memoLast = 0;
      Pt AtHeld(const double d) const
      {
         if (d <= 0.0 || kb <= 0.0)   // (no bend: the end's two square roots cost about 2 ns more than a held start, the memo's look-up and store about 8: not held; the bend's
            return PtOf(d);          // Newton is held: 154 against 199 ns a round; piece 1d, out_harness1d.txt (4))
         if (memo[memoLast].d == d)
            return memo[memoLast];
         const int o = 1 - memoLast;
         if (memo[o].d == d)
         {
            memoLast = o;
            return memo[o];
         }
         memo[o] = PtOf(d, memo[memoLast].d > 0.0 ? memo[memoLast].s : 0.0);
         memoLast = o;
         return memo[o];
      }
      // a step's depth path d0 -> d1. The exact mean of u^p over u0 .. u1, M(p) = (u1^(p+1) - u0^(p+1)) / ((p+1)(u1 - u0)), factorised in s and q (every term positive:
      // no cancellation, a vanishing move included): with A = s1 + s0, B = q1 + q0, P = s1 s0, Q = q1 q0, Uu = u1 + u0
      //   M(1/4) = (Uu + P + Q A) / (1.25 B A), M(1/2) = (u1 + P + u0) / (1.5 A), M(3/4) = (Uu (A + Q) + Q P) / (1.75 B A), M(1) = Uu / 2,
      //   M(5/4) = (u1^2 + u0^2 + u1 u0 + Uu (P + Q A)) / (2.25 B A), M(3/2) = (u1^2 + u0^2 + P (Uu + P)) / (2.5 A), M(2) = (u1^2 + u1 u0 + u0^2) / 3.
      // Over the depth (weight dd = (1 + b s) du, b = 1.5 kH / kb, 0 = no bend): the mean of u^p per unit of d is (M(p) + b M(p + 1/2)) / den, of u^p du/dd is
      // M(p) / den, den = (d1 - d0) / (u1 - u0) = 1 + b M(1/2)
      struct Path
      {
         Pt p0, p1;
         bool both = false;   // both ends pressed: the closed forms
         double dd = 0.0;     // d1 - d0
         double A = 0.0, B = 0.0, P = 0.0, Q = 0.0, Uu = 0.0;
         double b = 0.0, den = 1.0, m05 = 0.0;   // the bend's b, den, M(1/2)
         double M025() const { return (Uu + P + Q * A) / (1.25 * B * A); }
         double M075() const { return (Uu * (A + Q) + Q * P) / (1.75 * B * A); }
         double M1() const { return 0.5 * Uu; }
         double M125() const { return (p1.u * p1.u + p0.u * p0.u + p1.u * p0.u + Uu * (P + Q * A)) / (2.25 * B * A); }
         double M15() const { return (p1.u * p1.u + p0.u * p0.u + P * (Uu + P)) / (2.5 * A); }
         double M2() const { return (p1.u * p1.u + p1.u * p0.u + p0.u * p0.u) / 3.0; }
         // their slopes in s1 (s1 = sqrt(u1); ds1/dd1 = us1 / (2 s1)): d/ds1 of (R / (c A)) = (R' A - R) / (c A^2)
         double M05S() const { return ((2.0 * p1.s + p0.s) * A - (p1.u + P + p0.u)) / (1.5 * A * A); }
         double M15S() const
         {
            const double s1 = p1.s, s0 = p0.s, u1 = p1.u, u0 = p0.u;
            return ((4.0 * u1 * s1 + 3.0 * u1 * s0 + 2.0 * s1 * u0 + u0 * s0) * A - (u1 * u1 + u0 * u0 + P * (Uu + P))) / (2.5 * A * A);
         }
         double M2S() const { return (4.0 * p1.u * p1.s + 2.0 * p1.s * p0.u) / 3.0; }
      };
      Path PathOf(const Pt &p0, const Pt &p1) const
      {
         Path P;
         P.p0 = p0;
         P.p1 = p1;
         P.dd = p1.d - p0.d;
         P.both = p0.d > 0.0 && p1.d > 0.0;
         if (P.both)
         {
            P.A = p1.s + p0.s;
            P.B = p1.q + p0.q;
            P.P = p1.s * p0.s;
            P.Q = p1.q * p0.q;
            P.Uu = p1.u + p0.u;
            P.m05 = (p1.u + P.P + p0.u) / (1.5 * P.A);
            if (kb > 0.0)
            {
               P.b = 1.5 * kH / kb;
               P.den = 1.0 + P.b * P.m05;
            }
         }
         return P;
      }
      // Hertz and its slope from a point (with no bend and no layer: kH u s, 1.5 kH s)
      double FP(const Pt &p) const
      {
         if (p.d <= 0.0)
            return 0.0;
         double f = kH * p.u * p.s;
         if (kb <= 0.0 && cL > 0.0)
         {
            const double x = p.d / (hL - p.d);
            f += cL * x * x * x;
         }
         return f;
      }
      double KP(const Pt &p) const
      {
         if (p.d <= 0.0)
            return 0.0;
         if (kb > 0.0)
         {
            const double kc = 1.5 * kH * p.s;
            return kc * kb / (kc + kb);
         }
         double k = 1.5 * kH * p.s;
         if (cL > 0.0)
         {
            const double u = hL - p.d, x = p.d / u;
            k += cL * 3.0 * x * x * (1.0 / u + p.d / (u * u));
         }
         return k;
      }
      // the patch from depth a = sqrt(reff u) and its springs
      double AP(const Pt &p) const { return sqrtReff * p.s; }
      double KtP(const Pt &p) const { return KtOfA(AP(p)); }
      double ASlopeP(const Pt &p) const { return p.d > 0.0 && p.u > 0.0 ? 0.5 * sqrtReff / p.s * p.us : 0.0; }   // da/dd = 1/2 sqrt(reff / u) Uc'(d)
      double KrP(const Pt &p) const { const double a = AP(p); return krA * a * a * a; }
      double KtwP(const Pt &p) const { const double a = AP(p); return kTwistK * krA * a * a * a; }
      double KtwSlopeP(const Pt &p) const { const double a = AP(p); return a > 0.0 ? 3.0 * KtwP(p) * ASlopeP(p) / a : 0.0; }   // dKtw/dd = 3 Ktw a' / a (Ktw ~ a^3)
      double KrSlopeP(const Pt &p) const { const double a = AP(p); return a > 0.0 ? 3.0 * KrP(p) * ASlopeP(p) / a : 0.0; }     // dKr/dd = 3 Kr a' / a (Kr ~ a^3; fix2b piece 1b)
      // piece 1d: the springs' dampers at a point from its s and q (no root): shearTan sqrt(KtU u^0.5 mt) = cShearU q; sqrt(KrU u^1.5 1.4 mRed R^2) = cRollU R s q; the twist's
      // cTwistU R s q. The bend across (ktb > 0): Kt is no power of u, its damper takes its own root (ShearC)
      double ShearCP(const Pt &p) const { return ktb > 0.0 ? ShearC(KtP(p)) : cShearU * p.q; }
      double RollCP(const Pt &p, const double R) const { return cRollU * R * (p.s * p.q); }
      double TwistCP(const Pt &p, const double R) const { return cTwistU * R * (p.s * p.q); }
      // the stored elastic energy V and the normal damping coefficient RateC at a point (no root): Hertz 0.4 kH u^2 s (+ the layer, + the bend's 1/2 kb (d - u)^2); KK gamma a Uc',
      // Hunt-Crossley through a bend 1.5 alpha kH u s Uc', else 1.5 alpha F; the loss tangent's dashpot lossC q Uc'
      double VP(const Pt &p) const
      {
         if (p.d <= 0.0)
            return 0.0;
         const double hz = 0.4 * kH * p.u * p.u * p.s;
         if (kb > 0.0)
            return hz + 0.5 * kb * (p.d - p.u) * (p.d - p.u);
         return hz + (cL > 0.0 ? cL * W(p.d) : 0.0);
      }
      double RateCP(const Pt &p) const
      {
         if (p.d <= 0.0)
            return 0.0;
         double c = gammaKK > 0.0 ? gammaKK * sqrtReff * p.s * p.us : kb > 0.0 ? 1.5 * alpha * kH * p.u * p.s * p.us : 1.5 * alpha * FP(p);
         if (normalLoss && tanDelta > 0.0)
            c += lossC * p.q * p.us;
         return c;
      }
      // the elastic chord over the path (V(d1) - V(d0)) / (d1 - d0) = the mean of F over the depth: Hertz kH M(1.5) (through the bend kH (M(1.5) + b M(2)) / den), plus the layer's
      double ChordP(const Path &P) const
      {
         const Pt &a = P.p0, &b = P.p1;
         if (a.d <= 0.0 && b.d <= 0.0)
            return 0.0;
         if (!g_lawFixes && std::fabs(P.dd) < 1e-13)   // (law_fixes 0: today's mid-depth force for a move under 1e-13 m, pressed or not)
            return F(0.5 * (a.d + b.d));
         if (P.both)   // the closed forms (exact for any move, a vanishing one included)
            return kb > 0.0 ? kH * (P.M15() + P.b * P.M2()) / P.den : kH * P.M15() + LayerChord(a.d, b.d);
         if (std::fabs(P.dd) < 1e-13)   // (an unpressed end within 1e-13 m of the other: both at the touch)
            return F(0.5 * (a.d + b.d));
         if (kb > 0.0)
            return (V(b.d) - V(a.d)) / P.dd;
         return 0.4 * kH * (b.u * b.u * b.s - a.u * a.u * a.s) / P.dd + LayerChord(a.d, b.d);   // (an unpressed end: u = s = 0)
      }
      // the elastic chord fe and its slope kc = dfe/dd1. Both pressed: the closed forms' own slope (Hertz kH dM(3/2)/dd1; through the bend the quotient's; the layer's
      // from its Gauss nodes for a short move): (F(d1) - fe) / (d1 - d0), the same slope, cancels to eps F / (K dd) for a short move. An unpressed end: that form (dd >= d1),
      // K / 2 for a vanishing move
      void ElasticP(const Path &P, double &fe, double &kc) const
      {
         if (P.both && g_lawFixes)   // (law_fixes 0: today's slope (F(d1) - fe) / (d1 - d0) for a pressed path too, below)
         {
            const double ds = P.p1.us / (2.0 * P.p1.s);   // ds1/dd1
            if (kb > 0.0)
            {
               const double num = P.M15() + P.b * P.M2(), dnum = P.M15S() + P.b * P.M2S(), dden = P.b * P.M05S();
               fe = kH * num / P.den;
               kc = kH * (dnum * P.den - num * dden) / (P.den * P.den) * ds;
               return;
            }
            double fl;
            kc = kH * P.M15S() * ds + LayerChordSlope(P.p0.d, P.p1.d, fl);
            fe = kH * P.M15() + fl;
            return;
         }
         fe = ChordP(P);
         kc = std::fabs(P.dd) > 1e-13 ? (FP(P.p1) - fe) / P.dd : 0.5 * K(std::max(std::max(0.5 * (P.p0.d + P.p1.d), P.p1.d), 0.0));
      }
      // the layer chord's slope in d1: a short move (LayerChord's Gauss) the nodes' own slope, else (F_layer(d1) - chord) / (d1 - d0); fl the chord itself (= LayerChord)
      double LayerChordSlope(const double d0, const double d1, double &fl) const
      {
         fl = 0.0;
         if (cL <= 0.0)
            return 0.0;
         if (d0 > 0.0 && d1 > 0.0 && std::fabs(d1 - d0) < 0.01 * (hL - std::max(d0, d1)))
         {
            const double dm = 0.5 * (d0 + d1), g = 0.3872983346207417 * (d1 - d0);
            double y[3], yp[3];
            const double x[3] = { dm - g, dm, dm + g };
            for (int i = 0; i < 3; i++)   // y = (x / (hL - x))^3 and its slope 3 (x / (hL - x))^2 hL / (hL - x)^2: one division per node
            {
               const double iu = 1.0 / (hL - x[i]), r = x[i] * iu;
               y[i] = r * r * r;
               yp[i] = 3.0 * r * r * hL * iu * iu;
            }
            fl = cL * (5.0 * y[0] + 8.0 * y[1] + 5.0 * y[2]) / 18.0;
            return cL * (5.0 * (0.5 - 0.3872983346207417) * yp[0] + 4.0 * yp[1] + 5.0 * (0.5 + 0.3872983346207417) * yp[2]) / 18.0;
         }
         fl = LayerChord(d0, d1);
         const double x = d1 > 0.0 ? d1 / (hL - d1) : 0.0;
         return (cL * x * x * x - fl) / (d1 - d0);
      }
      // a mean over the path of a coefficient c = C u^p du/dd per unit of d (p = k/4, k = 1, 2, 6); integral C u^(p+1) / (p+1) from 0 (an unpressed end: 0); jac its rate at d1
      double MeanDu(const Path &P, const int k, const double C, double &jac) const
      {
         const Pt &a = P.p0, &b = P.p1;
         jac = b.d > 0.0 ? C * PowQ(b, k) * b.us : 0.0;
         if (a.d <= 0.0 && b.d <= 0.0)
            return 0.0;
         if (P.both)
            return C * (k == 2 ? P.m05 : k == 1 ? P.M025() : P.M15()) / P.den;
         const double c = 1.0 / (1.0 + 0.25 * k);
         return C * c * ((b.d > 0.0 ? b.u * PowQ(b, k) : 0.0) - (a.d > 0.0 ? a.u * PowQ(a, k) : 0.0)) / P.dd;
      }
      static double PowQ(const Pt &p, const int k)   // u^(k/4) from the point (k = 1, 2, 3, 6)
      {
         switch (k)
         {
         case 1: return p.q;
         case 2: return p.s;
         case 3: return p.s * p.q;
         default: return p.u * p.s;
         }
      }
      // [Contact] damping_integral: Kuwabara-Kono gamma (G(d1) - G(d0)) / (d1 - d0), the loss tangent's dashpot, Hunt-Crossley through a bend; jacTerm the exact slope
      // d(c (d1 - d0))/dd1 = c(d1), the rate at the end depth
      double KKStepP(const Path &P, double &jacTerm) const { const double c = gammaKK * MeanDu(P, 2, sqrtReff, jacTerm); jacTerm *= gammaKK; return c; }
      double LossStepP(const Path &P, double &jacTerm) const { return MeanDu(P, 1, lossC, jacTerm); }
      double HCBendStepP(const Path &P, double &jacTerm) const { return MeanDu(P, 6, 1.5 * alpha * kH, jacTerm); }
      // the normal damping over the step (damping_integral): cD the coefficient (KK's integral form, Hunt-Crossley through a bend, else Hunt-Crossley's 1.5 alpha fe on the
      // chord; plus the loss tangent's dashpot), cDs = d(cD (d1 - d0))/dd1 (for 1.5 alpha fe: 1.5 alpha (fe + kc dd)); fe, kc the step's elastic chord and slope
      void DampingP(const Path &P, const double fe, const double kc, double &cD, double &cDs) const
      {
         double sl = 0.0;
         if (gammaKK > 0.0)
         {
            cD = KKStepP(P, sl);
            cDs = sl;
         }
         else if (kb > 0.0)
         {
            cD = HCBendStepP(P, sl);
            cDs = sl;
         }
         else
         {
            cD = 1.5 * alpha * fe;
            cDs = 1.5 * alpha * (fe + kc * P.dd);
         }
         if (normalLoss && tanDelta > 0.0)
         {
            cD += LossStepP(P, sl);
            cDs += sl;
         }
      }
      // the normal-only entry (the squash solve): the step's push N = max(0, fe + cD dd / h) and its slope dN/dd1
      void NormalP(const Path &P, const double h, double &fe, double &N, double &dN) const
      {
         double kc, cD, cDs;
         ElasticP(P, fe, kc);
         DampingP(P, fe, kc, cD, cDs);
         N = std::max(0.0, fe + cD * P.dd / h);
         dN = N > 0.0 ? kc + cDs / h : 0.0;
      }
      // u^p at a point (p = 0.5, 0.25, 1.5, 0.75)
      static Pows PowRateP(const Pt &p)
      {
         Pows r;
         if (p.d <= 0.0)
            return r;
         r.p05 = p.s;
         r.p025 = p.q;
         r.p15 = p.u * p.s;
         r.p075 = p.s * p.q;
         return r;
      }
      // [Contact] patch_path: the means of u^p over the step's depth path (weight dd) and their slopes in d1: (M(p) + b M(p + 1/2)) / den; an unpressed end by the
      // integral u^(p+1)/(p+1) + b u^(p+1.5)/(p+1.5) and the slope (u1^p - mean) / (d1 - d0)
      void PatchMeansP(const Path &P, Pows &mean, Pows &slope) const
      {
         mean = slope = Pows();
         const Pt &a = P.p0, &b = P.p1;
         if (a.d <= 0.0 && b.d <= 0.0)
            return;
         if (P.both)
         {
            // the means: (M(p) + b M(p + 1/2)) / den; their slopes in d1 from the sums S_n = sum_k q1^(n-1-k) q0^k, T_n = dS_n/dq1 (M(k/4) = S_(k+4) / ((1 + k/4) S_4);
            // dq1/dd1 = us1 / (4 s1 q1))
            const double q0 = a.q, q1 = b.q;
            double S[13], T[13];
            S[1] = 1.0;
            T[1] = 0.0;
            double q0n = q0;
            const int nTop = kb > 0.0 ? 12 : 10;
            for (int n = 1; n < nTop; n++, q0n *= q0)
            {
               S[n + 1] = q1 * S[n] + q0n;
               T[n + 1] = S[n] + q1 * T[n];
            }
            const auto MS = [&](const int k) { return (T[k + 4] * S[4] - S[k + 4] * T[4]) / ((1.0 + 0.25 * k) * S[4] * S[4]); };   // dM(k/4)/dq1
            const double dq = b.us / (4.0 * b.s * b.q);
            if (kb <= 0.0)
            {
               mean.p05 = P.m05;
               mean.p025 = P.M025();
               mean.p15 = P.M15();
               mean.p075 = P.M075();
               slope.p05 = MS(2) * dq;
               slope.p025 = MS(1) * dq;
               slope.p15 = MS(6) * dq;
               slope.p075 = MS(3) * dq;
               return;
            }
            const double bb = P.b, den = P.den, dden = bb * MS(2);
            const double m[4] = { P.m05 + bb * P.M1(), P.M025() + bb * P.M075(), P.M15() + bb * P.M2(), P.M075() + bb * P.M125() };
            const double dm[4] = { MS(2) + bb * MS(4), MS(1) + bb * MS(3), MS(6) + bb * MS(8), MS(3) + bb * MS(5) };
            double sl[4];
            for (int j = 0; j < 4; j++)
               sl[j] = (dm[j] * den - m[j] * dden) / (den * den) * dq;
            mean.p05 = m[0] / den; mean.p025 = m[1] / den; mean.p15 = m[2] / den; mean.p075 = m[3] / den;
            slope.p05 = sl[0]; slope.p025 = sl[1]; slope.p15 = sl[2]; slope.p075 = sl[3];
            return;
         }
         const auto I = [this](const Pt &p) {
            Pows r;
            if (p.d <= 0.0)
               return r;
            const double u = p.u, s = p.s, q = p.q, b = kb > 0.0 ? 1.5 * kH / kb : 0.0;
            r.p05 = u * s / 1.5 + b * u * u / 2.0;
            r.p025 = u * q / 1.25 + b * u * s * q / 1.75;
            r.p15 = u * u * s / 2.5 + b * u * u * u / 3.0;
            r.p075 = u * s * q / 1.75 + b * u * u * q / 2.25;
            return r;
         };
         mean = (I(b) - I(a)) / P.dd;
         slope = (PowRateP(b) - mean) / P.dd;
      }
      // the stored energy of a pressed contact at a point with its springs' stretches (only when asked: the energy book)
      double StoredP(const Pt &p, const double xt2, const double xr2, const double xw2) const
      {
         if (p.d <= 0.0)
            return 0.0;
         const double a = AP(p);
         return VP(p) + 0.5 * KtOfA(a) * xt2 + 0.5 * krA * a * a * a * xr2 + 0.5 * kTwistK * krA * a * a * a * xw2;
      }
   };
   // ---- the line law (StaticSurfaceDesign 8 R1, R5; paper runs/2026-12-05-ring/ring_core.py, runs/2026-12-05-p6/E_ring_fric.py): a ball of radius R pressing a line (a rim)
   // along its length. Per unit length of the line: energy e = c delta^2, delta(s) = R - |centre - q(s)| (sharp in depth, as every edge), c = 3 kH / (8 sqrt(2 R)) (calibrated on a
   // straight line: the integral of c (d - s^2 / 2R)^2 over |s| < sqrt(2 R d) is c d^2.5 sqrt(2 R) 16 / 15 = 0.4 kH d^2.5, the point law, to O(d / R)); kH = 4/3 E* sqrt(reff) of
   // the point law with today's edge fade (reff per node). A node of a Gauss sum over the touching span stands for the length W (m) about it. Its grip per unit length (R5):
   // kt = 2 sqrt(2) Gs sqrt(reff / R) (the same calibration on Mindlin's 8 Gs sqrt(reff d)), the node's shear stiffness kt W
   inline double LineC(const double kH, const double R) { return 3.0 * kH / (8.0 * std::sqrt(2.0 * R)); }   // c (N/m^2 per m: energy per length per delta^2)
   inline double LineV(const double c, const double W, const double delta) { return delta > 0.0 ? c * W * delta * delta : 0.0; }   // the node's energy (J)
   inline double LineF(const double c, const double W, const double delta) { return delta > 0.0 ? 2.0 * c * W * delta : 0.0; }   // its force along its normal (N): dV/ddelta
   inline double LineK(const double c, const double W, const double delta) { return delta > 0.0 ? 2.0 * c * W : 0.0; }   // its slope dF/ddelta (N/m)
   inline double LineKt(const double Gs, const double reff, const double R) { return 2.0 * std::sqrt(2.0) * Gs * std::sqrt(reff / R); }   // kt, grip stiffness per length (N/m per m)
}
