#pragma once
// soft_cut (ContactIdentityDesign 5.2 LAW, piece P3a; runs/2026-12-13-lead/brief_p3a.md): a dent cut by the edges it shares with its pressed neighbours on one object.
// Pure SI, no VPX types (ModelStandards 2e): the offline test (runs/2026-12-13-lead/eng/p3a) runs this same code.
//
// THE LAW. A dent is the ball pressing one flat surface: depth d along the surface's normal n, foot f (the ball centre's projection on the plane). In the soft-surface form
// that equals Hertz on a whole flat (xssoft.md item 2), the surface carries the pressure p = k sqrt(g) over the ball's overlap g(x) = d - |x - f|^2 / (2R) (the paraboloid ball,
// as Hertz), k = 3 kH / (4 pi R): its energy U = integral of (2/3) k g_+^1.5 over the plane is 0.4 kH d^2.5 (Hertz) exactly. Two pressed dents of one object that share an
// edge each count only their own side of that edge's line: the integral runs over the dent's KEPT region, the intersection of the half-planes m_k . x >= o_k of its cut lines
// (convex: a fold gives one line, a pit two or more). Nothing is subtracted; at a flat (both sides one plane) the two kept regions tile the plane: one Hertz dent exactly.
//
// THE CLOSED FORM (polar fan about the foot; Green's theorem on the kept polygon Q): for any w(rho), integral_Q w dA = sum over Q's edges of integral W(rho(phi)) dphi,
// W(rho) = integral_0^rho w(r) r dr, phi the signed angle each edge subtends at the foot (so a foot outside Q is exact too). With w = g_+^(mu - 1):
// W = (R / mu) [d^mu - g_+(rho)^mu]. Q = the kept half-planes clipped to a square of half-size 2 sqrt(2Rd) about the foot (wholly outside the dent: its edges add d^mu dphi).
// One straight edge at signed foot distance p (> 0: the foot on its kept side), the edge's points s0 .. s1 along its direction t from the foot's projection:
//   C_mu = d^mu dphi - J_mu (summed: d^mu Phi - sum J_mu, Phi Q's total angle at the foot, exact from the foot's side of each line: see the fan loop),  J_mu = integral_s0^s1 p (a - s^2 / 2R)_+^mu / (p^2 + s^2) ds,  a = d - p^2 / 2R (the line's own depth in the dent),
//   s = S sin(th), S = sqrt(2 R a), q = |p| / S:  J_mu = sign(p) a^mu [F_n(th1) - F_n(th0)], n = 2 mu + 1, A' = atan2(sqrt(1 + q^2) sin th, q cos th) (elementary: atan, asin):
//   F_6 = (1+q^2)^2.5 A' - 3q (1+q^2)^2 th + 3q (1+q^2)(q^2 th + S2) - q (q^4 th + 2 q^2 S2 + S4)
//   F_4 = (1+q^2)^1.5 A' - 2q (1+q^2) th + q^3 th + q S2
//   F_2 = (1+q^2)^0.5 A' - q th,     S2 = th/2 - sin(2th)/4, S4 = 3th/8 - sin(2th)/4 + sin(4th)/32
//   (the q form has no division by p or S: its rounding is eps a^mu for small q and eps (p^2 / 2R)^mu for large q, both under eps d^mu: absolute in the dent's own scale;
//   but far from the line J ~ a^mu / q while F_n's terms grow as q^(2 mu) (relative error eps q^(2 mu + 1)), so there (q >= 2) J is summed by its series in 1/q^2 instead, relative to its own size: see Dseries).
//   p == 0 (the foot on the edge's line): the integrand p (d^mu - g^mu) / (p^2 + s^2) is 0 there, so the edge adds exactly 0 to the fan (its foot slopes stay).
// Energy and depth slopes:  U = (4kR/15) sum C_2.5,  U_d = (2kR/3) sum C_1.5 (the dent's load),  U_dd = kR sum C_0.5.
// Foot slopes (U depends on f only through g(x - f), so d/df = -grad_x; divergence theorem onto the edges, g_+ = 0 on the square):
//   U_f = sum (2/3) k m B_1.5,  U_df = sum k m B_0.5,  B_nu = integral_s0^s1 (a - s^2 / 2R)_+^nu ds = a^nu S [G(th1) - G(th0)], G_1.5 = 3th/8 + sin(2th)/4 + sin(4th)/32, G_0.5 = th/2 + sin(2th)/4
//   U_ff = sum (2/3) k [ -(1.5 p / R) B_0.5 m m^T + (g0^1.5 - g1^1.5) m t^T ],  g_i = a cos^2(th_i) the overlap at the edge's ends (polygon vertices: fixed in the plane)
// m = the edge's inward unit normal (the kept side), t its direction (the polygon counter-clockwise: m = (-t_y, t_x)).
// On the ball's centre c (d = R - n . (c - x0), f = (e1, e2) . (c - x0)): grad U = -n U_d + E^T U_f, Hess U = n n^T U_dd - n (E^T U_df)^T - (E^T U_df) n^T + E^T U_ff E.
// Line-offset slopes (U depends on the foot only through each line's offset relative to it, o_k = o_abs,k - m_k . f; the line's place may depend on the centre, Cut3):
//   U_o_k = -(2/3) k B_1.5(k), U_o_k d = -k B_0.5(k), U_o_k o_k = -(2/3) k [1.5 (p/R) B_0.5 + g1^1.5 ds1/do - g0^1.5 ds0/do], U_o_k o_j = -(2/3) k (+-) g_V^1.5 / (m_j . t_k)
//   at the vertex V the two lines share (ds/do_k = (t_k . t_j) / (m_k . t_j): the vertex slides along line j); so U_f = -sum m_k U_o_k, U_ff = sum m_k m_j^T U_o_k o_j.
// Kinks: a cut line entering the dent (a = 0: the cut part grows as (W0 - p)^3, so U, its slope and its Hessian are continuous there), the dent's birth (d = 0, as Hertz).
#include <algorithm>
#include <cmath>
#include <vector>

namespace SoftCut
{
   // a cut line in the dent's plane frame, relative to the foot (the foot at the origin): kept side m . x >= o (m unit); the foot's signed distance p = -o (> 0: on the kept side)
   struct Line2
   {
      double mx = 0.0, my = 0.0, o = 0.0;
   };
   // the dent's energy and its exact slopes in (d, f): U, U_d, U_dd, U_f, U_df, U_ff (symmetric)
   struct Dent2
   {
      double U = 0.0, Ud = 0.0, Udd = 0.0, Uf[2] = { 0.0, 0.0 }, Udf[2] = { 0.0, 0.0 }, Uff[2][2] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
   };
   constexpr double kPi = 3.14159265358979323846;

   // one edge's elementary terms (see the header): F_n at angle th for the q form (J's closed form), G_n (the chord integrals B)
   inline void Fn(const double q, const double th, const double sn, const double cs, double &F6, double &F4, double &F2)
   {
      const double q2 = q * q, s2t = 2.0 * sn * cs, c2t = cs * cs - sn * sn, s4t = 2.0 * s2t * c2t;
      const double S2 = 0.5 * th - 0.25 * s2t, S4 = 0.375 * th - 0.25 * s2t + s4t / 32.0;
      const double r1 = std::sqrt(1.0 + q2), Ap = std::atan2(r1 * sn, q * cs);
      const double r2 = 1.0 + q2;
      F6 = r2 * r2 * r1 * Ap - 3.0 * q * r2 * r2 * th + 3.0 * q * r2 * (q2 * th + S2) - q * (q2 * q2 * th + 2.0 * q2 * S2 + S4);
      F4 = r2 * r1 * Ap - 2.0 * q * r2 * th + q2 * q * th + q * S2;
      F2 = r1 * Ap - q * th;
   }
   inline void Gn(const double th, const double sn, const double cs, double &G4, double &G2)
   {
      const double s2t = 2.0 * sn * cs, c2t = cs * cs - sn * sn, s4t = 2.0 * s2t * c2t;
      G4 = 0.375 * th + 0.25 * s2t + s4t / 32.0;
      G2 = 0.5 * th + 0.25 * s2t;
   }
   // J's angle integral D_n = integral_th0^th1 cos^n th q / (q^2 + sin^2 th) dth (n = 6, 4, 2; J_mu = sign(p) a^mu D_n) by its convergent series, the same function as F_n(th1) - F_n(th0)
   // in another exact form. For q > 1, q / (q^2 + sin^2 th) = (1/q) sum_k (-sin^2 th / q^2)^k, so D_n = sum_k (-1)^k q^-(2k+1) I_{n,k}, I_{n,k} = integral cos^n th sin^2k th dth:
   //   I_{n,0} = ([cos^(n-1) th sin th] + (n-1) I_{n-2,0}) / n (I_{0,0} = th1 - th0); in k by parts I_{n,k} = ((2k-1) I_{n,k-1} - [sin^(2k-1) th cos^(n+1) th]) / (2k+n),
   //   whose factor (2k-1)/(2k+n) < 1 never amplifies an error. Each I_{n,k} >= 0 and falls with k, the factor 1/q^2 more: the alternating sum stays in J's own scale (no large
   //   terms that cancel), so far from the line (large q) J keeps eps relative accuracy where the closed form loses eps q^6 (the atan's remainder after its first terms, which F_n
   //   subtracts). Summed until the last term added is under rounding of its sum (the rest is under a third of it). Used for q >= 2 (ratio at most 1/4; the closed form's error there
   //   about 64 eps), the closed form below: one function, two exact forms. Returns the number of terms.
   inline int Dseries(const double q, const double th0, const double th1, const double s0, const double c0, const double s1, const double c1, double &D6, double &D4, double &D2)
   {
      const double c02 = c0 * c0, c12 = c1 * c1, c03 = c02 * c0, c13 = c12 * c1, c05 = c03 * c02, c15 = c13 * c12, c07 = c05 * c02, c17 = c15 * c12;
      double I2 = 0.5 * (c1 * s1 - c0 * s0) + 0.5 * (th1 - th0);
      double I4 = 0.25 * (c13 * s1 - c03 * s0) + 0.75 * I2;
      double I6 = (c15 * s1 - c05 * s0) / 6.0 + (5.0 / 6.0) * I4;
      const double iq2 = 1.0 / (q * q), ss0 = s0 * s0, ss1 = s1 * s1, eps = 2.220446049250313e-16;
      double w = 1.0 / q, p0 = s0, p1 = s1;   // w = (-1)^k q^-(2k+1); p = sin^(2k-1) at each end
      D6 = w * I6;
      D4 = w * I4;
      D2 = w * I2;
      int k = 1;
      for (;; k++)
      {
         w *= -iq2;
         const double kk = 2.0 * k - 1.0;
         I6 = (kk * I6 - (p1 * c17 - p0 * c07)) / (2.0 * k + 6.0);
         I4 = (kk * I4 - (p1 * c15 - p0 * c05)) / (2.0 * k + 4.0);
         I2 = (kk * I2 - (p1 * c13 - p0 * c03)) / (2.0 * k + 2.0);
         const double t6 = w * I6, t4 = w * I4, t2 = w * I2;
         D6 += t6;
         D4 += t4;
         D2 += t2;
         p0 *= ss0;
         p1 *= ss1;
         if (!(std::abs(t6) > eps * std::abs(D6) || std::abs(t4) > eps * std::abs(D4) || std::abs(t2) > eps * std::abs(D2)))
            break;   // (a NaN ends the sum too: it carries into J)
      }
      return k + 1;
   }

   // soft cut's scratch (Dent's polygon, Cut3's lines and slopes; the read's crease lists, coresurfaces.h SoftCutNodes): one thread-local store, grown BETWEEN cycles to the
   // most lines the cycle can meet (Reserve, from the held set's build at the cycle's start: ModelStandards 4d); a read that needs more grows it there and counts it (grows:
   // a growth inside the step, 0 once the cycle's reserve covers every read)
   struct Scratch
   {
      std::vector<double> px[2], py[2];
      std::vector<int> lb[2];                          // each vertex's outgoing edge: its line (-1 the square)
      std::vector<Line2> L;
      std::vector<double> Uo, Uod, Uoo, gO, hO;        // Cut3: per line its offset's slopes
      std::vector<double> a, t;                        // the read (SoftCutNodes): per line a crease point and normal (3 each); reserved by the read's owner
      int cap = -1;                                    // the most lines the store holds
      long long grows = 0;
      void Reserve(const int nl)
      {
         if (nl <= cap)
            return;
         cap = nl;
         const size_t n = (size_t)nl;
         for (int b = 0; b < 2; b++)
         {
            px[b].reserve(4 + n);
            py[b].reserve(4 + n);
            lb[b].reserve(4 + n);
         }
         L.reserve(n);
         Uo.reserve(n);
         Uod.reserve(n);
         Uoo.reserve(n * n);
         gO.reserve(3 * n);
         hO.reserve(9 * n);
      }
      void Fit(const int nl)   // (inside a read: a set larger than the cycle's reserve grows here, counted)
      {
         if (nl > cap)
         {
            grows++;
            Reserve(nl);
         }
      }
   };
   inline Scratch &Store()
   {
      thread_local Scratch s;
      return s;
   }
   // the dent's third slopes in (d, o), asked for by the sinking's solve (dentset.h: the coupled patch's turn needs d2e/dc2, whose residual slopes carry dK/de, dK/do, d2P/do2):
   //   U_ddd = (kR/2) C_-0.5, C_-0.5 = d^-0.5 Phi - sum J_-0.5 (dC_mu/dd = mu C_mu-1 at fixed lines: the polygon's vertices do not move with d and g_+^mu is 0 at a chord's
   //     clipped end), J_-0.5 = sign(p) a^-0.5 D_0, D_0 = [F_0], F_0 = A' / sqrt(1 + q^2) (the integrand q / (q^2 + sin^2 th): exact, no cancellation for any q; a whole dent: 0.75 kH d^-0.5)
   //   U_o_k dd = -k dB_0.5 / dd = -(k/2) sqrt(2R) (th1 - th0)   (dB_0.5/dd = 1/2 integral g^-0.5 ds = 1/2 S a^-0.5 (th1 - th0), S = sqrt(2 R a))
   //   U_o_k o_j d = -k dB_0.5(k) / do_j: own line (da/do = p / R) (p / R) (1/2) sqrt(2R) (th1 - th0) plus the vertex ends as U_oo's (g^0.5 at the vertex in place of g^1.5)
   // (the sum over the edges on line k; a line's edges add; every term 0 where Uo's is)
   struct Dent3rd
   {
      double Uddd = 0.0;
      double *Uodd = nullptr, *Uood = nullptr;   // sized nl and nl * nl (the caller's)
   };
   // The dent of depth d (m) with nl cut lines (relative to the foot), ball radius R, Hertz constant kH: its soft energy over the kept region and the exact slopes.
   // False: d <= 0 (no dent: o zero). Any number of lines (the polygon's scratch: Store(), grown between cycles)
   // Per line (optional, sized nl, nl * nl): Uo[k] = dU / do_k, Uod[k] = d2U / do_k dd, Uoo[k * nl + j] = d2U / do_k do_j (o_k each line's offset relative to the foot);
   // x3 (optional, with Uo; the sinking's solve only): the third slopes above
   inline bool Dent(const double d, const double R, const double kH, const Line2 *L, const int nl, Dent2 &o, double *Uo = nullptr, double *Uod = nullptr, double *Uoo = nullptr,
                    Dent3rd *x3 = nullptr)
   {
      o = Dent2();
      if (Uo != nullptr)
         for (int k = 0; k < nl; k++)
         {
            Uo[k] = Uod[k] = 0.0;
            for (int j = 0; j < nl; j++)
               Uoo[k * nl + j] = 0.0;
         }
      if (x3 != nullptr)
      {
         x3->Uddd = 0.0;
         for (int k = 0; k < nl; k++)
         {
            x3->Uodd[k] = 0.0;
            for (int j = 0; j < nl; j++)
               x3->Uood[k * nl + j] = 0.0;
         }
      }
      if (!(d > 0.0))
         return false;
      const double k = 3.0 * kH / (4.0 * kPi * R);
      // the kept polygon: the square of half-size 2 W0 about the foot (counter-clockwise), clipped by each kept half-plane (Sutherland-Hodgman)
      const double B = 2.0 * std::sqrt(2.0 * R * d);
      Scratch &sc = Store();
      sc.Fit(nl);
      std::vector<double> *const px = sc.px, *const py = sc.py;
      std::vector<int> *const lb = sc.lb;
      for (int b = 0; b < 2; b++)
      {
         px[b].resize((size_t)(4 + nl));
         py[b].resize((size_t)(4 + nl));
         lb[b].resize((size_t)(4 + nl));
      }
      int n = 4, cur = 0;
      px[0][0] = -B; py[0][0] = -B;
      px[0][1] = B;  py[0][1] = -B;
      px[0][2] = B;  py[0][2] = B;
      px[0][3] = -B; py[0][3] = B;
      lb[0][0] = lb[0][1] = lb[0][2] = lb[0][3] = -1;
      for (int l = 0; l < nl && n > 0; l++)
      {
         const double *X = px[cur].data(), *Y = py[cur].data();
         double *OX = px[1 - cur].data(), *OY = py[1 - cur].data();
         const int *LB = lb[cur].data();
         int *OL = lb[1 - cur].data();
         int m = 0;
         for (int i = 0; i < n; i++)
         {
            const int j = i + 1 < n ? i + 1 : 0;
            const double si = L[l].mx * X[i] + L[l].my * Y[i] - L[l].o, sj = L[l].mx * X[j] + L[l].my * Y[j] - L[l].o;
            const bool ini = si >= 0.0, inj = sj >= 0.0;
            if (ini)
            {
               OX[m] = X[i];
               OY[m] = Y[i];
               OL[m] = LB[i];
               m++;
            }
            if (ini != inj)   // the edge crosses the line: its crossing point (exact on the line to rounding); leaving the kept side the edge runs on along the line
            {
               const double w = si / (si - sj);
               OX[m] = X[i] + (X[j] - X[i]) * w;
               OY[m] = Y[i] + (Y[j] - Y[i]) * w;
               OL[m] = ini ? l : LB[i];
               m++;
            }
         }
         n = m;
         cur = 1 - cur;
      }
      if (n < 3)
         return true;   // nothing kept: no energy
      const double *X = px[cur].data(), *Y = py[cur].data();
      const int *LB = lb[cur].data();
      const double d05 = std::sqrt(d), d15 = d * d05, d25 = d * d15, iR2 = 0.5 / R;
      // The fan's d^mu dphi terms sum to d^mu Phi, Phi = Q's total angle at the foot (the winding identity of a closed polygon), known exactly from the foot's signed distances
      // to the lines (the square always holds the foot): 2 pi with the foot inside every kept half-plane, 0 outside any, and with the foot on lines (p == 0) the angle of the
      // wedge those half-planes leave (pi for one line). So C_mu = d^mu Phi - sum J_mu: for a foot outside Q the large d^mu dphi terms are never formed and C is the sum of
      // the J's alone, each in its own line's scale (no cancellation against d^mu).
      double Phi = 2.0 * kPi;
      {
         bool out = false;
         int l0 = -1;
         double lo = -0.5 * kPi, hi = 0.5 * kPi;   // the wedge's arc of directions, relative to the first line through the foot (each half-plane: its normal +- pi/2)
         for (int l = 0; l < nl && !out; l++)
         {
            const double pl = -L[l].o;
            if (pl < 0.0)
               out = true;
            else if (pl == 0.0)
            {
               if (l0 < 0)
                  l0 = l;
               else
               {
                  const double dl = std::atan2(L[l0].mx * L[l].my - L[l0].my * L[l].mx, L[l0].mx * L[l].mx + L[l0].my * L[l].my);
                  lo = std::max(lo, dl - 0.5 * kPi);
                  hi = std::min(hi, dl + 0.5 * kPi);
               }
            }
         }
         Phi = out ? 0.0 : l0 < 0 ? 2.0 * kPi : std::max(0.0, hi - lo);
      }
      double C25 = d25 * Phi, C15 = d15 * Phi, C05 = d05 * Phi, Cm05 = x3 != nullptr ? Phi / d05 : 0.0;
      for (int i = 0; i < n; i++)
      {
         const int j = i + 1 < n ? i + 1 : 0;
         const int lk = LB[i];
         // a square's edge (lk < 0) lies at the foot distance B = 2 sqrt(2Rd) exactly (its points keep the side's coordinate +-B through the clip), so its own depth
         // a = d - B^2 / 2R = -3d < 0: it adds exactly nothing (no J, no B terms; brief_cutfast: not formed)
         if (lk < 0)
            continue;
         const double ex = X[j] - X[i], ey = Y[j] - Y[i], len = std::sqrt(ex * ex + ey * ey);
         if (!(len > 0.0))
            continue;   // a zero-length edge subtends nothing
         // an edge on a cut line takes the line's own normal and offset (exact, and the same p the total angle above was decided by)
         const double tx = L[lk].my, ty = -L[lk].mx, mx = -ty, my = tx;
         const double p = -L[lk].o;   // the foot's signed distance (> 0 on the kept side): m . (f - x), f = 0
         const double s0 = tx * X[i] + ty * Y[i], s1 = tx * X[j] + ty * Y[j];
         // the fan's terms -J_mu; the foot on this edge's line (p == 0): its integrand p (d^mu - g^mu) / (p^2 + s^2) is 0, so J adds exactly 0 (Phi above holds its angle)
         // (its foot-slope terms B below do not carry p and are kept)
         const double a = d - p * p * iR2;
         double J25 = 0.0, J15 = 0.0, J05 = 0.0;
         if (a > 0.0)   // the line reaches into the dent (the positive part of the overlap: beyond the chord the integrands are 0)
         {
            const double S = std::sqrt(2.0 * R * a), ap = std::abs(p), q = ap / S, sg = p > 0.0 ? 1.0 : -1.0;
            const double u0 = std::max(-1.0, std::min(1.0, s0 / S)), u1 = std::max(-1.0, std::min(1.0, s1 / S));   // (the chord's ends: g_+ = 0 beyond)
            const double th0 = std::asin(u0), th1 = std::asin(u1), c0 = std::sqrt(1.0 - u0 * u0), c1 = std::sqrt(1.0 - u1 * u1);
            double G4a, G2a, G4b, G2b;
            Gn(th0, u0, c0, G4a, G2a);
            Gn(th1, u1, c1, G4b, G2b);
            const double a05 = std::sqrt(a), a15 = a * a05, a25 = a * a15;
            if (p != 0.0)
            {
               double D6, D4, D2;   // J's angle integrals: the series far from the line (q >= 2), the closed form nearer (Dseries: two exact forms of one function)
               if (q >= 2.0)
                  Dseries(q, th0, th1, u0, c0, u1, c1, D6, D4, D2);
               else
               {
                  double F6a, F4a, F2a, F6b, F4b, F2b;
                  Fn(q, th0, u0, c0, F6a, F4a, F2a);
                  Fn(q, th1, u1, c1, F6b, F4b, F2b);
                  D6 = F6b - F6a;
                  D4 = F4b - F4a;
                  D2 = F2b - F2a;
               }
               J25 = sg * a25 * D6;
               J15 = sg * a15 * D4;
               J05 = sg * a05 * D2;
               if (x3 != nullptr)   // (J_-0.5 = sign(p) a^-0.5 [A' / sqrt(1 + q^2)]: the third depth slope's edge term)
               {
                  const double r1 = std::sqrt(1.0 + q * q);
                  const double D0 = (std::atan2(r1 * u1, q * c1) - std::atan2(r1 * u0, q * c0)) / r1;
                  Cm05 -= sg * D0 / a05;
               }
            }
            const double B15 = a15 * S * (G4b - G4a), B05 = a05 * S * (G2b - G2a);
            const double g0 = a15 * c0 * c0 * c0, g1 = a15 * c1 * c1 * c1;   // the overlap^1.5 at the edge's ends
            const double kf = (2.0 / 3.0) * k;
            o.Uf[0] += kf * mx * B15;
            o.Uf[1] += kf * my * B15;
            o.Udf[0] += k * mx * B05;
            o.Udf[1] += k * my * B05;
            const double mm = -kf * 1.5 * p / R * B05, mt = kf * (g0 - g1);
            o.Uff[0][0] += mm * mx * mx + mt * mx * tx;
            o.Uff[0][1] += mm * mx * my + mt * mx * ty;
            o.Uff[1][0] += mm * my * mx + mt * my * tx;
            o.Uff[1][1] += mm * my * my + mt * my * ty;
            if (Uo != nullptr)   // the line offsets' slopes (the edge on line lk; its ends where a neighbouring line's edge begins or ends: the shared vertex)
            {
               Uo[lk] += -kf * B15;
               Uod[lk] += -k * B05;
               Uoo[lk * nl + lk] += -kf * 1.5 * p / R * B05;
               const int lj = LB[j], li = LB[i > 0 ? i - 1 : n - 1];   // the next edge's line (at this edge's end), the previous edge's (at its start)
               const auto vert = [&](const int lo, const double gv, const double sgn, const double gh) {   // sgn +1 this edge's end, -1 its start; gh the overlap^0.5 there
                  if (lo < 0 || lo == lk || gv == 0.0)
                     return;
                  const double ox = L[lo].my, oy = -L[lo].mx;   // the other line's direction (counter-clockwise: t = (m_y, -m_x))
                  const double mto = mx * ox + my * oy, mot = L[lo].mx * tx + L[lo].my * ty;
                  Uoo[lk * nl + lk] += -kf * sgn * gv * (tx * ox + ty * oy) / mto;
                  Uoo[lk * nl + lo] += -kf * sgn * gv / mot;
                  if (x3 != nullptr)
                  {
                     x3->Uood[lk * nl + lk] += -k * sgn * gh * (tx * ox + ty * oy) / mto;
                     x3->Uood[lk * nl + lo] += -k * sgn * gh / mot;
                  }
               };
               vert(lj, g1, 1.0, a05 * c1);
               vert(li, g0, -1.0, a05 * c0);
               if (x3 != nullptr)
               {
                  const double dB = 0.5 * std::sqrt(2.0 * R) * (th1 - th0);   // dB_0.5 / dd
                  x3->Uodd[lk] += -k * dB;
                  x3->Uood[lk * nl + lk] += -k * (p / R) * dB;
               }
            }
         }
         C25 -= J25;
         C15 -= J15;
         C05 -= J05;
      }
      o.U = (4.0 * k * R / 15.0) * C25;
      o.Ud = (2.0 * k * R / 3.0) * C15;
      o.Udd = k * R * C05;
      if (x3 != nullptr)
         x3->Uddd = 0.5 * k * R * Cm05;
      const double sym = 0.5 * (o.Uff[0][1] + o.Uff[1][0]);   // (symmetric in total: each vertex's two edges; the mean removes rounding only)
      o.Uff[0][1] = o.Uff[1][0] = sym;
      return true;
   }

   // the dent on the ball's centre: plane frame n (surface -> ball), e1, e2 (orthonormal); U, its gradient g and Hessian H (row-major) on the centre
   struct Dent3
   {
      double U = 0.0, g[3] = { 0.0, 0.0, 0.0 }, H[9] = {};
   };
   inline void OnCentre(const Dent2 &t, const double *n, const double *e1, const double *e2, Dent3 &o)
   {
      o.U = t.U;
      double ed[3];
      for (int i = 0; i < 3; i++)
      {
         o.g[i] = -n[i] * t.Ud + e1[i] * t.Uf[0] + e2[i] * t.Uf[1];
         ed[i] = e1[i] * t.Udf[0] + e2[i] * t.Udf[1];
      }
      for (int i = 0; i < 3; i++)
         for (int j = 0; j < 3; j++)
         {
            const double ff = e1[i] * (t.Uff[0][0] * e1[j] + t.Uff[0][1] * e2[j]) + e2[i] * (t.Uff[1][0] * e1[j] + t.Uff[1][1] * e2[j]);
            o.H[3 * i + j] = n[i] * n[j] * t.Udd - n[i] * ed[j] - ed[i] * n[j] + ff;
         }
   }

   // The dent of one flat surface on the ball's centre with its cut lines PLACED AT THE CREASE'S OWN DEPTH (lead ruling 2026-12-13, L3): the dent's paraboloid reaches a line
   // at its depth d - p^2 / 2R; the line is placed where that equals the sphere's depth of the crease line, R - sqrt(h^2 + uc^2) (h the centre's distance to the plane, uc the
   // foot's signed distance to the crease line in the plane, > 0 on the surface's own side): p = uc' = uc sqrt(2R / (h + sqrt(h^2 + uc^2))). So the cut is exactly 0 until the
   // crease itself presses (its birth changes nothing) and the line moves with the centre: its offset's slopes enter by the chain rule (exact, no differences).
   // c: the centre; x0, n: a point of the plane and its unit normal toward the ball; e1, e2: the plane's frame; per line k: a point a_k on the crease and t_k, the unit vector in the
   // plane normal to the crease pointing into the surface (FeatLinks tA / tB). Out: U, its gradient g and Hessian H (row-major) on the centre. False: not pressed (o zero)
   inline bool Cut3(const double *c, const double *x0, const double *n, const double *e1, const double *e2, const double R, const double kH, const double *a, const double *t, const int nl,
                    Dent3 &o)
   {
      o = Dent3();
      double r[3];
      for (int i = 0; i < 3; i++)
         r[i] = c[i] - x0[i];
      const double h = n[0] * r[0] + n[1] * r[1] + n[2] * r[2], d = R - h;
      if (!(d > 0.0) || !(h > 0.0))
         return false;
      Scratch &sc = Store();   // (per line: its offset's gradient (3) and Hessian (9) on the centre)
      sc.Fit(nl);
      std::vector<Line2> &L = sc.L;
      std::vector<double> &Uo = sc.Uo, &Uod = sc.Uod, &Uoo = sc.Uoo, &gO = sc.gO, &hO = sc.hO;
      L.resize((size_t)nl);
      Uo.resize((size_t)nl);
      Uod.resize((size_t)nl);
      Uoo.resize((size_t)nl * nl);
      gO.resize((size_t)nl * 3);
      hO.resize((size_t)nl * 9);
      const double s2R = std::sqrt(2.0 * R);
      for (int k = 0; k < nl; k++)
      {
         const double *tk = t + 3 * k, *ak = a + 3 * k;
         const double uc = tk[0] * (c[0] - ak[0]) + tk[1] * (c[1] - ak[1]) + tk[2] * (c[2] - ak[2]);
         const double mx = tk[0] * e1[0] + tk[1] * e1[1] + tk[2] * e1[2], my = tk[0] * e2[0] + tk[1] * e2[1] + tk[2] * e2[2], ml = std::sqrt(mx * mx + my * my);
         // G(uc, h) = s uc A^-1/2, A = h + rho, rho = sqrt(h^2 + uc^2), s = sqrt(2R); the offset relative to the foot o = -G
         const double rho = std::sqrt(h * h + uc * uc), A = h + rho, iA = 1.0 / A, iA12 = std::sqrt(iA), iA32 = iA * iA12, iA52 = iA32 * iA, ir = 1.0 / rho, ir3 = ir * ir * ir;
         const double Au = uc * ir, Ah = A * ir, Auu = h * h * ir3, Ahh = uc * uc * ir3, Auh = -uc * h * ir3;
         const double G = s2R * uc * iA12;
         const double Gu = s2R * (iA12 - 0.5 * uc * iA32 * Au), Gh = -0.5 * s2R * uc * iA32 * Ah;
         const double Guu = s2R * (-iA32 * Au + 0.75 * uc * iA52 * Au * Au - 0.5 * uc * iA32 * Auu);
         const double Ghh = s2R * (0.75 * uc * iA52 * Ah * Ah - 0.5 * uc * iA32 * Ahh);
         const double Guh = s2R * (-0.5 * iA32 * Ah + 0.75 * uc * iA52 * Au * Ah - 0.5 * uc * iA32 * Auh);
         L[(size_t)k].mx = mx / ml;
         L[(size_t)k].my = my / ml;
         L[(size_t)k].o = -G;
         for (int i = 0; i < 3; i++)
         {
            gO[(size_t)(3 * k + i)] = -(Gu * tk[i] + Gh * n[i]);   // grad uc = t_k, grad h = n
            for (int j = 0; j < 3; j++)
               hO[(size_t)(9 * k + 3 * i + j)] = -(Guu * tk[i] * tk[j] + Guh * (tk[i] * n[j] + n[i] * tk[j]) + Ghh * n[i] * n[j]);
         }
      }
      Dent2 t2;
      Dent(d, R, kH, L.data(), nl, t2, Uo.data(), Uod.data(), Uoo.data());
      o.U = t2.U;
      // grad = U_d (-n) + sum U_o_k grad o_k;  H = U_dd n n^T - sum U_o_k d (n go_k^T + go_k n^T) + sum U_o_k o_j go_k go_j^T + sum U_o_k Hess o_k
      for (int i = 0; i < 3; i++)
      {
         o.g[i] = -t2.Ud * n[i];
         for (int k = 0; k < nl; k++)
            o.g[i] += Uo[(size_t)k] * gO[(size_t)(3 * k + i)];
      }
      for (int i = 0; i < 3; i++)
         for (int j = 0; j < 3; j++)
         {
            double v = t2.Udd * n[i] * n[j];
            for (int k = 0; k < nl; k++)
            {
               const double *gk = &gO[(size_t)(3 * k)];
               v += -Uod[(size_t)k] * (n[i] * gk[j] + gk[i] * n[j]) + Uo[(size_t)k] * hO[(size_t)(9 * k + 3 * i + j)];
               for (int l = 0; l < nl; l++)
                  v += Uoo[(size_t)(k * nl + l)] * gk[i] * gO[(size_t)(3 * l + j)];
            }
            o.H[3 * i + j] = v;
         }
      for (int i = 0; i < 3; i++)   // (symmetric in total; the mean removes rounding only)
         for (int j = i + 1; j < 3; j++)
            o.H[3 * i + j] = o.H[3 * j + i] = 0.5 * (o.H[3 * i + j] + o.H[3 * j + i]);
      return true;
   }
}
