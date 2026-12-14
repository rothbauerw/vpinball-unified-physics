#pragma once
// soft_sink (runs/2026-12-13-lead2/brief_sink1.md, brief_sink2.md): the sinking solve's added members of SoftCut (dentset.h): the crease lines with their offsets' slopes
// (Creases), the overlap volume and its first moment with their slopes in the dent's own variables (OverlapVol), the crease offset (CreaseOffset). The dent law itself is
// softcut.h's Dent (one law; its third slopes behind the caller's request, brief_sink2 item 2).
#include "softcut.h"

namespace SoftCut
{
   // The cut lines of one flat surface's dent placed at the crease's own depth (Cut3 below states the law): per line k (a point a_k on the crease, t_k the unit vector in the plane
   // normal to the crease pointing into the surface) its line relative to the foot L[k] and its offset's gradient gO (3 per line) and Hessian hO (9 per line) on the centre c;
   // h = n . (c - x0), the centre's distance to the plane (position only: the set solve of dentset.h holds the lines here while its depths move)
   inline void Creases(const double *c, const double h, const double *n, const double *e1, const double *e2, const double R, const double *a, const double *t, const int nl, Line2 *L,
                       double *gO, double *hO)
   {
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
         L[k].mx = mx / ml;
         L[k].my = my / ml;
         L[k].o = -G;
         for (int i = 0; i < 3; i++)
         {
            gO[3 * k + i] = -(Gu * tk[i] + Gh * n[i]);   // grad uc = t_k, grad h = n
            for (int j = 0; j < 3; j++)
               hO[9 * k + 3 * i + j] = -(Guu * tk[i] * tk[j] + Guh * (tk[i] * n[j] + n[i] * tk[j]) + Ghh * n[i] * n[j]);
         }
      }
   }

   // ---- the overlap VOLUME of a cut dent (ContactIdentityDesign 8, P3b ENGINE DESIGN B2, AGREED 2026-12-13): the fade's shares phi_i|j = V_ii / (V_ii + V_i->j) and the
   // sinking's spacing (the volumes' centroids) of dentset.h. Every quantity a function of the ball's centre only (the depth d and the lines where Creases puts them).
   // The overlap of the dent of depth d over the kept region of nl lines (ContactIdentityDesign 8 B2: V_ii on the dent's own kept region; V_i->j on region j's lines), by the
   // divergence theorem on Omega = Q within the overlap disk |x| < rho = sqrt(2Rd) (closed form, elementary: no grid, no quadrature):
   //   div x = 2:              A = 1/2 sum_k p_k B0_k + R d Theta    (on a chord x . n_out = p, the foot's signed distance; on the disk's arcs x . n_out = rho, rho^2 = 2Rd)
   //   div (x g) = 4g - 2d:    V = 1/2 d A + 1/4 sum_k p_k B1_k      (g = 0 on the arcs)
   //   x g = -(R/2) grad g^2:  M = (R/2) sum_k m_k B2_k              (m the inward normal; g = 0 on the arcs)
   // B_nu = integral of (a - s^2 / 2R)^nu ds over the edge's chord part s0 .. s1 (clipped to |s| <= S = sqrt(2 R a), a = d - p^2 / 2R the line's own depth): polynomials in s,
   //   B0 = s1 - s0, B1 = a B0 - (s1^3 - s0^3) / 6R, B2 = a^2 B0 - a (s1^3 - s0^3) / 3R + (s1^5 - s0^5) / 20R^2
   // Theta = the angle of the disk's boundary inside Q seen from the foot = Phi - sum_k (atan(s1 / p) - atan(s0 / p)) (Phi Q's total angle at the foot, as in Dent; each chord's
   // signed angle; a line through the foot, p == 0, subtends none: Phi holds its angle). So dA/dd = R Theta (the arc's length per depth). The square's edges (half-size 2 sqrt(2Rd))
   // lie outside the disk and add nothing. Rounding: absolute, in the uncut dent's own scale (eps pi R d^2 for V): the fade's shares are fractions of that scale.
   // The volume is summed in the fan form, V = (R/2) (d^2 Phi - sum_k J2_k), J2 = integral_s0^s1 p g_+^2 / (p^2 + s^2) ds (Dent's J_mu at mu = 2; term by term equal to
   //   1/2 d A + 1/4 sum p B1): near the line (q = |p| / S < 2) by its closed form J2 = d^2 alpha - d p B0 / R + p (p^2 B0 + (s1^3 - s0^3) / 3) / 4R^2, far from it (q >= 2) by
   //   its series in 1/p^2, J2 = sum_k (-1)^k p^-(2k+1) integral g^2 s^2k ds (|s| <= S <= |p| / 2: each term at most a quarter of the last, alternating, so the sum keeps its own
   //   relative rounding). The closed form's terms are of size d^2 alpha while J2 ~ a^2 S / p, so its value and slopes lose eps q^4 relative (MEASURED, p3b2 A1: dV/do 1.2e-8 at
   //   q 100, 0.26 at q 1e4); the series keeps them at the line's own depth's conditioning (eps q^2, a = d - p^2 / 2R). One function, two exact forms (as Dent's Dseries).
   // The overlap VOLUME alone with its exact slopes in the dent's own variables (P3b piece 3b: the fade's shares without forward slopes; dentset.h chains them onto the centre
   // through the lines' offsets as Cut3 does U's). V(d, o) = integral_Q g_+ dA over the kept polygon Q (lines m_k . x >= o_k, relative to the foot), by the divergence form above.
   // Its slopes, each by the same steps as Dent's (Leibniz on the fan's edges; a chord's clipped end has g = 0, so only the vertices inside the disk move a boundary):
   //   V_d = A (the area within the disk),  V_dd = R Theta (dA/dd: the arc's length per depth, above)
   //   V_o_k = -B1_k  (moving line k by do into its kept side removes the strip along its edge, g_+ ds across it; B1 = integral (a - s^2 / 2R)_+ ds)
   //   V_o_k d = -B0_k  (dB1/dd = B0, the chord's length: the integrand's depth slope is 1, the clipped ends add g = 0)
   //   V_o_k o_k = -[(p / R) B0_k + sum over its vertex ends sgn g_V (t_k . t_o) / (m_k . t_o)],  V_o_k o_o = -sgn g_V / (m_o . t_k)   (da/do_k = p / R; the vertex where line o meets
   //     line k slides along o as o_k moves: ds/do_k = (t_k . t_o) / (m_k . t_o), and along k as o_o moves: 1 / (m_o . t_k); Dent's U_oo with g in place of g^1.5)
   // Out: V and Vd, Vdd; per line (sized nl, nl * nl): Vo, Vdo, Voo. False: d <= 0 (all zero). Scratch px0 .. lb1 each sized 4 + nl (the caller's)
   // The first MOMENT M = integral_Q x g_+ dA (plane frame, from the foot; the centroid M / V), optional (mo): M = (R/2) sum_k m_k B2_k (above), B2 = integral g_+^2 ds:
   //   M_d = R sum m_k B1_k,  M_dd = R sum m_k B0_k   (dB2/dd = 2 B1, dB1/dd = B0: g_+ = 0 at a clipped end)
   //   M_o_k = sum over edges e: m_e dB2_e/do_k (R/2): its own line p_e B1_e m_e (da/do = p / R), each vertex end of e (line o there, point X_V, overlap g_V, sgn +1 its end, -1 its start)
   //     (R/2) m_e sgn g_V^2 c_j, c_j = ds/do_j: c_e = (t_e . t_o) / (m_e . t_o), c_o = 1 / (m_o . t_e) (Dent's U_oo vertex rule)
   //   M_d o_k: the same with 2 g_V for g_V^2 and B0 for B1:  m_e p_e B0_e + R m_e sgn g_V c_j
   //   M_o_j o_l: d/do_l of p_e B1_e m_e (dp_e/do_e = -1, dB1_e/do_l = Voo's terms with the sign turned) and of (R/2) m_e sgn g_V^2 c_j (dg_V/do_l = -X_V . dX_V/do_l / R,
   //     the vertex moving along t_o by 1 / (m_e . t_o) as o_e moves and along t_e by 1 / (m_o . t_e) as o_o moves)
   struct MomentOut
   {
      double M[2] = { 0.0, 0.0 }, Md[2] = { 0.0, 0.0 }, Mdd[2] = { 0.0, 0.0 };
      double *Mo = nullptr, *Mdo = nullptr, *Moo = nullptr;   // sized 2 nl, 2 nl, 2 nl nl (component c of line k: [2 k + c]; of the pair k, l: [2 (k nl + l) + c]) (the caller's)
   };
   inline bool OverlapVol(const double d, const double R, const Line2 *L, const int nl, double *px0, double *py0, double *px1, double *py1, int *lb0, int *lb1, double &V,
                          double &Vd, double &Vdd, double *Vo, double *Vdo, double *Voo, MomentOut *mo = nullptr)
   {
      V = Vd = Vdd = 0.0;
      for (int k = 0; k < nl; k++)
      {
         Vo[k] = Vdo[k] = 0.0;
         for (int j = 0; j < nl; j++)
            Voo[k * nl + j] = 0.0;
      }
      if (mo != nullptr)
      {
         for (int c = 0; c < 2; c++)
            mo->M[c] = mo->Md[c] = mo->Mdd[c] = 0.0;
         for (int k = 0; k < 2 * nl; k++)
            mo->Mo[k] = mo->Mdo[k] = 0.0;
         for (int k = 0; k < 2 * nl * nl; k++)
            mo->Moo[k] = 0.0;
      }
      if (!(d > 0.0))
         return false;
      const double B = 2.0 * std::sqrt(2.0 * R * d);
      double *px[2] = { px0, px1 }, *py[2] = { py0, py1 };
      int *lb[2] = { lb0, lb1 };
      int n = 4, cur = 0;
      px[0][0] = -B; py[0][0] = -B;
      px[0][1] = B;  py[0][1] = -B;
      px[0][2] = B;  py[0][2] = B;
      px[0][3] = -B; py[0][3] = B;
      lb[0][0] = lb[0][1] = lb[0][2] = lb[0][3] = -1;
      for (int l = 0; l < nl && n > 0; l++)   // Sutherland-Hodgman, as Dent
      {
         const double *X = px[cur], *Y = py[cur];
         double *OX = px[1 - cur], *OY = py[1 - cur];
         const int *LB = lb[cur];
         int *OL = lb[1 - cur];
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
            if (ini != inj)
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
         return true;   // nothing kept
      const double *X = px[cur], *Y = py[cur];
      const int *LB = lb[cur];
      double Phi = 2.0 * kPi;   // (Dent's rule)
      {
         bool out = false;
         int l0 = -1;
         double lo = -0.5 * kPi, hi = 0.5 * kPi;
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
      const double i2R = 0.5 / R, i4R2 = 0.25 / (R * R), eps = 2.220446049250313e-16;
      double sPB0 = 0.0, sJ2 = 0.0, sAl = 0.0;
      for (int i = 0; i < n; i++)
      {
         const int lk = LB[i];
         if (lk < 0)
            continue;   // a square edge: outside the disk
         const int j = i + 1 < n ? i + 1 : 0;
         const double mx = L[lk].mx, my = L[lk].my, tx = my, ty = -mx;
         const double p = -L[lk].o, a = d - p * p * i2R;
         if (!(a > 0.0))
            continue;
         const double S = std::sqrt(2.0 * R * a);
         double s0 = tx * X[i] + ty * Y[i], s1 = tx * X[j] + ty * Y[j];
         bool on0 = true, on1 = true;   // each end on the disk's boundary (g = 0 there), else a polygon vertex inside it
         if (s0 < -S)
            s0 = -S;
         else if (s0 > S)
            s0 = S;
         else
            on0 = false;
         if (s1 < -S)
            s1 = -S;
         else if (s1 > S)
            s1 = S;
         else
            on1 = false;
         if (!(s1 > s0))
            continue;
         const double B0 = s1 - s0, c3 = s1 * s1 * s1 - s0 * s0 * s0, B1 = a * B0 - c3 / (6.0 * R);
         sPB0 += p * B0;
         const double sg = p >= 0.0 ? 1.0 : -1.0;
         const double al = p != 0.0 ? std::atan2(s1 * sg, p * sg) - std::atan2(s0 * sg, p * sg) : 0.0;
         sAl += al;
         double J2 = 0.0;   // (the two exact forms above, values only)
         if (p != 0.0 && std::abs(p) >= 2.0 * S)
         {
            const double ip = 1.0 / p, mip2 = -(ip * ip), a2 = a * a, s02 = s0 * s0, s12 = s1 * s1;
            double w = ip, e0 = s0, e1 = s1;
            for (int k = 0;; k++)
            {
               const double e03 = e0 * s02, e13 = e1 * s12, e05 = e03 * s02, e15 = e13 * s12;
               const double tk = w * (a2 * (e1 - e0) / (2.0 * k + 1.0) - a * (e13 - e03) / (R * (2.0 * k + 3.0)) + (e15 - e05) * (i4R2 / (2.0 * k + 5.0)));
               J2 += tk;
               if (!(std::abs(tk) > eps * std::abs(J2)))
                  break;
               w *= mip2;
               e0 = e03;
               e1 = e13;
            }
         }
         else
            J2 = d * d * al - d * p * B0 / R + p * (p * p * B0 + c3 / 3.0) * i4R2;
         sJ2 += J2;
         // the line's slopes (its edge's strip; the vertex ends inside the disk, Dent's vert with g in place of g^1.5)
         Vo[lk] += -B1;
         Vdo[lk] += -B0;
         Voo[lk * nl + lk] += -(p / R) * B0;
         const int lj = LB[j], li = LB[i > 0 ? i - 1 : n - 1];
         const auto vert = [&](const int lo, const double gv, const double sgn, const double sv) {   // sv: the vertex's place along this edge
            if (lo < 0 || lo == lk || !(gv > 0.0))
               return;
            const double ox = L[lo].my, oy = -L[lo].mx;
            const double mto = mx * ox + my * oy, mot = L[lo].mx * tx + L[lo].my * ty, ck = (tx * ox + ty * oy) / mto, co = 1.0 / mot;
            Voo[lk * nl + lk] += -sgn * gv * ck;
            Voo[lk * nl + lo] += -sgn * gv * co;
            if (mo == nullptr)
               return;
            const double Vx = -p * mx + sv * tx, Vy = -p * my + sv * ty;   // the vertex (m_k . X = o_k = -p)
            const double xk = (Vx * ox + Vy * oy) / mto, xo = (Vx * tx + Vy * ty) / mot;   // X_V . dX_V/do_k, X_V . dX_V/do_o
            const double mm[2] = { mx, my };
            for (int c = 0; c < 2; c++)
            {
               const double h2 = 0.5 * R * mm[c] * sgn * gv * gv;
               mo->Mo[2 * lk + c] += h2 * ck;
               mo->Mo[2 * lo + c] += h2 * co;
               mo->Mdo[2 * lk + c] += R * mm[c] * sgn * gv * ck;
               mo->Mdo[2 * lo + c] += R * mm[c] * sgn * gv * co;
               // d/do of p B1 m's ends (B1's vertex terms) and of the vertex terms' g_V^2: -m sgn g_V c_j (X_V . dX_V/do_l)
               mo->Moo[2 * (lk * nl + lk) + c] += mm[c] * p * sgn * gv * ck;
               mo->Moo[2 * (lk * nl + lo) + c] += mm[c] * p * sgn * gv * co;
               const double q = -mm[c] * sgn * gv;
               mo->Moo[2 * (lk * nl + lk) + c] += q * ck * xk;
               mo->Moo[2 * (lk * nl + lo) + c] += q * ck * xo;
               mo->Moo[2 * (lo * nl + lk) + c] += q * co * xk;
               mo->Moo[2 * (lo * nl + lo) + c] += q * co * xo;
            }
         };
         vert(lj, on1 ? 0.0 : a - s1 * s1 * i2R, 1.0, s1);
         vert(li, on0 ? 0.0 : a - s0 * s0 * i2R, -1.0, s0);
         if (mo != nullptr)
         {
            const double s02 = s0 * s0, s12 = s1 * s1, c5 = s12 * s12 * s1 - s02 * s02 * s0, B2 = a * a * B0 - a * c3 / (3.0 * R) + c5 / (20.0 * R * R);
            const double mm[2] = { mx, my };
            for (int c = 0; c < 2; c++)
            {
               mo->M[c] += 0.5 * R * mm[c] * B2;
               mo->Md[c] += R * mm[c] * B1;
               mo->Mdd[c] += R * mm[c] * B0;
               mo->Mo[2 * lk + c] += mm[c] * p * B1;
               mo->Mdo[2 * lk + c] += mm[c] * p * B0;
               mo->Moo[2 * (lk * nl + lk) + c] += mm[c] * (-B1 + p * (p / R) * B0);
            }
         }
      }
      const double Theta = Phi - sAl;
      Vd = 0.5 * sPB0 + R * d * Theta;
      Vdd = R * Theta;
      V = (0.5 * R) * (d * d * Phi - sJ2);
      for (int k = 0; k < nl; k++)   // (symmetric in total; the mean removes rounding only)
         for (int j = k + 1; j < nl; j++)
         {
            Voo[k * nl + j] = Voo[j * nl + k] = 0.5 * (Voo[k * nl + j] + Voo[j * nl + k]);
            for (int c = 0; mo != nullptr && c < 2; c++)
               mo->Moo[2 * (k * nl + j) + c] = mo->Moo[2 * (j * nl + k) + c] = 0.5 * (mo->Moo[2 * (k * nl + j) + c] + mo->Moo[2 * (j * nl + k) + c]);
         }
      return true;
   }
   // the crease's line offset relative to the foot as Creases places it (o = -G, G = sqrt(2R) uc / sqrt(h + sqrt(h^2 + uc^2)))
   inline double CreaseOffset(const double uc, const double h, const double R) { return -(std::sqrt(2.0 * R) * uc / std::sqrt(h + std::sqrt(h * h + uc * uc))); }
}
