#pragma once
// soft_sink (ContactIdentityDesign 5.2 LAW EXTENDED (2), (3); section 8 P3b B1-B5, B6 (a) as REPLACED by the user 2026-12-14; runs/2026-12-13-lead2/brief_sink1.md, brief_sink2.md):
// the sinking between the pressed dents of ONE object, solved inside that object's own read on top of soft cut (coresurfaces.h SoftCutSink). Pure SI, no VPX types
// (ModelStandards 2e): the offline test (runs/2026-12-13-lead2/sink2) runs this same code.
//
// THE LAW. Each dent i is the ball pressing one flat surface of the object: a cut dent (P3a: the soft law over its kept region, SoftCut::Dent) or a whole face (Hertz). Every
// pair of the object's pressed dents sinks each other through the body they share: the coupling phi_ij = f_ij C_ij, C_ij = 1 / (pi E* s_ij), E* = 3 kH / (4 sqrt R) (Hertz's
// kH = (4/3) E* sqrt R), s_ij the spacing of the two dents' overlap-volume centroids (a whole dent's: its foot), no distance constant (the far sink at any spacing). Faded by
// f_ij = phi_i|j + phi_j|i - 1, phi_i|j = V_ii / (V_ii + V_i->j) (B2: V_ii dent i's overlap volume on its kept region, V_i->j its uncut dent's volume on region j; FITTED, kept on
// the user's word 12-11) for two cut dents joined through pressed creases (one chain of cut lines, cidpaper 1a); f = 1 otherwise (the far sink).
// The complementary energy Pi(P) = sum [Phi_i(P_i) - P_i d_i] + sum_pairs phi_ij P_i P_j, phi = f C; V = -min Pi (xssoft.md item 3). Stationary in the effective depths
// e_i = d_i - sum_j phi_ij P_j(e_j) (P_i = dU_i / de_i at e_i, the cut lines held where P3a puts them for the centre: position only; B3), so
//    V = sum U_i(e_i) + sum_pairs phi_ij P_i P_j,    a function of the centre only: its slope is exact for any chord and nothing is made (G2).
// kH-FREE (DERIVED): U_i and P_i scale with kH and C with 1 / kH (C = 4 sqrt R / (3 pi kH s)), so C P_j, e and V / kH do not depend on kH: the read solves at kH 1 (its cut dents'
// own unit, SoftCutNodes) and the item's law multiplies by its kH, exactly as soft cut's own U. So the read needs no material constant beyond R (the item's E* is its kH's).
// Force by the envelope rule (B4): grad V = sum_i [dU_i/dc |e + P_i grad d_i] - sum_pairs P_i P_j grad phi_ij.
// Hessian (B5): H = dG/dc + sum_k dG/de_k (de_k/dc)^T, de/dc = -A^-1 dr/dc, A = I + Phi diag(K) the inner matrix (K = dP/de), the same matrix the Newton steps factor.
// The set is what the read hands it (brief_sink2): one object, one ball, 2 or more pressed flat surfaces, Hertz laws (the read's kH 1 unit law); every slope below is written
// out by hand (no forward-slope number type in the step path).
#include "contactlaw.h"
#include "softcut.h"
#include "dentsetcut.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace DentSet
{
   // one dent: the ball pressing one flat surface of the object
   struct Dent
   {
      double x0[3] = {}, n[3] = {}, e1[3] = {}, e2[3] = {};   // the surface's plane: a point, its unit normal toward the ball, its in-plane frame
      int nl = 0;                                            // cut lines (P3a's pressed creases; 0 = a whole dent)
      const double *a = nullptr, *t = nullptr;               // per line: a point on the crease (3), the in-plane unit normal into this surface (3) (FeatLinks tA / tB)
      const int *nb = nullptr;                               // per line: the dent across the crease (its index in the set; -1 none in the set)
      const ContactLaw::Law *law = nullptr;                  // the dent's own law (Hertz: its kH, the soft law's constant)
   };
   enum Status
   {
      kSolved = 0,
      kNotPositive = 1,   // the inner matrix I + D Phi D is not positive definite at the solution (no unique split: a failed solve, never cut off)
      kNoRoot = 2         // Newton did not reach the residual's rounding (a failed solve: the evaluation fails and the step halves)
   };
   struct Result
   {
      double V = 0.0, g[3] = { 0.0, 0.0, 0.0 }, H[9] = {};   // the set's energy, its gradient and Hessian on the ball's centre (force = -g)
      int newton = 0;                                        // Newton steps taken
      double margin = 1.0;                                   // the smallest Cholesky pivot of I + D Phi D (D = sqrt(K)); two dents: the paper's 1 - (fC)^2 kA kB
      int status = kSolved;
   };
   // a value with its gradient and Hessian (row-major, symmetric) on the ball's centre: storage only; each quantity's slopes are written out where it is formed
   struct Sl
   {
      double v = 0.0, g[3] = { 0.0, 0.0, 0.0 }, H[9] = {};
   };
   // the quotient q = a / b with its slopes (q b = a differentiated once and twice):
   //   grad q = (grad a - q grad b) / b,   Hess q = (Hess a - q Hess b - grad q grad b^T - grad b grad q^T) / b
   inline void Quot(const Sl &a, const Sl &b, Sl &q)
   {
      const double ib = 1.0 / b.v;
      q.v = a.v * ib;
      for (int p = 0; p < 3; p++)
         q.g[p] = (a.g[p] - q.v * b.g[p]) * ib;
      for (int p = 0; p < 3; p++)
         for (int r = 0; r < 3; r++)
            q.H[3 * p + r] = (a.H[3 * p + r] - q.v * b.H[3 * p + r] - q.g[p] * b.g[r] - b.g[p] * q.g[r]) * ib;
   }
   // the solve's storage, grown by the caller between cycles (ModelStandards 4d: no allocation in the solve; no cap: any number of dents and lines)
   struct Work
   {
      int nCap = 0, lCap = 0, lMax = 0;
      std::vector<double> d, e, P, K, U, P0, r, de, Uc, Pc, Ucc, A, S, X, dr, Gc, Ge, gd, Hd;   // gd, Hd: each dent's depth gradient and Hessian on the centre
      // the second slopes of the effective depths (DepthHess: the coupled patch's turn): per dent K3 = dK/de, Kc = dK/dc at e (3), Pcc = d2P/dc2 at e (9), the residual's
      // second slopes T (9) and E2 = d2e/dc2 (9); the cut dent's third slopes per line (SoftCut::Dent3rd)
      std::vector<double> K3, Kc, Pcc, T, E2, Uodd, Uood;
      std::vector<int> piv, comp, line0;
      std::vector<SoftCut::Line2> L;
      std::vector<double> gO, hO, Uo, Uod, Uoo;
      // the coupling (Coupling): phiV its value, phiG its gradient (3), phiH its Hessian (9) per pair (i N + j); per dent its overlap volume vol (with slopes) and its centroid
      // cen (3), cenG (3 x 3: d X_k / dc_p at [9 i + 3 k + p]), cenH (3 x 9: d2 X_k / dc_p dc_q at [27 i + 9 k + 3 p + q])
      std::vector<double> phiV, phiG, phiH, cen, cenG, cenH;
      std::vector<Sl> vol;
      // the fade's overlaps (Coupling: closed-form slopes, SoftCut::OverlapVol): one region's lines L2 with their offsets' slopes gO2, hO2; the volume's and moment's slopes in
      // (d, o): Vo, Vdo, Voo, Mo, Mdo, Moo; the polygon's scratch px0 .. lb1; region j's crease points a3s and normals m3s in dent i's plane (3 per line); per dent its height
      // hv, depth dv and overlap disk's radius rho at the centre (once per dent)
      std::vector<SoftCut::Line2> L2;
      std::vector<double> gO2, hO2, Vo, Vdo, Voo, Mo, Mdo, Moo, px0, py0, px1, py1, a3s, m3s, hv, dv, rho;
      std::vector<int> lb0, lb1;
      // n dents, nLines lines in all, maxLines on the most cut dent; true: it grew
      bool Reserve(const int n, const int nLines, const int maxLines)
      {
         bool grew = false;
         if (n > nCap)
         {
            grew = true;
            nCap = n;
            const size_t N = (size_t)n;
            for (auto *v : { &d, &e, &P, &K, &U, &P0, &r, &de, &K3, &hv, &dv, &rho })
               v->resize(N);
            for (auto *v : { &Uc, &Pc, &X, &dr, &Ge, &gd, &Kc, &cen })
               v->resize(3 * N);
            for (auto *v : { &Ucc, &Hd, &Pcc, &T, &E2, &cenG })
               v->resize(9 * N);
            cenH.resize(27 * N);
            Gc.resize(9);
            for (auto *v : { &A, &S, &phiV })
               v->resize(N * N);
            phiG.resize(3 * N * N);
            phiH.resize(9 * N * N);
            piv.resize(N);
            comp.resize(N);
            line0.resize(N + 1);
            vol.resize(N);
         }
         if (nLines > lCap)
         {
            grew = true;
            lCap = nLines;
            L.resize((size_t)nLines);
            gO.resize(3 * (size_t)nLines);
            hO.resize(9 * (size_t)nLines);
         }
         if (maxLines > lMax)
         {
            grew = true;
            lMax = maxLines;
            const size_t M = (size_t)maxLines;
            Uo.resize(M);
            Uod.resize(M);
            Uoo.resize(M * M);
            Uodd.resize(M);
            Uood.resize(M * M);
            L2.resize(M);
            for (auto *v : { &Vo, &Vdo })
               v->resize(M);
            Voo.resize(M * M);
            for (auto *v : { &Mo, &Mdo })
               v->resize(2 * M);
            Moo.resize(2 * M * M);
            for (auto *v : { &px0, &py0, &px1, &py1 })
               v->resize(4 + M);
            lb0.resize(4 + M);
            lb1.resize(4 + M);
            for (auto *v : { &a3s, &m3s, &gO2 })
               v->resize(3 * M);
            hO2.resize(9 * M);
         }
         return grew;
      }
   };

   inline double Dot(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

   // A region's overlap of dent i's uncut paraboloid (depth d, its own plane and foot) with its slopes on the centre (closed forms). The region's lines: per line the crease's
   // point a_k and the unit in-plane normal t_k (in i's plane) toward the kept side (3 per line, contiguous), placed as Creases places a crease (at the crease's own depth, with
   // i's centre height h). The volume V (and, M non-null, the first moment M in i's plane frame from the foot) by SoftCut::OverlapVol with its slopes in (d, o), chained onto
   // the centre as Cut3 chains U (d = R - h: gradient -n, no Hessian; each offset o_k by Creases' gO, hO):
   //   grad X = -X_d n + sum_k X_ok gO_k,  Hess X = X_dd n n^T - sum_k X_dok (n gO_k^T + gO_k n^T) + sum_kl X_okol gO_k gO_l^T + sum_k X_ok hO_k   (X = V and each M component)
   // False: no overlap (V <= 0)
   inline bool Region(const Dent &Di, const int i, const double *c, const double *a3, const double *t3, const int nl, Work &w, const double R, Sl &V, Sl *M)
   {
      const double h = w.hv[(size_t)i], d = w.dv[(size_t)i];
      SoftCut::Creases(c, h, Di.n, Di.e1, Di.e2, R, a3, t3, nl, w.L2.data(), w.gO2.data(), w.hO2.data());
      SoftCut::MomentOut mo;
      mo.Mo = w.Mo.data();
      mo.Mdo = w.Mdo.data();
      mo.Moo = w.Moo.data();
      double v = 0.0, vd = 0.0, vdd = 0.0;
      if (!SoftCut::OverlapVol(d, R, w.L2.data(), nl, w.px0.data(), w.py0.data(), w.px1.data(), w.py1.data(), w.lb0.data(), w.lb1.data(), v, vd, vdd, w.Vo.data(), w.Vdo.data(),
                               w.Voo.data(), M != nullptr ? &mo : nullptr)
          || !(v > 0.0))
         return false;
      const int nx = M != nullptr ? 3 : 1;   // V, then M's two components
      const double *n = Di.n, *gO = w.gO2.data(), *hO = w.hO2.data();
      for (int x = 0; x < nx; x++)
      {
         Sl &o = x == 0 ? V : M[x - 1];
         o.v = x == 0 ? v : mo.M[x - 1];
         const double Xd = x == 0 ? vd : mo.Md[x - 1], Xdd = x == 0 ? vdd : mo.Mdd[x - 1];
         const int sO = x == 0 ? 1 : 2, oO = x == 0 ? 0 : x - 1;   // (V's per-line arrays: stride 1; M's: stride 2, component x - 1)
         const double *Xo = x == 0 ? w.Vo.data() : w.Mo.data(), *Xdo = x == 0 ? w.Vdo.data() : w.Mdo.data(), *Xoo = x == 0 ? w.Voo.data() : w.Moo.data();
         for (int p = 0; p < 3; p++)
         {
            double g = -Xd * n[p];
            for (int k = 0; k < nl; k++)
               g += Xo[sO * k + oO] * gO[3 * k + p];
            o.g[p] = g;
         }
         for (int p = 0; p < 3; p++)
            for (int q = p; q < 3; q++)
            {
               double hh = Xdd * n[p] * n[q];
               for (int k = 0; k < nl; k++)
               {
                  const double *gk = gO + 3 * k;
                  hh += -Xdo[sO * k + oO] * (n[p] * gk[q] + gk[p] * n[q]) + Xo[sO * k + oO] * hO[9 * k + 3 * p + q];
                  for (int l = 0; l < nl; l++)
                     hh += Xoo[sO * (k * nl + l) + oO] * gk[p] * gO[3 * l + q];
               }
               o.H[3 * p + q] = o.H[3 * q + p] = hh;
            }
      }
      return true;
   }

   // the set's coupling phi_ij = f_ij C_ij on the centre, with its slopes (B1, B2), into w.phiV, phiG, phiH (symmetric in i, j; 0 on the diagonal); iE = 1 / E* (C = iE / (pi s)).
   // Each step's slopes by hand:
   //   the foot F = c - h n (h = n . (c - x0)): dF_k/dc_p = delta_kp - n_k n_p, no Hessian
   //   a cut dent's centroid X = F + u1 e1 + u2 e2, u_a = M_a / V (Quot): dX_k/dc = (I - n n^T)_k + e1_k grad u1 + e2_k grad u2, d2X_k/dc2 = e1_k Hess u1 + e2_k Hess u2
   //   a whole dent's: its foot (volume pi R d^2, its value only: the flag of pressing)
   //   the spacing's inverse w = 1 / s = (s2)^-1/2, s2 = sum_k dx_k^2, dx = X_i - X_j: grad s2 = 2 sum dx_k grad dx_k, Hess s2 = 2 sum (grad dx_k grad dx_k^T + dx_k Hess dx_k);
   //     grad w = w1 grad s2, Hess w = w1 Hess s2 + w2 grad s2 grad s2^T, w1 = -w^3 / 2, w2 = 3 w^5 / 4
   //   the fade's shares phi_a|b = V_aa / (V_aa + V_a->b) (Quot), f = phi_a|b + phi_b|a - 1 (slopes add); the far sink f = 1 (no slopes)
   //   phi = kappa f w, kappa = iE / pi: grad phi = kappa (w grad f + f grad w), Hess phi = kappa (w Hess f + f Hess w + grad f grad w^T + grad w grad f^T)
   inline void Coupling(const Dent *D, const int N, const double *cc, const double R, const double iE, Work &w)
   {
      // chains of cut lines (cidpaper 1a): components through each line's neighbour
      for (int i = 0; i < N; i++)
         w.comp[(size_t)i] = i;
      const auto root = [&](int i) {
         while (w.comp[(size_t)i] != i)
            i = w.comp[(size_t)i];
         return i;
      };
      for (int i = 0; i < N; i++)
         for (int k = 0; k < D[i].nl; k++)
         {
            const int j = D[i].nb != nullptr ? D[i].nb[k] : -1;
            if (j >= 0 && j < N)
            {
               const int ri = root(i), rj = root(j);
               if (ri != rj)
                  w.comp[(size_t)std::max(ri, rj)] = std::min(ri, rj);
            }
         }
      // each dent's overlap volume on its kept region and its centroid (a whole dent: the foot, its volume pi R d^2 only as a flag of pressing); per dent once: its height,
      // depth and overlap disk's radius at the centre (the pairs below read them)
      for (int i = 0; i < N; i++)
      {
         const Dent &Di = D[i];
         const double hv = (cc[0] - Di.x0[0]) * Di.n[0] + (cc[1] - Di.x0[1]) * Di.n[1] + (cc[2] - Di.x0[2]) * Di.n[2], dv = R - hv;
         w.hv[(size_t)i] = hv;
         w.dv[(size_t)i] = dv;
         w.rho[(size_t)i] = dv > 0.0 ? std::sqrt(2.0 * R * dv) : 0.0;
         double *X = &w.cen[3 * (size_t)i], *XG = &w.cenG[9 * (size_t)i], *XH = &w.cenH[27 * (size_t)i];
         for (int k = 0; k < 3; k++)
         {
            X[k] = cc[k] - hv * Di.n[k];   // the foot
            for (int p = 0; p < 3; p++)
               XG[3 * k + p] = (k == p ? 1.0 : 0.0) - Di.n[k] * Di.n[p];
         }
         for (int k = 0; k < 27; k++)
            XH[k] = 0.0;
         w.vol[(size_t)i] = Sl();
         if (!(dv > 0.0) || !(hv > 0.0))
            continue;
         if (Di.nl == 0)
         {
            w.vol[(size_t)i].v = SoftCut::kPi * R * dv * dv;
            continue;
         }
         Sl V, M[2];   // the dent's own creases, as Creases places them
         if (!Region(Di, i, cc, Di.a, Di.t, Di.nl, w, R, V, M))
            continue;   // its kept region holds no overlap: no share, no coupling (xspair: pairs of pressed dents only)
         w.vol[(size_t)i] = V;
         Sl u[2];
         Quot(M[0], V, u[0]);
         Quot(M[1], V, u[1]);
         for (int k = 0; k < 3; k++)
         {
            X[k] = X[k] + u[0].v * Di.e1[k] + u[1].v * Di.e2[k];
            for (int p = 0; p < 3; p++)
               XG[3 * k + p] += Di.e1[k] * u[0].g[p] + Di.e2[k] * u[1].g[p];
            for (int pq = 0; pq < 9; pq++)
               XH[9 * k + pq] = Di.e1[k] * u[0].H[pq] + Di.e2[k] * u[1].H[pq];
         }
      }
      const double kappa = iE / SoftCut::kPi;
      for (int i = 0; i < N; i++)
      {
         {
            const size_t ii = (size_t)(i * N + i);
            w.phiV[ii] = 0.0;
            for (int k = 0; k < 3; k++)
               w.phiG[3 * ii + k] = 0.0;
            for (int k = 0; k < 9; k++)
               w.phiH[9 * ii + k] = 0.0;
         }
         for (int j = i + 1; j < N; j++)
         {
            const Dent &Di = D[i], &Dj = D[j];
            double pv = 0.0, pg[3] = { 0.0, 0.0, 0.0 }, pH[9] = {};
            if (w.vol[(size_t)i].v > 0.0 && w.vol[(size_t)j].v > 0.0)
            {
               // the spacing's inverse
               const double *Xi = &w.cen[3 * (size_t)i], *Xj = &w.cen[3 * (size_t)j], *Gi = &w.cenG[9 * (size_t)i], *Gj = &w.cenG[9 * (size_t)j];
               const double *Hi = &w.cenH[27 * (size_t)i], *Hj = &w.cenH[27 * (size_t)j];
               const double dx[3] = { Xi[0] - Xj[0], Xi[1] - Xj[1], Xi[2] - Xj[2] };
               const double s2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2], wv = 1.0 / std::sqrt(s2), w1 = -0.5 * wv * wv * wv, w2 = 0.75 * wv * wv * wv * wv * wv;
               double g2[3] = { 0.0, 0.0, 0.0 }, H2[9] = {}, gw[3], Hw[9];
               for (int k = 0; k < 3; k++)
               {
                  double gk[3];
                  for (int p = 0; p < 3; p++)
                  {
                     gk[p] = Gi[3 * k + p] - Gj[3 * k + p];
                     g2[p] += 2.0 * dx[k] * gk[p];
                  }
                  for (int p = 0; p < 3; p++)
                     for (int q = 0; q < 3; q++)
                        H2[3 * p + q] += 2.0 * (gk[p] * gk[q] + dx[k] * (Hi[9 * k + 3 * p + q] - Hj[9 * k + 3 * p + q]));
               }
               for (int p = 0; p < 3; p++)
                  gw[p] = w1 * g2[p];
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                     Hw[3 * p + q] = w1 * H2[3 * p + q] + w2 * g2[p] * g2[q];
               // the fade
               Sl f;
               f.v = 1.0;
               if (Di.nl > 0 && Dj.nl > 0 && root(i) == root(j))
               {
                  // phi_a|b = V_aa / (V_aa + V_a->b): V_a->b = a's uncut dent over region b, b's creases seen in a's plane (the crease's direction projected, its normal in a's plane
                  // turned toward b's side; placed at the crease's own depth with a's centre height). A crease a shares with b maps onto a's own line, flipped: on two faces this
                  // is the paper's beyond-the-fold volume; on a flat vertex region b exactly, so f = 0 (one Hertz dent).
                  Sl share[2];
                  for (int side = 0; side < 2; side++)
                  {
                     const int ia = side == 0 ? i : j;
                     const Dent &Da = side == 0 ? Di : Dj, &Db = side == 0 ? Dj : Di;
                     const double ha = w.hv[(size_t)ia];
                     int nm = 0;
                     bool apart = false;   // the cheap reject (piece 3b): a line of region b with the whole overlap disk on its far side
                     for (int k = 0; k < Db.nl && !apart; k++)
                     {
                        const double *tk = Db.t + 3 * k;
                        const double uu[3] = { Db.n[1] * tk[2] - Db.n[2] * tk[1], Db.n[2] * tk[0] - Db.n[0] * tk[2], Db.n[0] * tk[1] - Db.n[1] * tk[0] };   // along the crease
                        const double un = Dot(uu, Da.n), up[3] = { uu[0] - un * Da.n[0], uu[1] - un * Da.n[1], uu[2] - un * Da.n[2] };
                        double m[3] = { Da.n[1] * up[2] - Da.n[2] * up[1], Da.n[2] * up[0] - Da.n[0] * up[2], Da.n[0] * up[1] - Da.n[1] * up[0] };
                        const double ml = std::sqrt(Dot(m, m));
                        if (!(ml > 0.0))
                           continue;   // a crease along a's normal bounds nothing in a's plane
                        const double sg = Dot(m, tk) >= 0.0 ? 1.0 / ml : -1.0 / ml;
                        double *mk = &w.m3s[3 * (size_t)nm], *ak = &w.a3s[3 * (size_t)nm];
                        for (int q = 0; q < 3; q++)
                        {
                           mk[q] = m[q] * sg;
                           ak[q] = Db.a[3 * k + q];
                        }
                        // REJECT (derived, no tuned distance): the line is placed at offset o = CreaseOffset(uc, h) relative to the foot (kept side m . x >= o); the dent's overlap
                        // lies in the disk |x| < rho = sqrt(2 R d) about the foot, so o >= rho leaves no overlap in region b: V_a->b = 0 exactly and the share is 1, as the
                        // integral gives (OverlapVol: the foot outside, Phi 0, every chord short of the disk)
                        const double uc = (cc[0] - ak[0]) * mk[0] + (cc[1] - ak[1]) * mk[1] + (cc[2] - ak[2]) * mk[2];
                        apart = SoftCut::CreaseOffset(uc, ha, R) >= w.rho[(size_t)ia];
                        nm++;
                     }
                     const Sl &Vaa = w.vol[(size_t)ia];
                     Sl Vab;
                     if (!apart && Region(Da, ia, cc, w.a3s.data(), w.m3s.data(), nm, w, R, Vab, nullptr))
                     {
                        Sl Tt;   // V_aa + V_a->b
                        Tt.v = Vaa.v + Vab.v;
                        for (int p = 0; p < 3; p++)
                           Tt.g[p] = Vaa.g[p] + Vab.g[p];
                        for (int pq = 0; pq < 9; pq++)
                           Tt.H[pq] = Vaa.H[pq] + Vab.H[pq];
                        Quot(Vaa, Tt, share[side]);
                     }
                     else
                        share[side].v = 1.0;
                  }
                  f.v = share[0].v + share[1].v - 1.0;
                  for (int p = 0; p < 3; p++)
                     f.g[p] = share[0].g[p] + share[1].g[p];
                  for (int pq = 0; pq < 9; pq++)
                     f.H[pq] = share[0].H[pq] + share[1].H[pq];
               }
               pv = f.v * kappa * wv;
               for (int p = 0; p < 3; p++)
                  pg[p] = kappa * (wv * f.g[p] + f.v * gw[p]);
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                     pH[3 * p + q] = kappa * (wv * f.H[3 * p + q] + f.v * Hw[3 * p + q] + f.g[p] * gw[q] + gw[p] * f.g[q]);
            }
            for (const size_t ij : { (size_t)(i * N + j), (size_t)(j * N + i) })
            {
               w.phiV[ij] = pv;
               for (int k = 0; k < 3; k++)
                  w.phiG[3 * ij + k] = pg[k];
               for (int k = 0; k < 9; k++)
                  w.phiH[9 * ij + k] = pH[k];
            }
         }
      }
   }

   // dent i at effective depth e with its lines held (Creases at the centre): U, P = dU/de, K = dP/de; with slopes (full): dU/dc |e, dP/dc, d2U/dc2 |e and K3 = dK/de,
   // Kc = dK/dc |e, Pcc = d2P/dc2 |e (a whole dent: its law's own third slope, Hertz 0.75 kH e^-0.5, no slope on c at fixed e; a cut dent: Dent's third slopes U_ddd, and by
   // the chain rule through its lines' offsets Kc = sum_k U_okdd go_k, Pcc = sum_k U_okd ho_k + sum_kl U_okold go_k go_l^T)
   inline void DentAt(const Dent &Di, const int i, const double e, const double R, Work &w, const bool full)
   {
      double *Uc = &w.Uc[3 * (size_t)i], *Pc = &w.Pc[3 * (size_t)i], *Ucc = &w.Ucc[9 * (size_t)i];
      for (int k = 0; k < 3; k++)
         Uc[k] = Pc[k] = 0.0;
      for (int k = 0; k < 9; k++)
         Ucc[k] = 0.0;
      w.U[(size_t)i] = w.P[(size_t)i] = w.K[(size_t)i] = 0.0;
      double *const Kc = full ? &w.Kc[3 * (size_t)i] : nullptr, *const Pcc = full ? &w.Pcc[9 * (size_t)i] : nullptr;
      if (full)
      {
         w.K3[(size_t)i] = 0.0;
         for (int k = 0; k < 3; k++)
            Kc[k] = 0.0;
         for (int k = 0; k < 9; k++)
            Pcc[k] = 0.0;
      }
      const ContactLaw::Law &law = *Di.law;
      w.P0[(size_t)i] = e > 0.0 ? law.kH * e * std::sqrt(e) : 0.0;   // the uncut Hertz load: the scale of P's rounding (the stop test)
      if (Di.nl == 0)
      {
         w.U[(size_t)i] = law.V(e);
         w.P[(size_t)i] = law.F(e);
         w.K[(size_t)i] = law.K(e);
         if (e > 0.0)
            w.P0[(size_t)i] = std::max(w.P0[(size_t)i], w.P[(size_t)i]);
         if (full && e > 0.0)
            w.K3[(size_t)i] = 0.75 * law.kH / std::sqrt(e);
         return;
      }
      if (!(w.d[(size_t)i] < R))
         return;   // the centre on or below the plane: not pressed (Cut3's rule)
      const int l0 = w.line0[(size_t)i], nl = Di.nl;
      SoftCut::Dent2 t2;
      SoftCut::Dent3rd x3;
      x3.Uodd = w.Uodd.data();
      x3.Uood = w.Uood.data();
      if (!SoftCut::Dent(e, R, law.kH, &w.L[(size_t)l0], nl, t2, full ? w.Uo.data() : nullptr, full ? w.Uod.data() : nullptr, full ? w.Uoo.data() : nullptr, full ? &x3 : nullptr))
         return;
      w.U[(size_t)i] = t2.U;
      w.P[(size_t)i] = t2.Ud;
      w.K[(size_t)i] = t2.Udd;
      if (!full)
         return;
      const double *gO = &w.gO[3 * (size_t)l0], *hO = &w.hO[9 * (size_t)l0];
      w.K3[(size_t)i] = x3.Uddd;
      for (int k = 0; k < nl; k++)
         for (int q = 0; q < 3; q++)
            Kc[q] += w.Uodd[(size_t)k] * gO[3 * k + q];
      for (int p = 0; p < 3; p++)
         for (int q = 0; q < 3; q++)
         {
            double v = 0.0;
            for (int k = 0; k < nl; k++)
            {
               v += w.Uod[(size_t)k] * hO[9 * k + 3 * p + q];
               for (int l = 0; l < nl; l++)
                  v += w.Uood[(size_t)(k * nl + l)] * gO[3 * k + p] * gO[3 * l + q];
            }
            Pcc[3 * p + q] = v;
         }
      // U depends on the centre at fixed e only through the lines' offsets (Cut3's chain rule with the depth's part left to e)
      for (int k = 0; k < nl; k++)
         for (int q = 0; q < 3; q++)
         {
            Uc[q] += w.Uo[(size_t)k] * gO[3 * k + q];
            Pc[q] += w.Uod[(size_t)k] * gO[3 * k + q];
         }
      for (int p = 0; p < 3; p++)
         for (int q = 0; q < 3; q++)
         {
            double v = 0.0;
            for (int k = 0; k < nl; k++)
            {
               v += w.Uo[(size_t)k] * hO[9 * k + 3 * p + q];
               for (int l = 0; l < nl; l++)
                  v += w.Uoo[(size_t)(k * nl + l)] * gO[3 * k + p] * gO[3 * l + q];
            }
            Ucc[3 * p + q] = v;
         }
   }

   // LU with partial pivoting of the N x N matrix a (row-major, in place); false: a zero pivot (singular)
   inline bool LU(double *a, int *piv, const int N)
   {
      for (int k = 0; k < N; k++)
      {
         int p = k;
         for (int i = k + 1; i < N; i++)
            if (std::fabs(a[i * N + k]) > std::fabs(a[p * N + k]))
               p = i;
         piv[k] = p;
         if (!(a[p * N + k] != 0.0))
            return false;
         if (p != k)
            for (int j = 0; j < N; j++)
               std::swap(a[k * N + j], a[p * N + j]);
         for (int i = k + 1; i < N; i++)
         {
            const double m = a[i * N + k] / a[k * N + k];
            a[i * N + k] = m;
            for (int j = k + 1; j < N; j++)
               a[i * N + j] -= m * a[k * N + j];
         }
      }
      return true;
   }
   inline void LUSolve(const double *a, const int *piv, const int N, double *b)
   {
      for (int k = 0; k < N; k++)   // P b first (LU swapped whole rows: the multipliers stand in their final rows)
         std::swap(b[k], b[piv[k]]);
      for (int k = 0; k < N; k++)
      {
         for (int i = k + 1; i < N; i++)
            b[i] -= a[i * N + k] * b[k];
      }
      for (int k = N - 1; k >= 0; k--)
      {
         for (int j = k + 1; j < N; j++)
            b[k] -= a[k * N + j] * b[j];
         b[k] /= a[k * N + k];
      }
   }

   // The effective depths' second slopes d2e/dc2 at the solution (the coupled patch's turn, D1). Differentiating r_i(e(c), c) = 0 twice:
   //   A E2_i = -T_i,  E = de/dc = -X,  A the inner matrix at the solution (Solve's last LU),
   //   T_i = -Hess d_i + sum_{j != i} [ P_j Hess phi_ij + grad phi_ij Pc_j^T + Pc_j grad phi_ij^T + phi_ij Pcc_j + B_ij E_j^T + E_j B_ij^T + phi_ij K3_j E_j E_j^T ],
   //   B_ij = K_j grad phi_ij + phi_ij Kc_j   (r_i = e_i - d_i + sum_j phi_ij P_j(e_j, c): d/dc of A_ij = phi_ij K_j gives the B and K3 terms, d/dc of dr_i/dc the rest)
   // Into w.E2 (9 per dent, symmetric). Needs DentAt(full) at the solution and w.X, w.A, w.piv as Solve leaves them
   inline void DepthHess(const int N, Work &w)
   {
      for (int i = 0; i < N; i++)
      {
         double *T = &w.T[9 * (size_t)i];
         const double *Hdi = &w.Hd[9 * (size_t)i];
         for (int p = 0; p < 9; p++)
            T[p] = -Hdi[p];
         for (int j = 0; j < N; j++)
         {
            if (j == i)
               continue;
            const size_t ij = (size_t)(i * N + j);
            const double phv = w.phiV[ij], *phg = &w.phiG[3 * ij], *phH = &w.phiH[9 * ij];
            const double *Pcj = &w.Pc[3 * (size_t)j], *Kcj = &w.Kc[3 * (size_t)j], *Pccj = &w.Pcc[9 * (size_t)j];
            const double Pj = w.P[(size_t)j], Kj = w.K[(size_t)j], K3j = w.K3[(size_t)j];
            double Ej[3], B[3];
            for (int k = 0; k < 3; k++)
            {
               Ej[k] = -w.X[3 * (size_t)j + k];
               B[k] = Kj * phg[k] + phv * Kcj[k];
            }
            for (int p = 0; p < 3; p++)
               for (int q = 0; q < 3; q++)
                  T[3 * p + q] += Pj * phH[3 * p + q] + phg[p] * Pcj[q] + Pcj[p] * phg[q] + phv * Pccj[3 * p + q] + B[p] * Ej[q] + Ej[p] * B[q] + phv * K3j * Ej[p] * Ej[q];
         }
      }
      for (int pq = 0; pq < 9; pq++)
      {
         for (int i = 0; i < N; i++)
            w.de[(size_t)i] = -w.T[9 * (size_t)i + pq];
         LUSolve(w.A.data(), w.piv.data(), N, w.de.data());
         for (int i = 0; i < N; i++)
            w.E2[9 * (size_t)i + pq] = w.de[(size_t)i];
      }
   }

   // A dent's SHARE of the set's energy (soft_sink, brief_sink1: the read hands the object's energy to today's merge, FoldSum, as one own term per dent, so the item's merged
   // depth carries V exactly and each patch's normal and its turn are the slopes of its dents' shares): S_i = U_i(e_i) + 1/2 P_i (d_i - e_i) = U_i + 1/2 sum_j phi_ij P_i P_j
   // (each pair's term split equally between its two dents; d_i - e_i = sum_j phi_ij P_j at the root), so sum_i S_i = V. With a = d - e (grad a = grad d - E, Hess a =
   // Hess d - E2), E = de/dc, gQ = Pc + K E (P's slope along the solution):
   //   grad S = Uc + P E + 1/2 [gQ a + P grad a]
   //   Hess S = [Ucc + Pc E^T + E Pc^T + K E E^T + P E2] + 1/2 [HQ a + gQ grad a^T + grad a gQ^T + P Hess a],  HQ = Pcc + Kc E^T + E Kc^T + K3 E E^T + K E2
   // Needs a solved Solve (DepthHess: E2; DentAt full: K3, Kc, Pcc)
   inline void Share(const int i, const Work &w, double &S, double g[3], double H[9])
   {
      const size_t I = (size_t)i;
      const double *Uc = &w.Uc[3 * I], *Pc = &w.Pc[3 * I], *Ucc = &w.Ucc[9 * I], *E2 = &w.E2[9 * I], *Kc = &w.Kc[3 * I], *Pcc = &w.Pcc[9 * I], *gd = &w.gd[3 * I], *Hd = &w.Hd[9 * I];
      const double P = w.P[I], K = w.K[I], K3 = w.K3[I], a = w.d[I] - w.e[I];
      double E[3], gQ[3], ga[3];
      for (int k = 0; k < 3; k++)
      {
         E[k] = -w.X[3 * I + k];
         gQ[k] = Pc[k] + K * E[k];
         ga[k] = gd[k] - E[k];
      }
      S = w.U[I] + 0.5 * P * a;
      for (int k = 0; k < 3; k++)
         g[k] = Uc[k] + P * E[k] + 0.5 * (gQ[k] * a + P * ga[k]);
      for (int p = 0; p < 3; p++)
         for (int q = 0; q < 3; q++)
         {
            const int pq = 3 * p + q;
            const double HU = Ucc[pq] + Pc[p] * E[q] + E[p] * Pc[q] + K * E[p] * E[q] + P * E2[pq];
            const double HQ = Pcc[pq] + Kc[p] * E[q] + E[p] * Kc[q] + K3 * E[p] * E[q] + K * E2[pq];
            H[pq] = HU + 0.5 * (HQ * a + gQ[p] * ga[q] + ga[p] * gQ[q] + P * (Hd[pq] - E2[pq]));
         }
   }

   // THE SOLVE: the set of N >= 2 dents of one object and one ball at centre c (ball radius R; iE = 1 / E*): the energy, its gradient and Hessian, and the effective depths'
   // second slopes (DepthHess, for the shares' turn). w: grown by the caller between cycles (Reserve(N, total lines, most lines)).
   inline int Solve(const Dent *D, const int N, const double *c, const double R, const double iE, Work &w, Result &o)
   {
      o = Result();
      // depths and lines at the centre (position only, held through the solve)
      int l0 = 0;
      for (int i = 0; i < N; i++)
      {
         const Dent &Di = D[i];
         const double r[3] = { c[0] - Di.x0[0], c[1] - Di.x0[1], c[2] - Di.x0[2] }, h = Dot(Di.n, r);
         w.d[(size_t)i] = R - h;
         for (int k = 0; k < 3; k++)   // the depth's gradient and Hessian on the centre: a plane's -n and 0
            w.gd[3 * (size_t)i + k] = -Di.n[k];
         for (int k = 0; k < 9; k++)
            w.Hd[9 * (size_t)i + k] = 0.0;
         w.line0[(size_t)i] = l0;
         if (Di.nl > 0 && h > 0.0)
            SoftCut::Creases(c, h, Di.n, Di.e1, Di.e2, R, Di.a, Di.t, Di.nl, &w.L[(size_t)l0], &w.gO[3 * (size_t)l0], &w.hO[9 * (size_t)l0]);
         l0 += Di.nl;
      }
      Coupling(D, N, c, R, iE, w);
      // Newton on e from e = d (no guess kept between calls: ModelStandards 6, snapshot trap). Residual r_i = e_i - d_i + sum_j phi_ij P_j(e_j); accepted only when every
      // |r_i| is under the rounding of its own terms: a sum of N + 1 terms (e_i, d_i, N - 1 products), each product phi P with P's closed form (a fan of a few terms, each to
      // about one ulp of the uncut load P0): the summation bound gamma_N (N eps/2 of the sum of magnitudes) plus one eps per term for the products' and P's own rounding:
      // tol_i = (N + 2) eps (|e_i| + |d_i| + sum_j |phi_ij| P0_j). A step that does not reach it within the steps Newton needs from e = d on a convex set (quadratic: 2-4 in the
      // paper, xssoft item 3) is no root: the solve fails (kNoRoot) and the step halves; nothing is accepted on the step size alone (ModelStandards 6, stalled search).
      constexpr double eps = 2.220446049250313e-16;
      constexpr int kNewtonNet = 50;   // (a net only: a solve still moving after 50 steps is reported failed, never taken)
      for (int i = 0; i < N; i++)
         w.e[(size_t)i] = w.d[(size_t)i];
      bool solved = false;
      for (int it = 0; it <= kNewtonNet; it++)
      {
         for (int i = 0; i < N; i++)
            DentAt(D[i], i, w.e[(size_t)i], R, w, false);
         bool ok = true;
         for (int i = 0; i < N; i++)
         {
            double ri = w.e[(size_t)i] - w.d[(size_t)i], sc = std::fabs(w.e[(size_t)i]) + std::fabs(w.d[(size_t)i]);
            for (int j = 0; j < N; j++)
               if (j != i)
               {
                  const double ph = w.phiV[(size_t)(i * N + j)];
                  ri += ph * w.P[(size_t)j];
                  sc += std::fabs(ph) * w.P0[(size_t)j];
               }
            w.r[(size_t)i] = ri;
            if (!(std::fabs(ri) <= (N + 2) * eps * sc))
               ok = false;
         }
         if (ok)
         {
            solved = true;
            o.newton = it;
            break;
         }
         if (it == kNewtonNet)
            break;
         for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
               w.A[(size_t)(i * N + j)] = (i == j ? 1.0 : 0.0) + w.phiV[(size_t)(i * N + j)] * w.K[(size_t)j];
         if (!LU(w.A.data(), w.piv.data(), N))
            return o.status = kNotPositive;
         for (int i = 0; i < N; i++)
            w.de[(size_t)i] = w.r[(size_t)i];
         LUSolve(w.A.data(), w.piv.data(), N, w.de.data());
         for (int i = 0; i < N; i++)
            w.e[(size_t)i] -= w.de[(size_t)i];
      }
      if (!solved)
         return o.status = kNoRoot;
      // at the solution: each dent with its slopes; the inner matrix's positive definiteness (Cholesky of I + D Phi D, D = sqrt K: the convex split, unique)
      for (int i = 0; i < N; i++)
         DentAt(D[i], i, w.e[(size_t)i], R, w, true);
      for (int i = 0; i < N; i++)
         for (int j = 0; j < N; j++)
            w.S[(size_t)(i * N + j)] = (i == j ? 1.0 : 0.0) + std::sqrt(w.K[(size_t)i]) * w.phiV[(size_t)(i * N + j)] * std::sqrt(w.K[(size_t)j]);
      double margin = 1.0;
      for (int k = 0; k < N; k++)
      {
         double p = w.S[(size_t)(k * N + k)];
         for (int q = 0; q < k; q++)
            p -= w.S[(size_t)(k * N + q)] * w.S[(size_t)(k * N + q)];
         margin = std::min(margin, p);
         if (!(p > 0.0))
         {
            o.margin = margin;
            return o.status = kNotPositive;
         }
         const double sp = std::sqrt(p);
         w.S[(size_t)(k * N + k)] = sp;
         for (int i = k + 1; i < N; i++)
         {
            double v = w.S[(size_t)(i * N + k)];
            for (int q = 0; q < k; q++)
               v -= w.S[(size_t)(i * N + q)] * w.S[(size_t)(k * N + q)];
            w.S[(size_t)(i * N + k)] = v / sp;
         }
      }
      o.margin = margin;
      // energy and gradient (envelope)
      double V = 0.0, g[3] = { 0.0, 0.0, 0.0 };
      for (int i = 0; i < N; i++)
      {
         V += w.U[(size_t)i];
         for (int k = 0; k < 3; k++)
            g[k] += w.Uc[3 * (size_t)i + k] + w.P[(size_t)i] * w.gd[3 * (size_t)i + k];   // (a plane's grad d_i = -n_i)
      }
      for (int i = 0; i < N; i++)
         for (int j = i + 1; j < N; j++)
         {
            const size_t ij = (size_t)(i * N + j);
            const double PP = w.P[(size_t)i] * w.P[(size_t)j];
            V += w.phiV[ij] * PP;
            for (int k = 0; k < 3; k++)
               g[k] -= PP * w.phiG[3 * ij + k];
         }
      // Hessian: dG/dc at fixed e; dG/de_k; dr/dc; de/dc = -A^-1 dr/dc with A at the solution (factored once)
      double *Gc = w.Gc.data();
      for (int p = 0; p < 9; p++)
         Gc[p] = 0.0;
      for (int i = 0; i < N; i++)
      {
         const double *Pc = &w.Pc[3 * (size_t)i], *Ucc = &w.Ucc[9 * (size_t)i], *gdi = &w.gd[3 * (size_t)i], *Hdi = &w.Hd[9 * (size_t)i];
         for (int p = 0; p < 3; p++)   // d/dc of U_c + P grad d at fixed e: U_cc + grad d P_c^T + P Hess d
            for (int q = 0; q < 3; q++)
               Gc[3 * p + q] += Ucc[3 * p + q] + gdi[p] * Pc[q] + w.P[(size_t)i] * Hdi[q + 3 * p];
      }
      for (int i = 0; i < N; i++)
      {
         double *Ge = &w.Ge[3 * (size_t)i], *dr = &w.dr[3 * (size_t)i];
         const double *Pci = &w.Pc[3 * (size_t)i];
         for (int k = 0; k < 3; k++)
         {
            Ge[k] = Pci[k] + w.K[(size_t)i] * w.gd[3 * (size_t)i + k];
            dr[k] = -w.gd[3 * (size_t)i + k];   // -grad d_i
         }
         for (int j = 0; j < N; j++)
         {
            if (j == i)
               continue;
            const size_t ij = (size_t)(i * N + j);
            const double phv = w.phiV[ij], *phg = &w.phiG[3 * ij], *phH = &w.phiH[9 * ij];
            const double *Pcj = &w.Pc[3 * (size_t)j];
            for (int k = 0; k < 3; k++)
            {
               Ge[k] -= w.K[(size_t)i] * w.P[(size_t)j] * phg[k];
               dr[k] += phg[k] * w.P[(size_t)j] + phv * Pcj[k];
            }
            if (j > i)   // the pair's own terms of dG/dc
            {
               const double PP = w.P[(size_t)i] * w.P[(size_t)j];
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                     Gc[3 * p + q] -= PP * phH[3 * p + q] + phg[p] * (w.P[(size_t)j] * Pci[q] + w.P[(size_t)i] * Pcj[q]);
            }
         }
      }
      for (int i = 0; i < N; i++)
         for (int j = 0; j < N; j++)
            w.A[(size_t)(i * N + j)] = (i == j ? 1.0 : 0.0) + w.phiV[(size_t)(i * N + j)] * w.K[(size_t)j];
      if (!LU(w.A.data(), w.piv.data(), N))
         return o.status = kNotPositive;
      for (int q = 0; q < 3; q++)   // X = A^-1 dr/dc, column by column
      {
         for (int i = 0; i < N; i++)
            w.de[(size_t)i] = w.dr[3 * (size_t)i + q];
         LUSolve(w.A.data(), w.piv.data(), N, w.de.data());
         for (int i = 0; i < N; i++)
            w.X[3 * (size_t)i + q] = w.de[(size_t)i];
      }
      for (int p = 0; p < 3; p++)
         for (int q = 0; q < 3; q++)
         {
            double v = Gc[3 * p + q];
            for (int k = 0; k < N; k++)
               v -= w.Ge[3 * (size_t)k + p] * w.X[3 * (size_t)k + q];
            o.H[3 * p + q] = v;
         }
      for (int p = 0; p < 3; p++)   // (symmetric in total; the mean removes rounding only)
         for (int q = p + 1; q < 3; q++)
            o.H[3 * p + q] = o.H[3 * q + p] = 0.5 * (o.H[3 * p + q] + o.H[3 * q + p]);
      DepthHess(N, w);
      o.V = V;
      for (int k = 0; k < 3; k++)
         o.g[k] = g[k];
      return o.status;
   }
}
