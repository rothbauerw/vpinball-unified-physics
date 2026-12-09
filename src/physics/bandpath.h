// bandpath.h - BandDesign Part D (D1, D2): one span's band centre line, the taut path at fixed height round the end posts' circles, stop
// posts, the plate's corner circles (the face their straight run), each ball's slice circle and the corners where a ball's circle crosses a
// solid's outline. Output: L, its exact gradient and Hessian in every ball's (x, y, z) and the plate angle phi, and the path's pieces.
// Pure SI, no VPX types (MS 2e); no allocation, strings, getenv or globals (MS 4d); no Jet types (DR 6): hand-written slopes chained once.
// The law is the paper model's: runs/2026-12-05-band-tied/d2ccheck.py (spans, notches, stop posts, balls, corners; the band on a span's own
// posts is part of the post: no arc check there, a corner on them is the ball's, s = -1) and d2bcheck.py / d2kick.py (plate corners, the
// face line, plate angle). Reused from the Part C quarry (wt-bench-2/src/physics/bandpath.h): segSlopes / thSlopes (seg0's hand slopes),
// the telescoped length sum (energyFast), Acc and the phi reduction through G(phi).
// Path (step 2b): the shortest path over the paper's elements, no history. Nodes: the elements span_length builds (starts n0 / p0, ends
// n1 / p1, two copies of each solid in the span's x range, the plate corner circles, the balls in range, the corners); each has its fixed
// side, so one tangent (the paper's tang) joins two of them. State (previous, current); a move to the next element costs the arc on the
// current one plus the outgoing tangent, allowed only where the paper's pathL accepts that piece (tang, seg_ok, tr <= pi, arc_ok).
// Dijkstra from the start states to the end states; fixed arrays.
#pragma once
#include <cmath>
#include <cstring>

namespace bandpd {

constexpr int MAXBALL = 8, MAXSOL = 6, MAXNX = 3 * MAXBALL + 1, MAXSEQ = 24, MAXN = 32, MAXST = MAXN * MAXN + 3;   // MAXBALL: balls a span holds, at most 8 a band (BandDesign B6)
constexpr double PI = 3.14159265358979323846, TW = 2 * PI;
// band_corner_margin (Span::cm; to-do 3.11, brief runs/2026-12-08-tt4/brief_bandfix.md). tang() takes a point within e of a circle as ON it (a zero run whose heading is
// the point's radial angle). A point d along the tangent from the circle's top is only d^2 / (2 r) off it, so the test admits points up to sqrt(2 r e) along, with a
// heading error up to sqrt(2 e / r); every angle test that can receive such a heading must allow that much, or the path is lost (banddiag.md: 73 nm past a plate
// corner's top, heading -1.72e-5 rad against a 1e-9 rad outline limit: no path). With cm:
//  e, the on-circle tolerance: the rounding of the points that lie on a circle by construction (the corners XC; a notch never meets its own post in tang(): the
//    starts and ends are not targets of the search). With C a bound on every span-frame coordinate plus radius in reach (Path::setup) and EPS the unit roundoff,
//    a crossing of host a (radius ra) and ball circle b (rb), counted operation by operation in xpt() and the test itself (each a rounding of at most EPS times its
//    value): off its host by at most 3 EPS C (the coordinate sums) + 20 EPS (ra + rb) (the unit vector, the products, h^2 = ra^2 - u^2 and its clamp at a
//    tangency) <= 23 EPS C; off its ball by at most 3 EPS C + 19 EPS (ra^2 / rb + ra + rb) (u's numerator is off by ~EPS (D^2 + ra^2 + rb^2), and a shift of u
//    moves P's distance from b by D / rb times it) <= 22 EPS C + 19 EPS ra^2 / rb. The face crossing: within 2 EPS C + 7 EPS rb of its ball. So e = 23 EPS C on any
//    circle but a ball's, and e + 19 EPS Ra^2 / Rs on ball j's circle (Ra the span's largest host radius). Not covered: two near-equal circles crossing at an
//    internal tangency (D << r), where the crossing itself is undefined.
//  every heading compared on circle c carries at most sqrt(2 e / r) (a snapped run, or a real tangent just outside the window: its asin is off by at most
//    2 EPS sqrt(r / (2 e)), which is sqrt(2 e / r) times 2 EPS r / (2 e) <= 1/23 of it, as e >= 23 EPS r); a crossing's own heading at most e / r (its position
//    is off by at most e); the fixed outline angles 0 and pi nothing; plus ANG, the rounding of the heading arithmetic. Each margin is the sum over the two
//    angles it compares (arcOk, inArc, turn: Path::mArc, mIn, mTurn).
// cm false: today's values, bit for bit (ONC0 1e-12 m, MARG0 1e-9 rad; neither derived)
constexpr double EPS = 1.1102230246251565e-16;   // 2^-53, the unit roundoff of a double
constexpr double ANG = 10 * 8.881784197001252e-16;   // 10 roundings of 1 ulp (2^-50) of a value under 8: the at most 3 operations on each of the two headings compared (atan2, asin or the -pi/2, the sum) and the 4 of the comparison (difference, wrap, the margin's sum, the tn re-wrap)
constexpr double ONC0 = 1e-12, MARG0 = 1e-9;     // band_corner_margin 0 (today): the on-circle distance, m, and every angle margin, rad

// ---------------------------------------------------------------- inputs
struct Plate { double E[2], re, oN, pa, ph, rest, rcm; };   // corner stations x, corner radius (edge + rc), linkage G(phi) (d2kick Gof, mm / rad)
struct Span {
   double notch[2][2];          // the span's ends: fixed points on its end posts' circles (D2: the band on a post is part of the post)
   double post[2][3];           // end post circles: cx, cy, r (post + rc)
   int nsol; double sol[MAXSOL][3];   // other solid circles: stop posts (r = post + rc), other posts
   bool plate; Plate P;
   double Rc, H0;               // R + rc; the band's centre-line height
   bool cm = true;              // [Rubbers] band_corner_margin (default 1 while tested): the on-circle tolerance and the angle margins derived from rounding (EPS above); false: today's 1e-12 m and 1e-9 rad
};
struct Ball { double x, y, z; int side; };   // side +1: ball on the band's left (+y for a span run in +x), the band passes below its circle

// ---------------------------------------------------------------- path elements
enum Kind : signed char { NOTCH0, NOTCH1, POST0, POST1, SOLID, PCOR, BALL, XC, FACE };
struct El { signed char k, i, hk, hi, j, w; };   // XC: host kind hk (POST0/POST1/SOLID/PCOR/FACE), host index hi, ball j, crossing w (0/1); SOLID: w = copy
inline bool same(const El& a, const El& b) { return a.k == b.k && a.i == b.i && a.hk == b.hk && a.hi == b.hi && a.j == b.j && a.w == b.w; }

// one element's centre and signed radius with slopes in up to 4 locals (a ball's x, y, z and phi)
struct Geo {
   double cx, cy, r, s;         // r >= 0, s = +1 solid side (band above / travelling clockwise), -1 ball side
   int n; int ix[4];
   double gx[4], gy[4], gr[4], Hx[4][4], Hy[4][4], Hr[4][4];   // slopes of cx, cy, rs = s r
};
struct Result {
   bool ok; double L; int nx;
   double g[MAXNX], H[MAXNX][MAXNX];
   int nseq; El seq[MAXSEQ]; int iters;   // iters: search states settled
   int nnode;                   // elements in the graph
   int fail;                    // 0 ok; 1 no path; 2 element list or sequence full
};

// ---------------------------------------------------------------- slopes of the run's length term (quarry segSlopes / thSlopes)
inline void segSlopes(double x, double y, double dr, double& l, double& psi, double lp[2], double lpp[2][2], double pp[2], double ppp[2][2])
{
   const double d2 = x * x + y * y, l2 = d2 - dr * dr, d = std::sqrt(d2); l = std::sqrt(l2); psi = std::atan2(y, x) + std::acos(dr / d);
   const double p[2] = { x, y }, h = d2 * l, hh = (2 * l + d2 / l) / (h * h), d4 = d2 * d2;
   const double thp[2] = { -y / d2, x / d2 }, thpp[2][2] = { { 2 * x * y / d4, (y * y - x * x) / d4 }, { (y * y - x * x) / d4, -2 * x * y / d4 } };
   for (int i = 0; i < 2; ++i) { lp[i] = p[i] / l; pp[i] = thp[i] + dr * p[i] / h;
      for (int j = 0; j < 2; ++j) { lpp[i][j] = (i == j ? 1.0 / l : 0.0) - p[i] * p[j] / (l2 * l); ppp[i][j] = thpp[i][j] + dr * ((i == j ? 1.0 / h : 0.0) - p[i] * p[j] * hh); } }
}
inline void thSlopes(double x, double y, double pp[2], double ppp[2][2])
{
   const double d2 = x * x + y * y, d4 = d2 * d2; pp[0] = -y / d2; pp[1] = x / d2;
   ppp[0][0] = 2 * x * y / d4; ppp[0][1] = ppp[1][0] = (y * y - x * x) / d4; ppp[1][1] = -2 * x * y / d4;
}
template<int NW> struct Acc {
   double g[NW], H[NW][NW];
   void add(int n, const int* ix, const double* lg, const double* lH) {
      for (int a = 0; a < n; ++a) { if (ix[a] < 0) continue; g[ix[a]] += lg[a];
         if (lH) for (int b = 0; b < n; ++b) if (ix[b] >= 0) H[ix[a]][ix[b]] += lH[a * n + b]; }   // lH null: the gradient only
   }
};

// ---------------------------------------------------------------- the evaluator
class Path {
public:
   const Span* S; const Ball* B; int nb; double phi; int nx;
   double G, G1, G2;            // G(phi) and its first two slopes (quarry Gj by hand)
   double Rs[MAXBALL]; bool has[MAXBALL];
   double eC, eB[MAXBALL];      // the on-circle tolerance (setup): on any circle but a ball's; on ball j's circle

   void setup(const Span& s, const Ball* b, int n, double ph) {
      S = &s; B = b; nb = n; phi = ph; nx = 3 * n + 1;
      if (s.plate) {
         const Plate& P = s.P; const double t = ph + P.rest, sc = 1 / std::cos(t), tn = std::sin(t) * sc;
         G = -(P.oN + P.pa * sc + P.ph * tn + P.rcm * sc) * 1e-3;   // d2kick Gof, same term order
         const double A = P.pa + P.rcm;
         G1 = -(A * sc * tn + P.ph * sc * sc) * 1e-3; G2 = -(A * sc * (tn * tn + sc * sc) + 2 * P.ph * sc * sc * tn) * 1e-3;
      }
      for (int j = 0; j < n; ++j) { const double dz = b[j].z - s.H0, q = s.Rc * s.Rc - dz * dz; has[j] = q > 0; Rs[j] = has[j] ? std::sqrt(q) : 0.0; }
      // the on-circle tolerance (EPS above): C bounds every coordinate plus radius of a host in the span's frame, plus R + rc (a ball crossing a host lies within
      // its reach); no ball enters eC, so the ball-free kept path (makeFree) and its ball test (ballsClear) see the same margins as keptPath with the balls
      if (!s.cm) { eC = ONC0; for (int j = 0; j < n; ++j) eB[j] = ONC0; return; }
      double C = 0.0, Ra = 0.0;
      auto host = [&](double cx, double cy, double r) { C = std::fmax(C, std::fmax(std::fabs(cx), std::fabs(cy)) + r); Ra = std::fmax(Ra, r); };
      for (int k = 0; k < 2; ++k) host(s.post[k][0], s.post[k][1], s.post[k][2]);
      for (int k = 0; k < s.nsol; ++k) host(s.sol[k][0], s.sol[k][1], s.sol[k][2]);
      if (s.plate) for (int q = 0; q < 2; ++q) host(s.P.E[q], -G - s.P.re, s.P.re);
      eC = 23 * EPS * (C + s.Rc);
      for (int j = 0; j < n; ++j) eB[j] = has[j] ? eC + 19 * EPS * Ra * Ra / Rs[j] : eC;
   }
   // ---- values
   void circ(const El& e, double& cx, double& cy, double& r, double& s) const {
      switch (e.k) {
      case NOTCH0: case NOTCH1: cx = S->notch[e.k - NOTCH0][0]; cy = S->notch[e.k - NOTCH0][1]; r = 0; s = 1; return;
      case POST0: case POST1: cx = S->post[e.k - POST0][0]; cy = S->post[e.k - POST0][1]; r = S->post[e.k - POST0][2]; s = 1; return;
      case SOLID: cx = S->sol[e.i][0]; cy = S->sol[e.i][1]; r = S->sol[e.i][2]; s = 1; return;
      case PCOR: cx = S->P.E[e.i]; cy = -G - S->P.re; r = S->P.re; s = 1; return;
      case BALL: cx = B[e.j].x; cy = B[e.j].y; r = Rs[e.j]; s = -B[e.j].side; return;
      case XC: { double P[2]; xpt(e, P); cx = P[0]; cy = P[1]; r = 0; s = (e.hk == POST0 || e.hk == POST1) ? -B[e.j].side : 1; return; }
      default: cx = cy = r = 0; s = 1; return;
      }
   }
   void hostc(int hk, int hi, double& cx, double& cy, double& r) const {
      double s; El h{ (signed char)hk, (signed char)hi, 0, 0, 0, 0 }; circ(h, cx, cy, r, s);
   }
   // the paper's cross(): [(mx - h dy/D, my + h dx/D), (mx + h dy/D, my - h dx/D)], a = host, b = ball; the face: (bx -+ w, -G)
   bool xpt(const El& e, double P[2]) const {
      const double bx = B[e.j].x, by = B[e.j].y, rb = Rs[e.j];
      if (e.hk == FACE) { const double dyb = -G - by; if (!(std::fabs(dyb) < rb)) return false; const double w = std::sqrt(rb * rb - dyb * dyb);
         P[0] = e.w == 0 ? bx - w : bx + w; P[1] = -G; return true; }
      double ax, ay, ra; hostc(e.hk, e.hi, ax, ay, ra);
      const double dx = bx - ax, dy = by - ay, D = std::hypot(dx, dy);
      if (D >= ra + rb || D <= std::fabs(ra - rb)) return false;
      const double u = (D * D + ra * ra - rb * rb) / (2 * D), h = std::sqrt(std::fmax(ra * ra - u * u, 0.0));
      const double mx = ax + u * dx / D, my = ay + u * dy / D;
      if (e.w == 0) { P[0] = mx - h * dy / D; P[1] = my + h * dx / D; } else { P[0] = mx + h * dy / D; P[1] = my - h * dx / D; }
      return true;
   }
   // a corner exists (the paper's corners(): not strictly inside another solid or another ball; a face point only between the stations)
   bool xvalid(const El& e) const {
      if (!has[e.j]) return false;
      double P[2]; if (!xpt(e, P)) return false;
      if (e.hk == FACE && !(S->P.E[0] <= P[0] && P[0] <= S->P.E[1])) return false;
      if (insideSolid(P, e)) return false;
      for (int o = 0; o < nb; ++o) if (o != e.j && has[o] && std::hypot(P[0] - B[o].x, P[1] - B[o].y) < Rs[o] - 1e-9) return false;
      return true;
   }
   bool insideSolid(const double P[2], const El& e) const {   // the paper's inside_solid(P, 1e-9) over the solids (not the corner's host)
      for (int k = 0; k < 2; ++k) if (!(e.hk == POST0 + k) && std::hypot(P[0] - S->post[k][0], P[1] - S->post[k][1]) < S->post[k][2] - 1e-9) return true;
      for (int k = 0; k < S->nsol; ++k) if (!(e.hk == SOLID && e.hi == k) && std::hypot(P[0] - S->sol[k][0], P[1] - S->sol[k][1]) < S->sol[k][2] - 1e-9) return true;
      if (S->plate) {   // the stadium (segdist to the corners' centre segment < re)
         const double y0 = -G - S->P.re, x0 = S->P.E[0], x1 = S->P.E[1];
         const double ux = std::fmin(std::fmax(P[0], x0), x1);
         if (std::hypot(P[0] - ux, P[1] - y0) < S->P.re - 1e-9) return true;   // all hosts, as the paper (a corner circle's inner half)
      }
      return false;
   }
   static double head(double cx, double cy, double s, double px, double py) { return std::atan2(s * (py - cy), s * (px - cx)) - PI / 2; }
   static double segdist(double cx, double cy, const double p1[2], const double p2[2]) {
      const double vx = p2[0] - p1[0], vy = p2[1] - p1[1], ll = vx * vx + vy * vy;
      const double u = ll == 0 ? 0.0 : std::fmax(0.0, std::fmin(1.0, ((cx - p1[0]) * vx + (cy - p1[1]) * vy) / ll));
      return std::hypot(cx - p1[0] - u * vx, cy - p1[1] - u * vy);
   }
   // in_arc: heading th strictly inside the arc that starts at tin and turns trn, by more than m (Path::mIn; the paper's 1e-9 rad)
   static bool inArc(double s, double tin, double trn, double th, double m) {
      double d = std::fmod(s > 0 ? tin - th : th - tin, TW); if (d < 0) d += TW;
      return m < d && d < trn - m;
   }
   // the turn from tin to tout; a turn within m of a full one is none (Path::mTurn; m MARG0 in cordfixed's PathDist, a nearest-point projection: either branch gives
   // the same distance at the arc's ends, so the margin decides nothing there)
   static double turn(double s, double tin, double tout, double m = MARG0) {
      double t = std::fmod(s > 0 ? tin - tout : tout - tin, TW); if (t < 0) t += TW;
      if (t > TW - m) t = 0.0;
      return t;
   }

   // ---- the graph: nodes 0, 1 the starts (n0, p0), 2, 3 the ends (n1, p1), then the mids; tc = tin0 for a start, tout1 for an end
   struct Node { El e; double cx, cy, r, s, tc; };
   struct Run { double th, l, p1[2], p2[2]; bool zero; };
   // on-circle tolerance of node c's circle (tang's test); the heading error a snapped or near-window run carries on it, sqrt(2 e / r); the margins: an arc end
   // against a fixed outline angle (mArc), a crossing's heading against an arc end (mIn), and the turn's wrap at c between its two runs' headings (mTurn: on a
   // point, the headings come from its neighbours' circles; p / q null: a start or end heading, fixed)
   double eOn(const El& e) const { return e.k == BALL ? eB[e.j] : eC; }
   double sq(const Node& c) const { return c.r > 0 ? std::sqrt(2 * eOn(c.e) / c.r) : 0.0; }
   double mArc(const Node& c) const { return S->cm ? sq(c) + ANG : MARG0; }
   double mIn(const Node& c) const { return S->cm ? sq(c) + eOn(c.e) / c.r + ANG : MARG0; }
   double mTurn(const Node& c, const Node* p, const Node* q) const {
      if (!S->cm) return MARG0;
      if (c.r > 0) return 2 * sq(c) + ANG;
      return (p ? sq(*p) : 0.0) + (q ? sq(*q) : 0.0) + ANG;
   }
   int N; Node nd[MAXN]; double TOL;
   signed char tst[MAXN][MAXN]; Run tg[MAXN][MAXN];   // tangent cache: 0 not yet, 1 a valid piece (tang and seg_ok), 2 none
   double dist[MAXST]; int par[MAXST], hp[MAXST], hpos[MAXST], hn;
   int seqn; El seq[MAXSEQ]; Run run[MAXSEQ]; double tr[MAXSEQ]; double Lv;

   bool addNode(const El& e, double tc) {
      if (N >= MAXN) return false;
      Node& n = nd[N++]; n.e = e; circ(e, n.cx, n.cy, n.r, n.s); n.tc = tc; return true;
   }
   // the paper's span_length elements (d2ccheck; the plate's corner circles once each, as d2bcheck's Lspan)
   bool build() {
      N = 0; TOL = 1e-9 * S->Rc;
      const double* P0 = S->notch[0]; const double* P1 = S->notch[1];
      addNode(El{ NOTCH0, 0, 0, 0, 0, 0 }, 0.0);
      addNode(El{ POST0, 0, 0, 0, 0, 0 }, head(S->post[0][0], S->post[0][1], 1, P0[0], P0[1]));
      addNode(El{ NOTCH1, 0, 0, 0, 0, 0 }, 0.0);
      addNode(El{ POST1, 0, 0, 0, 0, 0 }, head(S->post[1][0], S->post[1][1], 1, P1[0], P1[1]));
      const double x0 = std::fmin(P0[0], P1[0]), x1 = std::fmax(P0[0], P1[0]);
      for (int k = 0; k < S->nsol; ++k) {
         const double cx = S->sol[k][0], r = S->sol[k][2];
         if (x0 - r < cx && cx < x1 + r) for (int w = 0; w < 2; ++w) if (!addNode(El{ SOLID, (signed char)k, 0, 0, 0, (signed char)w }, 0.0)) return false;
      }
      if (S->plate) for (int q = 0; q < 2; ++q) if (!addNode(El{ PCOR, (signed char)q, 0, 0, 0, 0 }, 0.0)) return false;
      for (int j = 0; j < nb; ++j) if (has[j] && x0 - Rs[j] < B[j].x && B[j].x < x1 + Rs[j]) if (!addNode(El{ BALL, 0, 0, 0, (signed char)j, 0 }, 0.0)) return false;
      for (int j = 0; j < nb; ++j) {
         if (!has[j]) continue;
         El hs[3 + MAXSOL + 3]; int nh = 0;
         hs[nh++] = El{ POST0, 0, 0, 0, 0, 0 }; hs[nh++] = El{ POST1, 0, 0, 0, 0, 0 };
         for (int k = 0; k < S->nsol; ++k) hs[nh++] = El{ SOLID, (signed char)k, 0, 0, 0, 0 };
         if (S->plate) { hs[nh++] = El{ PCOR, 0, 0, 0, 0, 0 }; hs[nh++] = El{ PCOR, 1, 0, 0, 0, 0 }; hs[nh++] = El{ FACE, 0, 0, 0, 0, 0 }; }
         for (int h = 0; h < nh; ++h) for (int w = 0; w < 2; ++w) {
            const El c{ XC, 0, hs[h].k, hs[h].i, (signed char)j, (signed char)w };
            if (xvalid(c) && !addNode(c, 0.0)) return false;
         }
      }
      return true;
   }
   static void ptat(const Node& c, double th, double P[2]) { P[0] = c.cx - c.s * c.r * std::sin(th); P[1] = c.cy + c.s * c.r * std::cos(th); }
   // the paper's tang(a, b); a point within the circle's on-circle tolerance (eOn) is on it: a zero run
   bool tang(const Node& a, const Node& b, Run& t) const {
      if (b.r == 0.0 && a.r > 0.0 && std::fabs(std::hypot(b.cx - a.cx, b.cy - a.cy) - a.r) < eOn(a.e)) {
         t.th = head(a.cx, a.cy, a.s, b.cx, b.cy); t.l = 0.0; t.zero = true; return true; }
      if (a.r == 0.0 && b.r > 0.0 && std::fabs(std::hypot(b.cx - a.cx, b.cy - a.cy) - b.r) < eOn(b.e)) {
         t.th = head(b.cx, b.cy, b.s, a.cx, a.cy); t.l = 0.0; t.zero = true; return true; }
      const double dx = b.cx - a.cx, dy = b.cy - a.cy, D = std::hypot(dx, dy), k = b.s * b.r - a.s * a.r;
      if (D == 0.0 || std::fabs(k) > D * (1 + 1e-9)) return false;
      t.th = std::atan2(dy, dx) + std::asin(std::fmax(-1.0, std::fmin(1.0, k / D))); t.l = std::sqrt(std::fmax(D * D - k * k, 0.0)); t.zero = false;
      ptat(a, t.th, t.p1); ptat(b, t.th, t.p2);
      return true;
   }
   // the paper's segseg: least distance between two segments
   static double segseg(const double p1[2], const double p2[2], const double q1[2], const double q2[2]) {
      auto crs = [](const double o[2], const double a[2], const double b[2]) { return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]); };
      const double d1 = crs(q1, q2, p1), d2 = crs(q1, q2, p2), d3 = crs(p1, p2, q1), d4 = crs(p1, p2, q2);
      if (d1 * d2 < 0 && d3 * d4 < 0) return 0.0;
      return std::fmin(std::fmin(segdist(p1[0], p1[1], q1, q2), segdist(p2[0], p2[1], q1, q2)), std::fmin(segdist(q1[0], q1[1], p1, p2), segdist(q2[0], q2[1], p1, p2)));
   }
   // the paper's seg_ok: a straight run may not enter a ball's circle or a solid (posts, stop posts; the plate: its corner circles and stadium)
   bool segOk(const double p1[2], const double p2[2]) const {
      double nx_, ny_; normal(nx_, ny_);
      if (!segOkBalls(p1, p2, nx_, ny_)) return false;
      for (int k = 0; k < 2; ++k) if (segdist(S->post[k][0], S->post[k][1], p1, p2) < S->post[k][2] - TOL) return false;
      for (int k = 0; k < S->nsol; ++k) if (segdist(S->sol[k][0], S->sol[k][1], p1, p2) < S->sol[k][2] - TOL) return false;
      if (S->plate) {
         const double cy = -G - S->P.re;
         for (int q = 0; q < 2; ++q) if (segdist(S->P.E[q], cy, p1, p2) < S->P.re - TOL) return false;
         const double q1[2] = { S->P.E[0], cy }, q2[2] = { S->P.E[1], cy };
         if (segseg(p1, p2, q1, q2) < S->P.re - TOL) return false;
      }
      // the kept sides (BandDesign D4 REVISED 2026-12-05): each ball circle and solid (other posts, stop posts, plate corners; not the span's
      // own end posts) carries a barrier ray from its back point c - s r n along -s n (n the span's left normal); a run crossing one is no path
      for (int k = 0; k < S->nsol; ++k) if (rayHit(p1, p2, S->sol[k][0] - S->sol[k][2] * nx_, S->sol[k][1] - S->sol[k][2] * ny_, -nx_, -ny_)) return false;
      if (S->plate) { const double cy = -G - S->P.re;
         for (int q = 0; q < 2; ++q) if (rayHit(p1, p2, S->P.E[q] - S->P.re * nx_, cy - S->P.re * ny_, -nx_, -ny_)) return false; }
      return true;
   }
   // the span's left normal n (the kept sides' barrier rays run along -s n)
   void normal(double& nx_, double& ny_) const {
      nx_ = -(S->notch[1][1] - S->notch[0][1]); ny_ = S->notch[1][0] - S->notch[0][0]; const double nl = std::hypot(nx_, ny_); nx_ /= nl; ny_ /= nl;
   }
   // segOk's ball terms alone: the run may not enter a ball's circle nor cross its barrier ray (the ball-free span's test, D7 REVISED band-eval)
   bool segOkBalls(const double p1[2], const double p2[2], const double nx_, const double ny_) const {
      for (int j = 0; j < nb; ++j) if (has[j] && segdist(B[j].x, B[j].y, p1, p2) < Rs[j] - TOL) return false;
      for (int j = 0; j < nb; ++j) if (has[j]) { const double s = -B[j].side; if (rayHit(p1, p2, B[j].x - s * Rs[j] * nx_, B[j].y - s * Rs[j] * ny_, -s * nx_, -s * ny_)) return false; }
      return true;
   }
   // a run p1 p2 crosses the ray from (bx, by) along (dx, dy): exact orientation tests, strict (touching the ray's start or line is not a crossing)
   static bool rayHit(const double p1[2], const double p2[2], double bx, double by, double dx, double dy) {
      const double o1 = dx * (p1[1] - by) - dy * (p1[0] - bx), o2 = dx * (p2[1] - by) - dy * (p2[0] - bx);
      if (!((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0))) return false;
      const double ex = p2[0] - p1[0], ey = p2[1] - p1[1], o3 = ex * (by - p1[1]) - ey * (bx - p1[0]), o4 = ex * dy - ey * dx;
      return (o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0);
   }
   // the paper's arc_ok: the arc may not enter another ball's circle (crossing inside the arc, or its midpoint inside); a plate corner's
   // arc stays on its outline half
   bool arcOk(const Node& c, double tin, double trn) const {
      if (!arcOkBalls(c, tin, trn)) return false;
      if (c.e.k == PCOR) {
         const double tn = std::atan2(std::sin(tin), std::cos(tin)), m = mArc(c);
         if (c.e.i == 0 && !(tn <= PI + m && tn - trn >= -m)) return false;
         if (c.e.i == 1 && !(tn <= m && tn - trn >= -PI - m)) return false;
      }
      return true;
   }
   // arcOk's ball terms alone (the ball-free span's test, D7 REVISED band-eval)
   bool arcOkBalls(const Node& c, double tin, double trn) const {
      const double mi = mIn(c);
      for (int j = 0; j < nb; ++j) {
         if (!has[j] || (c.e.k == BALL && c.e.j == j)) continue;
         const double bx = B[j].x, by = B[j].y, rb = Rs[j];
         const double dx = bx - c.cx, dy = by - c.cy, D = std::hypot(dx, dy);
         if (!(D >= c.r + rb || D <= std::fabs(c.r - rb))) {
            const double u = (D * D + c.r * c.r - rb * rb) / (2 * D), h = std::sqrt(std::fmax(c.r * c.r - u * u, 0.0));
            const double mx = c.cx + u * dx / D, my = c.cy + u * dy / D;
            const double X[2][2] = { { mx - h * dy / D, my + h * dx / D }, { mx + h * dy / D, my - h * dx / D } };
            for (int w = 0; w < 2; ++w) if (inArc(c.s, tin, trn, head(c.cx, c.cy, c.s, X[w][0], X[w][1]), mi)) return false;
         }
         double M[2]; ptat(c, tin + (c.s > 0 ? -1 : 1) * trn / 2, M);
         if (std::hypot(M[0] - bx, M[1] - by) < rb - TOL) return false;
      }
      return true;
   }
   // the arc on node c from tin to tout as pathL takes it: false where the paper rejects it; its turn and length. mt: the turn's margin (mTurn)
   bool arc(int c, double tin, double tout, double mt, double& trn, double& len) const {
      const Node& n = nd[c]; const bool end = c < 4; trn = 0.0; len = 0.0;
      if (n.r == 0.0 && end) return true;
      const double t = turn(n.s, tin, tout, mt);
      if (t > PI) return false;
      trn = t; len = n.r * t;
      if (n.r > 0 && t > 0 && !end && !arcOk(n, tin, t)) return false;
      return true;
   }
   const Run* piece(int a, int b) {
      signed char& st = tst[a][b];
      if (st == 0) {
         Run& t = tg[a][b];
         st = tang(nd[a], nd[b], t) && (t.zero || segOk(t.p1, t.p2)) ? 1 : 2;
      }
      return st == 1 ? &tg[a][b] : nullptr;
   }
   // ---- Dijkstra over states (previous, current): index p N + c; a start state N N + c (c = 0, 1); the sink N N + 2
   void hup(int i) {
      const int s = hp[i];
      while (i > 0) { const int q = (i - 1) / 2; if (dist[hp[q]] <= dist[s]) break; hp[i] = hp[q]; hpos[hp[i]] = i; i = q; }
      hp[i] = s; hpos[s] = i;
   }
   void hdown(int i) {
      const int s = hp[i];
      for (;;) { int c = 2 * i + 1; if (c >= hn) break; if (c + 1 < hn && dist[hp[c + 1]] < dist[hp[c]]) ++c;
         if (dist[s] <= dist[hp[c]]) break; hp[i] = hp[c]; hpos[hp[i]] = i; i = c; }
      hp[i] = s; hpos[s] = i;
   }
   void relax(int st, double d, int from) {
      if (hpos[st] == -2 || !(d < dist[st])) return;
      dist[st] = d; par[st] = from;
      if (hpos[st] < 0) { hp[hn] = st; hpos[st] = hn; hup(hn++); } else hup(hpos[st]);
   }
   int search(int& settled) {
      settled = 0; seqn = 0;
      if (!build()) return 2;
      const int NN = N * N, SINK = NN + 2, NS = NN + 3;
      for (int i = 0; i < NS; ++i) { dist[i] = HUGE_VAL; par[i] = -1; hpos[i] = -1; }
      for (int a = 0; a < N; ++a) std::memset(tst[a], 0, N);
      hn = 0; relax(NN + 0, 0.0, -1); relax(NN + 1, 0.0, -1);
      while (hn > 0) {
         const int s = hp[0]; --hn; if (hn > 0) { hp[0] = hp[hn]; hpos[hp[0]] = 0; hdown(0); } hpos[s] = -2; ++settled;
         if (s == SINK) break;
         int c; double tin;
         if (s >= NN) { c = s - NN; tin = nd[c].tc; } else { c = s % N; tin = tg[s / N][c].th; }
         double trn, len; const Node* pv = s >= NN ? nullptr : &nd[s / N];
         if (c == 2 || c == 3) { if (arc(c, tin, nd[c].tc, mTurn(nd[c], pv, nullptr), trn, len)) relax(SINK, dist[s] + len, s); continue; }
         for (int n = 2; n < N; ++n) {
            if (n == c) continue;
            const Run* t = piece(c, n); if (!t) continue;
            if (!arc(c, tin, t->th, mTurn(nd[c], pv, &nd[n]), trn, len)) continue;
            relax(c * N + n, dist[s] + len + t->l, s);
         }
      }
      if (!(dist[SINK] < HUGE_VAL)) return 1;
      // the path: walk the states back from the sink
      int ns[MAXSEQ], m = 0;
      for (int s = par[SINK]; s >= 0; s = par[s]) { if (m >= MAXSEQ) return 2; ns[m++] = s >= NN ? s - NN : s % N; }
      seqn = m; for (int i = 0; i < m; ++i) seq[i] = nd[ns[m - 1 - i]].e;
      for (int k = 0; k + 1 < m; ++k) run[k] = tg[ns[m - 1 - k]][ns[m - 2 - k]];
      // L in the paper's pathL order: the arcs, then the runs
      Lv = 0.0;
      for (int i = 0; i < m; ++i) {
         const int c = ns[m - 1 - i]; const double tin = i == 0 ? nd[c].tc : run[i - 1].th, tout = i == m - 1 ? nd[c].tc : run[i].th; double len;
         arc(c, tin, tout, mTurn(nd[c], i == 0 ? nullptr : &nd[ns[m - i]], i == m - 1 ? nullptr : &nd[ns[m - 2 - i]]), tr[i], len); Lv += nd[c].r * tr[i];
      }
      for (int k = 0; k + 1 < m; ++k) Lv += run[k].l;
      return 0;
   }

   // ---- slopes: each element's cx, cy, rs in its locals (ball x, y, z; phi = index nx - 1)
   void geo(const El& e, Geo& g, const bool wantH = true) const {   // wantH false: the second slopes (Ptt, Hx, Hy) not built; the first slopes the same arithmetic
      std::memset(&g, 0, sizeof g); circ(e, g.cx, g.cy, g.r, g.s);
      const int ph = nx - 1;
      if (e.k == PCOR) { g.n = 1; g.ix[0] = ph; g.gy[0] = -G1; g.Hy[0][0] = -G2; return; }
      if (e.k == BALL) {
         const int b = 3 * e.j; g.n = 3; g.ix[0] = b; g.ix[1] = b + 1; g.ix[2] = b + 2;
         const double dz = B[e.j].z - S->H0, R = Rs[e.j];
         g.gx[0] = 1; g.gy[1] = 1; g.gr[2] = g.s * (-dz / R); g.Hr[2][2] = g.s * (-S->Rc * S->Rc / (R * R * R)); return;
      }
      if (e.k != XC) { g.n = 0; return; }
      // a corner: P solves F1 (host) = 0, F2 = |P - b|^2 + dz^2 - Rc^2 = 0; locals t = (bx, by, dz, sy), sy = the host's y (phi through G)
      const double Px = g.cx, Py = g.cy, bx = B[e.j].x, by = B[e.j].y, dz = B[e.j].z - S->H0;
      const bool face = e.hk == FACE, mov = face || e.hk == PCOR;
      double hx = 0, hy = 0, hr = 0; if (!face) hostc(e.hk, e.hi, hx, hy, hr); else hy = -G;
      // F_P (rows F1, F2), F_t (2 x 4), F_PP (per row: 2x2), F_Pt (per row: 2x4), F_tt (per row: 4x4)
      double J[2][2], Ft[2][4] = {}, FPP[2][2][2] = {}, FPt[2][2][4] = {}, Ftt[2][4][4] = {};
      if (face) { J[0][0] = 0; J[0][1] = 1; Ft[0][3] = -1; }
      else { J[0][0] = 2 * (Px - hx); J[0][1] = 2 * (Py - hy); Ft[0][3] = -2 * (Py - hy); FPP[0][0][0] = FPP[0][1][1] = 2; FPt[0][1][3] = -2; Ftt[0][3][3] = 2; }
      J[1][0] = 2 * (Px - bx); J[1][1] = 2 * (Py - by); Ft[1][0] = -2 * (Px - bx); Ft[1][1] = -2 * (Py - by); Ft[1][2] = 2 * dz;
      FPP[1][0][0] = FPP[1][1][1] = 2; FPt[1][0][0] = -2; FPt[1][1][1] = -2; Ftt[1][0][0] = Ftt[1][1][1] = Ftt[1][2][2] = 2;
      const double det = J[0][0] * J[1][1] - J[0][1] * J[1][0], Ji[2][2] = { { J[1][1] / det, -J[0][1] / det }, { -J[1][0] / det, J[0][0] / det } };
      double Pt[2][4], Ptt[2][4][4];
      for (int a = 0; a < 4; ++a) for (int i = 0; i < 2; ++i) Pt[i][a] = -(Ji[i][0] * Ft[0][a] + Ji[i][1] * Ft[1][a]);
      if (wantH) for (int a = 0; a < 4; ++a) for (int c = 0; c < 4; ++c) {
         double rhs[2];
         for (int r = 0; r < 2; ++r) {
            double q = Ftt[r][a][c];
            for (int i = 0; i < 2; ++i) { q += FPt[r][i][a] * Pt[i][c] + FPt[r][i][c] * Pt[i][a]; for (int m = 0; m < 2; ++m) q += FPP[r][i][m] * Pt[i][a] * Pt[m][c]; }
            rhs[r] = q;
         }
         for (int i = 0; i < 2; ++i) Ptt[i][a][c] = -(Ji[i][0] * rhs[0] + Ji[i][1] * rhs[1]);
      }
      // locals out: bx, by, z (dz' = 1), phi (sy' = -G1 for both the corner circle's centre and the face line)
      const int b = 3 * e.j; g.n = mov ? 4 : 3; g.ix[0] = b; g.ix[1] = b + 1; g.ix[2] = b + 2; g.ix[3] = ph;
      const double s1 = -G1, s2 = -G2;
      for (int a = 0; a < g.n; ++a) {
         const double ca = a == 3 ? s1 : 1.0; g.gx[a] = Pt[0][a] * ca; g.gy[a] = Pt[1][a] * ca;
         if (wantH) for (int c = 0; c < g.n; ++c) { const double cc = c == 3 ? s1 : 1.0;
            g.Hx[a][c] = Ptt[0][a][c] * ca * cc; g.Hy[a][c] = Ptt[1][a][c] * ca * cc; }
      }
      if (mov && wantH) { g.Hx[3][3] += Pt[0][3] * s2; g.Hy[3][3] += Pt[1][3] * s2; }
   }
   // L's slopes: the telescoped sum of (l - psi dr) over the runs (energyFast); a zero-length run onto a corner: -psi dr, psi = th + (0 | pi)
   // wantH false: the gradient only (A.H not written), by the same arithmetic as with the Hessian (BandDesign D7 REVISED point 4)
   template<int NW> void slopes(Acc<NW>& A, const bool wantH = true) const {
      if (wantH) std::memset(&A, 0, sizeof A); else std::memset(A.g, 0, sizeof A.g);
      Geo ge[MAXSEQ]; for (int i = 0; i < seqn; ++i) geo(seq[i], ge[i], wantH);
      for (int k = 0; k + 1 < seqn; ++k) {
         const Geo& a = ge[k]; const Geo& b = ge[k + 1];
         const double px = b.cx - a.cx, py = b.cy - a.cy, dr = a.s * a.r - b.s * b.r;
         double f3[3], F3[3][3];   // slopes in (px, py, dr)
         if (run[k].zero) {
            double pp[2], ppp[2][2]; thSlopes(px, py, pp, ppp); const double psi = std::atan2(py, px) + (dr > 0 ? 0.0 : PI);
            for (int i = 0; i < 2; ++i) { f3[i] = -dr * pp[i]; F3[i][2] = F3[2][i] = -pp[i]; for (int j = 0; j < 2; ++j) F3[i][j] = -dr * ppp[i][j]; }
            f3[2] = -psi; F3[2][2] = 0;
         } else {
            double l, psi, lp[2], lpp[2][2], pp[2], ppp[2][2]; segSlopes(px, py, dr, l, psi, lp, lpp, pp, ppp);
            for (int i = 0; i < 2; ++i) { f3[i] = lp[i] - dr * pp[i]; F3[i][2] = F3[2][i] = -pp[i]; for (int j = 0; j < 2; ++j) F3[i][j] = lpp[i][j] - dr * ppp[i][j]; }
            f3[2] = -psi; F3[2][2] = 1 / l;
         }
         // chain: u = (px, py, dr) over the union of the two elements' locals
         int ix[8], n = 0; double ug[3][8] = {}, uH[3][8][8];
         if (wantH) std::memset(uH, 0, sizeof uH);
         auto slot = [&](int gi) { for (int q = 0; q < n; ++q) if (ix[q] == gi) return q; ix[n] = gi; return n++; };
         int ma[4], mb[4]; for (int q = 0; q < a.n; ++q) ma[q] = slot(a.ix[q]); for (int q = 0; q < b.n; ++q) mb[q] = slot(b.ix[q]);
         for (int q = 0; q < b.n; ++q) { ug[0][mb[q]] += b.gx[q]; ug[1][mb[q]] += b.gy[q]; ug[2][mb[q]] -= b.gr[q];
            if (wantH) for (int t = 0; t < b.n; ++t) { uH[0][mb[q]][mb[t]] += b.Hx[q][t]; uH[1][mb[q]][mb[t]] += b.Hy[q][t]; uH[2][mb[q]][mb[t]] -= b.Hr[q][t]; } }
         for (int q = 0; q < a.n; ++q) { ug[0][ma[q]] -= a.gx[q]; ug[1][ma[q]] -= a.gy[q]; ug[2][ma[q]] += a.gr[q];
            if (wantH) for (int t = 0; t < a.n; ++t) { uH[0][ma[q]][ma[t]] -= a.Hx[q][t]; uH[1][ma[q]][ma[t]] -= a.Hy[q][t]; uH[2][ma[q]][ma[t]] += a.Hr[q][t]; } }
         double lg[8], lH[64];
         for (int p = 0; p < n; ++p) { lg[p] = 0; for (int u = 0; u < 3; ++u) lg[p] += f3[u] * ug[u][p]; }
         if (wantH) for (int p = 0; p < n; ++p)
            for (int q = 0; q < n; ++q) { double h = 0;
               for (int u = 0; u < 3; ++u) { h += f3[u] * uH[u][p][q]; for (int w = 0; w < 3; ++w) h += F3[u][w] * ug[u][p] * ug[w][q]; }
               lH[p * n + q] = h; }
         A.add(n, ix, lg, wantH ? lH : nullptr);
      }
   }
};

// one evaluation: the shortest valid path for the current positions (no history), L and its exact gradient and Hessian in
// (x, y, z per ball, phi)
// p: the caller's workspace (about 80 kB of fixed arrays, no state kept between calls)
inline void evaluate(Path& p, const Span& s, const Ball* b, int nb, double phi, Result& out)
{
   p.setup(s, b, nb, phi);
   out.nx = p.nx; out.fail = p.search(out.iters); out.ok = out.fail == 0; out.nseq = p.seqn; out.nnode = p.N;
   for (int i = 0; i < p.seqn; ++i) out.seq[i] = p.seq[i];
   if (!out.ok) return;
   out.L = p.Lv;
   Acc<MAXNX> A; p.slopes(A);
   for (int i = 0; i < p.nx; ++i) { out.g[i] = A.g[i]; for (int j = 0; j < p.nx; ++j) out.H[i][j] = A.H[i][j]; }
}

// ---------------------------------------------------------------- the kept path (BandDesign D7 REVISED 2026-12-06; paper check runs/2026-12-06-band-keep, results2.txt)
// Kept per span (band state, saved in the engine's snapshot): the circles the band wraps, in order; each element's wrap direction is its
// fixed side (circ()). A kept path is used while every piece of it passes EXACTLY the search's own tests, by the search's own functions:
// the node as build() admits it (a ball / solid in reach, a corner xvalid, a plate corner with a plate); every run piece() = tang && (zero
// || segOk, barriers included); every arc as arc() = turn <= pi (zero passes, end posts included), and arcOk on a mid node with r > 0 and
// turn > 0. With the sides fixed such a path is the shortest one (paper: 0 kept paths longer than the search's in 255526 points; only ties
// at equal L differ, by roundoff, or in the one-sided Hessian at exact tangency). Else the full search, whose path becomes the kept one.
struct Kept { int n = 0; El seq[MAXSEQ]; };
inline bool sameKept(const Kept& a, const Kept& b) {
   if (a.n != b.n) return false;
   for (int i = 0; i < a.n; ++i) if (!same(a.seq[i], b.seq[i])) return false;
   return true;
}
// the path from the kept circles alone into p.seq / p.run / p.tr / p.Lv (the search's own fields, so p.slopes() applies); false: no kept
// path, or a piece the search would not take (then p's path fields are not a path)
inline bool keptPath(Path& p, const Kept& k) {
   if (k.n < 2) return false;
   const int m = k.n; p.seqn = m; p.TOL = 1e-9 * p.S->Rc; Path::Node nd[MAXSEQ];   // TOL as build() sets it
   for (int i = 0; i < m; ++i) {
      const El& e = k.seq[i]; p.seq[i] = e;
      if ((e.k == BALL || e.k == XC) && (e.j >= p.nb || !p.has[e.j])) return false;   // the ball gone (or its slice circle)
      if (e.k == XC) { double P[2]; if (!p.xpt(e, P)) return false; }                  // the corner gone
      nd[i].e = e; p.circ(e, nd[i].cx, nd[i].cy, nd[i].r, nd[i].s); nd[i].tc = 0.0;
   }
   const double* P0 = p.S->notch[0]; const double* P1 = p.S->notch[1];
   if (k.seq[0].k == POST0) nd[0].tc = Path::head(p.S->post[0][0], p.S->post[0][1], 1, P0[0], P0[1]);
   if (k.seq[m - 1].k == POST1) nd[m - 1].tc = Path::head(p.S->post[1][0], p.S->post[1][1], 1, P1[0], P1[1]);
   // nodes: as build() admits them
   const double x0 = std::fmin(P0[0], P1[0]), x1 = std::fmax(P0[0], P1[0]);
   for (int i = 1; i + 1 < m; ++i) {
      const El& e = k.seq[i]; bool in = true;
      if (e.k == BALL) in = x0 - p.Rs[e.j] < p.B[e.j].x && p.B[e.j].x < x1 + p.Rs[e.j];
      else if (e.k == SOLID) in = x0 - p.S->sol[e.i][2] < p.S->sol[e.i][0] && p.S->sol[e.i][0] < x1 + p.S->sol[e.i][2];
      else if (e.k == XC) in = p.xvalid(e);
      else if (e.k == PCOR) in = p.S->plate;
      if (!in) return false;
   }
   // runs: piece()
   for (int i = 0; i + 1 < m; ++i) if (!p.tang(nd[i], nd[i + 1], p.run[i])) return false;
   for (int i = 0; i + 1 < m; ++i) if (!(p.run[i].zero || p.segOk(p.run[i].p1, p.run[i].p2))) return false;
   // arcs: arc(), and L in the search's pathL order (the arcs, then the runs)
   p.Lv = 0.0;
   for (int i = 0; i < m; ++i) {
      const bool end = i == 0 || i == m - 1; const double tin = i == 0 ? nd[i].tc : p.run[i - 1].th, tout = i == m - 1 ? nd[i].tc : p.run[i].th;
      p.tr[i] = 0.0;
      if (nd[i].r == 0.0 && end) continue;
      const double t = Path::turn(nd[i].s, tin, tout, p.mTurn(nd[i], i == 0 ? nullptr : &nd[i - 1], i == m - 1 ? nullptr : &nd[i + 1]));
      if (t > PI) return false;
      if (nd[i].r > 0 && t > 0 && !end && !p.arcOk(nd[i], tin, t)) return false;
      p.tr[i] = t; p.Lv += nd[i].r * t;
   }
   for (int i = 0; i + 1 < m; ++i) p.Lv += p.run[i].l;
   return true;
}
// one evaluation with the kept path k: the kept circles if they pass, else the full search, whose path becomes k (none found: k emptied).
// wantH false: out.H not written (the Hessian built only when the caller reads it)
inline void evaluateKept(Path& p, Kept& k, const Span& s, const Ball* b, int nb, double phi, const bool wantH, Result& out)
{
   p.setup(s, b, nb, phi); out.nx = p.nx; out.iters = 0; out.nnode = 0;
   if (keptPath(p, k)) out.fail = 0;
   else {
      out.fail = p.search(out.iters); out.nnode = p.N;
      if (out.fail == 0) { k.n = p.seqn; for (int i = 0; i < p.seqn; ++i) k.seq[i] = p.seq[i]; } else k.n = 0;
   }
   out.ok = out.fail == 0; out.nseq = p.seqn;
   for (int i = 0; i < p.seqn; ++i) out.seq[i] = p.seq[i];
   if (!out.ok) return;
   out.L = p.Lv;
   Acc<MAXNX> A; p.slopes(A, wantH);
   for (int i = 0; i < p.nx; ++i) out.g[i] = A.g[i];
   if (wantH) for (int i = 0; i < p.nx; ++i) for (int j = 0; j < p.nx; ++j) out.H[i][j] = A.H[i][j];
}

// ---------------------------------------------------------------- the ball-free span (BandDesign D7 REVISED; brief runs/2026-12-06-band-eval)
// A kept path with no ball circle on it (no BALL, no XC) gives, while every ball passes keptPath's ball tests on its pieces (segOkBalls on each
// run that is not zero, arcOkBalls on each mid arc with r > 0 and turn > 0, at the call's TOL), the same pieces, L and slopes as with no ball:
// circ() and tang() of posts, solids and plate corners read no ball, the nodes' admission none, and a ball's slopes are all zero (no element
// carries its locals). So L, dL/dphi and d2L/dphi2 are the ball-free kept path's, made once per (kept path, R + rc, phi on the plate span) and
// reused bitwise; the balls' slopes are zero. keptPath at the same Rc gives L and phi slopes by the same arithmetic in the same order.
struct Free {
   bool ok = false; double L = 0.0, g = 0.0, H = 0.0;
   int nr = 0, na = 0;
   double run[MAXSEQ][4];       // p1, p2 of each run that is not zero
   double arc[MAXSEQ][6];       // cx, cy, r, s, heading in, turn of each mid arc with r > 0 and turn > 0
};
inline bool keptFree(const Kept& k) {
   if (k.n < 2) return false;
   for (int i = 0; i < k.n; ++i) if (k.seq[i].k == BALL || k.seq[i].k == XC) return false;
   return true;
}
// the kept path with no ball (s.Rc the call's R + rc: TOL as the call's); f.ok false: no kept path even with no ball
inline void makeFree(Path& p, const Kept& k, const Span& s, double phi, Free& f) {
   p.setup(s, nullptr, 0, phi);
   f.ok = keptPath(p, k); f.nr = f.na = 0;
   if (!f.ok) return;
   f.L = p.Lv;
   Acc<MAXNX> A; p.slopes(A, true); f.g = A.g[0]; f.H = A.H[0][0];
   for (int i = 0; i + 1 < k.n; ++i) if (!p.run[i].zero) { double* q = f.run[f.nr++]; q[0] = p.run[i].p1[0]; q[1] = p.run[i].p1[1]; q[2] = p.run[i].p2[0]; q[3] = p.run[i].p2[1]; }
   for (int i = 1; i + 1 < k.n; ++i) {
      double cx, cy, r, sd; p.circ(k.seq[i], cx, cy, r, sd);
      if (r > 0 && p.tr[i] > 0) { double* q = f.arc[f.na++]; q[0] = cx; q[1] = cy; q[2] = r; q[3] = sd; q[4] = p.run[i - 1].th; q[5] = p.tr[i]; }
   }
}
// every ball clear of the ball-free kept path's pieces, by keptPath's own ball tests
inline bool ballsClear(Path& p, const Free& f, const Span& s, const Ball* b, int nb, double phi) {
   p.setup(s, b, nb, phi); p.TOL = 1e-9 * s.Rc;   // TOL as keptPath sets it
   if (nb == 0) return true;
   double nx_, ny_; p.normal(nx_, ny_);
   for (int i = 0; i < f.nr; ++i) if (!p.segOkBalls(f.run[i], f.run[i] + 2, nx_, ny_)) return false;
   for (int i = 0; i < f.na; ++i) {
      Path::Node c; c.e = El{ SOLID, 0, 0, 0, 0, 0 }; c.cx = f.arc[i][0]; c.cy = f.arc[i][1]; c.r = f.arc[i][2]; c.s = f.arc[i][3]; c.tc = 0.0;
      if (!p.arcOkBalls(c, f.arc[i][4], f.arc[i][5])) return false;
   }
   return true;
}

} // namespace bandpd
