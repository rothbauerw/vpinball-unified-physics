// license:GPLv3+
//
// Core build piece 2: surfaces at load (docs/unified-physics/EngineDesign.md 8.3 REVISED 2026-12-05, 8.9 (2); P6Design.md 1-2; runs/2026-12-05-core-p2/brief.md,
// brief_2e.md). Plain SI data, no VPX types: an adapter (ContactSurfaceHost::FinderBuild at load, contactsurfacehost.cpp) hands each static object's faces (as today
// holds them, welded) with the round holes cut in it (meshholes.h DrawnHole::round), or its tube's centreline; the revolved profiles are noted by their parts as they
// are built (NoteProfile). No shape is fitted to an arbitrary mesh (onecontact.md: fitted shapes laid over their faces pushed the ball 2x and more). Per object:
// (a) a round hole from its cutting part's declared size: its top rim one exact ring, its wall (walls cut) one exact cylinder to the wall depth; the wall faces are
// replaced (left out of everything below) and the flats' outline edges on the hole's polygon are read as the ring's circle (no region described twice);
// (b) connected coplanar faces merged into one flat surface (a least-squares plane through all its vertices + outline; every vertex on it within the fit band FitBand);
// flats beside a crease under 10 deg are pieces of a real mesh, kept with their edge adjacency (nbr); every other face stays a face; (c) a closed rubber centreline on
// one circle is an exact torus, its radius THROUGH its points (object data, EngineDesign 8.3). Load-time checks: open edges with another vertex inside them
// (T-junctions: an unwelded side face, runs/2026-12-05-p6/A_c11*) per object; every revolved profile's turn convex on the ball's side, the sweep's taper included
// (runs/2026-12-05-p6/B_c6*). Nothing in today's engine reads what is built here.

#pragma once

#include <cmath>
#include <vector>
#include <array>
#include <string>
#include <unordered_map>
#include <map>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdint>
#include "softcut.h"
#include "dentset.h"
#include <intrin.h>
#include <mutex>
#include <limits>
#include <atomic>
#include <functional>

#include "physics/rubbercontact.h"
#include "physics/contactlaw.h"

namespace CoreSurf
{
   using RubberContact::V3;
   using RubberContact::SurfaceTri;

   // [Contact] core_surfaces (a load-time setting, read at StartPlay in contactsettings.cpp): 0 = off, nothing is built and nothing noted; 1 (default) = at load every
   // static object's held surfaces and every mesh's features (regions, edges, corners, their box tree) are built and counted in the log (nothing in the engine reads them);
   // 2 = also the geometry and feature checks (diagnostics only): sample points over each object, today's face distance against the held surface's and the features'
   inline int g_on = 1;
   // [Contact] rim_cells (ContactSettings::rimCells, set by ToStep): a ring contact's friction by fixed rim cells (FeatCurvedAt, FeaturePressed, HeldSetReach's links); false: per span
   inline bool g_rimCells = true;
   // piece S2 counters (VPX_FINDER_CHECK=1 only, diagnostics): step-start entry builds per kind (0 fixed mesh, 1 slide mesh, 2 hinge side, 3 flipper surface) and those that
   // scanned the whole shape because no cycle list existed (a rubber's list is always built: none)
   inline long g_startBuilds[4] = {}, g_startWhole[4] = {};
   constexpr int kRimCells = 12;   // rim_cells: cells per circle (30 deg each by turning angle, fixed in the object: cell k = [k, k + 1) 2 pi / 12 from the circle's e1 toward e2)
   inline bool g_built = false;   // the load's build ran (profiles noted after it are ignored)
   // the engine reads each static mesh by its features (ContactSurfaceHost ProbeList, PushPieces, StepPieces), its curved features (the cuts' rims, the mesh shapes) among them
   // author shapes P1a (runs/2026-12-09-author-curves/brief_p1a.md): [Contact] mesh_curves as the table loaded: each static mesh's cylinders and cones built and logged (FindMeshShapes);
   // P1b (brief_p1b.md): the cylinders it can read take their faces' place (MarkMeshShapes)
   inline bool g_meshCurves = false;
   // diagnostics (TestingPlaybook): VPX_MESH_SHAPE_LOG=1: the load log's line per author shape, rejected group, end ring and join (read once)
   inline bool MeshShapeLog()
   {
      static const bool each = []() { const char *const e = getenv("VPX_MESH_SHAPE_LOG"); return e != nullptr && atoi(e) == 1; }();
      return each;
   }
   // a feature's piece id in the engine (patch pieces, grip memory, link windows, step-start seg): kFeatPiece + its feature id. Never a face or tube segment (below it), a shared edge or
   // joint (negative) or PatchPieceList::kNoPiece, so no id of another read of the same item takes it
   constexpr int kFeatPiece = 1 << 28;

   // the float32 storage band of a fit through several stored vertices of largest coordinate size M (m): each vertex off by sqrt(3) 2^-24 M (FlatHeight's dv,
   // rubbercontact.h), times 3 for a fit (runs/2026-12-04-core/chk3_surfaces.py)
   inline double FitBand(const double M) { return std::sqrt(3.0) * std::ldexp(M, -24) * 3.0; }
   inline double MaxAbs(const V3 &p) { return std::max({ std::abs(p.x), std::abs(p.y), std::abs(p.z) }); }
   inline void Basis(const V3 &n, V3 &e1, V3 &e2)
   {
      const V3 t = std::abs(n.x) < 0.9 ? V3(1.0, 0.0, 0.0) : V3(0.0, 1.0, 0.0);
      e1 = n.Cross(t);
      e1 = e1 / e1.Length();
      e2 = n.Cross(e1);
   }
   // a 3x3 linear solve by Cramer's rule (FitCircle, FitMeshShape); false: singular (|det| within 1e-14 of the matrix's largest entry cubed) or not finite
   inline bool Solve3(const double A[3][3], const double b[3], double x[3])
   {
      const auto det = [](const double M[3][3]) { return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]); };
      const double D = det(A);
      double s = 0.0;
      for (int i = 0; i < 3; i++)
         for (int j = 0; j < 3; j++)
            s = std::max(s, std::abs(A[i][j]));
      if (!(std::abs(D) > 1e-14 * s * s * s))
         return false;
      for (int k = 0; k < 3; k++)
      {
         double M[3][3];
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               M[i][j] = j == k ? b[i] : A[i][j];
         x[k] = det(M) / D;
      }
      return std::isfinite(x[0]) && std::isfinite(x[1]) && std::isfinite(x[2]);
   }
   // algebraic circle fit of 2D points (least squares of x^2 + y^2 - 2 cx x - 2 cy y - k, about their mean); false: degenerate
   inline bool FitCircle(const std::vector<std::array<double, 2>> &q, double &cx, double &cy, double &r)
   {
      const size_t n = q.size();
      if (n < 3)
         return false;
      double mx = 0.0, my = 0.0;
      for (const auto &p : q) { mx += p[0]; my += p[1]; }
      mx /= (double)n; my /= (double)n;
      double A[3][3] = {}, b[3] = {};
      for (const auto &p : q)
      {
         const double x = p[0] - mx, y = p[1] - my, row[3] = { 2.0 * x, 2.0 * y, 1.0 }, rhs = x * x + y * y;
         for (int i = 0; i < 3; i++)
         {
            for (int j = 0; j < 3; j++)
               A[i][j] += row[i] * row[j];
            b[i] += row[i] * rhs;
         }
      }
      double s[3];
      if (!Solve3(A, b, s))
         return false;
      cx = s[0] + mx; cy = s[1] + my;
      r = std::sqrt(std::max(0.0, s[2] + s[0] * s[0] + s[1] * s[1]));
      return r > 0.0;
   }
   // a 3x3 symmetric matrix's eigenvalues, ascending, and unit eigenvectors (vec[k] of val[k]) by cyclic Jacobi rotations (A destroyed); false: not finite (FitPlane,
   // FitMeshShape, the end rings' plane)
   inline bool Eig3(double A[3][3], double val[3], V3 vec[3])
   {
      double V[3][3] = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } };
      for (int sweep = 0; sweep < 50; sweep++)
      {
         const double off = std::abs(A[0][1]) + std::abs(A[0][2]) + std::abs(A[1][2]), diag = std::abs(A[0][0]) + std::abs(A[1][1]) + std::abs(A[2][2]);
         if (!(off > 1e-300) || off <= 1e-22 * diag)
            break;
         for (const auto &[p, q] : { std::make_pair(0, 1), std::make_pair(0, 2), std::make_pair(1, 2) })
         {
            if (A[p][q] == 0.0)
               continue;
            const double th = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
            const double t = (th >= 0.0 ? 1.0 : -1.0) / (std::abs(th) + std::sqrt(th * th + 1.0));
            const double cs = 1.0 / std::sqrt(t * t + 1.0), sn = t * cs;
            for (int k = 0; k < 3; k++)
            {
               const double akp = A[k][p], akq = A[k][q];
               A[k][p] = cs * akp - sn * akq;
               A[k][q] = sn * akp + cs * akq;
            }
            for (int k = 0; k < 3; k++)
            {
               const double apk = A[p][k], aqk = A[q][k];
               A[p][k] = cs * apk - sn * aqk;
               A[q][k] = sn * apk + cs * aqk;
            }
            for (int k = 0; k < 3; k++)
            {
               const double vkp = V[k][p], vkq = V[k][q];
               V[k][p] = cs * vkp - sn * vkq;
               V[k][q] = sn * vkp + cs * vkq;
            }
         }
      }
      int ord[3] = { 0, 1, 2 };
      std::stable_sort(ord, ord + 3, [&A](const int i, const int j) { return A[i][i] < A[j][j]; });   // (ties: the lower index first)
      for (int k = 0; k < 3; k++)
      {
         val[k] = A[ord[k]][ord[k]];
         vec[k] = V3(V[0][ord[k]], V[1][ord[k]], V[2][ord[k]]);
         const double l = vec[k].Length();
         if (!(l > 0.0))
            return false;
         vec[k] = vec[k] / l;
      }
      return std::isfinite(val[0]) && std::isfinite(val[1]) && std::isfinite(val[2]);
   }
   // least-squares plane through points: their centroid and the scatter's smallest-eigenvalue direction (Eig3), n turned
   // toward ref (ref 0: as found); cOut: the centroid, valOut: the scatter's eigenvalues, ascending (the end rings' spread); false: fewer than 3 points
   inline bool FitPlane(const std::vector<V3> &pts, const V3 &ref, V3 &n, double &d, V3 *const cOut = nullptr, double *const valOut = nullptr)
   {
      if (pts.size() < 3)
         return false;
      V3 c;
      for (const V3 &p : pts)
         c = c + p;
      c = c / (double)pts.size();
      if (cOut != nullptr)
         *cOut = c;
      double A[3][3] = {}, val[3];
      V3 vec[3];
      for (const V3 &p : pts)
      {
         const double w[3] = { p.x - c.x, p.y - c.y, p.z - c.z };
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               A[i][j] += w[i] * w[j];
      }
      if (!Eig3(A, val, vec))
         return false;
      if (valOut != nullptr)
         std::copy(val, val + 3, valOut);
      n = vec[0];

      if (n.Dot(ref) < 0.0)
         n = n * -1.0;
      d = n.Dot(c);
      return true;
   }
   inline double SegDist(const V3 &p, const V3 &a, const V3 &b)
   {
      const V3 d = b - a;
      const double dd = d.Dot(d);
      const double t = dd > 0.0 ? std::clamp((p - a).Dot(d) / dd, 0.0, 1.0) : 0.0;
      return (p - (a + d * t)).Length();
   }

   struct Flat
   {
      V3 n;                       // the plane n.x = d: least squares through all its vertices (FitPlane), n on its seed face's side
      double d = 0.0;
      std::vector<int> faces;
      std::vector<std::array<int, 2>> outline;   // its outline edges (welded vertex ids): open edges and edges to other surfaces
      std::vector<int> outlineRing;              // per outline edge: the ring (Object::rings) it lies on, -1 none
      float minCreaseDeg = 180.f;                // its smallest crease to a neighbouring flat (180: none)
      std::vector<std::pair<int, float>> nbr;    // edge adjacency: the flats across its creases and the crease angle, deg
      double devBand = 0.0;                      // its largest vertex height off the plane over the fit band FitBand at its size (<= 1: coplanar within float rounding)
   };
   // a round hole cut in this object (meshholes.h DrawnHole::round, from the cutting part's declared size): c its centre at the top, r the circle every polygon edge touches,
   // R = r / cos(pi / N) its corners, depth its wall depth (walls: the ball can pass through, the wall cut)
   struct Hole
   {
      std::string name;
      V3 c;
      double r = 0.0, R = 0.0, depth = 0.0;
      int N = 0;
      bool walls = false;
   };
   // an exact cylinder from a declared size (a hole's wall): axis u through c, radius a (rc: the polygon's corners, the check's bound), from t0 to t1 along u; it replaces
   // the faces of its region (Object::cylOf)
   struct Cylinder
   {
      V3 c, u, e1, e2;
      double a = 0.0, rc = 0.0, t0 = 0.0, t1 = 0.0;
      int hole = -1;
   };
   // an exact ring from a declared size (a hole's top rim): centre c, normal n, radius a (rc: the polygon's corners); the outline edges of the flats on the hole's polygon are
   // read as its circle (Flat::outlineRing). Its convex side from the declared shape, as (sideR outward from the centre in its plane, sideN along n), unit; creaseDeg the
   // crease there (an open edge 180)
   struct Ring
   {
      V3 c, n, e1, e2;
      double a = 0.0, rc = 0.0;
      int sides = 0, flat = -1, flats = 0, hole = -1;   // the polygon's N; the flat with most outline edges on it, and how many flats have some
      double sideR = 0.0, sideN = 0.0, creaseDeg = 0.0;
   };
   struct Tube
   {
      int segs = 0;
      bool torus = false;
      V3 c, n;
      double a = 0.0, rc = 0.0, r = 0.0, residBand = 0.0;   // centreline radius held (= rc) and fitted through its points; tube radius
   };
   struct Profile
   {
      std::string kind;
      std::vector<std::array<double, 3>> v;   // (rho, z, sweep radius), m
      std::vector<double> turnDeg;            // per inner vertex: the turn of the ball-side surface (sweep taper included), + toward the ball
      int side = 0, concave = 0, degenerate = 0;
   };
   // ---- static features piece 1 (StaticSurfaceDesign 7.3 piece 1; runs/2026-12-07-surface-p1/brief.md): per mesh object, from every face with area as today holds it (also
   // the faces a hole's exact wall replaces: exact shapes are piece 5), its flat regions, their outline edges and corners, and a box tree over them. Nothing outside this file
   // reads them. Feature ids per object: regions 0 .. R-1, then edges R .. R+E-1, then corners; all from the load order of faces ----
   // a flat region: a Flat as built (plane through all its vertices, regrown within FitBand; flat its id) or, for the faces a hole's wall replaces, one grown the same way
   // (flat -1). Its outline: closed loops of welded vertex ids (holes allowed), so a point's projection is inside by an even-odd test over the loops' edges in (e1, e2)
   struct Region
   {
      V3 n, e1, e2;                            // the plane n.x = d as stored (n on its seed face's side), and its 2-D frame (Basis)
      double d = 0.0;
      int flat = -1;
      std::vector<int> faces;
      std::vector<std::vector<int>> loops;
      int outlineEdges = 0;                    // its outline's mesh edges (before the collinear merge)
      V3 lo, hi;                               // its faces' box
      RubberContact::Outline2D out2;          // the read's outline in the 2-D frame and its row index (lead 24 cost fix, BuildOutline2D at load; RubberContact::Outline2D)
      std::vector<const RubberContact::CurveShape *> over;   // surface bundle B: the cuts' top rims on its outline (a circle edge, a ramp rim): within each one's band the true curve decides
                                                             // whether it holds (CurveDecides), not the polygon
   };
   // an edge feature: one or more outline edges on one straight line between the same regions (ra, rb; rb -1 open: one region), merged where a vertex lies within FitBand of
   // the line through its neighbours (gaps.md 4a). Its segment v0 - v1 (welded ids), both regions' normals as stored (no convex / concave label: the read decides from the ball's side)
   struct EdgeFeat
   {
      int v0 = -1, v1 = -1, ra = -1, rb = -1;
      V3 na, nb;
      int parts = 1;          // outline edges merged into it
      bool from3 = false;     // from an edge on 3+ faces (LinkFaces' pairing)
   };
   // piece 5a (StaticSurfaceDesign 7.3 piece 5, lead decisions 2026-12-08): a groove cut (meshholes.h DrawnHole::groove) read as its true circular cylinder: radius Rg about the axis
   // a0 + u s (a0 at the square end, u up the lane rising by the cut's dMax per length), the solid outside it, 0 <= s <= len. At a point c: f = a0 + u s its foot on the axis (s =
   // (c - a0) . u), rho = |c - f|, m = (c - f) / rho; it holds c where its surface point f + m Rg lies in plan at 0 <= sp <= Lg and at or below the top (z <= top: else the rim edges, the top
   // or the end wall take it). Depth for a ball of radius R: rho + R - Rg; normal (into the ball) -m; principal radii -Rg across the axis, infinite along it; the depth's Hessian
   // (I - m m^T - u u^T) / rho (a turn about the axis at distance -rho: BarNode r = -rho, t = u). Its replaced floor faces leave the regions (Object::grooveOf). Feature ids after
   // the corners: regions, edges, corners, then the grooves
   // The held range is in plan (brief_5a2 decision 5; the cut's s, meshholes.cpp: its square end a vertical plane at s = 0): sp = (p - a0) . up, up the unit plan direction
   // up the lane, 0 <= sp <= Lg (the plan length), for the surface point (HoldsAt) and the floor faces' and rim's vertices (MarkGrooveFaces, BuildFeatLinks)
   struct GrooveFeat
   {
      std::string name;
      V3 a0, u, up, lo, hi;
      double Rg = 0.0, len = 0.0, Lg = 0.0, top = 0.0;
      int faces = 0, rimEdges = 0, rimCorners = 0;   // (the log: the floor faces it replaces, the edges and corners it bounds)
      // c's foot on the axis: s, rho and the unit m = (c - f) / rho; false on the axis (rho 0: no direction)
      bool Foot(const V3 &c, double &s, double &rho, V3 &m) const
      {
         s = (c - a0).Dot(u);
         const V3 r = c - (a0 + u * s);
         rho = r.Length();
         if (!(rho > 1e-12))
            return false;
         m = r / rho;
         return true;
      }
      // a point's s in plan (0 at the square end, Lg at the top end)
      double PlanS(const V3 &p) const { return (p - a0).Dot(up); }
      // its surface point in direction m from the foot at s (along the axis) is on the cylinder's held part: in plan 0 <= sp <= Lg, at or below the top
      bool HoldsAt(const double s, const V3 &m) const
      {
         const V3 q = a0 + u * s + m * Rg;
         const double sp = PlanS(q);
         return sp >= 0.0 && sp <= Lg && q.z <= top;
      }
      bool Holds(const V3 &c) const
      {
         double s, rho;
         V3 m;
         return Foot(c, s, rho, m) && HoldsAt(s, m);
      }
   };
   // surface bundle B (static_curves; runs/2026-12-08-surface-bundle/brief.md B): one round part of a cut's rim as declared (meshholes.h DrawnHole::RimCurve, SI): a circle arc of radius
   // r (its tangent polygon's vertex radius rPoly), from angle a0 counter-clockwise by da; c its centre at the cut's top (z = the top), bottom the walls' bottom, walls: cut.
   // MarkCurveFaces makes its features (RubberContact::CurveShape): its top rim edge, and with walls its wall and the wall's bottom rim
   // brief_ring2 L1: inLoop: an arc of a rim loop (LoopIn): its top rim is the loop's; its wall's bottom rim the loop's too where the loop has one (loopBottom)
   // brief_ring2 K: kind 2 a chamfer's cone: outer radius r at the top (rPoly its polygon's), inner radius ri at depth below the top (MarkCurveFaces: its outer rim, the cone, its
   // inner rim, with walls the wall below and its bottom rim)
   struct RimIn
   {
      std::string hole;
      V3 c;
      double r = 0.0, rPoly = 0.0, a0 = 0.0, da = 0.0, bottom = 0.0;
      bool walls = false;
      int faces = 0, edges = 0, corners = 0, regions = 0;   // (the log: the faces its exact surfaces replace, the polygon edges and corners its features take, the top regions it decides)
      bool inLoop = false, loopBottom = false;
      int kind = 0;
      double ri = 0.0, depth = 0.0;
   };
   // brief_ring2 L1 (StaticSurfaceDesign 8 R1): a cut's rim as one declared loop (meshholes.h DrawnHole::LoopSeg, SI; kind 0 a line, 1 a circle arc, 2 a slot ramp's parabola piece),
   // its top, the walls' bottom; poly the cut's polygon (x y pairs, m: CurveDecides' band, the loop's largest distance from it). MarkCurveFaces makes its top loop (CurveShape kind
   // 4; the parabola pieces as circle arcs by ArcFit) and, with walls and no floored piece, its bottom loop; BuildFeatLinks takes the polygon's rim edges and corners
   struct LoopIn
   {
      struct Seg
      {
         int kind = 0;
         double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0, cx = 0.0, cy = 0.0, r = 0.0, a0 = 0.0, da = 0.0, rPoly = 0.0;
         double lx = 0.0, ly = 0.0, px = 0.0, py = 0.0, U1 = 0.0, L = 0.0, w0 = 0.0, w1 = 0.0, dF = 0.0, ua = 0.0;
         bool floored = false;
      };
      std::string hole;
      std::vector<Seg> seg;
      std::vector<double> poly;
      double top = 0.0, bottom = 0.0;
      bool walls = false;
      int topCurve = -1, botCurve = -1;   // (MarkCurveFaces: its loops' curved features)
      std::vector<char> segArc;           // (per loop segment: a declared arc, its wall a cylinder)
      int lines = 0, arcs = 0, chained = 0, chainFail = 0, edges = 0, corners = 0, regions = 0;   // (the log)
      double band = 0.0;
   };
   // static features piece 2 (built at load for every feature object: BuildFeatLinks for each static mesh host and slide mesh, BuildRubberFeatures, the bat and hinge tables'
   // builders): each corner's edges, each outline mesh edge's edge feature (for today's piece ids), each welded vertex's corner or (inside a merged edge) its edge feature,
   // and the object's float band
   struct FeatLinks
   {
      bool built = false;
      std::vector<int> vCorner, vEdge;          // per welded vertex: its corner's feature id / the edge feature it lies inside (-1 none)
      std::vector<int> cOff, cEdge;             // corner k (0-based among corners): its edge features cEdge[cOff[k] .. cOff[k + 1])
      std::unordered_map<uint64_t, int> edgeOf; // outline mesh edge (EKey of welded ids) -> its edge feature id
      double band = 0.0;                        // the float band at the object's size (CheckFeatures' band)
      std::vector<V3> tA, tB;                   // piece 2b, per edge feature: the unit vector in region ra's (rb's) plane, normal to the edge, pointing into that region (zero: not
                                                // oriented, no face of the region on the edge found)
      std::vector<double> fBand;                // piece 2b, per feature: the float band FitBand at its region's size (an edge: the larger of its regions'; a corner: of its edges')
      int unoriented = 0;                       // edge feature sides left without t (counted at build; the read then treats that side as passed)
      // piece 5a (lead decision 3): per edge feature, the groove it bounds (-1 none: an open edge whose both ends lie on a groove's held boundary; the edge presses only where the
      // groove does not hold c, EdgeOffGroove); per corner, the groove it bounds (-1 none: the cylinder is an incident surface, it presses only where the groove does not hold c,
      // as an incident region)
      std::vector<int> gEdge, gCorner;
      // RoundCostDesign 6.5 P1 (BuildFeatNbrs, at load; read by nothing in play yet). fold, per edge feature: k = nb . tA; seen from the ball the edge is inward iff
      // s_b k > 0, s_b the ball's side of region rb's plane (p0.md 1); 0 for an open edge (rb -1), a free line or a side without t
      std::vector<double> fold;
      // per region r: its outline's slots [rOff[r], rOff[r + 1]), one per out2 edge in out2's order (its loops in turn, holes included: BuildOutline2D's). rSlot: the feature
      // adjoining that side (its edge feature, a merged one repeated; else the curved feature the side runs on; -1 none); rCorner: the corner at the side's end vertex (-1:
      // inside a merged edge, or a table without corners)
      std::vector<int> rOff, rSlot, rCorner;
      std::vector<int> grOff, grEdge;   // per groove g: its edge features [grOff[g], grOff[g + 1]) (the reverse of gEdge)
      std::vector<int> cvOff, cvReg;    // per curved feature ci: the regions whose outline it decides [cvOff[ci], cvOff[ci + 1]) (the reverse of Region::over)
   };
   struct Features
   {
      FeatLinks links;
      std::vector<Region> regions;
      std::vector<EdgeFeat> edges;
      std::vector<int> corners;                // welded vertex ids: each edge feature's ends, once
      std::vector<GrooveFeat> grooves;         // piece 5a: the groove cylinders (ids after the corners)
      std::vector<int> regionOf;               // per face: its region (-1: a face without area or a groove's floor face)
      std::vector<RubberContact::RegionShape> shapes;   // piece 4, per region: its plain geometry for the engine's pieces (PieceGeo kind 4; BuildFeatLinks, after which nothing moves)
      std::vector<RubberContact::FinderNode> nodes;   // the box tree over the features (region: its faces' box; edge: its segment's; corner: its point)
      std::vector<int> order;
      int fromFlats = 0, twoRegion = 0, open = 0, pair3 = 0, merges = 0, maxOutline = 0, unclosed = 0, inner3 = 0, degPartner = 0, noRegion = 0;
      int tjDropped = 0, tjMixed = 0, runSplits = 0;   // piece 3: open runs dropped as T-junction remnants / with only some pieces so; chains cut where a vertex left the run's chord
      double meanOutline = 0.0, buildMs = 0.0;
      size_t bytes = 0;
      // surface bundle B: the cuts' round parts (RimIn) and their features (ids after the grooves), per feature its rim (curveRim); dead, per feature id: a polygon edge or corner
      // a curved feature takes (read by nothing; empty with static_curves 0)
      std::vector<RimIn> rims;
      std::vector<LoopIn> loops;   // brief_ring2 L1: the cuts' rim loops
      std::vector<RubberContact::CurveShape> curves;
      std::vector<int> curveRim;
      std::vector<char> dead;
      // author shapes P1b (mesh_curves): each read shape end's circle edge (curves[circle], kind 0 in the shape's frame) and its ring's welded vertices (sorted): the polygon edges
      // and corners on the ring are dead, a region on such an edge takes the circle for its outline there (Region::over; BuildFeatLinks)
      struct MeshRing
      {
         int circle = -1;
         std::vector<int> v;
         int edges = 0, corners = 0, regions = 0;
         bool cone = false;   // P1c: a cone's end (the load log counts them apart)
         bool arc = false;    // P1d: an arc's end (under 360 deg: an open polyline of n vertices, n - 1 polygon edges)
         int join = 0;        // P1e: a ring two read shapes share (one circle, both shapes its sides): 1 cylinder-cylinder, 2 cone-cylinder, 3 cone-cone; 0 an end on a plane, cap or open
      };
      std::vector<MeshRing> meshRings;
      // P1d: each read arc's two middle-line seams (sorted welded vertex ids on the line where its first / last face meets the shape tangentially): the edges along a seam and the
      // corners on it are dead (a tangent seam, never an edge contact; settled 4); edges, corners taken counted
      struct MeshSeam
      {
         std::vector<int> v;
         int edges = 0, corners = 0;
      };
      std::vector<MeshSeam> meshSeams;
      // rubbers in the shape table, build 1 (runs/2026-12-13-lead29/brief_b1.md): a static tube's table (BuildRubberFeatures): its segments are edges with no region (ra = rb = -1, a
      // free line: freeEdges counts them), its joints corners. round, per feature id: the geometric rounding, a surface at that distance about the feature (the tube radius); a
      // feature presses within S = R + round of the centre (depth S - distance, turn radius the distance). Empty: 0 for every feature (every mesh: its reads unchanged bit for bit).
      // bend, per edge: the tube's along-size data (ProbeTube's law, TubeReffLaw): the mean of its two joints' turning curvature (0 at a chain's ends and a ring's joint 0, as
      // TubePre's) and the horizontal unit bend direction at joint clamp(i, 1, n - 2) with its ok flag
      std::vector<double> round;
      double roundMax = 0.0;
      int freeEdges = 0;
      struct EdgeBend
      {
         double k = 0.0, dnx = 0.0, dny = 0.0;
         bool ok = false;
      };
      std::vector<EdgeBend> bend;
      // build 3 (runs/2026-12-13-lead29/brief_b3.md): a hinge part's side table (HingeGroup::Part::BuildTables, in its body frame): partTable set (its pressed nodes and held links
      // as a rubber's); line, per edge: 1 a shared line (two touchable elements' common stretch: read in its hump role only, made wherever it presses,
      // order 1, linked to its owners lineOwn (feature ids, -1 none)); nbOf, per feature: its two merge-tree neighbours (feature ids, -1 none; a wire its end joints, a joint its
      // first two wires: the old bars read's rule). All empty / false on every other table (their reads unchanged bit for bit)
      bool partTable = false;
      bool plate = false;          // (fix a: a hinge side with a plate face or a shared line: its patches not written, today's rule)
      std::vector<int> ownerOf;    // (fix c: per feature its owner as a line names it: a plate quad's region, outline edges and corners -> that region; else -1, itself)
      std::vector<char> line;
      std::vector<std::array<int, 2>> lineOwn, nbOf;
      bool IsLine(const int e) const { return !line.empty() && line[(size_t)e] != 0; }
      double Round(const int id) const { return round.empty() ? 0.0 : round[(size_t)id]; }
      int Count() const { return (int)(regions.size() + edges.size() + corners.size() + grooves.size() + curves.size()); }
      int GrooveBase() const { return (int)(regions.size() + edges.size() + corners.size()); }   // piece 5a: the first groove's id
      int CurveBase() const { return GrooveBase() + (int)grooves.size(); }   // surface bundle B: the first curved feature's id
      bool Dead(const int id) const { return !dead.empty() && dead[id] != 0; }
      // the check (core_surfaces 2)
      long samples = 0, kindMism = 0, idxMiss = 0, idxDiff = 0;
      double worst = 0.0, worstBand = 0.0;
      std::map<std::string, long> mism;          // "today kind -> feature kind" -> count
      std::map<std::string, std::string> mismNote;   // its first sample, for the log
      std::string noteWorst;
   };
   // author shapes P1a: a cylinder or cone found on an author's faces (FindMeshShapes; read by nothing yet)
   struct MeshShape
   {
      int type = 0;                     // 1 cylinder, 2 cone
      std::vector<int> faces;           // the faces it takes
      V3 u, p, e1, e2;                  // axis (unit), a point on it (cylinder) or the apex (cone), the basis across it
      double r = 0.0, alpha = 0.0;      // radius (a cone: at the faces' mid-length), m; a cone's half-angle, rad
      double t0 = 0.0, t1 = 0.0, arc = 0.0;   // bounds: its extent along u from p, m; the arc its faces span, rad
      double worstPlane = 0.0, worstNormal = 0.0, worstVertex = 0.0;   // the checks' worst over their bands (<= 1 passes)
      double plane = 0.0, normal = 0.0, vertex = 0.0;                  // the same in size: m, rad, m
      double side = 1.0, a0 = 0.0;      // P1b (settled 1): the faces' normals point away from the axis (+1) or toward it (-1); the arc's start (rad from e1 toward e2)
      int use = -1;                     // P1b (MarkMeshShapes): 0 read in play; kept as faces: 1 a cone reaching its apex (P1c: an end of radius 0, no ring: not built), 2 an arc under 360 deg (not built), 3 an end not square to the axis
                                        // (settled 5), 4 an end's neighbour not one flat face set in the end plane or open (not built); -1 not marked (mesh_curves read off)
                                        // (P1d: 2 now an arc under 360 deg with no span between its first and last faces' middle lines: one face)
      bool isArc = false;               // P1d: an arc under 360 deg (split at its first and last faces' middle lines when read)
      double readA = 0.0, readD = 0.0;  // P1d: the read arc: from the first face's middle line (rad from e1 toward e2) by readD to the last's (an arc read; else 0, 2 pi)
      double offEdge[4] = {};           // P1d (log): kept with an end not square, its first border edge off both end planes: each end's axial place from t0 (m) and azimuth from a0 (rad)
      int split = 0;                    // P1d: faces the two middle lines split (the end faces' pieces added, incl. the end neighbours split at a middle line's end point)
      double hMin = 0.0;                // P1h: its faces' smallest height (2 area / longest edge), m: the axis is known to about FitBand / hMin (the end check's lever)
      double tC = 0.0;                  // P1k: its faces' area centroid's axial place from p, m: the fitted axis is pinned there, so it tilts about it (every tilt lever is |t - tC|)
      double endOff[2] = {};            // P1h (log): each end's worst border vertex offset |t - t_end| over its end band FitBand (1 + r_end / hMin); kept end not square: the
                                        // failing edge's offset from the nearer end over that end's band
      int endWhy[2] = {};               // P1i (log): per end why it keeps the faces (0 none; 1 not square, 2 non-manifold edge, 3 a neighbour face off the ring's plane, 4 a neighbour neither flat
      double endVal[2] = {};            // nor a shape, 5 a neighbour shape not read, 6 mixed neighbours, 7 the joined shapes' axes apart, 8 a ring under 3 vertices); endVal its value in its own band
      int dropEnd = -1, dropWhy = 0;    // P1i (log): dropped from the joined set (P1e fixed point): the end and why (endWhy's codes; 10 a cone end with no ring), its value in its band
      double dropVal = 0.0;
   };
   struct ShapeReject
   {
      int faces = 0, check = 0, type = 0;   // check: 1 type (the normals make no one angle with an axis, or a fit is singular), 2 plane, 3 normal, 4 vertex
      double size = 0.0;                    // the failing check's worst over its band
   };
   struct Object
   {
      std::string name, kind;
      bool mesh = true;
      bool softCut = false;   // [Contact] soft_cut on a mesh with no layer term (FinderBuild): its pressed regions are cut at their pressed creases (SoftCutNodes)
      bool softSink = false;  // [Contact] soft_sink where softCut: its pressed regions sink each other through its body (SoftCutSink, dentset.h)
      // outward_only (StepListDesign 4, piece S1): the load's mark: 1 outward-only (the whole surface lies behind its tangent plane at every point, seen from the ball's side:
      // no step-start list, ever), 0 not (outwardWhy: the first failing rule), -1 not tested (kept as not). Shape only: built again with the shape
      int outward = -1;
      std::string outwardWhy;
      int facesIn = 0, degenerate = 0, openEdges = 0, multiEdges = 0, tjFaces = 0, creases = 0, creasesUnder10 = 0, replaced = 0, holeEdges = 0;
      std::vector<V3> vtx;
      std::vector<std::array<int, 3>> tri;   // welded ids per face
      std::vector<SurfaceTri> faces;         // the faces as today holds them (the check's reference)
      std::vector<char> ok;
      std::vector<int> flatOf;
      std::vector<int> cylOf;                // per face: the exact cylinder that replaces it (-1: a face piece 3 reads)
      std::vector<int> grooveOf;             // piece 5a, per face: the groove cylinder (Features::grooves) that replaces it as a floor face (-1 none; MarkGrooveFaces)
      std::vector<Hole> holes;
      std::vector<std::array<int, 2>> left;   // per ring, then per cylinder (Report): faces piece 3 reads with every vertex within 0.5 mm of that shape
      std::vector<Flat> flats;
      std::vector<Cylinder> cyl;
      std::vector<Ring> rings;
      std::vector<MeshShape> meshShapes;     // author shapes P1a (mesh_curves): its cylinders and cones, and the candidate groups rejected
      std::vector<ShapeReject> shapeRejects;
      int shapeGroups = 0;
      double shapeMs = 0.0;
      Tube tube;
      int flatSurfaces = 0, flatMulti = 0, pieces = 0;
      double maxDevBand = 0.0, buildMs = 0.0;
      // the check (core_surfaces 2)
      long samples = 0, nFlat = 0, nRing = 0, nCyl = 0;
      double maxFlat = 0.0, maxFlatOverBand = 0.0, maxRing = 0.0, maxRingRel = 0.0, maxCyl = 0.0, maxCylRel = 0.0;
      std::string noteFlat, noteShape, noteRing;   // the worst sample past its bound (flat: the band; shape and rim: corner-to-side), for the log
      Features feat;
      // surface bundle A: reads whose curvature sum took the guard (CurvReff), counted across threads (a copyable count: the object is moved into the world)
      struct Count
      {
         mutable std::atomic<long long> v { 0 };
         Count() = default;
         Count(const Count &x) : v(x.v.load()) { }
         Count &operator=(const Count &x) { v = x.v.load(); return *this; }
      };
      Count curvGuard;
      Count coneFail;   // brief_ring2 K: cone span ends whose Newton did not converge (FeatureRead), its total in the table-end line
   };
   inline bool OutwardSkip(const Object &o) { return o.outward > 0; }   // (a marked surface builds no step-start list)
   inline void MarkOutward(Object &o, const bool yes, const char *why = "")   // (outward_only: a part's surface declared by kind in its table builder)
   {
      o.outward = yes ? 1 : 0;
      o.outwardWhy = yes ? std::string() : std::string(why);
   }
   // surface bundle A (lead decision D2, the groove's rule): a curved feature's Hertz radius from the touched surface's principal curvatures, 1/R_i = 1/R + k_i (k + convex toward the
   // ball; a sharp edge across its axis: the caller passes BlendInv1, today's blend's 1/R1), reff = sqrt(R1 R2). A sum <= 0 (a concave surface tighter than the ball) takes the
   // groove's guard (1e-9 /m), counted per object (Object::curvGuard: its total in the table-end line, ContactSurfaceHost) and logged at its first
   inline std::atomic<bool> g_coneFailNew { false };   // brief_ring2 K: a cone's first failed span end, to show once (ContactSurfaceHost takes it)
   inline double CurvReff(const Object &o, double inv1, double inv2)
   {
      if (inv1 <= 0.0 || inv2 <= 0.0)
      {
         if (o.curvGuard.v.fetch_add(1) == 0)
            PLOGW << "static_curves: object " << o.name << ": a curvature sum <= 0 (a concave surface tighter than the ball: 1/R1 " << inv1 << ", 1/R2 " << inv2 << " /m): the groove's guard taken (counted)";
         inv1 = std::max(inv1, 1e-9);
         inv2 = std::max(inv2, 1e-9);
      }
      return 1.0 / std::sqrt(inv1 * inv2);
   }
   struct World
   {
      std::vector<Object> objs;
      std::vector<Profile> profiles;
      double buildMs = 0.0, checkMs = 0.0, featMs = 0.0, featCheckMs = 0.0, shapeMs = 0.0, rubberMs = 0.0;   // rubberMs: build 1, the rubbers' shape tables (BuildRubberFeatures)   // shapeMs: author shapes P1a (FindMeshShapes); featMs: the features' part of buildMs; featCheckMs: the feature check
   };
   inline World &TheWorld() { static World w; return w; }

   // a part notes its revolved profile as it is built (contactbumper.h, buttoncap.h, plungerrod.h, autoplunger.h); kept only while core_surfaces is on, before the build
   template <class VtxList> inline void NoteProfile(const char *kind, const VtxList &v)
   {
      if (g_on <= 0 || g_built)
         return;
      Profile p;
      p.kind = kind;
      for (const auto &x : v)
         p.v.push_back({ x.r, x.z, x.rr });
      TheWorld().profiles.push_back(std::move(p));
   }
   inline void Reset()   // the start of a play (StartPlay): nothing kept from the last table
   {
      TheWorld() = World();
      g_built = false;
   }

   // ---- revolved profiles: each turn convex on the ball's side (C6). The ball's side: the side of the first segment away from the solid closed by the axis.
   // The surface on side s of a segment swept from radius rr0 to rr1 over length L runs along the segment turned toward s by asin((rr1 - rr0) / L) (the circles'
   // common tangent); a turn of that surface away from the ball is convex ----
   inline void AnalyseProfile(Profile &p)
   {
      const auto &v = p.v;
      std::vector<double> ang;
      std::vector<std::array<double, 4>> seg;   // dr, dz, L, taper
      for (size_t i = 0; i + 1 < v.size(); i++)
      {
         const double dr = v[i + 1][0] - v[i][0], dz = v[i + 1][1] - v[i][1], L = std::hypot(dr, dz);
         if (!(L > 0.0))
         {
            p.degenerate++;   // a zero-length segment: its sweep is the end circle
            continue;
         }
         const double tp = (v[i + 1][2] - v[i][2]) / L;
         if (std::abs(tp) >= 1.0)
         {
            p.degenerate++;   // one end's circle contains the other: no side surface
            continue;
         }
         seg.push_back({ dr, dz, L, tp });
      }
      if (seg.empty())
         return;
      // the side: a point 0.1 mm off the first segment's middle on its left, inside the polygon closed by the axis?
      {
         size_t i0 = 0;
         while (i0 + 1 < v.size() && !(std::hypot(v[i0 + 1][0] - v[i0][0], v[i0 + 1][1] - v[i0][1]) > 0.0))
            i0++;
         const double mr = 0.5 * (v[i0][0] + v[i0 + 1][0]), mz = 0.5 * (v[i0][1] + v[i0 + 1][1]);
         const double qr = mr - seg[0][1] / seg[0][2] * 1e-4, qz = mz + seg[0][0] / seg[0][2] * 1e-4;
         std::vector<std::array<double, 2>> poly;
         for (const auto &x : v)
            poly.push_back({ x[0], x[1] });
         poly.push_back({ 0.0, v.back()[1] });
         poly.push_back({ 0.0, v.front()[1] });
         bool in = false;
         for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++)
            if ((poly[i][1] > qz) != (poly[j][1] > qz) && qr < poly[i][0] + (qz - poly[i][1]) * (poly[j][0] - poly[i][0]) / (poly[j][1] - poly[i][1]))
               in = !in;
         p.side = in ? -1 : 1;
      }
      for (const auto &s : seg)
         ang.push_back(std::atan2(s[1], s[0]) + p.side * std::asin(s[3]));
      for (size_t i = 1; i < ang.size(); i++)
      {
         double d = ang[i] - ang[i - 1];
         while (d > M_PI) d -= 2.0 * M_PI;
         while (d < -M_PI) d += 2.0 * M_PI;
         const double toward = p.side * d;   // + : the surface turns toward the ball's side (concave)
         p.turnDeg.push_back(toward * 180.0 / M_PI);
         if (toward > 1e-9)
            p.concave++;
      }
   }

   // ---- one mesh object ----
   inline uint64_t EKey(int a, int b) { return ((uint64_t)(uint32_t)std::min(a, b) << 32) | (uint32_t)std::max(a, b); }

   // the flats over the candidate faces (cand; flatOf -1 for the others), grown from seeds largest face first through edges on exactly two faces (edges: (lower id, higher id)
   // -> faces on it). First growth: a face joins when every vertex of it lies on the SEED's
   // plane within FlatHeight's band (that band widens with the distance from the seed). Then the plane is fitted to ALL the flat's vertices (least squares,
   // FitPlane) and the flat regrown from its seed with every vertex of a joining face on that plane within the fit band FitBand, and refitted, until its faces
   // stay the same (at most 4 regrowths; runs/2026-12-05-core-p2/piece2.md 6: a small seed's plane extrapolated 43 mm let a face 0.75 um off join)
   using EdgeMap = std::unordered_map<uint64_t, std::vector<std::pair<int, int>>>;
   // the one edge map (brief_dedup3 row 4): each welded edge (EKey) -> the (face, edge index) of every face use(f) passes, in face order
   template <class Use>
   inline void BuildEdgeMap(const std::vector<std::array<int, 3>> &vid, const Use &use, EdgeMap &edges)
   {
      const int F = (int)vid.size();
      edges.clear();
      edges.reserve((size_t)F * 2);
      for (int f = 0; f < F; f++)
         if (use(f))
            for (int e = 0; e < 3; e++)
               edges[EKey(vid[f][e], vid[f][(e + 1) % 3])].push_back({ f, e });
   }
   inline void GrowFlats(const std::vector<SurfaceTri> &tris, const std::vector<std::array<int, 3>> &vid, const std::vector<V3> &vtx, const EdgeMap &edges, const std::vector<char> &cand,
                         std::vector<int> &flatOf, std::vector<Flat> &flats)
   {
      const int F = (int)tris.size(), nv = (int)vtx.size();
      flatOf.assign(F, -1);
      for (int f = 0; f < F; f++)
         if (!cand[f])
            flatOf[f] = -2;   // not a candidate (restored to -1 below)
      std::vector<int> byArea;
      std::vector<double> area(F, 0.0);
      for (int f = 0; f < F; f++)
         if (cand[f])
         {
            byArea.push_back(f);
            area[f] = (tris[f].b - tris[f].a).Cross(tris[f].c - tris[f].a).Length();
         }
      std::stable_sort(byArea.begin(), byArea.end(), [&area](int x, int y) { return area[x] > area[y]; });
      std::vector<int> stack, members, before, stamp(nv, -1);
      std::vector<V3> pts;
      int stampN = 0;
      const auto grow = [&](const int seed, const int fi, const auto &onPlane) {
         members.clear();
         flatOf[seed] = fi;
         stack.assign(1, seed);
         while (!stack.empty())
         {
            const int f = stack.back();
            stack.pop_back();
            members.push_back(f);
            for (int e = 0; e < 3; e++)
            {
               const auto it = edges.find(EKey(vid[f][e], vid[f][(e + 1) % 3]));
               if (it == edges.end() || it->second.size() != 2)
                  continue;
               const int g = it->second[0].first == f ? it->second[1].first : it->second[0].first;
               if (flatOf[g] != -1 || !onPlane(g))
                  continue;
               flatOf[g] = fi;
               stack.push_back(g);
            }
         }
      };
      V3 n;
      double d = 0.0, M = 0.0;
      const auto fitMembers = [&](const int seed) {   // the plane through every (welded) vertex of the members; M: their largest coordinate size
         pts.clear();
         M = 0.0;
         stampN++;
         for (const int f : members)
            for (int k = 0; k < 3; k++)
               if (stamp[vid[f][k]] != stampN)
               {
                  stamp[vid[f][k]] = stampN;
                  pts.push_back(vtx[vid[f][k]]);
                  M = std::max(M, MaxAbs(vtx[vid[f][k]]));
               }
         if (!FitPlane(pts, tris[seed].n, n, d))
         {
            n = tris[seed].n;
            d = n.Dot(tris[seed].a);
         }
      };
      for (const int seed : byArea)
      {
         if (flatOf[seed] >= 0)
            continue;
         const int fi = (int)flats.size();
         flats.emplace_back();
         grow(seed, fi, [&](const int g) {
            bool on = true;
            for (const V3 *q : { &tris[g].a, &tris[g].b, &tris[g].c })
            {
               double band;
               on &= std::abs(RubberContact::FlatHeight(tris[seed], *q, band)) <= band;
            }
            return on;
         });
         for (int round = 0;; round++)
         {
            fitMembers(seed);
            if (round == 4)
               break;
            before = members;
            std::sort(before.begin(), before.end());
            for (const int f : members)
               flatOf[f] = -1;
            grow(seed, fi, [&](const int g) {
               bool on = true;
               for (const V3 *q : { &tris[g].a, &tris[g].b, &tris[g].c })
                  on &= std::abs(n.Dot(*q) - d) <= FitBand(std::max(M, MaxAbs(*q)));
               return on;
            });
            std::sort(members.begin(), members.end());
            if (members == before)
               break;   // (the plane is already the fit of these faces)
         }
         Flat &fl = flats[fi];
         fl.faces = members;
         fl.n = n;
         fl.d = d;
         for (const V3 &q : pts)
            fl.devBand = std::max(fl.devBand, std::abs(n.Dot(q) - d) / FitBand(M));
      }
      for (int &x : flatOf)
         if (x == -2)
            x = -1;
   }

   inline void BuildMesh(Object &o, const std::vector<SurfaceTri> &tris, const std::vector<std::array<int, 3>> &vid, const std::vector<Hole> &holes)
   {
      o.holes = holes;
      const int F = (int)tris.size();
      o.facesIn = F;
      o.faces = tris;
      o.tri = vid;
      int nv = 0;
      for (const auto &t : vid)
         for (int k = 0; k < 3; k++)
            nv = std::max(nv, t[k] + 1);
      o.vtx.assign(nv, V3());
      for (int f = 0; f < F; f++)
      {
         const V3 *p[3] = { &tris[f].a, &tris[f].b, &tris[f].c };
         for (int k = 0; k < 3; k++)
            o.vtx[vid[f][k]] = *p[k];
      }
      o.ok.assign(F, 0);
      for (int f = 0; f < F; f++)
      {
         o.ok[f] = tris[f].area && vid[f][0] != vid[f][1] && vid[f][1] != vid[f][2] && vid[f][0] != vid[f][2];
         o.degenerate += !o.ok[f];
      }
      // the faces a hole's exact wall replaces (piece 2e): vertical, every vertex between the top and the wall depth and between the circle and the polygon's corners
      // (within the band); they are left out of the flats, edges and outlines below (piece 3 reads the cylinder there)
      o.cylOf.assign(F, -1);
      for (int f = 0; f < F; f++)
      {
         int ci = 0;
         for (const Hole &H : holes)
         {
            if (!H.walls)
               continue;
            bool in = o.ok[f] && std::abs(tris[f].n.z) <= 1e-4;
            for (const V3 *q : { &tris[f].a, &tris[f].b, &tris[f].c })
            {
               const double b = FitBand(std::max(MaxAbs(*q), MaxAbs(H.c))), rho = std::hypot(q->x - H.c.x, q->y - H.c.y);
               in = in && q->z <= H.c.z + b && q->z >= H.c.z - H.depth - b && rho >= H.r - b && rho <= H.R + b;
            }
            if (in)
            {
               o.cylOf[f] = ci;
               o.replaced++;
               break;
            }
            ci++;
         }
      }
      // edges: (lower id, higher id) -> faces on it
      EdgeMap edges;   // -> (face, edge index)
      BuildEdgeMap(vid, [&o](const int f) { return o.ok[f] && o.cylOf[f] < 0; }, edges);
      for (const auto &[k, fs] : edges)
      {
         o.openEdges += fs.size() == 1;
         o.multiEdges += fs.size() > 2;
      }
      // the flats (GrowFlats) over the faces with area that no exact wall replaces
      {
         std::vector<char> cand(F, 0);
         for (int f = 0; f < F; f++)
            cand[f] = o.ok[f] && o.cylOf[f] < 0;
         GrowFlats(tris, vid, o.vtx, edges, cand, o.flatOf, o.flats);
         for (const Flat &fl : o.flats)
            o.maxDevBand = std::max(o.maxDevBand, fl.devBand);
      }
      // outlines and creases (crease angle from the two faces' normals, the second turned to the first's orientation: an edge run the same way in both is a flipped face)
      struct CE { int fa, fb; V3 a, b; float deg; };
      std::vector<CE> crease;
      for (const auto &[k, fs] : edges)
      {
         std::vector<int> fl;
         for (const auto &[f, e] : fs)
            fl.push_back(o.flatOf[f]);
         for (size_t i = 0; i < fs.size(); i++)
         {
            bool inner = false;
            for (size_t j = 0; j < fs.size(); j++)
               inner |= j != i && fl[j] == fl[i];
            if (!inner)
            {
               const int f = fs[i].first, e = fs[i].second;
               o.flats[fl[i]].outline.push_back({ vid[f][e], vid[f][(e + 1) % 3] });
            }
         }
         if (fs.size() == 2 && fl[0] != fl[1])
         {
            const int f = fs[0].first, e = fs[0].second, g = fs[1].first, h = fs[1].second;
            const bool same = vid[f][e] == vid[g][h];   // run the same way: one of them is flipped
            const V3 n2 = same ? tris[g].n * -1.0 : tris[g].n;
            const float deg = (float)(std::acos(std::clamp(tris[f].n.Dot(n2), -1.0, 1.0)) * 180.0 / M_PI);
            crease.push_back({ fl[0], fl[1], o.vtx[vid[f][e]], o.vtx[vid[f][(e + 1) % 3]], deg });
            o.creases++;
            o.creasesUnder10 += deg < 10.f;
            for (const auto &[x, y] : { std::make_pair(fl[0], fl[1]), std::make_pair(fl[1], fl[0]) })
            {
               Flat &F0 = o.flats[x];
               F0.minCreaseDeg = std::min(F0.minCreaseDeg, deg);
               bool have = false;
               for (auto &nb : F0.nbr)
                  if (nb.first == y)
                  {
                     nb.second = std::min(nb.second, deg);
                     have = true;
                  }
               if (!have)
                  F0.nbr.push_back({ y, deg });
            }
         }
      }
      for (Flat &fl : o.flats)
         fl.outlineRing.assign(fl.outline.size(), -1);
      // the holes' exact shapes (piece 2e, EngineDesign 8.3 REVISED): each hole's top rim one exact ring of its declared radius, and (walls cut) its wall one exact cylinder
      // to the wall depth; the flat's outline edges on the hole's polygon (both ends at its top within the band, between the circle and its corners) are read as that circle
      for (size_t h = 0; h < holes.size(); h++)
      {
         const Hole &H = holes[h];
         Ring rg;
         rg.n = V3(0.0, 0.0, 1.0);
         Basis(rg.n, rg.e1, rg.e2);
         rg.c = H.c;
         rg.a = H.r;
         rg.rc = H.R;
         rg.sides = H.N;
         rg.hole = (int)h;
         // the convex side from the declared shape: the top's edge meets the vertical wall at 90 deg, convex inward and up; without walls an open edge of the top, inward
         rg.sideR = H.walls ? -std::sqrt(0.5) : -1.0;
         rg.sideN = H.walls ? std::sqrt(0.5) : 0.0;
         rg.creaseDeg = H.walls ? 90.0 : 180.0;
         const int ri = (int)o.rings.size();
         std::map<int, int> per;   // flat -> its outline edges on the hole
         for (int fi = 0; fi < (int)o.flats.size(); fi++)
         {
            Flat &fl = o.flats[fi];
            for (size_t i = 0; i < fl.outline.size(); i++)
            {
               bool on = true;
               for (const int v : fl.outline[i])
               {
                  const V3 &p = o.vtx[v];
                  const double b = FitBand(std::max(MaxAbs(p), MaxAbs(H.c))), rho = std::hypot(p.x - H.c.x, p.y - H.c.y);
                  on &= std::abs(p.z - H.c.z) <= b && rho >= H.r - b && rho <= H.R + b;
               }
               if (on)
               {
                  fl.outlineRing[i] = ri;
                  per[fi]++;
                  o.holeEdges++;
               }
            }
         }
         for (const auto &[fi, k] : per)
            if (rg.flat < 0 || k > per[rg.flat])
               rg.flat = fi;
         rg.flats = (int)per.size();
         o.rings.push_back(rg);
         if (H.walls)
         {
            Cylinder cy;
            cy.u = V3(0.0, 0.0, 1.0);
            Basis(cy.u, cy.e1, cy.e2);
            cy.c = H.c - cy.u * (0.5 * H.depth);
            cy.a = H.r;
            cy.rc = H.R;
            cy.t0 = -0.5 * H.depth;
            cy.t1 = 0.5 * H.depth;
            cy.hole = (int)h;
            o.cyl.push_back(cy);
         }
      }
      // T-junctions: an open edge with another vertex of the object inside it (within the float band of its line): that face is not welded to its neighbour
      {
         std::vector<std::pair<double, int>> vx;   // open edges' vertices by x
         std::vector<std::array<int, 3>> open;     // (a, b, face)
         for (const auto &[k, fs] : edges)
            if (fs.size() == 1)
            {
               const int f = fs[0].first, e = fs[0].second;
               open.push_back({ vid[f][e], vid[f][(e + 1) % 3], f });
            }
         std::vector<char> isOpenV(o.vtx.size(), 0);
         for (const auto &e : open)
            isOpenV[e[0]] = isOpenV[e[1]] = 1;
         for (int v = 0; v < (int)o.vtx.size(); v++)
            if (isOpenV[v])
               vx.push_back({ o.vtx[v].x, v });
         std::sort(vx.begin(), vx.end());
         std::vector<char> tj(F, 0);
         for (const auto &e : open)
         {
            const V3 &A = o.vtx[e[0]], &B = o.vtx[e[1]];
            const double band = FitBand(std::max(MaxAbs(A), MaxAbs(B)));
            const double x0 = std::min(A.x, B.x) - band, x1 = std::max(A.x, B.x) + band;
            const V3 d = B - A;
            const double dd = d.Dot(d);
            if (!(dd > 0.0))
               continue;
            for (auto it = std::lower_bound(vx.begin(), vx.end(), std::make_pair(x0, -1)); it != vx.end() && it->first <= x1 && !tj[e[2]]; ++it)
            {
               const int v = it->second;
               if (v == e[0] || v == e[1])
                  continue;
               const double t = (o.vtx[v] - A).Dot(d) / dd;
               if (t <= 0.0 || t >= 1.0)
                  continue;
               if ((o.vtx[v] - (A + d * t)).Length() <= band)
                  tj[e[2]] = 1;
            }
         }
         for (int f = 0; f < F; f++)
            o.tjFaces += tj[f];
      }
      for (const Flat &fl : o.flats)
      {
         if (fl.minCreaseDeg < 10.f)
            o.pieces++;
         else
         {
            o.flatSurfaces++;
            o.flatMulti += fl.faces.size() > 1;
         }
      }
      // pass check (brief_2e a): the faces piece 3 reads with every vertex within 0.5 mm of an exact shape (its region described twice: none expected)
      const auto leftNear = [&](const auto &dist) {
         int k = 0;
         for (int f = 0; f < F; f++)
            if (o.ok[f] && o.cylOf[f] < 0)
            {
               bool within = true;
               for (const V3 *q : { &tris[f].a, &tris[f].b, &tris[f].c })
                  within = within && dist(*q) <= 0.5e-3;
               k += within;
            }
         return k;
      };
      for (const Ring &R : o.rings)
         o.left.push_back({ leftNear([&R](const V3 &q) { const V3 w = q - R.c; return std::hypot(std::hypot(w.Dot(R.e1), w.Dot(R.e2)) - R.a, w.Dot(R.n)); }), 0 });
      for (const Cylinder &C : o.cyl)
         o.left.push_back({ leftNear([&C](const V3 &q) { const V3 w = q - C.c; const double t = w.Dot(C.u); return t < C.t0 || t > C.t1 ? 1.0 : std::abs(std::hypot(w.Dot(C.e1), w.Dot(C.e2)) - C.a); }), 1 });
   }

   // ---- static features piece 1: the features of one mesh object (after BuildMesh), at load ----
   inline void FeatureBox(const Object &o, const int id, V3 &lo, V3 &hi)
   {
      const Features &ft = o.feat;
      const int R = (int)ft.regions.size(), E = (int)ft.edges.size();
      if (id < R)
      {
         lo = ft.regions[id].lo;
         hi = ft.regions[id].hi;
         if (!ft.round.empty())   // (build 3: a rounded region's box holds its surface, a hinge plate's)
         {
            const double r = ft.round[(size_t)id];
            lo = lo - V3(r, r, r);
            hi = hi + V3(r, r, r);
         }
         return;
      }
      if (id < R + E)
      {
         const V3 &a = o.vtx[ft.edges[id - R].v0], &b = o.vtx[ft.edges[id - R].v1];
         lo = V3(std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z));
         hi = V3(std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z));
         if (!ft.round.empty())   // (build 1: a rounded feature's box holds its surface)
         {
            const double r = ft.round[(size_t)id];
            lo = lo - V3(r, r, r);
            hi = hi + V3(r, r, r);
         }
         return;
      }
      if (id >= ft.CurveBase())   // surface bundle B: a curved feature's box (MarkCurveFaces)
      {
         lo = ft.curves[id - ft.CurveBase()].lo;
         hi = ft.curves[id - ft.CurveBase()].hi;
         return;
      }
      if (id >= ft.GrooveBase())   // piece 5a: a groove's held surface's box (MarkGrooveFaces)
      {
         lo = ft.grooves[id - ft.GrooveBase()].lo;
         hi = ft.grooves[id - ft.GrooveBase()].hi;
         return;
      }
      lo = hi = o.vtx[ft.corners[id - R - E]];
      if (!ft.round.empty())   // (build 1: as an edge's)
      {
         const double r = ft.round[(size_t)id];
         lo = lo - V3(r, r, r);
         hi = hi + V3(r, r, r);
      }
   }
   // piece 5a: each groove's box (its held surface: the square end's arc from rim to rim and the axis's end at len, where it leaves the top) and the floor faces it replaces: every
   // face with area whose three vertices lie within 0.1 mm of the cylinder (the strips' creases stand 20 um off it), in plan at -0.1 mm <= sp <= Lg + 0.1 mm and at most 0.1 mm over the
   // top, its centre below the top (not a top face along the rim) and its normal within 10 deg of the cylinder's there (not the square end's vertical faces)
   inline void MarkGrooveFaces(Object &o)
   {
      Features &ft = o.feat;
      o.grooveOf.assign(o.faces.size(), -1);
      constexpr double kBand = 1e-4, kCosNormal = 0.984807753;   // (cos 10 deg)
      for (int gi = 0; gi < (int)ft.grooves.size(); gi++)
      {
         GrooveFeat &g = ft.grooves[gi];
         // the box: the rim at s = 0 (where the cylinder meets the top, both sides), the bottom at s = 0, the axis's end at len (its lowest point there at or over the top)
         const V3 side = V3(-g.u.y, g.u.x, 0.0) / std::max(1e-12, std::hypot(g.u.x, g.u.y));
         const double h0 = g.a0.z - g.top, w0 = h0 < g.Rg ? std::sqrt(g.Rg * g.Rg - h0 * h0) : 0.0;
         const V3 a1 = g.a0 + g.u * g.len;
         V3 pts[5] = { V3(g.a0.x, g.a0.y, g.top) + side * w0, V3(g.a0.x, g.a0.y, g.top) - side * w0, V3(g.a0.x, g.a0.y, g.a0.z - g.Rg), V3(a1.x, a1.y, std::min(g.top, a1.z - g.Rg)), V3(a1.x, a1.y, g.top) };
         g.lo = g.hi = pts[0];
         for (const V3 &p : pts)
         {
            g.lo = V3(std::min(g.lo.x, p.x), std::min(g.lo.y, p.y), std::min(g.lo.z, p.z));
            g.hi = V3(std::max(g.hi.x, p.x), std::max(g.hi.y, p.y), std::max(g.hi.z, p.z));
         }
         g.lo = g.lo - V3(kBand, kBand, kBand);
         g.hi = g.hi + V3(kBand, kBand, kBand);
         for (int f = 0; f < (int)o.faces.size(); f++)
         {
            if (!o.ok[f] || o.grooveOf[f] >= 0)
               continue;
            const SurfaceTri &t = o.faces[f];
            bool on = true;
            for (const V3 *v : { &t.a, &t.b, &t.c })
            {
               double s, rho;
               V3 m;
               const double sp = g.PlanS(*v);   // (s in plan: brief_5a2 decision 5)
               on = on && g.Foot(*v, s, rho, m) && std::abs(rho - g.Rg) <= kBand && sp >= -kBand && sp <= g.Lg + kBand && v->z <= g.top + kBand;
            }
            const V3 cc = (t.a + t.b + t.c) / 3.0;
            double s, rho;
            V3 m;
            if (!on || !(cc.z < g.top - 1e-6) || !g.Foot(cc, s, rho, m) || std::abs(t.n.Dot(m)) < kCosNormal)
               continue;
            o.grooveOf[f] = gi;
            g.faces++;
         }
      }
   }
   // surface bundle B: a point's plan radius about c and whether its angle lies in the arc a0 .. a0 + da widened by tol (rad)
   inline bool InArc(const V3 &v, const V3 &c, const double a0, const double da, const double tol, double &rho)
   {
      const double dx = v.x - c.x, dy = v.y - c.y;
      rho = std::sqrt(dx * dx + dy * dy);
      return da >= 6.283185307179586 - 1e-12 || RubberContact::CurveAngOff(std::atan2(dy, dx), a0 - tol) <= da + 2.0 * tol;
   }
   // surface bundle B (lead decisions D3, B-a): each rim's features (RubberContact::CurveShape, ids after the grooves; RimIn) and the faces its wall replaces, which leave the regions
   // (Object::grooveOf, as a groove's floor face): vertical (|n z| < 0.1), every vertex within 0.1 mm of the wall's band (plan radius a .. the polygon's vertex radius, in the arc's
   // angles, between the wall's bottom and the top), its centre below the top. Before BuildFeatures (the tree holds every feature)
   template <class Emit> inline bool ArcFit(const std::function<bool(double, V3 &)> &onCurve, const double t0, const double t1, const V3 &A, const V3 &B, const int depth, Emit &emit);
   // a curved feature in a frame (c, u, e1, e2), radius a, arc a0 .. a0 + da (brief_dedup3 row 11: the cuts' in the world frame, MarkCurveFaces; a read author shape's in its
   // own, FindMeshShapes' build): CurveIn its kind; CircleIn a circle edge (kind 0) with its sides (sr, sz, nr, nz); PutCurve adds it with its rim (-1 none)
   inline RubberContact::CurveShape CurveIn(const int kind, const V3 &c, const V3 &u, const V3 &e1, const V3 &e2, const double a, const double a0, const double da)
   {
      RubberContact::CurveShape s;
      s.kind = kind;
      s.c = c;
      s.u = u;
      s.e1 = e1;
      s.e2 = e2;
      s.a = a;
      s.a0 = a0;
      s.da = da;
      return s;
   }
   inline RubberContact::CurveShape CircleIn(const V3 &c, const V3 &u, const V3 &e1, const V3 &e2, const double a, const double rPoly, const double a0, const double da,
                                             std::initializer_list<std::array<double, 4>> sides)
   {
      RubberContact::CurveShape s = CurveIn(0, c, u, e1, e2, a, a0, da);
      s.rPoly = rPoly;
      for (const auto &sd : sides)
      {
         s.sr[s.nSide] = sd[0];
         s.sz[s.nSide] = sd[1];
         s.nr[s.nSide] = sd[2];
         s.nz[s.nSide] = sd[3];
         s.nSide++;
      }
      return s;
   }
   inline int PutCurve(Features &ft, const RubberContact::CurveShape &s, const int ri)
   {
      ft.curves.push_back(s);
      RubberContact::CurveSetEnds(ft.curves.back());   // (brief_noang: the arc's ends as unit vectors, once, here where every curved feature enters its table after its a0 / da are final)
      ft.curveRim.push_back(ri);
      return (int)ft.curves.size() - 1;
   }
   inline void MarkCurveFaces(Object &o)
   {
      using RubberContact::CurveShape;
      Features &ft = o.feat;
      constexpr double kBand = 1e-4, k2Pi = 6.283185307179586;
      ft.curves.clear();
      ft.curveRim.clear();
      if (o.grooveOf.size() != o.faces.size())
         o.grooveOf.assign(o.faces.size(), -1);
      const auto box = [&](CurveShape &s, const double zlo, const double zhi) {
         s.lo = V3(s.c.x - s.a - kBand, s.c.y - s.a - kBand, zlo - kBand);
         s.hi = V3(s.c.x + s.a + kBand, s.c.y + s.a + kBand, zhi + kBand);
      };
      const auto put = [&](CurveShape &s, const int ri) { return PutCurve(ft, s, ri); };
      const V3 kUp(0.0, 0.0, 1.0), kX(1.0, 0.0, 0.0), kY(0.0, 1.0, 0.0);   // (the cuts' world frame)
      // a circle edge at height z, radius a (its polygon's rPoly), the rim's angles; sides (sr, sz) with face normals (nr, nz)
      const auto circleR = [&](const RimIn &m, const double z, const double a, const double rPoly, std::initializer_list<std::array<double, 4>> sides) {
         CurveShape s = CircleIn(V3(m.c.x, m.c.y, z), kUp, kX, kY, a, rPoly, m.a0, m.da, sides);
         box(s, z, z);
         return s;
      };
      const auto circle = [&](const RimIn &m, const double z, std::initializer_list<std::array<double, 4>> sides) { return circleR(m, z, m.r, m.rPoly, sides); };
      const auto wall = [&](const RimIn &m, const double a, const double z0, const double z1) {   // the concave vertical cylinder from z0 to z1
         CurveShape w = CurveIn(1, V3(m.c.x, m.c.y, z1), kUp, kX, kY, a, m.a0, m.da);
         w.z0 = z0;
         w.z1 = z1;
         box(w, z0, z1);
         return w;
      };
      // the faces an exact surface replaces: vertical (|n z| < 0.1) or not as asked, its centre below z1, every vertex in the band (plan radius rLo .. rHi, the rim's angles, z0 .. z1,
      // each widened by 0.1 mm)
      const auto mark = [&](RimIn &m, const int ci, const double rLo, const double rHi, const double z0, const double z1, const bool vertical) {
         const double tol = kBand / std::max(rLo, 1e-3);
         for (int f = 0; f < (int)o.faces.size(); f++)
         {
            if (!o.ok[f] || o.grooveOf[f] >= 0)
               continue;
            const SurfaceTri &t = o.faces[f];
            if ((std::abs(t.n.z) < 0.1) != vertical || !((t.a.z + t.b.z + t.c.z) / 3.0 < z1 - 1e-6))
               continue;
            bool on = true;
            for (const V3 *v : { &t.a, &t.b, &t.c })
            {
               double rho;
               on = on && InArc(*v, m.c, m.a0, m.da, tol, rho) && rho >= rLo - kBand && rho <= rHi + kBand && v->z >= z0 - kBand && v->z <= z1 + kBand;
            }
            if (on)
            {
               o.grooveOf[f] = (int)ft.grooves.size() + ci;
               m.faces++;
            }
         }
      };
      for (int ri = 0; ri < (int)ft.rims.size(); ri++)
      {
         RimIn &m = ft.rims[ri];
         const double top = m.c.z;
         const bool walls = m.walls && m.bottom < top;
         if (m.kind == 2)   // brief_ring2 K: a chamfer: the outer rim (the top outside, the cone inside), the cone, the inner rim (the cone above, a wall below where cut), the wall, its bottom rim
         {
            const double z0 = top - m.depth, gr = m.r - m.ri, gz = m.depth, gl = std::sqrt(gr * gr + gz * gz), riPoly = m.ri * m.rPoly / m.r;
            CurveShape e = circleR(m, top, m.r, m.rPoly, { { 1.0, 0.0, 0.0, 1.0 }, { -gr / gl, -gz / gl, -gz / gl, gr / gl } });
            put(e, ri);
            CurveShape k;
            k.kind = 2;
            k.c = V3(m.c.x, m.c.y, top);
            k.a = m.r;
            k.ai = m.ri;
            k.a0 = 0.0;
            k.da = k2Pi;
            k.z0 = z0;
            k.z1 = top;
            k.rPoly = m.rPoly;
            box(k, z0, top);
            mark(m, put(k, ri), m.ri, m.rPoly, z0, top, false);
            const bool wl = m.walls && m.bottom < z0;
            CurveShape in = wl ? circleR(m, z0, m.ri, riPoly, { { gr / gl, gz / gl, -gz / gl, gr / gl }, { 0.0, -1.0, -1.0, 0.0 } })
                               : circleR(m, z0, m.ri, riPoly, { { gr / gl, gz / gl, -gz / gl, gr / gl } });
            in.regionOut = 0;   // (no region's outline on it: the cone and the wall are curved features)
            put(in, ri);
            if (wl)
            {
               CurveShape w = wall(m, m.ri, m.bottom, z0);
               mark(m, put(w, ri), m.ri, riPoly, m.bottom, z0, true);
               CurveShape b = circleR(m, m.bottom, m.ri, riPoly, { { 0.0, 1.0, -1.0, 0.0 } });
               put(b, ri);
            }
            continue;
         }
         // its top rim: the top outside it (+e_rho, normal +z), a wall below where cut (-z, normal -e_rho); brief_ring2 L1: an arc of a rim loop: the loop's
         if (!m.inLoop)
         {
            CurveShape e = walls ? circle(m, top, { { 1.0, 0.0, 0.0, 1.0 }, { 0.0, -1.0, -1.0, 0.0 } }) : circle(m, top, { { 1.0, 0.0, 0.0, 1.0 } });
            put(e, ri);
         }
         if (!walls)
            continue;
         CurveShape w = wall(m, m.r, m.bottom, top);   // the wall: the concave vertical cylinder from the bottom to the top
         mark(m, put(w, ri), m.r, m.rPoly, m.bottom, top, true);
         if (!m.loopBottom)
         {
            CurveShape b = circle(m, m.bottom, { { 0.0, 1.0, -1.0, 0.0 } });   // the wall's bottom rim: the wall above it (+z, normal -e_rho)
            put(b, ri);
         }
      }
      // brief_ring2 L1: each rim loop (LoopIn): its segments in the top plane, the parabola pieces as circle arcs (ArcFit; a piece it cannot fit within 2 um: 64 chords, counted);
      // each segment's sides: the top (out, normal z), below it the wall (where cut), the ramp's V floor (floored: fixed at each arc's middle, as part G2's chain arcs) or none
      for (int li = 0; li < (int)ft.loops.size(); li++)
      {
         using RubberContact::LoopSeg;
         LoopIn &m = ft.loops[li];
         const bool walls = m.walls && m.bottom < m.top;
         auto lp = std::make_shared<RubberContact::RimLoop>();
         RubberContact::RimLoop &L = *lp;
         L.z = m.top;
         m.segArc.clear();
         bool floored = false;
         const auto sideTop = [](LoopSeg &g) {
            g.nSide = 0;
            g.sr[0] = 1.0;
            g.sz[0] = 0.0;
            g.nr[0] = 0.0;
            g.nz[0] = 1.0;
            g.nSide = 1;
         };
         const auto sideWall = [walls](LoopSeg &g) {
            if (!walls)
               return;
            g.sr[g.nSide] = 0.0;
            g.sz[g.nSide] = -1.0;
            g.nr[g.nSide] = -1.0;
            g.nz[g.nSide] = 0.0;
            g.nSide++;
         };
         const auto addArc = [&](const V3 &C, const double r, const V3 &A, const V3 &M, const V3 &B, const char arc) -> LoopSeg & {
            LoopSeg g;
            g.kind = 1;
            g.cc = V3(C.x, C.y, m.top);
            g.r = r;
            const double aA = std::atan2(A.y - C.y, A.x - C.x), aM = std::atan2(M.y - C.y, M.x - C.x), aB = std::atan2(B.y - C.y, B.x - C.x);
            const double dAB = RubberContact::CurveAngOff(aB, aA), dAM = RubberContact::CurveAngOff(aM, aA);
            g.a0 = aA;
            g.da = dAM <= dAB ? dAB : -(k2Pi - dAB);
            g.len = std::abs(g.da) * r;
            sideTop(g);
            L.seg.push_back(g);
            m.segArc.push_back(arc);
            return L.seg.back();
         };
         const auto addLine = [&](const V3 &A, const V3 &B) -> LoopSeg * {
            LoopSeg g;
            g.kind = 0;
            g.p0 = V3(A.x, A.y, m.top);
            const V3 d(B.x - A.x, B.y - A.y, 0.0);
            g.len = d.Length();
            if (!(g.len > 0.0))
               return nullptr;
            g.t = d / g.len;
            sideTop(g);
            L.seg.push_back(g);
            m.segArc.push_back(0);
            return &L.seg.back();
         };
         for (const LoopIn::Seg &d : m.seg)
         {
            if (d.kind == 0)
            {
               if (LoopSeg *g = addLine(V3(d.x0, d.y0, m.top), V3(d.x1, d.y1, m.top)))
               {
                  sideWall(*g);
                  m.lines++;
               }
               continue;
            }
            if (d.kind == 1)
            {
               LoopSeg g;
               g.kind = 1;
               g.cc = V3(d.cx, d.cy, m.top);
               g.r = d.r;
               g.a0 = d.a0;
               g.da = d.da;
               g.len = std::abs(d.da) * d.r;
               if (!(g.len > 0.0))
                  continue;
               sideTop(g);
               sideWall(g);
               L.seg.push_back(g);
               m.segArc.push_back(1);
               m.arcs++;
               continue;
            }
            // a slot ramp's parabola piece: u = L - w^2 / (2 U1) in the end's frame, w from w0 to w1
            floored = floored || d.floored;
            const V3 ce(d.cx, d.cy, m.top), lv(d.lx, d.ly, 0.0), pv(d.px, d.py, 0.0);
            const std::function<bool(double, V3 &)> onCurve = [&](const double t, V3 &x) {
               const double w = d.w0 + (d.w1 - d.w0) * t;
               x = ce + lv * (d.L - w * w / (2.0 * d.U1)) + pv * w;
               return true;
            };
            const auto lower = [&](LoopSeg &g, const V3 &M) {   // its lower side at M: the V floor (floored) or the wall
               if (!d.floored)
               {
                  sideWall(g);
                  return;
               }
               const double uM = (M - ce).Dot(lv), wM = (M - ce).Dot(pv), dep = d.dF * (d.L - uM) / (d.L - d.ua);
               V3 q, tg;
               RubberContact::LoopSegAt(g, m.top, 0.5 * g.len, q, tg);
               V3 fd = pv * -wM + V3(0.0, 0.0, -dep);
               fd = fd - tg * fd.Dot(tg);
               const double fl = fd.Length();
               if (!(fl > 0.0))
                  return;
               fd = fd / fl;
               V3 fn = tg.Cross(fd);
               if (fn.z < 0.0)
                  fn = fn * -1.0;
               const V3 out = RubberContact::LoopOut(tg);
               g.sr[g.nSide] = fd.Dot(out);
               g.sz[g.nSide] = fd.z;
               g.nr[g.nSide] = fn.Dot(out);
               g.nz[g.nSide] = fn.z;
               g.nSide++;
            };
            V3 A, B;
            onCurve(0.0, A);
            onCurve(1.0, B);
            const size_t n0 = L.seg.size();
            const auto emit = [&](double, double, const V3 &Ae, const V3 &Me, const V3 &, const V3 &, const V3 &Be, const V3 &C, const double r) -> bool {
               lower(addArc(C, r, Ae, Me, Be, 0), Me);
               m.chained++;
               return true;
            };
            if (!ArcFit(onCurve, 0.0, 1.0, A, B, 0, emit))
            {
               L.seg.resize(n0);
               m.segArc.resize(n0);
               m.chainFail++;
               V3 P = A;
               for (int k = 1; k <= 64; k++)
               {
                  V3 Q;
                  onCurve(k / 64.0, Q);
                  if (LoopSeg *g = addLine(P, Q))
                     lower(*g, (P + Q) * 0.5);
                  P = Q;
               }
            }
         }
         if (L.seg.empty())
            continue;
         double sAcc = 0.0;
         L.x0 = L.y0 = INFINITY;
         L.x1 = L.y1 = -INFINITY;
         for (LoopSeg &g : L.seg)
         {
            g.s0 = sAcc;
            sAcc += g.len;
            for (int k = 0; k <= 16; k++)   // (its plan box: points along it)
            {
               V3 q, tg;
               RubberContact::LoopSegAt(g, L.z, g.len * k / 16.0, q, tg);
               L.x0 = std::min(L.x0, q.x);
               L.y0 = std::min(L.y0, q.y);
               L.x1 = std::max(L.x1, q.x);
               L.y1 = std::max(L.y1, q.y);
            }
         }
         L.len = sAcc;
         // the band: the cut's polygon's largest plan distance from the loop (its sides at 8 points each), and 1 um
         double band = 0.0;
         const size_t np = m.poly.size() / 2;
         for (size_t k = 0; k < np; k++)
         {
            const V3 a(m.poly[2 * k], m.poly[2 * k + 1], L.z), b(m.poly[2 * ((k + 1) % np)], m.poly[2 * ((k + 1) % np) + 1], L.z);
            for (int j = 0; j < 8; j++)
            {
               const V3 p = a + (b - a) * (j / 8.0);
               double u;
               V3 q, tg;
               if (RubberContact::LoopNearest(L, p, u, q, tg) >= 0)
                  band = std::max(band, (p - q).Length());
            }
         }
         L.band = band + 1e-6;
         m.band = L.band;
         CurveShape cs;
         cs.kind = 4;
         cs.c = V3(0.5 * (L.x0 + L.x1), 0.5 * (L.y0 + L.y1), L.z);
         cs.lo = V3(L.x0 - kBand, L.y0 - kBand, L.z - kBand);
         cs.hi = V3(L.x1 + kBand, L.y1 + kBand, L.z + kBand);
         cs.loop = lp;
         m.topCurve = put(cs, -2 - li);
         if (walls && !floored)   // its bottom loop: the wall above it (+z, normal -out)
         {
            auto bp = std::make_shared<RubberContact::RimLoop>(L);
            bp->z = m.bottom;
            for (LoopSeg &g : bp->seg)
            {
               g.p0.z = g.cc.z = m.bottom;
               g.nSide = 1;
               g.sr[0] = 0.0;
               g.sz[0] = 1.0;
               g.nr[0] = -1.0;
               g.nz[0] = 0.0;
            }
            CurveShape cb = cs;
            cb.c.z = m.bottom;
            cb.lo.z = m.bottom - kBand;
            cb.hi.z = m.bottom + kBand;
            cb.loop = bp;
            m.botCurve = put(cb, -2 - li);
         }
      }
   }
   // surface bundle B: a vertex of the cut's polygon on rim m (its top rim, the wall's bottom rim): within 0.1 mm of the polygon's vertex band (plan radius a .. rPoly, the arc's
   // angles) at that height
   inline bool OnRim(const RimIn &m, const V3 &v)
   {
      constexpr double kBand = 1e-4;
      double rho;
      if (m.kind == 2)   // brief_ring2 K: a chamfer: its outer rim at the top, its inner rim at the cone's depth, the walls' bottom at the inner radius (the inner polygon's vertex radius)
      {
         if (!InArc(v, m.c, m.a0, m.da, kBand / std::max(m.ri, 1e-3), rho))
            return false;
         const double z0 = m.c.z - m.depth, riPoly = m.ri * m.rPoly / m.r;
         const auto in = [&](const double lo, const double hi) { return rho >= lo - kBand && rho <= hi + kBand; };
         return (std::abs(v.z - m.c.z) <= kBand && in(m.r, m.rPoly)) || (std::abs(v.z - z0) <= kBand && in(m.ri, riPoly))
                || (m.walls && std::abs(v.z - m.bottom) <= kBand && in(m.ri, riPoly));
      }
      if (!InArc(v, m.c, m.a0, m.da, kBand / std::max(m.r, 1e-3), rho) || rho < m.r - kBand || rho > m.rPoly + kBand)
         return false;
      return std::abs(v.z - m.c.z) <= kBand || (m.walls && std::abs(v.z - m.bottom) <= kBand);
   }
   // a small dense least-squares solve (normal equations, Gaussian elimination with pivoting): false when singular
   inline bool SolveN(std::vector<std::vector<double>> A, std::vector<double> b, std::vector<double> &x)
   {
      const int n = (int)b.size();
      for (int i = 0; i < n; i++)
      {
         int pv = i;
         for (int r = i + 1; r < n; r++)
            if (std::abs(A[r][i]) > std::abs(A[pv][i]))
               pv = r;
         if (!(std::abs(A[pv][i]) > 1e-300))
            return false;
         std::swap(A[i], A[pv]);
         std::swap(b[i], b[pv]);
         for (int r = i + 1; r < n; r++)
         {
            const double f = A[r][i] / A[i][i];
            for (int k = i; k < n; k++)
               A[r][k] -= f * A[i][k];
            b[r] -= f * b[i];
         }
      }
      x.assign(n, 0.0);
      for (int i = n - 1; i >= 0; i--)
      {
         double s = b[i];
         for (int k = i + 1; k < n; k++)
            s -= A[i][k] * x[k];
         x[i] = s / A[i][i];
      }
      return true;
   }
   // the arc fit (brief_ring2 L1's slot ramp, ChainLoopArcs): the curve onCurve over [t0, t1] from A to B as circle arcs, each through its
   // piece's ends and middle point, split in halves until the curve's quarter points lie within 2 um of the arc (depth 6 at most: else false); emit(t0, t1, A, M, Q1, Q3, B, C, r)
   // per arc in order (false: stop)
   template <class Emit> inline bool ArcFit(const std::function<bool(double, V3 &)> &onCurve, const double t0, const double t1, const V3 &A, const V3 &B, const int depth, Emit &emit)
   {
      constexpr double kTol = 2e-6;
      V3 M, Q1, Q3;
      if (!onCurve(0.5 * (t0 + t1), M) || !onCurve(0.75 * t0 + 0.25 * t1, Q1) || !onCurve(0.25 * t0 + 0.75 * t1, Q3))
         return false;
      const V3 a = A - B, b = M - B, axb = a.Cross(b);
      const double den = 2.0 * axb.Dot(axb);
      bool fits = den > 0.0;
      V3 C;
      double r = 0.0;
      if (fits)
      {
         C = B + (b * a.Dot(a) - a * b.Dot(b)).Cross(axb) / den;
         r = (A - C).Length();
         fits = r < 1e3 && std::abs((Q1 - C).Length() - r) <= kTol && std::abs((Q3 - C).Length() - r) <= kTol;
      }
      if (!fits)
      {
         if (depth >= 6)
            return false;
         return ArcFit(onCurve, t0, 0.5 * (t0 + t1), A, M, depth + 1, emit) && ArcFit(onCurve, 0.5 * (t0 + t1), t1, M, B, depth + 1, emit);
      }
      return emit(t0, t1, A, M, Q1, Q3, B, C, r);
   }
   // author shapes P1a (StaticSurfaceDesign 12.4 a-e, 12.5 P1; runs/2026-12-09-author-curves/brief_p1a.md; [Contact] mesh_curves): the cylinders and cones an author's faces
   // draw, found at load on each static mesh (after the groove's and the rims' faces are taken, before the regions). Built and logged only: nothing reads them.
   // a. candidates: faces joined across folds of one sign, each at most 22.5 deg (16 sides or more), neighbouring curvatures (fold / centroid distance) within 1.5x of the step
   //    before, at least 3 such folds; a fold whose far vertex lies within FitBand of the face's plane is flat (no sign, joins, carries the curvature)
   // b. type from the faces' area-weighted normal covariance: the axis u its least eigenvector (the direction the normals' spread leaves out); the normals make one angle with u
   //    (each within its face's angle band FitBand / its smallest height, P1h, else neither); a cylinder when every normal is perpendicular to u within that band, else a cone
   // c. size from the face planes (each plane touches the shape along its middle line), least squares: a cylinder's axis point and radius, a cone's apex (half-angle from the normals)
   // d. accept: every plane at the shape within FitBand (its signed distance at the face's own middle-line point on the shape, P1f); every normal equal to the shape's at the face's middle line within FitBand / its smallest height (P1g); every vertex off the shape by
   //    its face's own sagitta within FitBand. First failing check (and its worst size) noted per rejected group
   // e. bounds: the length along the axis and the arc the faces span
   // one candidate group's fit and checks (b-e); false: not a shape, rj its first failing check
   inline bool FitMeshShape(const Object &o, const std::vector<int> &g, const std::vector<V3> &nw, const std::vector<double> &area, MeshShape &sh, ShapeReject &rj)
   {
      constexpr double k2Pi = 6.283185307179586;
      rj.faces = (int)g.size();
      double W = 0.0;
      V3 nb;
      for (const int f : g)
      {
         W += area[f];
         nb = nb + nw[f] * area[f];
      }
      nb = nb / W;
      double C[3][3] = {};
      for (const int f : g)
      {
         const V3 d = nw[f] - nb;
         const double w[3] = { d.x, d.y, d.z };
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               C[i][j] += area[f] * w[i] * w[j];
      }
      double val[3];
      V3 vec[3];
      if (!Eig3(C, val, vec))
      {
         rj.check = 1;
         rj.size = -1.0;
         return false;
      }
      V3 u = vec[0];
      double c = nb.Dot(u);
      if (c < 0.0)
      {
         u = u * -1.0;
         c = -c;
      }
      // per face: its float band (FitBand at its vertices' size); P1g (12.4 d): and its smallest height h = 2 area / longest edge, the type and normal checks' lever (a vertex
      // moved by FitBand tilts the normal by at most FitBand / h); P1h: the shape keeps the smallest (the end check's lever). A face whose normal lies along u: no shape
      const size_t n = g.size();
      std::vector<double> band(n), hmin(n);
      sh.hMin = 1e300;
      for (size_t i = 0; i < n; i++)
      {
         const auto &t = o.tri[g[i]];
         band[i] = FitBand(std::max({ MaxAbs(o.vtx[t[0]]), MaxAbs(o.vtx[t[1]]), MaxAbs(o.vtx[t[2]]) }));
         const V3 ea = o.vtx[t[1]] - o.vtx[t[0]], eb = o.vtx[t[2]] - o.vtx[t[1]], ec = o.vtx[t[0]] - o.vtx[t[2]];
         hmin[i] = std::max(ea.Cross(ec).Length() / std::max({ ea.Length(), eb.Length(), ec.Length(), 1e-300 }), 1e-300);
         sh.hMin = std::min(sh.hMin, hmin[i]);
         if (!(u.Cross(nw[g[i]]).Length() > 0.0))
         {
            rj.check = 1;
            rj.size = -1.0;
            return false;
         }
      }
      // b: the normals make one angle with u; a cylinder when that angle is 90 deg within every face's band
      bool cyl = true;
      double typeWorst = 0.0;
      // P1h (12.4 b): each face's angle band FitBand / its smallest height, as the normal check (a vertex moved by FitBand tilts the normal by at most that)
      for (size_t i = 0; i < n; i++)
      {
         const double nu = nw[g[i]].Dot(u), ab = band[i] / hmin[i];
         typeWorst = std::max(typeWorst, std::abs(nu - c) / ab);
         cyl = cyl && std::abs(nu) <= ab;
      }
      if (!cyl && typeWorst > 1.0)
      {
         rj.check = 1;
         rj.size = typeWorst;
         return false;
      }
      V3 e1, e2;
      Basis(u, e1, e2);
      sh.type = cyl ? 1 : 2;
      sh.u = u;
      sh.e1 = e1;
      sh.e2 = e2;
      sh.faces = g;
      // c: size from the face planes n.x = d
      double M[3][3] = {}, b[3] = {}, x[3];
      std::vector<double> dpl(n);
      V3 g0;   // the group's area centroid: the cylinder's planes taken about it (a far origin would carry each normal's float error over its distance)
      for (size_t i = 0; i < n; i++)
      {
         const auto &t = o.tri[g[i]];
         g0 = g0 + (o.vtx[t[0]] + o.vtx[t[1]] + o.vtx[t[2]]) * (area[g[i]] / (3.0 * W));
      }
      for (size_t i = 0; i < n; i++)
      {
         const auto &t = o.tri[g[i]];
         const V3 &nn = nw[g[i]];
         dpl[i] = nn.Dot((o.vtx[t[0]] + o.vtx[t[1]] + o.vtx[t[2]]) / 3.0 - (cyl ? g0 : V3()));
         const double row[3] = { cyl ? nn.Dot(e1) : nn.x, cyl ? nn.Dot(e2) : nn.y, cyl ? 1.0 : nn.z };   // cylinder: n.a + rho = d (a in the plane across u); cone: n.p = d (apex p)
         for (int r = 0; r < 3; r++)
         {
            for (int s = 0; s < 3; s++)
               M[r][s] += row[r] * row[s];
            b[r] += row[r] * dpl[i];
         }
      }
      if (!Solve3(M, b, x))
      {
         rj.check = 1;
         rj.size = -2.0;
         return false;
      }
      double rho = 0.0, sa = 0.0, ca = 1.0;
      if (cyl)
      {
         sh.p = g0 + e1 * x[0] + e2 * x[1];
         rho = x[2];
         sh.r = std::abs(rho);
         sh.alpha = 0.0;
      }
      else
      {
         sh.p = V3(x[0], x[1], x[2]);
         sa = std::min(c, 1.0);
         ca = std::sqrt(std::max(0.0, 1.0 - sa * sa));
         sh.alpha = std::asin(sa);
      }
      sh.tC = (g0 - sh.p).Dot(u);   // P1k (brief_pivot.md 1): the axis's pivot, the faces' area centroid along u (a cylinder's sh.p lies there: 0; a cone's apex does not)
      // the normals' side: s = +1 when they point away from the axis
      double sideSum = 0.0;
      for (size_t i = 0; i < n; i++)
      {
         const auto &t = o.tri[g[i]];
         const V3 w = (o.vtx[t[0]] + o.vtx[t[1]] + o.vtx[t[2]]) / 3.0 - sh.p, rad = w - u * w.Dot(u);
         sideSum += area[g[i]] * nw[g[i]].Dot(rad);
      }
      const double side = sideSum >= 0.0 ? 1.0 : -1.0;
      sh.side = side;
      // d: the three checks over every face; e: bounds. P1j (12.4 d, brief_levers.md 2): the fitted axis u is known to about the faces' worst angle band tiltU = max FitBand / h
      // (the normal check's), and it turns about where the faces pin it, their area centroid along u (P1k: sh.tC, not a cone's apex), so a face's plane and a vertex at axial
      // distance |t - tC| from it each get FitBand + tiltU |t - tC|
      double tiltU = 0.0;
      for (size_t i = 0; i < n; i++)
         tiltU = std::max(tiltU, band[i] / hmin[i]);
      double wPlane = 0.0, wNormal = 0.0, wVertex = 0.0, pPlane = 0.0, pNormal = 0.0, pVertex = 0.0;
      double t0 = 1e300, t1 = -1e300;
      std::vector<std::pair<double, double>> iv;   // per face: its arc (start in [0, 2 pi), length)
      iv.reserve(n);
      for (size_t i = 0; i < n; i++)
      {
         const auto &t = o.tri[g[i]];
         const V3 &nn = nw[g[i]];
         const V3 nr = nn - u * nn.Dot(u);
         const double phiRef = std::atan2(side * nr.Dot(e2), side * nr.Dot(e1));
         double dl = 1e300, dh = -1e300, phi[3], rv[3], tv[3];
         for (int k = 0; k < 3; k++)
         {
            const V3 w = o.vtx[t[k]] - sh.p;
            tv[k] = w.Dot(u);
            const V3 rad = w - u * tv[k];
            rv[k] = rad.Length();
            phi[k] = std::remainder(std::atan2(rad.Dot(e2), rad.Dot(e1)) - phiRef, k2Pi);
            dl = std::min(dl, phi[k]);
            dh = std::max(dh, phi[k]);
            t0 = std::min(t0, tv[k]);
            t1 = std::max(t1, tv[k]);
         }
         const double phiM = phiRef + 0.5 * (dl + dh), tc = (tv[0] + tv[1] + tv[2]) / 3.0;
         const V3 radM = e1 * std::cos(phiM) + e2 * std::sin(phiM);
         // P1f (12.4 d, user 2026-12-10): the plane's signed distance at the face's own middle-line point q on the shape (azimuth phiM, the face's height tc), never at the
         // axis: q and the centroid cf share the height and lie on the same tangent plane, so cf - q runs across the face (at most about half its width), and a normal's
         // float error (about FitBand / width) moves the plane there by about half a vertex's rounding, not by r / face length (cupfit.md: 9-41x on the kicker cup cones)
         const V3 cf = (o.vtx[t[0]] + o.vtx[t[1]] + o.vtx[t[2]]) / 3.0, q = sh.p + u * tc + radM * (cyl ? sh.r : std::abs(tc) * sa / std::max(ca, 1e-300));
         const double resP = side * nn.Dot(cf - q);
         wPlane = std::max(wPlane, std::abs(resP) / (band[i] + tiltU * std::abs(tc - sh.tC)));
         pPlane = std::max(pPlane, std::abs(resP));
         const V3 ns = cyl ? radM * side : (radM * ca - u * (sa * (tc >= 0.0 ? 1.0 : -1.0))) * side;
         const double ang = std::atan2(nn.Cross(ns).Length(), nn.Dot(ns));
         wNormal = std::max(wNormal, ang / (band[i] / hmin[i]));
         pNormal = std::max(pNormal, ang);
         for (int k = 0; k < 3; k++)
         {
            const double rt = cyl ? sh.r : std::abs(tv[k]) * sa / std::max(ca, 1e-300), dlt = phi[k] - 0.5 * (dl + dh);
            const double resV = (rv[k] - rt / std::cos(dlt)) * ca;
            wVertex = std::max(wVertex, std::abs(resV) / (band[i] + tiltU * std::abs(tv[k] - sh.tC)));
            pVertex = std::max(pVertex, std::abs(resV));
         }
         double st = std::fmod(phiRef + dl, k2Pi);
         if (st < 0.0)
            st += k2Pi;
         iv.emplace_back(st, dh - dl);
      }
      sh.worstPlane = wPlane;
      sh.worstNormal = wNormal;
      sh.worstVertex = wVertex;
      sh.plane = pPlane;
      sh.normal = pNormal;
      sh.vertex = pVertex;
      sh.t0 = t0;
      sh.t1 = t1;
      if (!cyl)
         sh.r = std::abs(0.5 * (t0 + t1)) * sa / std::max(ca, 1e-300);   // a cone: its radius at the faces' mid-length
      std::sort(iv.begin(), iv.end());
      double end = iv[0].first + iv[0].second, gap = 0.0;
      sh.a0 = iv[0].first;
      for (size_t i = 1; i < iv.size(); i++)
      {
         if (iv[i].first - end > gap)
         {
            gap = iv[i].first - end;
            sh.a0 = iv[i].first;   // (the arc starts after its largest gap)
         }
         end = std::max(end, iv[i].first + iv[i].second);
      }
      if (iv[0].first + k2Pi - end > gap)
      {
         gap = iv[0].first + k2Pi - end;
         sh.a0 = iv[0].first;
      }
      sh.arc = std::clamp(k2Pi - gap, 0.0, k2Pi);
      rj.check = wPlane > 1.0 ? 2 : wNormal > 1.0 ? 3 : wVertex > 1.0 ? 4 : 0;
      rj.size = rj.check == 2 ? wPlane : rj.check == 3 ? wNormal : wVertex;
      rj.type = sh.type;
      return rj.check == 0 && std::isfinite(wPlane + wNormal + wVertex);
   }
   inline void FindMeshShapes(Object &o)
   {
      o.meshShapes.clear();
      o.shapeRejects.clear();
      o.shapeGroups = 0;
      const int nf = (int)o.tri.size();
      if (nf < 4 || (int)o.ok.size() != nf)
         return;
      constexpr double kFoldMax = 0.39269908169872414;   // 22.5 deg: a curve of 16 sides or more (user 2026-12-09)
      std::vector<char> cand(nf, 0);
      std::vector<V3> nw(nf), cen(nf);
      std::vector<double> area(nf, 0.0), mf(nf, 0.0);
      for (int f = 0; f < nf; f++)
      {
         const auto &t = o.tri[f];
         cand[f] = o.ok[f] && ((int)o.grooveOf.size() != nf || o.grooveOf[f] < 0) && ((int)o.cylOf.size() != nf || o.cylOf[f] < 0);
         if (!cand[f])
            continue;
         if (!o.faces[f].area)
         {
            cand[f] = 0;
            continue;
         }
         const V3 &A = o.vtx[t[0]], &B = o.vtx[t[1]], &Cc = o.vtx[t[2]];
         nw[f] = o.faces[f].n;   // the winding's normal (MakeSurfaceTri; a fold's sign needs one orientation; faces wound against their neighbour are not joined)
         area[f] = 0.5 * (B - A).Cross(Cc - A).Length();

         cen[f] = (A + B + Cc) / 3.0;
         mf[f] = std::max({ MaxAbs(A), MaxAbs(B), MaxAbs(Cc) });
      }
      // edges: (welded a < b) -> the candidate faces on it (BuildEdgeMap); the faces' pairing and each shared edge's fold from LinkFaces (nb, fold: 0 flat by FlatHeight's band
      // at both faces, 1 / -1 the other face's third vertex above / below this face's plane, 2 degenerate; brief_dedup3 row 5); on top: both faces candidates, wound with
      // each other, folded at most kFoldMax
      EdgeMap em;
      BuildEdgeMap(o.tri, [&cand](const int f) { return cand[f] != 0; }, em);
      std::vector<std::array<int, 3>> nbL;
      std::vector<std::array<int8_t, 3>> foldL;
      RubberContact::LinkFaces(o.faces, o.tri, nbL, foldL);
      struct Adj { int g; int sign; double fold, k; };
      std::vector<std::vector<Adj>> adj(nf);
      for (const auto &[key, e] : em)
      {
         if (e.size() != 2)
            continue;
         const int f = e[0].first, g = e[1].first, ef = e[0].second, eg = e[1].second;
         const int a = (int)(key >> 32), b = (int)(key & 0xffffffffu);
         if (nbL[f][ef] != g || nbL[g][eg] != f || o.tri[f][ef] != o.tri[g][(eg + 1) % 3])   // not LinkFaces' pair, or wound against each other
            continue;
         const double fold = std::atan2(nw[f].Cross(nw[g]).Length(), nw[f].Dot(nw[g]));
         if (!(fold <= kFoldMax) || foldL[f][ef] == 2)
            continue;
         const bool flat = foldL[f][ef] == 0;
         const int s = flat ? 0 : foldL[f][ef] < 0 ? 1 : -1;   // +1 convex (the next face falls away behind the normal), -1 concave
         // curvature across the edge: the fold over the centroids' spacing across it (each face's height over the edge / 3); the spacing along the edge is set by how the faces were cut (a quad's diagonal), not by the surface
         const V3 ed = (o.vtx[b] - o.vtx[a]) / std::max((o.vtx[b] - o.vtx[a]).Length(), 1e-300), dc = cen[f] - cen[g];
         const double k = flat ? 0.0 : fold / std::max((dc - ed * dc.Dot(ed)).Length(), 1e-300);
         adj[f].push_back({ g, s, fold, k });
         adj[g].push_back({ f, s, fold, k });
      }
      std::vector<int> grp(nf, -1);
      std::vector<double> kin(nf, 0.0);
      std::vector<int> q;
      int gid = 0;
      for (int seed = 0; seed < nf; seed++)
      {
         if (!cand[seed] || grp[seed] >= 0 || adj[seed].empty())
            continue;
         q.assign(1, seed);
         grp[seed] = gid;
         kin[seed] = 0.0;
         int gs = 0;
         for (size_t h = 0; h < q.size(); h++)
         {
            const int f = q[h];
            for (const Adj &x : adj[f])
            {
               if (grp[x.g] >= 0)
                  continue;
               if (x.sign != 0)
               {
                  if (gs != 0 && x.sign != gs)
                     continue;
                  if (kin[f] > 0.0 && (x.k > 1.5 * kin[f] || 1.5 * x.k < kin[f]))
                     continue;
                  gs = x.sign;
                  kin[x.g] = x.k;
               }
               else
                  kin[x.g] = kin[f];
               grp[x.g] = gid;
               q.push_back(x.g);
            }
         }
         int folds = 0;
         for (const int f : q)
            for (const Adj &x : adj[f])
               folds += f < x.g && grp[x.g] == gid && x.sign != 0 && x.sign == gs ? 1 : 0;
         gid++;
         if (folds < 3)
            continue;
         o.shapeGroups++;
         MeshShape sh;
         ShapeReject rj;
         if (FitMeshShape(o, q, nw, area, sh, rj))
            o.meshShapes.push_back(std::move(sh));
         else
            o.shapeRejects.push_back(rj);
      }
   }
   // author shapes P1d (StaticSurfaceDesign 12.5 'P1b settled' 4; runs/2026-12-09-author-curves/brief_arcs.md 1): an arc under 360 deg ends at the middle line of its first and
   // last face, where check d makes that face tangent to it. Those faces: the shape's faces whose normal's azimuth is the first (last) one within a quarter of their own angular
   // width (a face drawn as two triangles: both). Each is split by the plane through the axis at that azimuth: a new vertex where an edge crosses it (by more than the band on
   // both sides), shared by every face on that edge, so an end neighbour across the ring edge is split at that point too (no T-junction); every piece keeps its face's flat.
   // The pieces on the arc's side join the shape (sh.faces), the outer pieces stay faces (the outer half a flat region meeting the shape along the middle line: a tangent seam).
   // seam[i]: the welded vertices on line i (sorted). sh.readA, readD: the read arc. False: no span between the two lines (one face) or a line crossing no edge (not split)
   inline bool SplitArcEnds(Object &o, MeshShape &sh, const double band, std::vector<int> seam[2])
   {
      constexpr double k2Pi = 6.283185307179586;
      const V3 u = sh.u;
      const double midA = sh.a0 + 0.5 * sh.arc;
      const size_t n = sh.faces.size();
      std::vector<double> off(n), wid(n);
      double oMin = 1e300, oMax = -1e300;
      for (size_t i = 0; i < n; i++)
      {
         const int f = sh.faces[i];
         const std::array<int, 3> &t = o.tri[f];
         V3 cf = (o.vtx[t[0]] + o.vtx[t[1]] + o.vtx[t[2]]) / 3.0 - sh.p;
         cf = cf - u * cf.Dot(u);
         V3 nr = o.faces[f].n - u * o.faces[f].n.Dot(u);
         if (nr.Dot(cf) < 0.0)   // (the face's normal either way round: its radial part turned to the face's own azimuth)
            nr = nr * -1.0;
         const double ph = std::atan2(nr.Dot(sh.e2), nr.Dot(sh.e1));
         off[i] = std::remainder(ph - midA, k2Pi) + 0.5 * sh.arc;   // (from a0, without a wrap at a0)
         double dl = 1e300, dh = -1e300;
         for (int k = 0; k < 3; k++)
         {
            V3 w = o.vtx[t[k]] - sh.p;
            w = w - u * w.Dot(u);
            const double pk = std::remainder(std::atan2(w.Dot(sh.e2), w.Dot(sh.e1)) - ph, k2Pi);
            dl = std::min(dl, pk);
            dh = std::max(dh, pk);
         }
         wid[i] = dh - dl;
         oMin = std::min(oMin, off[i]);
         oMax = std::max(oMax, off[i]);
      }
      std::vector<int> endF[2];
      for (size_t i = 0; i < n; i++)
      {
         const bool first = off[i] - oMin <= 0.25 * wid[i], last = oMax - off[i] <= 0.25 * wid[i];
         if (first && last)
            return false;   // (one face: no span between its middle lines)
         if (first)
            endF[0].push_back(sh.faces[i]);
         if (last)
            endF[1].push_back(sh.faces[i]);
      }
      if (endF[0].empty() || endF[1].empty())
         return false;
      sh.readA = std::fmod(sh.a0 + oMin, k2Pi);
      if (sh.readA < 0.0)
         sh.readA += k2Pi;
      sh.readD = oMax - oMin;
      for (int i = 0; i < 2; i++)
      {
         const double A = sh.readA + (i ? sh.readD : 0.0), sg = i ? -1.0 : 1.0;   // (the shape's side of line i: toward the other line)
         const V3 ep = sh.e2 * std::cos(A) - sh.e1 * std::sin(A);
         const auto sv = [&](const V3 &x) { return (x - sh.p).Dot(ep); };
         // P1j (12.4 d, brief_levers.md 3): the line's plane holds the fitted axis and the end face's normal azimuth, so a vertex's distance from it is known to the band plus
         // the axis's tilt band / hMin times its axial distance |t - tC| from its pivot (P1k) plus the normal's azimuth band (its tilt band / hMin over its radial part cos alpha) times its radius
         const auto tolV = [&](const V3 &x) {
            const V3 w = x - sh.p;
            const double t = w.Dot(u), r = (w - u * t).Length();
            return band * (1.0 + (std::abs(t - sh.tC) + r / std::max(std::cos(sh.alpha), 1e-6)) / std::max(sh.hMin, 1e-300));
         };
         std::unordered_map<uint64_t, int> mid;
         std::vector<int> &sm = seam[i];
         std::vector<char> fromEnd(o.tri.size(), 0);
         for (const int f : endF[i])
            fromEnd[f] = 1;
         for (const int f : endF[i])
            for (int k = 0; k < 3; k++)
            {
               const int a = o.tri[f][k], b = o.tri[f][(k + 1) % 3];
               const double sa = sv(o.vtx[a]), sb = sv(o.vtx[b]), ta = tolV(o.vtx[a]), tb = tolV(o.vtx[b]);
               if (std::abs(sa) <= ta)
                  sm.push_back(a);
               if (((sa > ta && sb < -tb) || (sa < -ta && sb > tb)) && mid.count(EKey(a, b)) == 0)
               {
                  o.vtx.push_back(o.vtx[a] + (o.vtx[b] - o.vtx[a]) * (sa / (sa - sb)));
                  mid[EKey(a, b)] = (int)o.vtx.size() - 1;
                  sm.push_back((int)o.vtx.size() - 1);
               }
            }
         if (mid.empty())
            return false;
         std::vector<int> work;   // every face on an edge with a new vertex (a face keeps its id for its first piece)
         for (int f = 0; f < (int)o.tri.size(); f++)
            for (int k = 0; k < 3; k++)
               if (mid.count(EKey(o.tri[f][k], o.tri[f][(k + 1) % 3])) != 0)
               {
                  work.push_back(f);
                  break;
               }
         while (!work.empty())
         {
            const int f = work.back();
            work.pop_back();
            for (int k = 0; k < 3; k++)
            {
               const int a = o.tri[f][k], b = o.tri[f][(k + 1) % 3], c = o.tri[f][(k + 2) % 3];
               const auto it = mid.find(EKey(a, b));
               if (it == mid.end())
                  continue;
               const int m = it->second, g = (int)o.tri.size();
               const bool ok0 = o.ok[f] != 0;
               o.tri[f] = { a, m, c };
               o.tri.push_back({ m, b, c });
               o.faces[f] = RubberContact::MakeSurfaceTri(o.vtx[a], o.vtx[m], o.vtx[c]);
               o.faces.push_back(RubberContact::MakeSurfaceTri(o.vtx[m], o.vtx[b], o.vtx[c]));
               o.ok[f] = ok0 && o.faces[f].area;
               o.ok.push_back(ok0 && o.faces[g].area);
               o.flatOf.push_back(o.flatOf[f]);
               if (o.flatOf[f] >= 0)
                  o.flats[o.flatOf[f]].faces.push_back(g);
               o.cylOf.push_back(o.cylOf[f]);
               o.grooveOf.push_back(o.grooveOf[f]);
               fromEnd.push_back(fromEnd[f]);
               sh.split++;
               work.push_back(f);
               work.push_back(g);
               break;
            }
         }
         std::vector<int> keep;   // the shape's faces: the others, and the end face's pieces on its side
         keep.reserve(sh.faces.size() + 4);
         for (const int f : sh.faces)
            if (!fromEnd[f])
               keep.push_back(f);
         for (int f = 0; f < (int)o.tri.size(); f++)
            if (fromEnd[f] && sg * sv((o.vtx[o.tri[f][0]] + o.vtx[o.tri[f][1]] + o.vtx[o.tri[f][2]]) / 3.0) > 0.0)
               keep.push_back(f);
         sh.faces = std::move(keep);
         std::sort(sm.begin(), sm.end());
         sm.erase(std::unique(sm.begin(), sm.end()), sm.end());
      }
      return true;
   }
   // author shapes P1b (StaticSurfaceDesign 12.4 e, 12.5 'P1b settled'; runs/2026-12-09-author-curves/brief_p1b.md): each accepted shape that this build reads takes the place of
   // its faces (Object::grooveOf, as a rim's wall: they leave the regions), read along its own axis (kind 5) within its length; each end a circle edge in its frame (kind 0, read as a
   // cut's rim, R1) whose sides are the cylinder and the end's neighbour: none (an open end) or the faces across the ring, all lying in the end plane within the band (a cap inside
   // the circle or a plane outside it: that region's outline decided by the circle, BuildFeatLinks). P1c: a cone the same (kind 6, its ends' radii r0, r1). Kept as faces (MeshShape::use): a cone reaching its apex, an arc under 360 deg, an end whose
   // ring vertices are not all at one axial position (settled 5), an end whose neighbour is neither
   inline void MarkMeshShapes(Object &o)
   {
      using RubberContact::CurveShape;
      constexpr double k2Pi = 6.283185307179586, kBand = 1e-4;
      Features &ft = o.feat;
      ft.meshRings.clear();
      ft.meshSeams.clear();
      const int nf = (int)o.tri.size();
      if (o.meshShapes.empty() || (int)o.faces.size() != nf)
         return;
      if ((int)o.grooveOf.size() != nf)
         o.grooveOf.assign(nf, -1);
      EdgeMap em;   // welded edge -> its ok faces (BuildEdgeMap; P1d: built again after an arc's split)
      const auto buildEm = [&]() { BuildEdgeMap(o.tri, [&o](const int f) { return o.ok[f] != 0; }, em); };
      buildEm();
      std::vector<char> inG(nf, 0);
      // P1e (brief_joins.md, settled): an end whose neighbour faces are all another read full shape's is a ring both shapes share (one circle, the two shapes its sides; R1 reads it
      // where convex toward the ball, its normal-cone rule gives no contact where concave: a crease, each shape read on its own). shapeOf: per (unsplit) face its shape;
      // joinOk: the full shapes read given the others (a fixed point, below); self, joinable: the shape classify works on and whether it may take a shape as a neighbour
      std::vector<int> shapeOf(nf, -1);
      for (int i = 0; i < (int)o.meshShapes.size(); i++)
         for (const int f : o.meshShapes[i].faces)
            shapeOf[f] = i;
      std::vector<char> joinOk(o.meshShapes.size(), 0);
      int self = -1;
      bool joinable = false;
      // a shape's ends (P1b): per end its neighbour (nb: 2 not seen, 0 open, +1 a plane outside the circle, -1 a cap inside it), its ring vertices and their largest radius; returns
      // 0, or the use that keeps the faces (3 an end not square, 4 an end's neighbour). P1d: an edge with both ends on line (sorted: an arc's outer border lines, or after the
      // split its middle lines) is no end edge (skipped)
      const auto classify = [&](MeshShape &sh, const double band, const double rEnd[2], const std::vector<int> &line, int nb[2], std::vector<int> ring[2], double rPoly[2]) {
         const auto onLine = [&line](const int v) { return std::binary_search(line.begin(), line.end(), v); };
         inG.resize(o.tri.size(), 0);
         for (const int f : sh.faces)
            inG[f] = 1;
         int use = 0;
         // P1h (settled 5): an end vertex's axial offset from its end within band (1 + r / h): the axis is known to about band / h (FitMeshShape's normal lever), which
         // moves a ring vertex at radius r by r band / h along it (a truly angled end, 1 deg at r 10 mm: 175 um, stays far outside)
         double endTol[2];
         for (int end = 0; end < 2; end++)
         {
            nb[end] = 2;
            ring[end].clear();
            rPoly[end] = rEnd[end];
            endTol[end] = band * (1.0 + rEnd[end] / std::max(sh.hMin, 1e-300));
            sh.endOff[end] = 0.0;
            sh.endWhy[end] = 0;
            sh.endVal[end] = 0.0;
         }
         std::vector<std::array<int, 3>> eg[2];   // P1i: per end its border edges (a, b, the face across; -1 none, -2 a non-manifold edge), classified once the ring is known
         for (const int f : sh.faces)
         {
            for (int k = 0; k < 3 && use == 0; k++)
            {
               const int a = o.tri[f][k], b = o.tri[f][(k + 1) % 3];
               const auto &e = em[EKey(a, b)];
               const int g = e.size() == 2 ? (e[0].first == f ? e[1].first : e[0].first) : -1;
               if (e.size() == 2 && inG[g])
                  continue;   // (an inside edge)
               if (onLine(a) && onLine(b))
                  continue;   // (P1d: an arc's border or middle line)
               const double ta = (o.vtx[a] - sh.p).Dot(sh.u), tb = (o.vtx[b] - sh.p).Dot(sh.u);
               const int end = std::abs(ta - sh.t1) <= endTol[1] && std::abs(tb - sh.t1) <= endTol[1] ? 1 : std::abs(ta - sh.t0) <= endTol[0] && std::abs(tb - sh.t0) <= endTol[0] ? 0 : -1;
               if (end >= 0)
                  sh.endOff[end] = std::max(sh.endOff[end], std::max(std::abs(ta - (end ? sh.t1 : sh.t0)), std::abs(tb - (end ? sh.t1 : sh.t0))) / endTol[end]);
               if (end < 0)
               {
                  const double o0 = std::max(std::abs(ta - sh.t0), std::abs(tb - sh.t0)) / endTol[0], o1 = std::max(std::abs(ta - sh.t1), std::abs(tb - sh.t1)) / endTol[1];
                  sh.endOff[o1 < o0 ? 1 : 0] = std::min(o0, o1);   // (P1h log: the failing edge from the nearer end, over its band)
                  sh.endWhy[o1 < o0 ? 1 : 0] = 1;
                  sh.endVal[o1 < o0 ? 1 : 0] = std::min(o0, o1);
                  for (int j = 0; j < 2; j++)   // (P1d: for the log)
                  {
                     V3 w = o.vtx[j ? b : a] - sh.p;
                     sh.offEdge[2 * j] = w.Dot(sh.u) - sh.t0;
                     w = w - sh.u * w.Dot(sh.u);
                     sh.offEdge[2 * j + 1] = RubberContact::CurveAngOff(std::atan2(w.Dot(sh.e2), w.Dot(sh.e1)), sh.a0);
                  }
                  use = 3;   // (a border edge off both end planes: an end not square to the axis)
                  break;
               }
               eg[end].push_back({ a, b, e.size() > 2 ? -2 : g });
               for (const int v : { a, b })
               {
                  ring[end].push_back(v);
                  const V3 w = o.vtx[v] - sh.p;
                  rPoly[end] = std::max(rPoly[end], (w - sh.u * w.Dot(sh.u)).Length());
               }
            }
            if (use != 0)
               break;
         }
         // P1i (StaticSurfaceDesign 12.4 d, brief_checks.md 2a): each end's neighbours, measured against the end plane the ring's own vertices give (their least-squares plane),
         // never against a plane from the fitted axis (its tilt band / h times the ring's radius); the ring vertices are not tested again (the end test above did, with its band).
         // A neighbour face is flat in the end plane when its other vertices lie within the band of that plane
         for (int end = 0; end < 2 && use == 0; end++)
         {
            if (eg[end].empty())
               continue;
            std::vector<int> rv = ring[end];
            std::sort(rv.begin(), rv.end());
            rv.erase(std::unique(rv.begin(), rv.end()), rv.end());
            // P1j (12.4 d, brief_levers.md 1): that plane is fitted, so it tilts: each ring vertex is off the true end plane by at most the band, so the plane's tilt about an
            // in-plane line is at most band sum |x_i| / sum x_i^2 <= band / s (Cauchy-Schwarz), x_i the vertices' distance across that line, s their rms spread in the weakest
            // in-plane direction (sqrt(middle eigenvalue / N); a short arc: across its chord); its centroid off by at most the band: a neighbour vertex at distance d from the
            // centroid is in the plane within band (1 + d / s). A ring with no spread across (collinear, s 0) gives no plane
            V3 pc, pn;
            double sRing = 0.0;
            bool havePlane = false;
            {
               std::vector<V3> pts;
               pts.reserve(rv.size());
               for (const int v : rv)
                  pts.push_back(o.vtx[v]);
               double dp, val[3];
               if (FitPlane(pts, V3(), pn, dp, &pc, val))   // (no side wanted: ref 0)
               {
                  sRing = std::sqrt(std::max(0.0, val[1]) / (double)rv.size());
                  havePlane = sRing > 0.0;
               }
            }
            for (const auto &[a, b, g] : eg[end])
            {
               int s = 0, why = 0;
               double val = 0.0;
               if (g == -2)
               {
                  s = 9;   // (a non-manifold edge: not built)
                  why = 2;
               }
               else if (g >= 0)
               {
                  int fv = -1;
                  double off = 0.0;
                  for (int j = 0; j < 3; j++)
                  {
                     const int v = o.tri[g][j];
                     if (v != a && v != b)
                        fv = v;
                     if (havePlane && !std::binary_search(rv.begin(), rv.end(), v))
                        off = std::max(off, std::abs(pn.Dot(o.vtx[v] - pc)) / (band * (1.0 + (o.vtx[v] - pc).Length() / sRing)));   // (P1j: over its own band)
                  }
                  const bool plane = o.grooveOf[g] < 0 && havePlane && off <= 1.0;
                  if (plane && fv >= 0)
                  {
                     // the side of the ring edge's chord, not the third vertex's radius (a cap fan of ring vertices only puts that vertex ON the circle): m the edge's midpoint,
                     // q its radial direction from the axis; inside (a cap) when (v - m).q < 0, outside (a plane) when > 0; on the chord's line a degenerate face (not built)
                     const V3 m = (o.vtx[a] + o.vtx[b]) * 0.5, wm = m - sh.p, q = wm - sh.u * wm.Dot(sh.u);
                     const double d = (o.vtx[fv] - m).Dot(q);
                     s = d > 0.0 ? 1 : d < 0.0 ? -1 : 9;
                     why = 4;
                  }
                  else if (joinable && g < (int)shapeOf.size() && shapeOf[g] >= 0 && shapeOf[g] != self && joinOk[shapeOf[g]])
                     s = 10 + shapeOf[g];   // (P1e: another read shape's face: a shared ring)
                  else
                  {
                     s = 9;
                     const bool otherShape = g < (int)shapeOf.size() && shapeOf[g] >= 0 && shapeOf[g] != self;
                     why = otherShape ? 5 : o.grooveOf[g] >= 0 ? 4 : !havePlane ? 8 : 3;
                     val = why == 3 ? off : 0.0;
                  }
               }
               if (s == 9 || (nb[end] != 2 && nb[end] != s))
               {
                  use = 4;
                  sh.endWhy[end] = s == 9 ? why : 6;
                  sh.endVal[end] = s == 9 ? val : 0.0;
                  break;
               }
               nb[end] = s;
            }
         }
         for (const int f : sh.faces)
            inG[f] = 0;
         return use;
      };
      // each end's radius: a cone's |t| tan(half-angle) from its apex (FitMeshShape's inscribed cone), a cylinder's r; returns the shape's float band
      const auto endsOf = [](const MeshShape &sh, double rEnd[2]) {
         const double tanA = std::tan(sh.alpha);
         rEnd[0] = sh.type != 1 ? std::abs(sh.t0) * tanA : sh.r;
         rEnd[1] = sh.type != 1 ? std::abs(sh.t1) * tanA : sh.r;
         return FitBand(std::max(MaxAbs(sh.p + sh.u * sh.t0), MaxAbs(sh.p + sh.u * sh.t1)) + std::max(rEnd[0], rEnd[1]));
      };
      // a shape's side at its end e in its frame (e_rho, u, the axis turned by su = +-1): into it along its generator (t0 -> t1: (dr, dt) / L; from t1 the reverse) and its
      // normal (dt, -dr) / L (a cylinder's dr = 0: (0, +-1), (1, 0)); the cone's own end side and P1e's other shape's side
      const auto sideOf = [](const MeshShape &sh, const double rEnd[2], const int e, const double su, double sd[4]) {
         const double dr = rEnd[1] - rEnd[0], dt = sh.t1 - sh.t0, L = std::sqrt(dr * dr + dt * dt), sgE = e ? -1.0 : 1.0;
         sd[0] = sgE * dr / L;
         sd[1] = sgE * dt / L * su;
         sd[2] = dt / L;
         sd[3] = -dr / L * su;
      };
      // P1e: shape i's end and shape j's nearer end are one circle; sd: j's side of it in i's frame (e_rho, u_i): into j along its generator (sr, sz) and its normal (nr, nz), as
      // an end's own side (a cylinder's dr = 0: (0, +-1), (1, 0)). P1i (StaticSurfaceDesign 12.4 d, brief_checks.md 2b): measured at the ring's vertices, never at the fitted
      // centres or radii (each fitted axis's tilt band / h times the radius): every ring vertex is a face vertex of both shapes (classify: every ring edge's face across is j's),
      // so each passed both shapes' vertex check in FitMeshShape, unamplified; left: the two axes agree within FitBand / hA + FitBand / hB (val: their angle over that)
      const auto joinGeom = [&](const int i, const int end, const int j, double sd[4], double *val = nullptr) {
         const MeshShape &a = o.meshShapes[i], &b = o.meshShapes[j];
         double ra[2], rb[2];
         const double bandA = endsOf(a, ra), bandB = endsOf(b, rb);
         const V3 ca = a.p + a.u * (end ? a.t1 : a.t0), cb0 = b.p + b.u * b.t0, cb1 = b.p + b.u * b.t1;
         const int eb = (cb1 - ca).Length() < (cb0 - ca).Length() ? 1 : 0;   // (which of j's ends: the nearer, a choice, not a check)
         const double su = a.u.Dot(b.u) >= 0.0 ? 1.0 : -1.0;
         const double tilt = a.u.Cross(b.u).Length() / (bandA / std::max(a.hMin, 1e-300) + bandB / std::max(b.hMin, 1e-300));
         if (val)
            *val = tilt;
         if (!(tilt <= 1.0))
            return false;
         sideOf(b, rb, eb, su, sd);
         return true;
      };
      // P1e: the full shapes read (joinOk): start from every full shape not reaching a cone's apex, drop each whose ends fail with the others as they stand, until none drops
      // (a shape whose neighbour is dropped sees that neighbour's faces as faces: kept, end neighbour, as before P1e)
      for (int i = 0; i < (int)o.meshShapes.size(); i++)
      {
         const MeshShape &sh = o.meshShapes[i];
         double rE[2];
         const double band = endsOf(sh, rE);
         joinOk[i] = (k2Pi - sh.arc) * sh.r <= band && !(sh.type != 1 && ((sh.t0 < 0.0) != (sh.t1 < 0.0) || std::min(rE[0], rE[1]) <= band));
      }
      for (bool changed = true; changed;)
      {
         changed = false;
         for (int i = 0; i < (int)o.meshShapes.size(); i++)
         {
            if (!joinOk[i])
               continue;
            MeshShape &sh = o.meshShapes[i];
            double rE[2], rp[2], sd[4];
            const double band = endsOf(sh, rE);
            int nbI[2];
            std::vector<int> rg[2];
            const std::vector<int> none;
            self = i;
            joinable = true;
            const int u0 = classify(sh, band, rE, none, nbI, rg, rp);
            bool ok = u0 == 0 && !(sh.type != 1 && (nbI[0] == 2 || nbI[1] == 2));
            sh.dropEnd = u0 != 0 ? (sh.endWhy[1] != 0 ? 1 : 0) : ok ? -1 : nbI[0] == 2 ? 0 : 1;
            sh.dropWhy = u0 != 0 ? sh.endWhy[sh.dropEnd] : ok ? 0 : 10;
            sh.dropVal = u0 != 0 ? sh.endVal[sh.dropEnd] : 0.0;
            for (int end = 0; end < 2 && ok; end++)
               if (double tv = 0.0; !(ok = nbI[end] < 10 || joinGeom(i, end, nbI[end] - 10, sd, &tv)))
               {
                  sh.dropEnd = end;
                  sh.dropWhy = 7;
                  sh.dropVal = tv;
               }
            if (!ok)
            {
               joinOk[i] = 0;
               changed = true;
            }
         }
      }
      for (int si = 0; si < (int)o.meshShapes.size(); si++)
      {
         MeshShape &sh = o.meshShapes[si];
         self = si;
         joinable = joinOk[si] != 0;   // (P1e: a shape not in the fixed point classified as before P1e)
         sh.use = 0;
         sh.isArc = false;
         sh.readA = 0.0;
         sh.readD = k2Pi;
         sh.split = 0;
         // P1c: a cone (kind 6) as a cylinder; each end's radius: a cone's |t| tan(half-angle) from its apex (FitMeshShape's inscribed cone), a cylinder's r
         const bool cone = sh.type != 1;
         double rEnd[2];
         const double band = endsOf(sh, rEnd);

         if (cone && ((sh.t0 < 0.0) != (sh.t1 < 0.0) || std::min(rEnd[0], rEnd[1]) <= band))
         {
            sh.use = 1;   // (a cone reaching its apex: an end of radius 0 is no circle: not built)
            continue;
         }
         sh.isArc = (k2Pi - sh.arc) * sh.r > band;
         // P1d: an arc's outer border lines (its faces' vertices at the arc's first or last azimuth, within the band over the smaller end radius) are no end edges
         std::vector<int> line;
         if (sh.isArc)
         {
               // P1j (12.4 d, brief_levers.md 3): a vertex's azimuth about the fitted axis moves by its offset over its radius: the band, and the axis's tilt band / hMin (the end
            // test's) times its axial distance from its pivot sh.tC, at most max(|t0 - tC|, |t1 - tC|) (P1k: from the faces' area centroid, a cone's too, not its apex)
            const double tolA = band * (1.0 + std::max(std::abs(sh.t0 - sh.tC), std::abs(sh.t1 - sh.tC)) / std::max(sh.hMin, 1e-300)) / std::max(std::min(rEnd[0], rEnd[1]), 1e-6);
            for (const int f : sh.faces)
               for (int k = 0; k < 3; k++)
               {
                  V3 w = o.vtx[o.tri[f][k]] - sh.p;
                  w = w - sh.u * w.Dot(sh.u);
                  const double of = RubberContact::CurveAngOff(std::atan2(w.Dot(sh.e2), w.Dot(sh.e1)), sh.a0);
                  if (std::min(of, k2Pi - of) <= tolA || std::abs(of - sh.arc) <= tolA)
                     line.push_back(o.tri[f][k]);
               }
            std::sort(line.begin(), line.end());
            line.erase(std::unique(line.begin(), line.end()), line.end());
         }
         int nb[2];
         std::vector<int> ring[2];
         double rPoly[2];
         std::vector<int> seam[2];
         if ((sh.use = classify(sh, band, rEnd, line, nb, ring, rPoly)) != 0)
            continue;
         if (cone && (nb[0] == 2 || nb[1] == 2))
         {
            sh.use = 1;   // (P1c: a cone end with no ring edge: its apex)
            continue;
         }
         if (sh.isArc)   // P1d: split at the middle lines, the ends classified again on the split faces (the middle lines skipped)
         {
            if (!SplitArcEnds(o, sh, band, seam))
            {
               sh.use = 2;
               continue;
            }
            buildEm();
            line = seam[0];
            line.insert(line.end(), seam[1].begin(), seam[1].end());
            std::sort(line.begin(), line.end());
            if ((sh.use = classify(sh, band, rEnd, line, nb, ring, rPoly)) != 0)
               continue;
            if (cone && (nb[0] == 2 || nb[1] == 2))
            {
               sh.use = 1;
               continue;
            }
         }
         CurveShape w = CurveIn(5, sh.p + sh.u * sh.t0, sh.u, sh.e1, sh.e2, sh.r, sh.readA, sh.readD);   // the cylinder, its axis from t0 (P1d: an arc read between its first and last faces' middle lines; whole: 0, 2 pi)
         w.z0 = 0.0;
         w.z1 = sh.t1 - sh.t0;
         if (cone)   // P1c: the cone (kind 6) from its smaller end, its axis along which the radius grows (reversed: e1, e2 swapped, the frame kept right-handed)
         {
            const bool up = std::abs(sh.t1) >= std::abs(sh.t0);
            w.kind = 6;
            w.c = sh.p + sh.u * (up ? sh.t0 : sh.t1);
            w.u = up ? sh.u : sh.u * -1.0;
            w.e1 = up ? sh.e1 : sh.e2;
            w.e2 = up ? sh.e2 : sh.e1;
            w.ai = up ? rEnd[0] : rEnd[1];
            w.a = up ? rEnd[1] : rEnd[0];
            if (!up && sh.isArc)   // (P1d: the arc in the swapped frame: an azimuth phi from e1 is pi / 2 - phi from e2)
            {
               w.a0 = std::fmod(0.5 * M_PI - sh.readA - sh.readD + 2.0 * k2Pi, k2Pi);
               w.da = sh.readD;
            }
         }
         const double rMax = std::max(rEnd[0], rEnd[1]);
         const V3 c0 = sh.p + sh.u * sh.t0, c1 = sh.p + sh.u * sh.t1, m(rMax + kBand, rMax + kBand, rMax + kBand);   // (the ends' centres)
         w.lo = V3(std::min(c0.x, c1.x), std::min(c0.y, c1.y), std::min(c0.z, c1.z)) - m;
         w.hi = V3(std::max(c0.x, c1.x), std::max(c0.y, c1.y), std::max(c0.z, c1.z)) + m;
         const int ci = PutCurve(ft, w, -1);
         for (const int f : sh.faces)
            o.grooveOf[f] = (int)ft.grooves.size() + ci;
         for (int end = 0; end < 2; end++)   // each end's circle: the cylinder's side (into it along -u at t1, +u at t0; its normal e_rho), the neighbour's (into it along +-e_rho; normal u)
         {
            const int nbS = nb[end] >= 10 ? nb[end] - 10 : -1;   // P1e: a ring shared with shape nbS: built once, by the lower of the two
            if (nbS >= 0 && nbS < si)
               continue;
            CurveShape e = CircleIn(end ? c1 : c0, sh.u, sh.e1, sh.e2, rEnd[end], rPoly[end], sh.readA, sh.readD, { { 0.0, end ? -1.0 : 1.0, 1.0, 0.0 } });   // (P1d: an arc's end: the arc of the circle between the two middle lines)
            if (cone)   // P1c: the cone's side: into it along its generator (t0 -> t1: (dr, dt) / L; from t1 the reverse), its normal (dt, -dr) / L
            {
               double sd[4];
               sideOf(sh, rEnd, end, 1.0, sd);
               e.sr[0] = sd[0];
               e.sz[0] = sd[1];
               e.nr[0] = sd[2];
               e.nz[0] = sd[3];
            }
            e.regionOut = 0;
            if (nb[end] == 1 || nb[end] == -1)
            {
               e.sr[1] = nb[end];
               e.sz[1] = 0.0;
               e.nr[1] = 0.0;
               e.nz[1] = 1.0;
               e.nSide = 2;
               e.regionOut = nb[end];
            }
            int join = 0;
            if (double sd[4]; nbS >= 0 && joinGeom(si, end, nbS, sd))   // P1e: the other shape's side (no region outline on it: regionOut 0)
            {
               e.sr[1] = sd[0];
               e.sz[1] = sd[1];
               e.nr[1] = sd[2];
               e.nz[1] = sd[3];
               e.nSide = 2;
               join = 1 + (cone ? 1 : 0) + (o.meshShapes[nbS].type != 1 ? 1 : 0);
            }
            e.tag = join != 0 ? 2 : 1;   // (the JAC file's label only)
            const V3 me(rEnd[end] + kBand, rEnd[end] + kBand, rEnd[end] + kBand);
            e.lo = e.c - me;
            e.hi = e.c + me;
            Features::MeshRing mr;
            mr.circle = PutCurve(ft, e, -1);
            mr.cone = cone;
            mr.arc = sh.isArc;
            mr.join = join;
            std::sort(ring[end].begin(), ring[end].end());
            ring[end].erase(std::unique(ring[end].begin(), ring[end].end()), ring[end].end());
            mr.v = std::move(ring[end]);
            ft.meshRings.push_back(std::move(mr));
         }
         for (int i = 0; i < 2 && sh.isArc; i++)   // P1d: the two middle lines (dead in BuildFeatLinks)
         {
            Features::MeshSeam ms;
            ms.v = seam[i];
            ft.meshSeams.push_back(std::move(ms));
         }
      }
   }
   inline void BuildFeatures(Object &o, const std::vector<int> *const declCorners = nullptr)   // (P2c: declCorners, a part's declared corner points: welded ids in no face)
   {
      Features &ft = o.feat;
      const std::vector<SurfaceTri> &tris = o.faces;
      const auto &vid = o.tri;
      const int F = (int)tris.size(), nv = (int)o.vtx.size();
      // piece 5a: a groove's floor face (MarkGrooveFaces) leaves the regions: the cylinder reads it; its edges to kept faces become open edges of theirs
      const auto use = [&o](const int f) { return o.ok[f] && (o.grooveOf.empty() || o.grooveOf[f] < 0); };
      // every face with area, every edge: (lower id, higher id) -> faces on it, in face order
      EdgeMap all;
      BuildEdgeMap(vid, use, all);
      // regions: the flats as built, then the faces a hole's exact wall replaces grown the same way (GrowFlats over the whole mesh's edges, those faces the candidates)
      ft.regionOf.assign(F, -1);
      const auto addRegion = [&](const Flat &fl, const int flat) {
         Region r;
         r.n = fl.n;
         r.d = fl.d;
         Basis(r.n, r.e1, r.e2);
         r.flat = flat;
         for (const int f : fl.faces)   // (piece 5a: less a groove's floor faces; none left: no region)
            if (o.grooveOf.empty() || o.grooveOf[f] < 0)
               r.faces.push_back(f);
         if (r.faces.empty())
            return;
         r.lo = V3(INFINITY, INFINITY, INFINITY);
         r.hi = V3(-INFINITY, -INFINITY, -INFINITY);
         for (const int f : r.faces)
         {
            ft.regionOf[f] = (int)ft.regions.size();
            r.lo = V3(std::min(r.lo.x, tris[f].lo.x), std::min(r.lo.y, tris[f].lo.y), std::min(r.lo.z, tris[f].lo.z));
            r.hi = V3(std::max(r.hi.x, tris[f].hi.x), std::max(r.hi.y, tris[f].hi.y), std::max(r.hi.z, tris[f].hi.z));
         }
         ft.regions.push_back(std::move(r));
      };
      for (int fi = 0; fi < (int)o.flats.size(); fi++)
         addRegion(o.flats[fi], fi);
      ft.fromFlats = (int)ft.regions.size();
      if (o.replaced > 0)
      {
         std::vector<char> cand(F, 0);
         for (int f = 0; f < F; f++)
            cand[f] = use(f) && o.cylOf[f] >= 0;
         std::vector<int> flatOf2;
         std::vector<Flat> extra;
         GrowFlats(tris, vid, o.vtx, all, cand, flatOf2, extra);
         for (const Flat &fl : extra)
            addRegion(fl, -1);
      }
      for (int f = 0; f < F; f++)
         ft.noRegion += use(f) && ft.regionOf[f] < 0;   // (none expected)
      // outline edges: each mesh edge between two regions (LinkFaces' pairing, also on edges of 3+ faces) or open (no partner), each once, in face order
      std::vector<std::array<int, 3>> nb;
      std::vector<std::array<int8_t, 3>> fold;
      RubberContact::LinkFaces(tris, vid, nb, fold);
      struct Piece { int a, b, ra, rb; bool from3; int f; };   // (f: the face it was made from)
      std::vector<Piece> pc;
      for (int f = 0; f < F; f++)
         if (use(f))
            for (int e = 0; e < 3; e++)
            {
               const int a = vid[f][e], b = vid[f][(e + 1) % 3], ra = ft.regionOf[f];
               const auto &list = all.at(EKey(a, b));
               int g = nb[f][e];
               if (g >= 0 && !o.ok[g])
               {
                  ft.degPartner++;   // paired with a face without area: open here
                  g = -1;
               }
               if (g >= 0 && !use(g))
                  g = -1;   // (piece 5a: paired with a groove's floor face: open here, the groove's rim or end)
               if (g >= 0)
               {
                  const int rb = ft.regionOf[g];
                  if (rb == ra || g < f)
                     continue;   // inside the region, or made from the lower face g
                  pc.push_back({ a, b, ra, rb, list.size() > 2, f });
                  continue;
               }
               bool inner = false;   // another face of this region on the edge (an edge of 3+ faces): not on its outline
               for (const auto &[h, k] : list)
                  inner |= h != f && ft.regionOf[h] == ra;
               if (inner)
               {
                  ft.inner3++;
                  continue;
               }
               pc.push_back({ a, b, ra, -1, list.size() > 2, f });
            }
      std::vector<char> tjOut(pc.size(), 0);   // P2a border 4 (brief_bd): pieces of T-junction runs (dropped below), left out of their region's outline
      // each region's outline: its pieces chained into closed loops (at a vertex the lowest unused piece next); built after the edge features (below), without the pieces of
      // T-junction runs (tjOut): a slit A-B with A-M, M-B across it takes two pieces from each of A, B, M, so every vertex keeps an even count and the loops still close (unclosed)
      const auto buildOutlines = [&]() {
         std::vector<std::vector<int>> per(ft.regions.size());
         for (int i = 0; i < (int)pc.size(); i++)
         {
            if (tjOut[(size_t)i])
               continue;
            per[pc[i].ra].push_back(i);
            if (pc[i].rb >= 0)
               per[pc[i].rb].push_back(i);
         }
         std::unordered_map<int, std::vector<int>> at;
         std::vector<char> used(pc.size(), 0);
         long total = 0;
         for (int r = 0; r < (int)ft.regions.size(); r++)
         {
            Region &rg = ft.regions[r];
            rg.outlineEdges = (int)per[r].size();
            total += rg.outlineEdges;
            ft.maxOutline = std::max(ft.maxOutline, rg.outlineEdges);
            at.clear();
            for (const int i : per[r])
            {
               at[pc[i].a].push_back(i);
               at[pc[i].b].push_back(i);
               used[i] = 0;
            }
            for (const int i0 : per[r])
            {
               if (used[i0])
                  continue;
               used[i0] = 1;
               std::vector<int> loop(1, pc[i0].a);
               int cur = pc[i0].b;
               while (cur != pc[i0].a)
               {
                  loop.push_back(cur);
                  int nx = -1;
                  for (const int j : at[cur])
                     if (!used[j])
                     {
                        nx = j;
                        break;
                     }
                  if (nx < 0)
                  {
                     ft.unclosed++;   // an outline vertex on an odd number of its edges (none expected)
                     break;
                  }
                  used[nx] = 1;
                  cur = pc[nx].a == cur ? pc[nx].b : pc[nx].a;
               }
               rg.loops.push_back(std::move(loop));
            }
         }
         ft.meanOutline = ft.regions.empty() ? 0.0 : (double)total / (double)ft.regions.size();
      };
      // edge features (static features piece 3, lead decision 3b): the pieces between the same regions chain through each vertex where exactly two pieces of that pair meet;
      // a chain is cut into runs from its first end: a run grows while EVERY inner vertex lies within FitBand of the segment from the run's first to its last vertex (gaps.md
      // 4a: a point inside a side, not a corner), not of its neighbours' line, so a long run cannot drift off its chord
      const auto pairKey = [&pc](const int i) { return std::make_pair(std::min(pc[i].ra, pc[i].rb), std::max(pc[i].ra, pc[i].rb)); };
      const auto otherEnd = [&pc](const int i, const int v) { return pc[i].a == v ? pc[i].b : pc[i].a; };
      std::vector<std::vector<int>> runs;   // each run's pieces
      {
         std::vector<std::vector<int>> inc(nv);
         for (int i = 0; i < (int)pc.size(); i++)
         {
            inc[pc[i].a].push_back(i);
            inc[pc[i].b].push_back(i);
         }
         const auto nextPiece = [&](const int v, const int P) {   // the other piece of P's pair at v when exactly two meet there (and they are not the same mesh edge), else -1
            int same = 0, Q = -1;
            for (const int y : inc[v])
               if (y != P && pairKey(y) == pairKey(P))
               {
                  same++;
                  Q = y;
               }
            return same == 1 && otherEnd(P, v) != otherEnd(Q, v) ? Q : -1;
         };
         std::vector<char> seen(pc.size(), 0);
         std::vector<int> cv, cp;   // a chain's vertices (cv.size() = cp.size() + 1) and pieces, in order
         for (int i = 0; i < (int)pc.size(); i++)
         {
            if (seen[i])
               continue;
            // the chain's start: back from piece i through its end a (i is the chain's lowest piece: pieces are visited in index order, a chain all at once)
            int P = i, v = pc[i].a;
            for (;;)
            {
               const int Q = nextPiece(v, P);
               if (Q < 0 || Q == i)
                  break;   // an end, or back at i (a closed chain: it starts at i's end a)
               P = Q;
               v = otherEnd(Q, v);
            }
            if (P != i && nextPiece(v, P) == i)
            {
               P = i;   // (closed: start at piece i, end a)
               v = pc[i].a;
            }
            cv.assign(1, v);
            cp.clear();
            for (;;)
            {
               seen[P] = 1;
               cp.push_back(P);
               v = otherEnd(P, v);
               cv.push_back(v);
               const int Q = nextPiece(v, P);
               if (Q < 0 || seen[Q])
                  break;
               P = Q;
            }
            // the runs: greedy from the chain's first vertex
            size_t s = 0;
            while (s + 1 < cv.size())
            {
               size_t e = s + 1;   // the run cv[s .. e] (pieces cp[s .. e - 1])
               while (e + 1 < cv.size())
               {
                  const V3 &A = o.vtx[cv[s]], &B = o.vtx[cv[e + 1]], d = B - A;
                  bool fits = d.Dot(d) > 0.0;
                  for (size_t k = s + 1; k <= e && fits; k++)
                  {
                     const V3 &V = o.vtx[cv[k]];
                     fits = SegDist(V, A, B) <= FitBand(std::max({ MaxAbs(A), MaxAbs(V), MaxAbs(B) }));
                  }
                  if (!fits)
                     break;
                  e++;
               }
               runs.emplace_back(cp.begin() + (std::ptrdiff_t)s, cp.begin() + (std::ptrdiff_t)e);
               ft.runSplits += e + 1 < cv.size();   // (a chain cut here: the next vertex left the run's chord)
               s = e;
            }
         }
      }
      {
         for (std::vector<int> &g : runs)
            std::sort(g.begin(), g.end());
         std::sort(runs.begin(), runs.end(), [](const std::vector<int> &x, const std::vector<int> &y) { return x[0] < y[0]; });   // by each run's first piece (as before)
         std::vector<std::vector<int>> &groups = runs;
         // static features piece 3 (lead decision 3a): an open run whose every piece has its own region again just across it, in its plane (a point beyond its midpoint, 2 FitBand
         // from the piece on the side away from its face, lies within FitBand of another face of that region: a T-junction remnant, the mesh edge paired inside the region) is not
         // a feature: dropped, counted (a run with only some such pieces kept, counted apart)
         const auto acrossInRegion = [&](const int i) {
            const Piece &p = pc[i];
            const V3 &A = o.vtx[p.a], &B = o.vtx[p.b];
            const double band = FitBand(std::max(MaxAbs(A), MaxAbs(B)));
            V3 t = ft.regions[p.ra].n.Cross(B - A);
            const double tl = t.Length();
            if (!(tl > 0.0))
               return false;
            t = t / tl;
            const int third = vid[p.f][0] != p.a && vid[p.f][0] != p.b ? vid[p.f][0] : vid[p.f][1] != p.a && vid[p.f][1] != p.b ? vid[p.f][1] : vid[p.f][2];
            if (t.Dot(o.vtx[third] - A) > 0.0)
               t = t * -1.0;   // (away from its face)
            const V3 q = (A + B) * 0.5 + t * (2.0 * band);
            for (const int g : ft.regions[p.ra].faces)
            {
               if (g == p.f || q.x < tris[g].lo.x - band || q.x > tris[g].hi.x + band || q.y < tris[g].lo.y - band || q.y > tris[g].hi.y + band || q.z < tris[g].lo.z - band
                   || q.z > tris[g].hi.z + band)
                  continue;
               int kind;
               if ((q - RubberContact::ClosestOnTriangle(tris[g], q, kind)).Length() <= band)
                  return true;
            }
            return false;
         };
         const auto addEdge = [&](const int v0, const int v1, const int first, const int parts, const bool from3) {
            EdgeFeat ef;
            ef.v0 = v0;
            ef.v1 = v1;
            ef.ra = pc[first].ra;
            ef.rb = pc[first].rb;
            ef.na = ft.regions[ef.ra].n;
            if (ef.rb >= 0)
               ef.nb = ft.regions[ef.rb].n;
            ef.parts = parts;
            ef.from3 = from3;
            ft.edges.push_back(ef);
            ft.twoRegion += ef.rb >= 0;
            ft.open += ef.rb < 0;
            ft.pair3 += from3;
         };
         std::map<int, int> deg;
         for (const std::vector<int> &g : groups)
         {
            if (pc[g[0]].rb < 0)
            {
               int across = 0;
               for (const int i : g)
                  across += acrossInRegion(i);
               if (across == (int)g.size())
               {
                  ft.tjDropped++;
                  for (const int i : g)
                     tjOut[(size_t)i] = 1;
                  continue;
               }
               ft.tjMixed += across > 0;
            }
            bool from3 = false;
            deg.clear();
            for (const int i : g)
            {
               deg[pc[i].a]++;
               deg[pc[i].b]++;
               from3 |= pc[i].from3;
            }
            std::vector<int> ends;
            for (const int i : g)   // the ends in piece order (deterministic)
               for (const int v : { pc[i].a, pc[i].b })
                  if (deg[v] == 1 && std::find(ends.begin(), ends.end(), v) == ends.end())
                     ends.push_back(v);
            if (g.size() > 1 && ends.size() == 2)
            {
               addEdge(ends[0], ends[1], g[0], (int)g.size(), from3);
               ft.merges += (int)g.size() - 1;
            }
            else
               for (const int i : g)   // (one piece)
                  addEdge(pc[i].a, pc[i].b, i, 1, pc[i].from3);
         }
      }
      buildOutlines();   // (the regions' outlines, without the T-junction runs' pieces)
      // corners: every edge feature's ends, once (two or more non-collinear edges meet there, or an open chain ends)
      {
         std::vector<char> seen(nv, 0);
         for (const EdgeFeat &e : ft.edges)
            for (const int v : { e.v0, e.v1 })
               if (!seen[v])
               {
                  seen[v] = 1;
                  ft.corners.push_back(v);
               }
         if (declCorners != nullptr)   // P2c: a declared corner with no face (no edges: its cone every direction), after the edges' ends
            for (const int v : *declCorners)
               if (!seen[v])
               {
                  seen[v] = 1;
                  ft.corners.push_back(v);
               }
      }
      // the box tree over the features (the finder's builder, 4 per leaf)
      const int N = ft.Count();
      ft.order.resize(N);
      for (int i = 0; i < N; i++)
         ft.order[i] = i;
      if (N > 0)
         RubberContact::BuildTree(ft.nodes, ft.order, [&o](const int i, V3 &lo, V3 &hi) { FeatureBox(o, i, lo, hi); }, 0, N, 4);
      size_t bytes = sizeof(Features) + ft.regions.size() * sizeof(Region) + ft.edges.size() * sizeof(EdgeFeat) + ft.corners.size() * sizeof(int) + ft.regionOf.size() * sizeof(int)
         + ft.nodes.size() * sizeof(RubberContact::FinderNode) + ft.order.size() * sizeof(int);
      for (const Region &r : ft.regions)
      {
         bytes += r.faces.size() * sizeof(int);
         for (const auto &l : r.loops)
            bytes += sizeof(l) + l.size() * sizeof(int);
      }
      ft.bytes = bytes;
   }

   // ---- one tube (a rubber's centreline, closed): an exact torus where every point lies on one circle in one plane within the fit band ----
   inline void BuildTube(Object &o, std::vector<V3> pts, const double r)
   {
      o.mesh = false;
      if (pts.size() > 1 && (pts.front() - pts.back()).Length() == 0.0)
         pts.pop_back();
      Tube &t = o.tube;
      t.segs = (int)pts.size();
      t.r = r;
      if (pts.size() < 8)
         return;
      V3 n, cen;
      double M = 0.0;
      for (size_t i = 0; i < pts.size(); i++)
      {
         const V3 &a = pts[i], &b = pts[(i + 1) % pts.size()];
         n = n + V3((a.y - b.y) * (a.z + b.z), (a.z - b.z) * (a.x + b.x), (a.x - b.x) * (a.y + b.y));
         cen = cen + a;
         M = std::max(M, MaxAbs(a));
      }
      if (!(n.Length() > 0.0))
         return;
      n = n / n.Length();
      cen = cen / (double)pts.size();
      const double band = FitBand(M);
      double hdev = 0.0;
      for (const V3 &p : pts)
         hdev = std::max(hdev, std::abs((p - cen).Dot(n)));
      V3 e1, e2;
      Basis(n, e1, e2);
      std::vector<std::array<double, 2>> q;
      for (const V3 &p : pts)
         q.push_back({ p.Dot(e1), p.Dot(e2) });
      double cx, cy, rc;
      if (!FitCircle(q, cx, cy, rc))
         return;
      double res = hdev;
      for (const auto &p : q)
         res = std::max(res, std::abs(std::hypot(p[0] - cx, p[1] - cy) - rc));
      t.residBand = res / band;
      t.torus = res <= band;
      t.n = n;
      t.c = e1 * cx + e2 * cy + n * cen.Dot(n);
      t.rc = rc;
      t.a = rc;   // the circle THROUGH its points (EngineDesign 8.3, user 2026-12-05): a drawn centreline's points lie on the curve
   }
   // ---- RoundCostDesign 6.5 P1 (lead 40, brief_p1): the neighbour lists closest-feature tracking walks (FeatLinks fold, rOff / rSlot / rCorner, grOff / grEdge, cvOff /
   // cvReg), built once at load after an object's links (every feature object's builder calls BuildFeatNbrs last), and the load check proving them against the links
   // (ra / rb, cEdge, gEdge, Region::over). Per object kind a tally, logged once per load by FeatNbrsReport (contactsurfacehost.cpp FinderBuild) ----
   // an outline mesh edge a - b lies on edge feature ef: both its ends within tol of ef's segment (a merged edge's inner vertices lie within FitBand of its line: BuildFeatures).
   // The one copy of the match rule: BuildFeatLinks' edgeOf and BuildFeatNbrs' slots
   inline bool EdgeOnFeat(const std::vector<V3> &vtx, const EdgeFeat &ef, const int a, const int b, const double tol)
   {
      return SegDist(vtx[(size_t)a], vtx[(size_t)ef.v0], vtx[(size_t)ef.v1]) <= tol && SegDist(vtx[(size_t)b], vtx[(size_t)ef.v0], vtx[(size_t)ef.v1]) <= tol;
   }
   struct FeatNbrTally
   {
      int objects = 0;
      long faces = 0, slots = 0, slotCurve = 0, slotNone = 0, mism = 0;   // slotCurve: slots naming a curved feature; slotNone: slots with nothing adjoining (-1)
      double ms = 0.0;                                                     // BuildFeatNbrs' own time, build and check
   };
   inline std::map<std::string, FeatNbrTally> &FeatNbrTallies()   // (per object kind, since the last report)
   {
      static std::map<std::string, FeatNbrTally> t;
      return t;
   }
   inline std::vector<std::string> &FeatNbrMismLines()   // (one line per object with mismatches, since the last report)
   {
      static std::vector<std::string> v;
      return v;
   }
   inline void BuildFeatNbrs(Object &o, const std::string &kind)
   {
      const auto t0 = std::chrono::steady_clock::now();
      Features &ft = o.feat;
      FeatLinks &L = ft.links;
      const int R = (int)ft.regions.size(), E = (int)ft.edges.size(), G = (int)ft.grooves.size(), NV = (int)ft.curves.size(), CB = ft.CurveBase();
      constexpr double kOn = 1e-4;   // (a side runs on a curve: its middle within 0.1 mm of the curve's foot, the load's band for curves, BuildFeatLinks' kBand)
      double M = 0.0;
      for (const V3 &v : o.vtx)
         M = std::max(M, MaxAbs(v));
      const double tol = FitBand(M);   // (the match band at the object's size: BuildFeatLinks' tol)
      L.fold.assign((size_t)E, 0.0);
      for (int i = 0; i < E; i++)
         if (ft.edges[(size_t)i].ra >= 0 && ft.edges[(size_t)i].rb >= 0 && i < (int)L.tA.size())
            L.fold[(size_t)i] = ft.edges[(size_t)i].nb.Dot(L.tA[(size_t)i]);
      std::vector<std::vector<int>> rEdges((size_t)R);   // (each region's edge features from their ra / rb: the lookup without edgeOf and the check)
      for (int i = 0; i < E; i++)
         for (const int r : { ft.edges[(size_t)i].ra, ft.edges[(size_t)i].rb })
            if (r >= 0 && r < R)
               rEdges[(size_t)r].push_back(R + i);
      // corner feature c bounds face r: one of its edges (cEdge) has r as ra or rb (the slots' rule and the check's)
      const auto cornerBounds = [&](const int c, const int r) {
         const int k = c - R - E;
         bool bounds = false;
         if (k >= 0 && k + 1 < (int)L.cOff.size())
            for (int y = L.cOff[(size_t)k]; y < L.cOff[(size_t)k + 1] && !bounds; y++)
               bounds = ft.edges[(size_t)(L.cEdge[(size_t)y] - R)].ra == r || ft.edges[(size_t)(L.cEdge[(size_t)y] - R)].rb == r;
         return bounds;
      };
      long slotCurve = 0, slotNone = 0;
      long mSide = 0, mMiss = 0, mCorner = 0, mEnd = 0, mOut2 = 0, mGroove = 0, mCurve = 0;   // (the check's mismatches by kind, below)
      L.rOff.assign(1, 0);
      L.rSlot.clear();
      L.rCorner.clear();
      for (int r = 0; r < R; r++)
      {
         for (const std::vector<int> &Lp : ft.regions[(size_t)r].loops)
            for (size_t i = 0, j = Lp.size() - 1; i < Lp.size(); j = i++)   // (BuildOutline2D's order: out2.e's)
            {
               const int a = Lp[j], b = Lp[i];
               // only an edge feature bounding this face (ra or rb = r): edgeOf's when it does; else (a mesh edge on 3+ faces: edgeOf keeps one of its edge features; a table
               // without edgeOf: the bat's, a hinge side's) this face's edge holding both ends (EdgeOnFeat, BuildFeatLinks' rule)
               int id = -1;
               if (const auto it = L.edgeOf.find(EKey(a, b)); it != L.edgeOf.end() && (ft.edges[(size_t)(it->second - R)].ra == r || ft.edges[(size_t)(it->second - R)].rb == r))
                  id = it->second;
               else
                  for (const int x : rEdges[(size_t)r])
                     if (EdgeOnFeat(o.vtx, ft.edges[(size_t)(x - R)], a, b, tol))
                     {
                        id = x;
                        break;
                     }
               if (id < 0)
               {
                  const V3 mid = (o.vtx[(size_t)a] + o.vtx[(size_t)b]) * 0.5;
                  for (int ci = 0; ci < NV && id < 0; ci++)
                  {
                     RubberContact::CurveFoot cf;
                     if (RubberContact::CurveFootOf(ft.curves[(size_t)ci], mid, cf, true) && (cf.q - mid).Length() <= kOn)
                        id = CB + ci;
                  }
                  (id < 0 ? slotNone : slotCurve)++;
               }
               L.rSlot.push_back(id);
               // the side's end corner, only if one of its edges bounds this face (P1's load fault: a vertex inside this face's merged edge is a corner of other faces' edges)
               const int cn = b < (int)L.vCorner.size() ? L.vCorner[(size_t)b] : -1;
               L.rCorner.push_back(cn >= 0 && cornerBounds(cn, r) ? cn : -1);
            }
         L.rOff.push_back((int)L.rSlot.size());
      }
      L.grOff.assign((size_t)G + 1, 0);
      for (int i = 0; i < E && i < (int)L.gEdge.size(); i++)
         if (L.gEdge[(size_t)i] >= 0 && L.gEdge[(size_t)i] < G)
            L.grOff[(size_t)L.gEdge[(size_t)i] + 1]++;
      for (int g = 0; g < G; g++)
         L.grOff[(size_t)g + 1] += L.grOff[(size_t)g];
      L.grEdge.assign((size_t)L.grOff[(size_t)G], -1);
      {
         std::vector<int> fill(L.grOff.begin(), L.grOff.end() - 1);
         for (int i = 0; i < E && i < (int)L.gEdge.size(); i++)
            if (L.gEdge[(size_t)i] >= 0 && L.gEdge[(size_t)i] < G)
               L.grEdge[(size_t)fill[(size_t)L.gEdge[(size_t)i]]++] = R + i;
      }
      const auto curveIx = [&ft, NV](const RubberContact::CurveShape *s) { return NV > 0 && s >= ft.curves.data() && s < ft.curves.data() + NV ? (int)(s - ft.curves.data()) : -1; };
      L.cvOff.assign((size_t)NV + 1, 0);
      for (int r = 0; r < R; r++)
         for (const RubberContact::CurveShape *s : ft.regions[(size_t)r].over)
            if (const int ci = curveIx(s); ci >= 0)
               L.cvOff[(size_t)ci + 1]++;
            else
               mCurve++;   // (an over entry outside this object's curves)
      for (int ci = 0; ci < NV; ci++)
         L.cvOff[(size_t)ci + 1] += L.cvOff[(size_t)ci];
      L.cvReg.assign((size_t)L.cvOff[(size_t)NV], -1);
      {
         std::vector<int> fill(L.cvOff.begin(), L.cvOff.end() - 1);
         for (int r = 0; r < R; r++)
            for (const RubberContact::CurveShape *s : ft.regions[(size_t)r].over)
               if (const int ci = curveIx(s); ci >= 0)
                  L.cvReg[(size_t)fill[(size_t)ci]++] = r;
      }
      // the check: mSide a listed edge not bounding its face (neither ra nor rb); mMiss an edge with ra / rb not listed in that face; mCorner a listed corner none of whose
      // edges (cEdge) bounds the face; mEnd a listed edge's end corner not listed in the face; mOut2 a face whose slot count is not its out2 edge count; mGroove a groove's
      // listed edge whose gEdge is not that groove, or an edge with gEdge not listed in its groove; mCurve a curve's listed face whose over lacks it, or an over entry not
      // listed (or outside the object's curves)
      std::vector<int> ids, cns;
      for (int r = 0; r < R; r++)
      {
         const int s0 = L.rOff[(size_t)r], s1 = L.rOff[(size_t)r + 1];
         mOut2 += (size_t)(s1 - s0) != ft.regions[(size_t)r].out2.e.size();
         ids.assign(L.rSlot.begin() + s0, L.rSlot.begin() + s1);
         cns.assign(L.rCorner.begin() + s0, L.rCorner.begin() + s1);
         std::sort(ids.begin(), ids.end());
         std::sort(cns.begin(), cns.end());
         for (int x = s0; x < s1; x++)
         {
            const int id = L.rSlot[(size_t)x];
            if (id >= R && id < R + E)
            {
               const EdgeFeat &ef = ft.edges[(size_t)(id - R)];
               mSide += ef.ra != r && ef.rb != r;
               for (const int v : { ef.v0, ef.v1 })
                  if (v < (int)L.vCorner.size() && L.vCorner[(size_t)v] >= 0)
                     mEnd += !std::binary_search(cns.begin(), cns.end(), L.vCorner[(size_t)v]);
            }
            const int c = L.rCorner[(size_t)x];
            if (c >= 0)
               mCorner += !cornerBounds(c, r);
         }
         for (const int id : rEdges[(size_t)r])
            mMiss += !std::binary_search(ids.begin(), ids.end(), id);
      }
      for (int g = 0; g < G; g++)
         for (int y = L.grOff[(size_t)g]; y < L.grOff[(size_t)g + 1]; y++)
            mGroove += L.gEdge[(size_t)(L.grEdge[(size_t)y] - R)] != g;
      for (int i = 0; i < E && i < (int)L.gEdge.size(); i++)
         if (const int g = L.gEdge[(size_t)i]; g >= 0)
            mGroove += g >= G || std::find(L.grEdge.begin() + L.grOff[(size_t)g], L.grEdge.begin() + L.grOff[(size_t)g + 1], R + i) == L.grEdge.begin() + L.grOff[(size_t)g + 1];
      for (int ci = 0; ci < NV; ci++)
         for (int y = L.cvOff[(size_t)ci]; y < L.cvOff[(size_t)ci + 1]; y++)
         {
            const std::vector<const RubberContact::CurveShape *> &ov = ft.regions[(size_t)L.cvReg[(size_t)y]].over;
            mCurve += std::find(ov.begin(), ov.end(), &ft.curves[(size_t)ci]) == ov.end();
         }
      for (int r = 0; r < R; r++)
         for (const RubberContact::CurveShape *s : ft.regions[(size_t)r].over)
            if (const int ci = curveIx(s); ci >= 0)
               mCurve += std::find(L.cvReg.begin() + L.cvOff[(size_t)ci], L.cvReg.begin() + L.cvOff[(size_t)ci + 1], r) == L.cvReg.begin() + L.cvOff[(size_t)ci + 1];
      const long mism = mSide + mMiss + mCorner + mEnd + mOut2 + mGroove + mCurve;
      FeatNbrTally &t = FeatNbrTallies()[kind];
      t.objects++;
      t.faces += R;
      t.slots += (long)L.rSlot.size();
      t.slotCurve += slotCurve;
      t.slotNone += slotNone;
      t.mism += mism;
      t.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      if (mism > 0)
         FeatNbrMismLines().push_back("Feature neighbours: " + kind + " " + o.name + ": mismatches " + std::to_string(mism) + " (side " + std::to_string(mSide) + ", unlisted edge "
                                      + std::to_string(mMiss) + ", corner " + std::to_string(mCorner) + ", end corner " + std::to_string(mEnd) + ", out2 count " + std::to_string(mOut2)
                                      + ", groove " + std::to_string(mGroove) + ", curve " + std::to_string(mCurve) + ")");
   }
   // the load's report (contactsurfacehost.cpp FinderBuild, after every feature object is built): one line per object kind, one per object with mismatches; returns the
   // mismatches (the caller warns and notifies when > 0); the tallies restart
   inline long FeatNbrsReport(std::vector<std::string> &lines)
   {
      long mism = 0;
      char buf[320];
      for (const auto &[kind, t] : FeatNbrTallies())
      {
         std::snprintf(buf, sizeof(buf), "Feature neighbours (RoundCostDesign 6.5 P1): %s: %d objects, %ld faces, %ld outline slots (%ld a curved feature, %ld nothing adjoining), mismatches %ld, %.3f ms",
                       kind.c_str(), t.objects, t.faces, t.slots, t.slotCurve, t.slotNone, t.mism, t.ms);
         lines.push_back(buf);
         mism += t.mism;
      }
      for (const std::string &s : FeatNbrMismLines())
         lines.push_back(s);
      FeatNbrTallies().clear();
      FeatNbrMismLines().clear();
      return mism;
   }
   // ---- build 1 (runs/2026-12-13-lead29/brief_b1.md): a rubber's (static tube's) shape table, beside BuildTube: pts the centreline as the host reads it (ContactSurfaceHost m_ptsSI;
   // a closed ring repeats its first point at the end, the two one joint: BarsTube's rule), r the tube radius. vtx the joints; edges the segments i -> i + 1 (no regions: a free line);
   // corners the joints (a ring's point n - 1 is joint 0); links cOff / cEdge from the polyline (corner j: its segments j - 1, j); every feature rounded r; per edge the tube's
   // bend data from TubePre (the same arithmetic as ProbeTube's); the box tree as a mesh's. No faces: nothing of the mesh's checks reads it. The rubber's one read in play
   // (build 2: ContactSurfaceHost::RubberTable)
   inline void BuildRubberFeatures(Object &o, const std::vector<V3> &pts, const double r)
   {
      const int n = (int)pts.size();
      if (n < 2)
         return;
      const bool ring = pts[0].x == pts[n - 1].x && pts[0].y == pts[n - 1].y && pts[0].z == pts[n - 1].z;
      const int nv = ring ? n - 1 : n, ns = n - 1;
      if (nv < 2)
         return;
      Features &ft = o.feat;
      o.vtx.assign(pts.begin(), pts.begin() + nv);
      ft.edges.resize((size_t)ns);
      for (int i = 0; i < ns; i++)
      {
         EdgeFeat &ef = ft.edges[(size_t)i];
         ef.v0 = i;
         ef.v1 = i + 1 >= nv ? 0 : i + 1;
      }
      ft.freeEdges = ns;
      ft.corners.resize((size_t)nv);
      for (int j = 0; j < nv; j++)
         ft.corners[(size_t)j] = j;
      FeatLinks &L = ft.links;
      L.cOff.assign(1, 0);
      for (int j = 0; j < nv; j++)   // (corner j's segments: j - 1 (a chain's joint 0: none), then j (a chain's last joint: none); a ring's joint 0: 0 and ns - 1)
      {
         if (j > 0)
            L.cEdge.push_back(j - 1);
         if (j < ns)
            L.cEdge.push_back(j);
         if (j == 0 && ring)
            L.cEdge.push_back(ns - 1);
         L.cOff.push_back((int)L.cEdge.size());
      }
      L.vCorner.resize((size_t)nv);
      for (int j = 0; j < nv; j++)
         L.vCorner[(size_t)j] = ns + j;
      L.vEdge.assign((size_t)nv, -1);
      L.tA.assign((size_t)ns, V3());
      L.tB.assign((size_t)ns, V3());
      L.gEdge.assign((size_t)ns, -1);
      L.gCorner.assign((size_t)nv, -1);
      L.built = true;
      ft.round.assign((size_t)(ns + nv), r);
      ft.roundMax = r;
      RubberContact::TubePre pre;
      RubberContact::BuildTubePre(pre, pts.data(), n);
      ft.bend.resize((size_t)ns);
      for (int i = 0; i < ns; i++)
      {
         Features::EdgeBend &b = ft.bend[(size_t)i];
         b.k = 0.5 * (pre.kap[(size_t)i] + pre.kap[(size_t)i + 1]);
         const int j = std::min(std::max(i, 1), n - 2);
         b.dnx = pre.dnx[(size_t)j];
         b.dny = pre.dny[(size_t)j];
         b.ok = pre.dnOk[(size_t)j] != 0;
      }
      const int N = ft.Count();
      ft.order.resize((size_t)N);
      for (int i = 0; i < N; i++)
         ft.order[(size_t)i] = i;
      RubberContact::BuildTree(ft.nodes, ft.order, [&o](const int i, V3 &lo, V3 &hi) { FeatureBox(o, i, lo, hi); }, 0, N, 4);
      ft.bytes = sizeof(Features) + ft.edges.size() * sizeof(EdgeFeat) + ft.corners.size() * sizeof(int) + ft.nodes.size() * sizeof(RubberContact::FinderNode)
                 + ft.order.size() * sizeof(int) + (L.cOff.size() + L.cEdge.size() + L.vCorner.size() + L.vEdge.size() + L.gEdge.size() + L.gCorner.size()) * sizeof(int)
                 + (L.tA.size() + L.tB.size() + o.vtx.size()) * sizeof(V3) + ft.round.size() * sizeof(double) + ft.bend.size() * sizeof(Features::EdgeBend);
      BuildFeatNbrs(o, "rubber tube table");   // (RoundCostDesign 6.5 P1: a free line: no regions, folds 0)
   }

   // ---- the check (core_surfaces 2): distances of a point to the object as today holds it (its faces) and as held here (closed forms) ----
   inline double TodayDist(const Object &o, const V3 &p, int &face, int *kindOut = nullptr, V3 *qOut = nullptr)   // (kind: ClosestOnTriangle's, q: the nearest point)
   {
      double best = 1e30;
      face = -1;
      for (size_t f = 0; f < o.faces.size(); f++)
         if (o.ok[f])
         {
            int kind;
            const V3 q = RubberContact::ClosestOnTriangle(o.faces[f], p, kind);
            if (const double d = (p - q).Length(); d < best)
            {
               best = d;
               face = (int)f;
               if (kindOut != nullptr)
                  *kindOut = kind;
               if (qOut != nullptr)
                  *qOut = q;
            }
         }
      return best;
   }
   inline double RingDist(const Ring &r, const V3 &p)   // to the circle of radius a
   {
      const V3 w = p - r.c;
      return std::hypot(std::hypot(w.Dot(r.e1), w.Dot(r.e2)) - r.a, w.Dot(r.n));
   }
   // a flat: plane + outline (its ring loops read as their circles); viaRing: the answer is a ring's circle
   inline double FlatDist(const Object &o, const Flat &fl, const V3 &p, bool &viaRing)
   {
      V3 e1, e2;
      Basis(fl.n, e1, e2);
      const double h = fl.n.Dot(p) - fl.d, qx = p.Dot(e1), qy = p.Dot(e2);
      bool in = false;
      std::vector<int> rs;
      for (size_t i = 0; i < fl.outline.size(); i++)
      {
         if (fl.outlineRing[i] >= 0)
         {
            if (std::find(rs.begin(), rs.end(), fl.outlineRing[i]) == rs.end())
               rs.push_back(fl.outlineRing[i]);
            continue;
         }
         const V3 &A = o.vtx[fl.outline[i][0]], &B = o.vtx[fl.outline[i][1]];
         const double ax = A.Dot(e1), ay = A.Dot(e2), bx = B.Dot(e1), by = B.Dot(e2);
         if ((ay > qy) != (by > qy) && qx < ax + (qy - ay) * (bx - ax) / (by - ay))
            in = !in;
      }
      for (const int r : rs)
      {
         const Ring &R = o.rings[r];
         const V3 w = p - R.c;
         if (std::hypot(w.Dot(R.e1), w.Dot(R.e2)) < R.a)
            in = !in;
      }
      viaRing = false;
      if (in)
         return std::abs(h);
      double best = 1e30;
      for (size_t i = 0; i < fl.outline.size(); i++)
         if (fl.outlineRing[i] < 0)
            best = std::min(best, SegDist(p, o.vtx[fl.outline[i][0]], o.vtx[fl.outline[i][1]]));
      for (const int r : rs)
         if (const double d = RingDist(o.rings[r], p); d < best)
         {
            best = d;
            viaRing = true;
         }
      return best;
   }
   // to the cylinder of radius a from t0 to t1 along its axis (a tube without end caps): the nearest point of it
   inline double CylDist(const Cylinder &c, const V3 &p)
   {
      const V3 w = p - c.c;
      const double t = w.Dot(c.u), x = w.Dot(c.e1), y = w.Dot(c.e2), rho = std::hypot(x, y);
      const double dt = t < c.t0 ? c.t0 - t : t > c.t1 ? t - c.t1 : 0.0;
      return std::hypot(rho - c.a, dt);
   }
   // the check's sample points over an object: about 300 of its faces (every F / 300-th), at each 5 mm off its centre on both sides, and near each edge
   template <class Fn> inline void ForSamples(const Object &o, const Fn &one)
   {
      const int F = (int)o.faces.size();
      const int stride = std::max(1, F / 300);
      for (int f = 0; f < F; f += stride)
      {
         if (!o.ok[f])
            continue;
         const SurfaceTri &t = o.faces[f];
         const V3 cen = (t.a + t.b + t.c) / 3.0;
         for (const double s : { 1.0, -1.0 })
            one(cen + t.n * (5e-3 * s));
         const V3 *v[3] = { &t.a, &t.b, &t.c };
         for (int e = 0; e < 3; e++)   // near each edge: 1 mm outside and inside it in the face's plane, 3 mm off the plane on both sides; and over its first vertex
         {
            const V3 &A = *v[e], &B = *v[(e + 1) % 3], &C = *v[(e + 2) % 3];
            const V3 m = (A + B) * 0.5, d = B - A;
            V3 w = (C - m) - d * ((C - m).Dot(d) / d.Dot(d));
            if (!(w.Length() > 0.0))
               continue;
            w = w / w.Length();
            for (const double s : { 1.0, -1.0 })
            {
               one(m - w * 1e-3 + t.n * (3e-3 * s));
               one(m + w * 1e-3 + t.n * (3e-3 * s));
               one(A - w * 1e-3 + t.n * (2e-3 * s));
            }
         }
      }
   }
   inline void Check(Object &o)
   {
      if (!o.mesh || o.faces.empty())
         return;
      double M = 0.0;
      for (const V3 &v : o.vtx)
         M = std::max(M, MaxAbs(v));
      const double band = std::sqrt(3.0) * std::ldexp(M, -24) * 4.0;   // FlatHeight's band at the object's size, l summing to at most 3 (a point near its face)
      const double fitB = FitBand(M);   // a shape's or ring's vertices lie on its fitted circle within this band (so its bound is corner-to-side plus it)
      // each sample is judged by what it is near: an exact cylinder (today's nearest face is one of its facets, or the held answer is it): bound its corner-to-side
      // rc - a + fitB; a ring (the held answer is its circle, or the sample's foot lies between its circle and its corners on today's or the held flat): rc - a + fitB;
      // else a flat: within the float band
      const auto ringNear = [&o, fitB](const int fi, const V3 &p, double &bound) {
         bool isNear = false;
         if (fi < 0)
            return false;
         for (const int r : o.flats[fi].outlineRing)
            if (r >= 0)
            {
               const Ring &R = o.rings[r];
               const V3 w = p - R.c;
               const double rho = std::hypot(w.Dot(R.e1), w.Dot(R.e2));
               if (rho >= R.a - 1e-9 && rho <= R.rc + 1e-9)
               {
                  isNear = true;
                  bound = std::max(bound, R.rc - R.a + fitB);
               }
            }
         return isNear;
      };
      char note[512];
      const auto one = [&](const V3 &p) {
         int tf;
         const double today = TodayDist(o, p, tf);
         double held = 1e30;
         int hf = -1, hc = -1;
         bool hr = false;
         for (int fi = 0; fi < (int)o.flats.size(); fi++)
         {
            bool viaRing;
            if (const double d = FlatDist(o, o.flats[fi], p, viaRing); d < held)
            {
               held = d;
               hf = fi;
               hr = viaRing;
            }
         }
         for (size_t c = 0; c < o.cyl.size(); c++)
            if (const double d = CylDist(o.cyl[c], p); d < held)
            {
               held = d;
               hc = (int)c;
               hf = -1;
               hr = false;
            }
         int hrim = -1;   // the held answer is a rim ring or arc (not on a flat's outline)
         for (size_t r = 0; r < o.rings.size(); r++)
            if (o.rings[r].flat < 0)
               if (const double d = RingDist(o.rings[r], p); d < held)
               {
                  held = d;
                  hrim = (int)r;
                  hc = -1;
                  hf = -1;
                  hr = false;
               }
         const double diff = std::abs(held - today);
         const int tflat = tf >= 0 ? o.flatOf[tf] : -1, tcyl = tf >= 0 ? o.cylOf[tf] : -1;
         o.samples++;
         double bound = 0.0;
         if (hrim >= 0)
         {
            bound = o.rings[hrim].rc - o.rings[hrim].a + fitB;
            o.nRing++;
            o.maxRing = std::max(o.maxRing, diff);
            const double rel = bound > 0.0 ? diff / bound : 0.0;
            if (rel > o.maxRingRel && rel > 1.0)
            {
               std::snprintf(note, sizeof(note), "rim worst at (%.6f, %.6f, %.6f) m: today %.4g m (face %d, flat %d), held %.4g m (rim %d: r %.4g m, %d sides), bound %.3g m", p.x, p.y, p.z, today, tf, tflat, held, hrim,
                             o.rings[hrim].a, o.rings[hrim].sides, bound);
               o.noteRing = note;
            }
            o.maxRingRel = std::max(o.maxRingRel, rel);
         }
         else if (tcyl >= 0 || hc >= 0)
         {
            if (tcyl >= 0)
               bound = o.cyl[tcyl].rc - o.cyl[tcyl].a + fitB;
            if (hc >= 0)
               bound = std::max(bound, o.cyl[hc].rc - o.cyl[hc].a + fitB);
            o.nCyl++;
            o.maxCyl = std::max(o.maxCyl, diff);
            const double rel = bound > 0.0 ? diff / bound : 0.0;
            if (rel > o.maxCylRel && rel > 1.0)
            {
               std::snprintf(note, sizeof(note), "shape worst at (%.6f, %.6f, %.6f) m: today %.4g m (face %d, flat %d, shape %d), held %.4g m (flat %d, shape %d), bound %.3g m", p.x, p.y, p.z, today, tf, tflat, tcyl, held, hf, hc, bound);
               o.noteShape = note;
            }
            o.maxCylRel = std::max(o.maxCylRel, rel);
         }
         else if (hr | ringNear(hf, p, bound) | ringNear(tflat, p, bound))
         {
            if (hr)
               for (const int r : o.flats[hf].outlineRing)
                  if (r >= 0)
                     bound = std::max(bound, o.rings[r].rc - o.rings[r].a + fitB);
            o.nRing++;
            o.maxRing = std::max(o.maxRing, diff);
            o.maxRingRel = std::max(o.maxRingRel, bound > 0.0 ? diff / bound : 0.0);
         }
         else
         {
            o.nFlat++;
            o.maxFlat = std::max(o.maxFlat, diff);
            const double rel = diff / band;
            if (rel > o.maxFlatOverBand && rel > 1.0)
            {
               std::snprintf(note, sizeof(note), "flat worst at (%.6f, %.6f, %.6f) m: today %.4g m (face %d, flat %d), held %.4g m (flat %d, dev/band %.2g)", p.x, p.y, p.z, today, tf, tflat, held, hf, hf >= 0 ? o.flats[hf].devBand : 0.0);
               o.noteFlat = note;
            }
            o.maxFlatOverBand = std::max(o.maxFlatOverBand, rel);
         }
      };
      ForSamples(o, one);
   }

   // ---- the feature check (core_surfaces 2, static features piece 1) at the same sample points p: (a) the nearest distance over the features (region: plane distance where
   // p's projection is inside its outline; edge: to its segment where the foot lies inside it; corner: to its point) against today's (ClosestOnTriangle over the faces), over
   // the float band; (b) the nearest feature's kind against today's closest kind (a face edge or vertex inside a region read as the region; a vertex on an outline that is not
   // a corner as an edge); (c) the features the index finds within the standard ball's radius + 2 mm of p against a full scan of their boxes, and every feature truly within
   // that distance found ----
   inline double RegionInsideDist(const Object &o, const Region &rg, const V3 &p)   // |height| when p's projection is inside the outline (even-odd), else 1e30
   {
      const double qx = p.Dot(rg.e1), qy = p.Dot(rg.e2);
      bool in = false;
      for (const auto &L : rg.loops)
         for (size_t i = 0, j = L.size() - 1; i < L.size(); j = i++)
         {
            const V3 &A = o.vtx[L[j]], &B = o.vtx[L[i]];
            const double ax = A.Dot(rg.e1), ay = A.Dot(rg.e2), bx = B.Dot(rg.e1), by = B.Dot(rg.e2);
            if ((ay > qy) != (by > qy) && qx < ax + (qy - ay) * (bx - ax) / (by - ay))
               in = !in;
         }
      return in ? std::abs(rg.n.Dot(p) - rg.d) : 1e30;
   }
   inline double EdgeInsideDist(const V3 &p, const V3 &a, const V3 &b)   // to the segment's line where the foot lies strictly inside it, else 1e30 (its ends are corners)
   {
      const V3 d = b - a;
      const double dd = d.Dot(d);
      if (!(dd > 0.0))
         return 1e30;
      const double t = (p - a).Dot(d) / dd;
      return t > 0.0 && t < 1.0 ? (p - (a + d * t)).Length() : 1e30;
   }
   // piece 5a (brief_5a2 decision 6): the grooves are left out of this check (core_surfaces 2): it compares today's face kinds (region, edge, corner) and the index for those
   // only (N = GrooveBase); a sample near a groove's floor faces finds no feature of its own kind there
   inline void CheckFeatures(Object &o)
   {
      Features &ft = o.feat;
      if (!o.mesh || o.faces.empty())
         return;
      constexpr double kBallR = 0.5 * 1.0625 * 0.0254;   // the standard ball (1 1/16 in), m: (c)'s reach is kBallR + 2 mm
      double M = 0.0;
      for (const V3 &v : o.vtx)
         M = std::max(M, MaxAbs(v));
      const double band = std::sqrt(3.0) * std::ldexp(M, -24) * 4.0;   // as Check: FlatHeight's band at the object's size
      const int R = (int)ft.regions.size(), E = (int)ft.edges.size(), N = ft.GrooveBase(), F = (int)o.faces.size();   // (piece 5a: the grooves left out)
      // today's kinds read on the features: each region's outline edges and vertices, the corners
      std::unordered_map<uint64_t, std::vector<int>> outE;
      std::vector<std::vector<int>> outV(o.vtx.size());
      for (int r = 0; r < R; r++)
         for (const auto &L : ft.regions[r].loops)
            for (size_t i = 0, j = L.size() - 1; i < L.size(); j = i++)
            {
               outE[EKey(L[j], L[i])].push_back(r);
               outV[L[i]].push_back(r);
            }
      std::vector<char> isCorner(o.vtx.size(), 0);
      for (const int v : ft.corners)
         isCorner[v] = 1;
      const auto has = [](const std::vector<int> &l, const int r) { return std::find(l.begin(), l.end(), r) != l.end(); };
      static const char *const kName[3] = { "region", "edge", "corner" };
      std::vector<int> found, scan;
      std::vector<double> regMin(R);
      char note[512];
      const auto one = [&](const V3 &p) {
         int tf = -1, tk = 0;
         V3 tq;
         const double today = TodayDist(o, p, tf, &tk, &tq);
         if (tf < 0)
            return;
         ft.samples++;
         // the features, full scan: the nearest and its kind
         double best = 1e30;
         int bid = -1;
         for (int i = 0; i < N; i++)
         {
            const double d = i < R ? RegionInsideDist(o, ft.regions[i], p)
               : i < R + E ? EdgeInsideDist(p, o.vtx[ft.edges[i - R].v0], o.vtx[ft.edges[i - R].v1]) : (p - o.vtx[ft.corners[i - R - E]]).Length();
            if (d < best)
            {
               best = d;
               bid = i;
            }
         }
         const double diff = std::abs(best - today), rel = diff / band;
         ft.worst = std::max(ft.worst, diff);
         if (rel > ft.worstBand)
         {
            ft.worstBand = rel;
            std::snprintf(note, sizeof(note), "worst at (%.6f, %.6f, %.6f) m: today %.6g m (face %d, kind %d), features %.6g m (feature %d)", p.x, p.y, p.z, today, tf, tk, best, bid);
            ft.noteWorst = note;
         }
         // (b) the kinds
         const SurfaceTri &t = o.faces[tf];
         const int tr = ft.regionOf[tf];
         int tkind = 0;
         if (tk == 2)
         {
            const auto same = [&tq](const V3 &q) { return tq.x == q.x && tq.y == q.y && tq.z == q.z; };   // (ClosestOnTriangle returns the vertex itself)
            const int v = same(t.a) ? o.tri[tf][0] : same(t.b) ? o.tri[tf][1] : o.tri[tf][2];
            tkind = isCorner[v] ? 2 : has(outV[v], tr) ? 1 : 0;
         }
         else if (tk == 1)
         {
            const V3 *vv[3] = { &t.a, &t.b, &t.c };
            int e = 0;
            double de = 1e30;
            for (int k = 0; k < 3; k++)
               if (const double d = SegDist(tq, *vv[k], *vv[(k + 1) % 3]); d < de)
               {
                  de = d;
                  e = k;
               }
            const auto it = outE.find(EKey(o.tri[tf][e], o.tri[tf][(e + 1) % 3]));
            tkind = it != outE.end() && has(it->second, tr) ? 1 : 0;
         }
         const int fkind = bid < 0 ? -1 : bid < R ? 0 : bid < R + E ? 1 : 2;
         if (fkind != tkind)
         {
            ft.kindMism++;
            // a tie: the nearest feature of today's kind lies within the float band of the nearest feature (the point is as near to both); else real
            double dk = 1e30;
            const int k0 = tkind == 0 ? 0 : tkind == 1 ? R : R + E, k1 = tkind == 0 ? R : tkind == 1 ? R + E : N;
            for (int i = k0; i < k1; i++)
               dk = std::min(dk, i < R ? RegionInsideDist(o, ft.regions[i], p)
                                       : i < R + E ? EdgeInsideDist(p, o.vtx[ft.edges[i - R].v0], o.vtx[ft.edges[i - R].v1]) : (p - o.vtx[ft.corners[i - R - E]]).Length());
            const std::string key = std::string(kName[tkind]) + " -> " + (fkind < 0 ? "none" : kName[fkind]) + (std::abs(dk - best) <= band ? " tie" : " REAL");
            if (ft.mism[key]++ == 0)
            {
               std::snprintf(note, sizeof(note), "(%.6f, %.6f, %.6f) m: today %.6g m (face %d, region %d, kind %d), features %.6g m (feature %d), nearest of today's kind %.6g m", p.x, p.y, p.z, today, tf, tr, tk, best, bid, dk);
               ft.mismNote[key] = note;
            }
         }
         // (c) the index against a full scan of the boxes, and every feature truly within reach found
         const double r = kBallR + 2e-3, r2 = r * r;
         found.clear();
         RubberContact::QueryTree(ft.nodes, ft.order, [&o](const int i, V3 &lo, V3 &hi) { FeatureBox(o, i, lo, hi); }, p, r2, found);
         found.erase(std::remove_if(found.begin(), found.end(), [N](const int i) { return i >= N; }), found.end());   // (piece 5a: the grooves are not in this check)
         std::sort(found.begin(), found.end());
         scan.clear();
         for (int i = 0; i < N; i++)
         {
            V3 lo, hi;
            FeatureBox(o, i, lo, hi);
            if (RubberContact::BoxD2(lo, hi, p) <= r2)
               scan.push_back(i);
         }
         if (found != scan)
         {
            size_t i = 0, j = 0;
            while (i < found.size() || j < scan.size())
               if (j == scan.size() || (i < found.size() && found[i] < scan[j]))
                  i++, ft.idxDiff++;
               else if (i == found.size() || scan[j] < found[i])
                  j++, ft.idxDiff++;
               else
                  i++, j++;
         }
         std::fill(regMin.begin(), regMin.end(), 1e30);
         for (int f = 0; f < F; f++)
            if (o.ok[f] && ft.regionOf[f] >= 0)
            {
               int k;
               regMin[ft.regionOf[f]] = std::min(regMin[ft.regionOf[f]], (p - RubberContact::ClosestOnTriangle(o.faces[f], p, k)).Length());
            }
         for (int i = 0; i < N; i++)
         {
            const double d = i < R ? regMin[i] : i < R + E ? SegDist(p, o.vtx[ft.edges[i - R].v0], o.vtx[ft.edges[i - R].v1]) : (p - o.vtx[ft.corners[i - R - E]]).Length();
            if (d <= r && !std::binary_search(found.begin(), found.end(), i))
               ft.idxMiss++;
         }
      };
      ForSamples(o, one);
   }

   // ---- static features piece 2 (StaticSurfaceDesign 7.3 piece 2; runs/2026-12-07-surface-p2/brief.md): the feature read, plain SI ----
   // the links the read needs, built once at load for every static mesh host (contactsurfacehost.cpp FinderBuild) and slide mesh (BuildOwnObject)
   // a region's outline in its 2-D frame and, past 16 edges, its row index (Region::out2), at load
   inline void BuildOutline2D(Region &rg, const std::vector<V3> &vtx)
   {
      rg.out2.e.clear();
      for (const auto &Lp : rg.loops)
         for (size_t i = 0, j = Lp.size() - 1; i < Lp.size(); j = i++)
         {
            const V3 &A = vtx[Lp[j]], &B = vtx[Lp[i]];
            rg.out2.e.push_back({ A.Dot(rg.e1), A.Dot(rg.e2), B.Dot(rg.e1), B.Dot(rg.e2) });
         }
      rg.out2.Index();
   }
   inline uint32_t &FeatEpoch()   // counts feature builds: the region-test cache's key
   {
      static uint32_t e = 0;
      return e;
   }
   // the one dead-marking pass over a curve's on test (brief_dedup3 row 12: rims, loops, mesh rings, seams): edgeOn(i) the counter of the curve edge i lies on (nullptr: none),
   // then took(i), its regions' part (Region::over); cornerOn(k) the counter of the curve corner k lies on. A feature not dead before is marked dead and counted
   template <class EdgeOn, class Took, class CornerOn>
   inline void MarkDeadOn(Features &ft, const int R, const EdgeOn &edgeOn, const Took &took, const CornerOn &cornerOn)
   {
      const int E = (int)ft.edges.size(), NC = (int)ft.corners.size();
      for (int i = 0; i < E; i++)
         if (int *const n = edgeOn(i))
         {
            if (!ft.dead[R + i])
            {
               ft.dead[R + i] = 1;
               (*n)++;
            }
            took(i);
         }
      for (int k = 0; k < NC; k++)
         if (int *const n = cornerOn(k); n != nullptr && !ft.dead[R + E + k])
         {
            ft.dead[R + E + k] = 1;
            (*n)++;
         }
   }
   // a region's outline takes curve tc where it runs on it (Region::over), once; counted in n
   inline void TakeOver(Region &rg, const RubberContact::CurveShape *tc, int &n)
   {
      if (std::find(rg.over.begin(), rg.over.end(), tc) == rg.over.end())
      {
         rg.over.push_back(tc);
         n++;
      }
   }
   inline void BuildFeatLinks(Object &o)
   {
      Features &ft = o.feat;
      FeatLinks &L = ft.links;
      if (L.built || !o.mesh || o.faces.empty())
         return;
      L.built = true;
      const int R = (int)ft.regions.size(), E = (int)ft.edges.size(), nv = (int)o.vtx.size(), F = (int)o.faces.size(), NC = (int)ft.corners.size();
      L.vCorner.assign(nv, -1);
      L.vEdge.assign(nv, -1);
      for (int k = 0; k < NC; k++)
         L.vCorner[ft.corners[k]] = R + E + k;
      L.cOff.assign(NC + 1, 0);
      for (const EdgeFeat &e : ft.edges)
         for (const int v : { e.v0, e.v1 })
            L.cOff[L.vCorner[v] - R - E + 1]++;
      for (int k = 0; k < NC; k++)
         L.cOff[k + 1] += L.cOff[k];
      L.cEdge.assign(L.cOff[NC], -1);
      {
         std::vector<int> fill(L.cOff.begin(), L.cOff.end() - 1);
         for (int i = 0; i < E; i++)
            for (const int v : { ft.edges[i].v0, ft.edges[i].v1 })
               L.cEdge[fill[L.vCorner[v] - R - E]++] = R + i;
      }
      double M = 0.0;
      for (const V3 &v : o.vtx)
         M = std::max(M, MaxAbs(v));
      L.band = std::sqrt(3.0) * std::ldexp(M, -24) * 4.0;
      const double tol = FitBand(M);   // (a merged edge's inner vertices lie within FitBand of its line: BuildFeatures)
      // each outline mesh edge (LinkFaces' pairing, as BuildFeatures) -> the edge feature of its region pair whose segment holds both its ends
      std::map<std::pair<int, int>, std::vector<int>> byPair;
      for (int i = 0; i < E; i++)
         byPair[std::make_pair(std::min(ft.edges[i].ra, ft.edges[i].rb), std::max(ft.edges[i].ra, ft.edges[i].rb))].push_back(R + i);
      L.tA.assign(E, V3());
      L.tB.assign(E, V3());
      std::vector<std::array<int, 3>> nb;
      std::vector<std::array<int8_t, 3>> fold;
      RubberContact::LinkFaces(o.faces, o.tri, nb, fold);
      for (int f = 0; f < F; f++)
         if (o.ok[f] && ft.regionOf[f] >= 0)
            for (int e = 0; e < 3; e++)
            {
               const int a = o.tri[f][e], b = o.tri[f][(e + 1) % 3], ra = ft.regionOf[f];
               int g = nb[f][e];
               if (g >= 0 && !o.ok[g])
                  g = -1;
               const int rb = g >= 0 ? ft.regionOf[g] : -1;
               if (g >= 0 && rb == ra)
                  continue;
               const auto it = byPair.find(std::make_pair(std::min(ra, rb), std::max(ra, rb)));
               if (it == byPair.end())
                  continue;
               for (const int id : it->second)
               {
                  const EdgeFeat &ef = ft.edges[id - R];
                  if (EdgeOnFeat(o.vtx, ef, a, b, tol))
                  {
                     // piece 2b: this face's side of the edge (its region ra or rb): t in that region's plane, normal to the edge, toward the face's third vertex
                     const int side = ra == ef.ra ? 0 : ra == ef.rb ? 1 : -1;
                     V3 &ts = side == 0 ? L.tA[id - R] : L.tB[id - R];
                     if (side >= 0 && ts.Dot(ts) == 0.0)
                     {
                        V3 t = (side == 0 ? ef.na : ef.nb).Cross(o.vtx[ef.v1] - o.vtx[ef.v0]);
                        const double tl = t.Length();
                        if (tl > 0.0)
                        {
                           t = t / tl;
                           ts = t.Dot(o.vtx[o.tri[f][(e + 2) % 3]] - o.vtx[a]) < 0.0 ? t * -1.0 : t;
                        }
                     }
                     L.edgeOf[EKey(a, b)] = id;
                     for (const int v : { a, b })
                        if (L.vCorner[v] < 0)
                           L.vEdge[v] = id;
                     break;
                  }
               }
            }
      L.unoriented = 0;
      for (int i = 0; i < E; i++)
         L.unoriented += (L.tA[i].Dot(L.tA[i]) == 0.0) + (ft.edges[i].rb >= 0 && L.tB[i].Dot(L.tB[i]) == 0.0);
      // piece 2b: each feature's float band (the compare's depth tolerance): a region FitBand at its faces' size, an edge the larger of its regions', a corner of its edges'
      L.fBand.assign(ft.Count(), 0.0);
      for (int r = 0; r < R; r++)
         L.fBand[r] = FitBand(std::max(MaxAbs(ft.regions[r].lo), MaxAbs(ft.regions[r].hi)));
      for (int i = 0; i < E; i++)
         L.fBand[R + i] = std::max(L.fBand[ft.edges[i].ra], ft.edges[i].rb >= 0 ? L.fBand[ft.edges[i].rb] : 0.0);
      for (int k = 0; k < NC; k++)
         for (int x = L.cOff[k]; x < L.cOff[k + 1]; x++)
            L.fBand[R + E + k] = std::max(L.fBand[R + E + k], L.fBand[L.cEdge[x]]);
      ft.shapes.resize(R);   // piece 4: each region's plain geometry (a pointer to the region's 2-D outline: nothing is added to the regions after this)
      for (int r = 0; r < R; r++)
      {
         RubberContact::RegionShape &sh = ft.shapes[r];
         sh.n = ft.regions[r].n;
         sh.e1 = ft.regions[r].e1;
         sh.e2 = ft.regions[r].e2;
         sh.d = ft.regions[r].d;
         sh.out = &ft.regions[r].out2;   // (regions are not added to after this)
         sh.over = &ft.regions[r].over;   // (surface bundle B: filled below, the same rule as the read's, RubberContact::CurveDecides)
         BuildOutline2D(ft.regions[r], o.vtx);   // (lead 24 cost fix)
      }
      // piece 5a (lead decision 3): the edges and corners on a groove's held boundary (the rim along the top, the square end's bottom): an open edge whose both ends lie within
      // 0.1 mm of the cylinder in plan at -0.1 mm <= sp <= Lg + 0.1 mm and at most 0.1 mm over the top, the cylinder holding one side of
      // it only (tested 0.5 mm along the cylinder's tangent at its middle, normal to the edge): the edge presses only where the groove does not hold c (EdgeOffGroove). A corner
      // whose vertex lies so: the cylinder is an incident surface (it presses only where the groove does not hold c)
      L.gEdge.assign(E, -1);
      L.gCorner.assign(NC, -1);
      {
         constexpr double kBand = 1e-4, kSide = 5e-4;
         const auto onBound = [&](const GrooveFeat &g, const V3 &v) {
            double s, rho;
            V3 m;
            const double sp = g.PlanS(v);   // (s in plan: brief_5a2 decision 5)
            return g.Foot(v, s, rho, m) && std::abs(rho - g.Rg) <= kBand && sp >= -kBand && sp <= g.Lg + kBand && v.z <= g.top + kBand;
         };
         for (int gi = 0; gi < (int)ft.grooves.size(); gi++)
         {
            GrooveFeat &g = ft.grooves[gi];
            L.fBand[ft.GrooveBase() + gi] = FitBand(std::max(MaxAbs(g.lo), MaxAbs(g.hi)));
            for (int i = 0; i < E; i++)
            {
               const EdgeFeat &ef = ft.edges[i];
               if (ef.rb >= 0 || L.gEdge[i] >= 0 || !onBound(g, o.vtx[ef.v0]) || !onBound(g, o.vtx[ef.v1]))
                  continue;
               const V3 p = (o.vtx[ef.v0] + o.vtx[ef.v1]) * 0.5, ed = o.vtx[ef.v1] - o.vtx[ef.v0];
               double s, rho;
               V3 m;
               if (!g.Foot(p, s, rho, m))
                  continue;
               V3 t = m.Cross(ed);   // (in the cylinder's tangent plane at p, normal to the edge)
               const double tl = t.Length();
               if (!(tl > 0.0))
                  continue;
               t = t / tl;
               const V3 q = g.a0 + g.u * s + m * g.Rg;   // (p's point on the cylinder)
               const bool plus = g.Holds(q + t * kSide - m * kSide), minus = g.Holds(q - t * kSide - m * kSide);
               if (plus == minus)
                  continue;   // (neither or both sides held: not on its boundary)
               L.gEdge[i] = gi;
               g.rimEdges++;
            }
            for (int k = 0; k < NC; k++)
               if (L.gCorner[k] < 0 && onBound(g, o.vtx[ft.corners[k]]))
               {
                  bool bounds = false;   // (one of its edges bounds the groove)
                  for (int x = L.cOff[k]; x < L.cOff[k + 1]; x++)
                     bounds = bounds || L.gEdge[L.cEdge[x] - R] == gi;
                  if (bounds)
                  {
                     L.gCorner[k] = gi;
                     g.rimCorners++;
                  }
               }
         }
      }
      // surface bundle B (D3): the cut's polygon edges and corners a rim's curved features take: an edge with both ends on one rim's polygon (OnRim: its top rim, the wall's bottom;
      // a wall's vertical end edges too), a corner on any rim's polygon; they are read by nothing (Features::dead). A top region on such an edge (horizontal at the rim's height) takes the rim's top curve for its outline there (Region::over)
      if (!ft.rims.empty() || !ft.loops.empty() || !ft.meshRings.empty())   // (P1b: the read author shapes' end rings too)
      {
         constexpr double kBand = 1e-4;
         ft.dead.assign(ft.Count(), 0);
         std::vector<int> topCurve(ft.rims.size(), -1);
         for (int ci = 0; ci < (int)ft.curves.size(); ci++)
            if (ft.curveRim[ci] >= 0 && topCurve[ft.curveRim[ci]] < 0)   // (part G2: a chain arc has no rim)
               topCurve[ft.curveRim[ci]] = ci;   // (each rim's first feature: its top rim)
         int rimAt = -1;   // (the first rim edge i lies on)
         MarkDeadOn(
            ft, R,
            [&](const int i) -> int * {
               for (rimAt = 0; rimAt < (int)ft.rims.size(); rimAt++)
                  if (OnRim(ft.rims[rimAt], o.vtx[ft.edges[i].v0]) && OnRim(ft.rims[rimAt], o.vtx[ft.edges[i].v1]))
                     return &ft.rims[rimAt].edges;
               return nullptr;
            },
            [&](const int i) {
               RimIn &m = ft.rims[rimAt];
               if (m.inLoop || topCurve[rimAt] < 0)   // (brief_ring2 L1: a loop's arc: the loop decides its regions, below)
                  return;
               for (const int r : { ft.edges[i].ra, ft.edges[i].rb })
                  if (r >= 0 && std::abs(ft.regions[r].n.z) > 0.999 && std::abs(ft.regions[r].d / ft.regions[r].n.z - m.c.z) <= kBand)
                     TakeOver(ft.regions[r], &ft.curves[topCurve[rimAt]], m.regions);
            },
            [&](const int k) -> int * {
               for (RimIn &m : ft.rims)
                  if (OnRim(m, o.vtx[ft.corners[k]]))
                     return &m.corners;
               return nullptr;
            });
         // brief_ring2 L1: each rim loop takes the cut's polygon rim: an edge with both ends on the loop (plan distance within its band, at the top or the walls' bottom) that lies
         // in the top (or, with a bottom loop, the bottom) plane, or a vertical edge on a declared arc's wall (the cylinder's, as a circle rim's); a corner on it at the top or the
         // bottom loop's height. A top region on such a top edge takes the loop for its outline there (Region::over; CurveDecides)
         for (LoopIn &m : ft.loops)
         {
            if (m.topCurve < 0)
               continue;
            const RubberContact::CurveShape *tc = &ft.curves[m.topCurve];
            const RubberContact::RimLoop &Lp = *tc->loop;
            const bool bot = m.botCurve >= 0;
            const auto onLoop = [&](const V3 &v, int &seg, bool &atTop, bool &atBot) {
               double u;
               V3 q, tg;
               const V3 p(v.x, v.y, Lp.z);
               seg = RubberContact::LoopNearest(Lp, p, u, q, tg);
               atTop = std::abs(v.z - m.top) <= kBand;
               atBot = m.walls && std::abs(v.z - m.bottom) <= kBand;
               return seg >= 0 && (p - q).Length() <= Lp.band + kBand && (atTop || atBot);
            };
            bool atTop = false;   // (edge i at the top loop's height)
            MarkDeadOn(
               ft, R,
               [&](const int i) -> int * {
                  int s0, s1;
                  bool t0, b0, t1, b1;
                  if (!onLoop(o.vtx[ft.edges[i].v0], s0, t0, b0) || !onLoop(o.vtx[ft.edges[i].v1], s1, t1, b1))
                     return nullptr;
                  atTop = t0 && t1;
                  const bool atBot = b0 && b1 && !atTop, vertArc = !atTop && !atBot && m.segArc[(size_t)s0] && m.segArc[(size_t)s1];
                  return atTop || (atBot && bot) || vertArc ? &m.edges : nullptr;
               },
               [&](const int i) {
                  if (!atTop)
                     return;
                  for (const int r : { ft.edges[i].ra, ft.edges[i].rb })
                     if (r >= 0 && std::abs(ft.regions[r].n.z) > 0.999 && std::abs(ft.regions[r].d / ft.regions[r].n.z - m.top) <= kBand)
                        TakeOver(ft.regions[r], tc, m.regions);
               },
               [&](const int k) -> int * {
                  int sg;
                  bool t, b;
                  return onLoop(o.vtx[ft.corners[k]], sg, t, b) && (t || (b && bot)) ? &m.corners : nullptr;
               });
         }
         // author shapes P1b (R7, settled 5): each read shape's end ring takes the polygon edges (both ends on its ring vertices) and corners on it; a region on such an edge takes
         // the end circle for its outline there (Region::over; CurveDecides in the circle's frame); an open end decides no region
         for (Features::MeshRing &m : ft.meshRings)
         {
            const auto on = [&m](const int v) { return std::binary_search(m.v.begin(), m.v.end(), v); };
            const RubberContact::CurveShape *tc = &ft.curves[m.circle];
            MarkDeadOn(
               ft, R, [&](const int i) { return on(ft.edges[i].v0) && on(ft.edges[i].v1) ? &m.edges : nullptr; },
               [&](const int i) {
                  if (tc->regionOut != 0)
                     for (const int r : { ft.edges[i].ra, ft.edges[i].rb })
                        if (r >= 0)
                           TakeOver(ft.regions[r], tc, m.regions);
               },
               [&](const int k) { return on(ft.corners[k]) ? &m.corners : nullptr; });
         }
         // P1d (settled 4): each read arc's middle lines: an edge with both ends on one (the outer half face's open edge along it) and a corner on one (its ends, where the end arc
         // meets the half face's end edge, tangent to it: the circle's arc and that edge hand over on the same plane through the axis) are dead: a tangent seam, never an edge contact
         for (Features::MeshSeam &m : ft.meshSeams)
         {
            const auto on = [&m](const int v) { return std::binary_search(m.v.begin(), m.v.end(), v); };
            MarkDeadOn(
               ft, R, [&](const int i) { return on(ft.edges[i].v0) && on(ft.edges[i].v1) ? &m.edges : nullptr; }, [](const int) {},
               [&](const int k) { return on(ft.corners[k]) ? &m.corners : nullptr; });
         }
         for (int ci = 0; ci < (int)ft.curves.size(); ci++)   // (the float band of a curved feature: at its box's size)
            L.fBand[ft.CurveBase() + ci] = FitBand(std::max(MaxAbs(ft.curves[ci].lo), MaxAbs(ft.curves[ci].hi)));
      }
      BuildFeatNbrs(o, o.kind.empty() ? std::string("static mesh") : o.kind);   // (RoundCostDesign 6.5 P1: a static mesh's kind as its host's, a slide's "translating mesh")
      FeatEpoch()++;   // (a region test kept from before this build is not reused)
   }
   // a region holds the point c (closed: on its outline counts as inside, 1e-12 m in its plane, by squared distance): c's projection lies inside its loops (Outline2D::Holds,
   // the one copy of the rule)
   inline bool RegionHoldsEval(const Region &rg, const V3 &c)
   {
      for (const RubberContact::CurveShape *s : rg.over)   // surface bundle B: within a top rim's band the true curve decides
         if (bool h; RubberContact::CurveDecides(*s, c, h))   // (the one copy of the rule, RegionNearest's too)
            return h;
      return rg.out2.Holds(c.Dot(rg.e1), c.Dot(rg.e2));
   }
   // region r holds c, evaluated once per region per read: kept for the last (object, c, feature build) on this thread (the read, its corner test, the step pieces and the nearest
   // read at the same centre reuse it; another centre starts afresh). No allocation once grown to the largest object's region count
   inline bool RegionHolds(const Object &o, const int r, const V3 &c)
   {
      struct Cache
      {
         const Object *o = nullptr;
         V3 c;
         uint32_t epoch = 0, gen = 0;
         std::vector<uint32_t> stamp;
         std::vector<char> val;
      };
      thread_local Cache h;
      if (h.o != &o || h.epoch != FeatEpoch() || !(h.c.x == c.x && h.c.y == c.y && h.c.z == c.z))
      {
         h.o = &o;
         h.c = c;
         h.epoch = FeatEpoch();
         if (++h.gen == 0)   // (wrapped: every stamp stale)
         {
            std::fill(h.stamp.begin(), h.stamp.end(), 0u);
            h.gen = 1;
         }
      }
      if (h.stamp.size() < o.feat.regions.size())
      {
         h.stamp.resize(o.feat.regions.size(), 0u);
         h.val.resize(o.feat.regions.size(), 0);
      }
      if (h.stamp[r] != h.gen)
      {
         h.val[r] = RegionHoldsEval(o.feat.regions[r], c) ? 1 : 0;
         h.stamp[r] = h.gen;
      }
      return h.val[r] != 0;
   }
   // today's blend (rubbercontact.h ProbeTriangles: edgeW 0 within 5 deg of the face's normal nf .. 1 beyond 15 deg) for a normal n: 1/R1 across the edge (surface bundle A: also
   // a curved edge's across-axis radius, D2)
   inline double BlendInv1(const double R, const double rho, const V3 &n, const V3 &nf)
   {
      const double ang = std::acos(std::min(1.0, std::max(-1.0, n.Dot(nf))));
      const double w = std::min(1.0, std::max(0.0, (ang - 5.0 * M_PI / 180.0) / (10.0 * M_PI / 180.0)));
      return (1.0 - w) / R + w * (1.0 / R + 1.0 / rho);
   }
   // today's blend's effective radius sqrt(R1 R)
   inline double BlendReff(const double R, const double rho, const V3 &n, const V3 &nf)
   {
      const double R1 = 1.0 / BlendInv1(R, rho, n, nf);
      return std::sqrt(R1 * R);
   }
   // ring contact: a span's fade radius at its node nd (c the ball's centre): today's edge blend across against its nearer side's face (a sharp curved edge's rule); a cone: none (R)
   inline double RingNodeReff(const RubberContact::CurveShape &cs, const RubberContact::RingNode &nd, const V3 &c, const double R, const double rho)
   {
      const bool lp = cs.kind == 4;
      const RubberContact::LoopSeg *const lg = lp ? &cs.loop->seg[(size_t)nd.seg] : nullptr;
      const V3 er = lp ? nd.o : cs.kind == 0 ? (nd.q - cs.c) / cs.a : V3(), ez = lp ? V3(0.0, 0.0, 1.0) : cs.u;
      const int nSd = lp ? lg->nSide : cs.kind == 0 ? cs.nSide : 0;
      double inv1 = 1.0 / R, best = -2.0;
      for (int sd = 0; sd < nSd; sd++)
      {
         V3 nf = lp ? er * lg->nr[sd] + ez * lg->nz[sd] : er * cs.nr[sd] + ez * cs.nz[sd];
         if ((c - nd.q).Dot(nf) < 0.0)
            nf = nf * -1.0;
         if (const double co = nd.n.Dot(nf); co > best)
         {
            best = co;
            inv1 = BlendInv1(R, rho, nd.n, nf);
         }
      }
      return 1.0 / inv1;
   }
   // a pressing feature's effective radius (brief 3): a region R; an edge the blend against the NEARER of its regions (reffFar: against the farther, the compare's check of
   // today's load-order face); a corner a sphere with the same blend against its nearest incident region (piece 2b); a curve the ring reads (circle, loop, cone) the ring
   // read's own: its deepest span's fade radius at its deepest node (RingNodeReff), R where no span presses (brief_f12 F2: one radius per feature)
   inline double FeatReff(const Object &o, const int id, const V3 &c, const V3 &q, const V3 &n, const double R, const double rho, double &reffFar)
   {
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
      reffFar = 0.0;
      if (id < NR)
         return reffFar = R;
      if (const double rr = ft.Round(id); rr > 0.0 && id < ft.GrooveBase())   // build 1: a rounded edge, the tube's law (TubeReffLaw: across rr, along its bend); a rounded corner the
      {                                                                          // nearer of its edges' (ProbeTube's clamped nearest point, ties the lower index: the tube's at a joint)
         int reg = id < NR + NE ? ft.edges[(size_t)(id - NR)].ra : -1;   // FIX2 (user 12-13): a rounded edge or corner with a region beside it (a hinge plate's outline) takes the
         if (id >= NR + NE)                                               // face-edge blend with its rounding (BlendReff, rho = rr: today's ProbeTriangles edgeW law, the same
            for (int x = ft.links.cOff[(size_t)(id - NR - NE)]; x < ft.links.cOff[(size_t)(id - NR - NE) + 1] && reg < 0; x++)   // arithmetic): its region's normal toward c;
               reg = ft.edges[(size_t)(ft.links.cEdge[(size_t)x] - NR)].ra;                                                        // a bare edge or corner (rubbers, wires) the tube law
         if (reg >= 0)
         {
            const V3 &nr = ft.regions[(size_t)reg].n;
            return reffFar = BlendReff(R, rr, n, (c - q).Dot(nr) < 0.0 ? nr * -1.0 : nr);
         }
         int e = id - NR;
         if (id >= NR + NE)
         {
            const FeatLinks &L = ft.links;
            const int k = id - NR - NE;
            double best = INFINITY;
            e = -1;
            for (int x = L.cOff[(size_t)k]; x < L.cOff[(size_t)k + 1]; x++)
            {
               const int ei = L.cEdge[(size_t)x] - NR;
               const V3 &a = o.vtx[ft.edges[(size_t)ei].v0], t = o.vtx[ft.edges[(size_t)ei].v1] - a;
               const double L2 = t.Dot(t);
               if (L2 <= 0.0)
                  continue;
               const double s = std::min(std::max((c - a).Dot(t) / L2, 0.0), 1.0);
               const V3 dv = c - (a + t * s);
               const double d2 = dv.Dot(dv);
               if (d2 < best || (d2 == best && ei < e))
               {
                  best = d2;
                  e = ei;
               }
            }
            if (e < 0)
               return reffFar = R;
         }
         const Features::EdgeBend &bd = ft.bend[(size_t)e];
         return reffFar = RubberContact::TubeReffLaw(R, rr, bd.k, bd.dnx, bd.dny, bd.ok, n);
      }
      if (id >= ft.CurveBase())   // surface bundle B (D2): 1/R_i = 1/R + k_i; a sharp edge across: today's blend against its nearer side's face (BlendInv1, as an edge's)
      {
         const RubberContact::CurveShape &cs = ft.curves[id - ft.CurveBase()];
         // P2c: a rounded curve (Features::round rr > 0) presses within S = R + rr of its centre line (its spans and nodes at S); its across radius the face-edge blend with
         // rho = rr (BlendReff's law, the rounded hinge plate edge's rule, user 12-13; to-do 66); S == R and rho unchanged bit for bit at rounding 0
         const double rr = ft.Round(id), S = R + rr, rhoC = rr > 0.0 ? rr : rho;
         if (RubberContact::CurveRingAt(cs, c))   // ring contact: the ring read's radius (the read below, same spans and nodes; P1c: an author's cone on its concave side)
         {
            thread_local std::vector<RubberContact::RingNode> rn;
            rn.clear();
            RubberContact::RingSpan sp[RubberContact::kRingSpans];
            bool fail = false;
            const int ns = RubberContact::RingSpansOf(cs, c, S, sp, rn, fail);
            int deep = -1;
            double dMax = 0.0;
            for (int j = 0; j < ns; j++)
               for (int k = 0; k < sp[j].nn; k++)
                  if (const RubberContact::RingNode &nd = rn[(size_t)(sp[j].n0 + k)]; nd.f > 1e-12 && nd.W > 0.0 && nd.delta > dMax)
                  {
                     dMax = nd.delta;
                     deep = sp[j].n0 + k;
                  }
            reffFar = R;   // (as the read's: probeOf)
            return deep >= 0 ? RingNodeReff(cs, rn[(size_t)deep], c, R, rhoC) : R;
         }
         RubberContact::CurveFoot cf;
         if (!RubberContact::CurveFootOf(ft.curves[id - ft.CurveBase()], c, cf, true))
            return reffFar = R;
         double inv1 = 1.0 / R + cf.k1s;
         if (cf.sharp)
         {
            double best = -2.0;
            inv1 = 1.0 / R;
            for (int k = 0; k < cf.nSide; k++)
            {
               const V3 nf = (c - q).Dot(cf.nf[k]) < 0.0 ? cf.nf[k] * -1.0 : cf.nf[k];
               if (const double cs = n.Dot(nf); cs > best)
               {
                  best = cs;
                  inv1 = BlendInv1(R, rhoC, n, nf);
               }
            }
         }
         return reffFar = CurvReff(o, inv1, 1.0 / R + cf.k2s);
      }
      if (id >= ft.GrooveBase())   // piece 5a (lead decision 2): inside a cylinder, 1/R1 = 1/R - 1/Rg across its axis, R2 = R along it: sqrt(R1 R2) (34.8 mm for R 13.49, Rg 15.875 mm)
      {
         const double k1 = 1.0 / R - 1.0 / ft.grooves[id - ft.GrooveBase()].Rg;
         return reffFar = std::sqrt(R / std::max(k1, 1e-9));
      }
      if (id < NR + NE)
      {
         const EdgeFeat &ef = ft.edges[id - NR];
         V3 na = ef.na;
         if ((c - q).Dot(na) < 0.0)
            na = na * -1.0;
         const double ra = BlendReff(R, rho, n, na);
         if (ef.rb < 0)
            return reffFar = ra;
         V3 nb = ef.nb;
         if ((c - q).Dot(nb) < 0.0)
            nb = nb * -1.0;
         const double rb = BlendReff(R, rho, n, nb);
         const double angA = std::acos(std::min(1.0, std::max(-1.0, n.Dot(na)))), angB = std::acos(std::min(1.0, std::max(-1.0, n.Dot(nb))));
         reffFar = angA <= angB ? rb : ra;
         return angA <= angB ? ra : rb;
      }
      // piece 2b (lead decision): a corner is a sphere with the edge blend, 1/reff = 1/R + w / rho, w today's edgeW from the angle between n and the NEAREST incident region's
      // normal (its regions on the ball's side): w = 1 gives R rho / (R + rho), w = 0 gives R
      const FeatLinks &L = ft.links;
      const int k = id - NR - NE;
      double ang = M_PI;
      for (int x = L.cOff[k]; x < L.cOff[k + 1]; x++)
      {
         const EdgeFeat &ef = ft.edges[L.cEdge[x] - NR];
         for (const V3 *nr : { &ef.na, &ef.nb })
         {
            if (nr == &ef.nb && ef.rb < 0)
               continue;
            const V3 m = (c - q).Dot(*nr) < 0.0 ? *nr * -1.0 : *nr;
            ang = std::min(ang, std::acos(std::min(1.0, std::max(-1.0, n.Dot(m)))));
         }
      }
      const double w = std::min(1.0, std::max(0.0, (ang - 5.0 * M_PI / 180.0) / (10.0 * M_PI / 180.0)));
      return reffFar = 1.0 / (1.0 / R + w / rho);
   }
   struct FeatPatch
   {
      double delta = 0.0, grad = 1.0, reff = 0.0, reffFar = 0.0;
      V3 normal;
      int deep = -1;            // its deepest feature's id
      int first = 0, count = 0; // its features: FeatAnswer::ids[first .. first + count)
      int deepNode = -1;        // piece 4: its deepest node (FeatAnswer::nodes)
   };
   struct FeatAnswer
   {
      bool overlap = false;
      int peaks = 0;
      double delta = 0.0, grad = 1.0, reff = 0.0, reffFar = 0.0;
      V3 normal;
      int deep = -1;
      int within = 0;   // piece 3: the features within R of c this read took (from the ball's list or the tree)
      std::vector<FeatPatch> patches;
      std::vector<int> ids;
      // piece 4: the read's nodes (pressed features, then the humps of pressed creases), each one's feature and patch (MergeBars' NodePatch; 0 every node for one patch; -1 none), the deepest
      std::vector<RubberContact::BarNode> nodes;
      std::vector<int> nodeFeat, nodePatch;
      std::vector<std::pair<int, int>> adj;   // contact identity 2b-1: the read's pressed links (MergeBars' adj: a hump node first, one of its two regions' nodes second)
      int top = -1;
      // ring contact (StaticSurfaceDesign 8 R4, 10.3): each pressed span of a circle edge: its node in nodes (one contact), its feature, its span, its Gauss nodes [n0 .. n0 + nn)
      // (3 per piece) and per node the load's depth d_k = (F_k / kH)^(2/3) (kH the contact's, at reffRef) and line grip stiffness per shear modulus ktW, its slope ktWg (S3: d ktW / dc,
      // its length and its fade moving with the span) and ringDkg (brief_ringpatch: d dk / dc = (2/3) dk (dW / W + d delta / dc), the node's motion through its span's ends
      // included); the span's ONE friction patch (brief_span) sums them: load sum_k F_k, grip sum_k ktW. dn: the span normal's slope on the ball's centre, [3 i + j] = d n_i / d c_j
      // = -(I - n n^T) Hess(0.4 s25) / |grad(0.4 s25)| (NormalSlope's rule on the span's own Hessian, n = -grad D / |grad D|); the lists reused (capacity kept)
      struct Ring
      {
         int node = -1, feat = -1, span = 0, n0 = 0, nn = 0;
         double reffRef = 0.0;
         std::array<double, 9> dn {};
         bool celled = false;   // rim_cells: its feature's friction is by cells (every span of it: no patch, no pressed node of its own)
         int c0 = 0, cn = 0;    // rim_cells: on its feature's first span only, the feature's cells [c0, c0 + cn) in cells
      };
      std::vector<Ring> rings;
      // rim_cells (brief_rimcells; ringA Q1-3): one touched fixed rim cell of a curved feature: its overlap with the feature's spans W (m) and the line law's load over it F (kH 1, as
      // ringDk: its patch depth dk = F^(2/3)), its normal n at the load centroid and its slope dn ([3 i + j] = d n_i / d c_j), dk's slope dkg, its grip ktW = LineKt W and slope ktWg
      struct Cell
      {
         int feat = -1, cell = 0;
         double dk = 0.0, ktW = 0.0;
         V3 n, dkg, ktWg;
         std::array<double, 9> dn {};
      };
      std::vector<Cell> cells;
      std::vector<double> ringDk, ringKtW;
      std::vector<V3> ringKtWg, ringDkg;
   };
   // ring contact: a span's friction patch piece id (grip memory per span, StaticSurfaceDesign 10.3): after every feature id (kFeatPiece + Count()), kRingIdStride per curved
   // feature, the span's index within it
   constexpr int kRingIdStride = 4096;
   inline int RingPieceId(const Features &ft, const int feat, const int span) { return kFeatPiece + ft.Count() + (feat - ft.CurveBase()) * kRingIdStride + span; }
   // plan step 2 (runs/2026-12-08-surface-split/brief_step2.md): the ONE list query: out = every feature of o whose box lies within r of c0 (its feature tree), in id order (the
   // read's order, R9). Every per-ball list is made here: the fixed meshes' (FinderRun) and a translating mesh's (SlideMesh::CycleList, its rest frame)
   inline void FeatureList(const Object &o, const V3 &c0, const double r, std::vector<int> &out)
   {
      out.clear();
      RubberContact::QueryTree(o.feat.nodes, o.feat.order, [&o](const int i, V3 &lo, V3 &hi) { FeatureBox(o, i, lo, hi); }, c0, r * r, out);
      std::sort(out.begin(), out.end());
   }
   // the feature read at ball centre c (radius R, the object's edge radius rho): every feature within R from the box tree; a region presses where it holds c's foot; piece 2b, the
   // nearest-point (normal cone) rule: an edge where its foot p lies on its segment (ends included) and (c - p) . t <= 0 for each of its regions (t in that region's plane, normal to
   // the edge, into it), a corner v where (c - v) . d <= 0 for every incident edge (d from v along it) and no incident region holds c's foot (one contact per pressing direction);
   // a concave crease between two pressing regions is their hump at the crease segment's depth when pressed (today's MergeBars and level form, FoldSum). The caller keeps today's
   // thread-local merge outputs (MergeBars writes PeakTerms, OnePeak, NodePatch). Scratch thread-local, no allocation once grown. Piece 3: list (the ball's query list of this
   // object's features, every feature whose box lies within R + ext of the query's centre, c within ext of it) read in place of the tree: the features whose box lies within R of
   // c, by one linear pass with the tree's own box test (the same set: a box within R of c lies within R + ext of the centre)
   // brief_ringgrad gate a (diagnostic, VPX_GROUP_JAC_MODE=1): a ring span's coded grad s25 against central differences of its stored s25 (s25At) at step hs; every check counted,
   // those over 1e-6 relative written (the first 300) to <VPX_GROUP_JAC_FILE>.ring.txt, with the totals on each such line and every 500 checks
   template <class F> inline void RingGradCheck(const Object &o, const V3 &c, const V3 &gs, const double hs, F s25At)
   {
      static std::mutex mx;
      static FILE *const fp = []() -> FILE * { const char *const e = getenv("VPX_GROUP_JAC_FILE"); return e != nullptr && e[0] != 0 ? fopen((std::string(e) + ".ring.txt").c_str(), "w") : nullptr; }();
      static long long nChk = 0, nOver = 0, nSkip = 0;
      static double worst = 0.0;
      if (fp == nullptr || !(hs > 0.0))
         return;
      double fd[3];
      bool ok = true;
      for (int q = 0; q < 3; q++)
      {
         const V3 e(q == 0 ? hs : 0.0, q == 1 ? hs : 0.0, q == 2 ? hs : 0.0);
         const double sp = s25At(c + e), sm = s25At(c - e);
         ok = ok && sp == sp && sm == sm;
         fd[q] = (sp - sm) / (2.0 * hs);
      }
      const std::lock_guard<std::mutex> lk(mx);
      if (!ok)
      {
         nSkip++;
         return;
      }
      const V3 d = gs - V3(fd[0], fd[1], fd[2]);
      const double rel = d.Length() / std::max(gs.Length(), 1e-300);
      nChk++;
      worst = std::max(worst, rel);
      if (rel > 1e-6 && ++nOver <= 300)
         fprintf(fp, "RINGGRAD over %s c %.9g %.9g %.9g gs %.9g %.9g %.9g fd %.9g %.9g %.9g rel %.3e | checks %lld over %lld skipped %lld worst %.3e\n", o.name.c_str(), c.x, c.y, c.z, gs.x, gs.y, gs.z,
                 fd[0], fd[1], fd[2], rel, nChk, nOver, nSkip, worst);
      if (nChk % 500 == 0)
      {
         fprintf(fp, "RINGGRAD totals checks %lld over %lld skipped %lld worst %.3e\n", nChk, nOver, nSkip, worst);
         fflush(fp);
      }
   }
   // an edge's foot parameter along it at c (0 at v0, 1 at v1; -1 a zero-length edge)
   inline double EdgeT(const Object &o, const EdgeFeat &ef, const V3 &c)
   {
      const V3 &a = o.vtx[ef.v0], d = o.vtx[ef.v1] - a;
      const double dd = d.Dot(d);
      return dd > 0.0 ? (c - a).Dot(d) / dd : -1.0;
   }
   // held read for any number of features (runs/2026-12-11-cup-cost/heldplan.md 3, piece A): a held feature's role, the node kind it makes in FeatureRead, in the read's node order
   // (regions, edges, corners, then humps; P2b: grooves and curves after the corners, taken by id range, their role bits unread). Packed into a record's
   // list as id * 4 + role
   enum HeldRole { kHeldRegion = 0, kHeldEdge = 1, kHeldCorner = 2, kHeldHump = 3 };
   // feature i's node at c in its role (FeatureRead's per-kind arithmetic, the one copy: the full read calls it after its tests, the held read with none): false where the read
   // drops it (a region, edge or corner: dist >= R or <= 1e-12; a hump: dist <= 1e-12 or not pressed). dv: c less the nearest point (an edge's, a corner's, a hump's)
   inline bool FeatNodeAt(const Object &o, const int i, const int role, const V3 &c, const double R, RubberContact::BarNode &nd, V3 &dv)
   {
      const Features &ft = o.feat;
      const double S = R + ft.Round(i);   // (build 1: the reach of a rounded edge or corner; build 3: of a rounded region, two-sided (a hinge plate, R + halfT - |h|); S == R bit for bit at rounding 0)
      if (role == kHeldRegion)
      {
         const Region &rg = ft.regions[(size_t)i];
         const double h = rg.n.Dot(c) - rg.d, dist = std::abs(h);
         if (dist >= S || dist <= 1e-12)
            return false;
         nd = { S - dist, h < 0.0 ? rg.n * -1.0 : rg.n, 0, 0.0, V3(), 0.0 };
         return true;
      }
      const int NRE = (int)ft.regions.size() + (int)ft.edges.size();
      if (role == kHeldCorner || (role == kHeldHump && i >= NRE))   // (build 1: a corner's hump role, the pass inside a free line's bend: order 1, made where both its edges press)
      {
         const V3 &p = o.vtx[ft.corners[(size_t)(i - NRE)]];
         dv = c - p;
         double delta, dist;
         V3 n;
         if (!RubberContact::SphereGap(c, p, S, delta, n, dist) || (role == kHeldCorner ? dist >= S : delta <= 0.0))
            return false;
         nd = { delta, n, role == kHeldCorner ? 0 : 1, dist, V3(), 0.0 };
         return true;
      }
      const EdgeFeat &ef = ft.edges[(size_t)(i - (int)ft.regions.size())];
      const V3 &a = o.vtx[ef.v0], &b = o.vtx[ef.v1];
      const V3 q = RubberContact::SegNearest(a, b, c);
      dv = c - q;
      const double dist = dv.Length();
      if (role == kHeldEdge ? dist >= S || dist <= 1e-12 : dist <= 1e-12 || S - dist <= 0.0)
         return false;
      const V3 ax = b - a;
      if (role == kHeldEdge)
         nd = { S - dist, dv / dist, 0, dist, ax / ax.Length(), 0.0 };
      else
      {
         const double t = EdgeT(o, ef, c);
         nd = { S - dist, dv / dist, 1, dist, t > 0.0 && t < 1.0 ? ax / ax.Length() : V3(), 0.0 };
      }
      return true;
   }
   // feature i's node at c in its role with its own test (FeatureRead's per-kind tests, the one copy: the full read and the held read call it): a region where it holds c's foot;
   // an edge with its foot on its segment and c in its normal cone (piece 2b), not on a groove's side (piece 5a); a corner with c in its cone (beyond no incident edge's end), no
   // incident region holding the foot and no groove holding c (piece 5a); a hump: FeatNodeAt's (its two regions pressing is the caller's test)
   // P2a border 1 (brief_bd): the one test of the border between an edge and its end corner at v (the edge's other end w): c lies past the corner, along the edge
   // ((c - v) . (w - v) > 0): the corner fails there (the edge takes it), the edge fails where it does not, at either end
   inline bool PastCorner(const V3 &v, const V3 &w, const V3 &c) { return (c - v).Dot(w - v) > 0.0; }
   // P2a border 2 (brief_bd, brief_t1): the one test of the border between edge e and the groove it bounds: the edge fails where the groove holds c (GrooveFeat::Holds, the
   // groove's own test and its corners'); every reader of an edge's groove side calls it (FeatTakeAt, the step start's entries FeatureStepPieces)
   inline bool EdgeOffGroove(const Object &o, const int e, const V3 &c)
   {
      const int g = o.feat.links.gEdge[(size_t)e];
      return g >= 0 && o.feat.grooves[(size_t)g].Holds(c);
   }
   inline bool FeatTakeAt(const Object &o, const int i, const int role, const V3 &c, const double R, RubberContact::BarNode &nd, V3 &dv)
   {
      const Features &ft = o.feat;
      const FeatLinks &L = ft.links;
      const int NR = (int)ft.regions.size();
      if (role == kHeldRegion)
         return FeatNodeAt(o, i, role, c, R, nd, dv) && RegionHolds(o, i, c);
      if (role == kHeldEdge)
      {
         const int e = i - NR;
         const EdgeFeat &ef = ft.edges[(size_t)e];
         const V3 &p0 = o.vtx[ef.v0], &p1 = o.vtx[ef.v1];
         // P2a border 1: its ends are its corners' own tests (PastCorner): c fails here exactly where it lies on a corner's side
         if (!(PastCorner(p0, p1, c) && PastCorner(p1, p0, c)) || !FeatNodeAt(o, i, role, c, R, nd, dv))
            return false;
         if (ef.ra < 0)   // (build 1: a free line, a tube's segment: its foot inside its segment is its whole test)
            return true;
         if (dv.Dot(L.tA[(size_t)e]) > 0.0 || (ef.rb >= 0 && dv.Dot(L.tB[(size_t)e]) > 0.0))
            return false;
         return !EdgeOffGroove(o, e, c);   // (P2a border 2: its groove side is the groove's own test)
      }
      if (role == kHeldCorner)
      {
         if (!FeatNodeAt(o, i, role, c, R, nd, dv))
            return false;
         const auto regionHolds = [&](const int r) { return r >= 0 && RegionHolds(o, r, c); };
         bool held = false;
         const int k = i - NR - (int)ft.edges.size();
         for (int x = L.cOff[k]; x < L.cOff[k + 1] && !held; x++)   // piece 2b: c beyond an incident edge's end (outside the corner's normal cone) or an incident region holds
         {
            const EdgeFeat &ef = ft.edges[L.cEdge[x] - NR];
            const bool at0 = ef.v0 == ft.corners[k];
            held = PastCorner(o.vtx[at0 ? ef.v0 : ef.v1], o.vtx[at0 ? ef.v1 : ef.v0], c) || regionHolds(ef.ra) || regionHolds(ef.rb);   // (P2a border 1: the edge's end test)
         }
         if (!held && L.gCorner[k] >= 0)   // piece 5a: a groove that holds c (an incident surface)
            held = ft.grooves[L.gCorner[k]].Holds(c);
         return !held;
      }
      return FeatNodeAt(o, i, role, c, R, nd, dv);
   }
   // build 1: corner k (0-based among corners) of a free line (a tube's joint): its two edges (0-based among edges), both regionless; false for any other corner (every mesh corner)
   inline bool CornerFreeEdges(const Features &ft, const int k, int &e0, int &e1)
   {
      const FeatLinks &L = ft.links;
      const int NR = (int)ft.regions.size();
      if (L.cOff[(size_t)k + 1] - L.cOff[(size_t)k] != 2)
         return false;
      e0 = L.cEdge[(size_t)L.cOff[(size_t)k]] - NR;
      e1 = L.cEdge[(size_t)L.cOff[(size_t)k] + 1] - NR;
      return ft.edges[(size_t)e0].ra < 0 && ft.edges[(size_t)e1].ra < 0 && !ft.IsLine(e0) && !ft.IsLine(e1);
   }
   // build 3: a hinge's shared line i pressing (its hump node nd) appended, linked to each owner's node already made (the hump first, as a crease's: the old bars read's links)
   inline void LineNode(const Features &ft, const int i, const RubberContact::BarNode &nd, std::vector<RubberContact::BarNode> &nodes, std::vector<int> &nodeFeat,
                        std::vector<std::pair<int, int>> &adj)
   {
      const int k = (int)nodes.size();
      nodes.push_back(nd);
      nodeFeat.push_back(i);
      for (const int f : ft.lineOwn[(size_t)(i - (int)ft.regions.size())])   // (fix c: a plate quad is ONE owner: whichever of its features presses, one at a time)
         if (f >= 0)
            for (int x = 0; x < k; x++)
               if (const int g = nodeFeat[(size_t)x]; g == f || (!ft.ownerOf.empty() && ft.ownerOf[(size_t)g] == f))
               {
                  adj.emplace_back(k, x);
                  break;
               }
   }
   // the held read's diagnostic (VPX_COMPACT_CHECK counters only): the nodes the last FeatureReadHeld on this thread made (its held features pressing)
   inline int &HeldPressing()
   {
      thread_local int n = 0;
      return n;
   }
   inline void FeatAnswerClear(FeatAnswer &out)
   {
      out.overlap = false;
      out.peaks = 0;
      out.delta = 0.0;   // piece 2b: no stale merged answer on a read that presses nothing
      out.grad = 1.0;
      out.reff = out.reffFar = 0.0;
      out.normal = V3();
      out.deep = -1;
      out.patches.clear();
      out.ids.clear();
      out.nodes.clear();
      out.nodeFeat.clear();
      out.nodePatch.clear();
      out.adj.clear();
      out.top = -1;
      out.rings.clear();
      out.ringDk.clear();
      out.ringKtW.clear();
      out.ringKtWg.clear();
      out.ringDkg.clear();
      out.cells.clear();
      RubberContact::OwnTerms().clear();
   }
   // soft_cut (ContactIdentityDesign 5.2 LAW, P3a; lead ruling L3, 2026-12-13): a region whose foot lies beyond a crease it shares with a region holding its foot counts too while
   // the crease presses (its dent is the part on its own side: softcut.h, the foot beyond the line). hump(i): the crease edge feature i presses at c; holds(r): region r's node
   // (the regions holding their feet, before any is added); add(r): region r's node from its plane (FeatNodeAt, no hold test). Candidates are taken against the holding regions
   // only, so the result does not depend on the order of the creases
   // soft_cut counters (the group stats' 'soft_cut' line, diagnostics): reads with a cut dent, cut dents, regions taken beyond their crease
   inline std::atomic<long long> g_softCutReads { 0 }, g_softCutDents { 0 }, g_softCutBeyond { 0 };
   // VPX_EVAL_PROF (diagnostic, brief_cutfast; nothing reads it for the physics): soft_cut's own time in the reads by the cycle counter, cycles and calls per part (0 SoftCutBeyond
   // in the full read, 1 in the held read, 2 SoftCutNodes, 3 its Cut3 calls, inside 2), on the group stats' soft_cut line. Off: one test of a flag read once
   inline bool SoftCutProfOn()
   {
      static const bool on = []() { const char *const e = getenv("VPX_EVAL_PROF"); return e != nullptr && *e; }();
      return on;
   }
   inline std::atomic<long long> g_softCutCyc[4] {}, g_softCutCalls[4] {};
   struct SoftCutTime
   {
      const int s;
      const unsigned long long t0;
      explicit SoftCutTime(const int part) : s(SoftCutProfOn() ? part : -1), t0(s >= 0 ? __rdtsc() : 0) {}
      ~SoftCutTime()
      {
         if (s < 0)
            return;
         g_softCutCyc[s].fetch_add((long long)(__rdtsc() - t0), std::memory_order_relaxed);
         g_softCutCalls[s].fetch_add(1, std::memory_order_relaxed);
      }
   };
   template <class Hump, class Holds, class Add> inline void SoftCutBeyond(const Object &o, const V3 &c, const double R, const std::vector<int> &creases, Hump hump, Holds holds, Add add)
   {
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size();
      thread_local std::vector<int> cand;
      cand.clear();
      RubberContact::BarNode nd;
      V3 dv;
      for (const int i : creases)
      {
         const EdgeFeat &ef = ft.edges[(size_t)(i - NR)];
         if (ef.rb < 0 || ft.Dead(i) || holds(ef.ra) == holds(ef.rb) || !hump(i))
            continue;
         cand.push_back(holds(ef.ra) ? ef.rb : ef.ra);
      }
      for (const int r : cand)
         if (!holds(r) && FeatNodeAt(o, r, kHeldRegion, c, R, nd, dv))
         {
            add(r, nd);
            g_softCutBeyond.fetch_add(1, std::memory_order_relaxed);
         }
   }
   // soft_sink counters (the group stats' 'soft_sink' line, diagnostics): object solves (reads with 2 or more pressed surfaces), their surfaces, the most in one, Newton steps and the
   // most in one solve, failed solves (each fails its evaluation: the step halves), the smallest margin (x 1e9), storage growths between cycles (grow: SoftSinkReserve) and inside
   // the step (growStep: a read meeting a set larger than its cycle's reserve; 0 expected); VPX_EVAL_PROF: the solve's own cycles and calls
   inline std::atomic<long long> g_softSinkSolves { 0 }, g_softSinkDents { 0 }, g_softSinkDentsMax { 0 }, g_softSinkNewton { 0 }, g_softSinkNewtonMax { 0 }, g_softSinkFailed { 0 },
      g_softSinkMarginMin { -1000000000 }, g_softSinkGrow { 0 }, g_softSinkGrowStep { 0 }, g_softSinkCyc { 0 }, g_softSinkCalls { 0 };
   inline std::atomic<int> g_softSinkFailNew { -1 };   // a failed solve's status, to show once per object and table start (ContactSurfaceHost takes it: rule 8); -1 none
   inline void AtomicMax(std::atomic<long long> &a, const long long v)
   {
      long long cur = a.load(std::memory_order_relaxed);
      while (v > cur && !a.compare_exchange_weak(cur, v, std::memory_order_relaxed))
         ;
   }
   // soft_sink's storage (the read's lists and the solve's Work), one per thread, grown BETWEEN cycles (ModelStandards 4d): SoftSinkReserve at the held set's build (the cycle's
   // start, HeldSetReach) to the largest set the cycle can meet there, so the read only fills it
   struct SinkStore
   {
      std::vector<int> setOf, dentNode, l0, nb;   // node -> its set index (-1 none); set index -> node; each dent's first line; per line the dent across (-1 none)
      std::vector<double> la, lt;                 // per line: a point on the crease and the in-plane normal into the surface (FeatLinks tA / tB)
      std::vector<DentSet::Dent> D;
      DentSet::Work w;
      int nodeCap = 0;
      // nodes in the read, dents, lines in all, the most lines on one dent; true: it grew
      bool Reserve(const int nodes, const int n, const int nLines, const int maxLines)
      {
         bool grew = w.Reserve(n, nLines, maxLines);
         if (nodes > nodeCap)
         {
            grew = true;
            nodeCap = nodes;
            setOf.reserve((size_t)nodes);
         }
         if ((size_t)n + 1 > l0.capacity() || (size_t)nLines > nb.capacity())
         {
            grew = true;
            dentNode.reserve((size_t)n);
            l0.reserve((size_t)n + 1);
            D.reserve((size_t)n);
            nb.reserve((size_t)nLines);
            la.reserve(3 * (size_t)nLines);
            lt.reserve(3 * (size_t)nLines);
         }
         return grew;
      }
   };
   inline SinkStore &SinkStoreOf()
   {
      thread_local SinkStore s;
      return s;
   }
   // the cycle's reserve (HeldSetReach, once per ball and object per cycle): the held set's regions nR, its edges and humps nE (each crease an edge) and all its entries nH bound
   // every read of the cycle there (DERIVED: a pressed region node is a held region or a beyond region across a held crease: N <= nR + nE; each crease gives a line to each of
   // its two regions: lines <= 2 nE, a dent's lines <= nE; the read's nodes: one per held entry plus a beyond region and its hump per crease, <= nH + 2 nE). Soft cut's own
   // scratch (SoftCut::Store: a dent's lines <= nE) too
   inline void SoftSinkReserve(const Object &o, const int nR, const int nE, const int nH)
   {
      if (o.softCut)
      {
         SoftCut::Scratch &sc = SoftCut::Store();
         sc.Reserve(nE);
         sc.a.reserve(3 * (size_t)nE);
         sc.t.reserve(3 * (size_t)nE);
      }
      if (o.softSink && SinkStoreOf().Reserve(nH + 2 * nE, nR + nE, 2 * nE, nE))
         g_softSinkGrow.fetch_add(1, std::memory_order_relaxed);
   }
   // soft_sink (ContactIdentityDesign 5.2 LAW EXTENDED (2), (3); 8 P3b B1-B5, B6 (a) as REPLACED 2026-12-14; runs/2026-12-13-lead2/brief_sink1.md, brief_sink2.md): the object's
   // pressed flat surfaces (its region nodes: a cut dent where it has pressed creases, as SoftCutNodes, else a whole face) sink each other through its body, every pair (dentset.h:
   // f C P_i P_j, the far sink f = 1 where two dents share no area), solved here in the object's own read. kH-free (dentset.h): the solve runs at kH 1, the unit of SoftCutNodes'
   // own terms, with 1 / E* = 4 sqrt(R) / 3 (Hertz's kH = (4/3) E* sqrt R), so the item's law scales it exactly as soft cut's own U. Each surface's node becomes an own term
   // carrying its SHARE of the object's energy (DentSet::Share: U_i(e_i) + half of each of its pairs' terms; the shares sum to V exactly), so today's merge (MergeBars' FoldSum)
   // gives the item's merged depth 0.4 kH D^2.5 = V and its one Gonzalez correction per item (P0 (b)), and each patch's normal and its turn (FeaturePressed: -(I - n n^T) sum
   // Hess / |sum grad|) are its shares' exact slopes. Convex rounds (edge and corner nodes) are not in the set (B6 (d)); the crease's node becomes a link as in SoftCutNodes.
   // False: fewer than 2 pressed surfaces (soft cut alone, SoftCutNodes' own path). A FAILED solve (brief_sink2 item 1; ModelStandards 2b): counted, its status kept for the
   // notice, and RubberContact::SetFailures() raised: the evaluation that made this read fails and its step halves (GroupStep Eval / Solve read it); its answer is never taken
   inline bool SoftCutSink(const Object &o, const V3 &c, const double R, std::vector<RubberContact::BarNode> &nodes, const std::vector<int> &nodeFeat,
                           const std::vector<std::pair<int, int>> &adj)
   {
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), M = (int)nodes.size();
      int N = 0;
      for (int x = 0; x < M; x++)
      {
         const int r = nodeFeat[(size_t)x];
         if (r >= 0 && r < NR && !nodes[(size_t)x].link && nodes[(size_t)x].d > 0.0)
            N++;
      }
      if (N < 2)
         return false;
      const unsigned long long t0 = SoftCutProfOn() ? __rdtsc() : 0;
      SinkStore &ss = SinkStoreOf();
      std::vector<int> &setOf = ss.setOf, &dentNode = ss.dentNode, &l0 = ss.l0, &nb = ss.nb;
      std::vector<double> &la = ss.la, &lt = ss.lt;
      std::vector<DentSet::Dent> &D = ss.D;
      DentSet::Work &w = ss.w;
      static const ContactLaw::Law law1 = []() {
         ContactLaw::Law l;
         l.kH = 1.0;   // (the kH-free unit: Hertz with no layer and no bend)
         return l;
      }();
      int nLines = 0, maxLines = 0;   // (the set's lines: each adj pair is one line of its region node)
      for (int x = 0; x < M; x++)
      {
         const int r = nodeFeat[(size_t)x];
         if (r >= 0 && r < NR && !nodes[(size_t)x].link && nodes[(size_t)x].d > 0.0)
         {
            int nl = 0;
            for (const auto &e : adj)
               nl += e.second == x ? 1 : 0;
            nLines += nl;
            maxLines = std::max(maxLines, nl);
         }
      }
      if (ss.Reserve(M, N, nLines, maxLines))   // (a set larger than the cycle's reserve: grown here, counted; 0 expected)
         g_softSinkGrowStep.fetch_add(1, std::memory_order_relaxed);
      setOf.assign((size_t)M, -1);
      dentNode.clear();
      for (int x = 0; x < M; x++)
      {
         const int r = nodeFeat[(size_t)x];
         if (r >= 0 && r < NR && !nodes[(size_t)x].link && nodes[(size_t)x].d > 0.0)
         {
            setOf[(size_t)x] = (int)dentNode.size();
            dentNode.push_back(x);
         }
      }
      la.clear();
      lt.clear();
      nb.clear();
      l0.assign((size_t)N + 1, 0);
      int cutDents = 0;
      for (int i = 0; i < N; i++)
      {
         const int x = dentNode[(size_t)i], r = nodeFeat[(size_t)x];
         l0[(size_t)i] = (int)nb.size();
         for (const auto &e : adj)
            if (e.second == x)
            {
               const int ei = nodeFeat[(size_t)e.first] - NR;
               const EdgeFeat &ef = ft.edges[(size_t)ei];
               const V3 &a = o.vtx[(size_t)ef.v0], t = ef.ra == r ? ft.links.tA[(size_t)ei] : ft.links.tB[(size_t)ei];
               la.insert(la.end(), { a.x, a.y, a.z });
               lt.insert(lt.end(), { t.x, t.y, t.z });
               int across = -1;   // the crease's other region (its other adj pair)
               for (const auto &f : adj)
                  if (f.first == e.first && f.second != x)
                  {
                     across = setOf[(size_t)f.second];
                     break;
                  }
               nb.push_back(across);
            }
         cutDents += (int)nb.size() > l0[(size_t)i] ? 1 : 0;
      }
      l0[(size_t)N] = (int)nb.size();
      D.resize((size_t)N);
      const double cHalf = 2.0 * std::sqrt(R) / 3.0;   // each body's half of 1 / E* at kH 1 (dentset.h: C = 1 / (pi E* s), 1 / E* = ball's half + object's half)
      for (int i = 0; i < N; i++)
      {
         const int x = dentNode[(size_t)i];
         const Region &rg = ft.regions[(size_t)nodeFeat[(size_t)x]];
         const V3 &n = nodes[(size_t)x].n, x0 = rg.n * rg.d;
         DentSet::Dent &d = D[(size_t)i];
         d = DentSet::Dent();
         const double v[4][3] = { { x0.x, x0.y, x0.z }, { n.x, n.y, n.z }, { rg.e1.x, rg.e1.y, rg.e1.z }, { rg.e2.x, rg.e2.y, rg.e2.z } };
         for (int k = 0; k < 3; k++)
         {
            d.x0[k] = v[0][k];
            d.n[k] = v[1][k];
            d.e1[k] = v[2][k];
            d.e2[k] = v[3][k];
         }
         d.nl = l0[(size_t)i + 1] - l0[(size_t)i];
         d.a = d.nl > 0 ? la.data() + 3 * (size_t)l0[(size_t)i] : nullptr;
         d.t = d.nl > 0 ? lt.data() + 3 * (size_t)l0[(size_t)i] : nullptr;
         d.nb = d.nl > 0 ? nb.data() + (size_t)l0[(size_t)i] : nullptr;
         d.law = &law1;
      }
      const double cc[3] = { c.x, c.y, c.z };
      DentSet::Result res;
      const int st = DentSet::Solve(D.data(), N, cc, R, cHalf + cHalf, w, res);
      if (st != DentSet::kSolved)
      {
         g_softSinkFailed.fetch_add(1, std::memory_order_relaxed);
         g_softSinkFailNew.store(st, std::memory_order_relaxed);
         RubberContact::SetFailures()++;
         if (t0 != 0)
         {
            g_softSinkCyc.fetch_add((long long)(__rdtsc() - t0), std::memory_order_relaxed);
            g_softSinkCalls.fetch_add(1, std::memory_order_relaxed);
         }
         return false;
      }
      g_softSinkSolves.fetch_add(1, std::memory_order_relaxed);
      g_softSinkDents.fetch_add(N, std::memory_order_relaxed);
      AtomicMax(g_softSinkDentsMax, N);
      g_softSinkNewton.fetch_add(res.newton, std::memory_order_relaxed);
      AtomicMax(g_softSinkNewtonMax, res.newton);
      AtomicMax(g_softSinkMarginMin, -(long long)std::llround(res.margin * 1e9));   // (the smallest margin, stored negated)
      for (int i = 0; i < N; i++)
      {
         const int x = dentNode[(size_t)i];
         double S, g[3], H[9];
         DentSet::Share(i, w, S, g, H);
         S /= 0.4;   // (D^2.5 = U / 0.4 at kH 1, as SoftCutNodes)
         const double gl = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
         RubberContact::BarNode &b = nodes[(size_t)x];
         if (!(S > 0.0) || !(gl > 0.0))
         {
            b.d = 0.0;   // (its kept side out of the dent: no energy, no force)
            continue;
         }
         const double Dq = std::pow(S, 0.4), gD = gl * std::pow(S, -0.6);
         RubberContact::OwnTerm ot;
         ot.g = gD;
         for (int e = 0; e < 9; e++)
            ot.m[e] = H[e];
         ot.reff = 0.0;   // (a flat surface: the read's reff R)
         RubberContact::OwnTerms().push_back(ot);
         b = RubberContact::BarNode { Dq, V3(-g[0] / gl, -g[1] / gl, -g[2] / gl), 0, 0.0, V3(), 0.0 };
         b.own = (int)RubberContact::OwnTerms().size() - 1;
      }
      for (const auto &e : adj)
         nodes[(size_t)e.first].link = true;
      if (cutDents > 0)
      {
         g_softCutDents.fetch_add(cutDents, std::memory_order_relaxed);
         g_softCutReads.fetch_add(1, std::memory_order_relaxed);
      }
      if (t0 != 0)
      {
         g_softSinkCyc.fetch_add((long long)(__rdtsc() - t0), std::memory_order_relaxed);
         g_softSinkCalls.fetch_add(1, std::memory_order_relaxed);
      }
      return true;
   }
   // soft_cut: each region node joined to another by a pressed crease (the read's adj: hump node, region node) is that surface's dent cut at its creases (SoftCut::Cut3, the
   // line placed at the crease's own depth): its node becomes a summed contact (own term) of energy U = 0.4 kH D^2.5 (D its equivalent depth, kH-free: U at kH 1 / 0.4), normal
   // -grad D / |grad D|, gradient length g and M = Hess(D^2.5) / 2.5 = Hess U(kH 1); the crease's node becomes a link (no pass: MergeBars). A surface with no pressed crease:
   // unchanged (today's Hertz node)
   inline void SoftCutNodes(const Object &o, const V3 &c, const double R, std::vector<RubberContact::BarNode> &nodes, const std::vector<int> &nodeFeat,
                            const std::vector<std::pair<int, int>> &adj)
   {
      if (o.softSink && SoftCutSink(o, c, R, nodes, nodeFeat, adj))   // (soft_sink: 2 or more pressed surfaces, solved together; else soft cut alone below)
         return;
      if (adj.empty())
         return;
      const SoftCutTime tm(2);   // (VPX_EVAL_PROF)
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size();
      std::vector<double> &la = SoftCut::Store().a, &lt = SoftCut::Store().t;   // (soft cut's scratch: grown between cycles, SoftSinkReserve)
      const double cc[3] = { c.x, c.y, c.z };
      for (int x = 0; x < (int)nodes.size(); x++)
      {
         const int r = nodeFeat[(size_t)x];
         if (r < 0 || r >= NR || nodes[(size_t)x].link)
            continue;
         la.clear();
         lt.clear();
         const size_t capA = la.capacity();
         for (const auto &e : adj)
            if (e.second == x)
            {
               const int ei = nodeFeat[(size_t)e.first] - NR;
               const EdgeFeat &ef = ft.edges[(size_t)ei];
               const V3 &a = o.vtx[(size_t)ef.v0], t = ef.ra == r ? ft.links.tA[(size_t)ei] : ft.links.tB[(size_t)ei];
               la.insert(la.end(), { a.x, a.y, a.z });
               lt.insert(lt.end(), { t.x, t.y, t.z });
            }
         SoftCut::Store().grows += la.capacity() != capA ? 1 : 0;   // (more lines than the cycle's reserve: grown here, counted)
         if (lt.empty())
            continue;
         g_softCutDents.fetch_add(1, std::memory_order_relaxed);
         const Region &rg = ft.regions[(size_t)r];
         const V3 &n = nodes[(size_t)x].n, x0 = rg.n * rg.d;
         const double nn[3] = { n.x, n.y, n.z }, xx[3] = { x0.x, x0.y, x0.z }, e1[3] = { rg.e1.x, rg.e1.y, rg.e1.z }, e2[3] = { rg.e2.x, rg.e2.y, rg.e2.z };
         SoftCut::Dent3 u;
         {
            const SoftCutTime tc(3);   // (VPX_EVAL_PROF)
            SoftCut::Cut3(cc, xx, nn, e1, e2, R, 1.0, la.data(), lt.data(), (int)lt.size() / 3, u);
         }
         const double S = u.U / 0.4, gl = std::sqrt(u.g[0] * u.g[0] + u.g[1] * u.g[1] + u.g[2] * u.g[2]);
         RubberContact::BarNode &b = nodes[(size_t)x];
         if (!(S > 0.0) || !(gl > 0.0))
         {
            b.d = 0.0;   // (its kept side out of the dent: no energy, no force)
            continue;
         }
         const double D = std::pow(S, 0.4), gD = gl * std::pow(S, -0.6);   // grad D = 0.4 S^-0.6 grad S, grad S = grad U / 0.4
         RubberContact::OwnTerm ot;
         ot.g = gD;
         for (int e = 0; e < 9; e++)
            ot.m[e] = u.H[e];
         ot.reff = 0.0;   // (a flat surface: the read's reff R)
         RubberContact::OwnTerms().push_back(ot);
         b = RubberContact::BarNode { D, V3(-u.g[0] / gl, -u.g[1] / gl, -u.g[2] / gl), 0, 0.0, V3(), 0.0 };
         b.own = (int)RubberContact::OwnTerms().size() - 1;
      }
      for (const auto &e : adj)
         nodes[(size_t)e.first].link = true;
      g_softCutReads.fetch_add(1, std::memory_order_relaxed);
   }
   inline void FeatureReadTail(const Object &o, const V3 &c, const double R, const double rho, FeatAnswer &out, std::vector<RubberContact::BarNode> &nodes,
                               const std::vector<int> &nodeFeat, const std::vector<std::pair<int, int>> &adj);
   // groove or curved feature i's nodes at c (FeatureRead's per-kind code for these kinds, the one copy, beside FeatTakeAt; P2a): a groove where it holds c (piece 5a); a curve's
   // ring spans where CurveRingAt (each touching span one node with its own term, its out.rings entry and its per-node ringDk / ringKtW / ringKtWg / ringDkg), else its node where
   // c's foot is on it and c inside its normal cone. Appended to the read's nodes and nodeFeat (the full read calls it for its grooves, then for its curves: the read's order)
   // rim_cells (brief_rimcells; ringA Q1-3, Q1-4): curved feature i's touched fixed rim cells at c (a circle or cone: its angle th from e1 toward e2; cell k = [k, k + 1) w,
   // w = 2 pi / kRimCells), each one friction patch (FeaturePressed). A cell's overlap with each span [lo, hi] (a closed span: every cell whole, its edges fixed) by 3-point Gauss
   // in the cell's own angle range: per Gauss node th_g = al a + be b (a, b the overlap's ends: a span end moves with c by its own slope, the node's dA / dB from RingSpansOf; a
   // cell edge is fixed), W_g = hw w_g J, F_g = LineF(cL, W_g, delta_g), delta_g = R - sqrt(h(th_g, c)), each with its exact slope on c (as the span's ringDkg: d delta = -(h_c +
   // h_th dth) / 2f, dW = w_g (dhw J + hw (J_c + J_th dth))). The cell: W = sum W_g, F = sum F_g, its load centroid th_c = sum F_g th_g / F, its normal n = h_c / 2f at th_c
   // (the unit vector from the rim point, or a cone's generator, to c), dn = (h_cc + h_cth dth_c^T) / 2f - h_c (h_c + h_th dth_c)^T / 4f^3; dk = F^(2/3), ktW = LineKt W
   // P2c port (lead 33 rule 2): a rounded curve's cells use exactly what its span nodes use: depth delta_g = RS - sqrt(h) (RS = R + rounding, the spans' RingSpansOf reach;
   // the ball touches the round, so every depth on the feature is measured to R + round), load cL = LineC(1, RS) (the caller's), grip kt1 = LineKt(1, R, R) as the spans'
   inline void RimCellsAt(const RubberContact::CurveShape &cs, const int i, const V3 &c, const double R, const double RS, const double cL, const RubberContact::RingSpan *sp, const int ns,
                          const std::vector<RubberContact::RingNode> &rn, const double *gtq, const double *gwq, FeatAnswer &out, const size_t ring0)
   {
      constexpr double kTwoPi = 6.283185307179586, w = kTwoPi / kRimCells;
      struct Acc
      {
         double W = 0.0, F = 0.0, Fth = 0.0;
         V3 dW, dF, dFth;
      };
      Acc acc[kRimCells];
      const auto add = [&](Acc &A, const double a, const double b, const double off, const V3 &da, const V3 &db) {   // (off: the 2 pi multiple taking th into the cell's range)
         const double hw = 0.5 * (b - a), mid = 0.5 * (a + b);
         const V3 dhw = (db - da) * 0.5;
         for (int g = 0; g < 3; g++)
         {
            const double al = 0.5 * (1.0 - gtq[g]), be = 0.5 * (1.0 + gtq[g]), th = mid + hw * gtq[g] - off;
            const V3 dth = da * al + db * be;
            RubberContact::RingLoc Lc;
            RubberContact::RingLocAt(cs, -1, th, c, Lc);
            const double f = std::sqrt(Lc.h), dl = RS - f;
            if (!(dl > 0.0) || !(f > 1e-12))
               continue;
            const double Wg = hw * gwq[g] * Lc.J, Fg = ContactLaw::LineF(cL, Wg, dl);
            const V3 dWg = (dhw * Lc.J + (Lc.JC + dth * Lc.JT) * hw) * gwq[g], dDl = (Lc.hC + dth * Lc.hT) * (-0.5 / f);
            const V3 dFg = (dWg * dl + dDl * Wg) * (2.0 * cL);
            A.W += Wg;
            A.dW = A.dW + dWg;
            A.F += Fg;
            A.dF = A.dF + dFg;
            A.Fth += Fg * th;
            A.dFth = A.dFth + dFg * th + dth * Fg;
         }
      };
      for (int j = 0; j < ns; j++)
      {
         const RubberContact::RingSpan &S = sp[j];
         if (S.closed)   // (the whole circle: every cell whole, fixed in the object)
         {
            for (int k = 0; k < kRimCells; k++)
               add(acc[k], k * w, (k + 1) * w, 0.0, V3(), V3());
            continue;
         }
         double lo = 0.0, hi = 0.0;   // (its ends and their slopes: its nodes' first interval start and last interval end, RingNode th = (A + B) / 2 + hw g)
         V3 dLo, dHi;
         bool any = false;
         for (int k = 0; k < S.nn; k++)
         {
            const RubberContact::RingNode &nd = rn[(size_t)(S.n0 + k)];
            const double m = nd.th - nd.hw * gtq[nd.gq], A = m - nd.hw, B = m + nd.hw;
            if (!any || A < lo)
            {
               lo = A;
               dLo = nd.dA;
            }
            if (!any || B > hi)
            {
               hi = B;
               dHi = nd.dB;
            }
            any = true;
         }
         if (!any || !(hi > lo))
            continue;
         const int m0 = (int)std::floor(lo / kTwoPi) - 1, m1 = (int)std::floor(hi / kTwoPi) + 1;
         for (int m = m0; m <= m1; m++)
            for (int k = 0; k < kRimCells; k++)
            {
               const double cA = k * w + m * kTwoPi, cB = cA + w, a = std::max(lo, cA), b = std::min(hi, cB);
               if (b > a)
                  add(acc[k], a, b, m * kTwoPi, lo > cA ? dLo : V3(), hi < cB ? dHi : V3());
            }
      }
      const double kt1 = ContactLaw::LineKt(1.0, R, R);
      FeatAnswer::Ring &r0 = out.rings[ring0];
      r0.c0 = (int)out.cells.size();
      for (size_t x = ring0; x < out.rings.size(); x++)
         out.rings[x].celled = true;
      for (int k = 0; k < kRimCells; k++)
      {
         const Acc &A = acc[k];
         if (!(A.F > 0.0) || !(A.W > 0.0))
            continue;
         const double thc = A.Fth / A.F;
         const V3 dthc = (A.dFth - A.dF * thc) / A.F;
         RubberContact::RingLoc Lc;
         RubberContact::RingLocAt(cs, -1, thc, c, Lc);
         const double f = std::sqrt(Lc.h);
         if (!(f > 1e-12))
            continue;
         FeatAnswer::Cell C;
         C.feat = i;
         C.cell = k;
         C.n = Lc.hC * (0.5 / f);
         const V3 df = (Lc.hC + dthc * Lc.hT) * (0.5 / f);   // (d f / dc)
         for (int p = 0; p < 3; p++)
            for (int q = 0; q < 3; q++)
               C.dn[(size_t)(3 * p + q)] = (Lc.hCC[3 * p + q] + RubberContact::V3c(Lc.hCT, p) * RubberContact::V3c(dthc, q)) * (0.5 / f) - RubberContact::V3c(Lc.hC, p) * RubberContact::V3c(df, q) * (0.5 / (f * f));
         C.dk = std::cbrt(A.F * A.F);
         C.dkg = A.dF * ((2.0 / 3.0) * C.dk / A.F);
         C.ktW = kt1 * A.W;
         C.ktWg = A.dW * kt1;
         out.cells.push_back(C);
      }
      r0.cn = (int)out.cells.size() - r0.c0;
   }
   inline void FeatCurvedAt(const Object &o, const int i, const V3 &c, const double R, const double rho, FeatAnswer &out, std::vector<RubberContact::BarNode> &nodes,
                            std::vector<int> &nodeFeat)
   {
      const Features &ft = o.feat;
      const int GB = ft.GrooveBase(), CB = ft.CurveBase();
      const auto add = [&](const int id, const double dist, const V3 &n, const int order, const double r, const V3 &t, const double k2 = 0.0) {
         nodes.push_back({ R - dist, n, order, r, t, k2 });
         nodeFeat.push_back(id);
      };
      if (i < CB)   // piece 5a: a groove, where it holds c: depth rho + R - Rg, normal toward the axis, turning about it at -rho (lead decisions 2, 4)
      {
         const GrooveFeat &g = ft.grooves[i - GB];
         double s, rho;
         V3 m;
         if (!g.Foot(c, s, rho, m) || !g.HoldsAt(s, m) || !(rho + R - g.Rg > 0.0))
            return;
         add(i, g.Rg - rho, m * -1.0, 0, -rho, g.u);
         return;
      }
      // surface bundle B: a curved feature, where c's foot is on it and c inside its normal cone (one contact per pressing direction; D1: r, t, k2')
      const RubberContact::CurveShape &cs = ft.curves[i - CB];
      // P2c: a rounded curve (Features::round rr > 0, the one shared rounding) is read at S = R + rr in place of R: its spans' half-angles and node depths S - |c - q|, its line law
      // LineC(1, S), a point read's depth S - f; its fade radius the face-edge blend with rho = rr. S == R bit for bit at rounding 0
      const double rr = ft.Round(i), RS = R + rr, rhoC = rr > 0.0 ? rr : rho;   // (RS: the spans below are named S)
      if (RubberContact::CurveRingAt(cs, c))   // (P1c: an author's cone on its concave side, settled 3) ring contact (StaticSurfaceDesign 8 R1-R5): a circle edge (brief_ring2 L: a rim loop; K: a cone) is a line: each touching span one contact, the line law summed over its Gauss nodes (3 per half span)
      {
         RubberContact::RingSpan sp[RubberContact::kRingSpans];
         bool fail = false;
         thread_local std::vector<RubberContact::RingNode> rn;
         rn.clear();
         const int ns = RubberContact::RingSpansOf(cs, c, RS, sp, rn, fail);
         if (fail && o.coneFail.v.fetch_add(1) == 0)   // (brief_ring2 K, rule 8: a cone span's Newton not converged: counted, logged and shown once)
         {
            PLOGW << "static_curves: object " << o.name << ": a cone's span end (closed form in cos(azimuth)) had a negative discriminant or a root outside its range at c (" << c.x << ", " << c.y << ", " << c.z
                  << "): the root clamped (counted)";
            g_coneFailNew.store(true);
         }
         // brief_ringgrad (lead 26, user OK 12-08): the stored energy per kH s25 = (1/0.4) sum_k c W_k delta_k^2 (the line law, contactlaw.h) over the span's Gauss nodes,
         // c = LineC(1, R): the fade held per touch (P6Design C12) through the hit's reff (the span's fade radius at its deepest node: probeOf below; held from touch start by the
         // surface's held radius, the energy then 0.4 kH(reff) s25); no per-node live fade. Force = -kH grad(0.4 s25), its gradient exact: each node's motion through its span's
         // ends (RingEnd: a free end by its implicit form, a cut end fixed) enters by the chain rule; m = Hess(0.4 s25) = 0.4 d(grad s25)/dc, symmetric
         const double reffRef = R, cL = ContactLaw::LineC(1.0, RS);
         const size_t ring0 = out.rings.size();   // (rim_cells: this feature's first span entry)
         static const double gtq[3] = { -0.7745966692414834, 0.0, 0.7745966692414834 }, gwq[3] = { 5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0 };
         // the span's fade radius: today's edge blend across against its nearer side's face (FeatReff's rule for a sharp curved edge) at node nd; a cone: none (reff R)
         const auto nodeReff = [&](const RubberContact::RingNode &nd) { return RingNodeReff(cs, nd, c, R, rhoC); };
         // a span's stored s25 at another centre (the gate's central difference, VPX_GROUP_JAC_MODE=1): the same read, span j; NaN where the read's spans differ
         const auto s25At = [&](const V3 &c2, const int j, const int ns0) {
            thread_local std::vector<RubberContact::RingNode> rn2;
            rn2.clear();
            RubberContact::RingSpan sp2[RubberContact::kRingSpans];
            bool f2 = false;
            if (RubberContact::RingSpansOf(cs, c2, RS, sp2, rn2, f2) != ns0)
               return std::numeric_limits<double>::quiet_NaN();
            double s = 0.0;
            for (int k = 0; k < sp2[j].nn; k++)
            {
               const RubberContact::RingNode &nd = rn2[(size_t)(sp2[j].n0 + k)];
               if (nd.delta > 0.0 && nd.f > 1e-12 && nd.W > 0.0)
                  s += ContactLaw::LineV(cL, nd.W, nd.delta) / 0.4;
            }
            return s;
         };
         for (int j = 0; j < ns; j++)
         {
            const RubberContact::RingSpan &S = sp[j];
            FeatAnswer::Ring rg;
            rg.feat = i;
            rg.span = j;
            rg.reffRef = reffRef;
            rg.n0 = (int)out.ringDk.size();
            rg.nn = S.nn;
            // a closed circle or cone (every azimuth touching): its nodes sit at fixed angles from the ball's azimuth, so s25 is a function of (rho, z) alone; its Hessian
            // by that form (below), free of the azimuth's 1 / rho
            const bool sym = S.closed && cs.kind != 4;
            double s25 = 0.0, m[9] = {}, vcc[9] = {}, dMax = 0.0;
            V3 G;   // grad(0.4 s25)
            int deep = -1;
            const auto addOuter = [](double *a, const V3 &x, const V3 &y, const double k) {   // a += k x y^T
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                     a[3 * p + q] += k * RubberContact::V3c(x, p) * RubberContact::V3c(y, q);
            };
            for (int k = 0; k < S.nn; k++)
            {
               const RubberContact::RingNode &nd = rn[(size_t)(S.n0 + k)];
               out.ringDk.push_back(0.0);
               out.ringKtW.push_back(0.0);
               out.ringKtWg.push_back(V3());
               out.ringDkg.push_back(V3());
               if (!(nd.delta > 0.0) || !(nd.f > 1e-12) || !(nd.W > 0.0))
                  continue;
               if (nd.delta > dMax)
               {
                  dMax = nd.delta;
                  deep = S.n0 + k;
               }
               // the node: V = cL w hw e(th, c), e = J delta^2, delta = R - sqrt(h); th = al A + be B, hw = (B - A) / 2 (al, be = (1 -+ g) / 2)
               RubberContact::RingLoc Lc;
               RubberContact::RingLocAt(cs, nd.seg, cs.kind == 4 ? nd.u : nd.th, c, Lc);
               const double f = nd.f, i2f = 0.5 / f, i4f3 = 0.25 / (f * f * f), dl = nd.delta, J = Lc.J;
               const double dT = -Lc.hT * i2f, dTT = -(Lc.hTT * i2f - Lc.hT * Lc.hT * i4f3);
               const V3 dC = Lc.hC * -i2f, dCT = (Lc.hCT * i2f - Lc.hC * (Lc.hT * i4f3)) * -1.0;
               double dCC[9];
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                     dCC[3 * p + q] = -(Lc.hCC[3 * p + q] * i2f - RubberContact::V3c(Lc.hC, p) * RubberContact::V3c(Lc.hC, q) * i4f3);
               const double e = J * dl * dl, eT = Lc.JT * dl * dl + 2.0 * J * dl * dT, eTT = Lc.JTT * dl * dl + 4.0 * Lc.JT * dl * dT + 2.0 * J * (dT * dT + dl * dTT);
               const V3 eC = Lc.JC * (dl * dl) + dC * (2.0 * J * dl), eCT = Lc.JCT * (dl * dl) + (Lc.JC * dT + dC * Lc.JT) * (2.0 * dl) + (dC * dT + dCT * dl) * (2.0 * J);
               double eCC[9] = {};
               addOuter(eCC, Lc.JC, dC, 2.0 * dl);
               addOuter(eCC, dC, Lc.JC, 2.0 * dl);
               addOuter(eCC, dC, dC, 2.0 * J);
               for (int x = 0; x < 9; x++)
                  eCC[x] += 2.0 * J * dl * dCC[x];
               const double gg = gtq[nd.gq], w = cL * gwq[nd.gq], hw = nd.hw, al = 0.5 * (1.0 - gg), be = 0.5 * (1.0 + gg);
               const double VA = w * (-0.5 * e + hw * al * eT), VB = w * (0.5 * e + hw * be * eT);
               const double VAA = w * (-al * eT + hw * al * al * eTT), VBB = w * (be * eT + hw * be * be * eTT), VAB = w * (0.5 * (al - be) * eT + hw * al * be * eTT);
               const V3 VC = eC * (w * hw), VCA = (eC * -0.5 + eCT * (hw * al)) * w, VCB = (eC * 0.5 + eCT * (hw * be)) * w;
               const V3 &dA = nd.dA, &dB = nd.dB;
               s25 += w * hw * e / 0.4;
               for (int x = 0; x < 9; x++)
                  vcc[x] += eCC[x] * w * hw;
               if (sym)
                  G = G + VC;   // (the azimuth's term sum (VA + VB) e_phi / rho is 0: the mirrored set)
               else
               {
                  G = G + VC + dA * VA + dB * VB;
                  addOuter(m, VCA, dA, 1.0);
                  addOuter(m, dA, VCA, 1.0);
                  addOuter(m, VCB, dB, 1.0);
                  addOuter(m, dB, VCB, 1.0);
                  addOuter(m, dA, dA, VAA);
                  addOuter(m, dB, dB, VBB);
                  addOuter(m, dA, dB, VAB);
                  addOuter(m, dB, dA, VAB);
                  for (int x = 0; x < 9; x++)
                     m[x] += eCC[x] * w * hw + VA * nd.hA[x] + VB * nd.hB[x];
               }
               // its friction (R5): the patch the shared friction groups load with F_k ((F_k / kH)^(2/3)), its line grip kt W (no fade: brief_ringgrad 4, see the result) and
               // its slope dW = w (J dhw + hw (J_c + J_th dth))
               const double Fk = ContactLaw::LineF(cL, nd.W, dl), ktW = ContactLaw::LineKt(1.0, R, R) * nd.W;
               const V3 dTh = sym ? V3() : dA * al + dB * be, dHw = sym ? V3() : (dB - dA) * 0.5;
               const V3 dW = (dHw * J + (Lc.JC + dTh * Lc.JT) * hw) * gwq[nd.gq];
               out.ringDk.back() = std::cbrt(Fk * Fk);
               out.ringKtW.back() = ktW;
               out.ringKtWg.back() = dW * (ktW / nd.W);
               // brief_ringpatch: the patch depth's exact slope. dk = F_k^(2/3), F_k = 2 cL W delta (cL held): d dk / dc = (2/3) dk (dW / W + d delta / dc), each total: the
               // node's parameter th moving with its span's ends (dA, dB; a closed span's both phi_c's, so also where sym), d delta / dc = dC + dT dth, dW as above
               const V3 dThE = dA * al + dB * be, dHwE = (dB - dA) * 0.5;
               const V3 dWE = (dHwE * J + (Lc.JC + dThE * Lc.JT) * hw) * gwq[nd.gq], dDl = dC + dThE * dT;
               out.ringDkg.back() = (dWE / nd.W + dDl / dl) * ((2.0 / 3.0) * out.ringDk.back());
            }
            if (!(s25 > 0.0))
               continue;
            if (sym)   // H = P vcc P + (S_rho / rho) e_phi e_phi^T (P = I - e_phi e_phi^T; on the axis S_rho / rho -> e_rho^T vcc e_rho)
            {
               const V3 u = cs.kind == 2 ? V3(0.0, 0.0, 1.0) : cs.u, dc = c - cs.c;
               const double x = dc.Dot(cs.e1), y = dc.Dot(cs.e2), rr = std::sqrt(x * x + y * y);
               const V3 eR = rr > RubberContact::kRingAxis ? (cs.e1 * x + cs.e2 * y) / rr : cs.e1 * std::cos(S.mid) + cs.e2 * std::sin(S.mid), eP = u.Cross(eR);
               double P[9];
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                     P[3 * p + q] = (p == q ? 1.0 : 0.0) - RubberContact::V3c(eP, p) * RubberContact::V3c(eP, q);
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                  {
                     double a = 0.0;
                     for (int r = 0; r < 3; r++)
                        for (int t = 0; t < 3; t++)
                           a += P[3 * p + r] * vcc[3 * r + t] * P[3 * t + q];
                     m[3 * p + q] = a;
                  }
               double kap = 0.0;
               if (rr > RubberContact::kRingAxis)
                  kap = G.Dot(eR) / rr;
               else
                  for (int p = 0; p < 3; p++)
                     for (int q = 0; q < 3; q++)
                        kap += RubberContact::V3c(eR, p) * vcc[3 * p + q] * RubberContact::V3c(eR, q);
               addOuter(m, eP, eP, kap);
            }
            const V3 gs = G / 0.4;
            const double D = std::pow(s25, 0.4), sc = 0.4 * D / s25;   // (grad D = 0.4 s25^-0.6 grad s25)
            const V3 gD = gs * sc;
            const double gl = gD.Length();
            if (!(gl > 1e-12))
               continue;
            static const bool fdCheck = []() { const char *const e = getenv("VPX_GROUP_JAC_MODE"); return e != nullptr && atoi(e) == 1; }();
            if (fdCheck)   // brief_ringgrad gate a (diagnostic): the coded grad s25 against central differences of the stored s25 (step 1e-4 D)
               RingGradCheck(o, c, gs, D * 1e-4, [&](const V3 &c2) { return s25At(c2, j, ns); });
            RubberContact::OwnTerm ot;
            ot.g = gl;
            for (int e = 0; e < 9; e++)
               ot.m[e] = m[e];
            ot.reff = deep >= 0 ? nodeReff(rn[(size_t)deep]) : R;
            RubberContact::OwnTerms().push_back(ot);
            // brief_span: the span normal n = -G / |G| (G = grad(0.4 s25), gD's direction), its slope dn = -(I - n n^T) m / |G| (m = Hess(0.4 s25), symmetric)
            const V3 ns = gD / -gl;
            const double Gl = G.Length();
            for (int p = 0; p < 3; p++)
               for (int q = 0; q < 3; q++)
               {
                  double a = 0.0;
                  for (int r = 0; r < 3; r++)
                     a += ((p == r ? 1.0 : 0.0) - RubberContact::V3c(ns, p) * RubberContact::V3c(ns, r)) * m[3 * r + q];
                  rg.dn[(size_t)(3 * p + q)] = -a / Gl;
               }
            rg.node = (int)nodes.size();
            RubberContact::BarNode bn { D, ns, 0, 0.0, V3(), 0.0 };
            bn.own = (int)RubberContact::OwnTerms().size() - 1;
            nodes.push_back(bn);
            nodeFeat.push_back(i);
            out.rings.push_back(rg);
         }
         if (g_rimCells && cs.kind != 4 && out.rings.size() > ring0)
            RimCellsAt(cs, i, c, R, RS, cL, sp, ns, rn, gtq, gwq, out, ring0);
         return;
      }
      RubberContact::CurveFoot cf;
      if (!RubberContact::CurveFootOf(cs, c, cf) || !cf.cone || cf.f >= RS || cf.f <= 1e-12)
         return;
      add(i, cf.f - rr, cf.n, 0, cf.r, cf.t, cf.k2);   // (P2c: depth R - (f - rr) = S - f, the foot rr out along n)
   }
   // born_depth (brief_bornd, lead 35; ContactSettings::bornDepth): a ring span's or rim cell's own depth function at centre c (ball radius R), its piece id RingPieceId(feature,
   // span or cell): the function its patch's depth is at its read's centre (FeatCurvedAt), here at another centre. A span (a feature not celled): d = Fs^(2/3), Fs = sum_k F_k
   // over the span's pressing Gauss nodes at c (RingSpansOf at c, the span's index; F_k the line law's load, as ringDk); none pressing (the span not touching at c): the
   // feature's deepest point's signed depth RS - |c - q| (q its nearest point, CurveNearest; <= 0 where no span touches), equal to Fs^(2/3) = 0 where it starts to press. A cell
   // (rim_cells, a celled feature): its dk = F^(2/3) at c (RimCellsAt); not pressing: RS - f at its angle nearest c's azimuth (<= 0 where no span overlaps it). RS = R + the
   // feature's rounding. False: the id is no ring piece of o
   inline bool RingOwnDepth(const Object &o, const int id, const V3 &c, const double R, double &d)
   {
      const Features &ft = o.feat;
      const int base = kFeatPiece + ft.Count(), CB = ft.CurveBase();
      if (id < base)
         return false;
      const int i = CB + (id - base) / kRingIdStride, j = (id - base) % kRingIdStride;
      if (i >= ft.Count())
         return false;
      const RubberContact::CurveShape &cs = ft.curves[(size_t)(i - CB)];
      const double RS = R + ft.Round(i), cL = ContactLaw::LineC(1.0, RS);
      RubberContact::RingSpan sp[RubberContact::kRingSpans];
      thread_local std::vector<RubberContact::RingNode> rn;
      rn.clear();
      bool fail = false;
      const int ns = RubberContact::RingSpansOf(cs, c, RS, sp, rn, fail);
      if (!(g_rimCells && cs.kind != 4))   // (a span)
      {
         double Fs = 0.0;
         if (j < ns)
            for (int k = 0; k < sp[j].nn; k++)
            {
               const RubberContact::RingNode &nd = rn[(size_t)(sp[j].n0 + k)];
               if (nd.delta > 0.0 && nd.f > 1e-12 && nd.W > 0.0)
                  Fs += ContactLaw::LineF(cL, nd.W, nd.delta);
            }
         d = Fs > 0.0 ? std::cbrt(Fs * Fs) : RS - (c - RubberContact::CurveNearest(cs, c)).Length();
         return true;
      }
      if (ns > 0)   // (a cell: the feature's cells at c)
      {
         static const double gtq[3] = { -0.7745966692414834, 0.0, 0.7745966692414834 }, gwq[3] = { 5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0 };
         thread_local FeatAnswer fa;
         fa.rings.assign(1, FeatAnswer::Ring());
         fa.cells.clear();
         RimCellsAt(cs, i, c, R, RS, cL, sp, ns, rn, gtq, gwq, fa, 0);
         for (const FeatAnswer::Cell &C : fa.cells)
            if (C.cell == j)
            {
               d = C.dk;
               return true;
            }
      }
      constexpr double kTwoPi = 6.283185307179586, w = kTwoPi / kRimCells;
      const V3 dc = c - cs.c;
      const double phi = std::atan2(dc.Dot(cs.e2), dc.Dot(cs.e1)), t = phi - j * w - kTwoPi * std::floor((phi - j * w) / kTwoPi);   // (t: c's azimuth past the cell's start, [0, 2 pi))
      const double th = t <= w ? j * w + t : t - w < kTwoPi - t ? (j + 1) * w : j * w;
      RubberContact::RingLoc Lc;
      RubberContact::RingLocAt(cs, -1, th, c, Lc);
      d = RS - std::sqrt(Lc.h);
      return true;
   }
   // soft_cut: SoftCutBeyond's own first test, the one copy both reads use: crease edge feature e (an edge id, its regions ra, rb) has one region holding its foot and the other
   // not (regNode: by region its node, -1 none)
   inline bool SoftCutCrease(const Features &ft, const int e, const std::vector<int> &regNode)
   {
      const EdgeFeat &ef = ft.edges[(size_t)(e - (int)ft.regions.size())];
      return ef.rb >= 0 && (regNode[(size_t)ef.ra] >= 0) != (regNode[(size_t)ef.rb] >= 0);
   }
   // soft_cut: SoftCutBeyond's wiring, the one copy both reads call (lead 29's placement): the regions beyond the pressed creases (creases: those passing SoftCutCrease, in the
   // read's order) added as nodes (nodes, nodeFeat), each one's node set in regNode, and listed in beyond (region, node pairs) for the read's reset (SoftCutBeyondEnd). nd, dv:
   // the read's scratch, as FeatNodeAt writes it; part: the VPX_EVAL_PROF timer (0 the full read, 1 the held read)
   inline void SoftCutBeyondAt(const Object &o, const V3 &c, const double R, const std::vector<int> &creases, const int part, std::vector<int> &regNode,
                               std::vector<RubberContact::BarNode> &nodes, std::vector<int> &nodeFeat, std::vector<int> &beyond, RubberContact::BarNode &nd, V3 &dv)
   {
      const SoftCutTime tm(part);   // (VPX_EVAL_PROF)
      SoftCutBeyond(o, c, R, creases, [&](const int e) { return FeatNodeAt(o, e, kHeldHump, c, R, nd, dv); }, [&](const int r) { return regNode[(size_t)r] >= 0; },
                    [&](const int r, const RubberContact::BarNode &b) { beyond.push_back(r); beyond.push_back((int)nodes.size()); nodes.push_back(b); nodeFeat.push_back(r); });
      for (size_t k = 0; k < beyond.size(); k += 2)
         regNode[(size_t)beyond[k]] = beyond[k + 1];
   }
   // soft_cut: a read's reset of its beyond regions in regNode (SoftCutBeyondAt's list; empty where none was added)
   inline void SoftCutBeyondEnd(const std::vector<int> &beyond, std::vector<int> &regNode)
   {
      for (size_t k = 0; k < beyond.size(); k += 2)
         regNode[(size_t)beyond[k]] = -1;
   }
   inline void FeatureRead(const Object &o, const V3 &c, const double R, const double rho, FeatAnswer &out, const std::vector<int> *const list = nullptr)
   {
      using RubberContact::BarNode;
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size(), GB = ft.GrooveBase(), CB = ft.CurveBase();
      FeatAnswerClear(out);
      thread_local std::vector<int> found, regNode, nodeFeat;
      thread_local std::vector<BarNode> nodes;
      thread_local std::vector<std::pair<int, int>> adj;
      found.clear();
      nodes.clear();
      adj.clear();
      nodeFeat.clear();
      if (list != nullptr)
      {
         for (const int i : *list)
         {
            V3 lo, hi;
            FeatureBox(o, i, lo, hi);
            if (RubberContact::BoxD2(lo, hi, c) <= R * R)
               found.push_back(i);
         }
      }
      else
         RubberContact::QueryTree(ft.nodes, ft.order, [&o](const int i, V3 &lo, V3 &hi) { FeatureBox(o, i, lo, hi); }, c, R * R, found);
      out.within = (int)found.size();
      if (regNode.size() < (size_t)NR)
         regNode.resize(NR, -1);
      const auto addNode = [&](const int id, const BarNode &nd) {
         nodes.push_back(nd);
         nodeFeat.push_back(id);
      };
      BarNode nd;
      V3 dv;
      int holding = 0;   // (soft_cut: the regions holding their feet)
      for (const int i : found)   // regions (each node with its own test: FeatTakeAt, the held read's too)
         if (i < NR)
         {
            if (!FeatTakeAt(o, i, kHeldRegion, c, R, nd, dv))
               continue;
            regNode[i] = (int)nodes.size();
            addNode(i, nd);
            holding++;
         }
      // soft_cut (brief_cutfast): SoftCutBeyond's creases, the found crease edges with one region holding its foot and the other not (its own first test, in the found order,
      // SoftCutCrease), collected in this walk instead of a walk of their own; no region holding: none can qualify (SoftCutBeyond would take none), so none are collected and it
      // is not called
      const bool cutOn = o.softCut && holding > 0;
      thread_local std::vector<int> creases;
      creases.clear();
      for (const int i : found)   // edges (build 3: a shared line in its hump role below)
         if (i >= NR && i < NR + NE)
         {
            if (cutOn && SoftCutCrease(ft, i, regNode))
               creases.push_back(i);
            if (!ft.Dead(i) && !ft.IsLine(i - NR) && FeatTakeAt(o, i, kHeldEdge, c, R, nd, dv))
               addNode(i, nd);
         }
      for (const int i : found)   // corners
         if (i >= NR + NE && i < GB && !ft.Dead(i) && FeatTakeAt(o, i, kHeldCorner, c, R, nd, dv))
            addNode(i, nd);
      for (const int i : found)   // grooves (FeatCurvedAt, the one copy)
         if (i >= GB && i < CB)
            FeatCurvedAt(o, i, c, R, rho, out, nodes, nodeFeat);
      for (const int i : found)   // curved features (FeatCurvedAt: ring spans or a curve's node)
         if (i >= CB)
            FeatCurvedAt(o, i, c, R, rho, out, nodes, nodeFeat);
      thread_local std::vector<int> beyond;
      beyond.clear();
      if (cutOn && !creases.empty())   // soft_cut: a region beyond a pressed crease it shares with a region holding its foot (SoftCutBeyondAt; its creases from the edges' walk)
         SoftCutBeyondAt(o, c, R, creases, 0, regNode, nodes, nodeFeat, beyond, nd, dv);
      for (const int i : found)   // humps: a crease edge between two pressing regions, at its segment's depth when pressed
         if (i >= NR && i < NR + NE)
         {
            const EdgeFeat &ef = ft.edges[i - NR];
            if (ef.rb < 0 || regNode[ef.ra] < 0 || regNode[ef.rb] < 0 || ft.Dead(i))
               continue;
            if (!FeatNodeAt(o, i, kHeldHump, c, R, nd, dv))
               continue;
            const int k = (int)nodes.size();
            addNode(i, nd);
            adj.emplace_back(k, regNode[ef.ra]);
            adj.emplace_back(k, regNode[ef.rb]);
         }
      if (!ft.line.empty())   // build 3: a hinge's shared lines, each where it presses, linked to its owners' nodes where they press
         for (const int i : found)
            if (i >= NR && i < NR + NE && ft.IsLine(i - NR) && FeatNodeAt(o, i, kHeldHump, c, R, nd, dv))
               LineNode(ft, i, nd, nodes, nodeFeat, adj);
      if (ft.freeEdges > 0)   // build 1: a free line's joint between two pressing edges (the inside of its bend) is their pass: a corner hump, linked to both (P6Design 0)
      {
         thread_local std::vector<int> edgeNode;   // (by edge: its node, -1 none; the pressed ones reset after)
         if (edgeNode.size() < (size_t)NE)
            edgeNode.resize((size_t)NE, -1);
         const int n0 = (int)nodes.size();
         for (int x = 0; x < n0; x++)
            if (nodeFeat[(size_t)x] >= NR && nodeFeat[(size_t)x] < NR + NE)
               edgeNode[(size_t)(nodeFeat[(size_t)x] - NR)] = x;
         int e0, e1;
         for (const int i : found)
            if (i >= NR + NE && i < GB && CornerFreeEdges(ft, i - NR - NE, e0, e1) && edgeNode[(size_t)e0] >= 0 && edgeNode[(size_t)e1] >= 0
                && FeatNodeAt(o, i, kHeldHump, c, R, nd, dv))
            {
               const int k = (int)nodes.size();
               addNode(i, nd);
               adj.emplace_back(k, edgeNode[(size_t)e0]);
               adj.emplace_back(k, edgeNode[(size_t)e1]);
            }
         for (int x = 0; x < n0; x++)
            if (nodeFeat[(size_t)x] >= NR && nodeFeat[(size_t)x] < NR + NE)
               edgeNode[(size_t)(nodeFeat[(size_t)x] - NR)] = -1;
      }
      for (const int i : found)
         if (i < NR)
            regNode[i] = -1;
      SoftCutBeyondEnd(beyond, regNode);   // (soft_cut: a beyond region, if not among the found)
      FeatureReadTail(o, c, R, rho, out, nodes, nodeFeat, adj);
   }
   // the held read (heldplan 3c; brief_heldA2: the set taken once per cycle): FeatureRead over the held features only (held: id * 4 + role in the read's node order,
   // CoreSurf::HeldSetReach), each node with its own test (FeatTakeAt, the full read's per-kind code), a hump where both its regions press this round, then the full read's own
   // tail (MergeBars, Finish, the patches); no list walk, no box test (a feature makes a node only within R of c, where its box is too): the same answer as FeatureRead at every c
   // within the cycle's reach of the set's centre (no feature off the set comes within R there; the check mode compares it). P2b: a held groove or curved feature (id >= GrooveBase,
   // taken by id range before any role) by FeatCurvedAt, the full read's one copy (its own tests; a ring's spans found again at c every read)
   // StepListDesign 8.1 (pr): pk, the item's kept pieces (read only; null or another object's: none): a held region, edge, corner or hump whose kept bound lb - |c - its c|
   // is beyond R + rho cannot press (PiecesNearest's rule; FeatNodeAt makes no node at R + its rounding or more) and is not tested; a groove or curve always is. nSkip: [0]
   // pieces skipped, with pk->check (VPX_CARRY_CHECK) [1] of them tested anyway, [2] those that pressed (a bound fault, target 0)
   inline void FeatureReadHeld(const Object &o, const V3 &c, const double R, const double rho, FeatAnswer &out, const std::vector<int> &held,
                               const RubberContact::PieceKeep *const pk = nullptr, long *const nSkip = nullptr)
   {
      const bool bound = pk != nullptr && pk->o == &o && nSkip != nullptr && !RubberContact::g_heldSkipOff;
      const auto cannotPress = [&](const int i, const int role) {
         const auto f = std::lower_bound(pk->p.begin(), pk->p.end(), i, [](const RubberContact::PieceRec &r, const int j) { return r.id < j; });
         if (f == pk->p.end() || f->id != i)
            return false;
         const double m = f->lb - (R + rho);
         if (!(m > 0.0) || !(m * m > (c - f->c).Dot(c - f->c)))
            return false;
         nSkip[0]++;
         if (pk->check)
         {
            RubberContact::BarNode nd0;
            V3 dv0;
            nSkip[1]++;
            if (role == kHeldHump ? FeatNodeAt(o, i, role, c, R, nd0, dv0) : FeatTakeAt(o, i, role, c, R, nd0, dv0))
               nSkip[2]++;
         }
         return true;
      };
      using RubberContact::BarNode;
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), GB = ft.GrooveBase();
      FeatAnswerClear(out);
      thread_local std::vector<int> regNode, nodeFeat;
      thread_local std::vector<BarNode> nodes;
      thread_local std::vector<std::pair<int, int>> adj;
      nodes.clear();
      adj.clear();
      nodeFeat.clear();
      out.within = (int)held.size();
      if (regNode.size() < (size_t)NR)
         regNode.resize(NR, -1);
      BarNode nd;
      V3 dv;
      const int NE = (int)ft.edges.size();
      thread_local std::vector<int> edgeNode;   // (build 1, a free line's corner hump: by edge its node, -1 none; the held edges reset after)
      if (ft.freeEdges > 0 && edgeNode.size() < (size_t)NE)
         edgeNode.resize((size_t)NE, -1);
      thread_local std::vector<int> creases, beyond;
      beyond.clear();
      bool cutDone = !o.softCut;
      int holding = 0;   // (soft_cut: the regions holding their feet)
      for (size_t x = 0; x < held.size(); x++)
      {
         const int h = held[x], i = h >> 2, role = h & 3;
         // soft_cut: before the first hump (the held order: regions, edges, corners, then the humps), the regions beyond pressed creases. Its creases are the held humps, all
         // at or after this first one (brief_cutfast: the walk starts here); no region holding: none can qualify (SoftCutBeyond would take none), not called. brief_cutfast2:
         // only the humps passing SoftCutBeyond's own first test (two regions, one holding its foot and the other not: regNode does not change before its test), in the same
         // order; none: not called
         if (role == kHeldHump && !cutDone)
         {
            cutDone = true;
            creases.clear();
            if (holding > 0)
               for (size_t x2 = x; x2 < held.size(); x2++)
                  if ((held[x2] & 3) == kHeldHump && SoftCutCrease(ft, held[x2] >> 2, regNode))
                     creases.push_back(held[x2] >> 2);
            if (!creases.empty())
               SoftCutBeyondAt(o, c, R, creases, 1, regNode, nodes, nodeFeat, beyond, nd, dv);
         }
         if (bound && i < GB && cannotPress(i, role))   // (pr: its kept bound says it cannot press)
            continue;
         if (i >= GB)   // P2b: a groove or curved feature, by id (FeatCurvedAt: a groove's node, a curve's ring spans or node)
         {
            FeatCurvedAt(o, i, c, R, rho, out, nodes, nodeFeat);
            continue;
         }
         if (role == kHeldHump && i >= NR + NE)   // build 1: a free line's corner hump, where both its edges press (held only when both are: HeldSetReach)
         {
            int e0, e1;
            if (!CornerFreeEdges(ft, i - NR - NE, e0, e1) || edgeNode[(size_t)e0] < 0 || edgeNode[(size_t)e1] < 0 || !FeatTakeAt(o, i, role, c, R, nd, dv))
               continue;
            const int k = (int)nodes.size();
            nodes.push_back(nd);
            nodeFeat.push_back(i);
            adj.emplace_back(k, edgeNode[(size_t)e0]);
            adj.emplace_back(k, edgeNode[(size_t)e1]);
            continue;
         }
         if (role == kHeldHump && ft.IsLine(i - NR))   // build 3: a hinge's shared line, where it presses (its owners held before it: HeldSetReach)
         {
            if (FeatNodeAt(o, i, role, c, R, nd, dv))
               LineNode(ft, i, nd, nodes, nodeFeat, adj);
            continue;
         }
         if (role == kHeldHump)
         {
            const EdgeFeat &ef = ft.edges[(size_t)(i - NR)];
            if (regNode[ef.ra] < 0 || regNode[ef.rb] < 0 || !FeatTakeAt(o, i, role, c, R, nd, dv))
               continue;
            const int k = (int)nodes.size();
            nodes.push_back(nd);
            nodeFeat.push_back(i);
            adj.emplace_back(k, regNode[ef.ra]);
            adj.emplace_back(k, regNode[ef.rb]);
            continue;
         }
         if (!FeatTakeAt(o, i, role, c, R, nd, dv))
            continue;
         if (role == kHeldRegion)
         {
            regNode[i] = (int)nodes.size();
            holding++;
         }
         else if (role == kHeldEdge && ft.freeEdges > 0)
            edgeNode[(size_t)(i - NR)] = (int)nodes.size();
         nodes.push_back(nd);
         nodeFeat.push_back(i);
      }
      for (const int h : held)
         if ((h & 3) == kHeldRegion)
            regNode[h >> 2] = -1;
         else if ((h & 3) == kHeldEdge && ft.freeEdges > 0)
            edgeNode[(size_t)((h >> 2) - NR)] = -1;
      SoftCutBeyondEnd(beyond, regNode);   // (soft_cut: a beyond region not in the held list's regions)
      HeldPressing() = (int)nodes.size();
      FeatureReadTail(o, c, R, rho, out, nodes, nodeFeat, adj);
   }
   // FeatureRead's tail from its nodes (the full read's and the held read's): the deepest, the merge into peaks and patches (MergeBars, Finish), each patch's deepest
   inline void FeatureReadTail(const Object &o, const V3 &c, const double R, const double rho, FeatAnswer &out, std::vector<RubberContact::BarNode> &nodes,
                               const std::vector<int> &nodeFeat, const std::vector<std::pair<int, int>> &adj)
   {
      if (o.softCut)   // (soft_cut: the pressed regions cut at their pressed creases, or sunk together: SoftCutNodes, once here for both reads; lead 29's placement)
         SoftCutNodes(o, c, R, nodes, nodeFeat, adj);
      thread_local std::vector<RubberContact::PatchSum> patches;
      if (nodes.empty())
         return;
      out.overlap = true;
      const int top = RubberContact::DeepestNode(nodes);
      out.nodes.assign(nodes.begin(), nodes.end());   // piece 4 (capacity reused)
      out.nodeFeat.assign(nodeFeat.begin(), nodeFeat.end());
      out.adj.assign(adj.begin(), adj.end());   // (contact identity 2b-1: the pressed links, before MergeBars)
      out.nodePatch.assign(nodes.size(), 0);
      out.top = top;
      const auto probeOf = [&](const int x, double &delta, V3 &n, double &reff, double &reffFar) {
         delta = nodes[x].d;
         n = nodes[x].n;
         if (nodes[x].own >= 0)   // ring contact: the span's fade radius (brief_ringgrad 1: its kH, held per touch by the surface's held radius; reffFar R as before)
         {
            const double rs = RubberContact::OwnTerms()[(size_t)nodes[x].own].reff;
            reff = rs > 0.0 ? rs : R;
            reffFar = R;
            return;
         }
         reff = FeatReff(o, nodeFeat[x], c, c - n * (R - delta), n, R, rho, reffFar);
      };
      probeOf(top, out.delta, out.normal, out.reff, out.reffFar);
      out.grad = nodes[top].own >= 0 ? RubberContact::OwnTerms()[nodes[top].own].g : 1.0;   // (ring contact: its depth's gradient length)
      out.deep = nodeFeat[top];
      const auto onePatch = [&]() {
         FeatPatch p;
         p.delta = out.delta;
         p.normal = out.normal;
         p.grad = out.grad;
         p.reff = out.reff;
         p.reffFar = out.reffFar;
         p.deep = out.deep;
         p.first = 0;
         p.count = (int)nodeFeat.size();
         p.deepNode = top;
         out.ids.assign(nodeFeat.begin(), nodeFeat.end());
         out.patches.push_back(p);
      };
      if (nodes.size() < 2)
      {
         out.peaks = 1;
         onePatch();
         return;
      }
      RubberContact::FoldSum sum;
      out.peaks = RubberContact::MergeBars(nodes, adj, sum, &patches);
      if (out.peaks <= 1)
      {
         onePatch();
         return;
      }
      RubberContact::TubeProbe m;
      m.delta = out.delta;
      m.normal = out.normal;
      sum.Finish(m);
      out.delta = m.delta;
      out.normal = m.normal;
      out.grad = m.grad;
      if (patches.size() <= 1)
      {
         onePatch();
         return;
      }
      const std::vector<int> &np = RubberContact::NodePatch();
      out.nodePatch.assign(np.begin(), np.begin() + nodes.size());
      for (int p = 0; p < (int)patches.size(); p++)
      {
         FeatPatch fp;
         fp.deepNode = patches[p].deep;
         RubberContact::TubeProbe q;
         probeOf(patches[p].deep, q.delta, q.normal, fp.reff, fp.reffFar);
         patches[p].sum.Finish(q);
         fp.delta = q.delta;
         fp.normal = q.normal;
         fp.grad = q.grad;
         fp.deep = nodeFeat[patches[p].deep];
         fp.first = (int)out.ids.size();
         for (int x = 0; x < (int)nodes.size(); x++)
            if (np[x] == p)
               out.ids.push_back(nodeFeat[x]);
         fp.count = (int)out.ids.size() - fp.first;
         out.patches.push_back(fp);
      }
   }
   // static features piece 4: the nearest point q of the object's surface to c over the listed features (list null: every feature): a region where it holds c's foot (its plane
   // distance first, then the outline), an edge's segment with its ends (every outline point lies on an edge feature; a corner is an edge's end); on equal distances the region. dist,
   // n (unit, surface -> c; a region's normal where c is on it), id (the feature holding q: an edge's end is its corner where it has one).
   // surface split (runs/2026-12-08-surface-split/brief_radius.md): exact within the radius rho it answers for: the nearest feature with distance < rho, or none (false, dist = rho).
   // Candidates: the list where it is complete for rho at c (the ball's query listed every feature whose box lies within r of its centre c0, so every feature within rho of c where
   // |c - c0| + rho <= r), else the object's tree queried at (c, rho) (FeatureRead's no-list read); fellBack: a list was given but not complete for rho (the caller counts it)
   // FeatureNearest's one feature i (its own closed form at c): where its nearest point is its own and nearer than best, best, q, n,
   // id take it; else unchanged. arc (P1c step 3, a closed edge's part, RubberContact::CurveArcOf): a curved feature's nearest point over that arc only
   inline void NearestOne(const Object &o, const int i, const V3 &c, double &best, V3 &q, V3 &n, int &id, const RubberContact::CurveArc *const arc = nullptr)
   {
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size(), GB = ft.GrooveBase(), CB = ft.CurveBase();
      {
         if (ft.Dead(i))
            return;   // (surface bundle B: a polygon edge or corner a curved feature takes)
         if (i < NR)
         {
            // (brief_cuts 3: the region test uncached, RegionHoldsEval: faster here than RegionHolds' per-thread cache, whose stored value is RegionHoldsEval's)
            const Region &rg = ft.regions[i];
            const double h = rg.n.Dot(c) - rg.d, a = std::abs(h);
            if (const double rr = ft.Round(i); rr > 0.0)   // build 3: a rounded region (a hinge plate, two-sided): its surface rr out, its distance a - rr (negative inside)
            {
               if (a - rr >= best || !RegionHoldsEval(rg, c))
                  return;
               best = a - rr;
               n = h < 0.0 ? rg.n * -1.0 : rg.n;
               q = c - rg.n * h + n * rr;
               id = i;
               return;
            }
            if (a >= best || !RegionHoldsEval(rg, c))
               return;
            best = a;
            q = c - rg.n * h;
            n = h < 0.0 ? rg.n * -1.0 : rg.n;
            id = i;
         }
         else if (i < NR + NE)
         {
            if (ft.IsLine(i - NR))
               return;   // (build 3: a hinge's shared line lies on its owners' surfaces: theirs answer)
            const EdgeFeat &ef = ft.edges[i - NR];
            const V3 &a = o.vtx[ef.v0], &b = o.vtx[ef.v1];
            const V3 p = RubberContact::SegNearest(a, b, c), dv = c - p;
            const double d = dv.Length();
            if (const double rr = ft.Round(i); rr > 0.0)   // build 1: a rounded edge (its ends the corners' spheres): the surface rr out, its distance d - rr (negative inside)
            {
               if (d - rr >= best || d <= 1e-12)
                  return;
               best = d - rr;
               n = dv / d;
               q = p + n * rr;
               const int v = p.x == a.x && p.y == a.y && p.z == a.z ? ef.v0 : p.x == b.x && p.y == b.y && p.z == b.z ? ef.v1 : -1;
               id = v >= 0 && ft.links.vCorner[v] >= 0 ? ft.links.vCorner[v] : i;
               return;
            }
            if (d >= best)
               return;
            best = d;
            q = p;
            if (d > 1e-12)
               n = dv / d;
            else
               n = (c - p).Dot(ef.na) < 0.0 ? ef.na * -1.0 : ef.na;
            const int v = p.x == a.x && p.y == a.y && p.z == a.z ? ef.v0 : p.x == b.x && p.y == b.y && p.z == b.z ? ef.v1 : -1;   // (SegNearest returns an end's exact bits)
            id = v >= 0 && ft.links.vCorner[v] >= 0 ? ft.links.vCorner[v] : i;
         }
         else if (i >= CB)   // surface bundle B: a curved feature: an edge's nearest point (off its arc: the arc's end), a surface where it holds c
         {
            RubberContact::CurveFoot cf;
            if (!RubberContact::CurveFootOf(ft.curves[i - CB], c, cf, true, arc, true))   // (brief_cuts 5: the foot's nearest values only, all this read uses)
               return;
            if (const double rr = ft.Round(i); rr > 0.0)   // P2c: a rounded curve (a circle edge: f > 0): the surface rr out, its distance f - rr (negative inside)
            {
               if (cf.f - rr >= best)
                  return;
               best = cf.f - rr;
               n = cf.n;
               q = cf.q + cf.n * rr;
               id = i;
               return;
            }
            const double d = std::abs(cf.f);
            if (d >= best)
               return;
            best = d;
            q = cf.q;
            n = cf.f < 0.0 ? cf.n * -1.0 : cf.n;
            id = i;
         }
         else if (i >= GB)   // piece 5a: a groove where it holds c: its surface point (c inside the cylinder: Rg - rho away, n toward the axis)
         {
            const GrooveFeat &g = ft.grooves[i - GB];
            double s, rho;
            V3 m;
            if (!g.Foot(c, s, rho, m) || !g.HoldsAt(s, m))
               return;
            const double d = std::abs(g.Rg - rho);
            if (d >= best)
               return;
            best = d;
            q = g.a0 + g.u * s + m * g.Rg;
            n = m * -1.0;
            id = i;
         }
      }
   }
   // StepListDesign 8 (s8b): the one per-piece measure, piece i at c. NearestOne's answer as FeatureNearest's loop takes it (true: dist, q, n, id; NearestOne's outputs never
   // depend on its best but through its strict '<' gate, so a pick in list order with '<' over these is that loop's bit for bit) and lb, a lower bound of the distance to the
   // piece's surface (its rounding out, the form NearestOne gives): the answer's dist where it answers; else a region's plane distance, a shared line's or rounded edge's segment
   // distance, a corner's point distance (in NearestOne an edge's end answers for it), a groove's axis distance less its radius (any span), each less its rounding; a dead piece
   // INFINITY (no read takes it); a curve with no foot 0 (measured whenever needed)
   inline bool PieceAt(const Object &o, const int i, const V3 &c, double &dist, V3 &q, V3 &n, int &id, double &lb)
   {
      dist = INFINITY;
      id = -1;
      NearestOne(o, i, c, dist, q, n, id);
      lb = dist;
      const Features &ft = o.feat;
      const bool groove = i >= ft.GrooveBase() && i < ft.CurveBase();
      if (id >= 0 && !groove)
         return true;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
      double s, rho;
      V3 m;
      if (groove)   // (signed, Rg - rho: never more than its answer |Rg - rho| nor its entry's gap plus R)
         lb = ft.grooves[i - ft.GrooveBase()].Foot(c, s, rho, m) ? ft.grooves[i - ft.GrooveBase()].Rg - rho : 0.0;
      else if (ft.Dead(i))
         lb = INFINITY;
      else if (i < NR)
         lb = std::abs(ft.regions[i].n.Dot(c) - ft.regions[i].d) - ft.Round(i);
      else if (i < NR + NE)
         lb = (c - RubberContact::SegNearest(o.vtx[ft.edges[i - NR].v0], o.vtx[ft.edges[i - NR].v1], c)).Length() - ft.Round(i);
      else if (i < ft.GrooveBase())
         lb = (c - o.vtx[ft.corners[i - NR - NE]]).Length() - ft.Round(i);
      else if (i >= ft.CurveBase())
         lb = 0.0;
      return id >= 0;
   }
   // FeatureNearest's candidates within rho of c (the one rule: FeatureNearest, FeaturePieces): the list where it is complete for rho at c (ListReach's rule; FeatureProbe's rho =
   // its Room(c): complete by construction), else the object's tree queried at (c, rho) in id order; fellBack: a list was given but not complete for rho
   inline const std::vector<int> &FeatureCandidates(const Object &o, const V3 &c, const double rho, const std::vector<int> *const list, const V3 &c0, const double r, bool &fellBack)
   {
      fellBack = false;
      if (list != nullptr && RubberContact::ListReach { c0, r }.Complete(c, rho))
         return *list;
      fellBack = list != nullptr;
      thread_local std::vector<int> found;
      found.clear();
      RubberContact::QueryTree(o.feat.nodes, o.feat.order, [&o](const int i, V3 &lo, V3 &hi) { FeatureBox(o, i, lo, hi); }, c, rho * rho, found);
      std::sort(found.begin(), found.end());   // (id order, as the list's: the regions first, R9)
      return found;
   }
   // listOnly (room2's (a)): the list's features alone, however far (rho may be INFINITY; no list: none)
   inline bool FeatureNearest(const Object &o, const V3 &c, const double rho, const std::vector<int> *const list, const V3 &c0, const double r, double &dist, V3 &q, V3 &n, int &id,
                              bool &fellBack, const bool listOnly = false)
   {
      double best = rho;
      id = -1;
      fellBack = false;
      if (listOnly && list == nullptr)
      {
         dist = best;
         return false;
      }
      const std::vector<int> &cand = listOnly ? *list : FeatureCandidates(o, c, rho, list, c0, r, fellBack);
      for (const int i : cand)   // (a corner is an edge's end: no branch reads it)
         NearestOne(o, i, c, best, q, n, id);
      dist = best;
      return id >= 0;
   }
   // the roles of one item's set (StepListDesign 9b-9c): every feature of the search's own list for the cycle (list: a fixed mesh's finder list, a part's cycle list: the search
   // already holds every feature within R + reach), each as the node kind it makes in FeatureRead (held, cleared first: id * 4 + role, in the read's node order: the list's id
   // order, then the humps); each crease edge whose two regions are listed, as a hump too. No count limit, no second reach test. Dead edges and corners are left out (the full
   // read skips them). A groove or curved feature (every hole rim and wall, rim loop, author cylinder and cone) in the list's id order (after the corners, before the humps: the
   // full read's node order); its role bits are a corner's and never read (FeatureReadHeld and the loops below take it by id range, i >= GrooveBase, before any role). Built
   // once per item per cycle, the first time it presses (GroupStep::CompactBegin). False (held cleared): no list
   // links (contact identity 2b-1 matching by adjacency, brief_cidp2b1m; optional): the set's links, each edge with each of its listed regions and its listed groove
   // (P2b: the edge-groove link), and each corner with each of its listed edges, as read piece ids (kFeatPiece + id, smaller first, sorted;
   // ContactList::HeldLinks); cleared first, none where false
   inline bool HeldSetReach(const Object &o, const std::vector<int> *const list, std::vector<int> &held, std::vector<std::pair<int, int>> *const links = nullptr)
   {
      held.clear();
      if (links != nullptr)
         links->clear();
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size(), GB = ft.GrooveBase(), CB = ft.CurveBase();
      if (list == nullptr)
         return false;
      thread_local std::vector<char> mark;   // (by region, edge and groove id: held; corners never marked; cleared after)
      if (mark.size() < (size_t)CB)
         mark.resize((size_t)CB, 0);
      thread_local std::vector<int> lineHeld;   // (build 3: a hinge's held shared lines, appended after the crease humps)
      lineHeld.clear();
      for (const int i : *list)
      {
         if (i >= GB)   // (a groove or curved feature: read by FeatCurvedAt, its own tests)
         {
            held.push_back(i * 4 + kHeldCorner);
            if (i < CB)
               mark[(size_t)i] = 1;
            continue;
         }
         if (i >= NR && ft.Dead(i))
            continue;
         const int role = i < NR ? kHeldRegion : i < NR + NE ? kHeldEdge : kHeldCorner;
         if (role == kHeldEdge && ft.IsLine(i - NR))   // (build 3: a hinge's shared line: its hump role, after the humps as the full read's)
         {
            lineHeld.push_back(i * 4 + kHeldHump);
            continue;
         }
         held.push_back(i * 4 + role);
         if (role != kHeldCorner)
            mark[(size_t)i] = 1;
      }
      const int nOwn = (int)held.size();
      for (int x = 0; x < nOwn; x++)   // the humps: a held crease edge between two held regions
         if ((held[(size_t)x] & 3) == kHeldEdge)
         {
            const EdgeFeat &ef = ft.edges[(size_t)((held[(size_t)x] >> 2) - NR)];
            if (ef.rb >= 0 && mark[(size_t)ef.ra] != 0 && mark[(size_t)ef.rb] != 0)
               held.push_back((held[(size_t)x] & ~3) | kHeldHump);
         }
      held.insert(held.end(), lineHeld.begin(), lineHeld.end());
      if (ft.freeEdges > 0)   // build 1: a free line's held corner whose two edges are held, as a hump too (FeatureRead's corner hump)
         for (int x = 0; x < nOwn; x++)
            if ((held[(size_t)x] & 3) == kHeldCorner && (held[(size_t)x] >> 2) < GB)
            {
               int e0, e1;
               if (CornerFreeEdges(ft, (held[(size_t)x] >> 2) - NR - NE, e0, e1) && mark[(size_t)(NR + e0)] != 0 && mark[(size_t)(NR + e1)] != 0)
                  held.push_back((held[(size_t)x] & ~3) | kHeldHump);
            }
      if (links != nullptr)   // (the held set's links: an edge's held regions, a corner's held edges; a hump is its edge's)
      {
         for (int x = 0; x < nOwn; x++)
         {
            const int i = held[(size_t)x] >> 2, role = held[(size_t)x] & 3;
            if (role == kHeldEdge)
            {
               const EdgeFeat &ef = ft.edges[(size_t)(i - NR)];
               if (ef.ra >= 0 && mark[(size_t)ef.ra] != 0)   // (build 1: a free line's edge has no region)
                  links->push_back({ kFeatPiece + ef.ra, kFeatPiece + i });
               if (ef.rb >= 0 && mark[(size_t)ef.rb] != 0)
                  links->push_back({ kFeatPiece + ef.rb, kFeatPiece + i });
               if (const int g = ft.links.gEdge[(size_t)(i - NR)]; g >= 0 && mark[(size_t)(GB + g)] != 0)   // (P2b: a groove's rim or end edge to its held groove)
                  links->push_back({ kFeatPiece + i, kFeatPiece + GB + g });
            }
            else if (role == kHeldCorner && i < GB)
            {
               const int k = i - NR - NE;
               for (int y = ft.links.cOff[(size_t)k]; y < ft.links.cOff[(size_t)k + 1]; y++)
                  if (mark[(size_t)ft.links.cEdge[(size_t)y]] != 0)
                     links->push_back({ kFeatPiece + ft.links.cEdge[(size_t)y], kFeatPiece + i });
            }
         }
         if (g_rimCells)   // rim_cells: a held circle or cone's cells (FeatCurvedAt's RimCellsAt), each with its two neighbour cells and with each held region whose outline it decides (Region::over)
            for (int x = 0; x < nOwn; x++)
            {
               const int i = held[(size_t)x] >> 2;
               if (i < CB || ft.curves[(size_t)(i - CB)].kind == 4)
                  continue;
               const RubberContact::CurveShape *const cp = &ft.curves[(size_t)(i - CB)];
               for (int k = 0; k < kRimCells; k++)
               {
                  const int a = RingPieceId(ft, i, k), b = RingPieceId(ft, i, (k + 1) % kRimCells);
                  links->push_back({ std::min(a, b), std::max(a, b) });
               }
               for (int y = 0; y < nOwn; y++)
                  if ((held[(size_t)y] & 3) == kHeldRegion)
                  {
                     const int r = held[(size_t)y] >> 2;
                     const std::vector<const RubberContact::CurveShape *> &ov = ft.regions[(size_t)r].over;
                     if (std::find(ov.begin(), ov.end(), cp) != ov.end())
                        for (int k = 0; k < kRimCells; k++)
                           links->push_back({ kFeatPiece + r, RingPieceId(ft, i, k) });
                  }
            }
         std::sort(links->begin(), links->end());
         links->erase(std::unique(links->begin(), links->end()), links->end());
      }
      for (const int h : held)
         if (((h & 3) != kHeldCorner && (h >> 2) < NR + NE) || ((h >> 2) >= GB && (h >> 2) < CB))   // (build 1: a corner hump is no region or edge; P2b: a held groove)
            mark[(size_t)(h >> 2)] = 0;
      if (o.softCut)   // (soft cut, soft_sink: the cycle's reserve from the held set: SoftSinkReserve; P2b: the head holds every set, no read in full here)
      {
         int nR = 0, nE = 0;
         for (const int h : held)
         {
            nR += (h & 3) == kHeldRegion ? 1 : 0;
            nE += (h & 3) == kHeldEdge || (h & 3) == kHeldHump ? 1 : 0;
         }
         SoftSinkReserve(o, nR, nE, (int)held.size());
      }
      return true;
   }
   inline int FeatOfMeshEdge(const Object &o, const int f, const int e)   // a mesh edge (face f, edge e): its edge feature if on an outline, else f's region
   {
      const auto it = o.feat.links.edgeOf.find(EKey(o.tri[f][e], o.tri[f][(e + 1) % 3]));
      return it != o.feat.links.edgeOf.end() ? it->second : o.feat.regionOf[f];
   }
   // the feature that holds a point q of face f (ClosestOnTriangle's kind: 0 its inside, 1 an edge, 2 a vertex; q its own bits): a face's inside or an edge or vertex inside a region
   // -> the region; an outline edge -> its edge feature; a corner vertex -> the corner; another outline vertex -> the edge feature it lies inside (needs BuildFeatLinks)
   inline int FeatOfPoint(const Object &o, const int f, const int kind, const V3 &q)
   {
      const Features &ft = o.feat;
      const FeatLinks &L = ft.links;
      const int reg = ft.regionOf[f];
      if (kind == 0)
         return reg;
      const SurfaceTri &t = o.faces[f];
      if (kind == 2)
      {
         const auto same = [&q](const V3 &p) { return q.x == p.x && q.y == p.y && q.z == p.z; };
         const int v = same(t.a) ? o.tri[f][0] : same(t.b) ? o.tri[f][1] : o.tri[f][2];
         return L.vCorner[v] >= 0 ? L.vCorner[v] : L.vEdge[v] >= 0 ? L.vEdge[v] : reg;
      }
      const V3 *vv[3] = { &t.a, &t.b, &t.c };
      int e = 0;
      double de = 1e30;
      for (int k = 0; k < 3; k++)
         if (const double d = SegDist(q, *vv[k], *vv[(k + 1) % 3]); d < de)
         {
            de = d;
            e = k;
         }
      return FeatOfMeshEdge(o, f, e);
   }
   // outward_only (StepListDesign 4, piece S1): an author mesh's mark, one pass at load from data the build has (its counts, LinkFaces' pairing and fold sides). Outward-only
   // only when ALL hold: no cut hole (its rings, its cylinder), cut rim or loop, groove or declared piece on it (an author's post or peg fitted as a cylinder or cone is judged by
   // its faces' folds like any mesh: a convex post passes, a curve on its inner side shows as folds of both signs); no degenerate face (its fold is unknown); no edge on 3+ faces,
   // no T-junction face; one connected piece that can be wound one way: a face's winding is how it was drawn, not the shape (a wall's top is wound against its sides,
   // parts/surface.cpp), so the faces are first turned to agree with their neighbours, from face 0 across each shared edge (two faces agree when they run the edge opposite
   // ways); a face asked to be turned both ways: not orientable; every non-flat fold the same sign, either sign, each fold's sign taken with its own face's turned normal
   // (LinkFaces' fold: the neighbour's far vertex above or below the face's own plane; a closed surface wound inward reads all one way too; fold 2, unknown, fails); closed: every
   // edge on 2 faces, except an open edge of a wall (every wall is taken with its bottom, user 2026-12-16) or one with both ends on the playfield plane z = 0 (PhysicsEngine's hit
   // plane) within the float storage band sqrt(3) 2^-24 M, M the vertex's largest coordinate (FlatHeight's dv): the ball cannot get under the playfield (user 2026-12-16).
   // Known limit: a mesh passing through itself is not seen (StepListDesign 5)
   inline bool OnPlayfield(const V3 &p) { return std::abs(p.z) <= std::sqrt(3.0) * std::ldexp(MaxAbs(p), -24); }   // (outward_only: on the plane z = 0 within the storage band)
   inline void MarkOutwardMesh(Object &o, const bool wall, const bool declared)
   {
      const auto no = [&o](const char *why) {
         o.outward = 0;
         o.outwardWhy = why;
      };
      if (!o.mesh)
         return no("a tube");
      if (!o.holes.empty() || !o.rings.empty() || !o.cyl.empty())
         return no("a cut hole");
      if (!o.feat.grooves.empty())
         return no("a groove");
      if (!o.feat.rims.empty() || !o.feat.loops.empty())
         return no("a cut rim");
      if (declared)
         return no("a declared piece (a cup)");
      const int F = (int)o.tri.size();
      if (F == 0)
         return no("no faces");
      if (o.degenerate > 0)
         return no("a degenerate face (fold unknown)");
      if (o.multiEdges > 0)
         return no("an edge on 3+ faces");
      if (o.tjFaces > 0)
         return no("a T-junction face");
      std::vector<std::array<int, 3>> nb;
      std::vector<std::array<int8_t, 3>> fold;
      if (RubberContact::LinkFaces(o.faces, o.tri, nb, fold) > 0)
         return no("an edge on 3+ faces");
      std::vector<int8_t> turn((size_t)F, 0);   // per face: +1 as drawn, -1 turned (to agree with its neighbours), 0 not reached from face 0
      std::vector<int> q(1, 0);
      turn[0] = 1;
      for (size_t h = 0; h < q.size(); h++)
      {
         const int f = q[h];
         for (int e = 0; e < 3; e++)
         {
            const int a = o.tri[f][e], b = o.tri[f][(e + 1) % 3], g = nb[f][e];
            if (g < 0)
               continue;
            bool same = false;   // (g as drawn runs the edge a -> b as f does: wound against f)
            for (int k = 0; k < 3; k++)
               same |= o.tri[g][k] == a && o.tri[g][(k + 1) % 3] == b;
            const int8_t want = (int8_t)(same ? -turn[f] : turn[f]);
            if (turn[g] == 0)
            {
               turn[g] = want;
               q.push_back(g);
            }
            else if (turn[g] != want)
               return no("not orientable");
         }
      }
      if ((int)q.size() != F)
         return no("not one connected piece");
      int sign = 0;
      for (int f = 0; f < F; f++)
         for (int e = 0; e < 3; e++)
         {
            if (nb[f][e] < 0)
            {
               if (!wall && !(OnPlayfield(o.vtx[o.tri[f][e]]) && OnPlayfield(o.vtx[o.tri[f][(e + 1) % 3]])))
                  return no("an open edge off the playfield");
               continue;
            }
            if (fold[f][e] == 2)
               return no("a fold of unknown side");
            const int s = fold[f][e] * turn[f];
            if (s != 0 && sign != 0 && s != sign)
               return no("folds of both signs (an inside corner)");
            if (s != 0)
               sign = s;
         }
      o.outward = 1;
      o.outwardWhy.clear();
   }
   // outward_only: the load's log line of a surface's mark (and, under VPX_FINDER_CHECK=1, the one-time sampling check's samples and misses, StepListDesign 5:
   // contactsurfacehost.cpp). floorZ: the surface's frame has the playfield at z = 0 (a ball centre below R there is not a place a ball can be)
   std::string OutwardReport(const Object &o, const std::string &name, const std::string &kind, bool floorZ);
   // surface bundle E (piece 6, slide_features): a translating mesh's own object (SlideMesh), built once at load as a static mesh's (BuildMesh, BuildFeatures, BuildFeatLinks), not in
   // the world's list; read by its own feature tree
   inline void BuildOwnObject(Object &o, const std::string &name, const std::vector<SurfaceTri> &tris, const std::vector<std::array<int, 3>> &vid)
   {
      o = Object();
      o.name = name;
      o.kind = "translating mesh";
      BuildMesh(o, tris, vid, std::vector<Hole>());
      MarkGrooveFaces(o);
      BuildFeatures(o);
      BuildFeatLinks(o);
      MarkOutwardMesh(o, false, false);   // (outward_only: a stand-up's or drop target's mesh, in its rest frame)
   }
   // surface bundle E: the static feature read's adapter (contactsurfacehost.cpp FeatureProbe: one copy) for a translating mesh's object at its rest-frame
   // centre, the object's own tree (no ball list)
   RubberContact::TubeProbe FeatureProbeShared(const Object &o, const RubberContact::BallSI &bs, const V3 &c, double rho, std::vector<RubberContact::TubeProbe> *out, bool startPressed,   // (startPressed: FeatureProbe's, StaticSurfaceDesign 11.3 rule c)
                                               const std::vector<int> *list = nullptr, const V3 &c0 = V3(), double r = 0.0);   // (step 2b: the ball's per-cycle list, complete within r of c0; nullptr: the tree)
   // the one held path's round read (HeldReadDesign 2, P1a; contactsurfacehost.cpp): a feature-read mesh's held pieces at c in its frame, FeatureReadHeld then the one tail
   RubberContact::TubeProbe HeldMeshRead(const Object &o, const double R, const V3 &c, double rho, const std::vector<int> &held, std::vector<RubberContact::TubeProbe> &out);
   // step 2b: a translating mesh's contact reads with no per-ball list (a probe outside a group attempt), by the object's tree: [0] stand-up, [1] drop target (logged with the finder totals)
   inline std::atomic<long long> g_slideNoList[2] { { 0 }, { 0 } };
   // P1c step 3 (brief_p1c3; HeldReadDesign 4, 5): the push-out's rows of a table object, geometry only (a free place: every distance >= R): every feature within bs.R of c
   // (the push-out's R + reach; FeatureCandidates) its own nearest point q and distance by NearestOne (point = q, dist, normal (c - q) / dist as NearestOne gives it, delta = bs.R -
   // dist, grad 1); an edge that closes on itself (RubberContact::CurveClosedEdge) one per arc of kClosedArcs (CurveArcOf). No contact-law value; contactsurfacehost.cpp
   void FeaturePieces(const Object &o, const RubberContact::BallSI &bs, const V3 &c, const std::vector<int> *list, const V3 &c0, double r, std::vector<RubberContact::TubeProbe> &out);
   // build 3: the step-start entries' one code (contactsurfacehost.cpp FeatureStepPieces) for a part's table (a hinge side's, in its body frame) over ids (no region reach test)
   void FeatureStepPiecesShared(const Object &o, double R, const V3 &c, int seg, const RubberContact::RidgeStart &rs, const std::vector<int> *ids, std::vector<RubberContact::StepPiece> &out);
   inline char FeatKind(const Object &o, const int id) { return id < 0 ? '-' : id < (int)o.feat.regions.size() ? 'R' : id < (int)(o.feat.regions.size() + o.feat.edges.size()) ? 'E' : id < o.feat.GrooveBase() ? 'C' : id < o.feat.CurveBase() ? 'G' : 'K'; }

   // ---- the load's build: one call with every static object (the adapter), the report lines for the log ----
   struct Input
   {
      std::string name, kind;
      const std::vector<SurfaceTri> *tris = nullptr;
      const std::vector<std::array<int, 3>> *vid = nullptr;
      const std::vector<V3> *pts = nullptr;
      double tubeR = 0.0;
      bool band = false;
      std::vector<Hole> holes;   // the round holes cut in this mesh (meshholes.h DrawnHole::round)
      std::vector<GrooveFeat> grooves;   // piece 5a: the groove cuts in this mesh (meshholes.h DrawnHole::groove; name, a0, u, Rg, len, top)
      std::vector<RimIn> rims;           // surface bundle B (static_curves): the one-outline cuts' round parts in this mesh (meshholes.h DrawnHole::curves)
      std::vector<LoopIn> loops;         // brief_ring2 L1: the one-outline cuts' rim loops in this mesh (meshholes.h DrawnHole::loop)
      RubberContact::DeclPieces decl;    // P2c: a part's declared pieces on this mesh (the Sys7 cup: ContactSurfaceHost::m_decl): curves with their rounding, corners with no face
   };
   inline std::vector<std::string> BuildAll(const std::vector<Input> &in)
   {
      World &w = TheWorld();
      std::vector<std::string> rep;
      char buf[1024];
      const auto t0 = std::chrono::steady_clock::now();
      for (const Input &x : in)
      {
         const auto a = std::chrono::steady_clock::now();
         Object o;
         o.name = x.name;
         o.kind = x.kind;
         if (x.tris != nullptr)
         {
            BuildMesh(o, *x.tris, *x.vid, x.holes);
            const auto fa = std::chrono::steady_clock::now();
            o.feat.grooves = x.grooves;   // piece 5a: the grooves, their floor faces marked before the regions
            MarkGrooveFaces(o);
            if (!x.rims.empty() || !x.loops.empty())   // surface bundle B: the rims' features, the faces their exact surfaces replace marked before the regions
            {
               o.feat.rims = x.rims;
               o.feat.loops = x.loops;   // (brief_ring2 L1)
               MarkCurveFaces(o);
            }
            // P2c: a part's declared curves, by the cut rims' entry (PutCurve, no rim), after MarkCurveFaces (it clears the curves) and before the author shapes; its declared
            // corners as vertices in no face, made corners by BuildFeatures; each curve's rounding into Features::round after BuildFeatures (the ids are known then)
            std::vector<int> declCurve, declV;
            for (const RubberContact::CurveShape &s : x.decl.curves)
               declCurve.push_back(PutCurve(o.feat, s, -1));
            for (const V3 &p : x.decl.corners)
            {
               declV.push_back((int)o.vtx.size());
               o.vtx.push_back(p);
            }
            if (g_meshCurves)   // author shapes P1a: on the faces the groove and rims left, before the regions; P1b: the read ones take their faces' place
            {
               const auto sa = std::chrono::steady_clock::now();
               FindMeshShapes(o);
               // P1b: the shapes this build reads take their faces' place
                  MarkMeshShapes(o);
               o.shapeMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - sa).count();
               w.shapeMs += o.shapeMs;
            }
            BuildFeatures(o, &declV);
            for (size_t k = 0; k < declCurve.size() && k < x.decl.round.size(); k++)   // P2c: the declared roundings (every other feature 0: its reads unchanged bit for bit)
               if (const double r = x.decl.round[k]; r > 0.0)
               {
                  Features &ft = o.feat;
                  if (ft.round.empty())
                     ft.round.assign((size_t)ft.Count(), 0.0);
                  ft.round[(size_t)(ft.CurveBase() + declCurve[k])] = r;
                  ft.roundMax = std::max(ft.roundMax, r);
               }
            o.feat.buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fa).count();
            w.featMs += o.feat.buildMs;
         }
         else if (x.pts != nullptr && !x.band)
         {
            BuildTube(o, *x.pts, x.tubeR);
            const auto fa = std::chrono::steady_clock::now();
            BuildRubberFeatures(o, *x.pts, x.tubeR);   // build 1: its shape table (its read in play, build 2)
            o.feat.buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fa).count();
            w.rubberMs += o.feat.buildMs;
         }
         else
            continue;   // a cord band: its own model (P6Design 1), not a held surface
         // outward_only (StepListDesign 4): the author meshes by the one test; every other kind (a rubber's tube, the glass, the table edge, a jet's base, a static target)
         // keeps its list (safe)
         if (x.tris != nullptr && (x.kind == "wall" || x.kind == "primitive" || x.kind == "ramp" || x.kind == "playfield" || x.kind == "kicker"))
            MarkOutwardMesh(o, x.kind == "wall", !x.decl.curves.empty() || !x.decl.corners.empty());
         else
            MarkOutward(o, false, x.tris != nullptr ? "a kind not covered (keeps its list)" : "a rubber (keeps its list)");
         o.buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
         w.objs.push_back(std::move(o));
      }
      for (Profile &p : w.profiles)
         AnalyseProfile(p);
      w.buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      g_built = true;
      if (g_on >= 2)
      {
         const auto c0 = std::chrono::steady_clock::now();
         for (Object &o : w.objs)
            Check(o);
         w.checkMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
         const auto c1 = std::chrono::steady_clock::now();
         for (Object &o : w.objs)
            CheckFeatures(o);
         w.featCheckMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c1).count();
      }
      long faces = 0, flats = 0, multi = 0, cyl = 0, rings = 0, replaced = 0, left = 0, pieces = 0, tj = 0, tubes = 0, tori = 0, samples = 0, concave = 0;
      double worstFlat = 0.0, worstFlatBand = 0.0, worstCylRel = 0.0, worstRingRel = 0.0, worstDev = 0.0;
      long fRegions = 0, fEdges = 0, fTwo = 0, fOpen = 0, fPair3 = 0, fCorners = 0, fMerges = 0, fUnclosed = 0, fSamples = 0, fMism = 0, fMiss = 0;   // the features' totals
      int fMaxOut = 0;
      double fOutSum = 0.0, fWorst = 0.0, fWorstBand = 0.0;
      size_t fBytes = 0;
      long fCurves = 0, fEndsOff = 0;   // (brief_noang item 1) the curved features, and those whose stored arc ends differ from cos / sin of a0, a0 + da by > 1e-15 (must be 0)
      std::map<std::string, long> fMismBy;
      for (const Object &o : w.objs)
      {
         if (o.mesh)
         {
            std::string hs;   // the exact shapes, each with its source (the hole) and the faces left within 0.5 mm of it
            for (size_t i = 0; i < o.rings.size(); i++)
            {
               const Ring &r = o.rings[i];
               std::snprintf(buf, sizeof(buf), "%sring (hole %s) r %.3f mm (corners %.3f) %d sides, centre (%.3f, %.3f, %.3f) mm, on %d flat(s)' outline (flat %d), convex side (out %+.2f, n %+.2f) crease %.0f deg, faces left within 0.5 mm %d",
                             hs.empty() ? "" : "; ", o.holes[r.hole].name.c_str(), r.a * 1e3, r.rc * 1e3, r.sides, r.c.x * 1e3, r.c.y * 1e3, r.c.z * 1e3, r.flats, r.flat, r.sideR, r.sideN, r.creaseDeg, o.left[i][0]);
               hs += buf;
               left += o.left[i][0];
            }
            for (size_t i = 0; i < o.cyl.size(); i++)
            {
               const Cylinder &c = o.cyl[i];
               std::snprintf(buf, sizeof(buf), "%scylinder (hole %s wall) r %.3f mm (corners %.3f), z %.3f to %.3f mm, faces left within 0.5 mm %d", hs.empty() ? "" : "; ", o.holes[c.hole].name.c_str(), c.a * 1e3, c.rc * 1e3,
                             (c.c.z + c.t0) * 1e3, (c.c.z + c.t1) * 1e3, o.left[o.rings.size() + i][0]);
               hs += buf;
               left += o.left[o.rings.size() + i][0];
            }
            std::snprintf(buf, sizeof(buf), "Core surfaces: %s (%s): faces %d (degenerate %d; replaced by exact shapes %d) -> flat surfaces %d (multi-face %d), holes %d: rings %d, cylinders %d, outline edges read as a ring %d; pieces %d (real mesh: a crease under 10 deg), "
                          "creases %d (under 10 deg %d), open edges %d, edges on 3+ faces %d, T-junction faces %d, flat dev/band max %.2g, build %.2f ms",
                          o.name.c_str(), o.kind.c_str(), o.facesIn, o.degenerate, o.replaced, o.flatSurfaces, o.flatMulti, (int)o.holes.size(), (int)o.rings.size(), (int)o.cyl.size(), o.holeEdges, o.pieces, o.creases, o.creasesUnder10,
                          o.openEdges, o.multiEdges, o.tjFaces, o.maxDevBand, o.buildMs);
            rep.push_back(std::string(buf) + (hs.empty() ? "" : " | ") + hs);   // whole (buf holds the head only)
            if (g_on >= 2)
            {
               std::snprintf(buf, sizeof(buf), "Core surfaces check: %s: %ld samples; flat %ld, largest |held - today| %.3g m (%.3g of the float band); ring %ld, largest %.3g m (%.3g of corner-to-side + fit band); exact shape %ld, largest %.3g m (%.3g of corner-to-side + fit band)",
                             o.name.c_str(), o.samples, o.nFlat, o.maxFlat, o.maxFlatOverBand, o.nRing, o.maxRing, o.maxRingRel, o.nCyl, o.maxCyl, o.maxCylRel);
               rep.push_back(buf);
               for (const std::string *n : { &o.noteFlat, &o.noteShape, &o.noteRing })
                  if (!n->empty())
                     rep.push_back("Core surfaces check: " + o.name + ": " + *n);
            }
            {
               const Features &ft = o.feat;   // static features piece 1 (one line per object, may be cut at 1,023 chars)
               std::snprintf(buf, sizeof(buf), "Core features: %s (%s): regions %d (flats %d, of faces a hole wall replaces %d; faces without region %d), edge features %d (two-region %d, open %d, from 3+ face pairings %d), "
                             "corners %d, collinear merges %d, outline edges per region largest %d mean %.2f, unclosed loops %d, 3+ face edges inside a region %d, partners without area %d, feature bytes %zu, tree nodes %d, build %.2f ms",
                             o.name.c_str(), o.kind.c_str(), (int)ft.regions.size(), ft.fromFlats, (int)ft.regions.size() - ft.fromFlats, ft.noRegion, (int)ft.edges.size(), ft.twoRegion, ft.open, ft.pair3, (int)ft.corners.size(),
                             ft.merges, ft.maxOutline, ft.meanOutline, ft.unclosed, ft.inner3, ft.degPartner, ft.bytes, (int)ft.nodes.size(), ft.buildMs);
               rep.push_back(buf);
               for (int gi = 0; gi < (int)ft.grooves.size(); gi++)   // piece 5a
               {
                  const GrooveFeat &g = ft.grooves[gi];
                  std::snprintf(buf, sizeof(buf), "Core features: %s: groove %s feature G%d: cylinder R %.4f mm, axis (%.4f, %.4f, %.4f) mm dir (%.6f, %.6f, %.6f), length %.3f mm, top z %.4f mm; floor faces replaced %d",
                                o.name.c_str(), g.name.c_str(), ft.GrooveBase() + gi, g.Rg * 1e3, g.a0.x * 1e3, g.a0.y * 1e3, g.a0.z * 1e3, g.u.x, g.u.y, g.u.z, g.len * 1e3, g.top * 1e3, g.faces);
                  rep.push_back(buf);
               }
               for (int ri = 0; ri < (int)ft.rims.size(); ri++)   // surface bundle B: each rim's shape and its features (the polygon parts taken are counted at BuildFeatLinks)
               {
                  const RimIn &m = ft.rims[ri];
                  int nf = 0;
                  for (const int r : ft.curveRim)
                     nf += r == ri;
                  std::snprintf(buf, sizeof(buf), "Core features: %s: cut %s rim %d: circle arc centre (%.4f, %.4f, %.4f) mm, r %.4f mm (polygon %.4f), arc %.2f + %.2f deg, walls %d to z %.4f mm: features %d (ids from %d), wall faces replaced %d",
                                o.name.c_str(), m.hole.c_str(), ri, m.c.x * 1e3, m.c.y * 1e3, m.c.z * 1e3, m.r * 1e3, m.rPoly * 1e3, m.a0 * 180.0 / M_PI, m.da * 180.0 / M_PI, m.walls ? 1 : 0, m.bottom * 1e3, nf,
                                ft.CurveBase(), m.faces);
                  rep.push_back(buf);
               }
               if (g_on >= 2)
               {
                  std::string ms;
                  for (const auto &[k, n] : ft.mism)
                     ms += (ms.empty() ? "" : ", ") + k + " " + std::to_string(n);
                  std::snprintf(buf, sizeof(buf), "Core features check: %s: %ld samples; (a) largest |features - today| %.3g m (%.3g of the float band); (b) kind mismatches %ld [%s]; (c) index misses %ld, index vs box scan differences %ld",
                                o.name.c_str(), ft.samples, ft.worst, ft.worstBand, ft.kindMism, ms.c_str(), ft.idxMiss, ft.idxDiff);
                  rep.push_back(buf);
                  if (!ft.noteWorst.empty())
                     rep.push_back("Core features check: " + o.name + ": (a) " + ft.noteWorst);
                  for (const auto &[k, n] : ft.mismNote)
                     rep.push_back("Core features check: " + o.name + ": (b) first " + k + " at " + n);
               }
               fRegions += (long)ft.regions.size();
               fEdges += (long)ft.edges.size();
               fTwo += ft.twoRegion;
               fOpen += ft.open;
               fPair3 += ft.pair3;
               fCorners += (long)ft.corners.size();
               fMerges += ft.merges;
               fMaxOut = std::max(fMaxOut, ft.maxOutline);
               fOutSum += ft.meanOutline * (double)ft.regions.size();
               fBytes += ft.bytes;
               fCurves += (long)ft.curves.size();
               for (const RubberContact::CurveShape &cs : ft.curves)
                  fEndsOff += RubberContact::CurveEndsOff(cs) ? 1 : 0;
               fUnclosed += ft.unclosed + ft.noRegion;
               fSamples += ft.samples;
               fMism += ft.kindMism;
               fMiss += ft.idxMiss + ft.idxDiff;
               fWorst = std::max(fWorst, ft.worst);
               fWorstBand = std::max(fWorstBand, ft.worstBand);
               for (const auto &[k, n] : ft.mism)
                  fMismBy[k] += n;
            }
            faces += o.facesIn;
            flats += o.flatSurfaces;
            multi += o.flatMulti;
            cyl += (long)o.cyl.size();
            rings += (long)o.rings.size();
            replaced += o.replaced;
            pieces += o.pieces;
            tj += o.tjFaces;
            samples += o.samples;
            worstFlat = std::max(worstFlat, o.maxFlat);
            worstFlatBand = std::max(worstFlatBand, o.maxFlatOverBand);
            worstCylRel = std::max(worstCylRel, o.maxCylRel);
            worstRingRel = std::max(worstRingRel, o.maxRingRel);
            worstDev = std::max(worstDev, o.maxDevBand);
         }
         else
         {
            const Tube &t = o.tube;
            std::snprintf(buf, sizeof(buf), "Core surfaces: %s (%s): tube of %d segments, radius %.3f mm: %s r %.3f mm (points %.3f), fit/band %.3g, build %.2f ms; shape table (build 1): edges %d, corners %d, tree nodes %d, %.3f ms",
                          o.name.c_str(), o.kind.c_str(), t.segs, t.r * 1e3, t.torus ? "exact torus" : "pieces (capsules; not one circle)", t.a * 1e3, t.rc * 1e3, t.residBand, o.buildMs,
                          (int)o.feat.edges.size(), (int)o.feat.corners.size(), (int)o.feat.nodes.size(), o.feat.buildMs);   // (a = rc: through the points)
            rep.push_back(buf);
            tubes++;
            tori += t.torus;
         }
      }
      for (const Profile &p : w.profiles)
      {
         std::string ts;
         for (const double d : p.turnDeg)
         {
            std::snprintf(buf, sizeof(buf), "%s%+.1f", ts.empty() ? "" : " ", d);
            ts += buf;
         }
         std::snprintf(buf, sizeof(buf), "Core surfaces: profile %s: %d vertices, ball side %s, turns toward the ball (deg, + concave) [%s], %s%s", p.kind.c_str(), (int)p.v.size(), p.side > 0 ? "left" : p.side < 0 ? "right" : "none",
                       ts.c_str(), p.concave > 0 ? "NON-CONVEX TURN FLAGGED" : "convex", p.degenerate > 0 ? (", " + std::to_string(p.degenerate) + " degenerate segments (zero length or one end's circle inside the other)").c_str() : "");
         rep.push_back(buf);
         concave += p.concave;
      }
      char chk[256] = "";
      if (g_on >= 2)
         std::snprintf(chk, sizeof(chk), ", check %.1f ms, %ld samples: flat largest %.3g m (%.3g of the band), hole cylinders %.3g and rings %.3g of corner-to-side + fit band", w.checkMs, samples, worstFlat, worstFlatBand, worstCylRel, worstRingRel);
      std::snprintf(buf, sizeof(buf), "Core surfaces (core_surfaces %d): %d objects: faces %ld -> flat surfaces %ld (multi-face %ld), exact shapes from declared sizes only: hole rings %ld, hole wall cylinders %ld (faces replaced %ld, faces left within 0.5 mm of them %ld), pieces %ld; tubes %ld (exact tori from centrelines %ld); "
                    "T-junction faces %ld; flat dev/band max %.3g; profiles %d (non-convex turns %ld); build %.1f ms (of it the rubbers' shape tables, build 1: %.3f ms)%s",
                    g_on, (int)w.objs.size(), faces, flats, multi, rings, cyl, replaced, left, pieces, tubes, tori, tj, worstDev, (int)w.profiles.size(), concave, w.buildMs, w.rubberMs, chk);
      rep.push_back(buf);
      {
         std::string tot;   // the features' totals line, whole
         std::snprintf(buf, sizeof(buf), "Core features (core_surfaces %d): regions %ld, edge features %ld (two-region %ld, open %ld, from 3+ face pairings %ld), corners %ld, collinear merges %ld, "
                       "outline edges per region largest %d mean %.2f, unclosed loops + faces without region %ld, feature bytes %zu, build %.1f ms (of the %.1f above)",
                       g_on, fRegions, fEdges, fTwo, fOpen, fPair3, fCorners, fMerges, fMaxOut, fRegions > 0 ? fOutSum / (double)fRegions : 0.0, fUnclosed, fBytes, w.featMs, w.buildMs);
         tot = buf;
         if (g_on >= 2)
         {
            std::snprintf(buf, sizeof(buf), "; check %.1f ms, %ld samples: (a) largest |features - today| %.3g m (%.3g of the band), (b) kind mismatches %ld", w.featCheckMs, fSamples, fWorst, fWorstBand, fMism);
            tot += buf;
            for (const auto &[k, n] : fMismBy)
               tot += (fMismBy.begin()->first == k ? " [" : ", ") + k + " " + std::to_string(n);
            if (!fMismBy.empty())
               tot += "]";
            tot += ", (c) index misses + differences " + std::to_string(fMiss);
         }
         tot += "; curve ends (brief_noang): " + std::to_string(fCurves) + " curved features, ends off cos / sin of a0, a0 + da by > 1e-15: " + std::to_string(fEndsOff);
         rep.push_back(tot);
      }
      if (g_meshCurves)   // author shapes P1a: totals always; one line per shape and per rejected group with VPX_MESH_SHAPE_LOG=1
      {
         const bool each = MeshShapeLog();

         static const char *const chk[5] = { "none", "type", "plane", "normal", "vertex" };
         long groups = 0, nCyl = 0, nCone = 0, fCyl = 0, fCone = 0, rej[5] = {}, fRej = 0, use[5] = {}, fUse0 = 0, rdCone = 0, fRdCone = 0;   // (P1c: the cones read apart)
         long arcCyl[2] = {}, arcCone[2] = {}, fArcCyl = 0, fArcCone = 0, kept[5][2] = {}, split = 0;   // (P1d: arcs read [0] / found [1]; per kept reason cylinders [0] / cones [1]; faces split)
         std::string nbNames;   // (P1e)
         static const char *const useName[6] = { "not marked", "read", "kept: cone to its apex", "kept: arc of one face (no span between its middle lines)", "kept: end not square", "kept: end neighbour" };
         for (const Object &o : w.objs)
         {
            groups += o.shapeGroups;
            for (const MeshShape &sh : o.meshShapes)
            {
               (sh.type == 1 ? nCyl : nCone)++;
               (sh.type == 1 ? fCyl : fCone) += (long)sh.faces.size();
               if (sh.use >= 0 && sh.use <= 4)
                  use[sh.use]++;
               fUse0 += sh.use == 0 ? (long)sh.faces.size() : 0;
               rdCone += sh.use == 0 && sh.type != 1 ? 1 : 0;
               fRdCone += sh.use == 0 && sh.type != 1 ? (long)sh.faces.size() : 0;
               if (sh.isArc)
               {
                  (sh.type == 1 ? arcCyl : arcCone)[1]++;
                  (sh.type == 1 ? arcCyl : arcCone)[0] += sh.use == 0 ? 1 : 0;
                  (sh.type == 1 ? fArcCyl : fArcCone) += sh.use == 0 ? (long)sh.faces.size() : 0;
               }
               if (sh.use >= 1 && sh.use <= 4)
                  kept[sh.use][sh.type == 1 ? 0 : 1]++;
               if (sh.use == 4)   // P1e: kept for an end whose neighbour is neither flat in the end plane, open, nor a read shape: its object, once per object
                  if (nbNames.find(" " + o.name + ",") == std::string::npos)
                     nbNames += " " + o.name + ",";
               split += sh.split;
               if (each)
               {
                  std::snprintf(buf, sizeof(buf), "Mesh shape: %s %s faces %d r %.4f mm half-angle %.3f deg length %.3f mm arc %.1f deg side %+.0f; worst plane %.3g um (%.3g band), normal %.4f deg (%.3g band), vertex %.3g um (%.3g band); ends' worst offset %.3g, %.3g end band (h %.4f mm); %s",
                                o.name.c_str(), sh.type == 1 ? "cylinder" : "cone", (int)sh.faces.size(), sh.r * 1e3, sh.alpha * 57.29577951308232, (sh.t1 - sh.t0) * 1e3, sh.arc * 57.29577951308232, sh.side,
                                sh.plane * 1e6, sh.worstPlane, sh.normal * 57.29577951308232, sh.worstNormal, sh.vertex * 1e6, sh.worstVertex, sh.endOff[0], sh.endOff[1], sh.hMin * 1e3,
                                useName[std::clamp(sh.use + 1, 0, 5)]);
                  rep.push_back(buf);
                  static const char *const whyName[11] = { "-", "end not square", "non-manifold edge", "neighbour face off the ring's plane", "neighbour neither flat nor a shape",
                                                           "neighbour shape not read", "mixed neighbours", "joined axes apart", "ring under 3 vertices", "-", "cone end with no ring" };
                  for (int end = 0; end < 2 && (sh.use == 3 || sh.use == 4); end++)   // P1i: each kept end, its reason and value in its own band
                     if (sh.endWhy[end] != 0)
                     {
                        std::snprintf(buf, sizeof(buf), "Mesh shape kept end: %s %s r %.4f mm end %d: %s %.4g band", o.name.c_str(), sh.type == 1 ? "cylinder" : "cone", sh.r * 1e3, end,
                                      whyName[std::clamp(sh.endWhy[end], 0, 10)], sh.endVal[end]);
                        rep.push_back(buf);
                     }
                  if (sh.dropWhy != 0 && sh.dropEnd >= 0)   // P1i: dropped from the joined set (P1e): the end and why
                  {
                     std::snprintf(buf, sizeof(buf), "Mesh shape join dropped: %s %s r %.4f mm end %d: %s %.4g band", o.name.c_str(), sh.type == 1 ? "cylinder" : "cone", sh.r * 1e3, sh.dropEnd,
                                   whyName[std::clamp(sh.dropWhy, 0, 10)], sh.dropVal);
                     rep.push_back(buf);
                  }
                  if (sh.use == 3)   // P1d: the first border edge off both end planes
                  {
                     std::snprintf(buf, sizeof(buf), "Mesh shape end not square: %s %s: border edge ends at t - t0 %.4f, %.4f mm (length %.4f mm), azimuth from a0 %.2f, %.2f deg (arc %.2f deg)", o.name.c_str(),
                                   sh.type == 1 ? "cylinder" : "cone", sh.offEdge[0] * 1e3, sh.offEdge[2] * 1e3, (sh.t1 - sh.t0) * 1e3, sh.offEdge[1] * 57.29577951308232, sh.offEdge[3] * 57.29577951308232, sh.arc * 57.29577951308232);
                     rep.push_back(buf);
                  }
                  if (sh.isArc)   // P1d: the arc's read span (its first and last faces' middle lines) and the faces the split made
                  {
                     std::snprintf(buf, sizeof(buf), "Mesh shape arc: %s %s: faces' arc %.2f deg from %.2f deg; read span %.2f deg from %.2f deg (middle lines); split pieces added %d", o.name.c_str(),
                                   sh.type == 1 ? "cylinder" : "cone", sh.arc * 57.29577951308232, sh.a0 * 57.29577951308232, sh.readD * 57.29577951308232, sh.readA * 57.29577951308232, sh.split);
                     rep.push_back(buf);
                  }
               }
            }
            for (const ShapeReject &rj : o.shapeRejects)
            {
               rej[std::clamp(rj.check, 0, 4)]++;
               fRej += rj.faces;
               if (each)
               {
                  std::snprintf(buf, sizeof(buf), "Mesh shape rejected: %s faces %d as %s, first failing check %s %.3g band", o.name.c_str(), rj.faces, rj.type == 1 ? "cylinder" : rj.type == 2 ? "cone" : "-",
                                chk[std::clamp(rj.check, 0, 4)], rj.size);
                  rep.push_back(buf);
               }
            }
         }
         std::snprintf(buf, sizeof(buf), "Mesh shapes (mesh_curves 1): candidate groups %ld; cylinders %ld (faces %ld), cones %ld (faces %ld); rejected %ld (faces %ld) by first failing check: type %ld, plane %ld, normal %ld, vertex %ld; build %.1f ms",
                       groups, nCyl, fCyl, nCone, fCone, rej[1] + rej[2] + rej[3] + rej[4], fRej, rej[1], rej[2], rej[3], rej[4], w.shapeMs);
         rep.push_back(buf);
         std::snprintf(buf, sizeof(buf), "Mesh shapes read in play (P1b, P1c): %ld (faces %ld): cylinders %ld (faces %ld), cones %ld (faces %ld); kept as faces: cones reaching their apex %ld, arcs of one face %ld, ends not square to the axis %ld, end neighbour not open or flat in the end plane %ld (their end rings: counted after the feature links)",
                       use[0], fUse0, use[0] - rdCone, fUse0 - fRdCone, rdCone, fRdCone, use[1], use[2], use[3], use[4]);
         rep.push_back(buf);
         std::snprintf(buf, sizeof(buf), "Mesh shapes read in play (P1d): full shapes: cylinders %ld (faces %ld), cones %ld (faces %ld); arcs under 360 deg read: cylinders %ld of %ld (faces %ld), cones %ld of %ld (faces %ld), split pieces added %ld; "
                       "kept as faces (cylinders / cones): apex %ld / %ld, arc of one face %ld / %ld, end not square %ld / %ld, end neighbour %ld / %ld",
                       use[0] - rdCone - arcCyl[0], fUse0 - fRdCone - fArcCyl, rdCone - arcCone[0], fRdCone - fArcCone, arcCyl[0], arcCyl[1], fArcCyl, arcCone[0], arcCone[1], fArcCone, split,
                       kept[1][0], kept[1][1], kept[2][0], kept[2][1], kept[3][0], kept[3][1], kept[4][0], kept[4][1]);
         rep.push_back(buf);
         rep.push_back("Mesh shapes kept (P1e): end neighbour neither flat in the end plane, open nor a read shape: " + std::to_string(kept[4][0] + kept[4][1]) + " in objects:" + nbNames);
      }
      return rep;
   }
}
