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

#include "physics/rubbercontact.h"

namespace CoreSurf
{
   using RubberContact::V3;
   using RubberContact::SurfaceTri;

   // [Contact] core_surfaces (a load-time setting, read at StartPlay in contactsettings.cpp): 0 = off, nothing is built and nothing noted; 1 (default) = at load every
   // static object's held surfaces and every mesh's features (regions, edges, corners, their box tree) are built and counted in the log (nothing in the engine reads them);
   // 2 = also the geometry and feature checks (diagnostics only): sample points over each object, today's face distance against the held surface's and the features'
   inline int g_on = 1;
   inline bool g_built = false;   // the load's build ran (profiles noted after it are ignored)
   // static features piece 4 (StaticSurfaceDesign 7.3): [Contact] static_features as the table loaded (ContactSurfaceHost::FinderBuild): the engine reads each static mesh with a
   // feature build by its features (ContactSurfaceHost ProbeList, ProbeNearest, StepPieces, LinkWindows); false: by its triangles, today's reads
   inline bool g_feat = false;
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
      const auto det3 = [](const double M[3][3]) { return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]); };
      const double D = det3(A);
      if (!(std::abs(D) > 0.0))
         return false;
      double s[3];
      for (int k = 0; k < 3; k++)
      {
         double M[3][3];
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               M[i][j] = j == k ? b[i] : A[i][j];
         s[k] = det3(M) / D;
      }
      cx = s[0] + mx; cy = s[1] + my;
      r = std::sqrt(std::max(0.0, s[2] + s[0] * s[0] + s[1] * s[1]));
      return r > 0.0;
   }
   // least-squares plane through points: their centroid and the scatter's smallest-eigenvalue direction (cyclic Jacobi rotations on the 3x3 scatter), n turned
   // toward ref; false: fewer than 3 points
   inline bool FitPlane(const std::vector<V3> &pts, const V3 &ref, V3 &n, double &d)
   {
      if (pts.size() < 3)
         return false;
      V3 c;
      for (const V3 &p : pts)
         c = c + p;
      c = c / (double)pts.size();
      double A[3][3] = {}, V[3][3] = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } };
      for (const V3 &p : pts)
      {
         const double w[3] = { p.x - c.x, p.y - c.y, p.z - c.z };
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               A[i][j] += w[i] * w[j];
      }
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
      const int m = A[0][0] <= A[1][1] && A[0][0] <= A[2][2] ? 0 : A[1][1] <= A[2][2] ? 1 : 2;
      n = V3(V[0][m], V[1][m], V[2][m]);
      n = n / n.Length();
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
   // static features piece 2 (compare mode only, VPX_FEATURE_COMPARE=1; built at load by BuildFeatLinks when it is on, else empty): each corner's edges, each outline mesh edge's
   // edge feature (for today's piece ids), each welded vertex's corner or (inside a merged edge) its edge feature, and the object's float band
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
      // piece 5a (lead decision 3): per edge feature, the groove it bounds (-1 none: an open edge whose both ends lie on a groove's held boundary) and tG, the cylinder's tangent there
      // normal to the edge pointing into the groove (the pressing rule's t for the cylinder side); per corner, the groove it bounds (-1 none: the cylinder is an incident surface,
      // it presses only where the groove does not hold c, as an incident region)
      std::vector<int> gEdge, gCorner;
      std::vector<V3> tG;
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
      int Count() const { return (int)(regions.size() + edges.size() + corners.size() + grooves.size()); }
      int GrooveBase() const { return (int)(regions.size() + edges.size() + corners.size()); }   // piece 5a: the first groove's id
      // the check (core_surfaces 2)
      long samples = 0, kindMism = 0, idxMiss = 0, idxDiff = 0;
      double worst = 0.0, worstBand = 0.0;
      std::map<std::string, long> mism;          // "today kind -> feature kind" -> count
      std::map<std::string, std::string> mismNote;   // its first sample, for the log
      std::string noteWorst;
   };
   struct Object
   {
      std::string name, kind;
      bool mesh = true;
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
      Tube tube;
      int flatSurfaces = 0, flatMulti = 0, pieces = 0;
      double maxDevBand = 0.0, buildMs = 0.0;
      // the check (core_surfaces 2)
      long samples = 0, nFlat = 0, nRing = 0, nCyl = 0;
      double maxFlat = 0.0, maxFlatOverBand = 0.0, maxRing = 0.0, maxRingRel = 0.0, maxCyl = 0.0, maxCylRel = 0.0;
      std::string noteFlat, noteShape, noteRing;   // the worst sample past its bound (flat: the band; shape and rim: corner-to-side), for the log
      Features feat;
   };
   struct World
   {
      std::vector<Object> objs;
      std::vector<Profile> profiles;
      double buildMs = 0.0, checkMs = 0.0, featMs = 0.0, featCheckMs = 0.0;   // featMs: the features' part of buildMs; featCheckMs: the feature check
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
      std::unordered_map<uint64_t, std::vector<std::pair<int, int>>> edges;   // -> (face, edge index)
      edges.reserve((size_t)F * 2);
      for (int f = 0; f < F; f++)
         if (o.ok[f] && o.cylOf[f] < 0)
            for (int e = 0; e < 3; e++)
               edges[EKey(vid[f][e], vid[f][(e + 1) % 3])].push_back({ f, e });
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
         return;
      }
      if (id < R + E)
      {
         const V3 &a = o.vtx[ft.edges[id - R].v0], &b = o.vtx[ft.edges[id - R].v1];
         lo = V3(std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z));
         hi = V3(std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z));
         return;
      }
      if (id >= ft.GrooveBase())   // piece 5a: a groove's held surface's box (MarkGrooveFaces)
      {
         lo = ft.grooves[id - ft.GrooveBase()].lo;
         hi = ft.grooves[id - ft.GrooveBase()].hi;
         return;
      }
      lo = hi = o.vtx[ft.corners[id - R - E]];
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
   inline void BuildFeatures(Object &o)
   {
      Features &ft = o.feat;
      const std::vector<SurfaceTri> &tris = o.faces;
      const auto &vid = o.tri;
      const int F = (int)tris.size(), nv = (int)o.vtx.size();
      // piece 5a: a groove's floor face (MarkGrooveFaces) leaves the regions: the cylinder reads it; its edges to kept faces become open edges of theirs
      const auto use = [&o](const int f) { return o.ok[f] && (o.grooveOf.empty() || o.grooveOf[f] < 0); };
      // every face with area, every edge: (lower id, higher id) -> faces on it, in face order
      EdgeMap all;
      all.reserve((size_t)F * 2);
      for (int f = 0; f < F; f++)
         if (use(f))
            for (int e = 0; e < 3; e++)
               all[EKey(vid[f][e], vid[f][(e + 1) % 3])].push_back({ f, e });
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
      // each region's outline: its pieces chained into closed loops (at a vertex the lowest unused piece next)
      {
         std::vector<std::vector<int>> per(ft.regions.size());
         for (int i = 0; i < (int)pc.size(); i++)
         {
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
      }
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

   // ---- static features piece 2 (StaticSurfaceDesign 7.3 piece 2; runs/2026-12-07-surface-p2/brief.md): the feature read, plain SI. Read only by the compare mode
   // (VPX_FEATURE_COMPARE=1, contactsurfacehost.cpp FeatureCompare); nothing in the engine's path reads it ----
   // the links the read and the compare need, built once at load when the compare is on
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
                  if (SegDist(o.vtx[a], o.vtx[ef.v0], o.vtx[ef.v1]) <= tol && SegDist(o.vtx[b], o.vtx[ef.v0], o.vtx[ef.v1]) <= tol)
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
         BuildOutline2D(ft.regions[r], o.vtx);   // (lead 24 cost fix)
      }
      // piece 5a (lead decision 3): the edges and corners on a groove's held boundary (the rim along the top, the square end's bottom): an open edge whose both ends lie within
      // 0.1 mm of the cylinder in plan at -0.1 mm <= sp <= Lg + 0.1 mm and at most 0.1 mm over the top; tG the cylinder's tangent at its middle, normal to the edge, on the side where the
      // cylinder holds (tested 0.5 mm along it): the edge presses only where (c - p) . tG <= 0. A corner whose vertex lies so: the cylinder is an incident surface (it presses only
      // where the groove does not hold c)
      L.gEdge.assign(E, -1);
      L.tG.assign(E, V3());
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
               L.tG[i] = plus ? t : t * -1.0;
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
      FeatEpoch()++;   // (a region test kept from before this build is not reused)
   }
   // a region holds the point c (closed: on its outline counts as inside, 1e-12 m in its plane, by squared distance): c's projection lies inside its loops (Outline2D::Holds,
   // the one copy of the rule)
   inline bool RegionHoldsEval(const Region &rg, const V3 &c) { return rg.out2.Holds(c.Dot(rg.e1), c.Dot(rg.e2)); }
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
   // today's blend (rubbercontact.h ProbeTriangles: edgeW 0 within 5 deg of the face's normal nf .. 1 beyond 15 deg, R1, sqrt(R1 R)) for a normal n
   inline double BlendReff(const double R, const double rho, const V3 &n, const V3 &nf)
   {
      const double ang = std::acos(std::min(1.0, std::max(-1.0, n.Dot(nf))));
      const double w = std::min(1.0, std::max(0.0, (ang - 5.0 * M_PI / 180.0) / (10.0 * M_PI / 180.0)));
      const double R1 = 1.0 / ((1.0 - w) / R + w * (1.0 / R + 1.0 / rho));
      return std::sqrt(R1 * R);
   }
   // a pressing feature's effective radius (brief 3): a region R; an edge the blend against the NEARER of its regions (reffFar: against the farther, the compare's check of
   // today's load-order face); a corner a sphere with the same blend against its nearest incident region (piece 2b)
   inline double FeatReff(const Object &o, const int id, const V3 &c, const V3 &q, const V3 &n, const double R, const double rho, double &reffFar)
   {
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
      reffFar = 0.0;
      if (id < NR)
         return reffFar = R;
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
      int top = -1;
   };
   // the feature read at ball centre c (radius R, the object's edge radius rho): every feature within R from the box tree; a region presses where it holds c's foot; piece 2b, the
   // nearest-point (normal cone) rule: an edge where its foot p lies on its segment (ends included) and (c - p) . t <= 0 for each of its regions (t in that region's plane, normal to
   // the edge, into it), a corner v where (c - v) . d <= 0 for every incident edge (d from v along it) and no incident region holds c's foot (one contact per pressing direction);
   // a concave crease between two pressing regions is their hump at the crease segment's depth when pressed (today's MergeBars and level form, FoldSum). The caller keeps today's
   // thread-local merge outputs (MergeBars writes PeakTerms, OnePeak, NodePatch). Scratch thread-local, no allocation once grown. Piece 3: list (the ball's query list of this
   // object's features, every feature whose box lies within R + ext of the query's centre, c within ext of it) read in place of the tree: the features whose box lies within R of
   // c, by one linear pass with the tree's own box test (the same set: a box within R of c lies within R + ext of the centre)
   inline void FeatureRead(const Object &o, const V3 &c, const double R, const double rho, FeatAnswer &out, const std::vector<int> *const list = nullptr)
   {
      using RubberContact::BarNode;
      const Features &ft = o.feat;
      const FeatLinks &L = ft.links;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size(), GB = ft.GrooveBase();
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
      out.top = -1;
      thread_local std::vector<int> found, regNode, nodeFeat;
      thread_local std::vector<BarNode> nodes;
      thread_local std::vector<std::pair<int, int>> adj;
      thread_local std::vector<RubberContact::PatchSum> patches;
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
      const auto add = [&](const int id, const double dist, const V3 &n, const int order, const double r, const V3 &t) {
         nodes.push_back({ R - dist, n, order, r, t });
         nodeFeat.push_back(id);
      };
      for (const int i : found)   // regions
         if (i < NR)
         {
            const Region &rg = ft.regions[i];
            const double h = rg.n.Dot(c) - rg.d, dist = std::abs(h);
            if (dist >= R || dist <= 1e-12 || !RegionHolds(o, i, c))
               continue;
            regNode[i] = (int)nodes.size();
            add(i, dist, h < 0.0 ? rg.n * -1.0 : rg.n, 0, 0.0, V3());
         }
      const auto edgeT = [&o, &c](const EdgeFeat &ef) {
         const V3 &a = o.vtx[ef.v0], d = o.vtx[ef.v1] - a;
         const double dd = d.Dot(d);
         return dd > 0.0 ? (c - a).Dot(d) / dd : -1.0;
      };
      const auto regionHolds = [&](const int r) { return r >= 0 && RegionHolds(o, r, c); };
      for (const int i : found)   // edges
         if (i >= NR && i < NR + NE)
         {
            const EdgeFeat &ef = ft.edges[i - NR];
            const double t = edgeT(ef);
            if (t < 0.0 || t > 1.0)
               continue;
            const V3 &a = o.vtx[ef.v0], &b = o.vtx[ef.v1];
            const V3 q = RubberContact::SegNearest(a, b, c), dv = c - q;
            const double dist = dv.Length();
            if (dist >= R || dist <= 1e-12 || dv.Dot(L.tA[i - NR]) > 0.0 || (ef.rb >= 0 && dv.Dot(L.tB[i - NR]) > 0.0) || (L.gEdge[i - NR] >= 0 && dv.Dot(L.tG[i - NR]) > 0.0))
               continue;   // (piece 2b: c outside the edge's normal cone; piece 5a: or on a groove's side of it)
            const V3 ax = b - a;
            add(i, dist, dv / dist, 0, dist, ax / ax.Length());
         }
      for (const int i : found)   // corners
         if (i >= NR + NE && i < GB)
         {
            const V3 &v = o.vtx[ft.corners[i - NR - NE]], dv = c - v;
            const double dist = dv.Length();
            if (dist >= R || dist <= 1e-12)
               continue;
            bool held = false;
            const int k = i - NR - NE;
            for (int x = L.cOff[k]; x < L.cOff[k + 1] && !held; x++)   // piece 2b: c beyond an incident edge's end (outside the corner's normal cone) or an incident region holds
            {
               const EdgeFeat &ef = ft.edges[L.cEdge[x] - NR];
               const V3 d = ef.v0 == ft.corners[k] ? o.vtx[ef.v1] - o.vtx[ef.v0] : o.vtx[ef.v0] - o.vtx[ef.v1];
               held = dv.Dot(d) > 0.0 || regionHolds(ef.ra) || regionHolds(ef.rb);
            }
            if (!held && L.gCorner[k] >= 0)   // piece 5a: a groove that holds c (an incident surface)
               held = ft.grooves[L.gCorner[k]].Holds(c);
            if (!held)
               add(i, dist, dv / dist, 0, dist, V3());
         }
      for (const int i : found)   // piece 5a: grooves, where they hold c: depth rho + R - Rg, normal toward the axis, turning about it at -rho (lead decisions 2, 4)
         if (i >= GB)
         {
            const GrooveFeat &g = ft.grooves[i - GB];
            double s, rho;
            V3 m;
            if (!g.Foot(c, s, rho, m) || !g.HoldsAt(s, m) || !(rho + R - g.Rg > 0.0))
               continue;
            add(i, g.Rg - rho, m * -1.0, 0, -rho, g.u);
         }
      for (const int i : found)   // humps: a crease edge between two pressing regions, at its segment's depth when pressed
         if (i >= NR && i < NR + NE)
         {
            const EdgeFeat &ef = ft.edges[i - NR];
            if (ef.rb < 0 || regNode[ef.ra] < 0 || regNode[ef.rb] < 0)
               continue;
            const V3 &a = o.vtx[ef.v0], &b = o.vtx[ef.v1];
            const V3 q = RubberContact::SegNearest(a, b, c), dv = c - q;
            const double dist = dv.Length();
            if (dist <= 1e-12 || R - dist <= 0.0)
               continue;
            const double t = edgeT(ef);
            const V3 ax = b - a;
            const int k = (int)nodes.size();
            add(i, dist, dv / dist, 1, dist, t > 0.0 && t < 1.0 ? ax / ax.Length() : V3());
            adj.emplace_back(k, regNode[ef.ra]);
            adj.emplace_back(k, regNode[ef.rb]);
         }
      for (const int i : found)
         if (i < NR)
            regNode[i] = -1;
      if (nodes.empty())
         return;
      out.overlap = true;
      const int top = RubberContact::DeepestNode(nodes);
      out.nodes.assign(nodes.begin(), nodes.end());   // piece 4 (capacity reused)
      out.nodeFeat.assign(nodeFeat.begin(), nodeFeat.end());
      out.nodePatch.assign(nodes.size(), 0);
      out.top = top;
      const auto probeOf = [&](const int x, double &delta, V3 &n, double &reff, double &reffFar) {
         delta = nodes[x].d;
         n = nodes[x].n;
         reff = FeatReff(o, nodeFeat[x], c, c - n * (R - delta), n, R, rho, reffFar);
      };
      probeOf(top, out.delta, out.normal, out.reff, out.reffFar);
      out.grad = 1.0;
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
   // n (unit, surface -> c; a region's normal where c is on it), id (the feature holding q: an edge's end is its corner where it has one). False: no region or edge listed
   inline bool FeatureNearest(const Object &o, const V3 &c, const std::vector<int> *const list, double &dist, V3 &q, V3 &n, int &id)
   {
      const Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size(), GB = ft.GrooveBase();
      double best = INFINITY;
      id = -1;
      const auto one = [&](const int i) {
         if (i < NR)
         {
            const Region &rg = ft.regions[i];
            const double h = rg.n.Dot(c) - rg.d, a = std::abs(h);
            if (a >= best || !RegionHolds(o, i, c))
               return;
            best = a;
            q = c - rg.n * h;
            n = h < 0.0 ? rg.n * -1.0 : rg.n;
            id = i;
         }
         else if (i < NR + NE)
         {
            const EdgeFeat &ef = ft.edges[i - NR];
            const V3 &a = o.vtx[ef.v0], &b = o.vtx[ef.v1];
            const V3 p = RubberContact::SegNearest(a, b, c), dv = c - p;
            const double d = dv.Length();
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
      };
      if (list != nullptr)
      {
         for (const int i : *list)   // (id order: the regions first)
            one(i);
      }
      else
      {
         for (int i = 0; i < NR + NE; i++)
            one(i);
         for (int i = GB; i < ft.Count(); i++)
            one(i);
      }
      dist = best;
      return id >= 0;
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
   inline char FeatKind(const Object &o, const int id) { return id < 0 ? '-' : id < (int)o.feat.regions.size() ? 'R' : id < (int)(o.feat.regions.size() + o.feat.edges.size()) ? 'E' : id < o.feat.GrooveBase() ? 'C' : 'G'; }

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
            BuildFeatures(o);
            o.feat.buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fa).count();
            w.featMs += o.feat.buildMs;
         }
         else if (x.pts != nullptr && !x.band)
            BuildTube(o, *x.pts, x.tubeR);
         else
            continue;   // a cord band: its own model (P6Design 1), not a held surface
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
            std::snprintf(buf, sizeof(buf), "Core surfaces: %s (%s): tube of %d segments, radius %.3f mm: %s r %.3f mm (points %.3f), fit/band %.3g, build %.2f ms", o.name.c_str(), o.kind.c_str(), t.segs, t.r * 1e3,
                          t.torus ? "exact torus" : "pieces (capsules; not one circle)", t.a * 1e3, t.rc * 1e3, t.residBand, o.buildMs);   // (a = rc: through the points)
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
                    "T-junction faces %ld; flat dev/band max %.3g; profiles %d (non-convex turns %ld); build %.1f ms%s",
                    g_on, (int)w.objs.size(), faces, flats, multi, rings, cyl, replaced, left, pieces, tubes, tori, tj, worstDev, (int)w.profiles.size(), concave, w.buildMs, chk);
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
         rep.push_back(tot);
      }
      return rep;
   }
}
