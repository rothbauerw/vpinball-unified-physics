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

   // [Contact] core_surfaces (default 0 = off: nothing is built and nothing noted, today's results unchanged; a load-time setting, read at StartPlay in
   // contactsettings.cpp): 1 = at load every static object's held surfaces are built and counted in the log; 2 = also the geometry check (diagnostics only):
   // sample points over each object, today's face distance against the held surface's closed-form distance
   inline int g_on = 0;
   inline bool g_built = false;   // the load's build ran (profiles noted after it are ignored)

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
   };
   struct World
   {
      std::vector<Object> objs;
      std::vector<Profile> profiles;
      double buildMs = 0.0, checkMs = 0.0;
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
      // the flats, grown from seeds largest face first through edges on exactly two faces. First growth: a face joins when every vertex of it lies on the SEED's
      // plane within FlatHeight's band (that band widens with the distance from the seed). Then the plane is fitted to ALL the flat's vertices (least squares,
      // FitPlane) and the flat regrown from its seed with every vertex of a joining face on that plane within the fit band FitBand, and refitted, until its faces
      // stay the same (at most 4 regrowths; runs/2026-12-05-core-p2/piece2.md 6: a small seed's plane extrapolated 43 mm let a face 0.75 um off join)
      o.flatOf.assign(F, -1);
      {
         std::vector<int> byArea;
         std::vector<double> area(F, 0.0);
         for (int f = 0; f < F; f++)
            if (o.ok[f] && o.cylOf[f] < 0)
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
            o.flatOf[seed] = fi;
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
                  if (o.flatOf[g] >= 0 || !onPlane(g))
                     continue;
                  o.flatOf[g] = fi;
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
                     pts.push_back(o.vtx[vid[f][k]]);
                     M = std::max(M, MaxAbs(o.vtx[vid[f][k]]));
                  }
            if (!FitPlane(pts, tris[seed].n, n, d))
            {
               n = tris[seed].n;
               d = n.Dot(tris[seed].a);
            }
         };
         for (const int seed : byArea)
         {
            if (o.flatOf[seed] >= 0)
               continue;
            const int fi = (int)o.flats.size();
            o.flats.emplace_back();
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
                  o.flatOf[f] = -1;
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
            Flat &fl = o.flats[fi];
            fl.faces = members;
            fl.n = n;
            fl.d = d;
            for (const V3 &q : pts)
               fl.devBand = std::max(fl.devBand, std::abs(n.Dot(q) - d) / FitBand(M));
            o.maxDevBand = std::max(o.maxDevBand, fl.devBand);
         }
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
   inline double TodayDist(const Object &o, const V3 &p, int &face)
   {
      double best = 1e30;
      face = -1;
      for (size_t f = 0; f < o.faces.size(); f++)
         if (o.ok[f])
         {
            int kind;
            if (const double d = (p - RubberContact::ClosestOnTriangle(o.faces[f], p, kind)).Length(); d < best)
            {
               best = d;
               face = (int)f;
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
   inline void Check(Object &o)
   {
      if (!o.mesh || o.faces.empty())
         return;
      double M = 0.0;
      for (const V3 &v : o.vtx)
         M = std::max(M, MaxAbs(v));
      const double band = std::sqrt(3.0) * std::ldexp(M, -24) * 4.0;   // FlatHeight's band at the object's size, l summing to at most 3 (a point near its face)
      const double fitB = FitBand(M);   // a shape's or ring's vertices lie on its fitted circle within this band (so its bound is corner-to-side plus it)
      const int F = (int)o.faces.size();
      const int stride = std::max(1, F / 300);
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
            BuildMesh(o, *x.tris, *x.vid, x.holes);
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
      }
      long faces = 0, flats = 0, multi = 0, cyl = 0, rings = 0, replaced = 0, left = 0, pieces = 0, tj = 0, tubes = 0, tori = 0, samples = 0, concave = 0;
      double worstFlat = 0.0, worstFlatBand = 0.0, worstCylRel = 0.0, worstRingRel = 0.0, worstDev = 0.0;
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
      return rep;
   }
}
