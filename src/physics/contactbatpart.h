// license:GPLv3+
//
// A flipper bat as a moving part of the contact system, on the group step (docs/unified-physics/GroupStepDesign.txt; runs/2026-10-31-flipper-engine/notes.md). The bat, its coil (plunger, link, power and hold
// windings), return spring and stops are BatGroup::Part (batgroup.h): the engine moves them with the balls in one solve, so an island with a bat always goes to the group. There is no other path: no
// old-loop contact, no impulse, no stock.
//
// What this class adds to the group part: what the engine needs of any moving part (the probe for engagement and the overlap replay, the energy reach, the saved state), the bat's own steps when no ball is
// near, and the pivot's nudge.
// Laws:
//  - ball contact: the shared rubber law (GroupStep::Item) on the bat outline at its present angle; its reaction on the bat is in the same solve.
//  - the pivot's nudge: a given move of a coordinate with no unknown, a drive: the group carries it inside the step and counts its work on the balls.
// Energy: only the coil and the pivot's nudge add energy; the contact, the link's free play and the stops remove it.
// Pure SI maths with no VPX types: positions are world metres; the pivot is at z = 0 (the rubber heights are from the playfield surface). Angles: the table's frame (start angle, 0 along -y), swung by dirSign.

#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <vector>

#include "physics/contactmovingpart.h"
#include "physics/contactbat.h"
#include "physics/batgroup.h"
#include "physics/contactsettings.h"
#include "physics/materials.h"

namespace BatPart
{
   using V3 = RubberContact::V3;

   // what the engine side keeps (PartRecords: part of its state)
   struct EngineState
   {
      bool idle = false;
      GroupStep::RestWatch rest;            // the rest rule's watch, alone and over its last cycle in a group (RestPose)
   };

   class Part : public ContactMovingPart, public EngineState
   {
   public:
      Part() { KeepState<EngineState>(this); }
      ContactBat bat;                    // the bat's settings file (contactbat.h)
      BatGroup::Part gp;                 // the bat, its coil and its stops, as a part of the group
      V3 pivot;                          // pivot at rest, m (z = 0)
      RubberContact::BallSI ball;
      double alphaMax = 0.0;             // the largest angular acceleration the coil and the spring can give the bat, rad/s^2 (Configure)
      double leverMax = 0.0, springMax = 0.0;   // the crank's longest lever (m) and the return spring's largest torque (N m) over the stroke (Configure)
      long failedSteps = 0, aloneSteps = 0, energySteps = 0;     // a step of the bat alone could not be solved (the detector: rule 8); steps taken alone (cost); of them taken on energy alone (rule 8)
      int bookMs = 0;                    // the table's time, for the book of a cycle alone

      // After a settings change: the group part, the rubber, the release gap and the acceleration bound. The state is kept.
      void Configure()
      {
         gp.Configure(bat.set, FlipperModel::MakeRubberParams(bat.set));
         const FlipperSettings &s = bat.set;
         const FlipperDerived &p = bat.der;
         leverMax = 0.0;
         springMax = 0.0;
         for (int i = 0; i <= 100; i++)
         {
            const double theta = p.theta0 + s.stopDeg * FlipperModel::DEG * i / 100.0;
            const FlipperModel::Kin k = FlipperModel::Kinematics(s, p, theta);
            leverMax = std::max(leverMax, std::fabs(k.lever) / 1000.0);
            springMax = std::max(springMax, std::fabs(FlipperModel::SpringTorqueK(s, p, k)));
         }
         alphaMax = ((p.strengthP + p.strengthH) * leverMax + springMax) / std::max(p.iFlipper, 1e-9);
         gp.geo.pivotRest = pivot;
         gp.MovePivot();
         BuildTable();
      }

      // P3 step 1 (runs/2026-12-14-lead31/brief_p3s1.md; HeldReadDesign 2, 3): the bat's shared pieces as a shape table in its body frame (the pivot at the origin, the bat along +x:
      // today's outline frame at angle 0; z from the playfield), from today's outline (rb, re, Lc: hitflippermodel.cpp MakePart) and the rubber's heights (zLo, zLo + height), at every
      // Configure. Ids: regions 0, 1 the two flat sides (vertical quads tangent to both circles: side +1, then -1; normal nu u +- nv v, today's faces); edges 2-5 their bottom and top
      // lines (side +1 bottom, top, side -1 bottom, top; the region's normal as na, t into the quad); no corners (every join is tangent); curves 6-11: the base and tip cylinder arcs
      // (kind 5 about +z from zLo, height zHi - zLo; base over the azimuths whose outward normal m has m.u <= nu, tip m.u >= nu, nu = (rb - re) / Lc: today's split), then the base
      // arc's bottom and top circle edges, the tip arc's bottom and top (kind 0, the arcs' spans). SHARP: no rounding (today's geometry; the edge shape is the user's decision before
      // step 2). Play never reads it in step 1; VPX_BAT_TABLE_CHECK=1 compares it with today's read at load (TableCheck)
      CoreSurf::Object table;
      std::vector<int> tableIds;   // every feature id in order: the list the nearest read takes (FeatureNearest, listOnly: no tree query, no allocation)
      double tableMs = 0.0;        // the table's build cost at the last Configure, ms
      void BuildTable()
      {
         const auto t0 = std::chrono::steady_clock::now();
         const RubberContact::Outline &ol = gp.geo.ol;
         const double zLo = gp.rp.zLoMm * 1e-3, zHi = (gp.rp.zLoMm + gp.rp.heightMm) * 1e-3;
         const double nu = (ol.rb - ol.re) / ol.Lc, nv = std::sqrt(std::max(0.0, 1.0 - nu * nu));   // (Outline::NearestPoint's)
         const double aJ = std::acos(std::min(1.0, std::max(-1.0, nu)));   // the joins' azimuth from +x: m.u = nu
         constexpr double k2Pi = 6.283185307179586, kBand = 1e-4;          // (kBand: the curves' box margin, as MarkCurveFaces')
         table = CoreSurf::Object();
         CoreSurf::Object &o = table;
         CoreSurf::Features &ft = o.feat;
         o.name = "flipper bat";
         o.kind = "bat part";
         o.mesh = false;
         const V3 tip(ol.Lc, 0.0, 0.0), ez(0.0, 0.0, 1.0), ex(1.0, 0.0, 0.0), ey(0.0, 1.0, 0.0);
         ft.regions.resize(2);
         // brief_cuts 1 (user 12-14): no bottom edges, straight or circle: a ball's centre below the rubber's bottom (zLo) is z < zLo < R, into the playfield: unreachable
         ft.edges.assign(2, CoreSurf::EdgeFeat());
         for (int k = 0; k < 2; k++)   // the flat sides: base tangent point a, tip tangent point b; vertices a lo, b lo, b hi, a hi
         {
            const V3 n(nu, k == 0 ? nv : -nv, 0.0), a = n * ol.rb, b = tip + n * ol.re;
            const int v = (int)o.vtx.size();
            o.vtx.push_back(V3(a.x, a.y, zLo));
            o.vtx.push_back(V3(b.x, b.y, zLo));
            o.vtx.push_back(V3(b.x, b.y, zHi));
            o.vtx.push_back(V3(a.x, a.y, zHi));
            CoreSurf::Region &rg = ft.regions[(size_t)k];
            rg.n = n;
            rg.d = n.Dot(o.vtx[(size_t)v]);
            CoreSurf::Basis(rg.n, rg.e1, rg.e2);
            rg.loops.assign(1, std::vector<int> { v, v + 1, v + 2, v + 3 });
            rg.lo = V3(std::min(a.x, b.x), std::min(a.y, b.y), zLo);
            rg.hi = V3(std::max(a.x, b.x), std::max(a.y, b.y), zHi);
            CoreSurf::EdgeFeat &et = ft.edges[(size_t)k];   // (the top edge; the vertices keep the quad's bottom for the region's outline)
            et.v0 = v + 3;
            et.v1 = v + 2;
            et.ra = k;
            et.na = n;
         }
         const int NR = 2, NE = 2;
         CoreSurf::FeatLinks &L = ft.links;   // (no corners: vertices map to none; t of each edge in its side's plane into the quad: up from the bottom, down from the top)
         L.cOff.assign(1, 0);
         L.cEdge.clear();
         L.vCorner.assign(o.vtx.size(), -1);
         L.vEdge.assign(o.vtx.size(), -1);
         L.tA.assign((size_t)NE, V3());
         L.tB.assign((size_t)NE, V3());
         L.tG.assign((size_t)NE, V3());
         L.gEdge.assign((size_t)NE, -1);
         L.gCorner.clear();
         for (int k = 0; k < 2; k++)
            L.tA[(size_t)k] = ez * -1.0;
         L.built = true;
         struct Arc { V3 c; double a, a0, da; };
         const Arc arcs[2] = { { V3(0.0, 0.0, zLo), ol.rb, aJ, k2Pi - 2.0 * aJ }, { V3(ol.Lc, 0.0, zLo), ol.re, -aJ, 2.0 * aJ } };
         for (const Arc &ar : arcs)   // the cylinder arcs (an author cylinder's read, coresurfaces.h FindMeshShapes' build)
         {
            RubberContact::CurveShape w = CoreSurf::CurveIn(5, ar.c, ez, ex, ey, ar.a, ar.a0, ar.da);
            w.z0 = 0.0;
            w.z1 = zHi - zLo;
            w.lo = ar.c - V3(ar.a + kBand, ar.a + kBand, kBand);
            w.hi = ar.c + V3(ar.a + kBand, ar.a + kBand, zHi - zLo + kBand);
            CoreSurf::PutCurve(ft, w, -1);
         }
         for (const Arc &ar : arcs)   // their top circle edges (along -z into the wall; no bottom: brief_cuts 1); the wall's normal e_rho; no cap face (today: no top or bottom face)
            {
               const V3 c(ar.c.x, ar.c.y, zHi);
               RubberContact::CurveShape e = CoreSurf::CircleIn(c, ez, ex, ey, ar.a, ar.a, ar.a0, ar.da, { { 0.0, -1.0, 1.0, 0.0 } });
               e.regionOut = 0;
               const V3 me(ar.a + kBand, ar.a + kBand, kBand);
               e.lo = c - me;
               e.hi = c + me;
               CoreSurf::PutCurve(ft, e, -1);
            }
         const int N = ft.Count();
         ft.partTable = true;
         ft.order.resize((size_t)N);
         tableIds.resize((size_t)N);
         for (int i = 0; i < N; i++)
            ft.order[(size_t)i] = tableIds[(size_t)i] = i;
         for (int k = 0; k < NR; k++)
            CoreSurf::BuildOutline2D(ft.regions[(size_t)k], o.vtx);
         ft.shapes.resize((size_t)NR);   // (bat step 2a: each region's plain geometry for the full read's pieces, FeatPieceGeo; as the hinge's BuildTables)
         for (int k = 0; k < NR; k++)
         {
            CoreSurf::Region &rg = ft.regions[(size_t)k];
            RubberContact::RegionShape &sh = ft.shapes[(size_t)k];
            sh.n = rg.n;
            sh.e1 = rg.e1;
            sh.e2 = rg.e2;
            sh.d = rg.d;
            sh.out = &rg.out2;
            sh.over = &rg.over;
         }
         RubberContact::BuildTree(ft.nodes, ft.order, [&o](const int i, V3 &lo, V3 &hi) { CoreSurf::FeatureBox(o, i, lo, hi); }, 0, N, 4);
         CoreSurf::FeatEpoch()++;   // (a region test kept from before this build is not reused: the table is rebuilt in place)
         BuildTop();
         // outward_only (StepListDesign 4, our own parts declared by kind): the rubber is outward-only when the plastic top fills its middle (with no top a ball can get over
         // its middle: it keeps its list); the top, when built, is one flat face inside the rubber's outline
         CoreSurf::MarkOutward(table, topOn, "no plastic top: a ball can get over its middle");
         if (topOn)
            CoreSurf::MarkOutward(top, true);
         tableMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      }
      // bat step 2b (runs/2026-12-15-lead34/brief_bat2b.md; lead 32 log 12-14, figures/bat_step2_pieces.svg): the plastic top, the bat's second surface (GroupSurfaces 2: its own
      // contact and state per ball) on the 'plastic' row (materials.h; the hard-surface law, as the bumper skirt takes it), on the same held path as the rubber. Shape (user 12-14): the
      // rubber's outline (rb, re, Lc) set in by rubber_thickness_mm, at [Flippers] bat_top_mm above the playfield; body frame as the rubber's table. Pieces: region 0 the top face
      // (normal +z; its polygon the pivot and the 4 side tangent points, its two arcs exact through the region's curve test, Region::over / CurveDecides, as a hole's top rim: the region
      // inside each circle); edges 1, 2 the straight top edges (side +1, -1; open: the face their one region, t into it); curves 3, 4 the base and tip circle edges (kind 0, their one
      // side into the face). Sharp (user 12-15: the real edges are rounded ~0.5 mm, PartData R1c; rounded once the shared curve rounding exists). No plastic sides (user: a ball
      // reaches the rubber's top edge first). Not built (one surface, as before): bat_top_mm 0, or an inset radius <= 0 (a notice, DevelopmentRules 8)
      CoreSurf::Object top;
      std::vector<int> topIds;                  // every piece id in order (FeatureNearest's list)
      bool topOn = false;                       // built (TopOn: and read, bat_table 1)
      bool topNoInset = false;                  // asked for (bat_top_mm > 0) but not built: an inset radius <= 0 (the adapter raises the on-screen notice, MakePart)
      double topReach = 0.0;                    // the top's farthest point from the pivot, m (RegionDist: a bound at any angle)
      // the bat's highest point above the playfield, m: the plastic top's face when built, else the rubber's top (the host's box must hold a ball resting on it, MakePart)
      double HighestM() const { return topOn ? bat.set.batTopMm * 1e-3 : (gp.rp.zLoMm + gp.rp.heightMm) * 1e-3; }
      RubberContact::RubberParams topMat;       // its law: the 'plastic' row (GroupLaw surface 1)
      void BuildTop()
      {
         top = CoreSurf::Object();
         topIds.clear();
         topOn = false;
         topNoInset = false;
         topReach = 0.0;
         const FlipperSettings &s = bat.set;
         if (!(s.batTopMm > 0.0))
            return;
         const RubberContact::Outline &ol = gp.geo.ol;
         const double t = s.rubberThicknessMm * 1e-3, rb = ol.rb - t, re = ol.re - t, zT = s.batTopMm * 1e-3;
         if (!(rb > 0.0 && re > 0.0))
         {
            PLOGW << "Flipper bat: no plastic top: the rubber's outline set in by rubber_thickness_mm " << s.rubberThicknessMm << " leaves base radius " << rb * 1e3 << " mm, tip radius " << re * 1e3
                  << " mm (both must be > 0); the bat reads its rubber only";
            topNoInset = true;
            return;
         }
         const double nu = (rb - re) / ol.Lc, nv = std::sqrt(std::max(0.0, 1.0 - nu * nu));   // (the inset sides' normal: the same as the rubber's, both radii set in alike)
         const double aJ = std::acos(std::min(1.0, std::max(-1.0, nu)));
         constexpr double k2Pi = 6.283185307179586, kBand = 1e-4;
         CoreSurf::Object &o = top;
         CoreSurf::Features &ft = o.feat;
         o.name = "flipper bat plastic top";
         o.kind = "bat part";
         o.mesh = false;
         const V3 ez(0.0, 0.0, 1.0), ex(1.0, 0.0, 0.0), ey(0.0, 1.0, 0.0), np(nu, nv, 0.0), nm(nu, -nv, 0.0);
         // vertices (counter-clockwise from +z): 0 the pivot, 1 base tangent point side -1, 2 tip tangent point side -1, 3 tip side +1, 4 base side +1
         o.vtx = { V3(0.0, 0.0, zT), V3(nm.x * rb, nm.y * rb, zT), V3(ol.Lc + nm.x * re, nm.y * re, zT), V3(ol.Lc + np.x * re, np.y * re, zT), V3(np.x * rb, np.y * rb, zT) };
         ft.regions.resize(1);
         {
            CoreSurf::Region &rg = ft.regions[0];
            rg.n = ez;
            rg.d = zT;
            CoreSurf::Basis(rg.n, rg.e1, rg.e2);
            rg.loops.assign(1, std::vector<int> { 0, 1, 2, 3, 4 });
            const double ym = std::max(rb, re);
            rg.lo = V3(-rb, -ym, zT);
            rg.hi = V3(ol.Lc + re, ym, zT);
         }
         ft.edges.assign(2, CoreSurf::EdgeFeat());
         const V3 sideN[2] = { np, nm };
         const int sideV[2][2] = { { 4, 3 }, { 1, 2 } };
         for (int k = 0; k < 2; k++)   // the straight top edges: base tangent point to tip tangent point; the face their one region (open)
         {
            CoreSurf::EdgeFeat &et = ft.edges[(size_t)k];
            et.v0 = sideV[k][0];
            et.v1 = sideV[k][1];
            et.ra = 0;
            et.na = ez;
         }
         const int NE = 2;
         CoreSurf::FeatLinks &L = ft.links;   // (no corners; t of each edge in the face's plane into the face: -its side's normal)
         L.cOff.assign(1, 0);
         L.cEdge.clear();
         L.vCorner.assign(o.vtx.size(), -1);
         L.vEdge.assign(o.vtx.size(), -1);
         L.tA.assign((size_t)NE, V3());
         L.tB.assign((size_t)NE, V3());
         L.tG.assign((size_t)NE, V3());
         L.gEdge.assign((size_t)NE, -1);
         L.gCorner.clear();
         for (int k = 0; k < 2; k++)
            L.tA[(size_t)k] = sideN[k] * -1.0;
         L.built = true;
         struct Arc { V3 c; double a, a0, da; };
         const Arc arcs[2] = { { V3(0.0, 0.0, zT), rb, aJ, k2Pi - 2.0 * aJ }, { V3(ol.Lc, 0.0, zT), re, -aJ, 2.0 * aJ } };
         for (const Arc &ar : arcs)   // the circle top edges: their one side into the face (-e_rho), that face's normal +z; the face inside the circle (regionOut -1)
         {
            RubberContact::CurveShape e = CoreSurf::CircleIn(ar.c, ez, ex, ey, ar.a, ar.a, ar.a0, ar.da, { { -1.0, 0.0, 0.0, 1.0 } });
            e.regionOut = -1;
            const V3 me(ar.a + kBand, ar.a + kBand, kBand);
            e.lo = ar.c - me;
            e.hi = ar.c + me;
            CoreSurf::PutCurve(ft, e, -1);
         }
         for (const RubberContact::CurveShape &e : ft.curves)   // (the face's curve test: within each arc's wedge and radius the circle decides, not the polygon; curves are not added to after this)
            ft.regions[0].over.push_back(&e);
         const int N = ft.Count();
         ft.partTable = true;
         ft.order.resize((size_t)N);
         topIds.resize((size_t)N);
         for (int i = 0; i < N; i++)
            ft.order[(size_t)i] = topIds[(size_t)i] = i;
         CoreSurf::BuildOutline2D(ft.regions[0], o.vtx);
         ft.shapes.resize(1);
         {
            CoreSurf::Region &rg = ft.regions[0];
            RubberContact::RegionShape &sh = ft.shapes[0];
            sh.n = rg.n;
            sh.e1 = rg.e1;
            sh.e2 = rg.e2;
            sh.d = rg.d;
            sh.out = &rg.out2;
            sh.over = &rg.over;
         }
         RubberContact::BuildTree(ft.nodes, ft.order, [&o](const int i, V3 &lo, V3 &hi) { CoreSurf::FeatureBox(o, i, lo, hi); }, 0, N, 4);
         CoreSurf::FeatEpoch()++;
         const double rFar = std::max(rb, ol.Lc + re);
         topReach = std::sqrt(rFar * rFar + zT * zT);
         const Materials::Row &pp = Materials::Get(Materials::Plastic);   // the plastic row (materials.h): E, nu, restitution at its speed, friction (as the rollover cap and the bumper skirt)
         RubberContact::RubberParams rp;
         rp.eMpa = Materials::LawEMpa(Materials::Plastic);
         rp.nu = Materials::LawNu(Materials::Plastic);
         rp.thicknessMm = 100.0;
         rp.betaLayer = 0.0;
         rp.mu = pp.mu;
         rp.twist = true;
         rp.normalLoss = false;
         const RubberContact::BallSI b;   // (the standard ball, as the law's calibration at load)
         rp.gammaKK = RubberContact::CalibrateKK(rp, b.R, b.m, pp.vRef, pp.e);
         topMat = rp;
         Materials::Dump("flipper", "", "top", rp);   // VPX_MATERIAL_DUMP (diagnostic, load only)
         topOn = true;
      }
      bool TopOn() const { return topOn && TableOn(); }   // (the top is read on the held path only: bat_table 1)
      const CoreSurf::Object &Tab(const int sf) const { return sf == 1 ? top : table; }
      // the table's nearest point to a centre cRel (pivot-relative, world axes) with the bat's outline at angle phiM (PhiMath's): cRel into the body frame (a turn by -phiM about
      // z), the shared nearest read over every piece (CoreSurf::FeatureNearest, the push-out's NearestOne), the normal (surface -> c) back to world axes. False: no piece answers
      bool TableNearest(const V3 &cRel, const double phiM, double &dist, V3 &n, int &id) const
      {
         const double cs = std::cos(phiM), sn = std::sin(phiM);
         const V3 cb(cs * cRel.x + sn * cRel.y, -sn * cRel.x + cs * cRel.y, cRel.z);
         V3 q, nb;
         bool fellBack;
         CoreSurf::FeatureNearest(table, cb, INFINITY, &tableIds, V3(), 0.0, dist, q, nb, id, fellBack, true);
         n = V3(cs * nb.x - sn * nb.y, sn * nb.x + cs * nb.y, nb.z);
         return id >= 0;
      }
      // ---- bat step 2a (runs/2026-12-15-lead34/brief_bat2a.md; HeldReadDesign 5 P3; [Contact] bat_table): with bat_table 1 the bat is read through its table on the one held path,
      // a hinge side's pattern (contacthingepart.h, HingeGroup::Part TableHit): the body frame cb = Rz(-a) (c - P), a = angleStart + dirSign (phi + dphi) - pi / 2 and P the pivot at
      // the trial (pivotEndX - (pivotMoveX - s)): ProbeRubber's angle and pivot; the shared reads (FeatureProbeShared over the ball's cycle list, HeldMeshRead, the push-out's
      // FeaturePieces) then the bat's columns (TableHit). 0: today's read (ProbeRubber, ProbeNearest) ----
      static bool TableOn() { return ContactSettings::Get().batTable; }
      double TrialAngle(const double *const trial) const { return gp.geo.angleStart + gp.geo.dirSign * (gp.phi + (trial != nullptr ? trial[BatGroup::Part::kPhi] : 0.0)) - FlipperModel::PI / 2.0; }
      V3 TrialPivot(const double *const trial) const { return V3(trial != nullptr ? gp.pivotEndX - (gp.pivotMoveX - trial[BatGroup::Part::kPivot]) : gp.geo.pivot.x, gp.geo.pivot.y, gp.geo.pivot.z); }
      static V3 IntoBody(const V3 &rel, const double phiM)   // (a world vector into the body frame at outline angle phiM: a turn by -phiM about z)
      {
         const double cs = std::cos(phiM), sn = std::sin(phiM);
         return V3(cs * rel.x + sn * rel.y, -sn * rel.x + cs * rel.y, rel.z);
      }
      static V3 ToWorldAt(const V3 &v, const double phiM)   // (a body-frame vector back to world)
      {
         const double cs = std::cos(phiM), sn = std::sin(phiM);
         return V3(cs * v.x - sn * v.y, sn * v.x + cs * v.y, v.z);
      }
      // the full read at c, the bat's coordinates moved by trial: FeatureProbeShared over this attempt's cycle list (gp.nearNow: its features, body-frame centre and room; none:
      // the table's tree), then the columns (TableHit). The thread's read state cleared first, as the hinge's ProbeTable. sf: the surface (0 the rubber, 1 the plastic top: Tab)
      void TableProbe(const int sf, const V3 &c, const double R, const double *const trial, GroupStep::Hit &h, const bool startPressed) const
      {
         const CoreSurf::Object &o = Tab(sf);
         const double phiM = TrialAngle(trial);
         const V3 cb = IntoBody(c - TrialPivot(trial), phiM);
         RubberContact::BallSI b;
         b.R = R;
         RubberContact::PeakTerms().clear();
         RubberContact::OnePeak().s = 0.0;
         RubberContact::OwnTerms().clear();
         RubberContact::PatchPieces().Clear();
         ContactList::PressedNodes().nodes.clear();
         ContactList::PressedNodes().links.clear();
         thread_local std::vector<RubberContact::TubeProbe> plist;   // (scratch kept per thread: capacity reused)
         const GroupStep::NearList *const nl = gp.nearNow;
         const std::vector<int> *const list = nl != nullptr ? &nl->ids : nullptr;
         const RubberContact::TubeProbe pr = CoreSurf::FeatureProbeShared(o, b, cb, 0.0, &plist, startPressed, list, list != nullptr ? nl->c0 : V3(), list != nullptr ? nl->r : 0.0);
         TableHit(o, cb, phiM, pr, plist, R, h, list, false);
         h.gapFloor = pr.gapFloor;   // (the read's 'not there': its gap's floor, as the static tail's)
      }
      // the bat's columns after the one read (the hinge's TableHit, the bat's frame): from the read pr (body frame; pressed: the merged answer, its peaks in PeakTerms / OnePeak, own
      // Hessians in OwnTerms; open: the nearest feature, seg -1 none) the world normal; the contact point pb = cb - n (R - D+ / 2) (body), r = its world image (p - P); the turn column
      // n . (w x r), w = (0, 0, dirSign), point speed w x r, spin w (ProbeRubber's slope: n . (w x r) does not change along n); the pivot column n . ex, point speed ex, no spin (a given
      // coordinate: no Hessian rows, brief_bat2a item 4); the read's frame as data (Hit::fOn: body axes, fp = pb) and its pressed nodes (HitNodes); the depth's Hessian on the centre Hw
      // (pressed: PeakHessian over the peaks turned to world, a ring peak's own M turned F M F^T; open: an edge's -(I - n n^T - t t^T) / r, its axis where the foot is inside it; a
      // region or a curve 0, as the hinge's region), the turning Hessian about z through P (TurnHess), NormalSlope, the turn column's tv (tw 0); its patches as the hinge's (brief_batcid:
      // each contact its own friction group); the step-start entries over ids (PartStepEntries: column 0 the turn about body z). o: the surface's table (the rubber's or the plastic top's)
      void TableHit(const CoreSurf::Object &o, const V3 &cb, const double phiM, const RubberContact::TubeProbe &pr, const std::vector<RubberContact::TubeProbe> &plist, const double R,
                    GroupStep::Hit &h, const std::vector<int> *const ids, const bool heldIds) const
      {
         const CoreSurf::Features &ft = o.feat;
         const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
         const double cs = std::cos(phiM), sn = std::sin(phiM);
         const auto toW = [cs, sn](const V3 &v) { return V3(cs * v.x - sn * v.y, sn * v.x + cs * v.y, v.z); };
         const auto featOf = [](const int pc) { return pc >= CoreSurf::kFeatPiece && pc != RubberContact::PatchPieceList::kNoPiece ? pc - CoreSurf::kFeatPiece : -1; };
         h.np = 0;
         h.one.s = 0.0;
         h.ne = 0;
         h.off = false;
         const bool pressed = pr.overlap;
         const int deep = featOf(pr.seg);
         const V3 nb = pressed || deep >= 0 ? pr.normal : V3(0.0, 1.0, 0.0);
         h.delta = pr.delta;
         h.n = toW(nb);
         h.reff = pr.reff > 0.0 ? pr.reff : R;
         h.curvDist = 0.0;
         h.grad = pressed ? pr.grad : 1.0;
         h.kb = 0.0;   // (a rigid bat: no bend in series, as ProbeRubber)
         h.ktb = 0.0;
         const double lev = R - 0.5 * std::max(h.delta, 0.0);
         const V3 pb = cb - nb * lev, rW = toW(pb), wq(0.0, 0.0, gp.geo.dirSign), vq = wq.Cross(rW);
         h.nc = 2;
         h.c[0].Set(BatGroup::Part::kPhi, h.n.Dot(vq), vq, wq);
         h.c[1].Set(BatGroup::Part::kPivot, h.n.x, V3(1.0, 0.0, 0.0), V3());
         h.fOn = true;
         h.fx = V3(cs, sn, 0.0);
         h.fy = V3(-sn, cs, 0.0);
         h.fz = V3(0.0, 0.0, 1.0);
         h.fp = pb;
         h.nn = h.nl = 0;
         if (pressed)
            HitNodes(h);
         double Hw[3][3] = {};
         bool hOn = false;
         if (pressed)
         {
            const std::vector<RubberContact::PeakTerm> &pt = RubberContact::PeakTerms();
            const RubberContact::PeakTerm &one = RubberContact::OnePeak();
            const std::vector<RubberContact::OwnTerm> &ot = RubberContact::OwnTerms();
            thread_local GroupStep::HitPeaks pkW;   // (scratch kept per thread: capacity reused)
            int npk = (int)pt.size();
            pkW.Fit(std::max(npk, 1));
            pkW.nOwn = 0;
            for (int j = 0; j < npk; j++)
               pkW[j] = pt[(size_t)j];
            if (npk == 0 && one.s != 0.0)
               pkW[npk++] = one;
            const double F[3][3] = { { cs, -sn, 0.0 }, { sn, cs, 0.0 }, { 0.0, 0.0, 1.0 } };   // (body -> world)
            for (int j = 0; j < npk; j++)
            {
               RubberContact::PeakTerm &t = pkW[j];
               t.n = toW(t.n);
               t.t = toW(t.t);
               if (t.own >= 0 && t.own < (int)ot.size())   // a ring peak (a circle edge's span): its own M = Hess(d^2.5) / 2.5 on the body-frame centre, to world F M F^T
               {
                  if ((int)pkW.own.size() <= pkW.nOwn)
                     pkW.own.resize((size_t)pkW.nOwn + 1);
                  std::array<double, 9> &mw = pkW.own[(size_t)pkW.nOwn];
                  const double *const m = ot[(size_t)t.own].m;
                  for (int p = 0; p < 3; p++)
                     for (int q = 0; q < 3; q++)
                     {
                        double a = 0.0;
                        for (int k = 0; k < 3; k++)
                           for (int l = 0; l < 3; l++)
                              a += F[p][k] * m[3 * k + l] * F[q][l];
                        mw[(size_t)(3 * p + q)] = a;
                     }
                  t.own = pkW.nOwn++;
               }
               else
                  t.own = -1;
            }
            const double gm[3] = { -h.n.x * h.grad, -h.n.y * h.grad, -h.n.z * h.grad };
            hOn = npk > 0 && h.grad > 0.0 && GroupStep::PeakHessian(pkW, npk, gm, Hw);
         }
         else
         {
            V3 t;   // (body frame)
            double r = 0.0;
            if (deep >= NR && deep < NR + NE)   // an edge: its axis where the foot is inside it, else its end (a point)
            {
               const CoreSurf::EdgeFeat &ef = ft.edges[(size_t)(deep - NR)];
               const V3 &a = o.vtx[(size_t)ef.v0], ab = o.vtx[(size_t)ef.v1] - a;
               const double L2 = ab.Dot(ab), sf = L2 > 0.0 ? (cb - a).Dot(ab) / L2 : 0.0;
               r = (cb - RubberContact::SegNearest(a, o.vtx[(size_t)ef.v1], cb)).Length();
               if (sf > 0.0 && sf < 1.0)
                  t = ab * (1.0 / std::sqrt(L2));
            }
            if (r > 1e-12)
            {
               const V3 tw = toW(t);
               const double n[3] = { h.n.x, h.n.y, h.n.z }, a[3] = { tw.x, tw.y, tw.z };
               for (int p = 0; p < 3; p++)
                  for (int q = 0; q < 3; q++)
                     Hw[p][q] = -((p == q ? 1.0 : 0.0) - n[p] * n[q] - a[p] * a[q]) / r;
            }
            hOn = true;
         }
         h.nh = 0;
         if (hOn)
         {
            GroupStep::TurnHess(Hw, h.n, h.grad, wq, V3(), toW(cb), h.hs);   // (c - P in world: the body-frame centre turned)
            for (int p = 0; p < 5; p++)   // the pivot (column 1, entry 4): a given coordinate, no Hessian row or column; written so nh = 3 + nc and the solver takes the block (groupstep nhOn)
               h.hs[p][4] = h.hs[4][p] = 0.0;
            GroupStep::NormalSlope(h, 5);
            const double gq = h.c[0].slope * h.grad;
            for (int p = 0; p < 5; p++)
            {
               if (p == 4)   // (the pivot's entry: zero, as its Hessian row)
               {
                  for (int k = 0; k < 2; k++)
                     for (int i = 0; i < 3; i++)
                        h.tv[k][i][p] = h.tw[k][i][p] = 0.0;
                  continue;
               }
               V3 dp = V3(h.tn[0][p], h.tn[1][p], h.tn[2][p]) * -lev;
               if (p < 3)
                  dp = dp + V3(p == 0 ? 1.0 : 0.0, p == 1 ? 1.0 : 0.0, p == 2 ? 1.0 : 0.0);
               if (h.delta > 0.0)
                  dp = dp + h.n * (0.5 * (p == 0 ? -h.n.x * h.grad : p == 1 ? -h.n.y * h.grad : p == 2 ? -h.n.z * h.grad : gq));
               const V3 dV = wq.Cross(dp);
               h.tv[0][0][p] = dV.x;
               h.tv[0][1][p] = dV.y;
               h.tv[0][2][p] = dV.z;
               h.tw[0][0][p] = h.tw[0][1][p] = h.tw[0][2][p] = 0.0;
               h.tv[1][0][p] = h.tv[1][1][p] = h.tv[1][2][p] = 0.0;   // (the pivot column: its point speed and spin fixed)
               h.tw[1][0][p] = h.tw[1][1][p] = h.tw[1][2][p] = 0.0;
            }
            h.nh = 5;
         }
         // brief_batcid: its patches as the hinge's TableHit writes them (body frame: each pressed piece's depth, world normal, gradient and own feature geometry, FeatPieceGeo),
         // so its contacts form at events and each is its own friction group (groupstep cidF); no wire map on a bat: the kind from the read's geometry (corner 2 when none)
         const RubberContact::PatchPieceList &pl = RubberContact::PatchPieces();
         h.npat = 0;
         h.npc = 0;
         if (pressed && !plist.empty() && pl.off.size() == plist.size() + 1)
         {
            const int npat = (int)plist.size(), m = (int)pl.id.size();
            h.npat = npat;
            h.pat.Fit(npat);
            h.npc = m;
            h.pc.Fit(m);
            h.pd.Fit(m);
            for (int j = 0; j < m; j++)
            {
               h.pc[j] = pl.id[(size_t)j];
               h.pd[j] = pl.pd.size() == pl.id.size() ? pl.pd[(size_t)j] : RubberContact::PieceData();
            }
            for (int p = 0; p < npat; p++)
            {
               GroupStep::HitPatch &P = h.pat[p];
               const RubberContact::TubeProbe &t = plist[(size_t)p];
               P.p0 = pl.off[(size_t)p];
               P.pn = pl.off[(size_t)p + 1] - pl.off[(size_t)p];
               P.d = t.overlap ? t.delta : -1.0;
               P.n = toW(t.normal);
               P.grad = t.grad;
               P.gk = 2;
               P.ga = V3();
               P.gb = V3();
               P.gc = nullptr;
               if (pl.geo.size() == plist.size())
               {
                  P.gk = pl.geo[(size_t)p].kind;
                  P.ga = pl.geo[(size_t)p].a;
                  P.gb = pl.geo[(size_t)p].b;
                  P.gc = pl.geo[(size_t)p].cur;
                  P.dnG = -1;
               }
               P.ktW = P.ktS = 0.0;
               P.ktG = -1;
            }
         }
         h.npp = 0;   // entries_one_place (piece S2): no entries here; the read's passes and seg kept in the Hit (pp, pseg), the step start builds them (TableStartEntries)
         h.pseg = -1;
         if (CoreSurf::g_entriesOnePlace)
         {
            h.pseg = pr.seg;
            if (pressed && pl.off.size() == plist.size() + 1)
            {
               const std::vector<RubberContact::PeakTerm> &pt = RubberContact::PeakTerms();
               h.npp = (int)pt.size();
               h.pp.Fit(h.npp);
               for (int j = 0; j < h.npp; j++)
                  h.pp[j] = pt[(size_t)j];
            }
            return;
         }
         if (CoreSurf::OutwardSkip(o))
            return;   // (outward_only: a marked surface builds no list; h.ne stays 0)
         thread_local RubberContact::RidgeStart rs;
         rs.pieces.Clear();
         rs.passes.clear();
         if (pressed && pl.off.size() == plist.size() + 1)
         {
            rs.pieces.off.assign(pl.off.begin(), pl.off.end());
            rs.pieces.id.assign(pl.id.begin(), pl.id.end());
            rs.passes.assign(RubberContact::PeakTerms().begin(), RubberContact::PeakTerms().end());
         }
         PartStepEntries(o, R, cb, pr.seg, rs, ids, heldIds, PartFrame { h.fx, h.fy, h.fz, V3(), V3(0.0, 0.0, gp.geo.dirSign) }, h);
      }
      // the finder's gap (Probe(c)): the table's nearest piece where the bat is now (FeatureNearest over every piece, the push-out's NearestOne), its law's radius (FeatReff)
      RubberContact::TubeProbe TableNear(const V3 &c, const double R) const
      {
         const double phiM = TrialAngle(nullptr);
         const V3 cb = IntoBody(c - gp.geo.pivot, phiM);
         double d = INFINITY;
         V3 q, nb;
         int id = -1;
         bool fellBack = false;
         CoreSurf::FeatureNearest(table, cb, INFINITY, &tableIds, V3(), 0.0, d, q, nb, id, fellBack, true);
         const CoreSurf::Object *ob = &table;
         if (TopOn())   // (bat step 2b: the plastic top's nearest piece too; the nearer of the two surfaces answers)
         {
            double dt = INFINITY;
            V3 qt, nt;
            int it = -1;
            bool fb = false;
            CoreSurf::FeatureNearest(top, cb, INFINITY, &topIds, V3(), 0.0, dt, qt, nt, it, fb, true);
            if (it >= 0 && (id < 0 || dt < d))
            {
               d = dt;
               q = qt;
               nb = nt;
               id = it;
               ob = &top;
            }
         }
         RubberContact::TubeProbe pr;
         pr.rho = 0.0;
         pr.seg = 0;
         if (id < 0)
         {
            pr.dist = INFINITY;
            pr.delta = -INFINITY;
            return pr;
         }
         double reffFar = 0.0;
         pr.dist = d;
         pr.normal = ToWorldAt(nb, phiM);
         pr.point = c - pr.normal * d;
         pr.delta = R - d;
         pr.overlap = pr.delta > 0.0;
         pr.reff = CoreSurf::FeatReff(*ob, id, cb, q, nb, R, 0.0, reffFar);
         return pr;
      }
      // VPX_BAT_TABLE_CHECK=1 (diagnostic only, at load, hitflippermodel.cpp MakePart): body-frame ball centres around the bat (a grid over the outline's box grown by R + 2 mm in
      // plan and height, centres inside the solid a class of their own; the four side / arc joins at 1e-9 and 1e-3 rad either side, at the rubber's heights and its rims; the arcs'
      // rims at 8 azimuths each) at 6 bat angles (phi -0.05, 0, stop / 4, stop / 2, stop, 1.3 rad from rest): the table's nearest (TableNearest) against today's read
      // (ProbeSurface: distance, normal (c - point) / dist): the worst differences and where, misses; then the cost of each read over the same samples in the same order (ns per
      // call): today's ProbeRubber (the group's read: with its two columns), ProbeSurface + its normal (geometry only), the table's. The bat's angle is put back
      void TableCheck(const std::string &name)
      {
         const RubberContact::Outline &ol = gp.geo.ol;
         const double zLo = gp.rp.zLoMm * 1e-3, zHi = (gp.rp.zLoMm + gp.rp.heightMm) * 1e-3;
         const RubberContact::BallSI b;   // (R enters today's delta only: the distances do not depend on it)
         const double R = b.R, nu = (ol.rb - ol.re) / ol.Lc, nv = std::sqrt(std::max(0.0, 1.0 - nu * nu)), aJ = std::acos(std::min(1.0, std::max(-1.0, nu)));
         // body-frame centres (check only: allocated at load); zTop: the grid's top less R + 2 mm (the check's: the rubber's top; the cost's: the plastic top's, brief_bat2b3)
         const auto samples = [&](const double zTop)
         {
            std::vector<V3> pts;
            const double g = R + 2e-3, x0 = -ol.rb - g, x1 = ol.Lc + ol.re + g, y1 = std::max(ol.rb, ol.re) + g, z0 = zLo - g, z1 = zTop + g;
            constexpr int nx = 48, ny = 30, nz = 14;
            for (int i = 0; i <= nx; i++)
               for (int j = 0; j <= ny; j++)
                  for (int k = 0; k <= nz; k++)
                     pts.push_back(V3(x0 + (x1 - x0) * i / nx, -y1 + 2.0 * y1 * j / ny, z0 + (z1 - z0) * k / nz));
            const double zs[7] = { zLo - R, zLo - 1e-3, zLo, 0.5 * (zLo + zHi), zHi, zHi + 1e-3, zHi + R };
            const double offs[4] = { 1e-4, 1e-3, 0.5 * R, R };
            const double dAz[5] = { -1e-3, -1e-9, 0.0, 1e-9, 1e-3 };
            for (int arc = 0; arc < 2; arc++)   // the joins: on each circle at the join azimuths +-aJ, along the outward normal there
               for (int s = 0; s < 2; s++)
                  for (const double da : dAz)
                  {
                     const double az = (s == 0 ? aJ : -aJ) + da, cx = arc == 0 ? 0.0 : ol.Lc, r = arc == 0 ? ol.rb : ol.re;
                     for (const double off : offs)
                        for (const double z : zs)
                           pts.push_back(V3(cx + (r + off) * std::cos(az), (r + off) * std::sin(az), z));
                  }
            for (int arc = 0; arc < 2; arc++)   // the arcs' rims: 8 azimuths over each arc, radius a - 1 mm, a, a + 1 mm, just above / below and R above / below
            {
               const double cx = arc == 0 ? 0.0 : ol.Lc, r = arc == 0 ? ol.rb : ol.re, a0 = arc == 0 ? aJ : -aJ, da = arc == 0 ? 6.283185307179586 - 2.0 * aJ : 2.0 * aJ;
               for (int m = 0; m < 8; m++)
               {
                  const double az = a0 + da * (m + 0.5) / 8.0;
                  for (const double dr : { -1e-3, 0.0, 1e-3 })
                     for (const double z : { zLo - R, zLo - 1e-4, zHi + 1e-4, zHi + R })
                        pts.push_back(V3(cx + (r + dr) * std::cos(az), (r + dr) * std::sin(az), z));
               }
            }
            for (int s = 0; s < 2; s++)   // the side faces' rims: 8 places along each, just off the face, at the rims' heights
               for (int m = 0; m < 8; m++)
               {
                  const V3 n(nu, s == 0 ? nv : -nv, 0.0), a = n * ol.rb, bb = V3(ol.Lc, 0.0, 0.0) + n * ol.re, p = a + (bb - a) * ((m + 0.5) / 8.0);
                  for (const double off : { -1e-3, 0.0, 1e-3 })
                     for (const double z : { zLo - R, zLo - 1e-4, zHi + 1e-4, zHi + R })
                        pts.push_back(V3(p.x + n.x * off, p.y + n.y * off, z));
               }
            return pts;
         };
         const std::vector<V3> pts = samples(zHi);
         // the cost's set reaches the plastic top: the higher of bat_top_mm and its default (FlipperSettings), so bat_top_mm 0 (no top) times the same centres as 24.5
         const double costTop = std::max(zHi, std::max(bat.set.batTopMm, FlipperSettings().batTopMm) * 1e-3);
         const std::vector<V3> costPts = samples(costTop);
         const double phis[6] = { -0.05, 0.0, 0.25 * gp.PhiStop(), 0.5 * gp.PhiStop(), gp.PhiStop(), 1.3 };
         struct Worst { double dd = 0.0, dn = 0.0; long n = 0, miss = 0, nDiff = 0, nTie = 0; V3 pd, pn; double phd = 0.0, phn = 0.0; int idd = -1, idn = -1; };
         Worst wOut, wIn, wLow;   // centres outside the solid / inside it (the rubber's band and inside the outline in plan); z < R (the ball into the playfield: brief_cuts 1, apart)
         const double phiKeep = gp.phi;
         for (const double ph : phis)
         {
            const double phiM = gp.geo.angleStart + gp.geo.dirSign * ph - M_PI / 2.0, cs = std::cos(phiM), sn = std::sin(phiM);
            for (const V3 &pb : pts)
            {
               const V3 cRel(cs * pb.x - sn * pb.y, sn * pb.x + cs * pb.y, pb.z);
               const RubberContact::Probe pr = RubberContact::ProbeSurface(gp.rp, b, ol, phiM, cRel);
               const RubberContact::Outline::Nearest nn = ol.NearestPoint(cRel.x, cRel.y, phiM);
               const bool inside = (cRel.x - nn.px) * nn.nx + (cRel.y - nn.py) * nn.ny < 0.0 && cRel.z >= zLo && cRel.z <= zHi;
               Worst &w = pb.z < R ? wLow : inside ? wIn : wOut;
               w.n++;
               double d;
               V3 n;
               int id;
               if (!TableNearest(cRel, phiM, d, n, id))
               {
                  w.miss++;
                  continue;
               }
               if (const double e = std::fabs(d - pr.dist); e > w.dd || w.idd < 0)
               {
                  w.dd = std::max(w.dd, e);
                  w.pd = pb;
                  w.phd = ph;
                  w.idd = id;
               }
               if (pr.dist > 1e-9)
               {
                  const V3 n0 = (cRel - pr.point) / pr.dist;
                  double e = (n - n0).Length();
                  if (e > 1e-9)   // a normal that differs: a tie (two pieces' nearest points apart by > 1e-9 m at the least distance, within 1e-12 m: the nearest point is not unique) or not
                  {
                     w.nDiff++;
                     double dMin = INFINITY;
                     V3 qs[16];
                     double ds[16];
                     const int N = table.feat.Count();
                     for (int i = 0; i < N && i < 16; i++)
                     {
                        V3 qi, ni;
                        int idi = -1;
                        ds[i] = INFINITY;
                        CoreSurf::NearestOne(table, i, pb, ds[i], qi, ni, idi);
                        qs[i] = qi;
                        if (idi < 0)
                           ds[i] = INFINITY;
                        dMin = std::min(dMin, ds[i]);
                     }
                     bool tie = false;
                     for (int i = 0; i < N && i < 16; i++)
                        for (int j = i + 1; j < N && j < 16; j++)
                           tie = tie || (ds[i] <= dMin + 1e-12 && ds[j] <= dMin + 1e-12 && (qs[i] - qs[j]).Length() > 1e-9);
                     if (tie)
                     {
                        w.nTie++;
                        e = 0.0;   // (the worst below is over unique nearest points)
                     }
                  }
                  if (e > w.dn || w.idn < 0)
                  {
                     w.dn = std::max(w.dn, e);
                     w.pn = pb;
                     w.phn = ph;
                     w.idn = id;
                  }
               }
            }
         }
         // the cost (brief_bat2b3): each read over every (cost centre, angle) in the same order, kReps times, interleaved by rep: 0 today's ProbeRubber, 1 ProbeSurface + normal,
         // 2 the rubber table's nearest (TableNearest), 3 the top table's nearest (FeatureNearest over topIds), 4 Probe(c) as play calls it (bat_table 1: TableNear, the nearer of
         // both tables), 5 / 6 the step's full read GroupProbe on surface 0 / 1 (no cycle list: gp.nearNow null, the table's tree; R today's ball), 7 / 8 the cycle list query
         // GroupCycleNear on surface 0 / 1 (the cycle's angle and pivot = this angle's; reach kListReach, move 0). 3, 6, 8 only with the top built (TopOn)
         constexpr int kReps = 10, kReads = 9;
         constexpr double kListReach = 2e-3;   // (the list query's reach + move, m: a ball at ~2 m/s over a 1 ms cycle with the bat at rest; its cost grows with the pieces listed)
         double tR[kReads] = {}, sink = 0.0;
         const bool topCost = TopOn();
         const long calls = (long)costPts.size() * 6 * kReps;
         const double phiCycKeep = gp.phiCyc;
         const V3 pivotCycKeep = gp.pivotCyc;
         GroupStep::NearList nlist;
         for (int rep = 0; rep < kReps; rep++)
            for (int which = 0; which < kReads; which++)
            {
               if (!topCost && (which == 3 || which == 6 || which == 8))
                  continue;
               const auto t0 = std::chrono::steady_clock::now();
               for (const double ph : phis)
               {
                  gp.phi = ph;
                  gp.phiCyc = ph;
                  gp.pivotCyc = gp.geo.pivot;
                  const double phiM = gp.geo.angleStart + gp.geo.dirSign * ph - M_PI / 2.0, cs = std::cos(phiM), sn = std::sin(phiM);
                  for (const V3 &pb : costPts)
                  {
                     const V3 cRel(cs * pb.x - sn * pb.y, sn * pb.x + cs * pb.y, pb.z), c = cRel + gp.geo.pivot;
                     switch (which)
                     {
                     case 0:
                     {
                        GroupStep::Hit h;
                        gp.ProbeRubber(c, R, nullptr, h);
                        sink += h.delta + h.n.x;
                        break;
                     }
                     case 1:
                     {
                        const RubberContact::Probe pr = RubberContact::ProbeSurface(gp.rp, b, ol, phiM, cRel);
                        const V3 n0 = pr.dist > 1e-12 ? (cRel - pr.point) / pr.dist : V3(0.0, 0.0, 1.0);
                        sink += pr.delta + n0.x;
                        break;
                     }
                     case 2:
                     {
                        double d;
                        V3 n;
                        int id;
                        TableNearest(cRel, phiM, d, n, id);
                        sink += (R - d) + n.x;
                        break;
                     }
                     case 3:
                     {
                        double d = INFINITY;
                        V3 q, nb;
                        int id = -1;
                        bool fb = false;
                        CoreSurf::FeatureNearest(top, IntoBody(cRel, phiM), INFINITY, &topIds, V3(), 0.0, d, q, nb, id, fb, true);
                        sink += (R - d) + nb.x;
                        break;
                     }
                     case 4:
                     {
                        const RubberContact::TubeProbe pr = Probe(c);
                        sink += pr.delta + pr.normal.x;
                        break;
                     }
                     case 5:
                     case 6:
                     {
                        GroupStep::Hit h;
                        GroupProbe(which - 5, c, R, nullptr, h, false);
                        sink += h.delta + h.n.x;
                        break;
                     }
                     default:
                     {
                        int n = 0;
                        GroupCycleNear(which - 7, c, R, kListReach, 0.0, nlist, n);
                        sink += (double)nlist.ids.size();
                        break;
                     }
                     }
                  }
               }
               tR[which] += std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
            }
         gp.phi = phiKeep;
         gp.phiCyc = phiCycKeep;
         gp.pivotCyc = pivotCycKeep;
         const double tRub = tR[0], tSurf = tR[1], tTab = tR[2];
         PLOGI << "Flipper " << name << ": bat table check (VPX_BAT_TABLE_CHECK): " << table.feat.Count() << " pieces, built in " << tableMs << " ms; " << pts.size() << " centres x 6 angles: outside "
               << wOut.n << " (misses " << wOut.miss << ") worst |d - today| " << wOut.dd << " m, normals differing > 1e-9 " << wOut.nDiff << " (ties " << wOut.nTie << "), worst |n - today| at a unique nearest point "
               << wOut.dn << "; inside the solid " << wIn.n << " (misses " << wIn.miss << ") worst |d| " << wIn.dd << " m, normals differing " << wIn.nDiff << " (ties " << wIn.nTie << "), worst |n| unique " << wIn.dn << "; ns per call over " << calls << " calls: ProbeRubber " << tRub / calls << ", ProbeSurface + normal " << tSurf / calls
               << ", table " << tTab / calls << " (table / ProbeRubber " << tTab / tRub << "; sink " << sink << "); apart, z < R (into the playfield, not a failure): " << wLow.n << " (misses "
               << wLow.miss << ") worst |d - today| " << wLow.dd << " m";
         const auto ns = [&](const int k) { return std::string(topCost || (k != 3 && k != 6 && k != 8) ? std::to_string(tR[k] / calls) : std::string("-")); };
         PLOGI << "Flipper " << name << ": bat read cost (VPX_BAT_TABLE_CHECK, brief_bat2b3): top " << (topCost ? "built" : "not built") << " (bat_top_mm " << bat.set.batTopMm << "), " << costPts.size()
               << " centres (grid to z " << costTop + R + 2e-3 << " m) x 6 angles x " << kReps << " reps = " << calls << " calls per read; ns per call: ProbeRubber "
               << ns(0) << ", ProbeSurface + normal " << ns(1) << ", rubber table nearest " << ns(2) << ", top table nearest " << ns(3) << ", Probe(c) " << ns(4) << ", GroupProbe sf 0 " << ns(5)
               << ", sf 1 " << ns(6) << ", CycleNear sf 0 " << ns(7) << ", sf 1 " << ns(8) << " (list reach " << kListReach << " m; sink " << sink << ")";
         for (int c = 0; c < 2; c++)
         {
            const Worst &w = c == 0 ? wOut : wIn;
            PLOGI << "Flipper " << name << ": bat table check worst " << (c == 0 ? "outside" : "inside") << ": d at body (" << w.pd.x << ", " << w.pd.y << ", " << w.pd.z << ") phi " << w.phd
                  << " piece " << w.idd << "; n at body (" << w.pn.x << ", " << w.pn.y << ", " << w.pn.z << ") phi " << w.phn << " piece " << w.idn;
         }
      }

      // the bat's angle in the outline's frame (rad from +x, counter-clockwise) and its angular velocity about +z
      double PhiMath() const { return gp.geo.angleStart + gp.geo.dirSign * gp.phi - M_PI / 2.0; }
      double OmegaZ() const { return gp.geo.dirSign * gp.omega; }
      double TipReach() const { return gp.geo.ol.Lc + gp.geo.ol.re; }
      void SetCoil(const bool on)
      {
         gp.SetCoil(on);
         idle = false;
      }
      void NudgeStart(const double dispM, const double riseS, const double fallS)
      {
         gp.pulse.Start(dispM, riseS, fallS);   // (one already running is left to finish)
         idle = false;
      }

      // ---- the moving-part interface (contactmovingpart.h) ----
      void SetBall(const RubberContact::BallSI &b) override { ball = b; }
      void SetGravity(const V3 &) override {}   // the bat turns in the playfield's plane about an axis normal to it: gravity does not turn it
      V3 Origin() const override { return pivot; }
      double Reach() const override { return TipReach(); }

      RubberContact::TubeProbe Probe(const V3 &c) const override { return TableOn() ? TableNear(c, ball.R) : ProbeNearest(c, ball.R, -1); }   // (bat_table 1: the table's, TableNear)
      // the push-out's read at any radius: the rubber's outline extruded over [zLo, zHi] (rubbercontact.h ProbeSurface), its nearest point exact at any R (R enters only delta and
      // reff). Above or below the rubber the nearest point is its top or bottom rim (no top or bottom face); a centre inside the outline reads its unsigned distance to the side.
      // One surface (every index its)
      RubberContact::TubeProbe ProbeNearest(const V3 &c, const double R, int /*surface*/) const override
      {
         const V3 &pv = gp.geo.pivot;
         const V3 cRel = c - pv;
         RubberContact::BallSI b = ball;
         b.R = R;
         const RubberContact::Probe p = RubberContact::ProbeSurface(gp.rp, b, gp.geo.ol, PhiMath(), cRel);
         RubberContact::TubeProbe pr;
         pr.point = p.point + pv;
         pr.dist = p.dist;
         pr.normal = p.dist > 1e-12 ? (cRel - p.point) / p.dist : V3(0.0, 0.0, 1.0);
         pr.delta = p.delta;
         pr.overlap = p.overlap;
         pr.reff = p.reff;
         pr.rho = 0.0;
         pr.seg = 0;
         return pr;
      }

      void SurfaceVelocity(const V3 &point, V3 &v, V3 &w) const override
      {
         const V3 &pv = gp.geo.pivot;
         const double wz = OmegaZ();
         v = V3(-wz * (point.y - pv.y) + gp.geo.vPivotX, wz * (point.x - pv.x), 0.0);
         w = V3(0.0, 0.0, wz);
      }

      // The old loop's calls: an island with a bat never goes there (GroupPart)

      // ---- the group's calls ----
      GroupStep::Part *GroupPart() override { return &gp; }
      int GroupSurfaces() const override { return TopOn() ? 2 : 1; }   // (bat step 2b: 0 the rubber, 1 the plastic top, each its own contact and state per ball; no top: the rubber only)
      void GroupProbe(const int sf, const V3 &c, const double R, const double *const trial, GroupStep::Hit &h, const bool startPressed) const override
      {
         if (TableOn())   // (bat step 2a: the table's full read, TableProbe; 2b: the surface's table)
            TableProbe(sf, c, R, trial, h, startPressed);
         else
            gp.ProbeRubber(c, R, trial, h);
      }
      // bat step 2a (bat_table 1; the hinge side's held-path hands, contacthingepart.h): the table (rho 0: the rounding is the table's own), its body frame at the trial
      // (GroupRestCentre), a body direction back to world where the bat is now (GroupRestToWorld), the columns after a held round (GroupHeldColumns: TableHit over the held set),
      // the turning frame's tag (GroupHeldWire: the held record's plane read is not taken, as a hinge's), the cycle's list (GroupCycleNear). 0: none of them (today)
      const CoreSurf::Object *GroupHeldMesh(const int sf, bool, double &rho) const override
      {
         rho = 0.0;
         return TableOn() ? &Tab(sf) : nullptr;
      }
      bool GroupRestCentre(int, const V3 &c, const double *const move, V3 &out) const override
      {
         if (!TableOn())
            return false;
         out = IntoBody(c - TrialPivot(move), TrialAngle(move));
         return true;
      }
      V3 GroupRestToWorld(int, const V3 &v) const override { return TableOn() ? ToWorldAt(v, TrialAngle(nullptr)) : v; }
      void GroupHeldColumns(const int sf, const V3 &cr, const double *const trial, const RubberContact::TubeProbe &pr, const std::vector<RubberContact::TubeProbe> &plist, const double R,
                            GroupStep::Hit &h, const std::vector<int> &held) const override
      {
         TableHit(Tab(sf), cr, TrialAngle(trial), pr, plist, R, h, &held, true);
      }
      bool GroupHeldWire(int) const override { return TableOn(); }
      // entries_one_place (piece S2): the surface's step-start entries from the Hit: TableHit's entry code (PartStepEntries in the bat's frame at the trial's angle and pivot,
      // column 0 the turn about body z) from the Hit's pieces and the read's passes and seg (rs, seg) over ids (held: a held set); a marked surface builds none. bat_table 0: none here
      int GroupTableStartEntries(const int sf, const V3 &c, const double *const trial, const double R, const int seg, const RubberContact::RidgeStart &rs,
                                 const std::vector<int> *const ids, const bool held, GroupStep::Hit &h) const override
      {
         if (!TableOn())
            return 0;
         const CoreSurf::Object &o = Tab(sf);
         h.ne = 0;
         if (CoreSurf::OutwardSkip(o))
            return -1;
         const double phiM = TrialAngle(trial), cs = std::cos(phiM), sn = std::sin(phiM);
         const V3 cb = IntoBody(c - TrialPivot(trial), phiM);
         PartStepEntries(o, R, cb, seg, rs, ids, held, PartFrame { V3(cs, sn, 0.0), V3(-sn, cs, 0.0), V3(0.0, 0.0, 1.0), V3(), V3(0.0, 0.0, gp.geo.dirSign) }, h);
         return 3;
      }
      // the cycle's list (as a slide's, droptargetsimple.h): the body-frame centre at the cycle's start (the angle and pivot CycleTurn kept, BatGroup::Part phiCyc, pivotCyc), the
      // radius r = R + reach + move (move: the bat's surface move bound this cycle at c, SurfaceContact::lbMove = EnergyMove: its turn's chord and the pivot's slide), the table's
      // pieces within r (FeatureList, the one list query)
      bool GroupCycleNear(const int sf, const V3 &c, const double R, const double reach, const double move, GroupStep::NearList &list, int &n) const override
      {
         if (!TableOn())
            return false;
         const CoreSurf::Object &o = Tab(sf);
         list.c0 = IntoBody(c - gp.pivotCyc, gp.geo.angleStart + gp.geo.dirSign * gp.phiCyc - FlipperModel::PI / 2.0);
         list.r = R + reach + move;
         CoreSurf::FeatureList(o, list.c0, list.r, list.ids);
         n = o.feat.Count();
         return true;
      }
      int GroupSurfaceKind(const int sf) const override { return sf == 1 ? 0 : 3; }   // (local_hit build 5 counters: a flipper's rubber; the plastic top: other)
      double GroupPathMotion(int, const V3 &P, const double dLen, const double R, const double *const trial) const override { return gp.PathMotion(P, dLen, R, trial); }
      // (group A: its bounding radius about the pivot; with the plastic top, the larger of the rubber's and the top's: the top is higher, set in)
      double RegionDist(const V3 &c) const override { return TopOn() ? std::min(gp.RegionDist(c), (c - gp.geo.pivot).Length() - topReach) : gp.RegionDist(c); }
      const RubberContact::RubberParams *GroupLaw(const int sf, double &layerM) const override
      {
         if (sf == 1)   // (the plastic top: the 'plastic' row, a hard surface: no layer)
         {
            layerM = 0.0;
            return &topMat;
         }
         layerM = gp.layerM;
         return &gp.rp;
      }
      void CycleBegin() override { idle = false; }
      // the one rest rule (GroupStep::RestWatch), as every part: driven while its coil or the pivot's pulse is on; the bat (at its tip) and the plunger still, and both windings' currents
      // died away (fractions of the held coil's current: full scale 1)
      bool Sleeping() const override { return idle; }
      GroupStep::RestWatch *Rest() override { return &rest; }
      GroupStep::RestWatch::Pose RestPose() const override { return GroupStep::RestWatch::Pose().Add(gp.phi, TipReach()).Add(gp.xp, 1.0).State(gp.iHigh, 1.0).State(gp.iLow, 1.0); }
      bool AtRest() const override
      {
         if (gp.solenoid || gp.pulse.active)
            return false;
         return idle || rest.Rests(RestPose(), RestSpeed());
      }
      void TouchBegan(int, const int ballIndex, int, const double vn, const V3 &) override { events.push_back({ Event::Hit, ballIndex, std::max(0.0, vn) }); }   // (the engine's touch: the release gap is its hysteresis)

      // A bat no ball is near: the same group with no balls, asleep while nothing changes (a part at rest sleeps, ModelStandards 3c: the coil unchanged, the state the same over a whole cycle)
      int AdvanceAlone(double dt) override
      {
         if (dt <= 0.0)
            return 0;
         if (idle && !gp.solenoid && !gp.pulse.active)   // (asleep only with the coil off: its coil or a pulse wakes it)
            return 0;
         const bool was = idle;
         const int steps = GroupStep::AloneCycle(gp, dt, bookMs, 3, failedSteps, aloneSteps, energySteps);
         idle = rest.Step(RestPose(), RestSpeed(), gp.solenoid || gp.pulse.active, restTouched, dt);
         GroupStep::RestWatch::Book(3, was, idle);
         return steps;
      }

      // the energy reach (design_reach.md section 1): the bat turns about the vertical axis through its pivot by at most EnergyReach(|omega|, E, I, CoilAlphaBound) (the coil and the
      // spring as the drive, their present state holds for the cycle), at most pi; a point c moves relative to it by the chord at c's distance from that axis, plus the pivot's own
      // slide |vPivotX| T (given). The turn is bounded by the energy (EnergyMove), not clamped at the stops; work: as EnergyMove
      double CycleRegionDist(const V3 &c, const double T, double) const override { return RegionDist(c) - std::fabs(gp.geo.vPivotX) * T; }   // (the energy reach: its bounding radius about the pivot at any angle, the pivot's slide off)
      // the energy reach, the coil law (runs/2026-11-14-reach-p1b/brief_coil.md item 2): a winding's current cannot jump: over T, i <= min(i0 + (V / L) T, V / R), as a
      // fraction of V / R: i0 + (R / L) T, L its smallest (the plunger farthest out, at rest). The solenoid changes only between cycles: on, both windings rise from their present
      // currents; off, they only decay from their present currents (just switched off, the hold winding carries the series loop's current, which it already holds: no swap).
      // The force at those currents with the plunger closed (the largest gap factor, 1), at the longest lever; with the coil on and the plunger at its stop, the stop takes the push
      bool Parked() const { return gp.solenoid && gp.xp <= bat.der.xMin * 1e-3; }   // coil on, the plunger at its stop (BatGroup pins xp at xMin in metres: the test holds at equality)
      double CoilAlphaBound(const double T) const
      {
         const FlipperSettings &s = bat.set;
         const FlipperDerived &p = bat.der;
         const double inertia = std::max(p.iFlipper, 1e-9);
         if (Parked())
            return springMax / inertia;
         double iP = gp.iHigh, iH = gp.iLow;
         if (gp.solenoid)
         {
            const double fracOut = std::max((p.xRest - p.xMin) / s.bobbinMm, 0.0);
            const double lP = (p.aP + p.bP / (fracOut + s.x0P)) * 1e-3, lH = (p.aH + p.bH / (fracOut + s.x0H)) * 1e-3;
            iP = std::min(iP + s.rP / std::max(lP, 1e-9) * T, std::max(iP, 1.0));
            iH = s.single ? 0.0 : std::min(iH + s.rH / std::max(lH, 1e-9) * T, std::max(iH, 1.0));
         }
         const double fCoil = p.strengthP * iP * iP + p.strengthH * iH * iH;
         return (fCoil * leverMax + springMax) / inertia;
      }
      // the energy its drives can supply over T (the law: a part's work over a cycle is at most its kinetic energy plus this), J: the coil's field energy now
      // 1/2 (L_P i_P^2 + L_H i_H^2) (amperes, L at its largest: the plunger closed) plus, the coil on, the supply's V^2 (1/R_P + 1/R_H) T, plus the return spring's stored energy
      // (its largest torque x the larger of the stroke and the turn from rest). Parked (coil on at its stop): the stop takes the coil, the spring only
      double DriveEnergy(const double T) const { return CoilEnergy(T) + springMax * std::max(gp.PhiStop(), std::fabs(gp.phi)); }
      // the coils' part of it: the field energy now and the supply's over T (0 parked: the stop takes the coil)
      double CoilEnergy(const double T) const
      {
         if (Parked())
            return 0.0;
         const FlipperSettings &s = bat.set;
         const FlipperDerived &p = bat.der;
         const double lP = (p.aP + p.bP / s.x0P) * 1e-3, lH = s.single ? 0.0 : (p.aH + p.bH / s.x0H) * 1e-3;
         const double aP = gp.iHigh * s.vSupply / s.rP, aH = s.single ? 0.0 : gp.iLow * s.vSupply / s.rH;
         const double supply = gp.solenoid ? s.vSupply * s.vSupply * (1.0 / s.rP + (s.single ? 0.0 : 1.0 / s.rH)) * T : 0.0;
         return 0.5 * (lP * aP * aP + lH * aH * aH) + supply;
      }
      // the energy reach (design_reach.md section 1): the turn EnergyReach(|omega|, E, I, CoilAlphaBound), and at most the turn a bat with all its energy (its kinetic energy, the feed and
      // DriveEnergy) as speed makes in T: sqrt(w0^2 + 2 (E + D) / I) T (not clamped at the stops: past them the stops' own law only shortens it). work: 1/2 I w0^2 + the drives' work
      // over the turn, at most DriveEnergy
      double EnergyMove(const V3 &c, const double E, const double T, double *const work) const override
      {
         const double inertia = std::max(bat.der.iFlipper, 1e-9), alpha = CoilAlphaBound(T), w0 = std::fabs(gp.omega), D = DriveEnergy(T);
         const double dphi = DriveCappedReach(w0, E, inertia, alpha, D, T);
         if (work != nullptr)
            *work = 0.5 * inertia * w0 * w0 + std::min(inertia * alpha * dphi, D);
         const V3 &pv = gp.geo.pivot;
         const double rho = std::hypot(c.x - pv.x, c.y - pv.y);
         return 2.0 * rho * std::sin(0.5 * std::min(dphi, GroupStep::kPi)) + std::fabs(gp.geo.vPivotX) * T;
      }

      // the one-pass bound (EnergyCap, AGREED items 4b, 6): its energy in the book now (BatGroup::Part::Energy: kinetic + the return spring + the rest stop + the link) less the rest
      // stop's squash now (squashJ holds it, StopSquashJ) and less the least of the return spring and rest stop together (RestFloorJ: on the stop, where preload and squash balance),
      // + the coils (CoilEnergy). With squashJ added by the caller: kinetic + stored now above its least. At rest it is -squash now (the caller's squashJ makes it 0)
      double EnergyCap(const double T, double &, double &) const override { return gp.Energy(nullptr, 0) - gp.StopSquashJ() - gp.RestFloorJ() + CoilEnergy(T); }
      std::string StateNote() const override { return "phi " + std::to_string(gp.phi) + " rad, omega " + std::to_string(gp.omega) + " rad/s, coil " + (gp.solenoid ? "on" : "off"); }

   private:
      double RestSpeed() const { return std::fabs(gp.omega) * TipReach() + std::fabs(gp.vp) + std::fabs(gp.geo.vPivotX); }   // the bat's and plunger's surface speed bound, m/s
   };
}
