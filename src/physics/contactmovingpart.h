// license:GPLv3+
//
// A moving part of the contact system: the engine-facing interface of anything that has its own bodies and surfaces, is stepped inside the islands of the balls that touch it, and
// raises its own events. Gates and spinners (HingeModel::Engine, contacthingepart.h) and the jet bumper (JetBumper::EnginePart, contactbumperpart.h) implement it; the contact system
// (contactsystem.cpp) and the host (ContactPartHost, contactparthost.h) know only this interface. The turntable disc (DiscModel::Engine, contactdiscpart.h) implements it too. A new part (a kicker door, a drop target, a plunger) implements it and nothing else changes.
//
// What the engine does with a part, in the order of a physics cycle:
//   SetGravity       the gravity the part feels (gravity minus the cabinet acceleration, so a nudge acts on it), once per cycle
//   Probe            where is the nearest surface of the part to a ball (distance, normal, curvature): engagement, release, the arrival-time rule
//   AdvanceAlone     a cycle with no ball near: the part moves by itself (a part at rest sleeps)
//   events           what happened (Hit, switch closed / opened, stops, spins), in order; the host fires them on the table part after the step
// Pure SI maths with no VPX types: the same code runs in the offline tests.

#pragma once

#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "physics/rubbercontact.h"
#include "physics/contactsurface.h"
#include "physics/groupstep.h"
#include "physics/coresurfaces.h"
#include "physics/contactsettings.h"
#include <memory>
#include "physics/partrecords.h"

// The per-patch target probe (P3b piece 1, to-do 1.33; runs/2026-11-23-targets-patch): a mesh that translates along one unit axis a by s (a drop target's z, a stand-up's travel),
// probed in the mesh's rest frame: the ball's centre moved by -s a and the fixed mesh probed there. A pressed place: the shared static mesh path (BarsTriangles), so every pressed
// place of a non-convex mesh pushes (the merged contact over its patches, the level form's peaks for the per-peak slope). Nothing pressed (or no face links): the nearest face
// (ProbeTriangles over every face), its true gap and normal, which approach, arrival and the touch prediction read. A pure translation leaves the normal as it is: one column, the
// depth's slope along s is n . a (times Hit::grad, the group's rule), the point's speed a per unit rate, no spin. Links and folds built once at load (RubberContact::LinkFaces). Pure SI
// The per-patch friction: a pressed probe's patch list (plist, the probe's BarsTriangles / BarsTube patchesOut) and each patch's pieces (RubberContact::PatchPieces) into the hit (npat, pat,
// npc, pc, pd). One copy: the static surfaces (ContactSystem's SurfaceShape::ProbeSeg) and the translating mesh (SlideMesh::Probe)
inline void HitPatches(const std::vector<RubberContact::TubeProbe> &plist, GroupStep::Hit &h)
{
   const RubberContact::PatchPieceList &pl = RubberContact::PatchPieces();
   const bool withIds = pl.off.size() == plist.size() + 1;   // (a path that names no pieces: the patches carry none)
   h.npat = (int)plist.size();
   h.pat.Fit(h.npat);
   h.npc = withIds ? (int)pl.id.size() : 0;
   h.pc.Fit(h.npc);
   h.pd.Fit(h.npc);
   const bool withPd = pl.pd.size() == pl.id.size();   // (the level form stiffness: each piece's data; a path without it: none, depth -1)
   for (int j = 0; j < h.npc; j++)
   {
      h.pc[j] = pl.id[j];
      h.pd[j] = withPd ? pl.pd[j] : RubberContact::PieceData();
   }
   for (int j = 0; j < h.npat; j++)
   {
      GroupStep::HitPatch &q = h.pat[j];
      const RubberContact::TubeProbe &t = plist[j];
      q.d = t.overlap ? t.delta : -1.0;
      q.n = t.normal;
      q.grad = t.grad;
      q.p0 = withIds ? pl.off[j] : 0;
      q.pn = withIds ? pl.off[j + 1] - pl.off[j] : 0;
      const bool withGeo = withIds && pl.geo.size() == plist.size();
      q.gk = withGeo ? pl.geo[j].kind : 0;
      q.ga = withGeo ? pl.geo[j].a : GroupStep::V3();
      q.gb = withGeo ? pl.geo[j].b : GroupStep::V3();
      q.gc = withGeo ? pl.geo[j].cur : nullptr;
      q.ktW = t.ktW;   // (ring contact R5: a ring node's line grip and its span's total; 0 every other patch)
      q.ktS = t.ktS;
      q.ktG = t.ktG;   // (brief_ring2 S3: the thread-local KtGrads index; GroupStep::OwnTake moves it into the hit's own store)
   }
}

struct SlideMesh
{
   using V3 = RubberContact::V3;
   // The per-patch friction (P3b piece 2): a pressed probe also writes its patch list (Hit::npat, pat, pc, pd), so the group step takes the target's friction per patch group. Its
   // geometry (HitPatch ga, gb; PieceData's points) is in the mesh's rest frame, as the probe's centre cr = c - s a: the group step hands its consumers (FrictionGroups' plane,
   // BLinGroup's piece depths, the link windows) the ball's centres in the same frame (GroupStep::Shape::RestCentre).
   std::vector<RubberContact::SurfaceTri> tris;    // the mesh at its rest pose (world, m)
   std::vector<std::array<int, 3>> vid;            // per face: its welded vertex ids (the static weld rule, RubberSurface::Add)
   std::vector<std::array<int, 3>> nb;             // per face: the face across each edge, -1 none (LinkFaces)
   std::vector<std::array<int8_t, 3>> fold;        // per face: each shared edge's fold (LinkFaces)
   std::vector<V3> lo, hi;                         // per face: its box (the near pass)
   std::vector<int> all;                           // every face (ProbeTriangles' list)
   V3 a;                                           // the translation axis, unit
   V3 nFar;                                        // the normal written with no face at all (as the target's own probe did)
   double edgeRho = 1e-3;                          // the mesh edges' radius for the contact, m
   int kind = 0;                                   // step 2b: its part kind for the no-list counter (CoreSurf::g_slideNoList): 0 stand-up, 1 drop target
   // surface bundle E (piece 6, as the part is built): the mesh read by its features as a static mesh is (coresurfaces.h), its own object
   // and feature tree built once here (no ball list); null: today's triangle read
   std::shared_ptr<CoreSurf::Object> feat;

   void Build(const std::vector<RubberContact::SurfaceTri> &faces, const std::vector<std::array<int, 3>> &ids, const V3 &axis, const V3 &farNormal, const double edgeRhoM)
   {
      tris = faces;
      vid = ids;
      a = axis / axis.Length();
      nFar = farNormal;
      edgeRho = edgeRhoM;
      all.resize(tris.size());
      for (size_t i = 0; i < tris.size(); i++)
         all[i] = (int)i;
      if (vid.size() == tris.size())
         RubberContact::LinkFaces(tris, vid, nb, fold);
      feat.reset();
      if (vid.size() == tris.size() && !tris.empty())   // surface bundle E
      {
         feat = std::make_shared<CoreSurf::Object>();
         CoreSurf::BuildOwnObject(*feat, "translating mesh", tris, vid);
         if (!feat->feat.links.built)
            feat.reset();
      }
      lo.resize(tris.size());
      hi.resize(tris.size());
      for (size_t i = 0; i < tris.size(); i++)
      {
         const RubberContact::SurfaceTri &t = tris[i];
         lo[i] = V3(std::min({ t.a.x, t.b.x, t.c.x }), std::min({ t.a.y, t.b.y, t.c.y }), std::min({ t.a.z, t.b.z, t.c.z }));
         hi[i] = V3(std::max({ t.a.x, t.b.x, t.c.x }), std::max({ t.a.y, t.b.y, t.c.y }), std::max({ t.a.z, t.b.z, t.c.z }));
      }
   }

   // The probe at shift s. Near pass: the faces whose box is within R + edgeRho of the shifted centre cr. Exact: BarsTriangles reads only faces within R of the centre (kind 0 and
   // plane distance below R - zero, zero 0 here: the static path passes it only its near pass, contactsurfacehost.cpp ProbePatches); every point of a face lies in its box, so a face
   // left out is farther than R + edgeRho from cr. Pressed: the merged answer, the level form's peaks always (Hit::np, pk: the solver's per-peak slope)
   void Probe(const V3 &c, const double R, const double s, GroupStep::Hit &h, const bool startPressed, const GroupStep::NearList *const list = nullptr) const   // (startPressed: the end read of a contact pressing at its step's start, StaticSurfaceDesign 11.3 rule c; FeatureProbe's)
   {
      const V3 cr = c - a * s;
      if (feat != nullptr)   // surface bundle E: the static feature read at cr (FeatureRead / FeatureNearest through the static path's adapter), the object's own tree
      {
         RubberContact::BallSI b;
         b.R = R;
         RubberContact::PeakTerms().clear();
         thread_local std::vector<RubberContact::TubeProbe> fplist;
         RubberContact::PatchPieces().Clear();
         // step 2b: the ball's per-cycle list (GroupCycleNear) where it is complete for R at cr (ListReach::Complete), else the object's tree; no list: the tree, counted
         const bool useList = list != nullptr && list->r >= 0.0 && list->Complete(cr, R);
         if (list == nullptr)
            CoreSurf::g_slideNoList[kind].fetch_add(1, std::memory_order_relaxed);
         const RubberContact::TubeProbe pr = useList ? CoreSurf::FeatureProbeShared(*feat, b, cr, edgeRho, &fplist, startPressed, &list->ids, list->c0, list->r) : CoreSurf::FeatureProbeShared(*feat, b, cr, edgeRho, &fplist, startPressed);
         if (pr.overlap)
         {
            PressedOf(pr, fplist, R, h);
            if (h.np == 0)
               h.one = RubberContact::OnePeak();   // (as ContactSystem's static read: the one peak's r, t, k2')
            GroupStep::OwnTake(h);   // (ring contact: own Hessians into the hit's store; a translating mesh has no rims: none)
            return;
         }
         NearestOf(pr, R, h);
         return;
      }
      if (nb.size() == tris.size())
      {
         const double reach = R + edgeRho, reach2 = reach * reach;
         thread_local std::vector<int> cand;   // (capacity reused: no allocation in the probe)
         cand.clear();
         for (int i = 0; i < (int)tris.size(); i++)
         {
            const double dx = std::max({ lo[i].x - cr.x, 0.0, cr.x - hi[i].x }), dy = std::max({ lo[i].y - cr.y, 0.0, cr.y - hi[i].y }),
                         dz = std::max({ lo[i].z - cr.z, 0.0, cr.z - hi[i].z });
            if (dx * dx + dy * dy + dz * dz <= reach2)
               cand.push_back(i);
         }
         if (!cand.empty())
         {
            RubberContact::BallSI b;
            b.R = R;
            RubberContact::PeakTerms().clear();
            thread_local std::vector<RubberContact::TubeProbe> plist;   // (the patch list; capacity reused)
            RubberContact::PatchPieces().Clear();   // (as the static ProbePatches: a path that writes no pieces leaves the list short; HitPatches checks)
            const RubberContact::TubeProbe pr = RubberContact::BarsTriangles(b, tris, vid, nb, cand, edgeRho, cr, nullptr, &fold, &plist);
            if (pr.seg >= 0 && pr.overlap)
            {
               PressedOf(pr, plist, R, h);
               if (h.np <= 1 && GroupStep::PeakSlopeCheckEnv())
                  CheckOnePeak(cr, R, h);
               return;
            }
         }
      }
      Nearest(cr, R, h);
   }
   // compact_contact, the held read for a slide mesh (brief_heldC, user 2026-12-11): the static held read (CoreSurf::HeldSetReach, FeatureReadHeld) at the rest-frame centre
   // cr = c - s a, one path with the fixed meshes'. HeldSet: every listed feature within R + reach of the list's rest-frame centre c0 (the part's cycle list: reach its
   // margin less R, the part's own slide move in the cycle included, GroupCycleNear); the list's length, -1 none (no feature object, or a groove or curve in reach).
   // HeldRead: Probe's pressed answer at shift s over the held features alone (the column PressedOf writes, unchanged); false: no held feature presses at cr
   int HeldSet(const V3 &c0, const double R, const double reach, const std::vector<int> &ids, std::vector<int> &held) const
   {
      held.clear();
      if (feat == nullptr || !CoreSurf::HeldSetReach(*feat, c0, R, reach, &ids, held))
         return -1;
      return (int)ids.size();
   }
   bool HeldRead(const V3 &c, const double R, const double s, const std::vector<int> &held, GroupStep::Hit &h) const
   {
      if (feat == nullptr)
         return false;
      const V3 cr = c - a * s;
      RubberContact::BallSI b;
      b.R = R;
      RubberContact::PeakTerms().clear();
      thread_local std::vector<RubberContact::TubeProbe> fplist;
      RubberContact::PatchPieces().Clear();
      const RubberContact::TubeProbe pr = CoreSurf::FeatureProbeHeldShared(*feat, b, cr, edgeRho, held, fplist);
      if (!pr.overlap)
         return false;
      PressedOf(pr, fplist, R, h);
      if (h.np == 0)
         h.one = RubberContact::OnePeak();   // (as Probe's)
      GroupStep::OwnTake(h);
      return true;
   }
   // a pressed answer's fill (the triangle read and the feature read, one copy): its patches (rest-frame geometry), the merged answer, the move's column n . a, the level form's peaks
   void PressedOf(const RubberContact::TubeProbe &pr, const std::vector<RubberContact::TubeProbe> &plist, const double R, GroupStep::Hit &h) const
   {
      h.nc = 1;
      HitPatches(plist, h);   // (rest-frame geometry)
      h.delta = pr.delta;
      h.n = pr.normal;
      h.grad = pr.grad;
      h.reff = pr.reff > 0.0 ? pr.reff : R;
      h.curvDist = pr.reff > 0.0 && pr.reff < 0.999 * R ? pr.dist : 0.0;   // (as the fixed mesh: an edge the ball rolls round)
      h.c[0].Set(0, pr.normal.Dot(a), a, V3());
      const std::vector<RubberContact::PeakTerm> &pt = RubberContact::PeakTerms();   // (as ContactSystem's ProbeSeg for a static surface)
      h.np = (int)pt.size();
      h.pk.Fit(h.np);
      for (int j = 0; j < h.np; j++)
         h.pk[j] = pt[j];
   }

   // The link windows (rule T, P3b piece 3) on the relative segment: c0r -> c1r the ball's centre in the rest frame at the step's start and end (GroupStep::Shape::RestCentre; a straight
   // segment, the part's move uniform over the step: runs/2026-11-23-targets-patch report.md Q2). The shared mesh kit (RubberContact::LinkWindowsMesh) on the faces whose box is within
   // R + |c1r - c0r| / 2 of the segment's middle: exact (an edge point within R of a point of the segment is within R + half its length of the middle; the box holds the face), reach R
   // (no zero, as the probe). Window times are fractions of the step: no shift back. Scratch per thread
   void LinkWindows(const V3 &c0r, const V3 &c1r, const double R, std::vector<RubberContact::LinkWindow> &out) const
   {
      out.clear();
      if (feat != nullptr)   // surface bundle E: the static path's feature windows (one copy), the object's own features
      {
         if (R > 0.0)
            CoreSurf::FeatureLinkWindowsShared(*feat, c0r, c1r, R, out);
         return;
      }
      if (nb.size() != tris.size() || R <= 0.0)
         return;
      const V3 mid = (c0r + c1r) * 0.5;
      const double reach = R + 0.5 * (c1r - c0r).Length(), reach2 = reach * reach;
      thread_local std::vector<int> cand;
      cand.clear();
      for (int i = 0; i < (int)tris.size(); i++)
      {
         const double dx = std::max({ lo[i].x - mid.x, 0.0, mid.x - hi[i].x }), dy = std::max({ lo[i].y - mid.y, 0.0, mid.y - hi[i].y }),
                      dz = std::max({ lo[i].z - mid.z, 0.0, mid.z - hi[i].z });
         if (dx * dx + dy * dy + dz * dz <= reach2)
            cand.push_back(i);
      }
      RubberContact::LinkWindowsMesh(tris, nb, cand, c0r, c1r, R, out);
   }

   // Today's target probe (one copy): the nearest face over every face at cr
   void Nearest(const V3 &cr, const double R, GroupStep::Hit &h, const GroupStep::NearList *const list = nullptr) const
   {
      RubberContact::BallSI b;
      b.R = R;
      if (feat != nullptr)   // surface split (brief_near): the nearest feature's distance and normal at cr, the fixed mesh's one copy (not the contact read's merged depth)
      {
         RubberContact::PeakTerms().clear();
         if (list == nullptr || list->r < 0.0)   // (step 2b: no per-ball list: its own tree, counted)
         {
            CoreSurf::g_slideNoList[kind].fetch_add(1, std::memory_order_relaxed);
            NearestOf(CoreSurf::FeatureNearestProbe(*feat, b, cr, edgeRho, nullptr, V3(), 0.0), R, h);   // (brief_radius: exact within R as passed, its own tree)
         }
         else   // (step 2b: the list where complete for R at cr (ListReach::Complete); else the tree: FeatureNearestProbe's own rule)
            NearestOf(CoreSurf::FeatureNearestProbe(*feat, b, cr, edgeRho, &list->ids, list->c0, list->r), R, h);
         return;
      }
      NearestOf(RubberContact::ProbeTriangles(b, tris, all, edgeRho, cr), R, h);
   }
   // the answer as Nearest writes it: no patches; nothing found: the far normal, and no depth (-1 m) only for a read with no feature object to ask (the triangle path's seg -1, no
   // distance); a feature read's 'clear by at least rho' (FeatureProbe: seg -1, dist = rho finite) is the bound it is, delta = R - rho (the gap is at least rho - R; brief_bound.md)
   void NearestOf(const RubberContact::TubeProbe &pr, const double R, GroupStep::Hit &h) const
   {
      h.gapFloor = pr.gapFloor;   // (a feature read's list room: its gap's floor, for the far tests, as ContactSystem's static read)
      h.nc = 1;
      h.npat = 0;   // (nothing pressed: no patches)
      h.npc = 0;
      if (pr.seg < 0)
      {
         h.delta = feat != nullptr && pr.dist > 0.0 && std::isfinite(pr.dist) ? R - pr.dist : -1.0;
         h.n = nFar;
         h.reff = R;
         h.curvDist = 0.0;
         h.grad = 1.0;
         h.c[0].Set(0, -1.0, a, V3());
         return;
      }
      h.delta = pr.delta;
      h.n = pr.normal;
      h.grad = pr.grad;
      h.reff = pr.reff > 0.0 ? pr.reff : R;
      h.curvDist = pr.reff > 0.0 && pr.reff < 0.999 * R ? pr.dist : 0.0;   // (as the fixed mesh: an edge the ball rolls round)
      h.c[0].Set(0, pr.normal.Dot(a), a, V3());
   }

   // check mode (VPX_PATCH_CHECK=1, diagnostics only; no result changes): a pressed answer with one peak or none against today's nearest face at the same cr. Mismatch: delta off by
   // more than 1e-12 R, a normal component or grad by more than 1e-12, reff by more than 1e-12 R. Running totals at 1, 2, 4, ... calls and mismatches, the first 5 mismatches' values
   void CheckOnePeak(const V3 &cr, const double R, const GroupStep::Hit &h) const
   {
      static std::atomic<long long> nChk { 0 }, nBad { 0 };
      GroupStep::Hit t;
      Nearest(cr, R, t);
      const bool bad = std::abs(h.delta - t.delta) > 1e-12 * R || std::abs(h.n.x - t.n.x) > 1e-12 || std::abs(h.n.y - t.n.y) > 1e-12 || std::abs(h.n.z - t.n.z) > 1e-12
                    || std::abs(h.grad - t.grad) > 1e-12 || std::abs(h.reff - t.reff) > 1e-12 * R;
      const long long c = ++nChk, b = bad ? ++nBad : nBad.load();
      if ((c & (c - 1)) == 0)
         PLOGI << "target_patches check: " << c << " pressed probes with one peak or none, " << b << " not today's nearest face";
      if (bad && b <= 5)
         PLOGI << "target_patches check miss " << b << ": delta " << h.delta * 1e6 << " / " << t.delta * 1e6 << " um, n (" << h.n.x << ", " << h.n.y << ", " << h.n.z << ") / ("
               << t.n.x << ", " << t.n.y << ", " << t.n.z << "), grad " << h.grad << " / " << t.grad << ", reff " << h.reff * 1e3 << " / " << t.reff * 1e3 << " mm";
   }
};

// What the engine keeps of every moving part between its calls (PartRecords: part of its state)
struct MovingPartState
{
   double steppedS = 0.0;           // how long the contact system stepped the part with its balls in this cycle (s); the host advances it alone for the rest
   bool steppedThisCycle = false;   // the contact system stepped the part with the balls of an island this cycle (the host's own advance skips it once)
   double eOwnJ = -1.0;             // energy skip test: what it can hold this cycle before a ball touches it (its kinetic energy and drive work, EnergyMove with no feed, plus squashJ), J; -1 = not set (ContactSystem ReachEnergy)
   double squashJ = 0.0;            // the energy reach: what its contacts hold at the cycle's end, J: each ball-part contact's stored energy by the contact law and its compliant stops' squash (GroupStep::Part::StopSquashJ); fed to the balls that can reach it (ContactSystem ReachEnergy)
   bool restTouched = false;        // a ball asleep in a pile touches it (the engine's pile sleep): the part does not sleep while one does (GroupStep::RestWatch)
};

class ContactMovingPart : public PartRecords, public MovingPartState
{
public:
   using V3 = RubberContact::V3;

   struct Event
   {
      enum Kind { Hit, SwitchClosed, SwitchOpened, LimitEOS, LimitBOS, Spin, BandHit, SlingFire, Dropped, Raised } kind;   // (Dropped, Raised: a drop target, droptargetsimple.h)
      int ball = -1;        // Hit, BandHit: the ball's index as the owner numbers them (a drop target's Hit: the ball's own id, Ball::m_id); a band's SwitchClosed / SwitchOpened: the blade's index
      double value = 0.0;   // Hit: normal approach speed (m/s); Limit: angular speed (deg/s); BandHit: the cord's largest deflection under the ball (m); SlingFire: 1 = the script's trigger
   };

   // A saved copy of a part's dynamic state, for rewinding an island (docs/unified-physics/archive/UnifiedContactDesign.txt section 11, point 2): plain bytes, no allocation. Its state records (PartRecords)
   // and its group part's, whole: the values that change while it runs, not its settings or shape.
   struct State
   {
      alignas(8) unsigned char bytes[2048];
      size_t used = 0;
   };

   std::vector<Event> events;

   ContactMovingPart()
   {
      KeepState<MovingPartState>(this);
      KeepQueue(&events);
   }
   virtual ~ContactMovingPart() = default;

   virtual void SetBall(const RubberContact::BallSI &b) = 0;   // the ball of the present call (balls may differ in size and mass)
   virtual void SetGravity(const V3 &g) = 0;
   virtual V3 Origin() const = 0;                              // the part's reference point (world, m): the host's box and the log
   virtual double Reach() const = 0;                           // the swept reach about it (m)
   virtual double MotionRange() const { return 2.0 * Reach(); }   // the farthest any point of its surface can move from where it is, over its whole range of motion (m); every moving point is within Reach of Origin
   virtual RubberContact::TubeProbe Probe(const V3 &c) const = 0;
   // the push-out's read (ContactPartHost::ProbeNearest, contactsystem PushOut; ReadsDesign 1): the true gap g from c to the part's nearest surface where it is now, for a ball of
   // radius R, at any R (the push-out reads at R + its reach): delta = R - g, the normal at the nearest point toward the ball. A distance, never a sum over pressed pieces (a hinge
   // part's union, a mesh's merged patches); the part's state (its ball) is not touched, so the solver's reads are unchanged. Each part its own geometry
   virtual RubberContact::TubeProbe ProbeNearest(const V3 &c, double R) const = 0;
   virtual bool ProbeOff() const { return false; }   // reads piece 4: Probe answers 'no surface' (a part off or not solid: an infinite gap) without reading
   virtual void SurfaceVelocity(const V3 &point, V3 &v, V3 &w) const = 0;
   virtual int AdvanceAlone(double dt) = 0;
   // Save the dynamic state / put it back exactly: its records and its group part's, copied whole (one shared code for every part). Restoring cuts each event queue back to what it held at the save
   // (the replay makes the later ones again) and rebuilds what is derived from the state.
   void SaveState(State &out)
   {
      GroupStep::Part *const g = GroupPart();
      const size_t a = StateBytes(), b = g != nullptr ? g->StateBytes() : 0;
      assert(a + b <= sizeof out.bytes);
      SaveRecords(out.bytes);
      if (g != nullptr)
         g->SaveRecords(out.bytes + a);
      out.used = a + b;
   }
   void RestoreState(const State &in)
   {
      GroupStep::Part *const g = GroupPart();
      RestoreRecords(in.bytes);
      if (g != nullptr)
      {
         g->RestoreRecords(in.bytes + StateBytes());
         g->AfterRestore();
      }
   }
   // the energy reach (design_reach.md sections 1, 4b; rubbercontact.h EnergyReach): the most any point of the part's surface can move relative to a point c over a cycle of T
   // seconds (m), its turn or travel bounded by energy: its own motion, its drives (gravity, springs, blades, cams, coil) and E, the kinetic energy (J) of the balls that can reach it
   // this cycle. work (if not null): what the part can hand to the balls in the cycle beyond E, its kinetic energy now plus its drives' work over that move (J). Each part its own law
   virtual double EnergyMove(const V3 &c, double E, double T, double *work) const = 0;
   // the one-pass energy bound (runs/2026-11-20-energy-bound/design.md, AGREED 2026-11-20 items 1-6, 4b, 5b): the most the part can hand to the balls over
   // a cycle of T seconds whatever they feed it (J), from its state now and its built data, no move: its energy in the group's book now (GroupStep::Part::Energy: its kinetic energy,
   // its springs, blades, cams and weight) less the least that book's stored energy takes over the poses it can reach between its stops (item 4b: one source, no per-spring formula),
   // + its drives over T (a coil's field energy now + V^2 T / R, a motor's largest power x T). Past its stops under the force that presses it there (weight, preload): a linear stop
   // adds aLin = F sqrt(2 / k) (J^0.5, item 5: E = E0 + aLin sqrt(E)), a Hertz stop (k d^1.5) aHertz = F (5 / (2 k))^0.4 (J^0.6, item 5b: E = E0 + aHertz E^0.4); the caller closes
   // them in one step (ContactSystem OnePassE). The squash its contacts and compliant stops hold now is squashJ, not here
   virtual double EnergyCap(double T, double &aLin, double &aHertz) const = 0;
   // between cycles (the host's advance, after the cycle): what starts at the next cycle's start (a jet's pending pulse: a jet's pulse at a cycle's start); cycleS: that cycle's length
   virtual void NextCycleStart(double /*cycleS*/) {}
   // the energy reach: a lower bound on the distance from c to the part at any pose it can take in the cycle of T seconds with E (J) fed to it (m; its region, design_reach.md
   // section 3 in its bounding form; a part whose region does not depend on its feed ignores E); -INFINITY = none (the move above alone). Grouping takes the larger of this less R
   // and the gap now less EnergyMove
   virtual double CycleRegionDist(const V3 &, double /*T*/, double /*E*/) const { return -INFINITY; }
   // the part cull (runs/2026-11-20-part-cull/design.md 1c, 2R, 2J): CullCycle once per cycle, before the grouping, with E the table's whole energy this cycle (J:
   // every ball's, every stored and every part's work, an upper bound on any group's feed) and the cycle T (s); then CullDist(c) is a lower bound on the distance (m) from c to any
   // touchable point of the part at any pose it can take in the cycle (the ball's radius not included). -INFINITY = no region: a candidate for every ball. Default: the
   // grouping's own region at the table's energy (CycleRegionDist: the bat, the hinge parts, the disc; the jet and the target precompute the same region once per cycle)
   virtual void CullCycle(const double E, const double T) { cullE = E; cullT = T; }
   virtual double CullDist(const V3 &c) const { return CycleRegionDist(c, cullT, cullE); }
   virtual std::string RegionNote(double /*E*/, double /*T*/) const { return std::string(); }   // (the log, once per table start: how its region is built; empty = nothing to tell)
   double cullT = 0.0, cullE = 0.0;   // (the cycle and the table's energy CullCycle was set for, s and J; not part of the state: set every cycle)
   // the energy bound's per-part terms of this contact cycle (ReadsDesign 6): its EnergyCap (J), aLin (J^0.5) and aHertz (J^0.6), computed once in the cull's bound (ContactSystem CullPrepare,
   // an enabled, contact-on part) and read by every round of the grouping's (ReachEnergy) in the same cycle; capCycle: the contact cycle they belong to (0 = none). Not part of the state
   uint64_t capCycle = 0;
   double capJ = 0.0, capA = 0.0, capH = 0.0;
   // the part's state as a short text for the log (an engagement of a ball with a part that is moving is the case to look at)
   virtual std::string StateNote() const { return std::string(); }
   // A part on the group step (docs/unified-physics/GroupStepDesign.txt 18): the engine moves it with the balls in one solve and holds its shapes. Null: the part is on the old loop until it moves over. No part implements these yet.
   virtual GroupStep::Part *GroupPart() { return nullptr; }
   virtual int GroupSurfaces() const { return 1; }                                                   // its surfaces a ball can meet: one shape per ball and surface, each with its own contact and state
   virtual void GroupProbe(int, const V3 &, double, const double *, GroupStep::Hit &, bool) const {}       // a surface for a ball centre and radius, its coordinates moved by trial (null = where they are); fills the hit's columns. The bool: the end read of a contact pressing at its step's start (StaticSurfaceDesign 11.3 rule c; a feature-read mesh's only)
   virtual int GroupSurfaceKind(int) const { return 0; }                                             // local_hit build 5 (the counters' event kinds): 1 a jet's ring, 2 its skirt, 3 a flipper's rubber, 0 other
   // a translating mesh (P3b pieces 2-3, SlideMesh): the ball's centre c in the surface's rest frame with the part's coordinates moved by move (null = where they are): c - s a; false =
   // no rest frame (the surface turns, or the part has none): its patches and windows stay world. And the link windows on the rest-frame segment c0r -> c1r (SlideMesh::LinkWindows)
   virtual bool GroupRestCentre(int, const V3 &, const double *, V3 &) const { return false; }
   virtual void GroupLinkWindows(int, const V3 &, const V3 &, double, std::vector<RubberContact::LinkWindow> &out) const { out.clear(); }
   virtual bool GroupCycleNear(int, const V3 &, double, double, double, GroupStep::NearList &, int &) const { return false; }   // the part finder: the cycle's list (GroupStep::Shape::CycleNear); the 5th: the part's surface move bound this cycle (SurfaceContact::lbMove)
   // compact_contact (brief_heldC): a slide mesh read by its features takes the static held read at its rest-frame centre (SlideMesh::HeldSet, HeldRead; GroupStep::Shape::HeldSlide).
   // GroupHeldSlide: this surface does. GroupHeldSet: the held set from its cycle list's ids (c0 the list's rest-frame centre, reach its margin less R); the list's length, -1 none.
   // GroupHeldRead: GroupProbe's pressed answer over the held set, its coordinates moved by trial; false: none presses, or the surface is off (the full read says so).
   // brief_wireB: a hinge's wire shape read as bars and joints (GroupHeldWire) takes the same three in its body frame (contacthingepart.h)
   virtual bool GroupHeldSlide(int) const { return false; }
   virtual bool GroupHeldWire(int) const { return false; }
   virtual int GroupHeldSet(int, const V3 &, double, double, const std::vector<int> &, std::vector<int> &held) const
   {
      held.clear();
      return -1;
   }
   virtual bool GroupHeldRead(int, const V3 &, double, const double *, const std::vector<int> &, GroupStep::Hit &) const { return false; }
   virtual int GroupCycleMisses(int, const V3 &, double, double, const std::vector<int> &) const { return 0; }                // (GroupStep::Shape::CycleMisses, check mode)
   // the part finder, the overlap check of free balls (ContactSystem CheckOverlaps): a lower bound on the distance from c to the part where it is now; each part its bounding
   // radius from its built pieces (group A: not Reach(), which carries margins). Here: none, always probed
   virtual double RegionDist(const V3 &) const { return -INFINITY; }
   virtual const RubberContact::RubberParams *GroupLaw(int, double &) const { return nullptr; }      // the surface's material and layer; null = the host's
   virtual bool GroupSurfaceFixed(int) const { return false; }   // a surface of the part that never moves (GroupStep::Shape::FixedSurface: the after-step check's fixed surface)
   // the part finder, a surface that moves with the part (group A; GroupStep::Shape::PathMotion): the most any point of it moves relative to P over the step, the ball's centre
   // moving dLen and the part by trial (the solve's end move; null = no move); its probe (GroupProbe) must give the exact distance at any range. -1 = none: the two probes
   virtual double GroupPathMotion(int, const V3 &, double, double, const double *) const { return -1.0; }
   virtual double GroupPathSlope(int) const { return 1.0; }   // its probe's largest slope (GroupStep::Shape::PathSlope), built at load
   virtual void CycleBegin() {}                                                                      // a group holding it is being built this cycle
   virtual void TouchBegan(int, int, int, double, const V3 &) {}                                     // this surface, this ball of the group (its index; its own id, Ball::m_id), closing at vn (m/s), the touch's normal (toward the ball): a touch began. A part's Hit is what it decides
   virtual bool Sleeping() const { return false; }                                                   // no ball near and nothing to step: no group this cycle
   virtual bool RestNumbers(double &, double &) const { return false; }                             // pile sleep's log: what AtRest is decided on, the move over the last cycle in a group and the surface speed (m, m/s); false = not given
   virtual bool AtRest() const { return false; }                                                     // nothing driven and nothing moved over the last whole cycle: it stays out of a ball's solve while no ball can reach it (a part that does not say so is always in)
   virtual GroupStep::RestWatch *Rest() { return nullptr; }                                          // its rest watch (GroupStep::RestWatch): the group restarts it where it is built, with RestPose
   virtual GroupStep::RestWatch::Pose RestPose() const { return {}; }                                // its one rest pose, alone and in a group: its coordinates and internal states
};
