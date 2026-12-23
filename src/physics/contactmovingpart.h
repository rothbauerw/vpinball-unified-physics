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
// one patch's fields from its answer t and its feature geometry g (null: none) over the hit's pieces [p0, p0 + pn). One copy: HitPatches and a read writing the hit in place
// (contactsurfacehost.cpp FeaturePressed, brief_wo2)
inline void WritePatch(GroupStep::HitPatch &q, const RubberContact::TubeProbe &t, const RubberContact::PieceGeo *const g, const int p0, const int pn)
{
   q.d = t.overlap ? t.delta : -1.0;
   q.n = t.normal;
   q.grad = t.grad;
   q.p0 = p0;
   q.pn = pn;
   q.gk = g != nullptr ? g->kind : 0;
   q.ga = g != nullptr ? g->a : GroupStep::V3();
   q.gb = g != nullptr ? g->b : GroupStep::V3();
   q.gc = g != nullptr ? g->cur : nullptr;
   q.ktW = t.ktW;   // (ring contact R5: a ring node's line grip and its span's total; 0 every other patch)
   q.ktS = t.ktS;
   q.ktG = t.ktG;   // (brief_ring2 S3: the thread-local KtGrads index; GroupStep::OwnTake moves it into the hit's own store)
   q.dnG = t.dnG;   // (soft_cut, brief_cutturn: a cut-dent patch's normal slope, the same store)
}
// one pressed node's normal: kept as read (nr, the frame of its point) and turned to world by the hit's frame (n; no frame: nr = n). One copy: HitNodes and a read writing the
// hit in place (FeaturePressed, brief_wo2)
inline void TurnNode(GroupStep::Hit &h, const int j)
{
   h.nd[j].nr = h.nd[j].n;
   h.nd[j].n = h.ToWorld(h.nd[j].n);
}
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
   const bool withGeo = withIds && pl.geo.size() == plist.size();
   for (int j = 0; j < h.npat; j++)
      WritePatch(h.pat[j], plist[j], withGeo ? &pl.geo[j] : nullptr, withIds ? pl.off[j] : 0, withIds ? pl.off[j + 1] - pl.off[j] : 0);
}
// contact identity 2b-1: a pressed feature read's nodes and links (ContactList::PressedNodes, written by its tail FeaturePressed) into the hit (Hit::nn, nd, nl, lk). One copy:
// the static surfaces (ContactSystem's SurfaceShape::ProbeTail), the translating mesh (SlideMesh::PressedOf, contact identity step 2; its nodes' points in its rest frame) and a
// hinge side (HingeGroup::Part::TableHit, part_contacts; its nodes' points in its body frame). The read's frame as data (Hit::fOn, set before): each node's normal kept in it (nr,
// the frame of its point) and turned to world (n); no frame: nr = n
inline void HitNodes(GroupStep::Hit &h)
{
   const ContactList::Pressed &pn = ContactList::PressedNodes();
   h.nn = (int)pn.nodes.size();
   h.nd.Fit(h.nn);
   for (int j = 0; j < h.nn; j++)
   {
      h.nd[j] = pn.nodes[(size_t)j];
      TurnNode(h, j);
   }
   h.nsp = h.nn > 0 ? (int)pn.spans.size() : 0; /* TEMP ring1 */
   h.sp.Fit(h.nsp); /* TEMP ring1 */
   for (int j = 0; j < h.nsp; j++) /* TEMP ring1 */
   { /* TEMP ring1 */
      h.sp[j] = pn.spans[(size_t)j]; /* TEMP ring1 */
      h.sp[j].nr = h.sp[j].n; /* TEMP ring1 */
      h.sp[j].n = h.ToWorld(h.sp[j].n); /* TEMP ring1 */
   } /* TEMP ring1 */
   h.nl = (int)pn.links.size();
   h.lk.Fit(h.nl);
   for (int j = 0; j < h.nl; j++)
      h.lk[j] = pn.links[(size_t)j];
}
// A moving part's frame for its step-start entries (PartStepEntries): its axes ex, ey, ez in world (a direction v in the frame is ex v.x + ey v.y + ez v.z in world) and its
// column 0's motion of a frame point p per unit rate of the column, lin + ang x p (in the frame): a translation along lin (a slide mesh: the world's axes, lin = a), a turn
// about the frame's x axis through its origin (a hinge side's body frame: ang = (1, 0, 0))
struct PartFrame
{
   GroupStep::V3 ex, ey, ez, lin, ang;
};
// a moving part's step-start entries (contact identity 2a). One copy: a hinge side's (HingeGroup::Part::TableHit, at its read) and a slide mesh's (SlideMesh::StartEntries,
// contact identity step 2). The one entry code over a feature table (CoreSurf::FeatureStepPiecesShared: each feature not pressed whose nearest point is its own, its gap and
// normal; the ridges and passes about to let go) at the ball's centre cb in the part's frame f, over ids (held: a held set's id * 4 + role, humps left out; null: every
// feature); each unpressed piece appended to the hit's entries: its gap, its world normal and its depth's slope on the part's column 0, n . (lin + ang x pb) at its nearest
// point pb = cb - n R (HitEntry::own: the closing speed -v . n + slope * rate)
inline void PartStepEntries(const CoreSurf::Object &o, const double R, const GroupStep::V3 &cb, const int seg, const RubberContact::RidgeStart &rs, const std::vector<int> *const ids,
                            const bool held, const PartFrame &f, GroupStep::Hit &h)
{
   thread_local std::vector<int> eid;
   thread_local std::vector<RubberContact::StepPiece> ent;
   const std::vector<int> *eids = ids;
   if (held && ids != nullptr)
   {
      eid.clear();
      for (const int x : *ids)
         if ((x & 3) != CoreSurf::kHeldHump)
            eid.push_back(x >> 2);
      eids = &eid;
   }
   CoreSurf::FeatureStepPiecesShared(o, R, cb, seg, rs, eids, ent);
   for (const RubberContact::StepPiece &e : ent)
   {
      if (e.d > 0.0 && !RubberContact::g_entriesEndAll)   // (entries_carried: the touch check's end measure keeps a pressed piece, its signed depth)
         continue;
      const GroupStep::V3 &nb = e.n, pb = cb - nb * R;
      h.en.Fit(h.ne + 1);
      GroupStep::HitEntry &en = h.en[h.ne++];
      en.d = e.d;
      en.n = f.ex * nb.x + f.ey * nb.y + f.ez * nb.z;
      en.slope = nb.Dot(f.lin) + f.ang.Dot(pb.Cross(nb));
      en.own = true;
      en.id = e.id;
      en.keep = e.keep;
   }
}

struct SlideMesh
{
   using V3 = RubberContact::V3;
   // The per-patch friction (P3b piece 2): a pressed probe also writes its patch list (Hit::npat, pat, pc, pd), so the group step takes the target's friction per patch group. Its
   // geometry (HitPatch ga, gb; PieceData's points) is in the mesh's rest frame, as the probe's centre cr = c - s a: the group step hands its consumers (the friction
   // groups' planes) the ball's centres in the same frame (GroupStep::Shape::RestCentre).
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
         thread_local std::vector<RubberContact::TubeProbe> fplist;
         // step 2b: the ball's per-cycle list (GroupCycleNear) where it is complete for R at cr (ListReach::Complete), else the object's tree; no list: the tree, counted
         const bool useList = list != nullptr && list->r >= 0.0 && list->Complete(cr, R);
         if (list == nullptr)
            CoreSurf::g_slideNoList[kind].fetch_add(1, std::memory_order_relaxed);
         GroupStep::FeatHitSinkSet(&h, feat.get(), GroupStep::HitPeakAt);   // (brief_wo2: its nodes, pieces, patches and peaks into h; a translation turns nothing)
         const RubberContact::TubeProbe pr = useList ? CoreSurf::FeatureProbeShared(*feat, b, cr, edgeRho, &fplist, startPressed, &list->ids, list->c0, list->r) : CoreSurf::FeatureProbeShared(*feat, b, cr, edgeRho, &fplist, startPressed);
         GroupStep::FeatHitSinkEnd();
         if (pr.overlap)
         {
            PressedOf(pr, fplist, R, h, true);   // (its one peak in h.one too, written by the read)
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
   // the one held path (HeldReadDesign 2, P1a): a slide mesh's frame columns after the path's round read (CoreSurf::HeldMeshRead at the rest-frame centre): Probe's pressed fill
   // (PressedOf: the move's column n . a, rest-frame patches), the one peak, the ring Hessians (none on a translating mesh)
   void HeldColumns(const RubberContact::TubeProbe &pr, const std::vector<RubberContact::TubeProbe> &plist, const double R, GroupStep::Hit &h) const
   {
      PressedOf(pr, plist, R, h, true);   // (brief_wo / wo2: the held read just made wrote the hit's nodes, patches, peaks and one peak in place)
      GroupStep::OwnTake(h);
   }
   // a pressed answer's fill (the triangle read and the feature read, one copy): its patches (rest-frame geometry), the merged answer, the move's column n . a, the level form's peaks.
   // feature: the feature read, which wrote the nodes, patches, peaks and one peak in place (the count in the sink, brief_wo2; a sink fault: no nodes, no patches, counted and
   // shown, GroupStep::FeatHitSinkFault); else the triangle read's lists (plist with PatchPieces, PeakTerms; it writes no nodes)
   void PressedOf(const RubberContact::TubeProbe &pr, const std::vector<RubberContact::TubeProbe> &plist, const double R, GroupStep::Hit &h, const bool feature = false) const
   {
      h.nc = 1;
      if (!feature)
         HitPatches(plist, h);   // (rest-frame geometry)
      else if (!GroupStep::FeatHitSink().wrote)
         h.nn = h.nl = h.npc = h.npat = 0;
      h.delta = pr.delta;
      h.n = pr.normal;
      h.grad = pr.grad;
      h.reff = pr.reff > 0.0 ? pr.reff : R;
      h.curvDist = pr.reff > 0.0 && pr.reff < 0.999 * R ? pr.dist : 0.0;   // (as the fixed mesh: an edge the ball rolls round)
      h.c[0].Set(0, pr.normal.Dot(a), a, V3());
      if (feature)
         h.np = GroupStep::FeatHitSink().pk.n;
      else
      {
         const std::vector<RubberContact::PeakTerm> &pt = RubberContact::PeakTerms();   // (as ContactSystem's ProbeSeg for a static surface)
         h.np = (int)pt.size();
         h.pk.Fit(h.np);
         for (int j = 0; j < h.np; j++)
            h.pk[j] = pt[j];
      }
   }
   // contact identity 2a (contact identity step 2): the step-start entries at the rest-frame centre cr (the read's: GroupRestCentre at its trial) from the hit's patches and
   // passes (rs) over ids (held: a held set; null: every feature of its object o, the read's own: GroupHeldMesh, none when it is off): the one part entry code
   // (PartStepEntries) in its frame, the world's (a translation leaves the normal as it is), its column the translation a per unit rate of s (slope n . a)
   void StartEntries(const CoreSurf::Object &o, const V3 &cr, const double R, const int seg, const RubberContact::RidgeStart &rs, const std::vector<int> *const ids, const bool held,
                     GroupStep::Hit &h) const
   {
      h.ne = 0;
      PartStepEntries(o, R, cr, seg, rs, ids, held, PartFrame { V3(1.0, 0.0, 0.0), V3(0.0, 1.0, 0.0), V3(0.0, 0.0, 1.0), a, V3() }, h);
   }

   // the triangle read's nearest face over every face at cr (on the triangle path, no feature object: Probe's not-pressed answer, CheckOnePeak's and the push-out's,
   // ContactPartHost::PushPieces)
   void Nearest(const V3 &cr, const double R, GroupStep::Hit &h) const
   {
      RubberContact::BallSI b;
      b.R = R;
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
   // the push-out's read (ContactPartHost::PushPieces, contactsystem PushOut; ReadsDesign 1): the true gap g from c to the part's nearest surface where it is now, for a ball of
   // radius R, at any R (the push-out reads at R + its reach): delta = R - g, the normal at the nearest point toward the ball. A distance, never a sum over pressed pieces (a hinge
   // part's union, a mesh's merged patches); the part's state (its ball) is not touched, so the solver's reads are unchanged. A part with shape tables (GroupHeldMesh: a hinge
   // side, a drop target, a stand-up) is read by the host's one route over them, a translating mesh with no feature object by its triangle read (GroupSlideMesh); neither
   // overrides this; a part with its own geometry overrides it. Default: no surface. surface: -1 the nearest over every surface (the part's own Probe); else that surface's (GroupSurfaces' index:
   // the push-out's one row per surface, ContactPartHost::PushPieces)
   virtual RubberContact::TubeProbe ProbeNearest(const V3 &, double, int /*surface*/) const
   {
      RubberContact::TubeProbe pr;
      pr.dist = INFINITY;
      pr.delta = -INFINITY;
      return pr;
   }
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
   // no rest frame (the surface turns, or the part has none): its patches stay world
   virtual bool GroupRestCentre(int, const V3 &, const double *, V3 &) const { return false; }
   virtual V3 GroupRestToWorld(int, const V3 &v) const { return v; }   // a direction in that frame (where the part is now) back to world: a translating mesh's frame is the world's
   // kept gap (StepListDesign 8.3): the ball's centre c in the frame surface sf stands still in, where the part is now, for a part whose read forms that frame inline (a
   // slide along its axis: a button cap, a plunger's rod, an autoplunger's head); false: none here (GroupRestCentre's, if any)
   virtual bool GroupKeptFrame(int, const V3 &, V3 &) const { return false; }
   // a translating mesh's SlideMesh (drop target, stand-up; null: none): the push-out's read of one with no feature object, its triangle read (SlideMesh::Nearest at GroupRestCentre)
   virtual const SlideMesh *GroupSlideMesh() const { return nullptr; }
   virtual bool GroupCycleNear(int, const V3 &, double, double, double, GroupStep::NearList &, int &) const { return false; }   // the part finder: the cycle's list (GroupStep::Shape::CycleNear); the 5th: the part's surface move bound this cycle (SurfaceContact::lbMove)
   // the one held path (HeldReadDesign 2, P1a): a slide mesh read by its features hands the path (GroupStep::Shape, contactsystem.cpp SurfaceShape) its feature object and edge
   // radius rho (GroupHeldMesh; null: none; round: a round's read, where a part that is off answers null: the full read says so), its frame (GroupRestCentre: c - s a) and its
   // columns after the read (GroupHeldColumns: SlideMesh::HeldColumns; build 3: a hinge side's table, its turn's extras: HingeGroup::Part::TableHit). Its centre cr in the frame
   // (GroupRestCentre's at trial), the trial's coordinates and the held set (a hinge's entries over it)
   virtual const CoreSurf::Object *GroupHeldMesh(int, bool /*round*/, double & /*rho*/) const { return nullptr; }
   virtual void GroupHeldColumns(int, const V3 & /*cr*/, const double * /*trial*/, const RubberContact::TubeProbe &, const std::vector<RubberContact::TubeProbe> &, double, GroupStep::Hit &,
                                 const std::vector<int> & /*held*/) const {}
   // brief_wo2: a part's read frame set on the hit before its held read (Hit::fOn, fx, fy, fz at the trial: the frame the read turns its nodes' normals by, TurnNode);
   // none (a slide mesh: a translation turns nothing): the hit's as it is
   virtual void GroupHeldFrame(int /*surface*/, const double * /*trial*/, GroupStep::Hit &) const {}
   // contact identity 2a (contact identity step 2; GroupStep::Shape::StartEntries, HeldStartEntries): the step-start entries of a surface whose read writes none itself, from
   // the hit h at the ball's centre c (its patches and passes rs, its seg), the part's coordinates moved by trial as its read's: a slide mesh's (GroupSlideMesh) at its rest-frame
   // centre (GroupRestCentre) over its feature object while it is there (GroupHeldMesh at a round: none when off), SlideMesh::StartEntries; ids, held as PartStepEntries'
   // (held: a held set's id * 4 + role; not held: plain feature ids, this cycle's list of the item). A hinge side's and a flipper surface's entries: GroupTableStartEntries;
   // a part with no feature table: none
   void GroupStartEntries(const int surface, const V3 &c, const double *const trial, const double R, const int seg, const RubberContact::RidgeStart &rs,
                          const std::vector<int> *const ids, const bool held, GroupStep::Hit &h) const
   {
      const SlideMesh *const sm = GroupSlideMesh();
      double rho = 0.0;
      const CoreSurf::Object *const o = sm != nullptr ? GroupHeldMesh(surface, true, rho) : nullptr;
      V3 cr;
      if (o != nullptr && GroupRestCentre(surface, c, trial, cr))
      {
         sm->StartEntries(*o, cr, R, seg, rs, ids, held, h);
         if (GroupStep::FinderCheckEnv() && !RubberContact::g_entriesEndAll)   // (piece S2 counts, diagnostics: a slide mesh's step-start builds and those over the whole shape, no held set)
         {
            CoreSurf::g_startBuilds[1]++;
            CoreSurf::g_startWhole[1] += ids == nullptr ? 1 : 0;
         }
      }
   }
   // entries_one_place (piece S2): a flipper surface's or hinge side's step-start entries (its read builds none: TableHit) at the ball's centre c in the part's frame with its
   // coordinates moved by trial (null: where they are), from the Hit's pressed pieces and its read's passes rs and seg, over ids (held: a held set's id * 4 + role; null: every
   // piece), PartStepEntries in the part's frame. 0: not such a surface (the caller takes GroupStartEntries); -1: one that builds nothing here (off, marked outward-only);
   // > 0 its kind for the counts (2 a hinge side, 3 a flipper surface)
   virtual int GroupTableStartEntries(int, const V3 &, const double *, double, int, const RubberContact::RidgeStart &, const std::vector<int> *, bool, GroupStep::Hit &) const { return 0; }
   // brief_wireB: a hinge side (GroupHeldWire) takes the held record in its turning body frame: its rows' column turns with the ball
   virtual bool GroupHeldWire(int) const { return false; }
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
