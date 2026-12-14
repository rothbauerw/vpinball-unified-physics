// license:GPLv3+

#pragma once

#include <filesystem>
#include <chrono>
#include <string>
#include <vector>
#include <functional>
#include <set>
#include <memory>
#include <map>
#include <array>
#include <algorithm>
#include <cstdint>

#include "physics/collide.h"
#include "physics/rubbercontact.h"
#include "physics/contactsurface.h"
#include "physics/contacthost.h"
#include "physics/hitsling.h"
struct CordBand;

// Static rubber (post ring, wall rubber) as ONE collider: a closed tube of circular cross-section swept along the rubber's centreline.
// Replaces the triangle/edge/point set of Rubber::PhysicSetup when rubber_contact is on for that rubber (vpx_physics.ini).
// The ball is detected by an ordinary swept test (first touch, exactly as the other colliders). Collide() then solves the whole
// contact in one call: it integrates the force model of physics/rubbercontact.h for the ball alone (SI, small local steps) until the
// ball has left, and hands the exit velocity, spin and position back. Nothing else acts on the ball during the dwell (about 5 ms at
// post speeds), which is the same simplification as the 1 ms engine step.

// One post of a band: the circle the band wraps (centreline radius = post radius + band radius) and the centreline vertices on it
struct BandPost
{
   double x = 0.0, y = 0.0, r = 0.0;   // VPX units
   int first = 0, last = 0;            // centreline vertex run (indices into the closed loop, may wrap past the end)
   bool fitted = true;                 // false = the run was too short to fit a circle
};

// A straight run of the band between two consecutive posts
struct BandSpan
{
   int postA = 0, postB = 0;           // indices into the post list (B follows A around the loop)
   int first = 0, last = 0;            // centreline vertices of the run (inclusive)
   double lengthMm = 0.0;
   bool free = false;                  // long enough to deflect
};

// What scripts can read about a band (Rubber.BandDeflection etc.), refreshed by the physics every cycle the band moves.
struct BandInfo
{
   bool active = false;          // a span is deflected or being loaded
   int span = -1;                // index of the span of the most deflected node
   float deflectionMm = 0.f;     // current deflection of the most deflected node
   float peakMm = 0.f;           // peak deflection of the last hit
   float posSpan = 0.f;          // where that node is along its span: 0 at the first post, 1 at the second
   float posRubber = 0.f;        // where it is along the whole rubber centreline, 0..1 from the first point
   float nodeX = 0.f, nodeY = 0.f, nodeZ = 0.f;   // its position, VPX units
   int hitTimeMs = 0;            // game time when the last ball left the band
   int hitSpan = -1;             // where the last ball loaded the band: span, place along the span, place along the whole rubber
   float hitPosSpan = 0.f, hitPosRubber = 0.f;
   float speedIn = 0.f, speedOut = 0.f;           // that ball's speed when it hit and when it left, m/s
};

// What scripts can read about a sling (Rubber.SlingPlateAngle etc.), refreshed by the physics every cycle.
struct SlingInfo
{
   bool enabled = false;         // the coil may fire
   float plateAngleDeg = 0.f;    // plate angle from rest toward the coil stop
   bool switchClosed = false;    // any switch is closed
   bool coilOn = false;          // a pulse is running
   float coilCurrentA = 0.f;
   int pulses = 0;               // pulses started
   int fireTimeMs = 0;           // game time when the last one started
};

// One ball on the band
struct BandBall
{
   HitBall *ball = nullptr;
   RubberContact::V3 vin;                // its velocity at engagement
   bool touched = false;                 // the cord has touched it since it was taken (its BandHit fired, CordFinish)
};

// The faces of a wall or primitive flagged as rubber, in the world frame (metres). Owned by the ContactSurfaceHost that hosts the object's contact.
struct RubberSurface
{
   std::vector<RubberContact::SurfaceTri> tris;
   float lo[3] = { 0.f, 0.f, 0.f }, hi[3] = { 0.f, 0.f, 0.f };   // bounding box, VPX units
   void Add(const Vertex3Ds &a, const Vertex3Ds &b, const Vertex3Ds &c);   // one face (VPX units)
   // which faces share an edge (the ball's contacts on two faces joined by a pressed edge are one contact; RubberContact::BarsTriangles)
   std::vector<std::array<int, 3>> vid;   // per face: its welded vertices (vertices equal in all three float bits are one)
   std::vector<std::array<int, 3>> nb;    // per face: the face across edge e = (vertex e, vertex e+1), -1 none; empty until Link
   // cut B (runs/2026-11-12-mc-cutB): per face and shared edge e, which side of this face's plane (by its normal n) the neighbour's third vertex lies on: +1 / -1; 0 when the fold is within
   // the stored mesh's float32 rounding on both faces (flat); 2 unknown (a zero-area face, or a vertex exactly on the plane outside the band): always taken as concave. Built by Link.
   std::vector<std::array<int8_t, 3>> fold;
   std::map<std::array<uint32_t, 3>, int> weld;   // vertex bits -> id, while faces are added
   int Link();   // builds nb from vid (once, after the last Add); returns the number of edges on more than two faces (each links its first pair only)
   // shared_finder (to-do 1.34, piece P1; runs/2026-11-11-finder/design.md sections 1-2): the finder's index over these faces, built once before the first cycle (ContactSurfaceHost::FinderBuild).
   // Each face's tight box is SurfaceTri lo / hi (the triangle's corners; rounding zero for a mesh). In P1 only check mode (VPX_FINDER_CHECK=1) reads the index.
   using FinderNode = RubberContact::FinderNode;   // (rubbercontact.h: the box tree, shared with coresurfaces.h)
   std::vector<FinderNode> fnodes;  // the box tree over the faces (median split on the longest side, 4 faces per leaf, ties by face index); fnodes[0] is the root
   std::vector<int> forder;         // face indices in the tree's leaf order
   std::vector<int> piece;          // per face: its mesh piece (faces joined through shared edges, nb), numbered by each piece's first face in load order
   int nPieces = 0;
   int fobj = -1;                   // this object's index in the finder's object list (load order), -1 = not in the index
};

// One ball in an engine-stepped contact with a static rubber (post ring, wall rubber): the rubbers it touches and the bookkeeping for the log and the release.
class FlipperMoverObject;

struct BallContact
{
   class ContactHost *host = nullptr;   // the surface or part that engaged the ball (its settings drive the step)
   class ContactSurfaceHost *band = nullptr;       // a band that holds this ball (its BandBall is in band->m_engaged); null = none
   std::vector<class ContactSurfaceHost *> bandsMore;   // the other bands that hold it at once (a ball within reach of two cords; each one's BandBall in its m_engaged). Empty while band is null
   HitBall *ball = nullptr;
   std::vector<SurfaceContact> items;
   RubberContact::V3 vin, win;           // velocity (m/s) and spin (rad/s) at engagement
   double dwellS = 0.0;                  // time engaged
   double peakFn = 0.0;                  // largest normal force, N
   int steps = 0;                        // substeps taken
   double delta0 = 0.0, rewound = 0.0;   // start overlap (m) and how far back the touch was found (s)
   Vertex3Ds posStart;                   // where the ball was at engagement, VPX units
   double reachS = -1.0;                 // one entry per ball: the ball's energy reach (m) its query used, and the table time it was set (the stock net's log: why a surface was not kept); -1 = never set
   uint32_t reachMs = 0;
   double endStored = -1.0;              // the energy check: what its contacts held at the end of the last cycle, J (< 0 = no cycle yet)
   std::vector<const void *> lastHosts;  // one entry per ball counters: the items' hosts before this cycle's gather (diagnostics only)
   // contact table (KeepDesign 2.8a): items are fixed slots (r == nullptr: free). slotUse[i]: slot i's reuse counter (+1 each time it is freed). A new row takes the lowest free slot,
   // else appends; rows are never moved or sorted. slotOf: per host (ContactHost::m_tableIdx) its slot, -1 none; rebuilt from the rows when the hosts are numbered again
   // (slotOfEpoch), the registry's size changes (slotOfN) or rows were added outside the table (slotUse shorter than items). cand / candBands: this cycle's one tree query
   // (2.8c): the non-mesh hosts and the cord bands (g_cullBands indices) within R + the table bound; candAll: no bound this cycle, every enabled object is a candidate
   std::vector<uint32_t> slotUse;
   std::vector<int> slotOf;
   uint64_t slotOfEpoch = 0;
   size_t slotOfN = 0;
   std::vector<class ContactHost *> cand;
   std::vector<int> candBands;
   bool candAll = true;
   uint64_t candCycle = 0;               // the contact table's cycle count when cand was made (BandQuery reads it only from this cycle's query)
   // the solve's rows (2.8f): every occupied slot in slot order, a row out of the solve (outRow) skipped
   template <class T> struct RowRange
   {
      T *b = nullptr, *e = nullptr;
      struct It
      {
         T *p, *e;
         It(T *p_, T *e_) : p(p_), e(e_) { Skip(); }
         void Skip() { while (p != e && (p->r == nullptr || p->outRow)) ++p; }
         T &operator*() const { return *p; }
         It &operator++() { ++p; Skip(); return *this; }
         bool operator!=(const It &o) const { return p != o.p; }
      };
      It begin() const { return It(b, e); }
      It end() const { return It(e, e); }
   };
   RowRange<SurfaceContact> Rows() { return { items.data(), items.data() + items.size() }; }
   RowRange<const SurfaceContact> Rows() const { return { items.data(), items.data() + items.size() }; }
   size_t RowCount() const { size_t n = 0; for (const SurfaceContact &it : items) n += it.r != nullptr && !it.outRow ? 1 : 0; return n; }
   // contact identity P1 (ContactIdentityDesign 5.5): the ball's contact list, each entry one contact's friction memory tagged by the object it touches and its surface (ContactMem;
   // moved here from SurfaceState and the global ball pair list). No size cap (trap 123); in write order; found by its tag. Saved with the entry (the snapshot copies it whole)
   std::vector<ContactMem> mem;
   ContactMem *MemFind(const void *const obj, const int surf)
   {
      for (ContactMem &m : mem)
         if (m.obj == obj && m.surf == surf)
            return &m;
      return nullptr;
   }
   const ContactMem *MemFind(const void *const obj, const int surf) const { return const_cast<BallContact *>(this)->MemFind(obj, surf); }
   // what a reader sees: the entry, or the defaults when none was written (a SurfaceState's defaults)
   const ContactMem &MemOr(const void *const obj, const int surf) const
   {
      static const ContactMem none;
      const ContactMem *const m = MemFind(obj, surf);
      return m != nullptr ? *m : none;
   }
   // what a writer takes: the entry, made with the defaults when there is none, in its place in the tag order (obj, then surf: the list's order follows from what it holds, not from
   // the order it was written in, so the snapshot self-test's step taken again (VPX_SNAPSHOT_TEST=3) ends with the same list)
   ContactMem &Mem(const void *const obj, const int surf)
   {
      if (ContactMem *const m = MemFind(obj, surf))
         return *m;
      const auto at = std::find_if(mem.begin(), mem.end(), [obj, surf](const ContactMem &m) { return std::less<const void *>()(obj, m.obj) || (m.obj == obj && surf < m.surf); });
      const auto m = mem.emplace(at);
      m->obj = obj;
      m->surf = surf;
      return *m;
   }
   // every entry on obj (each surface of a row's object) erased: the row left or a new row starts (its SurfaceState started from the defaults)
   void MemDrop(const void *const obj) { mem.erase(std::remove_if(mem.begin(), mem.end(), [obj](const ContactMem &m) { return m.obj == obj && m.surf != ContactMem::kBallPair; }), mem.end()); }
};
// the contact table: a row on r in the ball's solve (the host -> slot lookup); r need not be a host
bool BallHasRow(const BallContact &e, const ContactSurface *r);   // (a caller's surface of any kind: a cast to find the host; not for step code)
bool BallHasRow(const BallContact &e, const class ContactHost *o);   // a host's row, with no cast (ModelStandards 4d: every caller in step code that holds a host)

class ContactSurfaceHost;

// Shared with the contact system (contactsystem.cpp)
bool ContactTraceOn();
bool ContactTraceDetail();
bool PairEligible(const HitBall *x);          // a ball the pair model can take part in
// (a ball-to-ball contact's state between cycles is an entry of its lower-numbered ball's contact list, BallContact::mem: contact identity P1)
class Primitive;
// Lets the physics engine step a band with no ball on it, and finish up the one that had, once per cycle, before any displacement.
class BandMover final : public MoverObject
{
public:
   explicit BandMover(ContactSurfaceHost *owner) : m_owner(owner) {}
   bool AddToList() const override;
   void UpdateDisplacements(const float) override {}
   void UpdateVelocities() override {}
   void PreUpdateDisplacements(const float dtime) override;

private:
   ContactSurfaceHost *m_owner;
};

class ContactSurfaceHost final : public ContactHost
{
public:
   // pts: closed centreline (first vertex NOT repeated), VPX units, world frame; radius: tube radius in VPX units
   ContactSurfaceHost(IEditable *editable, const std::vector<Vertex3Ds> &pts, float radius, const RubberObjectSettings &settings, const std::filesystem::path &iniPath, const std::string &name);
   // The host of a wall or primitive flagged as rubber: no collider of its own (the contact system's query finds the ball near its faces);
   // it holds the faces, the settings and steps the contact. kind: "wall" or "primitive".
   ContactSurfaceHost(IEditable *editable, std::shared_ptr<RubberSurface> surface, const RubberObjectSettings &settings, const std::filesystem::path &iniPath, const std::string &name, const char *kind);
   ~ContactSurfaceHost() override;
   // The height (VPX units) of the highest upward-facing face of this surface at table point (x, y); false if there is none there. Used to seat a turntable in the playfield.
   bool SurfaceHeightAt(double xU, double yU, double &zU) const override;
   // ContactSurface
   void Refresh(SurfaceContact &it, double ballR, double reachM, const RubberContact::V3 &c) const override;   // the faces the ball can reach this cycle
   void StepPieces(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, int seg, const RubberContact::RidgeStart &rs, std::vector<RubberContact::StepPiece> &out) const override;   // step pieces (runs/2026-11-22-ringcap)
   void LinkWindows(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c0, const RubberContact::V3 &c1, std::vector<RubberContact::LinkWindow> &out) const override;   // link_windows (rule T)
   RubberContact::TubeProbe ProbePatch(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const override;
   RubberContact::TubeProbe ProbePatches(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, std::vector<RubberContact::TubeProbe> &out, bool startPressed) const override;   // the patch list (BarsTriangles / BarsTube)
   RubberContact::TubeProbe ProbeList(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, std::vector<RubberContact::TubeProbe> *out, bool startPressed) const;   // ProbePatch's answer; out (optional): the patch list; startPressed: FeatureProbe's (StaticSurfaceDesign 11.3 rule c)
   double QueryRoom(const SurfaceContact &it, const RubberContact::V3 &c) const;   // local_hit (OnePlane): a static mesh's room in the ball's face query (-1 none)
   const CoreSurf::Object *HeldMesh(double &rho) const override;   // the one held path (HeldReadDesign 2, P1a): a static mesh's feature object and edge radius
   const std::vector<int> *HeldMeshList(const SurfaceContact &it, RubberContact::V3 &c0, double &reach) const override;   // its feature list this cycle (centre, travel bound)
   bool HeldQuery(const SurfaceContact &it, RubberContact::V3 &c0, double &reach) const override;   // compact_contact (a static tube): the ball's query this cycle (centre, travel bound)
   bool HeldTube() const override { return m_surface == nullptr && !CordModel(); }   // brief_heldB: a static tube (not a cord band)
   int HeldSet(const RubberContact::BallSI &bs, const SurfaceContact &it, std::vector<int> &held, RubberContact::V3 &c0, double &reach) const override;   // compact_contact: a static tube's held set for the cycle (TubeHeldSet)
   void HeldStepPieces(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, int seg, const RubberContact::RidgeStart &rs, const std::vector<int> &held,
                       std::vector<RubberContact::StepPiece> &out) const override;   // the step-start entries over the held features (heldplan piece B)
   RubberContact::TubeProbe HeldProbePatches(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, const std::vector<int> &held, std::vector<RubberContact::TubeProbe> &out) const override;   // a static tube's held read (BarsTubeHeld)
   bool OnePlane(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, double reach, const RubberContact::V3 &n) const override;   // local_hit build 2: the faces in reach one plane
   RubberContact::TubeProbe Probe(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const override;   // the nearest point of one surface contact (tube or faces)
   RubberContact::TubeProbe ProbeNearest(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const override;   // the same over the whole query list (push-out)
   double LayerM() const override;
   // shared_finder (to-do 1.34, piece P1): builds the index over every static mesh host once. atLoad: the call at the end of the table's load (PhysicsEngine), which drops
   // any index left from a previous table first; the call at each cycle's gather is a no-op once built (it builds only if the load call did not run)
   static void FinderBuild(bool atLoad = false);
   // check mode (VPX_FINDER_CHECK=1, diagnostics only): once per engaged ball and cycle, every enabled mesh object with a face within the ball's radius must be among the ball's
   // gathered surfaces (items) and found by the index's object tree
   static void FinderCheckGather(const HitBall *ball, const std::vector<SurfaceContact> &items, const RubberContact::V3 &c, double ballR);
   // shared_finder piece P2a (runs/2026-11-11-finder/design.md section 3): the per-cycle query of one engaged ball at the cycle start (centre c, radius R + reach, v the
   // ball's velocity at the cycle start, dt the cycle), kept for the cycle; the ball's surface items point at it (SurfaceContact::finderQ). In P2a nothing reads its result
   // except check mode and the timing counters, so no result changes.
   // the energy reach: travelM >= 0 is the ball's travel from its energy (ContactSystem ReachEnergy, the cycle's grouping), the query's reach, once at the cycle start before any
   // solve; -1 = the speed and last cycle's acceleration (ContactReachM), as before
   static void FinderQuery(const HitBall *ball, const RubberContact::V3 &c, const RubberContact::V3 &v, double ballR, double dt, double travelM = -1.0);
   // shared finder P2b: the query finds every static mesh contact. FinderQueryAt: a query of a ball around c, radius ballR + extM, with no
   // cycle bookkeeping (a free ball's engagement test, a new contact). FinderBind: the ball's items point at its query, and each static mesh item reads that object's faces from it.
   // FinderHosts: the static mesh hosts the ball's query found, in load order.
   static void FinderQueryAt(const HitBall *ball, const RubberContact::V3 &c, double ballR, double extM);
   static void FinderBind(const HitBall *ball, std::vector<SurfaceContact> &items, bool cycleItems);   // cycleItems: the engaged ball's own set (kept for the re-query's count)
   static void FinderBindOne(const HitBall *ball, SurfaceContact &it);
   // the ball's inside check: the inside check of the ball's own cycle query at c (the same rule as FinderInside, which calls it), for a ball whatever its items; a ball with no query does nothing
   // c: the attempt's start, move: its move (the end is c + move; the stray is formed as (c - c0) + move, FinderInsideQ)
   static void FinderInsideBall(const HitBall *ball, const RubberContact::V3 &c, const RubberContact::V3 &move);
   // the inside check's rounding room: the group step's count of additions to the ball's kept position (live: GroupStep::Ball::adds while it steps the ball; nullptr at its end,
   // the count kept for the rest of the cycle); returns the count so far since the query's centre (0 for a ball with no query)
   static int FinderAddsBind(const HitBall *ball, const int *live);
   // the energy reach's fault test at an accepted ball position (the group step's kept centre after a step: GroupStep::Group::acceptedAt): q the ball's query (FinderQOf; nullptr: none), c the
   // kept centre. Outside the energy bound (q->reach, with the rounding room): a fault, logged (rule 8). Nothing is re-queried: the trial checks (FinderInsideQ) did that
   static void FinderAccepted(void *q, const RubberContact::V3 &c);
   static void *FinderQOf(const HitBall *ball);   // the ball's cycle query (a FinderBallQ) for FinderAccepted, nullptr when the finder is off or the ball has none
   static void FinderHosts(const HitBall *ball, std::vector<ContactHost *> &out);
   // contact table (KeepDesign 2.8b-c): the finder's object tree also holds every non-mesh host (TableBox: band < 0, its m_hitBBox in metres) and every cord band with its cull box
   // (band = its g_cullBands index), built whole by TableTree over the mesh objects and these (FinderObjIndex keeps its meaning: mesh objects only). TableQuery: a ball's one query
   // of the cycle, every item within r of c (switched-off objects filtered: m_enabled; the caller filters m_set.contact): the non-mesh hosts to hosts, the bands to bands, the mesh objects
   // kept as the ball's candidates for FinderQuery's walk this cycle. TableCandAll: no bound, FinderQuery walks the whole tree
   struct TableBox { ContactHost *host = nullptr; int band = -1; RubberContact::V3 lo, hi; };
   static void TableTree(const std::vector<TableBox> &items);
   static size_t TableQuery(const HitBall *ball, const RubberContact::V3 &c, double r, std::vector<ContactHost *> &hosts, std::vector<int> &bands);
   static void TableCandAll(const HitBall *ball);
   // shared_finder re-engage (runs/2026-11-13-finder-reengage/design.md): an object the inside check's re-query found that is not among the ball's surfaces is recorded for engagement;
   // the group step takes it (FinderTakeReachable: the recorded hosts the step's path can reach) and joins it mid-step. FinderPendAny: some ball has one recorded. One not taken by the ball's next query is
   // a fault, logged and counted ("not handled"). FinderJoinNote: counters of the joins (kind: the host's surface kind; ns: the join's own time, 0 when not timed)
   static bool FinderPendAny();
   static void FinderTakeReachable(const HitBall *ball, const RubberContact::V3 &s0, const RubberContact::V3 &s1, double R, std::vector<ContactHost *> &out);   // build 3: the recorded hosts whose box the step's path s0 -> s1 (grown by R) reaches, taken; the others stay pending this cycle
   static void FinderJoinNote(const std::string &kind, bool againAttempt, bool insideAtStart, double ns);
   static void FinderJoinNotHandled(const HitBall *ball, const std::string &host, const char *why);
   static void FinderJoinCapHit(long n);
   static void FinderJoinTiming(double setupNs, double rerunNs, long reruns, double stepsNs);   // VPX_CHECK_PROFILE: a cycle with a join: its setup and re-run attempts' time, and its whole group step time (worst kept)
   static void FinderJoinTouched(int items, int touched);   // the contacts joined in an island's cycle, and how many of them were touching at the end of some step of it
   int FinderObjIndex() const override { return m_surface != nullptr ? m_surface->fobj : -1; }
   // mesh holes and the overlap repair (meshholes.cpp): the faces, changed in place at load before the finder's tree; then linked again and the box recomputed
   const std::shared_ptr<RubberSurface> &MeshSurface() const { return m_surface; }
   const std::string &MeshKind() const { return m_surfaceKind; }
   double ThicknessMm() const { return m_set.thicknessMm; }
   int MeshRelink() { m_linkOver = m_surface->Link(); CalcHitBBox(); return m_linkOver; }   // returns the edges on more than two faces
   // the finder's totals (query cost, re-queries), once a second of table time and when the table closes
   static void FinderTotals(bool force);
   // the snapshot self-test only (VPX_SNAPSHOT_TEST; ContactSystem SaveStart / RestoreStart): every ball's finder record and the finder's cycle count, as the cycle starts, and put back
   static void FinderSnapSave();
   static void FinderSnapRestore();
   static void FinderTabTake(uint64_t &checks, uint64_t &fills, uint64_t &reads);
   double m_tableMu = 0.3;   // a playfield host: the table's friction (the default mu of its material)
   static bool ContactPairModel(const HitBall *a, const BallS &b);   // both balls are contact-held and ball contact is on: the force model handles the pair, not the stock collision

   BandInfo GetBandInfo() const { return m_info; }
   SlingInfo GetSlingInfo() const { return m_slingInfo; }
   int PtCount() const { return (int)m_ptsSI.size(); }
   bool IsBand() const { return m_set.band; }   // found from its shape at load (DetectBand)
   float BandSectionU() const;                  // band_section_mm in VPX units for the drawn band, 0 = the rubber's Thickness
   int BandSwitchCount() const { return (int)m_switches.size(); }
   bool BandSwitchClosedAt(int i) const { return i >= 0 && i < (int)m_switches.size() && m_switches[i].closed; }
   using StopResolver = std::function<bool(const std::string &name, bool hasRadius, double radiusIn, double &x, double &y, double &r)>;
   void SetStopResolver(StopResolver f) { m_stopResolver = std::move(f); }   // band_stops entries that name a table object are looked up by the rubber's owner
   void BandSwitchesAttach(const std::vector<Primitive *> &blades);   // switch blades behind the band that only the script reads (collision off on them)
   void SetSlingEnabled(bool on) { if (m_slingPlate != nullptr) m_slingEnabled = on; }
   bool SlingTriggerPending() const { return m_slingTriggerReq; }
   void SlingTrigger() { if (m_slingPlate != nullptr) m_slingTriggerReq = true; }   // script: fire one coil pulse (taken at the next physics cycle)
   // For the renderer: whether the band is deflected or ringing, and where the rendered ring centred at c (table units) goes: the shift of its centre
   // and the rotation (row-major 3x3) of the ring about it. False = this ring does not move.
   bool BandAnimating() const { return BandFixedActive(); }
   bool BandFixedActive() const;   // its cord has something to draw
   void BandFixedDrawPrepare() const;
   bool BandDeformAt(const Vertex3Ds &c, Vertex3Ds &shift, float rot[9]) const;
   int GetType() const override { return e3DLine; }
   void Collide(const CollisionEvent &) override {}   // (no stock search finds it: the contact system engages the balls near it)
   MoverObject *GetMoverObject() override { return &m_mover; }
   // Sling: the table's primitives for the plate and the switch blades (found by name by the Rubber). Turns their collision off and places the plate.
   void SlingAttach(Primitive *plate, const std::vector<Primitive *> &switches);
   void CalcHitBBox() override;
   void DrawUI(std::function<Vertex2D(Vertex3Ds)> project, ImDrawList *drawList, bool fill) const override;

   void SetEventCarrier(HitObject *carrier) { m_eventCarrier = carrier; }   // a wall / primitive / ramp host: its first stock collider carries the part's hit event settings
   HitObject *HitEventObject() const override;

private:
   void Reload() const override;
   void DetectBand();
   void SlingFinish();                     // the table's primitives follow the plate and the switches
   struct BandSwitch;
   void SwitchPlace(BandSwitch &sw) const;   // find the span a blade senses and the side it is on
   void SwitchesFinish();                   // the blades follow the band
   void SlingPlace() const;   // put the plate so its face is slingGapMm from the band (from its table pose, so it can be repeated when the gap changes)
   friend class BandMover;
   friend void HitRubberBandBallDeleted(HitBall *ball);
   friend void HitRubberContactRelease(HitBall *ball, const char *why);
   friend struct ContactSystemImpl;   // the contact system steps the contact-held balls (contactsystem.cpp)
   // A ball on a band: the contact system steps the cord with its balls (CordIsland), with the band's state kept in the cord between cycles.
   bool BandWants(const HitBall *ball) const;
   bool BandEngage(HitBall *ball);
   void BandRelease(HitBall *ball, const char *why);
   void BandReleaseAll(const char *why);
   void BandAdvance(const float dtime);
   // The cord in the group step (cordband.h; docs/unified-physics/GroupStepDesign.txt 8, 11): the contact system steps it with its balls
   ContactSurfaceHost *BandHost() override { return this; }
   bool CordOn() const { return m_cord != nullptr; }
   bool CordModel() const { return m_set.band && m_bandPosts.size() >= 2; }   // this band runs on the cord: the contact system takes its balls (BandQuery), no stock collision
   CordBand *Cord() const { return m_cord.get(); }
   void CordEnsure();                  // the cord from the band's posts, plate and switches
   double CordRing(double loopM, double rcM, double EA) const;   // the ring's inner diameter, inches: band_ring_in, or the standard size for this loop
   void CordBegin();                   // once per cycle, before the step: the script's trigger, the switches, the driver
   void CordFinish(float dtime);       // once per cycle, after: the script's events, the table's primitives
   void CordSolveFailed(const char *why);
   bool m_cordStepped = false;         // the contact system stepped the cord with its balls this cycle
   std::shared_ptr<CordBand> m_cord;
   int m_cordFired = 0;

   // resolver for band_stops entries "Post7" or "Post7, r" (hasRadius / radiusIn: an explicit radius was given; false = not found or no radius of its own;
   // x, y, r in VPX units)
   StopResolver m_stopResolver;
   std::set<std::string> m_stopWarned;   // names already reported as not found (once each)

   // check mode (VPX_FINDER_CHECK=1): at one evaluation of this mesh, every face within the ball's radius (a full scan) against today's list (it.Faces(c)) and the index
   void FinderCheck(const SurfaceContact &it, const RubberContact::V3 &c, double ballR, int evalKind) const;
   // shared_finder P2a (design.md section 4): the inside check of one evaluation at ball centre c: outside the ball's query volume, the query runs again around its centre
   // with radius R + 2 x the stray (counted; nothing reads the result in P2a)
   // (move: a point given as start c plus a move, as FinderInsideBall; zero for a point)
   void FinderInside(const SurfaceContact &it, const RubberContact::V3 &c, const RubberContact::V3 &move = RubberContact::V3()) const;
   // the inside check itself (q: a FinderBallQ), one rule for FinderInside and FinderInsideBall: every point they check is a solver trial (a probe, a path test, an attempt's end), not a
   // ball state: outside the query it is re-queried and, for an energy query, counted (trial re-queries); a fault is only an accepted position outside the bound (FinderAccepted)
   static void FinderInsideQ(void *q, const RubberContact::V3 &c, const RubberContact::V3 &move);
   static bool FinderSame(const HitBall *ball);   // reads piece 4: the ball's query this cycle found the same objects and faces as its last one (no re-query since)
   static void FinderRun(void *q, double r, bool cand = false);   // cand (contact table): walk only the ball's candidate mesh objects of this cycle's TableQuery, not the tree   // the query itself (q: a FinderBallQ), radius r around its centre
   std::shared_ptr<RubberSurface> m_surface;   // a wall / primitive host: its faces (m_pts is then empty)
   int m_linkOver = 0;                         // edges on more than two faces, counted when the faces' shared edges are built at load (Link)
   int m_coreObj = -1;                         // static features piece 2: this mesh's object in CoreSurf::TheWorld().objs, set at FinderBuild (the compare mode's read; -1 none)
   int m_tubeObj = -1;                         // build 1 (brief_b1): a static rubber's object (its shape table, BuildRubberFeatures) in CoreSurf::TheWorld().objs, set at FinderBuild; read only by VPX_TUBE_TABLE_CHECK (-1 none)
   mutable bool m_linkNoticed = false;        // that count reported (log and screen) at the first ball near the surface, once
   HitObject *m_eventCarrier = nullptr;        // see SetEventCarrier
   std::vector<Vertex3Ds> m_pts; // closed loop, last = first
   RubberContact::TubePre m_tubePre;       // what ProbeTube precomputes from m_ptsSI
   // shared_finder P5: each segment of the (static) centreline is a piece of this tube host, its box the segment's end points grown by the tube radius; one box tree over them
   // (4 per leaf), built once at load. A ball's query finds the segments within its volume (SegsFor); the tube readers read that list in place of the whole tube. Cord bands keep the whole tube (P7).
   std::vector<RubberSurface::FinderNode> m_segNodes;
   std::vector<int> m_segOrder;
   bool SegsOn() const;   // the finder is built and not a cord band
   void SegQuery(void *t, const RubberContact::V3 &c0, double cov) const;   // t: a TubeSegQ; every segment whose centreline lies within cov of c0, in index order
   const std::vector<int> &SegsFor(const SurfaceContact &it, const RubberContact::V3 &c, double need, double *covAt = nullptr) const;   // the ball's segments, every one within need of c among them (re-queried if not)
   void *SegQFor(const SurfaceContact &it, const RubberContact::V3 &c, double need) const;   // SegsFor's query (a TubeSegQ)
   const std::vector<int> &RubberFeatsFor(const CoreSurf::Object &o, const SurfaceContact &it, const RubberContact::V3 &c, double need, RubberContact::V3 &c0, double &room) const;   // build 2: SegsFor's list as shape-table features (c0, room: where it is complete)
   const CoreSurf::Object *RubberTable() const;   // build 2 ([Contact] tube_shared_read 1): a static rubber's shape table read in play; null: today's tube read (key 0, a cord band, a mesh, no table)
   RubberContact::TubeProbe ProbeSegs(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, double need, const std::vector<int> *&segs) const;   // ProbeTube's exact answer from the list
   void TubeStepPieces(const RubberContact::BallSI &bs, const RubberContact::V3 &c, int seg, const std::vector<int> &segs, std::vector<RubberContact::StepPiece> &out) const;   // StepPieces' tube entries over segs
   bool TubeHeldQuery(const SurfaceContact &it, RubberContact::V3 &c0, double &reach) const;   // compact_contact (brief_heldB): a static tube's ball query this cycle
   std::vector<RubberContact::V3> m_ptsSI; // the same in metres (pivot-free world frame), for the solve
   double m_radiusSI = 0.0;                // tube radius, m
   float m_radius;               // tube radius, VPX units
   std::vector<BandPost> m_bandPosts;
   std::vector<BandSpan> m_bandSpans;
   BandMover m_mover{ this };
   BandInfo m_info;
   std::vector<BandBall> m_engaged;       // the balls on the band, one per span
   mutable Primitive *m_slingPlate = nullptr;
   mutable std::vector<Primitive *> m_slingSwitches;
   mutable Vertex3Ds m_slingBase;          // the plate's position as the table has it
   mutable double m_slingGapTableMm = 0.0; // the face-to-band gap at that position, mm
   mutable double m_slingPlacedGapMm = -1.0;
   // the sling's plate body, driver and switches (see hitsling.h)
   struct BandSwitch
   {
      Primitive *prim = nullptr;
      float baseTransX = 0.f;      // the table's TransX: the blade's resting value; the engine slides it with the band
      int span = -1;               // the span of the band it senses (index into m_bandSpans)
      double f = 0.0;              // where it senses the band: fraction of the span chord
      double bx = 0.0, by = 0.0;   // unit vector from the band toward the blade (behind the band): the band pushed this way closes the switch
      double axisProj = 0.0;       // the blade's own X axis dotted with that vector: how far TransX must move for a given push
      bool coil = false;           // a sling switch: wired to the coil driver (the others are read by the script only)
      bool legacySign = false;     // a sling switch: TransX decreases with the push (the table authors orient the blades that way)
      bool closed = false;
      double dispM = 0.0;          // band displacement toward the blade at the switch, m
      float shownTransX = 0.f;
   };
   mutable std::vector<BandSwitch> m_switches;
   mutable int m_slingSpan = -1;                 // the span the plate faces
   mutable double m_slingNx = 0.0, m_slingNy = 0.0;   // unit normal of that span, from the plate toward the band
   SlingPlate m_plate;
   SlingDriver m_driver;
   bool m_plateConfigured = false;
   bool m_slingEnabled = true;
   bool m_slingTriggerReq = false;   // SlingTrigger() was called; consumed by SlingAdvance
   bool m_slingAnyClosed = false;
   SlingInfo m_slingInfo;
   // the plate's geometry (SI), measured when the plate is placed: the face at band height is at originN + a / cos(phi) + h tan(phi) from the rest centreline
   mutable bool m_plateGeomValid = false;
   mutable double m_plateOriginN = 0.0, m_plateA = 0.0, m_plateH = 0.0;   // pivot axis place, face offset from the axis, band height above the axis
   mutable double m_plateRest = 0.0;                                       // the plate's angle at rest from the touching pose (RotX = 0), rad, <= 0: turned back for the gap
   mutable double m_plateF0 = 0.5, m_plateF1 = 0.5;                        // the face's extent along the span, fractions of the chord
   mutable float m_slingShownRotX = 0.f;
};

// A ball being deleted must not stay engaged with a band
void HitRubberBandBallDeleted(HitBall *ball);
// A force-model contact (not a band) holds this ball / releases it: the flipper takes over a ball that touches its bat.
bool HitRubberContactHolds(const HitBall *ball);
void HitRubberContactRelease(HitBall *ball, const char *why);
