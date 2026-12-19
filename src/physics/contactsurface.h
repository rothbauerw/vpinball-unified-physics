#pragma once
// A surface a ball can touch (docs/unified-physics/archive/UnifiedContactDesign.txt, "Surface"): static geometry or a driven one (the turntable's disc). The contact system asks it for the nearest
// point, normal and curvature of the part of the surface near the ball (Probe), and, for a surface that moves, the velocity of the surface at the contact and the reaction
// on it. The contact law (Hertz + damping + Mindlin + twist + rolling resistance) and the integration are the same for every surface and live outside.
//
// Implemented by the hosts (contacthost.h): ContactSurfaceHost (a rubber tube, the faces of a wall, primitive, ramp or the playfield) and ContactPartHost (a moving part). The unified engine's own surfaces
// (playfield mesh, ramps, wall and primitive meshes) will implement this interface directly.

#include <string>
#include <vector>
#include "physics/rubbercontact.h"
#include "physics/contactlist.h"

#include <cstdint>

class ContactSurface;
class HitObject;
class HitBall;
class ContactMovingPart;
struct RubberObjectSettings;
namespace CoreSurf { struct Object; }
namespace GroupStep { struct Hit; struct CompactRec; }

// One owned record on the heap (KeptRead, KeptHeld, KeptGap): its address stays while it lives (a group binds it for a cycle). A copy deep-copies into the record already there
// (made if none; none copied: freed, null), a move takes it, the owner's end frees it. Read through the pointer (null = none). Members defined in contactsystem.cpp, which sees
// every T (an incomplete T here), with one instantiation per T there
template <class T> struct Owned
{
   Owned() = default;
   Owned(const Owned &o);
   Owned(Owned &&o) noexcept;
   Owned &operator=(const Owned &o);
   Owned &operator=(Owned &&o) noexcept;
   ~Owned();
   void Set(const T &x);         // a copy of x into the record (made if none)
   void Reset(T *n = nullptr);   // free the record, take n
   operator T *() const { return p; }
   T *operator->() const { return p; }
private:
   T *p = nullptr;
};

// reads piece 4 (ReadsDesign 2): the written result of a contact's last Accept in a cycle (GroupStep::Group::Written), kept for the next cycle's start with what it was read at. The
// next cycle takes it instead of reading again only while every input of the read is unchanged (contactsystem.cpp KeptCheck)
struct KeptRead
{
   Owned<GroupStep::Hit> h;       // the read (null = none)
   RubberContact::V3 c, c2;       // the ball's centre then (a ball pair: the centre of its first ball, c2 of its second)
   const void *ballA = nullptr;   // a ball pair: its first ball then (the read's direction)
   uint64_t cycle = 0;            // the contact cycle it was written in
   uint64_t epoch = 0;            // the settings' reload count then (ReloadChangedIni)
   bool full = true;              // a moving part's surface: the part was stepped with its balls the whole cycle (not advanced alone after)
   void Clear();
};

// step 3a piece 3 (brief_held4.md, StaticSurfaceDesign 11.5): a fixed surface contact's held record (GroupStep::CompactRec), kept between steps and cycles and bound to the group's item
// each cycle (SetShapeItem); built again only after an event. Owned (copied only by the snapshot self-test's save and restore: no per-cycle copy). epoch: the settings' reload count
// it stands for (ReloadChangedIni ends it)
struct KeptHeld
{
   Owned<GroupStep::CompactRec> r;
   uint64_t epoch = 0;
};

// contact identity P1 (ContactIdentityDesign 5.5, AGREED 2026-12-11: THE BALL holds the list; brief_cidp1): one contact's friction memory between cycles, an entry of the ball's
// contact list (BallContact::mem), tagged by the object it touches. A storage move, nothing behaves differently: the fields below were SurfaceState's (per row and surface: touching
// .. ktb) and a ball pair's record's (BallPairState: its RubberState st, inContact, used, endDepth, endHeld, kr, which was a global list, g_ballPairs). A ball-ball contact's entry is
// held by the lower-numbered ball (Ball::m_id). An entry exists once a cycle wrote it; an absent one reads as the defaults (BallContact::MemOr). A row's entries go with the row
// (TableFree, TableTake: a new row starts from no memory, as its SurfaceState did); a pair's entry goes when a cycle did not use it (ApplyReleases, as the record did)
struct ContactMem
{
   static constexpr int kBallPair = -1;   // surf of a ball pair's entry
   const void *obj = nullptr;     // the object touched: a ContactSurface (a static shape, a part's surface; surf its surface index), or the other ball (a HitBall, surf = kBallPair)
   int surf = 0;
   bool touching = false;         // a ball pair: in contact at the cycle's end (BallPairState::inContact)
   RubberContact::V3 xi;
   RubberContact::RollAngle ra;   // the rolling and twist springs' angles then (roll_model 1)
   bool lasting = false;          // lasting_rule: the contact was lasting at the last step (GroupStep::Item::lasting); read only while touching
   RubberContact::SlipMem sm;     // friction_edge: the last accepted step's grip / slip record (GroupStep::Item::sm); read only while touching
   double reff = 0.0;             // a surface: the effective radius the touch took when it started, held for the life of the touch (ring_model)
   double kb = 0.0;               // the bend in series this touch started with (a part's surface)
   double ktb = 0.0;              // and its bend across the normal, in series with the shear spring (a wire switch's bent wire)
   // a ball pair's entry only (the rest of its record): its balls in the read's order (a < b by address, as before), whether this cycle used it, its depth and stored energy at the
   // last cycle's end, its last written read of the cycle (reads piece 4)
   const HitBall *pa = nullptr, *pb = nullptr;
   bool used = false;
   double endDepth = -1.0, endHeld = 0.0;
   KeptRead kr;
   // contact identity 2b-1 (ContactIdentityDesign 5.5, brief_cidp2b1): a static surface's contacts with the ball at the cycle's last accepted step's end (GroupStep::Item::cl),
   // formed and matched at events (ContactList); empty while not touching
   std::vector<ContactList::Entry> cl;
};

// What the group step keeps of a touch between cycles, per surface, beside the ball's contact list (ContactMem: touching, the stretch, the held radius and stiffnesses moved there,
// contact identity P1)
// kept gap (StepListDesign 8.3, s8b): a surface's kept state for its untouched step starts (GroupStep::Item::gapG0, gapC0, gapR0), carried from a cycle's end to the next
// cycle's start: the gap g0 of its last step-start read, the ball's centre c0 then in the surface's own frame and radius R0 (on: one kept), and its kept pieces (pk: each
// piece's last distance and centre in its read's frame, GroupStep::Item::pk); the cycle it was carried from and the settings' reload count then (stale: another reload, a cycle
// missed, or the ball's static faces found changed: contactsystem.cpp, where the group's item is set)
// its kept pieces (pk): owned on the heap, made at first use and bound to the group's item for the cycle (GroupStep::Item::pk: read and renewed in place, no copy; the rows
// can move inside a step, a mid-step join, the record does not); copied only by the snapshot self-test's save and restore, as KeptHeld
struct KeptGap
{
   double g0 = 0.0, R0 = 0.0;
   RubberContact::V3 c0;
   uint64_t cycle = 0, epoch = 0;
   bool on = false;
   Owned<RubberContact::PieceKeep> pk;
   void ClearPieces() const;   // (none kept: p, o, gMin, gC cleared in place)
};

struct SurfaceState
{
   KeptRead kr;                     // reads piece 4: this surface's last written read of the cycle, for the next cycle's start
   KeptHeld held;                   // step 3a piece 3: a fixed surface's held record (compact_contact), kept until an event
   KeptGap keptGap;                 // kept gap (StepListDesign 8): the untouched start's kept gap, centre and pieces, for the next cycle's start
   KeptRead endKept;                // B1 (StepListDesign 15): a fixed surface's written result's step-start entries from the touch check's end measure at the cycle's last Accept
                                    // (GroupStep::Group::EndKept), its centre and cycle; the next cycle's first step takes them while the kept read stands (none: null)
};

// What one ball has with ONE surface: the material parameters, the shear state kept between cycles, and the faces near the ball this cycle.
// (ContactReachM, the one reach rule, is in rubbercontact.h: pure SI, shared with the group step)

struct SurfaceContact
{
   const ContactSurface *r = nullptr;
   RubberContact::RubberParams rp;
   double hLayer = 0.0;
   std::vector<int> cand;   // a surface of faces: the faces the ball can touch this cycle (those of candV whose box is within the ball's radius plus its reach of the ball)
   std::vector<int> candV;  // the Verlet list: the faces within the reach plus a margin of where the list was built; cand is filtered from it every cycle
   RubberContact::V3 candC;       // where the list was built and how far it reaches: it stays valid while the ball moves less than candR - the reach asked for (a Verlet list)
   RubberContact::V3 tightC;      // where cand was filtered (it holds every face within the reach plus kTightSkin of there: valid while the ball stays within kTightSkin of it)
   double candR = -1.0;           // < 0 = no list
   static constexpr double kTightSkin = 0.002;   // m
   // the faces to test for a ball at c: the short list while the ball is within the skin of where it was filtered, the whole Verlet list beyond it
   // shared finder P2b (a static mesh host): the ball's per-cycle query's faces of this object (qFaces, set by ContactSurfaceHost::FinderBind; a re-query refreshes it in place)
   const std::vector<int> &Faces(const RubberContact::V3 &c) const { return qFaces != nullptr ? *qFaces : (c - tightC).Length() <= kTightSkin ? cand : candV; }
   // no face within reach: the surface has nothing to probe this cycle
   // static features piece 4e (static_features = 1, an object read by its features): no feature in the ball's list of this object
   bool NoFaces(const RubberContact::V3 &c) const { return candR >= 0.0 && (qFeats != nullptr ? qFeats->empty() : Faces(c).empty()); }
   bool touching = false;         // in contact at the last substep (a hit event is a transition to touching)
   SurfaceState gs;               // the group step's state of this surface; a moving part on the group has one per surface: the first here, the others in gsMore (sized between cycles, GroupSurfaces)
   std::vector<SurfaceState> gsMore;
   SurfaceState &Surf(const int s) { return s == 0 ? gs : gsMore[s - 1]; }
   const SurfaceState &Surf(const int s) const { return s == 0 ? gs : gsMore[s - 1]; }
   double endDepth = 0.0;         // the energy check: its depth at the end of the last cycle (m)
   double hcStep = 0.0, hcSpeed = 0.0, hcDelta = 0.0;   // the arrival-time loop's step for this contact and the speed and compression it was computed for (it is reused while they hold)
   double fnLast = 0.0;           // normal force of this contact at the last substep (N): the resting test compares the ball's leftover force with it
   bool hcRest = false;           // hcStep came from the resting rule   // 6-ball stall: hcStep came from the resting (quasi-static) rule
   bool partOut = false;          // island reach: a moving part this ball cannot reach this cycle, solved in another island or alone: left out of this ball's solve (cleared at the cycle's end)
   bool partOutLast = false;      // it was left out last cycle (the next cycle's check: the ball must not be inside it)
   double reachGap = 0.0;         // PartsInSolve: the gap to this moving part ReachLinks probed at this cycle's start (m; reused by PartsInSolve, no second probe)
   bool solveOutLast = false;     // PartsInSolve left this part at rest out of the ball's island solve last cycle (the next cycle's check: the ball must not be inside it; diagnostics)
   bool partTouching = false;     // a moving part's own release-gap hysteresis for its Hit event (HingePart::Part::Contact)
   double endHeld = -1.0;         // one entry per ball: the energy check: what this contact held at the end of the last cycle, J (< 0 = no cycle yet: its first sight)
   bool cycleTouched = false;     // one entry per ball counters: touched at any step of this cycle (diagnostics only)
   // The last probe of this surface in the arrival loop: the gap (m, < 0 = overlap; probeT < 0 = none yet this cycle), where the ball was and when (s into the cycle). A static
   // surface's gap can shrink by no more than the ball has moved since, so a surface the ball cannot reach in the rest of the cycle is not probed again (ProbeBody).
   double probeGap = 0.0, probeT = -1.0;
   void *finderQ = nullptr;       // shared_finder: the ball's per-cycle query (contactsurfacehost.cpp FinderBallQ), set at each cycle's gather and at engagement (ContactSurfaceHost::FinderBind); null = none
   const std::vector<int> *qFaces = nullptr;   // shared finder P2b: this static mesh object's faces in the ball's query (Faces reads it in place of cand / candV); null = today's lists
   const std::vector<int> *qFeats = nullptr;   // static features piece 4e: with static_features = 1, this object's features in the ball's query (NoFaces reads it); null = faces
   int qObj = -1;                 // piece 4e: the finder object index the item was bound to (FinderBind; the bound item's key); -1 = not bound
   RubberContact::V3 probeC;
   bool outRow = false;           // contact table (KeepDesign 2.8c): a moving part left out of the ball's group at the gather (partOut), kept as its row and reset as a new row is; out of the
                                  // solve (BallContact::Rows skips it) until the next cycle's part test takes it back or frees it
   // reads piece 4 (ReadsDesign 6, the grouping's part read): a moving part's lower bound on its gap to the ball (m), lowered once per cycle by the ball's actual move and the part's
   // surface move bound; where the ball was when it was last lowered or measured, and that cycle. lbParked: the row was parked (outRow) at the last cycle's gather. Carried across
   // the park and the take-back (TableFresh)
   double lbGap = 0.0;
   RubberContact::V3 lbC;
   uint64_t lbCycle = 0;
   bool lbOn = false, lbParked = false;
   double lbMove = 0.0;           // the part's surface move bound over the cycle lbMoveCycle (EnergyMove at that cycle's start and table energy): the next cycle's lowering
   uint64_t lbMoveCycle = 0;
   bool lbSkipped = false;        // this cycle's grouping took lbGap for the gap (no read; reachGap = lbGap): the check mode reads the true gap to verify the skip
};

class ContactSurface
{
public:
   virtual ~ContactSurface() = default;
   virtual const std::string &Name() const = 0;
   // The faces (or the part of the geometry) the ball can reach this cycle: within ballR + reachM of c (metres)
   virtual void Refresh(SurfaceContact &it, double ballR, double reachM, const RubberContact::V3 &c) const = 0;
   // shared_finder: this surface's index in the finder's objects (a static mesh host in the index), -1 = not in it (its own finder)
   virtual int FinderObjIndex() const { return -1; }
   // The nearest point of the surface to a ball at c
   virtual RubberContact::TubeProbe Probe(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const = 0;
   // The push-out's rows at the BallSI's radius (R + reach; contactsystem PushOut; HeldReadDesign 4, 5), geometry only: every piece within it, each its own nearest point and
   // distance (a table: CoreSurf::FeaturePieces in its frame, a closed edge one per arc; a part's own geometry: ContactMovingPart::ProbeNearest per surface; ContactSurfaceHost,
   // ContactPartHost)
   virtual void PushPieces(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, std::vector<RubberContact::TubeProbe> &out) const = 0;
   // The same, as the group step's law reads it: the ball's contact patch has a size, so a fold under it pushes along the patch's average (a static host: rubbercontact.h BarsTube, BarsTriangles)
   virtual RubberContact::TubeProbe ProbePatch(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const { return Probe(bs, it, c); }
   // The patch list (runs/2026-11-22-per-peak plan 3.1): one entry per pressed patch, each its own depth, normal and gradient over that patch only; one patch: exactly ProbePatch's
   // answer. Returns ProbePatch's merged answer and fills the list beside it (RubberContact::PatchPieces: each entry's pieces)
   virtual RubberContact::TubeProbe ProbePatches(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, std::vector<RubberContact::TubeProbe> &out, const bool /*startPressed*/) const   // (startPressed: the end read of a contact pressing at its step's start, StaticSurfaceDesign 11.3 rule c; the feature read's only)
   {
      const RubberContact::TubeProbe pr = ProbePatch(bs, it, c);
      out.assign(1, pr);
      RubberContact::PatchPieces().One(pr.overlap && pr.seg >= 0 ? pr.seg : RubberContact::PatchPieceList::kNoPiece, pr.delta, pr.normal);
      return pr;
   }
   // the one held path (HeldReadDesign 2, P1a): a static mesh read by its features hands the path its feature object and edge radius rho (HeldMesh; null: not one, or its
   // feature read off) and the ball's feature list of it this cycle with the query's centre c0 and travel bound reach (HeldMeshList; null: none). The path itself (the chooser
   // CoreSurf::HeldSetReach, the round's CoreSurf::HeldMeshRead) is GroupStep::Shape's (contactsystem.cpp SurfaceShape). HeldStepPieces: StepPieces over the held features alone
   // (the step start of a held record, heldplan piece B)
   virtual const CoreSurf::Object *HeldMesh(double & /*rho*/) const { return nullptr; }
   virtual const std::vector<int> *HeldMeshList(const SurfaceContact & /*it*/, RubberContact::V3 & /*c0*/, double & /*reach*/) const { return nullptr; }
   virtual bool HeldTube() const { return false; }   // (brief_heldB: a static rubber's held record: VPX_COMPACT_CHECK's 'source tube' class)
   virtual void HeldStepPieces(const RubberContact::BallSI & /*bs*/, const SurfaceContact & /*it*/, const RubberContact::V3 & /*c*/, int /*seg*/, const RubberContact::RidgeStart & /*rs*/,
                               const std::vector<int> & /*held*/, std::vector<RubberContact::StepPiece> &out) const { out.clear(); }
   // local_hit (runs/2026-12-04-localhit build 2): every face the ball can press while its centre moves up to reach from c lies in ONE plane, whose normal is n (the held
   // plane of a local hit). False: not one plane, or unknown (not a static mesh, no query, the query's room short of reach)
   virtual bool OnePlane(const RubberContact::BallSI & /*bs*/, const SurfaceContact & /*it*/, const RubberContact::V3 & /*c*/, double /*reach*/, const RubberContact::V3 & /*n*/) const { return false; }
   // step pieces (runs/2026-11-22-ringcap design 2.3-2.7): the step-start lookup's entries for the shared step rule: the surface's convex pieces in the ball's list other than
   // the one its answer comes from (seg) and the pressed ones, each its nearest point's depth and normal; and the ridges of its pressed patches (rs). A surface with none: empty
   virtual void StepPieces(const RubberContact::BallSI & /*bs*/, const SurfaceContact & /*it*/, const RubberContact::V3 & /*c*/, int /*seg*/, const RubberContact::RidgeStart & /*rs*/,
                           std::vector<RubberContact::StepPiece> &out) const { out.clear(); }
   virtual const RubberObjectSettings *Settings() const { return nullptr; }   // the step and rest settings of a surface that has them (rubber, wall, primitive, ramp, playfield, disc); null = none
   virtual bool IsFloor() const = 0;        // a surface a ball rests on: gravity acts in the contact's substeps while one is in the contact
   virtual bool GroupModel() const { return false; }   // a ball on it goes through the group step ([Rubbers] ring_model, GroupStepDesign 14)
   virtual bool IsPlayfield() const = 0;
   // The part object whose script hit event, threshold and duplicate filter a first touch of this surface fires (null = none)
   virtual HitObject *HitEventObject() const { return nullptr; }
   // A part whose motion the contact system integrates (contactmovingpart.h: a gate, a spinner, a jet bumper). It fires its own events.
   virtual ContactMovingPart *MovingPart() const { return nullptr; }
   virtual bool HitEventWanted(const RubberContact::V3 & /*normalToBall*/) const { return true; }
   // A surface that moves: its velocity and angular velocity at a probed contact point (default: at rest), and the reaction of one substep's contact on it
   virtual void VelocityAt(const RubberContact::TubeProbe &, RubberContact::V3 &, RubberContact::V3 &) const {}
   virtual void ApplyReaction(const RubberContact::TubeProbe &, const RubberContact::ContactResult &, double /*ballR*/, double /*h*/) const {}
};
