// license:GPLv3+
//
// The group step (docs/unified-physics/GroupStepDesign.txt; ProjectAssessment-2026-10-27.txt item 0 b): the balls of a touching group and their contacts moved together in one solve,
// so that energy is kept by construction. Balls, fixed surfaces, ball pairs and moving parts.
//
// Laws (the shared contact law restated as stored energy plus losses, design pieces 4 and 5):
//  - normal: F = kH [delta^1.5 + beta reff^1.5 delta^3 / (h - delta)^3] (Hertz plus the thin bonded layer at the thickness left; no layer for steel), stored energy
//    V = kH [0.4 delta^2.5 + beta reff^1.5 W(delta)]. Its losses act on the mid-step compression rate: Hunt-Crossley 1.5 alpha F with F over the step (or Kuwabara-Kono gamma a), plus the
//    flat loss tanDelta sqrt(1.5 F m / delta) where normalLoss is on.
//  - shear: Mindlin's spring kt = 8 G* a shearScale as stored energy 1/2 kt |xi|^2 (xi: the spring's stretch in the contact plane, carried from step to step and turned
//    with the contact, its length kept); a slip past mu N is a loss; the spring's damper shearTan sqrt(kt mt) acts on the mid-step slip rate, spring and damper together
//    within mu N. Mindlin-Deresiewicz: a patch that grows holds the force, one that shrinks holds the stretch (the patch rule, contactlaw.h); what the spring holds only
//    falls by that, a loss, and no force acts along the compression for it.
//  - twist and rolling resistance: today's smooth laws (contactlaw.h) on the mid-step spin: losses.
// Step: each ball's move and spin change over the step are the unknowns (6 per ball: the shear spring ties travel and spin). Each stored energy's force is its discrete
// gradient over the move (Gonzalez: exact differences), every loss acts on mid-step rates, and the shear spring's force is k1 xibar over the step, at the stiffness of the
// step's end. Once the step's equations are solved: energy end = start + drive work - losses, at any step size. The step size is set by accuracy only (ChooseStep). A contact's effective radius, layer and material are held for the life of a touch (taken when it starts),
// so its energy is one function throughout.
// Moving parts (step 1b, GroupStepDesign.txt 10, 18): a Part describes its own bodies' coordinates and unknowns (after the balls'), its stored energy, losses, drives, grip and the facts of its step, and the
// group solves it with the balls (the band cord, cordfixed.h, is the first). A surface it carries says how a point on it moves with each coordinate (Hit's columns); the group does the rest.
// Pure SI maths, no VPX types, no allocation in the step: the offline tests runs/2026-10-29-group-step and runs/2026-10-29-group-band build it.

#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <intrin.h>
#include <cmath>
#include <iomanip>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

#include "physics/contactlaw.h"
#include "physics/rubbercontact.h"
#include "physics/materials.h"
#include "physics/contactlist.h"
#include "physics/pairform.h"
#include "physics/partrecords.h"

extern void (*g_benchEndHook)();   // (VPX_EVAL_PROF, brief2: called by the bench before TerminateProcess; core/playerbench.cpp)

namespace ContactSystem
{
   void NoticeRetired(const std::string &msg);   // contactsystem.cpp: one WARN and one on-screen notice per table start for each text 
}

namespace GroupStep
{
   using V3 = RubberContact::V3;
   using RubberContact::RubberParams;
   constexpr double kPi = 3.14159265358979323846;

   // Storage of a group: grown between cycles (Group::Size, AddShape, AddPart, Configure), never inside a step; an index or a plain pointer to it, as an array
   template <class T> class Buf
   {
   public:
      void Grow(const size_t n)
      {
         if (n > used)
            used = n;
         if (v.size() < n)
            v.resize(n);
      }
      void Wipe()   // the part this use grew back to its default (WipeRecord): the size stays, so no allocation
      {
         std::fill(v.begin(), v.begin() + (std::ptrdiff_t)std::min(used, v.size()), T());
         used = 0;
      }
      operator T *() { return v.data(); }
      operator const T *() const { return v.data(); }
      template <class I> T &operator[](const I i) { assert((size_t)i < v.size()); return v.data()[i]; }
      template <class I> const T &operator[](const I i) const { assert((size_t)i < v.size()); return v.data()[i]; }

   private:
      std::vector<T> v;
      size_t used = 0;   // the most this use has grown it to
   };
   template <class T> void WipeRecord(Buf<T> &b) { b.Wipe(); }
   // A list only the group adds to (AddShape, AddPart: they size it); to anyone else it reads
   class Group;
   template <class T> class AddedList
   {
   public:
      template <class I> const T &operator[](const I i) const { return b[i]; }

   private:
      friend class Group;
      Buf<T> b;
   };
   // A square matrix by rows, J[r][c]; empty = none wanted
   class Jac
   {
   public:
      Jac() = default;
      Jac(std::nullptr_t) {}
      Jac(double *const data, const int stride) : d(data), n(stride) {}
      double *operator[](const int r) const { return d + r * n; }
      explicit operator bool() const { return d != nullptr; }

   private:
      double *d = nullptr;
      int n = 0;
   };

   // ---- 3 x 3 helpers ----
   struct M3
   {
      double a[3][3] = {};
      static M3 Outer(const V3 &u, const V3 &v)
      {
         M3 m;
         const double uu[3] = { u.x, u.y, u.z }, vv[3] = { v.x, v.y, v.z };
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               m.a[i][j] = uu[i] * vv[j];
         return m;
      }
      static M3 Skew(const V3 &r)   // Skew(r) v = r x v
      {
         M3 m;
         m.a[0][1] = -r.z; m.a[0][2] = r.y;
         m.a[1][0] = r.z;  m.a[1][2] = -r.x;
         m.a[2][0] = -r.y; m.a[2][1] = r.x;
         return m;
      }
      static M3 Tangent(const V3 &n)   // I - n n^T
      {
         M3 m = Outer(n, n);
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               m.a[i][j] = (i == j ? 1.0 : 0.0) - m.a[i][j];
         return m;
      }
      M3 operator*(const M3 &o) const
      {
         M3 m;
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               m.a[i][j] = a[i][0] * o.a[0][j] + a[i][1] * o.a[1][j] + a[i][2] * o.a[2][j];
         return m;
      }
      M3 T() const
      {
         M3 m;
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               m.a[i][j] = a[j][i];
         return m;
      }
   };

   // A position energy on the balls (a magnet's pull): what a ball's place stores, per unit of its Ball::fieldScale. Fixed for the cycle; it owns no state of a step. grad, hess: its slopes in the centre, when wanted
   class BallField
   {
   public:
      virtual ~BallField() = default;
      virtual double Eval(const V3 &c, double R, V3 *grad, M3 *hess) const = 0;
   };
   // A force on the balls that depends on the ball's place but is not the slope of a stored energy the group can read (an air-core coil's pull from its force table): per unit of
   // the ball's Ball::forceScale, read at the step's midpoint in every evaluation; a drive, its work (midpoint force . move) counted. Fixed for the cycle; it owns no state of a step.
   // slope: dF/dc (N/m, row i = force component i), when wanted
   class BallForce
   {
   public:
      virtual ~BallForce() = default;
      virtual V3 At(const V3 &c, double R, M3 *slope) const = 0;
   };

   // ---- surfaces ----
   // What a surface reports for a ball centre: the signed depth (> 0 = squashed; the ball's radius plus a tube's radius minus the distance), the normal (surface -> ball
   // centre) and the Hertz effective radius. The depth must be continuous in the ball's position (the step takes exact differences of it).
   // How a surface point moves with one coordinate of the part that carries it. Plain numbers with no starting values, so that a fixed surface's hit costs nothing.
   // VPX_STEP_RULE counters (diagnostic only, read and reset by contactsystem.cpp per step; nothing reads them for the physics): massless-part solves and their cost
   struct EnvStats
   {
      long solves = 0, hits = 0, misses = 0, iters = 0, capsules = 0;
      double us = 0.0;   // (no longer filled: the massless part was removed 2026-11-05; solves..us and missBy stay 0, the STEP_RULE columns keep their place)
      long missBy[7] = {};   // the solves (misses) by caller (envWho): 0 a contact's probe, 1 residual end, 2 residual middle, 3 attempt start, 4 the step rule's rate, 5 the angle after a step, 6 energy
   };
   inline EnvStats envStats;

   struct Column
   {
      int coord;           // the part's coordinate number, the same whether or not it has an unknown now
      double slope;        // d(depth) / d(q); the group multiplies it by Hit::grad
      double v[3], w[3];   // the point's speed and the surface's spin per unit rate of q
      void Set(const int c, const double s, const V3 &vq, const V3 &wq)
      {
         coord = c;
         slope = s;
         v[0] = vq.x; v[1] = vq.y; v[2] = vq.z;
         w[0] = wq.x; w[1] = wq.y; w[2] = wq.z;
      }
      V3 V() const { return V3(v[0], v[1], v[2]); }
      V3 W() const { return V3(w[0], w[1], w[2]); }
   };
   struct HitPeaks   // peak_slope: a static surface's level-form nodes (RubberContact::PeakTerms), the first kInline in place
   {
      static constexpr int kInline = 8;
      RubberContact::PeakTerm &operator[](const int i) { return i < kInline ? in[i] : ex[(size_t)(i - kInline)]; }
      const RubberContact::PeakTerm &operator[](const int i) const { return i < kInline ? in[i] : ex[(size_t)(i - kInline)]; }
      void Fit(const int n) { if (n > kInline && ex.size() < (size_t)(n - kInline)) ex.resize((size_t)(n - kInline)); }
      RubberContact::PeakTerm in[kInline];
      std::vector<RubberContact::PeakTerm> ex;
      // ring contact (StaticSurfaceDesign 8 R4; lead F-b): the own Hessians its terms (and Hit::one) index (PeakTerm::own >= 0): M = Hess(d^2.5) / 2.5, full (brief_ring2 S: the
      // coded gradient's exact slope, not symmetric; [3 i + j] = d G_i / d c_j). Empty (nOwn 0) for every hit with no ring; storage, not a limit
      int nOwn = 0;
      std::vector<std::array<double, 9>> own;
   };
   // patch_friction (piece 2b-1): one pressed patch of a static surface: its depth (from the object's zero), normal, gradient and its pieces (Hit::pc[p0 .. p0 + pn - 1])
   struct HitPatch
   {
      double d, grad;
      V3 n;
      int p0, pn;
      int gk;      // its deepest piece's signed geometry (RubberContact::PieceGeo): 0 the plane through n, 1 the segment ga-gb, 2 the point ga
      int ktG = -1;   // brief_ring2 S3: a ring node's patch: its grip slopes in the hit's own store (HitPeaks::own[ktG]: d ktW / dc, d ktS / dc, brief_ringpatch: d dk / dc); -1 every other (in the padding)
      int dnG = -1;   // soft_cut (brief_cutturn): a patch of cut dents: its normal's slope on the ball's centre in the hit's own store (HitPeaks::own[dnG], 3 x 3 row-major, PatchDnH); -1 every other
      V3 ga, gb;
      const RubberContact::CurveShape *gc = nullptr;   // surface bundle B: gk 6, a curved feature (PieceGeo::cur)
      double ktW = 0.0;   // ring contact (StaticSurfaceDesign 8 R5, option B): > 0 a ring node's patch: its shear stiffness is Gs ktW (the line law's kt W, contactlaw.h LineKt), read by
                          // the friction groups in place of the law's Kt(d) (FG::ktW0, ktW1); 0 unset: every other patch, the shared code unchanged
      double ktS = 0.0;   // ring contact (lead F-a): its span's total ktW: the node's damper is the span's ShearC(Gs ktS) shared by stiffness, ktW / ktS (E_ring_fric.py); 0 unset
   };
   template <class T, int K> struct InList   // the first K in place, the rest on the heap, grown as needed (storage, not a limit)
   {
      T &operator[](const int i) { return i < K ? in[i] : ex[(size_t)(i - K)]; }
      const T &operator[](const int i) const { return i < K ? in[i] : ex[(size_t)(i - K)]; }
      void Fit(const int n) { if (n > K && ex.size() < (size_t)(n - K)) ex.resize((size_t)(n - K)); }
      T in[K];
      std::vector<T> ex;
   };
   // step pieces (runs/2026-11-22-ringcap design 2.4, 2.7): a static object's other convex piece in reach (not the one its own answer comes from), or a ridge of its pressed
   // patches, found by the step-start probe (Shape::ProbeStart). For the step rule only: ChooseStep takes it as it takes an object (no force, no state kept)
   struct HitEntry
   {
      double d;      // its depth as Hit::delta (> 0 pressed, < 0 the gap)
      V3 n;          // its normal (surface -> ball centre): the closing speed is -v . n
      double slope = 0.0;   // (wireplan 3f): a hinge part's piece, its depth's slope on the part's coordinate (the Hit's column 0): the closing speed -v . n + slope * rate (own set)
      bool own = false;     // slope is the entry's own (a hinge read's piece); false: the item's point speed as before (a fixed surface's, a slide mesh's entries)
      int id = -1;          // entries_carried (piece S3): its piece's feature index in the item's table (a ridge: its edge's; StepPiece::id), -1 a pass: the touch check's end match
      bool keep = true;     // (StepPiece::keep: false only in the touch check's end measure, a piece pressed there or in the end read's answer)
   };
   // step pieces counters (always on, cheap; written to the VPX_GROUP_STATS file): step-start lookups of a static surface, entries they built, steps an entry set
   struct PieceStats
   {
      long lookups = 0, entries = 0, set = 0;
      long cidTouch = 0;   // contact_identity (piece 2a): steps set by a touching item's entry's predicted touch
      // entries_carried (piece S3): the touch check: its end measures (one per item it checks per solve), entries matched there, those whose piece is not its own at the
      // end (no touch), those past (true end gap below 0); the not-read starts that read but built no entry (notRead[why])
      long endMeasures = 0, endMatched = 0, endNotOwn = 0, endPast = 0, notRead[16] = {};
      // StepListDesign 8.5 (s8d): the gaps measured at a solve's end (EndGaps), per item by its route: endTaken the touch check's end measure taken as it is, endEntries a
      // written result's entries per piece, endKeptRead / endKeptSkip an untouched item read per piece / skipped by its bound, endFullRead every other item read; endForms
      // the solves' ends that formed them. At the next step's start: startCarried items taken as carried (nothing measured), startMeasured[why] items read there (0 no carry
      // formed: a cycle's first step, after an event or a local hit; 1 carried but positions moved since (stamp); 2 an item joined after the end). notTaken[why]: ends whose
      // carry no step start took (0 local hit wrote a ball, 1 energy step, 2 another solve's end came first, 3 an event's judging start, 4 a new cycle, 5 other stamp move).
      // beyond[]: the step rule's reach (KeptReach) beyond the end's travel bound: [0] written items' entries, [1] untouched items read per piece, [2] untouched items skipped
      // by the travel bound that the step rule's reach would have read
      long endTaken = 0, endEntries = 0, endKeptRead = 0, endKeptSkip = 0, endFullRead = 0, endForms = 0, startCarried = 0, startMeasured[3] = {}, notTaken[6] = {}, beyond[3] = {};
      // VPX_CARRY_CHECK (diagnostics, s8b): written results' per-piece entries checked against a full build into scratch, and those that differ (piece ids, gap or normal)
      long chkCarries = 0, chkMismatch = 0;
      // one set per item per cycle (StepListDesign 9): the item's set is its search's list for the cycle; its roles, humps and links built the first time the item presses in
      // the cycle (setBuilt), kept to the cycle's end; built again inside a cycle (setRemade, a fault of the reach bound: the safety net after a solved step beyond the reach,
      // by cause: 0 a ball beyond its cycle reach or its fixed surfaces' query made again, 1 a part beyond its cycle range); pressed reads over the set (setReads) and the
      // pieces they walked (setPieces); Newton rounds whose Eval read a solver trial beyond a ball's reach (trialOut: counted only, read with the cycle's list as it is, no
      // re-query, no rejection)
      long setBuilt = 0, setRemade[2] = {}, setReads = 0, setPieces = 0, trialOut = 0;
      // contact identity 2b-3: accepted steps with contact groups, the groups summed and
      // the most in one step; patches holding pieces of two contacts, pressed patches in none and the deepest (m); at the events (ContactListAccept) the books' springs: events,
      // those that rose, the largest rise (any match, J) and the losses booked (J)
      long cidSteps = 0, cidGroups = 0, cidGroupsMax = 0, cidTwo = 0, cidNone = 0, cidEvents = 0, cidRises = 0;
      double cidNoneD = 0.0, cidRiseMax = -1e300, cidLossJ = 0.0;
      // contact identity 2b-3b (brief_cidp2b3b): born groups (pressed patches in no contact, grouped among themselves) summed over the accepted steps with contact groups and the
      // most in one step, the steps with any; accepted steps whose contact groups ran on an empty list (a first touch); pressed start / end patches in no group (target 0) and
      // middle ones (a middle patch sharing no piece with a group); a born group's piece with no pressed node in its read (its surface unknown); start - end
      // patch pairs of a born and a contact's patch sharing a piece (two groups here)
      long cidBorn = 0, cidBornMax = 0, cidBornSteps = 0, cidFirst = 0, cidNoGroup = 0, cidNoGroupMid = 0, cidBornMiss = 0, cidBornShare = 0;
      // StepListDesign 8 (s8b): an untouched surface's step starts (not written: why4 / why6), each [0] a fixed surface, [1] a moving part's (in its own frame): untouched by
      // the kept bound (keptSkipped: no read), read at the step's start because no gap was kept (keptNone) or the bound was within the step rule's reach (keptMade), of those
      // thrown away by the step rule (keptThrown), read at the first attempt because the far test at the step's h failed on the bound (keptLate); VPX_CARRY_CHECK: untouched
      // items read into scratch (keptChk), bounds above the read's gap (keptBad). Per piece (FeatureProbe with the item's kept pieces): pieces measured (pkMeasured) and carried
      // by their bound (pkCarried), reads assembled from the pieces (pkLean) or read in full (pkFull: a measured piece within R + rho, or another object), each by caller [0] the
      // step start's own read, [1] another step-start read, [2] any other (a trial's, the touch check's); VPX_CARRY_CHECK: lean reads compared (pkChecked), different (pkBad)
      long keptSkipped[2] = {}, keptNone[2] = {}, keptMade[2] = {}, keptThrown[2] = {}, keptLate[2] = {}, keptChk = 0, keptBad = 0;
      long pkMeasured = 0, pkCarried = 0, pkLean[3] = {}, pkFull[3] = {}, pkChecked = 0, pkBad = 0;
      // B1 (StepListDesign 15): a cycle's first step (no Accept yet, not event mode), the untouched items not written by route: firstRoute[0] skipped by the bound, [1] read per
      // piece, [2] read in full; setupKept[0] the cycle start's setup reads kept as the item's kept gap (SetShapeItem), [1] of them skipped by the bound at the first step,
      // [2] read per piece there; endKeep[0] the touch check's end entries kept at a cycle's last Accept (a fixed surface), [1] taken at the next first step, [2] a part's
      // surface (not kept), [3] kept but not taken (the kept read not standing)
      long firstRoute[3] = {}, setupKept[3] = {}, endKeep[4] = {};
      // B3 (StepListDesign 8.1, cord bands): a cord span's path reads (cordfixed.h PathAt) by site: cordPath[0] the step start's (StepFactsPath), [1] an attempt's start
      // (StartPath), [2] a solver round's (EvalSpanPath), [3] the step end's (AfterStep), [4] of all PathAt calls those the memo served; cordTubeSkip the plate tube's
      // step-start reads skipped by its kept bound (PlateTube::KeptFrame)
      long cordPath[5] = {}, cordTubeSkip = 0;
      long cordK1[3] = {};   // (fin A1, VPX_CARRY_CHECK: span reads whose search moved the kept path, read again from the new path: checked, bit-equal, different)
      long evFreshChk = 0, evFreshBad = 0;   // (fin B3, VPX_CARRY_CHECK: in-place reads read again into a new Hit: checked, different)
      // StepListDesign 8.1 (pr): an Eval's items taken from the last Eval's own reads at the same attempt, step and move (evReuse; evRead read); the held read's pieces
      // skipped by their kept bound (heldSkip); VPX_CARRY_CHECK: reused reads read again (reuseChk, different reuseBad), skipped pieces tried (heldSkipChk, pressing heldSkipBad),
      // the layered trial cache taken at a move not its own (staleCache)
      long evReuse = 0, evRead = 0, reuseChk = 0, reuseBad = 0, heldSkip = 0, heldSkipChk = 0, heldSkipBad = 0, staleCache = 0;
      long quickJChk = 0, quickJBad = 0;   // (RoundCostDesign W1, VPX_CARRY_CHECK: the quick test's one Eval with J against the Eval without J at the same x: checked, different)
   };
   inline PieceStats pieceStats;
   // reads piece 1 counters (ReadsDesign 3, 4; always on, cheap; logged every 1000 contact cycles and at the table's end, ContactSystem): each caller's reads probed or taken
   // from the written result of the last Accept, and why a read had none to take (one count per read); reads piece 2: the solve exits that end with an Eval at the
   // accepted x because their last read was at another point
   struct ReadStats
   {
      enum Caller { kStepStart, kAttempt, kEndBooks, kRing, kSetShape, kPartEnergy, kHolds, kReach, kCallers };   // (reads piece 4: the cycle start's users from kSetShape)
      // reads piece 4: why a kept read (KeptRead) was not valid at the cycle start, counted once per item at the group build (contactsystem.cpp KeptCheck)
      enum Invalid { kInvNone, kInvCycle, kInvPlaced, kInvCentre, kInvFaces, kInvReload, kInvPart, kInvBall, kInvN };
      enum Why { kOk, kNoAccept, kEnergy, kJoinStamp, kNotRead, kEvent, kCompact, kLocalHit, kPose, kOtherExit, kJoined, kWhys };
      enum Exit { kLineSearch, kNoiseStop, kExits };
      long long cycles = 0, probed[kCallers] = {}, taken[kCallers] = {}, why[kWhys] = {}, exits[kExits] = {};
      long long inv[kInvN] = {}, reachSkip = 0, configDropped = 0, skipMiss = 0;   // skipMiss: check mode, a skipped part row whose true gap passes the grouping's test   // reads piece 4: invalid kept reads by reason; the grouping's part rows skipped by the bound; Configure's surface probes gone
      static const char *InvName(const int r)
      {
         static const char *const n[kInvN] = { "none kept (new row, not written)", "not written last cycle (parked, out of the group)", "ball placed", "ball centre moved",
                                               "face set changed", "settings reload", "part not stepped the whole cycle", "pair's ball order" };
         return n[r];
      }
      static const char *CallerName(const int c)
      {
         static const char *const n[kCallers] = { "step start", "attempt", "end books", "ringStep", "cycle start SetShapeItem", "cycle start part groups' energy",
                                                  "cycle start energy check", "grouping part read" };
         return n[c];
      }
      static const char *WhyName(const int w)
      {
         static const char *const n[kWhys] = { "ok", "no Accept at this stamp (cycle's first step, a rebuild)", "energy step", "stamp of a mid-step join", "far or not read in the accepted Eval",
                                               "event freeze", "compact read", "local_hit", "part pose (drop target phase)", "other exit (x not the last Eval's)", "contact joined mid-step" };
         return n[w];
      }
      static const char *ExitName(const int e)
      {
         static const char *const n[kExits] = { "line search, nothing in range", "noise stop (tol_end_res > 0)" };
         return n[e];
      }
   };
   inline ReadStats readStats;
   // touch_predict counters (always on, cheap; written to the VPX_GROUP_STATS file): steps a predicted touch set and ended (predicted), of them landed within d and closing
   // (taken) or more than d short (shortL); go-backs (design 2.3 AMENDED: re-solves at the Hermite root of a step past a predicted touch or whose cubic dipped below 0 inside
   // it: hermite, of them dip the dips'); re-solves at today's limit when past with no root short of the end (net). Each by kind (piece 2): [0] a fixed surface, [1] a moving
   // part's surface, [2] a ball pair; a re-solve counts under the kind whose touch set its length. touchBack[n]: steps that went back n + 1 times
   // for a touch (the last: 4 or more); touchBackMany: more than 4 (WARN: contactsystem.cpp)
   struct TouchStats
   {
      long predicted[3] = {}, taken[3] = {}, shortL[3] = {}, hermite[3] = {}, net[3] = {}, dip[3] = {};
      long touchBack[4] = {}, touchBackMany = 0;
      long partEvals = 0;   // the parts' start accelerations formed (ChooseStep, PartAccel: one BeginStep and one Eval each)
      // piece 3 (design 3): a part's hard stops, stop[kTaken] landed within d and arriving (accepted on it), [kShort] an ordinary end, [kNet] today's stop search taken
      // (with touch_predict any search is the net)
      enum { kPred = 0, kTaken, kShort, kHerm, kNet, kAcc, kN };
      long stop[kN] = {};
      // design 3.8f, the parts' soft springs: springEngaged within d at the step's start (ChooseStep: engaged, its own clock); springOut seats left out of a step's solve;
      // springReSolve the same step solved again with a left-out seat in (within d at the start with the solved step's acceleration, or past with no Hermite root short of
      // the end: springNoRoot of them); springDip go-backs a seat's Hermite cubic dipping below 0 inside the step caused (the end not past); springBack[n]: steps that went
      // back n + 1 times for a seat (the last: 4 or more); cordPred: steps the cord-ball's predicted touch set (a ball touch)
      long springEngaged = 0, springOut = 0, springReSolve = 0, springNoRoot = 0, springDip = 0, springBack[4] = {}, cordPred = 0;
      // design 3.8 (stops: solve, detect, go back): steps that ended taken on a stop are stop[kTaken], ordinary ends with armed stops stop[kShort]; stopDip: go-backs a stop's
      // Hermite cubic dipping below 0 inside the step caused (the end not past); stopBack[n]: steps that went back n + 1 times (the last: 4 or more); stopBackMany: more than 4
      long stopDip = 0, stopBack[4] = {}, stopBackMany = 0;
      // friction_edge (KinkDesign 4; diagnostics, never read by the step), accepted steps' attempts: edgeStops the moves cut at a group's bend, edgeMaxStep the most in one step;
      // edgeG2S, edgeS2G the mode switches grip -> slip, slip -> grip (a held back-crossing from slip included); edgeHeld the back-crossings held on grip; edgeTrims the grip groups
      // over mu N at the accepted Eval (end stretch lowered to the cap), edgeExcessNs their excess impulse sum (|Ft| - mu N) h (N s); edgeJump the largest force change at a switch
      // by the linear models, |Ft_after - Ft_before| / mu N; edgeOver groups past the per-item slots (kEG: today's per-Eval test); gsMade: slip losses below 0 (energy made;
      // should not happen: WARN, contactsystem.cpp), gsGainJ the energy they made (J), gsGainMaxJ the most of it in one accepted step (J)
      // edgeGuess: the grip -> slip switches made inside round 1's Eval at the first guess (edge_guess_switch; also in edgeG2S)
      long edgeStops = 0, edgeMaxStep = 0, edgeG2S = 0, edgeS2G = 0, edgeHeld = 0, edgeTrims = 0, edgeOver = 0, gsMade = 0, edgeGuess = 0;
      double edgeExcessNs = 0.0, edgeJump = 0.0, gsGainJ = 0.0, gsGainMaxJ = 0.0;
      // hit_event (design 3.11): events started by a touch (hitEvents) or by a hit carried at a step start (hitCarried), their points, touches landed in a point (hitLanded),
      // closed in a point with no landing (hitJoined), the most members, points of one event, balls and parts of an event's group; the frozen frame's check (VPX_HIT_FROZEN_CHECK):
      // freezes checked, worst |live - frozen| depth (m) and worst FD relative error of the frozen slopes
      long hitEvents = 0, hitCarried = 0, hitPoints = 0, hitLanded = 0, hitJoined = 0, hitMembersMax = 0, hitPointsMax = 0, hitBallsMax = 0, hitPartsMax = 0, hitFreezeChecks = 0;
      double hitLiveMax = 0.0, hitFdMax = 0.0;
      // HitCostDesign counters: law evaluations (Eval) and Newton rounds inside event points; hit_law_end ends (E1); squash_first (E2): balls given a normal start,
      // normal-only law evaluations (one contact's normal row at one depth), balls whose scalar solve did not converge (the carried guess kept)
      long hitEvals = 0, hitRounds = 0, hitLawEnds = 0, hitSqBalls = 0, hitSqEvals = 0, hitSqFail = 0;
      // the solve's cost counters (VPX_GROUP_STATS 'solve'): every Eval; the line search's retakes (a move taken back and tried shorter) and those whose retaken move was then kept;
      // stick_zone_trial candidates tried as a move and kept.
      long solveEvals = 0, lsRetakes = 0, lsRetakeOk = 0, szTried = 0, szOk = 0;
      // the Evals by caller (they add up to solveEvals): a round's Eval with its Jacobian; the quick convergence check without slopes run and ending the solve; the end Eval at
      // the solve's exit; the energy step's; the difference Jacobian's (jac_mode only)
      long evRound = 0, evQuick = 0, evQuickOk = 0, evEnd = 0, evEnergy = 0, evFd = 0;
      // the Evals of each solve attempt (SolveOnce) by why it was started (atCause, set by Step and Solve): attempts, Evals of attempts not accepted (thrown), the accepted
      // attempt's; failed attempts (any cause) and their Evals. An attempt is thrown when a later attempt runs in the same Step, or the Step ends without Accept on it
      enum { kCFirst, kCHalved, kCFreed, kCLink, kCSpringIn, kCTouch, kCSpring, kCStop, kCNet, kCPinned, kCSearch, kCBelow, kCLand, kCLandRe, kCFar, kCNear, kCJoin, kCOther, kCauses };
      long atN[kCauses] = {}, atThrown[kCauses] = {}, atAccN[kCauses] = {}, atAccEv[kCauses] = {}, atPend[kCauses] = {};
      long atFailN = 0, atFailEv = 0, atLastEv = 0;
      int atCause = kCOther, atLastCause = -1;
      void AtFlush(const bool accept)   // (the step's pending attempts thrown; its last one accepted or thrown)
      {
         for (int c = 0; c < kCauses; c++)
         {
            atThrown[c] += atPend[c];
            atPend[c] = 0;
         }
         if (atLastCause >= 0)
         {
            if (accept)
            {
               atAccN[atLastCause]++;
               atAccEv[atLastCause] += atLastEv;
            }
            else
               atThrown[atLastCause] += atLastEv;
         }
         atLastCause = -1;
         atLastEv = 0;
      }
      // local_hit (HitDesign): hits taken; hits left on the event points (why: the group (balls, parts, fields, settings), a member not ONE flat static face (or with a zero,
      // piece memory), a contact's law not the paper's (a layer, a bend), a surface in reach not flat, too many contacts, handed over earlier in the cycle, a local step that failed before anything was written); local steps,
      // solve rounds; how each ended (the law's separation, the hand-over after local_hit_hold contact times, the cycle's end); mid-hit touch reports; failures after a write;
      // us per local hit (sum, worst: the whole call, its touch reports included); the largest accepted local-step energy rise (J); steps redone for a rise over 1 uJ;
      // VPX_GROUP_STATS: the worst |engine energy change + booked loss| over one local hit (J, signed worst gain lhBookGain); event-point events timed (us sum, worst, count)
      long lhTaken = 0, lhLeft = 0, lhLeftGroup = 0, lhLeftShape = 0, lhLeftNear = 0, lhLeftMany = 0, lhLeftHanded = 0, lhLeftFail = 0, lhLeftLaw = 0, lhSteps = 0, lhRounds = 0;
      long lhSep = 0, lhHand = 0, lhCut = 0, lhReports = 0, lhFailLate = 0, lhRiseRedo = 0, evTimed = 0;
      double lhUs = 0.0, lhUsMax = 0.0, lhRiseMax = -1e30, lhBookAbs = 0.0, lhBookGain = -1e30, evUs = 0.0, evUsMax = 0.0;
      // local_hit build 2: hits left because a contact's faces in reach are not one plane (Shape::OnePlane); local hits whose book was off by more than 1 uJ (VPX_GROUP_STATS).
      // Per hit kind (0: the playfield the only struck contact; 1: static surfaces only, one not the playfield (a wall or switch face); 2: other (a part, a ball pair, 2+ balls)),
      // judged at the hit's start in both paths; per path (0 local hit, 1 event points; key on, a hit left by LocalHit counts on 1 with the local test's time): hits, us (sum,
      // worst: StepsOver's whole call, its touch reports and afterStep included), local steps or event points
      long lhLeftPlane = 0, lhBookOver = 0;
      // local_hit build 4 (HitDesign 5, the carry): hits carried over a cycle end (saved), resumed at the next cycle's start, handed back to the event points there (why: the
      // group holds another ball, a part or a force; a surface not in the problem within reach; a held contact's faces not one plane over the new reach; a held contact not in
      // the group), carries dropped as stale (the ball not where it was written, gravity changed, or not resumed in the next cycle), hand-back steps that failed (time lost)
      long lhSaved = 0, lhResumed = 0, lhBack = 0, lhBackGroup = 0, lhBackNear = 0, lhBackPlane = 0, lhBackMissing = 0, lhStale = 0, lhBackFail = 0;
      long kHits[2][3] = {}, kSteps[2][3] = {};
      double kUs[2][3] = {}, kUsMax[2][3] = {};
      // local_hit build 5 (VPX_GROUP_STATS): events per path (0 local hit, 1 event points) and kind by what the event holds (judged at its start, xKind): 0 playfield, 1 wall
      // (as kHits), 2 bumper ring (one ball, a jet bumper's ring struck: Shape::PartSurfaceKind), 3 ball-ball (2+ balls, no part), 4 flipper (one ball, a bat's surface struck),
      // 5 other part (one ball, another part's surface or no shape), 6 multi-ball group with a part, 7 one ball in a group with a part, only static surfaces struck, 8 bumper skirt
      // (one ball); events (each piece of a carried local hit is one: carried counts the resumed ones), steps or points, us (sum; each for the p99; worst: a local hit's whole
      // time over its pieces, taken when it ends)
      static constexpr int xN = 9;
      long xHits[2][xN] = {}, xCarried[2][xN] = {}, xPts[2][xN] = {};
      double xUs[2][xN] = {}, xUsMax[2][xN] = {};
      std::vector<float> xList[2][xN];
      // local_hit build 5: ball-ball local hits (LocalPair) taken, left, carried (saved), carries split (one ball of the pair in the group), worst book and step rise (J);
      // carries purged (not saved in the cycle just ended: never resumable, LhPurge)
      long lhPTaken = 0, lhPLeft = 0, lhPSaved = 0, lhPSplit = 0, lhPurged = 0;
      long lhPWhy[8] = {};   // (the pair hits left, by reason: group, shape, law, near, many, handed, fail, plane; as lhLeft*)
      double lhPBookAbs = 0.0, lhPRiseMax = -1e30;
      // local_hit build 3 (VPX_GROUP_STATS): each local hit's time by phase and hit kind, in rdtsc ticks (the invariant TSC, ~0.3 ns), scaled to us at the print by the run's
      // own steady_clock (lhTsc0, lhClk0: the first local hit). Phases: StepsOver's kind judgement; the book check's start read (diagnostic); setup: the probes and law copies
      // (lhNew, each item's Probe, ItemNow), the reach's near contacts, the plane test (Shape::OnePlane), the local state's fill; the steps (LhSolve::Step; inside it SolveR,
      // DepthSolve, Finish + ModesOf + Same + the depth checks, Energy); the loop's rest (Losses, books, the flip and separation tests); mid-hit reports (LhWrite + afterStep);
      // hand-back: the last LhWrite + LawOpen, EvJudge, afterStep; the book check's end read (diagnostic). Also steps, rounds, DepthSolve Newton iterations per kind
      enum { lpKind = 0, lpCheck0, lpProbe, lpNear, lpPlane, lpCopy, lpStep, lpSolveR, lpDepth, lpFinish, lpEnergy, lpLoop, lpReport, lpWrite, lpJudge, lpAfter, lpCheck1, lpTotal, lpN };
      uint64_t lhPh[4][lpN] = {};   // (build 5: kind 3 the ball-ball local hits)
      long lhPhHits[4] = {}, lhPhSteps[4] = {}, lhPhRounds[4] = {}, lhPhIts[4] = {};
      uint64_t lhTsc0 = 0;
      std::chrono::steady_clock::time_point lhClk0;
      static long Sum(const long (&c)[3]) { return c[0] + c[1] + c[2]; }
   };
   inline TouchStats touchStats;
   struct Hit
   {
      double delta = -1.0;
      V3 n;
      double reff = 0.0;
      double curvDist = 0.0;   // > 0: the ball turns round a centre this far away while it rolls along the surface (a post, a tube): the step's turning rule
      double grad = 1.0;       // the depth's gradient is n x grad (below 1 where the contact patch spans a fold of the surface)
      double kb = 0.0;         // > 0: the surface bends in series with the contact here (N/m along the normal): a massless spring, taken with the law when a touch starts and held while it lasts
      double ktb = 0.0;        // > 0: the surface bends across the normal too, in series with the shear spring (N/m, the stiffer tangential direction; a wire switch's bent wire): held as kb
      int nc = 0;              // the columns in use; 0 = a fixed surface
      double rawReff = 0.0, rawKb = 0.0, rawKtb = 0.0;   // reads piece 4: a surface's reff, kb, ktb as its geometry gave them, before the shape's held values (SurfaceShape::Held)
      Column c[7];             // one rigid body's 6 coordinates and 1 given motion of its frame: a physical size, not a table limit
      int nh = 0;              // turning term (JetBumperDesign 2.2R i3 piece 2): > 0 the depth's Hessian over (the ball's centre 3, the columns nc) at this probe, nh = 3 + nc, and the friction half's slopes tn, tv, tw; 0 none (every surface but the jet bumper's: skirt nh 5, ring 4, centre body 3, paper 33)
      double hs[5][5];         // (its entries, row and column: centre x, y, z, then the columns in order)
      double tn[3][5];         // nh > 0, the friction half (papers 30, 30b): the normal n's slope over the same (centre, columns), row n's x, y, z, column as hs
      double tv[2][3][5];      // each column's point speed v's slope (column j < nh - 3, then v's x, y, z, then the centre and the columns as hs)
      double tw[2][3][5];      // each column's spin w's slope (the same)
      int np = 0;              // peak_slope: > 0 a static surface's level form with 2 or more peaks, its peaks and passes (pk), for the elastic push's Newton slope per peak
      HitPeaks pk;
      RubberContact::PeakTerm one { 0.0, 0.0, 0.0, V3(), V3() };   // push_average: a static surface's single pressed peak (s 1; s 0 none): its r and t for the depth's Hessian
      int npat = 0;           // patch_friction: > 0 a static surface's pressed patches (pat), their pieces (pc, npc ids)
      InList<HitPatch, 4> pat;
      int npc = 0;
      InList<int, 16> pc;
      InList<RubberContact::PieceData, 16> pd;   // level_stiffness: each piece's depth (from the object's zero, as pat's), normal, geometry and neighbours (parallel to pc)
      int nn = 0, nl = 0;     // contact identity 2b-1 (ContactList): a static surface's pressed nodes (nd) and pressed links (lk, node indices) before MergeBars; 0 every other read
      InList<ContactList::Node, 4> nd;
      InList<ContactList::Link, 4> lk;
      int ne = 0;              // step pieces: the step-start probe's entries (en): the object's other convex pieces and ridges for the step rule; 0 from every other probe
      InList<HitEntry, 8> en;
      int seg = -1;           // a static surface's probe: the face or segment its answer comes from (-1 none), so its step-start entries can be built from a written result (Shape::StartEntries)
      // entries_one_place (piece S2): a flipper surface's or hinge side's read (TableHit), the part-only store its step-start entries are built from at the step's start: its
      // passes (npp, pp: the read's PeakTerms, body frame; storage grown, not a limit) and its seg (pseg: the read's nearest or deepest piece, -1 none); 0 / -1 every other read
      int npp = 0;
      InList<RubberContact::PeakTerm, 4> pp;
      int pseg = -1;
      double gapFloor = -1.0;  // >= 0: a read whose true gap is known to be at least this (a list's room: TubeProbe::gapFloor, a part's list); read by the far tests only (FarGap); -1 none
      bool off = false;        // the surface is switched off (not collidable, a drop target down, a body not read here, a twin): no gap to close (FarGap: infinite); a 'not there' read that is neither off nor floored is a fault
      // part_contacts (brief_hinges2): the frame of the read's geometry as data (a hinge side's body frame at the read's angle; fOn false: the world's, every other read): its axes
      // fx, fy, fz in world (a frame direction v is fx v.x + fy v.y + fz v.z in world), and fp the point (in the frame) the columns' point speeds V are taken at, so a column j moves
      // a part point x at u_j(x) = V_j + W_j x (x - fp) (in world, x - fp turned); the patches' geometry (ga, gb) and the nodes' points in the frame, their normals world
      bool fOn = false;
      V3 fx, fy, fz, fp;
      V3 ToWorld(const V3 &v) const { return fOn ? fx * v.x + fy * v.y + fz * v.z : v; }
      V3 InFrame(const V3 &w) const { return fOn ? V3(w.Dot(fx), w.Dot(fy), w.Dot(fz)) : w; }
      void TurnSlope(double D[3][3]) const   // a slope over the ball's centre in the frame (both sides) to world: F D F^T
      {
         if (!fOn)
            return;
         const double F[3][3] = { { fx.x, fy.x, fz.x }, { fx.y, fy.y, fz.y }, { fx.z, fy.z, fz.z } };
         double T[3][3];
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               T[i][j] = F[i][0] * D[0][j] + F[i][1] * D[1][j] + F[i][2] * D[2][j];
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               D[i][j] = T[i][0] * F[j][0] + T[i][1] * F[j][1] + T[i][2] * F[j][2];
      }
      Hit() {}
      Hit(const Hit &o) { *this = o; }
      Hit &operator=(const Hit &o)
      {
         seg = o.seg;
         npp = o.npp;   // (entries_one_place: the part's passes and seg)
         pp.Fit(npp);
         for (int j = 0; j < npp; j++)
            pp[j] = o.pp[j];
         pseg = o.pseg;
         ne = o.ne;
         en.Fit(ne);
         for (int j = 0; j < ne; j++)
            en[j] = o.en[j];
         npat = o.npat;
         pat.Fit(npat);
         for (int j = 0; j < npat; j++)
            pat[j] = o.pat[j];
         npc = o.npc;
         pc.Fit(npc);
         pd.Fit(npc);
         for (int j = 0; j < npc; j++)
         {
            pc[j] = o.pc[j];
            pd[j] = o.pd[j];
         }
         nn = o.nn;   // (contact identity 2b-1)
         nd.Fit(nn);
         for (int j = 0; j < nn; j++)
            nd[j] = o.nd[j];
         nl = o.nl;
         lk.Fit(nl);
         for (int j = 0; j < nl; j++)
            lk[j] = o.lk[j];
         np = o.np;
         pk.Fit(np);
         for (int j = 0; j < np; j++)
            pk[j] = o.pk[j];
         pk.nOwn = o.pk.nOwn;   // (ring contact: the own Hessians its terms and one index)
         if ((int)pk.own.size() < pk.nOwn)
            pk.own.resize((size_t)pk.nOwn);
         for (int j = 0; j < pk.nOwn; j++)
            pk.own[(size_t)j] = o.pk.own[(size_t)j];
         one = o.one;
         delta = o.delta;
         gapFloor = o.gapFloor;   // (the far tests' saved gap: every copy of a read keeps its floor and its off state)
         off = o.off;
         fOn = o.fOn;   // (part_contacts: the read's frame)
         fx = o.fx;
         fy = o.fy;
         fz = o.fz;
         fp = o.fp;
         n = o.n;
         reff = o.reff;
         curvDist = o.curvDist;
         grad = o.grad;
         kb = o.kb;
         ktb = o.ktb;
         rawReff = o.rawReff;
         rawKb = o.rawKb;
         rawKtb = o.rawKtb;
         nc = o.nc;
         for (int j = 0; j < nc; j++)
            c[j] = o.c[j];
         nh = o.nh;
         for (int i = 0; i < nh; i++)
            for (int j = 0; j < nh; j++)
               hs[i][j] = o.hs[i][j];
         for (int i = 0; i < 3 && nh > 0; i++)
            for (int j = 0; j < nh; j++)
               tn[i][j] = o.tn[i][j];
         for (int k = 0; k < nh - 3; k++)
            for (int i = 0; i < 3; i++)
               for (int j = 0; j < nh; j++)
               {
                  tv[k][i][j] = o.tv[k][i][j];
                  tw[k][i][j] = o.tw[k][i][j];
               }
         return *this;
      }
   };
   // brief_wo (RoundCostDesign 5): the hit every feature read (a fixed surface's, a slide mesh's, a bat's, a hinge side's; full and held) writes its pressed nodes, pieces,
   // patches and peaks into, in place (CoreSurf FeaturePressed, MergeBars); set by the caller around its read and cleared after it (null, a read with no hit: the thread's
   // lists); o: the object the caller reads (null: the one its read takes); wrote: the read wrote them (valid until the sink is set again). A fault (FeatHitSinkFault): a
   // setter finding it set, a read of another object finding it set, or a second write while set (a read nested in the caller's): the hit is not written by it
   struct HitSink
   {
      Hit *h = nullptr;
      const void *o = nullptr;
      bool wrote = false;
      RubberContact::PeakSink pk;   // brief_wo2: the read's peaks through the caller's slot (HitPeakAt or HitPassAt; pk.wrote: written, pk.n: the count)
   };
   inline HitSink &FeatHitSink() { thread_local HitSink s; return s; }
   // the peak sink's slot from a list and a one-peak place (RubberContact::PeakSink::at, the one rule behind HitPeakAt and HitPassAt): k >= 0 the list's k-th (grown), -1 the one peak
   template <class L> inline RubberContact::PeakTerm *PeakSlot(L &list, RubberContact::PeakTerm &one, const int k)
   {
      if (k < 0)
         return &one;
      list.Fit(k + 1);
      return &list[k];
   }
   // a fixed surface's and a slide mesh's slot: the hit's peaks and one peak (h.pk, h.one; h.np the count)
   inline RubberContact::PeakTerm *HitPeakAt(void *const obj, const int k)
   {
      Hit &h = *static_cast<Hit *>(obj);
      return PeakSlot(h.pk, h.one, k);
   }
   // a bat's and a hinge side's slot: the hit's passes (h.pp, body frame; h.npp the count) and the thread's one peak (RubberContact::OnePeak, its TableHit's world turn reads it)
   inline RubberContact::PeakTerm *HitPassAt(void *const obj, const int k)
   {
      Hit &h = *static_cast<Hit *>(obj);
      return PeakSlot(h.pp, RubberContact::OnePeak(), k);
   }
   // a sink fault (DevelopmentRules 8, the net; target 0): counted (FeatHitSinkFaults, in the group stats' line) and told once per cause (one WARN and one on-screen notice,
   // ContactSystem::NoticeRetired). The read's nodes, pieces and patches go to the thread's lists, not the hit: a fixed surface's tail takes them there (ProbeTail), a part's
   // read loses them for that read (its hit's counts 0)
   enum { kSinkSetWhileSet, kSinkOtherObject, kSinkSecondWrite, kSinkCauses };
   inline std::atomic<long> &FeatHitSinkFaults() { static std::atomic<long> n { 0 }; return n; }
   inline void FeatHitSinkFault(const int cause)
   {
      static std::atomic<long> byCause[kSinkCauses] {};
      static const char *const what[kSinkCauses] = { "set while set", "a read of another object", "a second write while set" };
      FeatHitSinkFaults().fetch_add(1);
      if (byCause[cause].fetch_add(1) == 0)
         ContactSystem::NoticeRetired(std::string("hit sink FAULT: ") + what[cause]
                                      + " (counted: the group stats' sink faults; the read's nodes and patches went to the thread's lists: a fixed surface's tail took them, a part's read lost them)");
   }
   // sets the sink for a read into h, its peaks through the slot at (HitPeakAt, HitPassAt), the fault check first
   inline void FeatHitSinkSet(Hit *const h, const void *const o, RubberContact::PeakTerm *(*const at)(void *, int))
   {
      HitSink &s = FeatHitSink();
      if (s.h != nullptr)
         FeatHitSinkFault(kSinkSetWhileSet);
      s.h = h;
      s.o = o;
      s.wrote = false;
      s.pk = RubberContact::PeakSink { at, h, 0, false };
      RubberContact::PeakSinkNow() = &s.pk;
   }
   // the read made: the sink cleared (its wrote flags kept for the caller's tail)
   inline void FeatHitSinkEnd()
   {
      FeatHitSink().h = nullptr;
      RubberContact::PeakSinkNow() = nullptr;
   }
   // a read not made yet (Hit's defaults), one for the program: a reset assigns it (operator= writes the same fields as from a new Hit, with no temporary of the inline lists built)
   inline const Hit kNone;
   // compact_contact's record of one item (Group::CompactBegin; its fields there): a fixed surface contact's or slide mesh's kept state (SurfaceState::held, owned there; the
   // group binds it, SetShapeItem, and empties its set there: one set per item per cycle, StepListDesign 9), else the group's own. The item's state, set at every attempt's
   // start: on (pressed and touching at the start: its reads over the set), open, openEnd, touch, R, c0 and gap2 = reach^2 (the list's query centre and travel bound; an open
   // record's: the ball's centre and its start gap^2), H an open record's start read; heldNow: this Eval's end and mid reads were both held (counted; not the record's state).
   // The set: held, every feature of the item's search list for the cycle with its role (id * 4 + role in the read's node order, Shape::HeldSet; no count limit, its storage
   // reused), built the first time the item presses in the cycle and kept to the cycle's end; empty: not built this cycle
   // links (contact identity 2b-1 matching by adjacency, brief_cidp2b1m): the set's links (ContactList::HeldLinks, built with held; empty where held is), read by the contacts' matching
   // a hinge side (brief_wireB; Shape::HeldWire): c0 and the held set in its body frame (RestCentre), its table's feature ids and roles (CoreSurf::HeldSetReach)
   struct CompactRec { bool on = false, open = false, openEnd = false, touch = false, heldNow = false; Hit H; V3 c0; double gap2 = 0.0, R = 0.0; std::vector<int> held; std::vector<std::pair<int, int>> links; };
   // peak_slope (plan runs/2026-11-22-per-peak 2.5a): the merged depth's Hessian for a level form of peaks and passes, e = s25^0.4, s25 = sum s_i d_i^2.5:
   // H = (M - 1.5 e^0.5 gm gm^T) / e^1.5, M = sum s_i (1.5 d_i^0.5 n_i n_i^T - d_i^1.5 (I - n_i n_i^T - t_i t_i^T) / r_i) (r_i = 0: n_i does not turn; t_i a line piece's axis), gm the merged depth's gradient on
   // the ball's centre (-n grad). One peak with no turn: M = 1.5 d^0.5 n n^T = 1.5 e^0.5 gm gm^T, H = 0 (to the rounding of e = (d^2.5)^0.4). False: no pressed sum.
   inline bool PeakHessian(const HitPeaks &pk, const int np, const double *gm, double H[3][3])
   {
      double s25 = 0.0, M[3][3] = {};
      for (int i = 0; i < np; i++)
      {
         const RubberContact::PeakTerm &t = pk[i];
         if (t.own >= 0 && t.own < pk.nOwn)   // ring contact (StaticSurfaceDesign 8 R4): a summed contact gives its own M = Hess(d^2.5) / 2.5 (its node sum, coresurfaces.h FeatureRead)
         {
            const std::array<double, 9> &m = pk.own[(size_t)t.own];
            s25 += t.s * t.d * t.d * std::sqrt(t.d);
            for (int p = 0; p < 3; p++)   // (brief_ring2 S: full, [3 p + q] = d G_p / d c_q)
               for (int q = 0; q < 3; q++)
                  M[p][q] += t.s * m[3 * p + q];
            continue;
         }
         const double sd = std::sqrt(t.d), a = t.s * 1.5 * sd, b = t.r != 0.0 ? t.s * t.d * sd / t.r : 0.0;   // (piece 5a: r signed, < 0 inside a concave surface)
         const double n[3] = { t.n.x, t.n.y, t.n.z }, ax[3] = { t.t.x, t.t.y, t.t.z };   // C4: a line piece turns by (I - n n^T - t t^T) / r (t = 0: a joint, vertex)
         s25 += t.s * t.d * t.d * sd;
         for (int p = 0; p < 3; p++)
            for (int q = 0; q < 3; q++)
               M[p][q] += (a + b) * n[p] * n[q] - b * ((p == q ? 1.0 : 0.0) - ax[p] * ax[q]);
         if (t.k2 != 0.0)   // static_curves (surface bundle A): the distance's curvature along t: the depth's Hessian -k2' t t^T, so M -= s d^1.5 k2' t t^T
         {
            const double kk = t.s * t.d * sd * t.k2;
            for (int p = 0; p < 3; p++)
               for (int q = 0; q < 3; q++)
                  M[p][q] -= kk * ax[p] * ax[q];
         }
      }
      if (s25 <= 0.0)
         return false;
      const double e = std::pow(s25, 0.4), se = std::sqrt(e), c = 1.5 * se, k = 1.0 / (e * se);
      for (int p = 0; p < 3; p++)
         for (int q = 0; q < 3; q++)
            H[p][q] = (M[p][q] - c * gm[p] * gm[q]) * k;
      return true;
   }
   // The normal's slope from the depth Hessian's centre rows (Hit::hs, written first in its nh columns): dn = -(I - n n^T) H_c / |g| (papers 30, 33). One rule for every
   // probe that writes hs (the skirt, the jet ring, the centre body; the ring contact)
   inline void NormalSlope(Hit &h, const int nh)
   {
      for (int p = 0; p < nh; p++)
      {
         const double hc[3] = { h.hs[0][p], h.hs[1][p], h.hs[2][p] }, nd = h.n.x * hc[0] + h.n.y * hc[1] + h.n.z * hc[2], nv[3] = { h.n.x, h.n.y, h.n.z };
         for (int i = 0; i < 3; i++)
            h.tn[i][p] = -(hc[i] - nv[i] * nd) / h.grad;
      }
   }
   // The turning term of a rotating column (to-do 62; runs/2026-12-11-cup-cost/turnplan.md 1): a contact on a body that turns by q about the fixed axis E through P. Its depth is
   // the body's own depth at the ball's centre taken into the body, D(c, q) = Dw(P + Rot(-q)(c - P)), so with r = c - P, U = E x r (how the body-frame centre moves per radian,
   // negated) and G = -n grad the depth's gradient on the centre (Dw's Hessian Hw on the centre, world): the slope dD/dq = n . U grad (the probe's column slope x grad) and the
   // Hessian over (centre, q): H_cc = Hw, H_cq = E x G - Hw U (the normal turning with q and the lever moving with c), H_qq = U^T Hw U - (E x G) . U. Exact for any depth that turns
   // rigidly with the body: every node of a merged level form turns with it, so the merged 3 x 3 lifts the same way. hs: rows and columns centre x, y, z, then q (Hit::hs, nh 4)
   inline void TurnHess(const double Hw[3][3], const V3 &n, const double grad, const V3 &E, const V3 &P, const V3 &c, double hs[5][5])
   {
      const V3 U = E.Cross(c - P), EG = E.Cross(n * -grad);
      const double u[3] = { U.x, U.y, U.z }, eg[3] = { EG.x, EG.y, EG.z };
      double uHu = 0.0;
      for (int p = 0; p < 3; p++)
      {
         double hu = 0.0;
         for (int q = 0; q < 3; q++)
         {
            hs[p][q] = Hw[p][q];
            hu += Hw[p][q] * u[q];
         }
         hs[p][3] = hs[3][p] = eg[p] - hu;
         uHu += u[p] * hu;
      }
      hs[3][3] = uHu - (eg[0] * u[0] + eg[1] * u[1] + eg[2] * u[2]);
   }
   // ring contact (StaticSurfaceDesign 8 R4, lead F-b): a static read's terms index the thread-local own Hessians (RubberContact::OwnTerms, the read's); once copied into a hit
   // (h.pk[0 .. np), h.one) each own term's M goes into the hit's own store (HitPeaks::own) and its index is renumbered there, so a kept hit reads its own. A hit with no ring: nOwn 0
   inline void OwnTake(Hit &h)
   {
      h.pk.nOwn = 0;
      const auto take = [&h](RubberContact::PeakTerm &t) {
         if (t.own < 0)
            return;
         const std::vector<RubberContact::OwnTerm> &ot = RubberContact::OwnTerms();
         if (t.own >= (int)ot.size())
         {
            t.own = -1;
            return;
         }
         if ((int)h.pk.own.size() <= h.pk.nOwn)
            h.pk.own.resize((size_t)h.pk.nOwn + 1);
         for (int e = 0; e < 9; e++)
            h.pk.own[(size_t)h.pk.nOwn][e] = ot[(size_t)t.own].m[e];
         t.own = h.pk.nOwn++;
      };
      for (int j = 0; j < h.np; j++)
         take(h.pk[j]);
      if (h.np == 0 && h.one.s != 0.0)
         take(h.one);
      // brief_ring2 S3: each ring node patch's grip slopes (thread-local RubberContact::KtGrads, written with the patch list) into the same store
      const std::vector<std::array<double, 9>> &kg = RubberContact::KtGrads();
      for (int j = 0; j < h.npat; j++)
      {
         HitPatch &q = h.pat[j];
         if (q.ktG < 0)
            continue;
         if (q.ktG + 1 >= (int)kg.size())
         {
            q.ktG = -1;
            continue;
         }
         if ((int)h.pk.own.size() <= h.pk.nOwn + 1)
            h.pk.own.resize((size_t)h.pk.nOwn + 2);
         for (int x = 0; x < 2; x++)   // (brief_turnfix 2: and its normal's slope, the next entry)
            for (int e = 0; e < 9; e++)
               h.pk.own[(size_t)h.pk.nOwn + x][e] = kg[(size_t)q.ktG + x][e];
         q.ktG = h.pk.nOwn;
         h.pk.nOwn += 2;
      }
      for (int j = 0; j < h.npat; j++)   // soft_cut (brief_cutturn): each cut-dent patch's normal slope (KtGrads at dnG, FeaturePressed) into the same store
      {
         HitPatch &q = h.pat[j];
         if (q.dnG < 0)
            continue;
         if (q.dnG >= (int)kg.size())
         {
            q.dnG = -1;
            continue;
         }
         if ((int)h.pk.own.size() <= h.pk.nOwn)
            h.pk.own.resize((size_t)h.pk.nOwn + 1);
         h.pk.own[(size_t)h.pk.nOwn] = kg[(size_t)q.dnG];
         q.dnG = h.pk.nOwn++;
      }
   }
   // ring contact (StaticSurfaceDesign 8 R4, the nh 3 path): a fixed surface's hit whose one peak is a summed contact (Hit::one.own, its node sum's M) gives its depth's own Hessian
   // on the ball's centre, H = (M - 1.5 D^0.5 g g^T) / D^1.5 (PeakHessian's form for one term; g = -n grad, the depth's gradient), and the normal's slope from it (NormalSlope).
   // Two or more peaks carry it in their PeakTerm (PeakHessian). Every other hit: unchanged (nh stays 0). After OwnTake
   inline void OwnHessHit(Hit &h)
   {
      if (h.np != 0 || h.one.s == 0.0 || h.one.own < 0 || h.nc != 0 || !(h.one.d > 0.0))
         return;
      h.pk.Fit(1);
      h.pk[0] = h.one;   // (np 0: the list is unused; its own store holds one's M)
      const double gm[3] = { -h.n.x * h.grad, -h.n.y * h.grad, -h.n.z * h.grad };
      double H[3][3];
      if (!PeakHessian(h.pk, 1, gm, H))
         return;
      for (int p = 0; p < 3; p++)
         for (int q = 0; q < 3; q++)
            h.hs[p][q] = H[p][q];
      h.nh = 3;
      NormalSlope(h, 3);
   }
   inline bool PeakSlopeCheckEnv() { static const bool on = []() { const char *const e = getenv("VPX_PATCH_CHECK"); return e != nullptr && atoi(e) != 0; }(); return on; }

   // plan step 2b (runs/2026-12-08-surface-split/brief_step2b.md): a per-ball list that carries its own completeness: the feature (piece) ids, the query centre c0 (a
   // translating mesh: its rest frame at the cycle start) and radius r it is complete for (RubberContact::ListReach: Complete(c, R), the list; else the tree). r < 0: exact
   // pieces, no centre. A hinge side's table (brief_wireB): c0 its body-frame centre at the cycle's reference
   // angle, r = R + reach + the part's swing (CycleNear's), the held record's query only (its reads take the ids, exact pieces)
   struct NearList : RubberContact::ListReach
   {
      std::vector<int> ids;
      V3 floorC0;                 // a hinge's cycle list (brief_aftercheck2 rule 5): the ball's centre at the list's build (world, m) and its reach there (m), for its reads' Hit::gapFloor;
      double floorReach = -1.0;   // -1: none
      NearList() { r = -1.0; }
   };
   class Shape
   {
   public:
      RubberParams rp;         // the material (rubbercontact.h)
      double layerM = 0.0;     // the rubber's thickness for the layer term, m (0 = no layer term)
      int onlyBall = -1;       // >= 0: only this ball meets it (a surface's list of near faces is one ball's)
      int part = -1;           // the part that carries it, its place among the group's parts; -1 = fixed. Its Probe fills the same columns, in the same order, every time
      mutable const double *trial = nullptr;   // a carried surface: each of its part's coordinates moved by this for the probe; null = where they are now
      // entries_one_place (piece S2): a flipper surface's, hinge side's or slide mesh's step-start entries take this cycle's piece list of the item (GroupStep's HeldList, set by the step
      // start, SlowForces, around its entry calls); null: none this cycle (the whole shape) or not at a step start
      mutable const NearList *startList = nullptr;
      virtual ~Shape() = default;
      virtual void Probe(const V3 &c, double R, Hit &h, bool startPressed) const = 0;   // startPressed: the end read of a contact pressing at its step's start (d0 > 0; StaticSurfaceDesign 11.3 rule c: a feature read's); every other read false
      // the step-start probe (ChooseStep's, only): Probe, and a static surface also lists its other convex pieces and ridges in reach as entries (Hit::en; shared_step_only)
      virtual void ProbeStart(const V3 &c, const double R, Hit &h) const { Probe(c, R, h, false); }
      // ProbeStart's entries from a probe already made at c (h: Probe's answer there, its seg kept): the step-start read from a written result (reads piece 1); none here
      virtual void StartEntries(const V3 &, const double, Hit &) const {}
      virtual std::string Name() const { return std::string(); }   // diagnostics (VPX_GROUP_CLAMP_TRACE): its owner's name
      // kept gap (StepListDesign 8.3): the ball's centre c in the frame a part's surface stands still in, where the part is now, for a part whose read forms that frame inline
      // (a button cap, a plunger's rod, an autoplunger's head, a jet bumper's skirt and ring: ContactMovingPart::GroupKeptFrame). False: none here (RestCentre's, if any)
      virtual bool KeptFrame(const V3 & /*c*/, V3 & /*out*/) const { return false; }
      // P3b pieces 2-3: a surface its part translates (SlideMesh): the ball's centre c in the surface's rest frame, its part's coordinates moved by move (the part's own, from its first;
      // null = where they are). Its patch geometry is in that frame, so the friction groups take the centres there. False: none
      virtual bool RestCentre(const V3 & /*c*/, const double * /*move*/, V3 & /*out*/) const { return false; }
      // a part's surface that never moves (a bumper's body, a disc turning about its own axis): the after-step check takes it as a fixed surface (brief_aftercheck rule 2); a static shape is fixed by its part < 0
      virtual bool FixedSurface() const { return false; }
      // compact_contact, the held read for any number of features (brief_heldA2: the set taken once per cycle): a static mesh read by its features. HeldQuery: the ball's query
      // this cycle, its centre c0 and travel bound reach (false: none). HeldSet: the held set (held: id * 4 + role, every listed feature within R + reach of c0) with c0 and
      // reach (CoreSurf::HeldSetReach); the list's length, -1 none. HeldRead: Probe's answer at c over the held set (CoreSurf::HeldMeshRead, then Probe's own tail);
      // false: no held feature presses at c (the caller reads in full). HeldStartEntries: StartEntries over the held features alone (heldplan piece B)
      // brief_heldC (user 2026-12-11): a slide mesh read by its features (HeldSlide) takes the same held read at its rest-frame centre (RestCentre): its query is its cycle list
      // l (c0 the list's rest-frame centre, reach its margin less R: the part's own slide move in the cycle included), HeldRead reads at its part's trial coordinates (trial)
      // brief_heldB (user 2026-12-11): a static rubber (not a cord band) takes the same record over its shape table (HeldTube: the check's source class 'tube')
      // brief_wireB (user 2026-12-13): a hinge side's table (HeldSlide; HeldWire: its turning frame) takes the same record in its body frame (RestCentre), its query its cycle list l
      // (c0 the list's body-frame centre, reach its room less R: the cycle's travel plus the part's swing), HeldRead at the part's trial angle (trial)
      // born_depth (brief_bornd): piece id's own depth function at centre c (ball radius R) where the piece is a ring span or rim cell of a mesh read by its features (c in the
      // read's frame, as the friction groups' centres): CoreSurf::RingOwnDepth. False: not one (the caller keeps its own rule)
      virtual bool OwnDepthAt(const V3 & /*c*/, const double /*R*/, const int /*piece*/, double & /*d*/) const { return false; }
      virtual bool HeldSlide() const { return false; }
      virtual bool HeldTube() const { return false; }
      virtual bool HeldWire() const { return false; }
      virtual bool HeldQuery(V3 & /*c0*/, double & /*reach*/, const NearList * /*l*/) const { return false; }
      virtual int HeldSet(std::vector<int> &held, V3 & /*c0*/, double & /*reach*/, const NearList * /*l*/) const
      {
         held.clear();
         return -1;
      }
      virtual bool HeldRead(const V3 & /*c*/, double /*R*/, const std::vector<int> & /*held*/, Hit & /*h*/) const { return false; }
      virtual void HeldStartEntries(const V3 &, const double, const std::vector<int> &, Hit &) const {}
      // local_hit build 2: every face the ball (radius R, centre c) can press while its centre moves up to reach is ONE plane of normal n (ContactSurface::OnePlane); false:
      // not one plane or unknown. Floor: a surface a ball rests on (the playfield; the local_hit counters' hit kinds)
      virtual bool OnePlane(const V3 & /*c*/, double /*R*/, double /*reach*/, const V3 & /*n*/) const { return false; }
      virtual bool Floor() const { return false; }
      // local_hit build 5 (the counters' event kinds): a part's surface by what it is: 1 a jet bumper's ring, 2 its skirt, 3 a flipper's rubber, 0 other or fixed
      virtual int PartSurfaceKind() const { return 0; }
      // local_hit build 4: the surface's own identity across cycles (a carried hit finds its contacts in the next cycle's group by it); nullptr: none (never carried)
      virtual const void *Key() const { return nullptr; }
      // the part finder, a surface its part carries (group A, runs/2026-11-13-finder-P6/brief_groupA.md): trial = its part's move over the step (the end trial). The most m (m) any
      // point of the surface that can touch the ball (radius R) moves over the step (the ball's centre moving dLen, P its middle): such a point lies within R of the centre, so within
      // dLen / 2 + R of P: a turn about an axis (rho(P) + dLen / 2 + R) |dq|, a turn about a pivot point (|P - pivot| + dLen / 2 + R) |dtilt|, a translation |dx|, sums for combined
      // motions (paper: runs/2026-11-13-finder-P6/paper_groupA.txt; R: brief_aftercheck2 rule 6). -1 = none: the after-step check's fault
      virtual double PathMotion(const V3 & /*P*/, double /*dLen*/, double /*R*/) const { return -1.0; }
      // the largest slope of its probe's distance (1 for a true distance, every JetBumper::Revolve profile included: its Closest is the exact sweep), built at load; the law multiplies the moves by it
      virtual double PathSlope() const { return 1.0; }
      // the part finder, a surface of pieces: the cycle's list (in the pieces' own order) for a ball whose centre was c0 at the cycle's start and can move reach (m) in the cycle,
      // its part turning within the range its CycleTurn set; pieces: how many the surface has. False: not a surface of pieces (its probe takes no list)
      virtual bool CycleNear(const V3 &, double, double, NearList &, int &) const { return false; }
      // check mode (VPX_FINDER_CHECK): the pieces within R of a ball at c, its part moved by dq (the rigid piece at the trial angle), that are not on list (exact distances)
      virtual int CycleMisses(const V3 &, double, double, const std::vector<int> &) const { return 0; }
   };
   // part finder's counters per kind of part (its type's name; diagnostics only: VPX_CHECK_PROFILE or VPX_FINDER_CHECK, set by the owner in partFinderProf)
   struct PartFinderCount
   {
      long long lists = 0, listLen = 0, pieces = 0;   // lists built (per cycle and after a re-query), their pieces, the surface's pieces
      long long requeries = 0, rangeRuns = 0;   // re-queries (a ball outside its query volume), range re-runs (group A)
      long long checks = 0, misses = 0;              // check mode: positions checked (start, middle, end of each solve), pieces within R off the list
      long long ovCalls = 0, ovProbes = 0, ovSkips = 0, ovMismatch = 0;   // CheckOverlaps: calls (each part counted once per call), probes, parts skipped by their region, skipped parts overlapping (check mode)
   };
   inline std::map<std::string, PartFinderCount> partFinderCount;
   // energy skip test: static items of an own ball (all its ball-pair and moving-part items skipped in the attempt) not skipped by its cycle speed, tested on its own bound; skipped by it (diagnostics only)
   inline long long skipOwnTested = 0, skipOwnSkipped = 0;
   // the after-step check (brief_aftercheck): its faults, each a re-solve all-in: a travel bound broken (a ball moved past the travel its far decisions used, or a ball pair closed its saved gap),
   // a contact joined in the middle of a step (no start read: gap 0), a 'not there' read with no floor and not off (gap 0, never far); the re-solves; the first 3 of each logged per table use
   inline long long farFaultBound = 0, farFaultJoin = 0, farFaultNoFloor = 0, farResolves = 0;
   // energy skip test: own balls whose stored static-contact energy E_static was summed (at most once per ball per attempt, only when an own test needs it; diagnostics only)
   inline long long skipEsComputed = 0;
   // energy skip test: in one-trip attempts (BeginAttempt), the items looked at, the static items left past the cycle's speed for the own test after the trip (deferred), and the attempts (diagnostics only)
   inline long long skipTripItems = 0, skipDeferred = 0, skipTripAttempts = 0;
   inline bool partFinderProf = false;
   inline std::string partFinderFirstMiss;   // check mode: the first miss, for the owner's report
   inline bool FinderCheckEnv() { static const bool on = []() { const char *const e = getenv("VPX_FINDER_CHECK"); return e != nullptr && atoi(e) != 0; }(); return on; }
   inline std::string PartFinderReport()
   {
      std::string s = "Part finder totals:";
      char b[900];
      for (const auto &e : partFinderCount)
      {
         const PartFinderCount &c = e.second;
         snprintf(b, sizeof b, " | %s: lists %lld, pieces per list %.3f, pieces per surface %.3f, re-queries %lld, range re-runs %lld, checks %lld, misses %lld; overlap check calls %lld, probes %lld (%.3f per call), skipped %lld, mismatches %lld",
                  e.first.c_str(), c.lists, c.lists > 0 ? (double)c.listLen / (double)c.lists : 0.0, c.lists > 0 ? (double)c.pieces / (double)c.lists : 0.0, c.requeries, c.rangeRuns, c.checks, c.misses,
                  c.ovCalls, c.ovProbes, c.ovCalls > 0 ? (double)c.ovProbes / (double)c.ovCalls : 0.0, c.ovSkips, c.ovMismatch);
         s += b;
      }
      snprintf(b, sizeof b, " | energy_skip own bound: static items tested %lld, skipped by it %lld, E_static sums %lld; one trip: attempts %lld, items %lld, deferred %lld", skipOwnTested, skipOwnSkipped,
               skipEsComputed, skipTripAttempts, skipTripItems, skipDeferred);
      s += b;
      snprintf(b, sizeof b, " | after-step check: re-solves %lld; faults: bound broken %lld, mid-step joins %lld, no-floor reads %lld", farResolves, farFaultBound, farFaultJoin, farFaultNoFloor);
      s += b;
      if (!partFinderFirstMiss.empty())
         s += " | first miss: " + partFinderFirstMiss;
      return s;
   }
   // A flat face through p with unit normal n (the ball's side); unbounded
   class PlaneShape : public Shape
   {
   public:
      V3 p, n;
      void Probe(const V3 &c, double R, Hit &h, bool /*startPressed*/) const override
      {
         h.delta = R - (c - p).Dot(n);
         h.n = n;
         h.reff = R;
         h.curvDist = 0.0;
      }
   };
   struct Ball
   {
      V3 c, v, w;            // centre, velocity, spin (m, m/s, rad/s)
      int adds = 0;          // the additions to c since the finder's query centre c0 (each stored c = fl(c + dc) rounds: the inside check allows it, FinderInsideQ); saved and put back with c
      void *finderQ = nullptr;   // the owner's handle for the check of each accepted c (Group::acceptedAt); nullptr: none
      const void *key = nullptr;   // local_hit build 4: the owner's handle for the ball across cycles (a carried hit's, LhCarry); nullptr: no carry (the hit is cut at the cycle's end)
      double m = 0.080, R = 25.0 * 0.53975e-3;
      V3 fExt;               // a held outside force (a magnet not on a field, the magnets' ball-pair force, a part not yet moved over): a drive, its work counted
      double fieldScale = 0.0;   // how much of the group's fields it feels (Group::field); 0 = none
      double forceScale = 0.0;   // how much of the group's ball forces it feels (Group::force); 0 = none (a held ball: none)
      double brakeRate = 0.0;    // a viscous brake on its spin across an axis (the eddy currents in a coil's field), 1/s; 0 = none. The caller's, held for the cycle
      V3 brakeAxis;              // the axis (unit): a spin about it is not braked
      // held (KickerDesign 1h): a ball a kicker holds (parked) or carries (the arm) has infinite mass: forces do not move it (inverse mass and inertia 0), its move is given: velocity v
      // and acceleration heldA (m/s2, the arm's path's; 0 parked), spin 0, no gravity. Its rows in the solve are that move; its own energy is the kicker's, not the group's; the work the
      // contacts' forces on it do over its move is a drive (books.driveJ: 0 for a parked ball). The caller puts held balls after the others, so a pair with one has it as its b.
      bool held = false;
      V3 heldA;
      // the energy reach: from the contact system's grouping this cycle (ReachLinks): the energy that can feed the ball's island (its balls' kinetic and stored energy plus the
      // drive work of its parts, J) and the ball's travel over the cycle (m, EnergyReach); -1 = not given (the island balls' kinetic energy and ContactReachM)
      double feedE = -1.0, reachS = -1.0;
      // energy skip test: its top speed over the cycle (m/s; a held ball's given speed included) and its group's energy at that speed (J), its energy group; -1 = not given (skip nothing)
      double vTop = -1.0, eTop = -1.0;
      int eGroup = -1;
      // energy skip test: the bound on its acceleration by forces other than its contacts (m/s2): |gravity + nudge| + |a magnet's pull| now (ContactSystem Sources::Begin; 0 held);
      // -1 = not given (no own bound: the cycle's vTop)
      double aOwn = -1.0;
      // the far test's travel share (rule 8, brief_aftercheck): the cycle's travel bound's inputs, TravelBound(tbE, m, tbA, tbHv, T) as the cycle's list margin takes them, and the ball's carried lag
      // (LhLag, s); tbE -1 = not given
      double tbE = -1.0, tbA = 0.0, tbHv = 0.0, tbLag = 0.0;
      double I() const { return 0.4 * m * R * R; }
      double InvM() const { return held ? 0.0 : 1.0 / m; }      // inverse mass (0: held)
      V3 Given(const double h) const { return v * h + heldA * (0.5 * h * h); }   // a held ball's move over h
   };

   struct Settings
   {
      V3 g = V3(0.0, 0.0, -9.81);
      RubberParams pair;     // ball on ball (steel)
      bool ballPairs = true;
      // the step (ChooseStep): accuracy only
      double omegaH = 0.39;                    // h <= omegaH / omega of the stiffest unsteady contact's normal spring (the bounce; one clock: runs/2026-11-10-one-clock/design.md.
                                               // 0.39 = the old 0.6 on the shear clock for a ball on rubber, omT = 1.53 omN; a light part's faster rubbing no longer sets the step)
      bool gonzalezMass = true;                // each stored energy's correction (Gonzalez) split by mass, the kinetic-energy metric (ContactSettings gonzalez_mass)
      bool slideFree = true;                   // a slide at the friction limit counts as steady (docs/unified-physics/GroupStepDesign.txt 16: its force is mu N, the spring's stiffness is not in the motion)
      // The step rule by motion (docs/unified-physics/GroupStepDesign.txt 9, 16, 17): a contact that is steady only needs its normal stiffness resolved to omegaHRest; an impact, a slip the spring can still catch or a fast
      // arrival keeps the strict rule above. Steady is motion, not load: its closing rate is within vSteady, the net force on its bodies cannot change that rate by more in the contact's own time (at a hit's
      // turnaround the rate is zero and the net force is the whole contact force; under a pile the net force is near zero whatever the load), and its slip is within vSteady or at the friction limit.
      // vSteady 0 = every contact strict. 0.02 m/s and 2.4 from 750 real hits against their 1 us runs (runs/2026-10-31-static-group).
      double vSteady = 0.02;                   // m/s
      double omegaHRest = 2.4;
      // stepModel 1 ([Contact] step_model): a steady touching contact is stepped by the motion in its mode, not its frequency. The midpoint step keeps the mode's energy at any h; its error is the
      // phase, (omega h)^2 / 12 of the mode's amplitude A = sqrt((closing rate / omega)^2 + (net normal push / (m omega^2))^2) per radian, so h <= sqrt(12 epsRest / A) / omega, with omega at the real
      // depth. Never shorter than rule 0 (omegaHRest / omega); arrivals, impacts and slips keep their rules. 0 (default) = rule 0 alone.
      int stepModel = 1;
      double epsRest = 1e-7;                   // m: the phase error a steady contact may carry ([Contact] eps_rest_um, default 0.1 um)
      // swingCap ([Contact] step_swing_cap, with stepModel 1): the phase error is at most the mode's whole swing 2 A (the midpoint step keeps its energy, so its
      // amplitude), so a mode whose 2 A is within epsRest sets no limit; the other rules still bound the step. false (default) = the phase law alone.
      bool swingCap = true;
      // gapTurn ([Contact] gap_turn, docs/unified-physics/GapTurnDesign.md): the gap of a contact with a turning distance curvDist > 0 (a ball pair: the centre distance; a post, ring,
      // cord: its radius) accelerates at s'' = aRel . n + |vt|^2 / curvDist (kinematics of a distance: the second term is the turning of the line between the centres). The steady
      // test and stepModel 1's amplitude read that; a pile turning as one body then has s'' = 0. Step length only: no force, no state. false = aRel . n alone (the old rule).
      bool gapTurn = true;
      // formReach ([Magnets] pair_form_reach, PairFormDesign.md 3b; set from Magnets::PairFormReach where the group takes the form): each pair-form term's curvature goes
      // into the Jacobian as the exact slope of its Gonzalez push (Eval), so the solve's slopes are the code's own. false = the form's push alone, no Jacobian rows (before 2026-12-08)
      bool formReach = true;
      // touchPredict ([Contact] touch_predict): a ball not touching a fixed surface, a moving part's surface (with the part's start acceleration, PartAccel) or another ball gets
      // no clock; its step ends at the predicted touch (ChooseStep) and the solved end is checked (Step, TouchEnd). false = today's arrival rule and clock. Not under VPX_GROUP_HFIX.
      bool touchPredict = true;
      // slowTouch ([Contact] slow_touch; docs/unified-physics/SlowTouchDesign.md 4.1-4.3): an untouched item's touch prediction (touchPredict) at any arrival speed. true = (4.1) the
      // closing acceleration is the gap's own s'' with the sign of closing, less the turning term |vt|^2 / curvDist (kinematics of a distance, gapTurn: the steady test's); (4.2) every
      // arrival outside the squash d is an event (no vSteady floor on the arrival speed); (4.3) within d (not an event): closing faster than vSteady the arrival rule, not arriving no
      // limit, else the phase law of the touch it lands as (rule 6): h <= sqrt(12 epsRest / A) / om at dE = max(squash at the arrival speed, static squash F(dE) = mRed a), om its
      // stiffness's rate, A = sqrt((va / om)^2 + (a / om^2)^2) the swing it lands with. false = today's rule (arrivals slower than vSteady and within d: the steady clock, rule 7)
      bool slowTouch = true;   // default on while tested
      // softCut ([Contact] soft_cut, ContactSettings::softCut; here brief_planegrad): true = FillGroup's flat reference patch steps its depth by its own gradient length R.grad
      // (the depth's first order, the slope G.nD the group's Jacobian takes); false = today (length 1)
      bool softCut = true;   // default on while tested
      // bornDepth ([Contact] born_depth, ContactSettings::bornDepth; brief_bornd): true = a friction group born inside the step whose reference is a ring span's or rim cell's
      // patch takes d0 from its own depth function at c0 (Shape::OwnDepthAt), not its point moved to c0; false = today (plane(c0))
      bool bornDepth = true;   // default on while tested
      // lastingRule ([Contact] lasting_rule): a ball contact that cannot open in its next vibration (E_vib < E_unload) sets no step limit by its clock (ChooseStep). false = today's steady test
      bool lastingRule = false;   // default off (user 2026-12-05, until decided)
      // compactContact ([Contact] compact_contact; step 3a piece 1, StaticSurfaceDesign 11, runs/2026-12-08-surface-split/brief_held1.md): with static_features, a ball pressed on
      // static mesh at the attempt's start (CompactBegin) is read over its held set (any number of features, heldplan 3 of 2026-12-11; taken once per cycle, brief_heldA2) within
      // the cycle's reach (Shape::HeldSet, HeldRead; CompactRead), its step starts too (HeldStart), its contacts on the ball's list as any read's
      // (ContactListAccept); piece 2 (brief_held2.md): a fixed surface pressing nothing at the start
      // answers open with no read while the trial stays within its start gap (CompactBegin). false = today's reads
      bool compactContact = true;   // default on while tested (step 3a pieces 1, 2, 2b; DevelopmentRules 6)
      // hitEvent ([Contact] hit_event; runs/2026-11-23-long-step/design.md 3.11 F1-F4): a predicted touch ends the group step at gap 0 (ChooseStep, TouchEnd); its hit is stepped
      // through as an event (EventRun: the whole group at tc / hitPoints per point, no step choice inside, a touch inside landed on its point and joined) until every member is open
      // or lasting; hit or lasting judged only at touches and event ends (JudgeItem); an open contact sets a step only by its predicted touch, a closed one by no clock.
      // false = today's. Not under VPX_GROUP_HFIX. hitPoints ([Contact] hit_points): points per Hertz contact time, a cost setting
      bool hitEvent = false;   // default off (user 2026-12-05, until decided)
      int hitPoints = 10;
      // hitLawEnd ([Contact] hit_law_end; HitCostDesign E1): an event member (a ball on a surface or part) whose law's normal force at the point's end state is 0 or less while
      // opening ends its hit there (EvJudge, LawEnd): open, its stored energy booked as the law's loss. false = depth 0 or lasting only
      bool hitLawEnd = false;   // default off (user 2026-12-05, until decided)
      // squashFirst ([Contact] squash_first; HitCostDesign E2): an event point's Newton starts from each ball's move along its static contacts' normals solved from their
      // normal rows alone (SquashFirst), the tangential move carried. A start guess only. false = the carried accelerations
      bool squashFirst = false;   // default off (user 2026-12-05, until decided)
      // localHit ([Contact] local_hit; HitDesign.md 2-5): a hit whose group is one ball and static flat faces is solved as its own small problem (LocalHit, LhSolve), not by event
      // points. localHitSteps: local steps per contact time; localHitHold: contact times with no separation before the hand-over to the lasting path. false = event points
      bool localHit = false;   // default off (user 2026-12-05, until decided)
      double localHitSteps = 30.0, localHitHold = 8.0, localHitPairSteps = 8.0;   // (build 5: local_hit_pair_steps, a ball-ball hit's)
      // leverRollSlope ([Contact] lever_roll_slope; runs/2026-11-08-lead/slope_terms_design.md): Newton's slope takes two terms of laws the residual already computes.
      // The contact point rA = -n (R - dm / 2) moves with the mid depth (d dm / du = gm / 2): the slip changes by (gm / 4) sum_p wm_p x n and the torque arm by (gm / 4) s_p n, on the
      // balls' force and spin rows. The rolling limit lim = muRr R N (roll_model 1, rolling) changes with N: muRr R (h dN/du) along the torque's direction, on the spin rows.
      // The force is unchanged. true (default) = on; false = both held fixed in the slope.
      bool leverRollSlope = true;
      // twistSlope ([Contact] twist_slope; runs/2026-11-08-lead/twist_slope_design.md): Newton's slope takes the twist torque Mw's change with the depth (roll_model 1).
      // Sticking, Mw = kw1 tw0' + (kw1 h / 2 + cw) wn: dMw/dd1 = kw1' (G tw0 + h wn / 2) + cw' wn, kw1' = 3 kw1 a'(d1) / a(d1), cw' = cw kw1' / (2 kw1), G = 0 while the patch
      // grows (it holds kw0 tw0), 1 otherwise; d d1/du = g1, the end probe's gradient. At the limit, Mw = s 3 pi/16 mu a(dm) N: h dMw/du = s 3 pi/16 mu (a'(dm) N h gm / 2
      // + a(dm) h dN/du) (gm the middle probe's gradient), h dN/du = kn g1. On the balls' spin rows (h s_p n) and a carried part's rows (-(n . W)). The torque is unchanged.
      // true (default) = on; false = only dMw/dwn (today's slope).
      bool twistSlope = true;
      // pushAverage ([Contact] push_average; runs/2026-11-23-lead19/avgcode/brief_code.md, paper endslope/avg.py): one ball on a static surface (!pr, nq 0) pushes along the
      // elastic force's path average over the move, g_bar = gm + (F0 (g0 - gm) + F1 (g1 - gm)) / S, S = F0 + 4 Fm + F1 (F the law's elastic force at the start, mid and end probes;
      // S = 0: gm), Gonzalez-corrected as today; Newton's slope is that direction's exact derivative. The friction plane stays the mid normal. true (default) = on; false = gm (today)
      bool pushAverage = true;
      // gripInStep ([Contact] grip_in_step; runs/2026-11-08-lead/cord_grip_design.md): a part's grip limit (the cord's mu Tm Gfree) is worked out inside each Eval from that
      // Eval's own mid tension and mid geometry, as a contact's mu N is, so the solve's residual is one fixed function of the unknowns; Newton's slope takes the sliding grip's
      // change through the limit (mu Gfree dTm/du). true (default) = on; false = the limit refreshed between the solve's rounds from the last round (Part::UpdateGrip), which
      // turns off the line search's backtrack, the cached-residual exit and the end checks in any round it moved.
      bool gripInStep = true;
      // dampingIntegral ([Contact] damping_integral; runs/2026-11-08-lead/damping_integral_design.md): every depth-dependent damping in its integrated form, the law's own work
      // over the step at a steady rate: c = (W(d1) - W(d0)) / (d1 - d0), W(d) = integral of c(s) from 0 (0 for no touch), short moves by quadrature; slope d(c (d1 - d0))/d d1 = c(d1).
      // Kuwabara-Kono (W = gamma 2/3 sqrt(reff) Uc^1.5), the loss tangent's dashpot (W = 0.8 tanDelta sqrt(1.5 kH m) Uc^1.25) and Hunt-Crossley (with a bend: 1.5 alpha 0.4 kH Uc^2.5,
      // the contact's own stored energy; without one, today's chord). The twist limit 3 pi/16 mu a N takes the patch a(fe) of the step's mean elastic force fe (the law's own
      // inverse: F(dE) = fe), not the mid depth's: no cusp where a contact arrives or leaves within a step; the twist is on while kw1 > 0 or a(fe) > 0, with no gate on dm.
      // Newton's slope takes their exact derivatives (through fe). true (default) = on; false = the committed forms (point values at dm, the KK chord/midpoint switch, a(dm)).
      bool dampingIntegral = true;
      // rollingPatch ([Contact] rolling_patch; runs/2026-11-08-lead/rolling_patch_design.md): rolling resistance's patch is the patch of the step's mean elastic force fe,
      // aE = A(dE) with F(dE) = fe (PatchOfForce, as the twist limit's under damping_integral), not the mid depth's a(dm): its pressure pa = N / (pi aE^2) and its gate
      // (rolling acts while N > 0 and aE > 0, no switch on dm). Newton's slope (lever_roll_slope) takes the limit lim = muRr R N's full change: R (muRr + N dmuRr/dN) h dN/du
      // + R N dmuRr/daE daE/dfe h dfe/du (muRr = 2.34 (pa / E) tanDelta between its floor rolling_resistance and its cap kRollingMuMax; at either, muRr's slope is 0).
      // roll_model 0 takes the same patch (no slope there, as today). true (default) = on; false = the mid depth's a(dm), the limit's slope muRr R h dN/du with muRr held.
      bool rollingPatch = true;
      // stickZoneTrial ([Contact] stick_zone_trial; runs/2026-11-08-lead/slip_reversal_design.md section 2b): Newton's move and slopes unchanged; before the line search's
      // full move (then 1/2, 1/4 ...), it tries, for each contact whose shear patch slides at the current point with N > 0, the fraction s of the move at the middle of the
      // part of (0, 1] where that contact's trial force lies inside its Coulomb limit: |a + s C dut| <= mu (N0 + s dN), a quadratic in s, with a = the trial force at the
      // current point, C = kS h / 2 + ct, kS, ct, the stretch and the contact's geometry (normal, lever) held at the current point, dut the slip rate's change over the
      // move (ut's own linear form in the move: centre / h, half the spin change x lever, carried columns / h), dN the normal row's own slope over the move. A sliding
      // patch's slope has no slope along the slip (Ft = mu N f^), so the full move overshoots a stick zone ~15x narrower (the Drain kicker 2-cycle). Accepted by the exact
      // residual as every move; candidates ascending, then 1, 1/2 ... A contact whose interval contains s = 1 (the full move already ends inside its zone) gives no
      // candidate; only one whose interval ends before s = 1 does. true (default) = on; false = the line search tries 1, 1/2 ... only.
      bool stickZoneTrial = true;
      // frictionEdge ([Contact] friction_edge; KinkDesign.md section 4): the edge stop inside the step. Each friction group (one group: the item; several: each patch group,
      // EdgeG slot k * kEG + g) is grip or slip for a Newton attempt: it starts in its record's mode (RubberContact::SlipMem::slip, the mode the last accepted step ended in:
      // Item::sm, a contact's ContactList::Entry::sm), with no record from the law at the step's start (slip if mu F(d0) = 0 and the start slip u0 is not 0, else slip if |k0 xs + C u0| > mu F(d0),
      // xs the stored stretch on the start plane, C = k0 h / 2 + ct(k0)); every Eval takes the attempt's mode. After each round's Newton move is solved, each group's own
      // linear model along the move (written by the round's Eval: EdgeG) gives the fraction s of the move where it reaches its bend: grip, |a + s C du| = mu (N0 + s dN) crossed
      // outward (a its grip force; already over at s = 0: s = 0); slip, (ut + s du) . u^ = 0. The move is cut at the smallest s (exactly at the bend) and that group switches
      // (switches 1); a switched group that would cross again within the cut move is held on grip for the rest of the attempt, no more tests. The round after a switch is not
      // compared by the line search (the residual's law changed, as after a part's grip move: gripMoved). Grip: the trial force; over mu N (held, or rounding) its end stretch
      // is lowered to kS |xi1| = mu N (a loss), counted with (|Ft| - mu N) h. Slip: Ft = mu N ut / |ut| (N solved, ut the step's mean slip; |ut| = 0: Ft = 0), no damper force;
      // the stretch never raised, lowered to the cap where kS |xi0| > mu N; losses mu N |ut| h + 0.5 kS (|xi0|^2 - |xi1|^2) >= 0 (a negative one counted: TouchStats::gsMade,
      // gsGainJ, WARN); its slopes exact: (mu N / |ut|) (Pt - u^ u^T), mu u^ dN. stickZoneTrial does nothing while this is on. Rolling and twist limits and a part's own grip
      // are not in it (piece 2). true (default) = on; false = the mode decided at every Eval from its own trial force (slip: the trial scaled to mu N), no record written.
      bool frictionEdge = true;
      // edgeGuessSwitch ([Contact] edge_guess_switch; frictionEdge only): a grip group with no switch used in the attempt (sw 0), not held, whose grip force is over mu N at the
      // attempt's first guess (EdgeStops' s = 0 test: |a|^2 > (mu N0)^2) is switched to slip inside round 1's own Eval (guessSwitchNow: the Eval with slopes at the first guess,
      // which judges no move: no line-search comparison, retake or backHere reads its residual). Its force, stretch, losses, record and slope rows are the slip branch's, formed
      // outright; sw 1, counted in edgeG2S and edgeGuess. Every other Eval switches nothing. true (default) = on; false = EdgeStops switches it at s = 0 after round 1's move.
      bool edgeGuessSwitch = true;
      // patchPath ([Contact] patch_path; runs/2026-11-08-lead/patch_state_design.md): every patch-sized coefficient of the step, the shear spring Kt = ktPerA a, its damper
      // ct = shearTan sqrt(Kt mt), the twist and rolling springs Ktw, Kr ~ a^3 and their dampers ~ sqrt(Ktw), sqrt(Kr), is its mean over the depth the step travels,
      // k_bar = (P(d1) - P(d0)) / (d1 - d0), P(d) = integral of k from 0 (0 for no touch; closed forms in u = Uc(d), dd = (1 + 1.5 kH sqrt(u) / kb) du; short moves by quadrature:
      // Item::MeanOver). The stretch carries over in two patch changes, each by the patch rule (a patch that grows holds the force, one that shrinks holds the stretch; the
      // spring's fall a loss): from Kt(d0) to k_bar before the step's move, from k_bar to Kt(d1) after it; the end stretch is stored on Kt(d1), the next step's start (no jump
      // across steps). Newton's slope takes the means' exact slopes d k_bar / d d1 = (k(d1) - k_bar) / (d1 - d0) (short moves: the quadrature's). true (default) = on;
      // false = the end depth's coefficients Kt(d1), Ktw(d1), Kr(d1) and their dampers for the whole step, with their slopes at d1.
      bool patchPath = true;
      // partGuessAccel ([Contact] part_guess_accel): a part's first guess of its coordinate's move carries its last step's acceleration, (rate + a h / 2) h, a the force of the
      // move taken over its mass, as a ball's guess does. Newton's start only: the law and the solved step are unchanged. true (default since 2026-12-10); false = rate h.
      bool partGuessAccel = true;
      double arrivalShare = 0.5;               // a contact or a term closing at a steady rate is reached in about two steps, not overshot: a step is at most this share of the time to get there (rule 3; StepFactList::Arrival)
      double turnMaxRad = 2.0 * kPi / 180.0;   // a ball rolling round a post or another ball turns at most this per step
      double tauShare = 0.25, fieldShare = 0.25;   // a part's own time constant is resolved to this share of it; a body moves at most this share of a distance over which its force changes (StepFactList; no part uses them yet; the bat's values)
      double vFloor = 0.01;                    // m/s: the closing speed below which a contact's expected depth is taken at this speed
      double hMax = 1e-3, hMin = 1e-9;
      // the solver
      double rollSmooth = 0.05;                // the rolling torque's smoothing through zero spin, rad/s ([Contact] roll_smooth_rad_s)
      int rollModel = 1;                       // 1 (default) = rolling and twist stick springs at the contact instead of the smoothed torques ([Contact] roll_model)
      double tolV = 1e-11;                     // solved when a round changes no ball's speed (or its rim speed R w) by more than this, m/s
      double tolNoise = 1e-9;                  // or when the changes stay below this for stallRounds rounds without halving: the forces' own noise (m/s)
      double tolEndRes = 0.0;                  // > 0: a step counts as solved only with its residual within this (m/s), and a noise stop keeps the point it read
      double tolRes = 1e-10, tolCheckMove = 1e-6;   // the residual in speed units that counts as solved; the move after which a round looks at the residual first, with no factorization (m/s)
      // newtonEnergyTol ([Contact] newton_energy_tol; runs/2026-12-03-newtontol/brief.md): the rounds stop when the energy the last Newton correction could still
      // change is under newtonELim (EngineDesign 6.1 R1, Requirements A 8: a rise within 1 uJ per step; a tenth of it), not at a speed change of tolV. The step's end values are the
      // evaluation the correction came from (the move is not taken), so the error left is that correction itself, not its square: sum over the bodies of
      // m max(|v1|, vF) |dv1| + I max(|w1|, vF / R) |dw1| (dv1 = 2 dc / h, the end speed's change; v1, w1 the end values at the point evaluated), and for a part's
      // coordinate with a mass (1 / invM) max(|r1|, vF / reach) |dr1|; a massless coordinate keeps the tolV test, a settling one its settle test, and a group
      // with an end residual (tolEndRes, a hinge body) stops only with its residual within it.
      // vF (newtonVFloor): a body slower than this is weighed at this speed, so a ball at rest is held to E / (m vF) = 1.25e-6 m/s (m 80 g), 1.25 % of the
      // 0.1 mm/s creep limit (Requirements B 4.1). A body whose speed at its reach could be within 10x the parts' rest limit (RestWatch,
      // 1e-6 m/s) also keeps its speed change within a tenth of that limit (NewtonEnergyLeft), so a part or ball at rest still sleeps. false = tolV alone (today).
      bool newtonEnergyTol = true;
      double newtonELim = 1e-7;                // J per step ([Contact] newton_energy_lim_uj, uJ)
      double newtonVFloor = 1.0;               // m/s
      int stallRounds = 6;
      int maxRounds = 60;
      int noProgressRounds = 12;               // an attempt gives up (the step is halved, as at maxRounds) when this many rounds have not halved its best move
      double maxMoveM = 2e-3, maxSpinStep = 500.0;   // a round moves a ball at most this far, and changes its spin by at most this (rad/s)
      // diagnostics: 1 = also form the Jacobian by central differences of the residual each round and keep both (jacAna, jacFd of the last round); 2 = solve with
      // the difference Jacobian. 0 = off (normal). Its default from VPX_GROUP_JAC_MODE (diagnostics, read once; unset = 0); with VPX_GROUP_ROUND_TRACE=1 each round prints the parts' rows and columns both ways
      int jacMode = []() { static const int m = []() { const char *const e = getenv("VPX_GROUP_JAC_MODE"); return e != nullptr ? std::max(0, std::min(2, atoi(e))) : 0; }(); return m; }();
   };

   // Energy books (losses positive) and counters
   struct Books
   {
      double driveJ = 0.0, normalLossJ = 0.0, slipJ = 0.0, shearDampJ = 0.0, twistJ = 0.0, rollJ = 0.0;
      double partLossJ = 0.0;   // the parts' losses (their own books split them)
      double spinBrakeJ = 0.0;  // the balls' spin brake (Ball::brakeRate)
      double coilJ = 0.0;       // a coil's work on what the balls store: a current that changed since the last cycle, at the balls' places. It falls before this cycle's energy starts, so it is apart from driveJ
      long steps = 0, rounds = 0, halvings = 0, stopSteps = 0, noiseStops = 0;   // noiseStops: steps solved to the forces' noise (Settings::tolNoise)
      long evals = 0;   // this use's law evaluations (Eval, every caller: round, quick, end, energy, fd; thrown attempts included), for VPX_GROUP_STATS' ball / alone split
      long lastingHalvings = 0;   // lasting_rule: halvings on a step with a lasting contact (design 2.5: each one a fault)
      long energySteps = 0, energyBounces = 0, energyFree = 0;   // steps no solve could do: taken on energy alone, of them turned back at a step in the energy too high to pay, moved with no path (Group::EnergyStep)
      int maxRounds = 0;
      double hMinUsed = 1.0, maxDepthM = 0.0;
      bool failed = false, through = false;
      double Losses() const { return normalLossJ + slipJ + shearDampJ + twistJ + rollJ + partLossJ + spinBrakeJ; }
   };

   // VPX_GROUP_HFIX=<us> (a diagnostic, read once): every step of every group, balls alone, with parts or a part alone, is this long, not the step rule's (the energy's step sweep, and the
   // fixed-step reference of a behaviour check, e.g. 1). Its cycles may take more than the step guard's 3000 steps.
   inline double GroupFixedStepS()
   {
      static const double s = []() { const char *const e = getenv("VPX_GROUP_HFIX"); return e != nullptr && *e ? atof(e) * 1e-6 : 0.0; }();
      return s;
   }

   // VPX_STEP_SCALE=<k> (a diagnostic, read once; runs/2026-11-10-step-scale/design.md): every limit that sets a step for accuracy is k times its own (k < 1 = shorter steps, the accuracy bench's
   // convergence runs): omegaH, omegaHRest, arrivalShare, turnMaxRad, tauShare and fieldShare, and the at-rest phase budget epsRest by k^2 (its step goes as sqrt(epsRest)), set in
   // ContactSettings::ToStep; the old island loop's omega * h limits (contactsystem.cpp SetupIsland, NextStep) likewise. Not scaled: exact event times, the 1 ms cycle, the step floor, vSteady.
   // Unset, empty or <= 0 = 1 (nothing changes). Use k >= 0.25: the cost grows about 1/k and a cycle may pass the step guard's 3000 steps. With VPX_GROUP_HFIX set the fixed step wins.
   inline double GroupStepScale()
   {
      static const double k = []() { const char *const e = getenv("VPX_STEP_SCALE"); const double v = e != nullptr && *e ? atof(e) : 0.0; return v > 0.0 ? v : 1.0; }();
      return k;
   }

   // The engine's step settings ([Contact] keys and the step floor, ContactSettings::ToStep, set when the ini is read): one copy, taken whole by every group the engine steps,
   // an island's (with its own pair and gravity on top) and a part's alone (AdvanceAlone). Its defaults are Settings' own (an offline program that never sets it steps on those)
   inline Settings &EngineSettings()
   {
      static Settings s;
      return s;
   }

   // One rest rule for every moving part (ModelStandards 3c: a part with nothing driving it and nothing touching it sleeps), alone and in a group alike:
   // nothing drives it (each part names its drives: a coil's supply, a pulse, a moving stop, a pending trigger, a motor), no ball touches it, over one whole cycle no point of its surface
   // moved more than kMoveM, nor could its surface speed move it more in the next cycle, and every internal state has died away (a coil's current, each winding: |i| <= kStateFrac of its
   // full scale, a level, not a change: a sleeping part is not stepped, so a current still decaying would freeze with it). Alone, the time watched adds up over the part's steps (a cycle can
   // come in shares); a move past the limit, a live state, a drive or a touch starts the watch again from where the part is. In a group the window is the group's cycle: the group restarts
   // the watch of every part a ball touched where it builds the group (Restart, the part's pose then is the one mark), with the same limits.
   // (GroupStepDesign beside the rest rule; runs/2026-11-09-sleep-fix/design.md)
   struct RestWatch
   {
      static constexpr double kMoveM = 1e-9;      // m, at the part's reach: the one limit
      static constexpr double kStateFrac = 1e-9;  // an internal state at rest: at most this fraction of its full scale (a coil's current with the coil held on). With the supply off a current only
                                                  // decays, so its level at a share's end is enough: at a 100 ms time constant a change test would pass it still at 1e-7 of full
      static constexpr double kCycleS = 1e-3;     // s: one physics cycle
      static constexpr int kMax = 4, kMaxState = 2;
      struct Pose   // the part's coordinates and the lever that turns each into a surface move (m per unit); its internal states and the full scale of each
      {
         int n = 0, ns = 0;
         double q[kMax] = {}, reach[kMax] = {};
         double s[kMaxState] = {}, full[kMaxState] = {};
         Pose &Add(const double v, const double r)
         {
            q[n] = v;
            reach[n] = r;
            n++;
            return *this;
         }
         Pose &State(const double v, const double fullScale)
         {
            s[ns] = v;
            full[ns] = fullScale;
            ns++;
            return *this;
         }
         bool Live() const   // an internal state not yet died away
         {
            for (int i = 0; i < ns; i++)
               if (std::fabs(s[i]) > kStateFrac * full[i])
                  return true;
            return false;
         }
      };
      Pose mark;
      double t = 0.0;
      bool on = false;
      bool cycled = false;   // the group restarted it (Restart): mark is the pose at the start of the part's last cycle in a group, the window AtRest judges
      Pose cycleMark;
      void Reset()
      {
         on = false;
         t = 0.0;
      }
      static double Moved(const Pose &p, const Pose &from)
      {
         double m = 0.0;
         for (int i = 0; i < p.n; i++)
            m += std::fabs(p.q[i] - from.q[i]) * p.reach[i];
         return m;
      }
      double Moved(const Pose &p) const { return Moved(p, mark); }
      static bool Still(const double movedM, const double speedMS) { return movedM <= kMoveM && speedMS * kCycleS <= kMoveM; }
      // a group holding the part is built this cycle (a ball touches it): the watch alone starts again, and the pose now is the mark of the group's cycle
      void Restart(const Pose &p)
      {
         Reset();
         cycleMark = p;
         cycled = true;
      }
      // the group's test (AtRest), with nothing driving the part: over its last cycle in a group it moved no more than the limit, its speed now could not, and its states have died away
      bool Rests(const Pose &p, const double speedMS) const { return cycled && !p.Live() && Still(Moved(p, cycleMark), speedMS); }
      // the move over its last cycle in a group (pile sleep's log); -1 = never in a group
      double CycleMoved(const Pose &p) const { return cycled ? Moved(p, cycleMark) : -1.0; }
      // a share dt of the part alone ended at pose p, surface speed speedMS (m/s): true = it rests. A live state restarts the watch as a drive does
      bool Step(const Pose &p, const double speedMS, const bool driven, const bool touched, const double dt)
      {
         if (driven || touched || p.Live())
         {
            Reset();
            return false;
         }
         if (!on || Moved(p) > kMoveM)
         {
            mark = p;
            t = 0.0;
            on = true;
            return false;
         }
         t += dt;
         return t >= kCycleS * (1.0 - 1e-9) && Still(0.0, speedMS);
      }
      // diagnostics (VPX_GROUP_STATS): per part kind (0 jet bumper, 1 gate / spinner / wire switch, 2 disc, 3 flipper, 4 sling plate) the steps alone taken, and how often one ended asleep after being awake
      static long *Counts()
      {
         static long c[10] = {};
         return c;
      }
      static void Book(const int kind, const bool was, const bool now)
      {
         Counts()[kind]++;
         if (!was && now)
            Counts()[5 + kind]++;
      }
      // diagnostics (VPX_GROUP_STATS 'solve alone'): per part kind (as Counts) the alone group's steps, accepted rounds and Evals (books.steps, rounds, evals), [3 kind + 0/1/2]
      static long *Work()
      {
         static long w[15] = {};
         return w;
      }
      static void BookWork(const int kind, const Books &bk)
      {
         Work()[3 * kind] += bk.steps;
         Work()[3 * kind + 1] += bk.rounds;
         Work()[3 * kind + 2] += bk.evals;
      }
   };


   class Group;

   // What a coordinate of a part is, for the group. A coordinate may have an unknown or not (a body on a stop, stuck or held has none); a surface's column names it either way.
   struct CoordInfo
   {
      double rate = 0.0;       // its rate now
      double given = 0.0;      // with no unknown: its move over the step, from BeginStep on (0 = at rest; a driven stop's move). The work this does on the balls is booked as a drive
      double invM = 0.0;       // 1 / its mass or inertia while it has an unknown
      double invMFree = 0.0;   // the same while it has none: what a ball meets when it pushes the body off (0 = no such body)
      double reach = 0.0;      // the distance from which rate x reach is a speed, m: the solver's units, the far test
      double maxMove = 0.0;    // a Newton round moves it at most this; 0 = no limit
      double settle = 0.0;     // 0: its Newton move counts with the balls', as a speed at its reach. > 0: it stays out of theirs, and is solved when its own rate changes by no more than this (the cord's plate)
      int blockedSide = 0;     // with no unknown: it rests on a stop blocking this side (+1: larger q); 0 = held by friction only
      bool noInertia = false;  // true = its motion has no inertia row (its move a balance of damper, spring and loads); invM may still carry a weight for other uses (the energy
                               // stop, the closure); PartAccel gives it 0 (no acceleration to predict with)
   };

   // What a part says about its step: facts in its own numbers. The factors are the group's (Settings), in this one place. Kept as the shortest so far, so nothing is stored; why: the part's own number, for the trace.

   // touch_predict: the smallest root of gap - d/2 = v t + a t^2 / 2, taken closing (the stable form 2 s / (v + sqrt(v^2 + 2 a s)), or (sqrt(v^2 + 2 a s) - v) / a where that has
   // no positive denominator). inf: none, or within d at the start (gap <= d: not an event)
   inline double TouchRoot(const double gap, const double v, const double a, const double d)
   {
      double t = std::numeric_limits<double>::infinity();
      if (!(gap > d))
         return t;
      const double s = gap - 0.5 * d, disc = v * v + 2.0 * a * s;
      if (disc >= 0.0)
      {
         const double q = v + std::sqrt(disc);
         const double tr = q > 0.0 ? 2.0 * s / q : a > 0.0 ? (std::sqrt(disc) - v) / a : -1.0;
         if (tr > 0.0)
            t = tr;
      }
      return t;
   }

   // touch_predict piece 3 (runs/2026-11-22-touch-predict/design.md 3.2a): a hard stop a part states at the step's start (Part::StopsNow), in its coordinate's own units (m or rad):
   // gap > 0 to it; v the closing rate (the body's rate less the stop's own speed, along side); a the closing acceleration (the part's start accelerations, PartAccel; 0 without
   // them); vs the stop's own closing speed (side x its speed: the end gap is gap - side dq + vs h); m the mass at the stop (kg, or kg m^2 for a turning body); k its Hertz
   // stiffness in the same units (N/m^1.5, or N m / rad^1.5: k_lever x lever^2.5); coord the part's coordinate, side +1: the stop blocks larger q; id its StopExcess bit
   struct StopNow
   {
      double gap = 0.0, v = 0.0, a = 0.0, vs = 0.0, m = 0.0, k = 0.0;
      int coord = 0, side = 1;
      unsigned id = 0u;
   };
   constexpr int kMaxStopsNow = 16;   // a part's stops stated at once (BodyAxes: 4 axes x 4 stops)
   // touch_predict design 3.8f: a soft spring a part leaves out of a step's solve (Part::SpringsOut): its id (the part's StepFacts why), start gap (m, > 0 open), signed
   // closing rate (m/s, > 0 closing) and the spring's own omega (rad/s)
   struct SpringOut
   {
      int id = 0;
      double gap = 0.0, v = 0.0, omega = 0.0;
   };
   constexpr int kMaxSpringsOut = 4;   // a part's springs left out at once (the most a part can leave out in one step)
   // ASSUMED (design 3.3, 11-21 decision 3): the bat's, jet ring's and cord plate's stops state no stiffness of their own; a steel-on-steel Hertz stop of this radius (m) sets
   // their d only (not their law). Real data replaces it: docs/unified-physics/PartData.txt (no stop stiffness there for these parts yet)
   constexpr double kAssumedStopR = 5e-3;
   // that stop's k at a lever of l m, as the coordinate takes it (l = 1: a sliding body, N/m^1.5; a turning one: N m / rad^1.5, the contact's squash l x angle and its force at l)
   inline double AssumedStopK(const double l) { return (4.0 / 3.0) * Materials::EstarPa(Materials::StopSteel) * std::sqrt(kAssumedStopR) * std::pow(l, 2.5); }
   // d per stop (design 3.3): the larger of the arrival squash (5 m va^2 / (4 k))^(2/5), va = sqrt(v^2 + 2 a gap) when closing, and the resting squash (F / k)^(2/3) under
   // F = m a (a > 0 only). 0: not arriving (no event)
   inline double StopD(const double m, const double k, const double gap, const double v, const double a)
   {
      if (!(k > 0.0) || !(m > 0.0))
         return 0.0;
      const double va2 = v * v + 2.0 * a * gap;
      const double va = va2 > 0.0 && (v > 0.0 || a > 0.0) ? std::sqrt(va2) : 0.0;
      const double dA = va > 0.0 ? std::pow(5.0 * m * va * va / (4.0 * k), 0.4) : 0.0, dR = a > 0.0 ? std::pow(m * a / k, 2.0 / 3.0) : 0.0;
      return std::max(dA, dR);
   }

   class StepFactList
   {
   public:
      explicit StepFactList(const Settings &s) : set(s), h(s.hMax) {}
      // touch_predict (design 3.8f): set by the group when the prediction is on; ballF: each ball's net force now (ChooseStep's fNet, the cord-ball's closing acceleration).
      // Off: Spring and the predicted Approach are today's
      bool predictOn = false;
      const V3 *ballF = nullptr;
      V3 BallF(const int i) const { return ballF != nullptr ? ballF[i] : V3(); }
      bool springSet = false;   // the predicted approach set the shortest so far (the counters and the trace read it, with its gap, closing rate and acceleration, d and root)
      double sGap = 0.0, sV = 0.0, sA = 0.0, sD = 0.0, sT = 0.0, sOm = 0.0;
      // a ball closing on a soft spring's engagement (the cord-ball, a ball touch: pieces 1-2) at gap and rate, aClose() its closing acceleration (the ball's from BallF): with
      // the prediction on, the step ends at the smallest root of gap - d/2 = rate t + a t^2 / 2, d = max(va / omega, a / omega^2) (the spring's own squash at the arrival speed
      // va, or under a; the code's own omega); within d or no root: no limit (the spring's clock takes it once engaged). Off: today's Approach
      template <class A> void Approach(const double gap, const double rate, const double omega, const int why, const A &aClose)
      {
         if (!predictOn || !(omega > 0.0))
         {
            Approach(gap, rate, omega, why);
            return;
         }
         const double a = aClose(), d = SpringD(gap, rate, a, omega);
         if (Engaged(gap, rate, omega, why, d))
            return;
         SetSpring(TouchRoot(gap, rate, a, d), gap, rate, a, d, omega, why);
      }
      // design 3.8f (amended): a part's own soft spring (the bat's rest spring, the link slack, the plunger rod's outer spring) at gap and closing
      // rate: with the prediction on, no prediction and no acceleration: within d at the start (d = SpringD(gap, rate, 0, omega), the closing rate only) it is engaged (its
      // own clock, Engaged); else no limit (bat, link, plunger: zero force while open and soft enough that a step starting outside d cannot reach it, paper
      // runs/2026-11-23-touch-goback/s_springs_out.txt; the seats: left out of the step's solve, Part::SpringsOut, and checked after it). Off: today's Approach
      void Spring(const double gap, const double rate, const double omega, const int why)
      {
         if (!predictOn)
         {
            Approach(gap, rate, omega, why);
            return;
         }
         if (omega > 0.0 && Engaged(gap, rate, omega, why, SpringD(gap, rate, 0.0, omega)))
            touchStats.springEngaged++;
      }
      // d (design 3.3, as StopD for a spring): the spring's own squash at the signed arrival speed va = sqrt(v^2 + 2 a gap) (closing), or under a > 0: max(va / omega, a / omega^2)
      static double SpringD(const double gap, const double rate, const double a, const double omega)
      {
         const double va2 = rate * rate + 2.0 * a * gap;
         const double va = va2 > 0.0 && (rate > 0.0 || a > 0.0) ? std::sqrt(va2) : 0.0;
         return std::max(va / omega, std::max(a, 0.0) / (omega * omega));
      }
      // K1 (design 2.4): within d at the start the spring is engaged: its own clock, as the part does once engaged (steady: the closing rate's size within vSteady, as the
      // parts' engaged rate is a size). True: taken (no event)
      bool Engaged(const double gap, const double rate, const double omega, const int why, const double d)
      {
         if (gap > d)
            return false;
         Stiffness(omega, std::fabs(rate) <= set.vSteady, why);
         return true;
      }
      void SetSpring(const double t, const double gap, const double rate, const double a, const double d, const double omega, const int why)
      {
         if (!(t < h))
            return;
         Lim(t, why);
         springSet = true;
         sGap = gap, sV = rate, sA = a, sD = d, sT = t, sOm = omega;
      }
      void Stiffness(const double omega, const bool steady, const int why)   // a stiffness in the motion: its natural frequency; steady: the motion it carries is at rest
      {
         if (omega > 0.0)
            Lim((steady ? set.omegaHRest : set.omegaH) / omega, why);
      }
      void Approach(const double gap, const double rate, const double omega, const int why) { Arrival(gap, rate, set.omegaH / omega, why); }   // closing on a stiffness of this frequency: reached in about two steps, not overshot
      void Arrival(const double gap, const double rate, const double shortest, const int why) { Lim(std::max(set.arrivalShare * gap / rate, shortest), why); }   // closing on something at this rate; no shorter than this
      void Turn(const double radius, const double speed, const int why) { Lim(set.turnMaxRad * radius / speed, why); }   // turning round a centre this far away at this speed
      void TimeLeft(const double t, const int why) { Lim(t, why); }   // something happens in this time
      void TimeConstant(const double tau, const int why) { Lim(set.tauShare * tau, why); }   // a state of its own relaxes with this time constant
      void Field(const double distance, const double speed, const double accel, const int why)   // a force that changes over this distance, on a body at this speed and acceleration
      {
         const double d = set.fieldShare * distance;
         if (accel > 1e-9)
            Lim((std::sqrt(speed * speed + 2.0 * accel * d) - speed) / accel, why);
         else if (speed > 1e-9)
            Lim(d / speed, why);
      }
      double H() const { return h; }
      int Rule() const { return rule; }

   private:
      void Lim(const double c, const int why)
      {
         if (c < h)
         {
            h = c;
            rule = why;
            springSet = false;   // (touch_predict: the predicted Approach sets it again after its own Lim)
         }
      }
      const Settings &set;
      double h;
      int rule = 0;
   };

   // The step's inertia, one law for every body (balls and parts): over the move dq the momentum goes from p0 to p1 with dq = h Mb^-1 (p0 + p1) / 2,
   // Mb^-1 the mean of the start and end inverse inertia. The body's row is p1 - p0 - h Q (Q its forces over the move), its end rate p1 / M1.
   // A fixed mass (a ball, a gate's plate, the jet bumper's skirt and ring, the flipper's plunger) is the same law with Mb = m: the row 2 m dq / h - 2 m v, the end rate 2 dq / h - v
   template <class T> inline T InertiaRow(const T &dq, const T &v, const double m, const double h) { return dq * (2.0 * m / h) - v * (2.0 * m); }
   inline double InertiaSlope(const double m, const double h) { return 2.0 * m / h; }   // the row's slope along dq
   template <class T> inline T EndRate(const T &dq, const T &v, const double h) { return dq * (2.0 / h) - v; }
   // An inertia that varies with the pose (the flipper's bat, the sling plate): I0 at the step's start, I1 at its end, p0 = I0 w0
   struct MeanInertia
   {
      double I1, invMean, p0, p1;
      MeanInertia(const double I0, const double I1_, const double p0_, const double dq, const double h) : I1(I1_), invMean(0.5 * (1.0 / I0 + 1.0 / I1_)), p0(p0_), p1(2.0 * dq / (h * invMean) - p0_) {}
      double Row() const { return p1 - p0; }
      double Slope(const double h) const { return 2.0 / (h * invMean); }
      double EndRate() const { return p1 / I1; }
      // dT/dq at fixed p, T = p^2 / (2 I) (the part's force takes it off): the step's mean of p^2 / 2 times the part's chord (or slope, for a very small move) of 1/I over the move
      double KineticSlope(const double dInvI) const { return dInvI * 0.25 * (p0 * p0 + p1 * p1); }
   };

   // A massless coordinate's contacts as its first guess sees them (Group::MasslessGuess, Part::MasslessGuess): Push(dq) their push along it at the step's end (N) when it
   // moves dq, by the full end-push law (Group::EndNormal, the law the solve's row takes) along each contact's depth linearized at the step's start in dq, the balls' guessed
   // moves and every other unknown held; dPush its slope (N/m; <= 0 where the law's force rises with depth: each push falls as the part moves on). Law evaluations only, no
   // probe. start: the move that keeps the depth of the contacts touching at the step's start (-inf with none); tol: the solver's tolerance on depth as a move of it (m)
   struct MasslessRow
   {
      virtual double Push(double dq, double &dPush) const = 0;
      double start = -INFINITY, tol = 0.0;
   };

   // A moving part of a group (GroupStepDesign.txt piece 1; 10.1; 18): it describes its bodies, stored energy, losses, drives and grip, and the group moves them with
   // the balls in one solve. The unknowns x: per ball the move (3) and the spin change (3), then each part's own (NumDof of them, from off). The balls' residual
   // rows are 2 m dc / h - 2 m v - h F and I dw - h M; a part adds its forces on the balls (averaged over the step) to F and M and writes its own rows.
   // Every call of a step reads the balls' state at the step's start (BeginStep's b) and the move x.
   // Its values by lifetime (PartRecords): a part declares its state records, step work and attempt work; the group alone saves, restores and wipes them.
   class Part : public PartRecords
   {
   public:
      virtual ~Part() = default;
      bool guessAccel = false;   // [Contact] part_guess_accel (Settings::partGuessAccel, set by the group before BeginStep)
      bool gripInStep = true;    // [Contact] grip_in_step (Settings::gripInStep, set by the group before BeginStep): its grip limit from each Eval's own unknowns; false = UpdateGrip between rounds
      // lasting_rule (brief2, design 2.4 revised): set by the group only around its steady-forces start acceleration (PartAccelSlow): its Eval leaves out its seats' and
      // compliant stops' reactions (force and Jacobian); SteadyHold then makes each such seat or stop the one-sided constraint it is in the steady problem
      bool steadyOnly = false;
      // lasting_rule: acc, its coordinates' steady accelerations with no seat or stop reaction (PartAccelSlow, the state now): each coordinate on or inside a seat or compliant
      // stop whose acceleration points into it is held there (0); one pointing away keeps it. None: nothing (a part whose stops are events: no unknown while on them)
      virtual void SteadyHold(double * /*acc*/) const {}
      mutable const NearList *nearNow = nullptr;   // a hinge side: the probe of a surface it carries takes only these pieces (this attempt's list); null = all
      // the part finder: at the cycle's start, how far it can turn in the cycle of T s with the balls of its island holding E J of kinetic energy (design_reach.md section 1). None: no lists
      virtual void CycleTurn(double /*E*/, double /*T*/) {}
      double eOwnJ = -1.0;   // energy skip test: what it can hold this cycle before a ball touches it (its kinetic energy, drive work, squash; J); -1 = not given (the host sets it each cycle)
      // the part finder (group A): the range of its coordinates its cycle lists were sized for is a size only, made complete by this check after each solve: false = the solved
      // move qe (the end trial) left it; CycleRegrow then sets the range again from its state now (CycleTurn over T with E) joined to the old range and the solved place
      virtual bool CycleRangeHolds(const double * /*qe*/) const { return true; }
      virtual void CycleRegrow(const double * /*qe*/, double /*E*/, double /*T*/) {}
      // what it is
      virtual int NumDof() const = 0;
      virtual int MaxDof() const { return NumDof(); }   // the most its NumDof can be inside a cycle (the group's storage is sized between cycles)
      virtual int NumCoords() const = 0;                // constant between cycles
      virtual int DofOf(int coord) const = 0;           // the coordinate's place among its unknowns now; -1 = it has none now
      virtual CoordInfo Coord(int coord) const = 0;
      // the part's stored energy and its own bodies' kinetic energy at the balls' positions b (the balls' own energy is the group's)
      virtual double Energy(const Ball *b, int nb) const = 0;
      // the part's own force on each ball at the balls' positions b and its state now, added to F[i] (one per group ball): only a force its Eval puts on a ball directly, not
      // through an item, and no rate term (touch_predict's net force, ChooseStep; runs/2026-11-22-touch-predict/design.md 2.7). Writes no state. None: nothing
      virtual void BallForceNow(const Ball * /*b*/, int /*nb*/, V3 * /*F*/) const {}
      // true: its Eval can push ball i directly (not through an item) in the step from its state now (the far test's own-ball rule: brief_aftercheck2 rule 3). None: false
      virtual bool PushesBall(int /*i*/) const { return false; }
      // a step of h from the state b: its start values, and the first guess of its own unknowns into x[off..]
      virtual bool BeginStep(const Ball *b, int nb, double h, double *x, int off) = 0;
      // the step's forces at x (see above); with J its entries of the residual's Jacobian (the balls' rows and columns in the group's layout). The group adds the balls' reaction on its own rows
      virtual bool Eval(const double *x, int off, double h, V3 *F, V3 *M, double *Res, Jac J) = 0;
      // between the solve's rounds: its grip impulses on the balls from the rates at x; returns their largest change (m/s)
      virtual double UpdateGrip(const double *, double) { return 0.0; }
      virtual bool InRange(const double *, int) const { return true; }   // the move x may be tried (no layer squashed to nothing)
      // the step's length: facts, from the state now (accuracy only; GroupStepDesign 10.3)
      virtual void StepFacts(const Ball *b, int nb, const Settings &s, StepFactList &f) = 0;
      // hard things: the events of a step, run by Group::Step
      // > 0: the move x carries a body past a hard stop by this much (the step is shortened to end on it; piece 1 item 7). mask: the stops counted (bit k = the part's stop k)
      virtual double StopExcess(const double *, int, unsigned = ~0u) const { return -INFINITY; }
      // the stops the move x carries it past, each on its own (bit k): only these shorten a step, so a stop a body is on and leaving never does
      virtual unsigned CrossingStops(const double *x, int off) const { return StopExcess(x, off) > 0.0 ? ~0u : 0u; }
      // touch_predict piece 3 (design 3.2a): its armed hard stops at the step's start, at most max, into out (StopNow, SI); acc: its coordinates' start accelerations (the group's
      // PartAccel; nullptr: each closing acceleration 0). None for a coordinate with no unknown (pinned) or a stop it is on or past (gap <= 0). Writes nothing of its own
      virtual int StopsNow(const double * /*acc*/, StopNow * /*out*/, int /*max*/) const { return 0; }
      // touch_predict design 3.8f: its soft springs open by more than d at the step's start (d = StepFactList::SpringD(gap, rate, 0, omega)), left out of this step's solve
      // (force and Jacobian zero; step work, decided from the start state), at most max into out. Called once per step after WipeStepWork. None: nothing left out
      virtual int SpringsOut(SpringOut * /*out*/, int /*max*/) { return 0; }
      // the left-out spring id back in this step's solve (engaged; -1: all of them)
      virtual void SpringIn(int /*id*/) {}
      // a left-out spring id's exact gap and signed closing rate at the solved end, from each coordinate's move dq and end rate (its own units). False: not one of its own
      virtual bool SpringGapEnd(int /*why*/, const double * /*dq*/, const double * /*rate*/, double & /*gap*/, double & /*closing*/) const { return false; }
      double stopNear = 0.0;   // touch_predict: > 0 only while the group accepts a step that ended within d of a predicted stop (Accept(h, true)): that d (its coordinate's units), the 'at the stop' nearness of this event (design 2.4); 0: the part's own
      virtual bool ArrivingAtStop() const { return true; }               // the move last tested by StopExcess is closing on what it came near
      // every stop in mask (bit k = the part's stop k) is reached by a coordinate with no inertia (a property of the stop: JetBumperDesign 2.2R d2, the massless skirt's
      // rigid stop): reaching it is no impact (no speed changes, only which equation holds), so a step whose move crosses it is solved again on it over the same step
      // (Step's pin check: on it at any crossing, PinOnStop), never ended on it by the stop search. Default false: today's rule (on it within kOnStop or a predicted d)
      virtual bool StopsMassless(unsigned /*mask*/) const { return false; }
      virtual bool PinOnStop(const double *, int) { return false; }      // on its hard stop already and the move x just solved would take it on past: it stays there. False: nothing changed
      virtual bool FreedByStep() { return false; }                       // a body with no unknown: the forces of the step just solved take it off, so it has one and the step is solved again
      // the balls' reaction on it in this evaluation, before its Eval: per coordinate (one with no unknown too), and the force on the whole part (a pivot's friction goes with its load). Only a part carrying a surface hears it
      virtual void Loads(const double *, const V3 &) {}
      // with the Jacobian, after Loads and before its Eval in the same evaluation: the slope of that force on the part over every unknown, rows x, y, z of stride `stride`, nU
      // columns (dF null: no Jacobian). Read in that Eval only (a pivot's sliding friction limit on its load)
      virtual void LoadSlope(const double * /*dF*/, int /*stride*/, int /*nU*/) {}
      // the step taken (after an Eval at the solution, before the group moves its balls); onStop: it ended on the hard stop. Its drive work and losses of the
      // step, and whether a ball went through it
      virtual void Accept(const double *x, int off, double h, bool onStop, double &driveJ, double &lossJ, bool &through) = 0;
      virtual void AfterStep(const Group &) {}   // the step taken and the balls moved: what the part keeps of its own shapes' contacts
      // reads piece 1, after Accept: whether its contacts' written results stand (a part's trial pose is formed as its Accept forms the pose, reads piece 2); false: an input
      // of the read changed in Accept (a drop target's phase: its solidity), so its contacts are probed as before
      virtual bool ReadKept() const { return true; }
      // an energy step (Group::EnergyStep): the state kept and put back (its state records, the same the engine's snapshot copies); its bodies' kinetic energy and all their speeds times s; what a step's forces left for the next one is put back
      void SaveState()
      {
         sv.resize(StateBytes());
         SaveRecords(sv.data());
      }
      void RestoreState()
      {
         RestoreRecords(sv.data());
         AfterRestore();
      }
      virtual void AfterRestore() {}   // its state put back: what is derived from it is made again (the bat's pivot)
      const unsigned char *SavedState() const { return sv.data(); }   // the net's saved records, in the order the part declared them (its notes)
      virtual double KineticJ() const { return 0.0; }
      virtual double StopSquashJ() const { return 0.0; }   // the energy reach: what its compliant stops hold above their unloaded state, by each stop's own law (J); a stop that acts by restitution holds nothing
      virtual double PendingNetJ() const { return 0.0; }   // drive less loss already in its state but not yet booked (an impact taken before the cycle's book opens, booked at the next Accept): the book opens before it (J)
      virtual void ScaleSpeeds(double) {}
      virtual void AfterEnergyStep() {}
      virtual void HoldArcs() {}   // no solve in this attempt: what the part solves within itself stays as it is
      // diagnostics (rule 8): an attempt of a step failed and was halved (slot: its place in Group::halveDiag); the part keeps what its last round evaluated, Res
      // the residual of that round (its rows from off). Told only when an energy step is reported
      virtual void KeepFailNote(int, const double *, int) {}
      virtual std::string FailNote(int) const { return std::string(); }
      virtual std::string StartNote() const { return std::string(); }
      virtual std::string StopNote() const { return std::string(); }    // diagnostics (VPX_GROUP_STOP_TRACE): its state at a stop check   // after an energy step: the state it saved at the step's start, full precision (for an exact replay)
      virtual std::string SearchNote(const double *, int, double) const { return std::string(); }   // diagnostics (VPX_GROUP_SEARCH_TRACE): the part's state for the move x over h
      virtual std::string RowNote() const { return std::string(); }   // diagnostics (VPX_GROUP_ROUND_TRACE): the terms of its rows at its last evaluation
      virtual std::string LastProbeNote() const { return std::string(); }   // diagnostics (VPX_GROUP_ROUND_TRACE): what its last surface probe found (a wire's pieces)
      virtual std::string ContactNote(const double *, int, double, const double *) const { return std::string(); }
      virtual std::string HistoryNote() const { return std::string(); }   // diagnostics (VPX_GROUP_HISTORY_TRACE): its state and energies after an accepted step (read only)   // diagnostics (VPX_GROUP_CONTACT_TRACE): its state and row terms for the move x over h, its residual Res (read only)
      virtual void BallsMoved(const Ball *, int) {}              // the balls were moved with no step of its own
      virtual void ExplicitMove(const double *, int, double, double *) const {}   // its own unknowns in an energy step's explicit round
      virtual double EndResidual() const { return 0.0; }         // > 0: a step of a group holding this part counts as solved only with its residual within this (m/s; Settings::tolEndRes)
      // a part with a massless coordinate (CoordInfo invM 0 with an unknown: a stand-up target's face, standupface.h): its stored energy's change over the move x (J), which the
      // balls touching it pay (Group::MasslessEnergy; runs/2026-11-19-standup-p2/design.md section 3 b); slope (not null): its change with each of its unknowns, added at off + d
      virtual double MasslessStoredChange(const double *, int, double *) const { return 0.0; }
      // its massless coordinate d's first guess (Group::MasslessGuess, design section 1 a: a massless face follows the ball): its own row solved with its contacts' end push
      // (row: MasslessRow), the balls' guessed moves held; into x at off + d
      virtual void MasslessGuess(int, const MasslessRow &, double *, int) {}

   private:
      std::vector<unsigned char> sv;   // the net's copy of its state (SaveState)
   };

   // One contact's held law, its values and its terms: the one law on plain data (contactlaw.h, core build piece 1). Item is a Law (its own law: Eval, the books);
   // LhSolve / LhPair hold a copy of the values for each contact of a local hit and call the same terms
   using ContactLaw::Law;
   struct Item : Law
   {
      int a = -1, b = -1, s = -1;
      int nearK = -1;                 // >= 0: inside an attempt its probes take the group's list nearL[nearK] (a hinge side's pieces)
      bool touching = false;
      // lasting_rule (runs/2026-11-23-long-step/design.md 2.4): the contact cannot open in its next vibration (E_vib < E_unload about its slow balance), set by ChooseStep
      // at each step's start; kept between cycles with the stretch (SurfaceState, RubberState); cleared when the contact opens. Its entries (Hit::en) follow it
      mutable bool lasting = false;
      V3 xi;                          // the shear spring's stretch (in the contact plane)
      RubberContact::SlipMem sm;      // friction_edge: the one-group stretch's grip / slip record of the last accepted step (KinkDesign 4d; a contact's own on its list entry, cl); none: default
      RubberContact::RollAngle ra;    // the rolling and twist springs' angles (roll_model 1)
      // kept gap (StepListDesign 8.3): an untouched surface's kept state, read only by its own step-start rule (SlowForces, BeginAttempt): the gap g0 of its last step-start read
      // as FarGap forms it, the ball's centre c0 then IN THE SURFACE'S OWN FRAME (KeptCentre) and the radius R0 (gapHas: one kept; renewed only by the step start's read,
      // carried between cycles in SurfaceState::keptGap); gapCn, gapB: this start's centre in that frame and bound g0 - |gapCn - c0|; gapSkip: this step's start found it beyond
      // the step rule's reach by the bound (no read: its hNow is not this step's); gapRead: this step's start read it (the counters' 'made'); gapTested, gapFar, gapH: the far
      // test on the bound, once per step at its first attempt's h (every later attempt's h is shorter). pk: its kept pieces, the surface's own record (SurfaceState::keptGap,
      // given by the owner at the cycle's start, renewed in place; null: none). gapSetup: its kept gap is the cycle start's setup read (SetShapeItem; B1 counters)
      mutable double gapG0 = 0.0, gapR0 = 0.0, gapB = 0.0, gapH = 0.0;
      mutable V3 gapC0, gapCn;
      mutable bool gapHas = false, gapSkip = false, gapRead = false, gapTested = false, gapFar = false, gapSetup = false;
      mutable bool enWait = false;   // (s8b: a written result's step-start entries wait for SlowForces' end, built per piece there: StartEntriesKept)
      RubberContact::PieceKeep *pk = nullptr;
      const Hit *ek = nullptr;   // B1 (StepListDesign 15): the touch check's end entries of the last cycle's last Accept, kept by the owner (SurfaceState::endKept): the
                                        // cycle's first step's written entries (StartEntriesKept); null: none
      std::vector<ContactList::Entry> cl;       // contact identity 2b-1: a fixed static surface's contacts at the last accepted step's end (ContactListAccept; ContactMem::cl between cycles)
      // the springs' stored energy the books read (J): contact identity 2b-3, an item with contacts (cl): theirs, each at the stiffness its memory was stored at (ContactList::StoredE)
      double ShearE(const double d) const { return !cl.empty() ? ContactList::StoredE(cl, false) : 0.5 * Kt(d) * xi.Dot(xi); }
      double RollE(const double d) const { return !cl.empty() ? ContactList::StoredE(cl, true) : 0.5 * Kr(d) * ra.th.Dot(ra.th) + 0.5 * Ktw(d) * ra.tw * ra.tw; }
      // [Contact] the elastic seam (multi-contact piece 1): the contact's stored energy at a place of the ball, V of its depth. The energy books read it here.
      double Energy(const Hit &h) const { return V(h.delta); }
      // the stiffness slot k: the held kH (dk/dc = 0), read through here so a later piece can give it a law of its own. No reader yet. (An accessor, not a field:
      // kH is also written outside this file, contactsystem.cpp and cordfixed.h, and a second copy could drift from it.)
      double Stiff() const { return kH; }
      // what the elastic seam hands the step for one contact over one move
      struct ElasticEnd
      {
         double fe = 0.0;          // the elastic normal force over the move, N: the chord (V(d1) - V(d0)) / (d1 - d0)
         double dd = 0.0;          // the depth change along gd: d1 - d0
         double kc = 0.0;          // the chord's slope d fe / d d1 (K / 2 for a vanishing change): Newton's stiffness (only when asked for)
         double dE = 0.0;          // the elastic energy the move stores, fe dd (no reader yet)
         bool cf0U = false;        // (VPX_GROUP_CLAMP_TRACE: the contact's correction was left out)
         bool avg = false;         // push_average: in scope (one ball, a static surface): gd is Gonzalez on gb, Newton's slope the averaged form
         double gb[3] = { 0.0, 0.0, 0.0 };   // push_average: the path-average push direction g_bar on the ball's centre (gm when S = 0)
         double S = 0.0, Fm = 0.0, F1 = 0.0;  // push_average: Simpson's sum F0 + 4 Fm + F1 and the mid and end elastic forces, N
         Pt pm;                    // push_average: the probed mid depth's point (its u and s: Fm and Newton's K(dm), one root; piece 1d)
         Path P;                   // the step's depth path d0 -> d1 (contactlaw.h: each end's one square root; the caller's damping and patch terms read it)
      };
      // the elastic force of one contact over the move h0 -> hm -> h1 (depths d0, dm, d1): its mid gradient Gm, its discrete gradient gd over the move (Gonzalez on dq, iM),
      // the force fe along gd and, asked for, its slope kc. Defined after Group (it takes Group's Gonzalez).
      ElasticEnd Elastic(const Hit &h0, const Hit &h1, const Hit &hm, double d0, const double *dq, const double *iM, int na, int nq, double noiseD, const Settings &set, bool trace, bool wantKc,
                         double *gm, double *gd) const;
   };

   // local_hit ([Contact] local_hit; HitDesign.md 3, 4): one hit's local problem: a ball (centre X, velocity V, spin W) and its contacts with static flat faces, each face's
   // plane held from the hit's start (depth dA - n . (X - X0): the frozen frame, exact on a flat face; no engine probe inside the hit), each contact's state its grip stretch
   // xi, tilt th and twist tw (world vectors, as Item::xi, ra). One local step (Step): the engine's method (implicit midpoint + discrete gradient) solved per contact:
   // (1) each depth predicted from its last two steps (the first: the closing rate's); (2) with the depths and each element's grip / limit mode held, one linear solve of the
   // grip rows (SolveR); (3) all depths solved together, Newton on d - a - B N(d) (DepthSolve); (4) the modes judged at the answer (ModesOf): redo (2) at the solved depths
   // while a mode changed, a solved depth differs from its prediction by more than dTol (0.1 %), the work the limit direction's (and rolling coefficient's) change can still
   // do over the step is 1 uJ or more (Same), or the step's energy rose more than eLim (1 uJ, Requirements A 8). The law term by term the paper's (runs/2026-12-04-localhit
   // terms.py with terms2.py's engine damping and values and terms_cur.py's twist limit from the round's depth; C++ form cpp/terms.cpp), each term from the contact's engine
   // Item: Chord (the elastic chord), KKStep or Hunt-Crossley 1.5 alpha fe, LossStep, RateC (the separation), Kt / Kr / Ktw at the round's end depth, PatchOfForce (aE),
   // shearTan, mt, mRed, mu, rollingMu, E, tanDelta, twist. The springs' patch rule: a growing patch holds the force (sig = -p vc / dm, p 0.5 shear, 1.5 tilt and twist)
   struct LhSolve
   {
      static constexpr int kC = 6, kE = 3 * kC, kR = 5 * kC, kS = 9 + 7 * kC;   // contacts (a physical size: the ball, the playfield, a few faces), elements, rows, state
      static constexpr double dTol = 1e-3, eLim = 1e-6;
      struct Mode { bool grip = true; double u[2] = { 0.0, 0.0 }, cf = 0.0, N = 0.0, r = 0.0; };
      struct El { int c = 0, kind = 0, de = 0, off = 0, st = 0; double k = 0.0, cc = 0.0, sig = 0.0, al = 1.0, be = 0.0, x0[2] = {}, x1[2] = {}, rate[2] = {}, E[2] = {}, ae = 0.0; };
      // build 3 (lean): the local problem is plain data filled once at the hit's start: the ball, each contact's held plane and its law (Law: the engine's own terms, a copy
      // of the values, not of the code), and the per-hit constants of the rows (Begin). Rows: per contact 5 (grip 2, tilt 2, twist 1), row i's Jacobian on (V, W) is
      // (Jt_i, sc_i Js_i): Jt the tangents (grip; 0 otherwise), Js the grip's T^T [n]x, the tilt's T^T, the twist's n^T; sc_i the grip's lever R - dm / 2 (this round's), else 1
      int nc = 0;
      double m = 0.0, I = 0.0, R = 0.0, h = 0.0;
      double g[3] = {}, X0[3] = {};
      Law L[kC];
      double n[kC][3] = {}, dA[kC] = {};
      bool rollOn[kC] = {};
      Mode md[kC][3], nm[kC][3];
      El el[kE];
      int ne = 0, nr = 0;
      double T[kC][3][2] = {}, Jt[kR][3] = {}, Js[kR][3] = {}, sc[kR] = {}, Ptt[kR][kR] = {}, Pss[kR][kR] = {}, gt[kR] = {}, Wen[kR][kC] = {}, Wnn[kC][kC] = {}, g3[kC] = {};
      double q0[6] = {}, Fm[kR][1 + kC] = {}, Wee[kR][kR] = {}, rf[kR] = {};
      double Ag[kR][kR] = {}, rhs[kR][1 + kC] = {};
      double acc[6] = {};   // the last Finish's acceleration and spin's (force / mass): the engine's next first guess
      double Nv[kC] = {};   // the depth solve's N at its answer
      Law::Pt p0s[kC];      // each contact's step-start depth point (d0s; once per step: contactlaw.h's one square root of a depth)
      double rise = 0.0;    // the accepted step's energy change (J)
      long redo = 0;        // rounds redone for an energy rise alone
      uint64_t tk[4] = {};  // local_hit build 3 (TouchStats lhPh): rdtsc ticks in SolveR, DepthSolve, Finish + ModesOf + Same + the depth checks, Energy; DepthSolve's Newton iterations
      long dIts = 0;
      double eS = 0.0;      // build 3: the last accepted step's end energy (the next step's start; eSOk false: read it)
      bool eSOk = false;
      double Depth(const int c, const double *X) const { return dA[c] - (n[c][0] * (X[0] - X0[0]) + n[c][1] * (X[1] - X0[1]) + n[c][2] * (X[2] - X0[2])); }
      // kinetic + height + each pressed contact's squash, grip, tilt and twist springs at its depth (as Group::Energy counts them)
      double Energy(const double *s) const
      {
         double e = 0.5 * m * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]) + 0.5 * I * (s[6] * s[6] + s[7] * s[7] + s[8] * s[8]) - m * (g[0] * s[0] + g[1] * s[1] + g[2] * s[2]);
         for (int c = 0; c < nc; c++)
         {
            const double d = Depth(c, s);
            if (d <= 0.0)
               continue;
            const double *x = s + 9 + 7 * c;
            e += L[c].StoredP(L[c].At(d), x[0] * x[0] + x[1] * x[1] + x[2] * x[2], x[3] * x[3] + x[4] * x[4] + x[5] * x[5], x[6] * x[6]);   // (the law's StoredP from the point: no root but its own, piece 1d)
         }
         return e;
      }
      // the normal law over the step d0 -> d1 (Eval with damping_integral): fe the elastic chord, N = max(0, fe + cD dd / h), dN = dN/dd1 (the depth solve's slope):
      // Law::NormalP on the path from the step's start point p0s[c] (d0) to d1
      void Normal(const int c, const double d1, double &fe, double &N, double &dN) const
      {
         const Law &l = L[c];
         l.NormalP(l.PathOf(p0s[c], l.At(d1)), h, fe, N, dN);
      }
      // the law's own separation (HitCostDesign 2): open, or its push F(d) + c(d) d_dot at 0 or less while it opens
      bool Opening(const int c, const double *s) const
      {
         const double d = Depth(c, s);
         if (d <= 0.0)
            return true;
         const double vc = -(n[c][0] * s[3] + n[c][1] * s[4] + n[c][2] * s[5]);
         const Law::Pt p = L[c].At(d);   // (F and the damping rate from the one point: piece 1d)
         return vc < 0.0 && L[c].FP(p) + L[c].RateCP(p) * vc <= 0.0;
      }
      static void Basis(const double *nn, double Tb[3][2])   // two tangents of the plane (cs_bb.tbasis)
      {
         double a[3] = { 1.0, 0.0, 0.0 };
         if (!(std::fabs(nn[0]) < 0.9))
         {
            a[0] = 0.0;
            a[1] = 1.0;
         }
         const double an = a[0] * nn[0] + a[1] * nn[1] + a[2] * nn[2];
         double t1[3], l = 0.0;
         for (int k = 0; k < 3; k++)
         {
            t1[k] = a[k] - an * nn[k];
            l += t1[k] * t1[k];
         }
         l = std::sqrt(l);
         for (int k = 0; k < 3; k++)
            t1[k] /= l;
         const double t2[3] = { nn[1] * t1[2] - nn[2] * t1[1], nn[2] * t1[0] - nn[0] * t1[2], nn[0] * t1[1] - nn[1] * t1[0] };
         for (int k = 0; k < 3; k++)
         {
            Tb[k][0] = t1[k];
            Tb[k][1] = t2[k];
         }
      }
      // build 3: the hit's constants, once at its start (the planes are held): each contact's tangents, each row's Jt and Js, their products Ptt = Jt Jt^T / m and
      // Pss = Js Js^T / I (Wee = Ptt + sc_i sc_j Pss), the rows' pull on the depths Wen = Jt . (-n) / m (no spin part: a plane's push goes through the centre),
      // the depths' own Wnn = n . n / m, gravity's share gt = Jt . g and g3 = -n . g
      void Begin()
      {
         nr = 5 * nc;
         eSOk = false;
         for (int c = 0; c < nc; c++)
         {
            const double *nn = n[c];
            Basis(nn, T[c]);
            const double Nx[3][3] = { { 0.0, -nn[2], nn[1] }, { nn[2], 0.0, -nn[0] }, { -nn[1], nn[0], 0.0 } };
            for (int r = 0; r < 2; r++)
               for (int k = 0; k < 3; k++)
               {
                  double mm = 0.0;
                  for (int j = 0; j < 3; j++)
                     mm += T[c][j][r] * Nx[j][k];
                  Jt[5 * c + r][k] = T[c][k][r];
                  Js[5 * c + r][k] = mm;
                  Jt[5 * c + 2 + r][k] = 0.0;
                  Js[5 * c + 2 + r][k] = T[c][k][r];
               }
            for (int k = 0; k < 3; k++)
            {
               Jt[5 * c + 4][k] = 0.0;
               Js[5 * c + 4][k] = nn[k];
            }
            g3[c] = -(nn[0] * g[0] + nn[1] * g[1] + nn[2] * g[2]);
         }
         for (int i = 0; i < nr; i++)
         {
            sc[i] = 1.0;
            for (int j = 0; j < nr; j++)
            {
               Ptt[i][j] = (Jt[i][0] * Jt[j][0] + Jt[i][1] * Jt[j][1] + Jt[i][2] * Jt[j][2]) / m;
               Pss[i][j] = (Js[i][0] * Js[j][0] + Js[i][1] * Js[j][1] + Js[i][2] * Js[j][2]) / I;
            }
            for (int c = 0; c < nc; c++)
               Wen[i][c] = -(Jt[i][0] * n[c][0] + Jt[i][1] * n[c][1] + Jt[i][2] * n[c][2]) / m;
            gt[i] = Jt[i][0] * g[0] + Jt[i][1] * g[1] + Jt[i][2] * g[2];
         }
         for (int c = 0; c < nc; c++)
            for (int d = 0; d < nc; d++)
               Wnn[c][d] = (n[c][0] * n[d][0] + n[c][1] * n[d][1] + n[c][2] * n[d][2]) / m;
      }
      // an element's limit coefficient (per unit N), the law's (contactlaw.h): shear mu; twist 3 pi/16 mu aE (aE: this round's, terms_cur.py); rolling muRr(N, aE) R
      // between rolling_resistance and its cap (Eval roll_model 1, rolling_patch)
      double Coef(const El &e, const double N) const
      {
         const Law &l = L[e.c];
         if (e.kind == 0)
            return l.ShearLimC();
         if (e.kind == 2)
            return l.TwistLimC(e.ae);
         return l.RollLimC(N, e.ae, R);
      }
      bool Gauss(const int nn, const int mc)   // Ag x = rhs (nn rows, mc columns), partial pivoting; false: singular
      {
         for (int k = 0; k < nn; k++)
         {
            int p = k;
            for (int i = k + 1; i < nn; i++)
               if (std::fabs(Ag[i][k]) > std::fabs(Ag[p][k]))
                  p = i;
            if (!(std::fabs(Ag[p][k]) > 0.0))
               return false;
            if (p != k)
            {
               for (int j = 0; j < nn; j++)
                  std::swap(Ag[k][j], Ag[p][j]);
               for (int j = 0; j < mc; j++)
                  std::swap(rhs[k][j], rhs[p][j]);
            }
            for (int i = k + 1; i < nn; i++)
            {
               const double f = Ag[i][k] / Ag[k][k];
               if (f == 0.0)
                  continue;
               for (int j = k; j < nn; j++)
                  Ag[i][j] -= f * Ag[k][j];
               for (int j = 0; j < mc; j++)
                  rhs[i][j] -= f * rhs[k][j];
            }
         }
         for (int k = nn - 1; k >= 0; k--)
            for (int j = 0; j < mc; j++)
            {
               double v = rhs[k][j];
               for (int i = k + 1; i < nn; i++)
                  v -= Ag[k][i] * rhs[i][j];
               rhs[k][j] = v / Ag[k][k];
            }
         return true;
      }
      // (2): the elements at the held depths dst (from d0s), modes md: the grip rows solved for their force as a constant plus a column per contact's N (Fm); the depths'
      // linear part av + Bm N. False: the grip rows singular
      bool SolveR(const double *s, const double *dst, const double *d0s, double *av, double (*Bm)[kC])
      {
         for (int k = 0; k < 6; k++)
            q0[k] = s[3 + k];
         ne = 0;
         for (int c = 0; c < nc; c++)
         {
            const Law &l = L[c];
            const double d0 = d0s[c], ds = dst[c], dm = std::max(0.5 * (d0 + ds), 0.0);
            sc[5 * c] = sc[5 * c + 1] = R - dm / 2.0;
            const Law::Pt p1 = l.At(ds);   // the round's one square root of the depth (and its root): the chord, the patch and the springs
            const double fe = l.ChordP(l.PathOf(p0s[c], p1));
            double ae = 0.0, dadf = 0.0;
            l.PatchOfForce(fe, ae, dadf);
            const double vc = (ds - d0) / h, aS = l.AP(p1);
            const double *xs = s + 9 + 7 * c;
            const double (*Tc)[2] = T[c];
            for (int kd = 0; kd < 3; kd++)
            {
               El &e = el[ne++];
               e.c = c;
               e.kind = kd;
               e.ae = ae;
               e.de = kd == 2 ? 1 : 2;
               e.off = 5 * c + (kd == 0 ? 0 : kd == 1 ? 2 : 4);
               double p;
               if (kd == 0)   // the grip spring: the contact point's slip V + lev n x W
               {
                  e.k = l.KtOfA(aS);
                  e.cc = l.ShearCP(p1);   // (the point's q: no root, piece 1d)
                  p = 0.5;
                  for (int r = 0; r < 2; r++)
                     e.x0[r] = Tc[0][r] * xs[0] + Tc[1][r] * xs[1] + Tc[2][r] * xs[2];
               }
               else if (kd == 1)   // the tilt spring: the spin across the normal
               {
                  e.k = ae > 0.0 && rollOn[c] ? l.KrOfA(aS) : 0.0;
                  e.cc = e.k > 0.0 ? l.RollCP(p1, R) : 0.0;
                  p = 1.5;
                  for (int r = 0; r < 2; r++)
                     e.x0[r] = Tc[0][r] * xs[3] + Tc[1][r] * xs[4] + Tc[2][r] * xs[5];
               }
               else   // the twist spring: the spin along the normal
               {
                  e.k = ae > 0.0 && l.twist ? l.KtwOfA(aS) : 0.0;
                  e.cc = e.k > 0.0 ? l.TwistCP(p1, R) : 0.0;
                  p = 1.5;
                  e.x0[0] = xs[6];
                  e.x0[1] = 0.0;
               }
               e.sig = vc > 0.0 && dm > 0.0 ? -p * vc / dm : 0.0;
               const double iv = 1.0 / (1.0 - h * e.sig / 2.0);
               e.al = (1.0 + h * e.sig / 2.0) * iv;
               e.be = h * iv;
            }
         }
         for (int i = 0; i < nr; i++)
         {
            for (int j = 0; j < nr; j++)
               Wee[i][j] = Ptt[i][j] + sc[i] * sc[j] * Pss[i][j];
            rf[i] = Jt[i][0] * q0[0] + Jt[i][1] * q0[1] + Jt[i][2] * q0[2] + sc[i] * (Js[i][0] * q0[3] + Js[i][1] * q0[4] + Js[i][2] * q0[5]) + h / 2.0 * gt[i];
            for (int col = 0; col <= nc; col++)
               Fm[i][col] = 0.0;
         }
         int gi[kR], ng = 0, nsl = 0;
         double kap[kR], f0[kR];
         for (int i = 0; i < ne; i++)
         {
            El &e = el[i];
            const Mode &q = md[e.c][e.kind];
            if (e.k <= 0.0)
            {
               e.st = 0;
               continue;
            }
            if (q.grip || e.cc <= 0.0)
            {
               e.st = 1;
               const double kp = e.k * e.be / 2.0 + e.cc;
               for (int r = 0; r < e.de; r++)
               {
                  gi[ng] = e.off + r;
                  kap[ng] = kp;
                  f0[ng] = -e.k / 2.0 * (1.0 + e.al) * e.x0[r];
                  ng++;
               }
            }
            else
            {
               e.st = 2;
               nsl++;
               const double cf = e.kind == 2 ? Coef(e, 0.0) : q.cf;   // (the twist's limit from this round's aE, terms_cur.py; the others held from the last round)
               for (int r = 0; r < e.de; r++)
                  Fm[e.off + r][1 + e.c] = cf * q.u[r];
            }
         }
         if (ng > 0)
         {
            for (int i = 0; i < ng; i++)
            {
               const double kh = kap[i] * h / 2.0;
               for (int j = 0; j < ng; j++)
                  Ag[i][j] = (i == j ? 1.0 : 0.0) + kh * Wee[gi[i]][gi[j]];
               rhs[i][0] = f0[i] - kap[i] * rf[gi[i]];
               for (int c = 0; c < nc; c++)
                  rhs[i][1 + c] = 0.0;
               for (int col = 0; nsl > 0 && col < 1 + nc; col++)   // (the sliding rows' known forces; none: Fm is 0)
               {
                  double v = 0.0;
                  for (int j = 0; j < nr; j++)
                     v += Wee[gi[i]][j] * Fm[j][col];
                  rhs[i][col] -= kh * v;
               }
               for (int c = 0; c < nc; c++)
                  rhs[i][1 + c] += kh * Wen[gi[i]][c];
            }
            if (!Gauss(ng, 1 + nc))
               return false;
            for (int i = 0; i < ng; i++)
               for (int col = 0; col < 1 + nc; col++)
                  Fm[gi[i]][col] = rhs[i][col];
         }
         for (int c = 0; c < nc; c++)
         {
            double w0 = 0.0;
            const double g2 = -(n[c][0] * q0[0] + n[c][1] * q0[1] + n[c][2] * q0[2]);
            for (int j = 0; j < nr; j++)
               w0 += Wen[j][c] * Fm[j][0];
            av[c] = d0s[c] + h / 2.0 * (2.0 * g2 + h * g3[c]) + h * h / 2.0 * w0;
            for (int d = 0; d < nc; d++)
            {
               double w = 0.0;
               for (int j = 0; j < nr; j++)
                  w += Wen[j][c] * Fm[j][1 + d];
               Bm[c][d] = h * h / 2.0 * (w - Wnn[c][d]);
            }
         }
         return true;
      }
      // (3): every depth together, Newton on d - av - Bm N(d) = 0 from dst (each step within one depth scale); Nv at the answer. False: no answer in 40
      bool DepthSolve(const double *av, double (*Bm)[kC], const double *d0s, const double *dst, double *d)
      {
         for (int c = 0; c < nc; c++)
            d[c] = dst[c];
         for (int it = 0; it < 40; it++)
         {
            dIts++;
            double f[kC], dn[kC], mx = 0.0;
            for (int c = 0; c < nc; c++)
            {
               double fe;
               Normal(c, d[c], fe, Nv[c], dn[c]);
            }
            for (int c = 0; c < nc; c++)
            {
               f[c] = d[c] - av[c];
               for (int e = 0; e < nc; e++)
                  f[c] -= Bm[c][e] * Nv[e];
               mx = std::max(mx, std::fabs(f[c]));
            }
            if (mx < 1e-17)
               return true;
            if (nc == 1)   // (one depth: the scalar Newton step, Gauss's own arithmetic)
            {
               const double a = 1.0 - Bm[0][0] * dn[0];
               if (!(std::fabs(a) > 0.0))
                  return false;
               const double lim = std::max(std::fabs(d[0]), 1e-9);
               d[0] += std::min(std::max(-f[0] / a, -lim), lim);
               continue;
            }
            for (int c = 0; c < nc; c++)
            {
               for (int e = 0; e < nc; e++)
                  Ag[c][e] = (c == e ? 1.0 : 0.0) - Bm[c][e] * dn[e];
               rhs[c][0] = -f[c];
            }
            if (!Gauss(nc, 1))
               return false;
            for (int c = 0; c < nc; c++)
            {
               const double lim = std::max(std::fabs(d[c]), 1e-9);
               d[c] += std::min(std::max(rhs[c][0], -lim), lim);
            }
         }
         return false;
      }
      // the end state y from the solved N: the forces, the end velocities and spins, the centre by the midpoint rule, each element's end stretch (grip: the patch rule's
      // trapezoid; limit: the stretch that carries the limit force with its damper; off: none)
      void Finish(const double *s, double *y)
      {
         double E[kR], q1[6], fs[6] = { m * g[0], m * g[1], m * g[2], 0.0, 0.0, 0.0 };
         for (int j = 0; j < nr; j++)
         {
            E[j] = Fm[j][0];
            for (int c = 0; c < nc; c++)
               E[j] += Fm[j][1 + c] * Nv[c];
            const double es = sc[j] * E[j];
            for (int k = 0; k < 3; k++)
            {
               fs[k] += Jt[j][k] * E[j];
               fs[3 + k] += Js[j][k] * es;
            }
         }
         for (int c = 0; c < nc; c++)
            for (int k = 0; k < 3; k++)
               fs[k] += n[c][k] * Nv[c];
         const double im = 1.0 / m, iI = 1.0 / I;
         for (int k = 0; k < 6; k++)
         {
            acc[k] = fs[k] * (k < 3 ? im : iI);
            q1[k] = q0[k] + h * acc[k];
         }
         const double vs[6] = { q0[0] + q1[0], q0[1] + q1[1], q0[2] + q1[2], q0[3] + q1[3], q0[4] + q1[4], q0[5] + q1[5] };
         for (int k = 0; k < 3; k++)
         {
            y[k] = s[k] + h / 2.0 * (s[3 + k] + q1[k]);
            y[3 + k] = q1[k];
            y[6 + k] = q1[3 + k];
         }
         for (int i = 0; i < ne; i++)
         {
            El &e = el[i];
            for (int r = 0; r < e.de; r++)
            {
               const int j = e.off + r;
               e.rate[r] = (Jt[j][0] * vs[0] + Jt[j][1] * vs[1] + Jt[j][2] * vs[2] + sc[j] * (Js[j][0] * vs[3] + Js[j][1] * vs[4] + Js[j][2] * vs[5])) / 2.0;
               e.E[r] = E[j];
               if (e.st == 1)
                  e.x1[r] = e.al * e.x0[r] + e.be * e.rate[r];
               else if (e.st == 2)
               {
                  const double gm = h * (e.sig - e.k / e.cc) / 2.0;
                  e.x1[r] = (e.x0[r] * (1.0 + gm) - h * e.E[r] / e.cc) / (1.0 - gm);
               }
               else
                  e.x1[r] = 0.0;
            }
            double *xo = y + 9 + 7 * e.c;
            const double (*Tc)[2] = T[e.c];
            if (e.kind == 0)
               for (int k = 0; k < 3; k++)
                  xo[k] = Tc[k][0] * e.x1[0] + Tc[k][1] * e.x1[1];
            else if (e.kind == 1)
               for (int k = 0; k < 3; k++)
                  xo[3 + k] = Tc[k][0] * e.x1[0] + Tc[k][1] * e.x1[1];
            else
               xo[6] = e.x1[0];
         }
      }
      // (4): each element's mode at the answer: its trial force (spring at the mean stretch, damper) past its limit coefficient x N slides along the trial
      void ModesOf()
      {
         for (int i = 0; i < ne; i++)
         {
            const El &e = el[i];
            Mode &q = nm[e.c][e.kind];
            q = Mode();
            if (e.st == 0)
               continue;
            double tr[2] = { 0.0, 0.0 }, nf = 0.0, rr = 0.0;
            for (int r = 0; r < e.de; r++)
            {
               tr[r] = -e.k / 2.0 * (e.x0[r] + e.x1[r]) - e.cc * e.rate[r];
               nf += tr[r] * tr[r];
               rr += e.rate[r] * e.rate[r];
            }
            nf = std::sqrt(nf);
            const double cf = Coef(e, Nv[e.c]);
            if (nf > cf * Nv[e.c] && e.cc > 0.0)
            {
               q.grip = false;
               q.u[0] = tr[0] / nf;
               q.u[1] = e.de > 1 ? tr[1] / nf : 0.0;
               q.cf = cf;
               q.N = Nv[e.c];
               q.r = std::sqrt(rr);
            }
         }
      }
      // the modes held (md) against those judged (nm): the same grip / limit flags, and the work the limit direction's turn (and the held coefficient's change; not the
      // twist's, taken from the round) can still do over the step under 1 uJ (dirtol.py, M85)
      bool Same() const
      {
         double w = 0.0;
         for (int c = 0; c < nc; c++)
            for (int k = 0; k < 3; k++)
            {
               const Mode &x = nm[c][k], &y = md[c][k];
               if (x.grip != y.grip)
                  return false;
               if (x.grip)
                  continue;
               const double du = std::sqrt((x.u[0] - y.u[0]) * (x.u[0] - y.u[0]) + (x.u[1] - y.u[1]) * (x.u[1] - y.u[1]));
               w += x.cf * x.N * x.r * 2.0 * std::asin(std::min(du / 2.0, 1.0)) * h + (k == 2 ? 0.0 : std::fabs(x.cf - y.cf) * x.N * x.r * h);
            }
         return w < 1e-6;
      }
      // one local step of length h from s to y (d0s: its start depths; dprev: the depths a step before, at hPrev; hasPrev false: the first step). Rounds, or -1: no answer.
      // The energy is read (the 1 uJ rise rule) only for a round that passed every other test (build 3: a round redone anyway needs no energy)
      int Step(const double *s, double *y, const double *dprev, const double hPrev, const bool hasPrev, double *d0s)
      {
         double dst[kC], d[kC], av[kC], Bm[kC][kC];
         for (int c = 0; c < nc; c++)
         {
            d0s[c] = Depth(c, s);
            p0s[c] = L[c].At(d0s[c]);
            dst[c] = hasPrev ? d0s[c] + h / hPrev * (d0s[c] - dprev[c]) : d0s[c] - h * (n[c][0] * s[3] + n[c][1] * s[4] + n[c][2] * s[5]);
         }
         uint64_t q0t = __rdtsc();
         const double Ea = eSOk ? eS : Energy(s);   // (the last accepted step's end energy: the same state)
         uint64_t q1t = __rdtsc();
         tk[3] += q1t - q0t;
         for (int rnd = 0; rnd < 40; rnd++)
         {
            q0t = __rdtsc();
            const bool okR = SolveR(s, dst, d0s, av, Bm);
            q1t = __rdtsc();
            tk[0] += q1t - q0t;
            if (!okR || !DepthSolve(av, Bm, d0s, dst, d))
               return -1;
            q0t = __rdtsc();
            tk[1] += q0t - q1t;
            Finish(s, y);
            ModesOf();
            bool ok = Same();
            for (int c = 0; c < nc; c++)
            {
               ok = ok && std::fabs(d[c] - dst[c]) <= dTol * std::max(std::fabs(d[c]), 1e-9);
               ok = ok && std::fabs(Depth(c, y) - d[c]) <= std::max(1e-9 * std::fabs(d[c]), 1e-15);
            }
            q1t = __rdtsc();
            tk[2] += q1t - q0t;
            double eY = 0.0;
            if (ok)
            {
               eY = Energy(y);
               rise = eY - Ea;
               tk[3] += __rdtsc() - q1t;
               if (rise > eLim)
               {
                  ok = false;
                  redo++;
               }
            }
            if (ok)
            {
               eS = eY;
               eSOk = true;
               return rnd + 1;
            }
            for (int c = 0; c < nc; c++)
            {
               for (int k = 0; k < 3; k++)
                  md[c][k] = nm[c][k];
               dst[c] = d[c];
            }
         }
         return -1;
      }
      // the accepted step's losses by kind (J), between its states s and y: each contact's normal (N - fe) dd at the true depths, each element's -(E . rate) h less its
      // spring's change as Energy counts it: together Energy(s) - Energy(y) (the discrete gradient's balance, to rounding)
      void Losses(const double *s, const double *y, double &lN, double &lSlip, double &lDamp, double &lRoll, double &lTw) const
      {
         for (int c = 0; c < nc; c++)
         {
            const double d0 = Depth(c, s), d1 = Depth(c, y);
            const double fe = d0 > 0.0 || d1 > 0.0 ? L[c].Chord(d0, d1) : 0.0;
            lN += (Nv[c] - fe) * (d1 - d0);
         }
         for (int i = 0; i < ne; i++)
         {
            const El &e = el[i];
            double w = 0.0;
            for (int r = 0; r < e.de; r++)
               w += e.E[r] * e.rate[r] * h;
            const double d0 = Depth(e.c, s), d1 = Depth(e.c, y);
            const double *x0 = s + 9 + 7 * e.c, *x1 = y + 9 + 7 * e.c;
            const Law &l = L[e.c];
            double s0, s1;
            if (e.kind == 0)
            {
               s0 = d0 > 0.0 ? 0.5 * l.Kt(d0) * (x0[0] * x0[0] + x0[1] * x0[1] + x0[2] * x0[2]) : 0.0;
               s1 = d1 > 0.0 ? 0.5 * l.Kt(d1) * (x1[0] * x1[0] + x1[1] * x1[1] + x1[2] * x1[2]) : 0.0;
               (e.st == 2 ? lSlip : lDamp) += -w - (s1 - s0);
            }
            else if (e.kind == 1)
            {
               s0 = d0 > 0.0 ? 0.5 * l.Kr(d0) * (x0[3] * x0[3] + x0[4] * x0[4] + x0[5] * x0[5]) : 0.0;
               s1 = d1 > 0.0 ? 0.5 * l.Kr(d1) * (x1[3] * x1[3] + x1[4] * x1[4] + x1[5] * x1[5]) : 0.0;
               lRoll += -w - (s1 - s0);
            }
            else
            {
               s0 = d0 > 0.0 ? 0.5 * l.Ktw(d0) * x0[6] * x0[6] : 0.0;
               s1 = d1 > 0.0 ? 0.5 * l.Ktw(d1) * x1[6] * x1[6] : 0.0;
               lTw += -w - (s1 - s0);
            }
         }
      }
      // local_hit build 4, test tooling (VPX_TEST_IMPULSES; read only): contact c's force and torque about the ball's centre over the accepted step (its rows' E and its push
      // N as Finish sums them), f[0..2] force, f[3..5] torque
      void ContactImp(const int c, double *f) const
      {
         for (int k = 0; k < 3; k++)
         {
            f[k] = n[c][k] * Nv[c];
            f[3 + k] = 0.0;
         }
         for (int i = 0; i < ne; i++)
         {
            const El &e = el[i];
            if (e.c != c)
               continue;
            for (int r = 0; r < e.de; r++)
            {
               const int j = e.off + r;
               for (int k = 0; k < 3; k++)
               {
                  f[k] += Jt[j][k] * e.E[r];
                  f[3 + k] += Js[j][k] * sc[j] * e.E[r];
               }
            }
         }
      }
   };

   // local_hit build 4 (HitDesign 5): a hit carried across a cycle end. The Group is rebuilt each cycle, so the hit's local problem is kept per ball outside it (Group::LhStore),
   // keyed by the ball's owner handle (Ball::key) with the cycle it was saved in (Group::LhCycle). The problem: the ball's mass, inertia, radius and gravity, each contact's
   // surface (Shape::Key), held plane, depth origin, law values and grip / slide modes, the last step's end energy and acceleration. The loop: the state, the depths a step
   // before, the step and the one before, the hold, the hit's time so far, which contacts were struck and were pressed. The grid is kept: a step that would pass the cycle's end
   // is taken in the next cycle (lag: from the last grid point to the cycle's end, the time the ball starts that cycle behind). c, v, w: the ball as written then (the carry
   // holds only if the next cycle starts the ball from it). us, steps: the hit's totals so far (counters)
   struct LhCarry
   {
      const void *ball = nullptr;
      long cycle = 0;
      int nc = 0, kind = 0;
      double m = 0.0, I = 0.0, R = 0.0, g[3] = {}, X0[3] = {};
      Law L[LhSolve::kC];
      double n[LhSolve::kC][3] = {}, dA[LhSolve::kC] = {};
      bool rollOn[LhSolve::kC] = {};
      LhSolve::Mode md[LhSolve::kC][3];
      double eS = 0.0, acc[6] = {};
      bool eSOk = false;
      const void *key[LhSolve::kC] = {};
      double s[LhSolve::kS] = {}, dprev[LhSolve::kC] = {};
      double h = 0.0, hPrev = 0.0, tHold = 0.0, tl = 0.0, lag = 0.0, us = 0.0;
      long steps = 0;
      bool hasPrev = false, hitC[LhSolve::kC] = {}, prevOn[LhSolve::kC] = {};
      V3 c, v, w;
      // the local problem back into S (Begin rebuilds the hit's constants from the same values: the same numbers)
      void Into(LhSolve &S) const
      {
         S.nc = nc;
         S.m = m;
         S.I = I;
         S.R = R;
         for (int k = 0; k < 3; k++)
         {
            S.g[k] = g[k];
            S.X0[k] = X0[k];
         }
         for (int c2 = 0; c2 < nc; c2++)
         {
            S.L[c2] = L[c2];
            for (int k = 0; k < 3; k++)
            {
               S.n[c2][k] = n[c2][k];
               S.md[c2][k] = md[c2][k];
            }
            S.dA[c2] = dA[c2];
            S.rollOn[c2] = rollOn[c2];
         }
         S.Begin();
         S.eS = eS;
         S.eSOk = eSOk;
         for (int k = 0; k < 6; k++)
            S.acc[k] = acc[k];
      }
      void From(const LhSolve &S)
      {
         nc = S.nc;
         m = S.m;
         I = S.I;
         R = S.R;
         for (int k = 0; k < 3; k++)
         {
            g[k] = S.g[k];
            X0[k] = S.X0[k];
         }
         for (int c2 = 0; c2 < nc; c2++)
         {
            L[c2] = S.L[c2];
            for (int k = 0; k < 3; k++)
            {
               n[c2][k] = S.n[c2][k];
               md[c2][k] = S.md[c2][k];
            }
            dA[c2] = S.dA[c2];
            rollOn[c2] = S.rollOn[c2];
         }
         eS = S.eS;
         eSOk = S.eSOk;
         for (int k = 0; k < 6; k++)
            acc[k] = S.acc[k];
      }
   };

   // local_hit build 5 (HitDesign 2-4, scope a; paper runs/2026-12-04-localhit bbt3.py, C++ cpp/lh3.cpp): a ball-ball hit's local problem: two balls of the same mass and
   // radius, the pair contact and each ball's static flat faces (held planes, as LhSolve). State: centres X (6), velocities V (6), spins W (6), then per contact its grip
   // stretch, tilt and twist (7, world vectors as Item::xi, ra; the pair's of ball a against ball b). The pair's depth Ra + Rb - |Xa - Xb| and normal n = (Xa - Xb) / |Xa - Xb|
   // are taken each round at the move's middle (the round's end guess X1), its depth gradient on the two centres (-n, +n) corrected by Gonzalez on the balls' moves in the
   // mass metric so it carries the depth change exactly (lh3.cpp cgeo). The step per contact as LhSolve (predict each depth, one linear solve of the grip rows, every depth
   // together, the modes, 1 uJ), its rows on the 12 velocities (lh3.cpp solveR): the pair's grip on a (T, lev T^T [n]x), on b (-T, lev T^T [n]x), lev = R - dm / 2; its tilt
   // (T^T, -T^T) and twist (n^T, -n^T) on the spins; a plane's on its ball alone. The law's terms are the engine Law's, as LhSolve (Normal, Coef, the springs from A(d))
   struct LhPair
   {
      static constexpr int kC = 6, kE = 3 * kC, kR = 5 * kC, kD = 12, kS = 18 + 7 * kC;   // contacts (the pair and a few faces per ball), elements, rows, unknowns, state
      static constexpr double dTol = 1e-3, eLim = 1e-6;
      using Mode = LhSolve::Mode;
      using El = LhSolve::El;
      int nc = 0;
      double m = 0.0, I = 0.0, R = 0.0, h = 0.0, g[3] = {};
      Law L[kC];
      int type[kC] = {}, ca[kC] = {};   // 0: a held plane of ball ca; 1: the pair (local ball 0 its a, 1 its b)
      double n[kC][3] = {}, dA[kC] = {}, X0[kC][3] = {};   // a plane's normal, its depth at the start and its ball's centre then
      bool rollOn[kC] = {};
      Mode md[kC][3], nm[kC][3];
      El el[kE];
      int ne = 0, nr = 0;
      double nu[kC][3] = {}, Gn[kC][kD] = {}, Je[kR][kD] = {}, Tb[kC][3][2] = {};   // the round's normal, depth gradient, rows and tangents
      double minv[kD] = {}, q0[kD] = {}, fx[kD] = {}, Fm[kR][1 + kC] = {}, Wee[kR][kR] = {}, Wen[kR][kC] = {}, Wnn[kC][kC] = {}, rf[kR] = {}, Er[kR] = {};
      double Ag[kR][kR] = {}, rhs[kR][1 + kC] = {};
      double acc[kD] = {}, Nv[kC] = {}, rise = 0.0, eS = 0.0;
      Law::Pt p0s[kC];   // (LhSolve::p0s)
      long redo = 0, dIts = 0;
      bool eSOk = false;
      uint64_t tk[4] = {};
      double Depth(const int c, const double *X) const
      {
         const double *a = X + 3 * ca[c];
         if (type[c] == 0)
            return dA[c] - (n[c][0] * (a[0] - X0[c][0]) + n[c][1] * (a[1] - X0[c][1]) + n[c][2] * (a[2] - X0[c][2]));
         const double dx = X[0] - X[3], dy = X[1] - X[4], dz = X[2] - X[5];
         return 2.0 * R - std::sqrt(dx * dx + dy * dy + dz * dz);
      }
      // the depth's rate at s: a plane's -n . Va; the pair's -n . (Va - Vb)
      double Rate(const int c, const double *s) const
      {
         if (type[c] == 0)
         {
            const double *v = s + 6 + 3 * ca[c];
            return -(n[c][0] * v[0] + n[c][1] * v[1] + n[c][2] * v[2]);
         }
         const double dx[3] = { s[0] - s[3], s[1] - s[4], s[2] - s[5] }, l = std::sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
         return l > 0.0 ? -(dx[0] * (s[6] - s[9]) + dx[1] * (s[7] - s[10]) + dx[2] * (s[8] - s[11])) / l : 0.0;
      }
      double Energy(const double *s) const
      {
         double e = 0.0;
         for (int i = 0; i < 2; i++)
         {
            const double *x = s + 3 * i, *v = s + 6 + 3 * i, *w = s + 12 + 3 * i;
            e += 0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) + 0.5 * I * (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]) - m * (g[0] * x[0] + g[1] * x[1] + g[2] * x[2]);
         }
         for (int c = 0; c < nc; c++)
         {
            const double d = Depth(c, s);
            if (d <= 0.0)
               continue;
            const double *x = s + 18 + 7 * c;
            e += L[c].StoredP(L[c].At(d), x[0] * x[0] + x[1] * x[1] + x[2] * x[2], x[3] * x[3] + x[4] * x[4] + x[5] * x[5], x[6] * x[6]);   // (the law's StoredP from the point: no root but its own, piece 1d)
         }
         return e;
      }
      void Normal(const int c, const double d1, double &fe, double &N, double &dN) const   // (LhSolve::Normal)
      {
         const Law &l = L[c];
         l.NormalP(l.PathOf(p0s[c], l.At(d1)), h, fe, N, dN);
      }
      bool Opening(const int c, const double *s) const   // (LhSolve::Opening: open, or its push at 0 or less while it opens)
      {
         const double d = Depth(c, s);
         if (d <= 0.0)
            return true;
         const double vc = Rate(c, s);
         const Law::Pt p = L[c].At(d);   // (F and the damping rate from the one point: piece 1d)
         return vc < 0.0 && L[c].FP(p) + L[c].RateCP(p) * vc <= 0.0;
      }
      double Coef(const El &e, const double N) const   // (LhSolve::Coef)
      {
         const Law &l = L[e.c];
         if (e.kind == 0)
            return l.ShearLimC();
         if (e.kind == 2)
            return l.TwistLimC(e.ae);
         return l.RollLimC(N, e.ae, R);
      }
      bool Gauss(const int nn, const int mc)   // (LhSolve::Gauss)
      {
         for (int k = 0; k < nn; k++)
         {
            int p = k;
            for (int i = k + 1; i < nn; i++)
               if (std::fabs(Ag[i][k]) > std::fabs(Ag[p][k]))
                  p = i;
            if (!(std::fabs(Ag[p][k]) > 0.0))
               return false;
            if (p != k)
            {
               for (int j = 0; j < nn; j++)
                  std::swap(Ag[k][j], Ag[p][j]);
               for (int j = 0; j < mc; j++)
                  std::swap(rhs[k][j], rhs[p][j]);
            }
            for (int i = k + 1; i < nn; i++)
            {
               const double f = Ag[i][k] / Ag[k][k];
               if (f == 0.0)
                  continue;
               for (int j = k; j < nn; j++)
                  Ag[i][j] -= f * Ag[k][j];
               for (int j = 0; j < mc; j++)
                  rhs[i][j] -= f * rhs[k][j];
            }
         }
         for (int k = nn - 1; k >= 0; k--)
            for (int j = 0; j < mc; j++)
            {
               double v = rhs[k][j];
               for (int i = k + 1; i < nn; i++)
                  v -= Ag[k][i] * rhs[i][j];
               rhs[k][j] = v / Ag[k][k];
            }
         return true;
      }
      void Begin()
      {
         nr = 5 * nc;
         eSOk = false;
         for (int i = 0; i < 2; i++)
            for (int k = 0; k < 3; k++)
            {
               minv[6 * i + k] = 1.0 / m;
               minv[6 * i + 3 + k] = 1.0 / I;
               fx[6 * i + k] = m * g[k];
               fx[6 * i + 3 + k] = 0.0;
            }
      }
      // the round's geometry of contact c over the move s -> X1 (lh3.cpp cgeo): its normal at the middle, its depth gradient on the 12 (centre columns only); the pair's
      // corrected so that it carries d(X1) - d(X0) exactly over the balls' moves (Gonzalez, mass metric)
      void Geo(const int c, const double *s, const double *X1)
      {
         for (int k = 0; k < kD; k++)
            Gn[c][k] = 0.0;
         if (type[c] == 0)
         {
            for (int k = 0; k < 3; k++)
            {
               nu[c][k] = n[c][k];
               Gn[c][6 * ca[c] + k] = -n[c][k];
            }
            return;
         }
         double dm[3], Da[3], Db[3];
         for (int k = 0; k < 3; k++)
         {
            dm[k] = 0.5 * (s[k] + X1[k]) - 0.5 * (s[3 + k] + X1[3 + k]);
            Da[k] = X1[k] - s[k];
            Db[k] = X1[3 + k] - s[3 + k];
         }
         const double l = std::sqrt(dm[0] * dm[0] + dm[1] * dm[1] + dm[2] * dm[2]);
         double den = 0.0, gmD = 0.0;
         for (int k = 0; k < 3; k++)
         {
            nu[c][k] = dm[k] / l;
            Gn[c][k] = -nu[c][k];
            Gn[c][6 + k] = nu[c][k];
            den += Da[k] * Da[k] + Db[k] * Db[k];
            gmD += -nu[c][k] * Da[k] + nu[c][k] * Db[k];
         }
         den /= m;
         if (den < 1e-300)
            return;
         const double kk = (Depth(c, X1) - Depth(c, s) - gmD) / den;
         for (int k = 0; k < 3; k++)
         {
            Gn[c][k] += kk * Da[k] / m;
            Gn[c][6 + k] += kk * Db[k] / m;
         }
      }
      // (2) as LhSolve::SolveR, the rows built from the round's geometry (lh3.cpp solveR)
      bool SolveR(const double *s, const double *dst, const double *d0s, double *av, double (*Bm)[kC])
      {
         for (int i = 0; i < 2; i++)
            for (int k = 0; k < 3; k++)
            {
               q0[6 * i + k] = s[6 + 3 * i + k];
               q0[6 * i + 3 + k] = s[12 + 3 * i + k];
            }
         ne = 0;
         for (int j = 0; j < nr; j++)
            for (int k = 0; k < kD; k++)
               Je[j][k] = 0.0;
         for (int c = 0; c < nc; c++)
         {
            const Law &l = L[c];
            const double *nn = nu[c];
            LhSolve::Basis(nn, Tb[c]);
            const double d0 = d0s[c], ds = dst[c], dm = std::max(0.5 * (d0 + ds), 0.0), lev = R - dm / 2.0;
            const double Nx[3][3] = { { 0.0, -nn[2], nn[1] }, { nn[2], 0.0, -nn[0] }, { -nn[1], nn[0], 0.0 } };
            const int a = 6 * ca[c], b = type[c] == 1 ? 6 : -1, o = 5 * c;
            for (int r = 0; r < 2; r++)
               for (int k = 0; k < 3; k++)
               {
                  double mm = 0.0;
                  for (int j = 0; j < 3; j++)
                     mm += Tb[c][j][r] * Nx[j][k];
                  Je[o + r][a + k] = Tb[c][k][r];
                  Je[o + r][a + 3 + k] = lev * mm;
                  Je[o + 2 + r][a + 3 + k] = Tb[c][k][r];
                  if (b >= 0)
                  {
                     Je[o + r][b + k] = -Tb[c][k][r];
                     Je[o + r][b + 3 + k] = lev * mm;
                     Je[o + 2 + r][b + 3 + k] = -Tb[c][k][r];
                  }
               }
            for (int k = 0; k < 3; k++)
            {
               Je[o + 4][a + 3 + k] = nn[k];
               if (b >= 0)
                  Je[o + 4][b + 3 + k] = -nn[k];
            }
            const Law::Pt p1 = l.At(ds);   // the round's one square root of the depth (and its root): the chord, the patch and the springs
            const double fe = l.ChordP(l.PathOf(p0s[c], p1));
            double ae = 0.0, dadf = 0.0;
            l.PatchOfForce(fe, ae, dadf);
            const double vc = (ds - d0) / h, aS = l.AP(p1);
            const double *xs = s + 18 + 7 * c;
            const double (*Tc)[2] = Tb[c];
            for (int kd = 0; kd < 3; kd++)
            {
               El &e = el[ne++];
               e.c = c;
               e.kind = kd;
               e.ae = ae;
               e.de = kd == 2 ? 1 : 2;
               e.off = o + (kd == 0 ? 0 : kd == 1 ? 2 : 4);
               double p;
               if (kd == 0)
               {
                  e.k = l.KtOfA(aS);
                  e.cc = l.ShearCP(p1);   // (the point's q: no root, piece 1d)
                  p = 0.5;
                  for (int r = 0; r < 2; r++)
                     e.x0[r] = Tc[0][r] * xs[0] + Tc[1][r] * xs[1] + Tc[2][r] * xs[2];
               }
               else if (kd == 1)
               {
                  e.k = ae > 0.0 && rollOn[c] ? l.KrOfA(aS) : 0.0;
                  e.cc = e.k > 0.0 ? l.RollCP(p1, R) : 0.0;
                  p = 1.5;
                  for (int r = 0; r < 2; r++)
                     e.x0[r] = Tc[0][r] * xs[3] + Tc[1][r] * xs[4] + Tc[2][r] * xs[5];
               }
               else
               {
                  e.k = ae > 0.0 && l.twist ? l.KtwOfA(aS) : 0.0;
                  e.cc = e.k > 0.0 ? l.TwistCP(p1, R) : 0.0;
                  p = 1.5;
                  e.x0[0] = xs[6];
                  e.x0[1] = 0.0;
               }
               e.sig = vc > 0.0 && dm > 0.0 ? -p * vc / dm : 0.0;
               const double iv = 1.0 / (1.0 - h * e.sig / 2.0);
               e.al = (1.0 + h * e.sig / 2.0) * iv;
               e.be = h * iv;
            }
         }
         for (int i = 0; i < nr; i++)
         {
            double mj[kD], a = 0.0, b = 0.0;
            for (int k = 0; k < kD; k++)
            {
               mj[k] = Je[i][k] * minv[k];
               a += Je[i][k] * q0[k];
               b += mj[k] * fx[k];
            }
            for (int j = i; j < nr; j++)
            {
               double v = 0.0;
               for (int k = 0; k < kD; k++)
                  v += mj[k] * Je[j][k];
               Wee[i][j] = Wee[j][i] = v;
            }
            for (int c = 0; c < nc; c++)
            {
               double v = 0.0;
               for (int k = 0; k < kD; k++)
                  v += mj[k] * Gn[c][k];
               Wen[i][c] = v;
            }
            rf[i] = a + h / 2.0 * b;
            for (int col = 0; col <= nc; col++)
               Fm[i][col] = 0.0;
         }
         for (int c = 0; c < nc; c++)
            for (int d = 0; d < nc; d++)
            {
               double v = 0.0;
               for (int k = 0; k < kD; k++)
                  v += Gn[c][k] * minv[k] * Gn[d][k];
               Wnn[c][d] = v;
            }
         int gi[kR], ng = 0, nsl = 0;
         double kap[kR], f0[kR];
         for (int i = 0; i < ne; i++)
         {
            El &e = el[i];
            const Mode &q = md[e.c][e.kind];
            if (e.k <= 0.0)
            {
               e.st = 0;
               continue;
            }
            if (q.grip || e.cc <= 0.0)
            {
               e.st = 1;
               const double kp = e.k * e.be / 2.0 + e.cc;
               for (int r = 0; r < e.de; r++)
               {
                  gi[ng] = e.off + r;
                  kap[ng] = kp;
                  f0[ng] = -e.k / 2.0 * (1.0 + e.al) * e.x0[r];
                  ng++;
               }
            }
            else
            {
               e.st = 2;
               nsl++;
               const double cf = e.kind == 2 ? Coef(e, 0.0) : q.cf;
               for (int r = 0; r < e.de; r++)
                  Fm[e.off + r][1 + e.c] = cf * q.u[r];
            }
         }
         if (ng > 0)
         {
            for (int i = 0; i < ng; i++)
            {
               const double kh = kap[i] * h / 2.0;
               for (int j = 0; j < ng; j++)
                  Ag[i][j] = (i == j ? 1.0 : 0.0) + kh * Wee[gi[i]][gi[j]];
               rhs[i][0] = f0[i] - kap[i] * rf[gi[i]];
               for (int c = 0; c < nc; c++)
                  rhs[i][1 + c] = 0.0;
               for (int col = 0; nsl > 0 && col < 1 + nc; col++)
               {
                  double v = 0.0;
                  for (int j = 0; j < nr; j++)
                     v += Wee[gi[i]][j] * Fm[j][col];
                  rhs[i][col] -= kh * v;
               }
               for (int c = 0; c < nc; c++)
                  rhs[i][1 + c] += kh * Wen[gi[i]][c];
            }
            if (!Gauss(ng, 1 + nc))
               return false;
            for (int i = 0; i < ng; i++)
               for (int col = 0; col < 1 + nc; col++)
                  Fm[gi[i]][col] = rhs[i][col];
         }
         for (int c = 0; c < nc; c++)
         {
            double g2 = 0.0, g3 = 0.0, w0 = 0.0;
            for (int k = 0; k < kD; k++)
            {
               g2 += Gn[c][k] * q0[k];
               g3 += Gn[c][k] * minv[k] * fx[k];
            }
            for (int j = 0; j < nr; j++)
               w0 += Wen[j][c] * Fm[j][0];
            av[c] = d0s[c] + h / 2.0 * (2.0 * g2 + h * g3) + h * h / 2.0 * w0;
            for (int d = 0; d < nc; d++)
            {
               double w = 0.0;
               for (int j = 0; j < nr; j++)
                  w += Wen[j][c] * Fm[j][1 + d];
               Bm[c][d] = h * h / 2.0 * (w - Wnn[c][d]);
            }
         }
         return true;
      }
      bool DepthSolve(const double *av, double (*Bm)[kC], const double *d0s, const double *dst, double *d)   // (LhSolve::DepthSolve)
      {
         for (int c = 0; c < nc; c++)
            d[c] = dst[c];
         for (int it = 0; it < 40; it++)
         {
            dIts++;
            double f[kC], dn[kC], mx = 0.0;
            for (int c = 0; c < nc; c++)
            {
               double fe;
               Normal(c, d[c], fe, Nv[c], dn[c]);
            }
            for (int c = 0; c < nc; c++)
            {
               f[c] = d[c] - av[c];
               for (int e = 0; e < nc; e++)
                  f[c] -= Bm[c][e] * Nv[e];
               mx = std::max(mx, std::fabs(f[c]));
            }
            if (mx < 1e-17)
               return true;
            for (int c = 0; c < nc; c++)
            {
               for (int e = 0; e < nc; e++)
                  Ag[c][e] = (c == e ? 1.0 : 0.0) - Bm[c][e] * dn[e];
               rhs[c][0] = -f[c];
            }
            if (!Gauss(nc, 1))
               return false;
            for (int c = 0; c < nc; c++)
            {
               const double lim = std::max(std::fabs(d[c]), 1e-9);
               d[c] += std::min(std::max(rhs[c][0], -lim), lim);
            }
         }
         return false;
      }
      // the end state from the solved N (lh3.cpp finish): the forces on the 12, the velocities and spins, the centres by the midpoint rule, each element's end stretch
      void Finish(const double *s, double *y)
      {
         for (int j = 0; j < nr; j++)
         {
            Er[j] = Fm[j][0];
            for (int c = 0; c < nc; c++)
               Er[j] += Fm[j][1 + c] * Nv[c];
         }
         double q1[kD];
         for (int k = 0; k < kD; k++)
         {
            double f = fx[k];
            for (int j = 0; j < nr; j++)
               f += Je[j][k] * Er[j];
            for (int c = 0; c < nc; c++)
               f -= Gn[c][k] * Nv[c];
            acc[k] = f * minv[k];
            q1[k] = q0[k] + h * acc[k];
         }
         for (int i = 0; i < 2; i++)
            for (int k = 0; k < 3; k++)
            {
               y[3 * i + k] = s[3 * i + k] + h / 2.0 * (s[6 + 3 * i + k] + q1[6 * i + k]);
               y[6 + 3 * i + k] = q1[6 * i + k];
               y[12 + 3 * i + k] = q1[6 * i + 3 + k];
            }
         for (int i = 0; i < ne; i++)
         {
            El &e = el[i];
            for (int r = 0; r < e.de; r++)
            {
               const int j = e.off + r;
               double v = 0.0;
               for (int k = 0; k < kD; k++)
                  v += Je[j][k] * (q0[k] + q1[k]);
               e.rate[r] = v / 2.0;
               e.E[r] = Er[j];
               if (e.st == 1)
                  e.x1[r] = e.al * e.x0[r] + e.be * e.rate[r];
               else if (e.st == 2)
               {
                  const double gm = h * (e.sig - e.k / e.cc) / 2.0;
                  e.x1[r] = (e.x0[r] * (1.0 + gm) - h * e.E[r] / e.cc) / (1.0 - gm);
               }
               else
                  e.x1[r] = 0.0;
            }
            double *xo = y + 18 + 7 * e.c;
            const double (*Tc)[2] = Tb[e.c];
            if (e.kind == 0)
               for (int k = 0; k < 3; k++)
                  xo[k] = Tc[k][0] * e.x1[0] + Tc[k][1] * e.x1[1];
            else if (e.kind == 1)
               for (int k = 0; k < 3; k++)
                  xo[3 + k] = Tc[k][0] * e.x1[0] + Tc[k][1] * e.x1[1];
            else
               xo[6] = e.x1[0];
         }
      }
      void ModesOf()   // (LhSolve::ModesOf)
      {
         for (int i = 0; i < ne; i++)
         {
            const El &e = el[i];
            Mode &q = nm[e.c][e.kind];
            q = Mode();
            if (e.st == 0)
               continue;
            double tr[2] = { 0.0, 0.0 }, nf = 0.0, rr = 0.0;
            for (int r = 0; r < e.de; r++)
            {
               tr[r] = -e.k / 2.0 * (e.x0[r] + e.x1[r]) - e.cc * e.rate[r];
               nf += tr[r] * tr[r];
               rr += e.rate[r] * e.rate[r];
            }
            nf = std::sqrt(nf);
            const double cf = Coef(e, Nv[e.c]);
            if (nf > cf * Nv[e.c] && e.cc > 0.0)
            {
               q.grip = false;
               q.u[0] = tr[0] / nf;
               q.u[1] = e.de > 1 ? tr[1] / nf : 0.0;
               q.cf = cf;
               q.N = Nv[e.c];
               q.r = std::sqrt(rr);
            }
         }
      }
      bool Same() const   // (LhSolve::Same)
      {
         double w = 0.0;
         for (int c = 0; c < nc; c++)
            for (int k = 0; k < 3; k++)
            {
               const Mode &x = nm[c][k], &y = md[c][k];
               if (x.grip != y.grip)
                  return false;
               if (x.grip)
                  continue;
               const double du = std::sqrt((x.u[0] - y.u[0]) * (x.u[0] - y.u[0]) + (x.u[1] - y.u[1]) * (x.u[1] - y.u[1]));
               w += x.cf * x.N * x.r * 2.0 * std::asin(std::min(du / 2.0, 1.0)) * h + (k == 2 ? 0.0 : std::fabs(x.cf - y.cf) * x.N * x.r * h);
            }
         return w < 1e-6;
      }
      // one local step (LhSolve::Step; the first prediction from each depth's rate), the round's geometry from its end guess (the last round's answer; the first: s + h V)
      int Step(const double *s, double *y, const double *dprev, const double hPrev, const bool hasPrev, double *d0s)
      {
         double dst[kC], d[kC], av[kC], Bm[kC][kC], X1[6];
         for (int c = 0; c < nc; c++)
         {
            d0s[c] = Depth(c, s);
            p0s[c] = L[c].At(d0s[c]);
            dst[c] = hasPrev ? d0s[c] + h / hPrev * (d0s[c] - dprev[c]) : d0s[c] + h * Rate(c, s);
         }
         for (int k = 0; k < 6; k++)
            X1[k] = s[k] + h * s[6 + k];
         uint64_t q0t = __rdtsc();
         const double Ea = eSOk ? eS : Energy(s);
         uint64_t q1t = __rdtsc();
         tk[3] += q1t - q0t;
         for (int rnd = 0; rnd < 40; rnd++)
         {
            q0t = __rdtsc();
            for (int c = 0; c < nc; c++)
               Geo(c, s, X1);
            const bool okR = SolveR(s, dst, d0s, av, Bm);
            q1t = __rdtsc();
            tk[0] += q1t - q0t;
            if (!okR || !DepthSolve(av, Bm, d0s, dst, d))
               return -1;
            q0t = __rdtsc();
            tk[1] += q0t - q1t;
            Finish(s, y);
            ModesOf();
            bool ok = Same();
            for (int c = 0; c < nc; c++)
            {
               ok = ok && std::fabs(d[c] - dst[c]) <= dTol * std::max(std::fabs(d[c]), 1e-9);
               ok = ok && std::fabs(Depth(c, y) - d[c]) <= std::max(1e-9 * std::fabs(d[c]), 1e-15);
            }
            q1t = __rdtsc();
            tk[2] += q1t - q0t;
            double eY = 0.0;
            if (ok)
            {
               eY = Energy(y);
               rise = eY - Ea;
               tk[3] += __rdtsc() - q1t;
               if (rise > eLim)
               {
                  ok = false;
                  redo++;
               }
            }
            if (ok)
            {
               eS = eY;
               eSOk = true;
               return rnd + 1;
            }
            for (int c = 0; c < nc; c++)
            {
               for (int k = 0; k < 3; k++)
                  md[c][k] = nm[c][k];
               dst[c] = d[c];
            }
            for (int k = 0; k < 6; k++)
               X1[k] = y[k];
         }
         return -1;
      }
      void Losses(const double *s, const double *y, double &lN, double &lSlip, double &lDamp, double &lRoll, double &lTw) const   // (LhSolve::Losses)
      {
         for (int c = 0; c < nc; c++)
         {
            const double d0 = Depth(c, s), d1 = Depth(c, y);
            const double fe = d0 > 0.0 || d1 > 0.0 ? L[c].Chord(d0, d1) : 0.0;
            lN += (Nv[c] - fe) * (d1 - d0);
         }
         for (int i = 0; i < ne; i++)
         {
            const El &e = el[i];
            double w = 0.0;
            for (int r = 0; r < e.de; r++)
               w += e.E[r] * e.rate[r] * h;
            const double d0 = Depth(e.c, s), d1 = Depth(e.c, y);
            const double *x0 = s + 18 + 7 * e.c, *x1 = y + 18 + 7 * e.c;
            const Law &l = L[e.c];
            double s0, s1;
            if (e.kind == 0)
            {
               s0 = d0 > 0.0 ? 0.5 * l.Kt(d0) * (x0[0] * x0[0] + x0[1] * x0[1] + x0[2] * x0[2]) : 0.0;
               s1 = d1 > 0.0 ? 0.5 * l.Kt(d1) * (x1[0] * x1[0] + x1[1] * x1[1] + x1[2] * x1[2]) : 0.0;
               (e.st == 2 ? lSlip : lDamp) += -w - (s1 - s0);
            }
            else if (e.kind == 1)
            {
               s0 = d0 > 0.0 ? 0.5 * l.Kr(d0) * (x0[3] * x0[3] + x0[4] * x0[4] + x0[5] * x0[5]) : 0.0;
               s1 = d1 > 0.0 ? 0.5 * l.Kr(d1) * (x1[3] * x1[3] + x1[4] * x1[4] + x1[5] * x1[5]) : 0.0;
               lRoll += -w - (s1 - s0);
            }
            else
            {
               s0 = d0 > 0.0 ? 0.5 * l.Ktw(d0) * x0[6] * x0[6] : 0.0;
               s1 = d1 > 0.0 ? 0.5 * l.Ktw(d1) * x1[6] * x1[6] : 0.0;
               lTw += -w - (s1 - s0);
            }
         }
      }
      // test tooling (VPX_TEST_IMPULSES; read only): contact c's force and torque on local ball i over the accepted step
      void ContactImp(const int c, const int i, double *f) const
      {
         for (int k = 0; k < 3; k++)
         {
            f[k] = -Gn[c][6 * i + k] * Nv[c];
            f[3 + k] = 0.0;
            for (int j = 5 * c; j < 5 * c + 5; j++)
            {
               f[k] += Je[j][6 * i + k] * Er[j];
               f[3 + k] += Je[j][6 * i + 3 + k] * Er[j];
            }
         }
      }
   };

   // local_hit build 5 (HitDesign 5): a ball-ball hit carried across a cycle end, as LhCarry: kept per ball pair (LhPStore), keyed by both balls' owner handles (key[0] the
   // local ball 0, the pair's a) with the cycle it was saved in. P: the local problem; sk: each static contact's surface (Shape::Key), nullptr for the pair; c, v, w: both balls
   // as written then
   struct LhPairCarry
   {
      const void *ball[2] = { nullptr, nullptr };
      long cycle = 0;
      int kind = 0;
      LhPair P;
      const void *sk[LhPair::kC] = {};
      double s[LhPair::kS] = {}, dprev[LhPair::kC] = {};
      double hPrev = 0.0, tHold = 0.0, tl = 0.0, lag = 0.0, us = 0.0;
      long steps = 0;
      bool hasPrev = false, hitC[LhPair::kC] = {}, prevOn[LhPair::kC] = {};
      V3 c[2], v[2], w[2];
   };

   // The group step's own values of one use (PartRecords: use work, with its buffers): set while it steps an island, never read by the next use
   struct GroupUseWork
   {
      int lastRounds = 0;
      int nHalveDiag = 0;
      char failWhy = '?';
      bool trialCached = false;
      bool warmOn = false;
      double driveW = 0.0;
      int nCoord = 0;
      bool carried = false;      // a shape of this group is carried by a part
      int nUnk = 0;              // unknowns of the step being solved
      bool partEvalFailed = false;
      bool setEvalFailed = false;   // soft_sink (brief_sink2 item 1): an evaluation (or an attempt's start) read a failed set solve (RubberContact::SetFailures rose): it fails, the step halves
      bool nearOn = false;
      bool nearAll = false;      // true = every piece (an explicit move's step); false = the cycle's lists
      bool farOff = false;
      // the part finder: the cycle's lists per item (cycHas 0 = to build, 1 = built, 2 = not a surface of pieces; cycAS: the ball and shape it was built for), each ball's query
      // centre and reach, the cycle's length; nearCyc: this attempt's lists are the cycle's
      std::vector<NearList> cycL;
      std::vector<char> cycHas;
      std::vector<std::pair<int, int>> cycAS;
      std::vector<V3> cycC0;
      std::vector<double> cycReach;
      double cycT = 1e-3;
      double cycE = 0.0;   // the energy reach: the energy the cycle's part turns were given (FinderCycleStart)
      bool cycOn = false, nearCyc = false;
   };

   class Group : public PartRecords, public GroupUseWork
   {
      friend struct Item;   // the elastic seam (Item::Elastic) takes Gonzalez and kGradMax
   public:
      // Its work by lifetime (PartRecords): every buffer and value a use writes is wiped at the start of the next (BeginUse). Kept: the settings; the stamps (a counter:
      // Configure moves it on, so no kept probe is taken as now); the books and diagnostics (the owner reads them after the use; reset where they start); the step history
      // (a log); the Jacobian's store (zeroed before each forming, Eval); the balls, shapes, parts and pair forms (the use's input, added after BeginUse)
      Group()
      {
         WipeEachUse<GroupUseWork>(this);
         WipeEachUse(&item);
         for (Buf<Item> *b : { &law, &esI0 })
            WipeEachUse(b);
         for (Buf<Hit> *b : { &hNow, &h1c, &hmc, &h0s, &hW, &h1e, &hme })
            WipeEachUse(b);
         for (Buf<double> *b : { &d0s, &x, &resS, &stpS, &xPrevS, &stpPrevS, &trialS, &zeroS, &esRes, &xpS, &rpS, &rmS, &qEnd, &qMid, &qF, &fieldE0, &mlJii, &mlWork, &mlGm, &mlDq, &mlIm, &mlOut, &mlWg, &mlSnap, &mlDmis, &loadDF, &loadSnap, &evX, &icX })
            WipeEachUse(b);
         WipeEachUse(&mlCt);
         for (Buf<Ball> *b : { &b1r, &bmr, &evB1, &evBm, &esB0 })
            WipeEachUse(b);
         for (Buf<V3> *b : { &aLast, &alphaLast, &fNetS, &evF, &evM, &evDc, &evDw, &evWm, &esA0, &esAl0, &warmA, &warmAl, &loadF })
            WipeEachUse(b);
         for (Buf<char> *b : { &prevSlipS, &prevOnS, &farNow, &wOk, &rdWhy, &rdKind })
            WipeEachUse(b);
         for (Buf<long> *b : { &wSt, &lVer, &lawSt })   // (reads piece 1)
            WipeEachUse(b);
         WipeEachUse(&wEv);
         WipeEachUse(&eRd);
         WipeEachUse(&lawK);
         for (Buf<int> *b : { &idxS, &partOff, &coordOff, &cUnk })
            WipeEachUse(b);
         WipeEachUse(&ie);
         WipeEachUse(&ci);
         WipeEachUse(&nearL);
         WipeEachUse(&crossS);
         WipeEachUse(&szRec);
         WipeEachUse(&edg);
         WipeEachUse(&szCand);
         Size(8);
      }
      // The start of a use (an island's steps, a part's steps alone): no ball, shape or part yet, and nothing an earlier use wrote can be read
      void BeginUse()
      {
         nb = ns = ni = np = nf = nbf = nform = 0;
         WipeUseWork();
      }
      // VPX_GROUP_PHASE_TIMING=<file> (a diagnostic, read once; unset = off: no clock is read, nothing changes): one row per step, the wall time in each phase,
      // each phase's own (a phase entered inside another pauses it: a probe inside Eval counts as a probe, not as Eval). steady_clock (QueryPerformanceCounter on MSVC).
      enum Phase { phChoose, phBegin, phProbeEval, phProbeOther, phEvalRest, phLinear, phPartAfter, phAfter, phDiag, phN };
      struct PhaseClock
      {
         double us[phN] = {};
         long n[phN] = {};   // (the times each phase was entered)
         int cur = -1;
         std::chrono::steady_clock::time_point t0;
      };
      static FILE *PhaseFile()
      {
         static FILE *const f = []() -> FILE * {
            const char *const e = getenv("VPX_GROUP_PHASE_TIMING");
            FILE *const o = e != nullptr && *e ? fopen(e, "w") : nullptr;
            if (o != nullptr)
               fprintf(o, "t_ms,step,h_us,rounds,step_us,choose_us,begin_us,eval_probe_us,inrange_probe_us,eval_rest_us,linear_us,part_after_us,step_other_us,after_us,diag_us,attempts,evals,lin_solves,halvings,capsules\n");
            return o;
         }();
         return f;
      }
      static PhaseClock &Clock() { static PhaseClock c; return c; }
      struct PhaseScope
      {
         int ph = -1, prev = -1;
         explicit PhaseScope(const int p)
         {
            if (PhaseFile() == nullptr)
               return;
            PhaseClock &c = Clock();
            const auto now = std::chrono::steady_clock::now();
            if (c.cur >= 0)
               c.us[c.cur] += std::chrono::duration<double, std::micro>(now - c.t0).count();
            prev = c.cur;
            ph = p;
            c.cur = p;
            c.n[p]++;
            c.t0 = now;
         }
         ~PhaseScope()
         {
            if (ph < 0)
               return;
            PhaseClock &c = Clock();
            const auto now = std::chrono::steady_clock::now();
            c.us[ph] += std::chrono::duration<double, std::micro>(now - c.t0).count();
            c.cur = prev;
            c.t0 = now;
         }
      };
      uint32_t phaseMs = 0;   // (the owner's game time, for the phase rows)
      long phaseStep = 0;
      // VPX_EVAL_COST=<csv> (a diagnostic, read once; unset = off: no clock is read, nothing changes, nothing reads it for the physics): per accepted step the wall time of
      // Eval (before the item loop, each item's body by kind, the parts' own Eval, the rest after the loop), the linear solves, and one dense solve of a touching contact's
      // bodies (its ball's 6 unknowns + its partner ball's 6 or its part's coordinates) timed K = 25 times on local copies of the step's Jacobian rows. contactsystem.cpp writes the row.
      struct EvalCost
      {
         long evals = 0, nTouch = 0, nTouchJ = 0, nOff = 0, nFar = 0, lin = 0, linSize = 0, linSizeMax = 0, lastTouch = 0, lastOff = 0, lastFar = 0, regions = 0, reads = 0;
         long probes = 0;   // (geometry reads: Probe calls of the row, a hit event's judging and point-start freeze included)
         double evalUs = 0, touchUs = 0, touchJUs = 0, offUs = 0, farUs = 0, preUs = 0, partsUs = 0, postUs = 0, linUs = 0, diagUs = 0, smallUs = 0;
         int smallN = 0;
         bool smallDone = false, inSmall = false;
         long curTouch = 0, curOff = 0, curFar = 0;   // (this Eval's counts, kept as last* at its end)
         void ResetStep() { const double a = ovRegion, b = ovRead; *this = EvalCost(); ovRegion = a; ovRead = b; }
         double ovRegion = 0.0, ovRead = 0.0;   // (us: an empty timed region (two reads); one clock read; measured once when the file opens)
      };
      static bool EvalCostOn()
      {
         static const bool on = []() { const char *const e = getenv("VPX_EVAL_COST"); return e != nullptr && *e; }();
         return on;
      }
      static EvalCost &ECost() { static EvalCost c; return c; }
      static double EcUs(const std::chrono::steady_clock::time_point a, const std::chrono::steady_clock::time_point b) { return std::chrono::duration<double, std::micro>(b - a).count(); }
      // VPX_EVAL_PROF=<csv> (a diagnostic, read once; unset = off: no clock is read, nothing reads it for the physics): exclusive cycle-counter (rdtsc) time per section
      // and item kind, summed over the run. A scope (EpScope) pauses its parent; a lap (EpLap) closes the running section and opens the next one in the same scope,
      // so every cycle between the outer scopes' entry and exit lands in exactly one section. Each boundary's own cost (measured once) is booked by count and taken out
      // when the file is written. Kinds: 0 group level, 1 static surface, 2 part's surface, 3 ball pair.
      enum EpSec { epChoose, epCap, epStepPre, epSolveIn, epStepEnd, epStopSearch, epBegin, epAccept, epLinear, epEvalPre, epItemHead, epProbe, epOpen, epSetup, epElastic,
                   epDamp, epPatch, epPush, epTang, epTangTrace, epRollTwist, epGroupStore, epPatchPost, epMassless, epJac, epEvalPost, epParts, epResid,
                   epPrRead, epPrNear, epPrFaces, epPrFacePass, epPrEdge, epPrMerge, epPrPatch, epPrTube, epPrHit, epN };   // (epPr*: inside one probe read, brief2; kind + 4 = the mid read)
      static const char *EpName(const int s)
      {
         static const char *const nm[epN] = { "ChooseStep", "capStep(owner)", "Step:pre+attempt-loop", "Solve:own", "Step:end-checks(touch/stop/spring)", "Step:stop-search",
            "BeginAttempt", "Accept", "SolveLinear", "Eval:pre-loop", "item:head/out-of-reach", "item:ProbeMove(end+mid)", "item:open-test(probed,not touching)",
            "item:setup(coords)", "item:Elastic(normal law: Hertz,levels,bend,terms)", "item:damping+N", "item:patch-groups(groups,memory)",
            "item:push F", "item:tangential(Mindlin+Coulomb,F/M)", "item:contact/history trace", "item:rolling+twist", "item:group store", "item:patch post(memory,check,end memory)",
            "item:massless cols+clamp trace", "item:Jacobian rows", "Eval:post-loop(massless E,carried)", "Eval:parts' own Eval", "Eval:residual rows+rest",
            "probe:head(Probe(item) wrapper,ProbeSeg clears,part probe)", "probe:near lookup(FinderInside,FinderTable,NearLists)", "probe:face distance loop(ProbeTriangles)",
            "probe:one-face/cutB tests+face pass(bar nodes)", "probe:edge pass(edge nodes,adj)", "probe:merge(MergeBars: union,levels,peaks)",
            "probe:patch build(Finish,patches,pieces,geo)", "probe:tube(BarsTube)", "probe:tail(HitPatches,peaks copy)" };
         return s >= 0 && s < epN ? nm[s] : "?";
      }
      struct EvProf
      {
         uint64_t cyc[epN][8] = {}, n[epN][8] = {};   // (kind 0-3; + 4: the mid read's probe sections)
         int stk[32] = {}, ksv[32] = {};
         int top = -1, kind = 0;
         uint64_t last = 0, ovh = 0, tsc0 = 0, rawStep = 0;
         std::chrono::steady_clock::time_point w0;
         long long steps = 0, evals = 0, evalsJ = 0, itFar = 0, itOff = 0, itTouch = 0, itTouchK[4] = {}, rounds = 0, writes = 0;
         std::string file;
      };
      static bool EvProfOn()
      {
         static const bool on = []() { const char *const e = getenv("VPX_EVAL_PROF"); return e != nullptr && *e; }();
         return on;
      }
      static void EpClose(EvProf &p, const uint64_t t)
      {
         if (p.top >= 0)
         {
            const int s = p.stk[p.top];
            p.cyc[s][p.kind] += t - p.last;
            p.n[s][p.kind]++;
         }
         p.last = t;
      }
      static EvProf &EP()
      {
         static EvProf p = []() {
            EvProf q;
            q.file = getenv("VPX_EVAL_PROF") ? getenv("VPX_EVAL_PROF") : "";
            // one boundary's own cost: 200000 laps on a scratch copy (rdtsc + the booking), its mean in cycles
            EvProf s;
            s.top = 0;
            s.stk[0] = 0;
            s.last = __rdtsc();
            const uint64_t a = s.last;
            for (int i = 0; i < 200000; i++)
            {
               EpClose(s, __rdtsc());
               s.stk[s.top] = i & 7;
            }
            q.ovh = (s.last - a) / 200000;
            q.tsc0 = __rdtsc();
            q.w0 = std::chrono::steady_clock::now();
            return q;
         }();
         static struct EpFlush { ~EpFlush() { EpWrite(); } } flush;   // (the file written once more at the process's end)
         static_assert(epPrNear == RubberContact::kEpNear && epPrFaces == RubberContact::kEpFaces && epPrFacePass == RubberContact::kEpFacePass && epPrEdge == RubberContact::kEpEdge
                          && epPrMerge == RubberContact::kEpMerge && epPrPatch == RubberContact::kEpPatch && epPrTube == RubberContact::kEpTube && epPrHit == RubberContact::kEpHit, "EpSec");
         RubberContact::EpHook().lap = [](const int s) { EpLap(s); };   // (the probe's laps inside rubbercontact / the surface host, only while a probe read's scope is open)
         g_benchEndHook = []() { EpWrite(); };   // (the bench ends by TerminateProcess: no static destructor runs; brief2 item 3)
         return p;
      }
      struct EpScope
      {
         const bool on;
         int kSaved = 0;
         explicit EpScope(const int s, const int kind = -1) : on(EvProfOn())
         {
            if (!on)
               return;
            EvProf &p = EP();
            EpClose(p, __rdtsc());
            kSaved = p.kind;
            p.stk[++p.top] = s;
            if (kind >= 0)
               p.kind = kind;
         }
         ~EpScope()
         {
            if (!on)
               return;
            EvProf &p = EP();
            EpClose(p, __rdtsc());
            p.top--;
            p.kind = kSaved;
         }
      };
      static void EpLap(const int s, const int kind = -1)
      {
         if (!EvProfOn())
            return;
         EvProf &p = EP();
         EpClose(p, __rdtsc());
         if (p.top >= 0)
            p.stk[p.top] = s;
         if (kind >= 0)
            p.kind = kind;
      }
      static void EpWrite()
      {
         EvProf &p = EP();
         FILE *const f = fopen(p.file.c_str(), "w");
         if (f == nullptr)
            return;
         const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - p.w0).count();
         const double mhz = us > 0.0 ? (double)(__rdtsc() - p.tsc0) / us : 0.0;   // (cycles per us: the clock rate, from the run's own wall time)
         fprintf(f, "# VPX_EVAL_PROF clock %.3f MHz (rdtsc over steady_clock, %.3f s); boundary overhead %llu cycles (removed by count)\n", mhz, us * 1e-6, (unsigned long long)p.ovh);
         fprintf(f, "# steps %lld rounds %lld evals %lld evalsJ %lld items far %lld probed-off %lld touching %lld (static %lld part %lld pair %lld) rawStep_us %.3f\n", p.steps, p.rounds,
                 p.evals, p.evalsJ, p.itFar, p.itOff, p.itTouch, p.itTouchK[1], p.itTouchK[2], p.itTouchK[3], mhz > 0.0 ? (double)p.rawStep / mhz : 0.0);
         {
            const RubberContact::EvalProfHook &hk = RubberContact::EpHook();
            fprintf(f, "# probe reads end %lld mid %lld (static) / %lld %lld (part); mesh reads %lld: faces visited %lld, one-face/none returns %lld, cutB returns %lld, full law %lld (pressed faces %lld, edge nodes %lld), patches written %lld; tube reads %lld\n",
                    hk.reads[0], hk.reads[1], hk.reads[2], hk.reads[3], hk.mesh, hk.cand, hk.early, hk.cutB, hk.full, hk.pressed, hk.edgeNodes, hk.patches, hk.tube);
         }
         fprintf(f, "sec,name,kind,count,us_raw,us_net\n");
         for (int s = 0; s < epN; s++)
            for (int k = 0; k < 8; k++)
               if (p.n[s][k] > 0)
               {
                  const double raw = (double)p.cyc[s][k] / mhz, net = ((double)p.cyc[s][k] - (double)p.n[s][k] * (double)p.ovh) / mhz;
                  fprintf(f, "%d,%s,%d,%llu,%.3f,%.3f\n", s, EpName(s), k, (unsigned long long)p.n[s][k], raw, net);
               }
         fclose(f);
         p.writes++;
      }

      Settings set;
      Books books;
      int nb = 0, ns = 0, ni = 0, np = 0, nf = 0, nbf = 0;
      Buf<Ball> ball;
      AddedList<const BallField *> field;   // the position energies on the balls: one energy, each ball's difference over its move exact
      AddedList<const BallForce *> force;   // the place-dependent forces on the balls (BallForce): read at the midpoint, a drive
      // the magnets' ball-pair form (pairform.h, 2026-11-03): a stored energy E = -sum g q of the balls' places, fixed for the cycle; a and b index the group's balls
      // (b < 0: the other ball held at the term's o, outside this group). Its work over a move is the exact difference (discrete gradient), as the fields'
      Buf<PairForm::Term> form;
      int nform = 0;
      AddedList<const Shape *> shape;
      Buf<Item> item;
      AddedList<Part *> part;   // moving parts (the band); they read the balls through the step calls

      // Room for this many balls (before the balls are written, between cycles)
      void Size(const int balls)
      {
         const size_t n = (size_t)balls;
         ball.Grow(n);
         b1r.Grow(n);
         bmr.Grow(n);
         aLast.Grow(n);
         alphaLast.Grow(n);
         fNetS.Grow(n);
         fSlowS.Grow(n);   // (lasting_rule: the steady forces only)
         paF.Grow(n);
         paM.Grow(n);
         evF.Grow(n);
         evM.Grow(n);
         evDc.Grow(n);
         evDw.Grow(n);
         evWm.Grow(n);
         evB1.Grow(n);
         evBm.Grow(n);
         esB0.Grow(n);
         esA0.Grow(n);
         esAl0.Grow(n);
         fieldE0.Grow(n);
         warmA.Grow(n);
         warmAl.Grow(n);
      }
      // Ball i's acceleration and spin acceleration over its last step (aLast / alphaLast, its next step's first guess): the caller carries the ball's own in after BeginUse
      // and out after the steps, with its v and w ([Contact] ball_guess_kept, GapTurnDesign 7); left alone, a use starts from zero (the straight-line guess)
      V3 &GuessA(const int i) { return aLast[i]; }
      V3 &GuessAl(const int i) { return alphaLast[i]; }
      void AddField(const BallField *const f)
      {
         field.b.Grow((size_t)nf + 1);
         field.b[nf++] = f;
      }
      void AddForce(const BallForce *const f)
      {
         force.b.Grow((size_t)nbf + 1);
         force.b[nbf++] = f;
      }
      // The ball's place-dependent forces at its centre c (per BallForce, times its forceScale); their slope added into slope when wanted
      V3 BallForceAt(const Ball &b, const V3 &c, M3 *const slope = nullptr) const
      {
         V3 f;
         for (int k = 0; k < nbf; k++)
         {
            M3 s;
            f = f + force[k]->At(c, b.R, slope != nullptr ? &s : nullptr) * b.forceScale;
            if (slope != nullptr)
               for (int i = 0; i < 3; i++)
                  for (int j = 0; j < 3; j++)
                     slope->a[i][j] += b.forceScale * s.a[i][j];
         }
         return f;
      }
      void AddForm(const PairForm::Term &t)
      {
         form.Grow((size_t)nform + 1);
         form[nform++] = t;
      }
      // What the balls' places store in the pair form; each ball's force from it (-slope) added to F when wanted
      double FormEnergy(const Ball *const b, V3 *const F = nullptr) const
      {
         double e = 0.0;
         for (int t = 0; t < nform; t++)
         {
            const PairForm::Term &T = form[t];
            const double ca[3] = { b[T.a].c.x, b[T.a].c.y, b[T.a].c.z };
            double cb[3], ga[3], gb[3];
            if (T.b >= 0)
               cb[0] = b[T.b].c.x, cb[1] = b[T.b].c.y, cb[2] = b[T.b].c.z;
            e -= T.g * PairForm::Q(T, ca, T.b >= 0 ? cb : nullptr, ga, gb);
            if (F != nullptr)
            {
               F[T.a] = F[T.a] + V3(ga[0], ga[1], ga[2]) * T.g;
               if (T.b >= 0)
                  F[T.b] = F[T.b] + V3(gb[0], gb[1], gb[2]) * T.g;
            }
         }
         return e;
      }
      void AddShape(const Shape *const s)
      {
         shape.b.Grow((size_t)ns + 1);
         shape.b[ns++] = s;
      }
      // shared finder re-engage (runs/2026-11-13-finder-reengage/design.md): a surface the ball's inside check found inside an attempt joins the group in the
      // middle of a step. Its contacts are added after the others with nothing kept (as Configure makes them), every other contact keeps its state, the books go on; the owner sets each new
      // contact's zero (SetShapeItem) and the step's attempt runs again from the step's start state (Solve). The shape's storage is the owner's and must not move. Returns the first new item.
      int AddShapeMidStep(const Shape *const s)
      {
         AddShape(s);
         const int sIdx = ns - 1, k0 = ni;
         const size_t n = (size_t)ni + (s->onlyBall >= 0 ? 1 : (size_t)nb);
         const auto grow = [&](auto &b) {
            b.Grow(n);
            for (size_t k = (size_t)ni; k < n; k++)
               b[k] = std::decay_t<decltype(b[0])>();
         };
         grow(item); grow(law); grow(hNow); grow(h1c); grow(hmc); grow(h1e); grow(hme); grow(eRd); grow(d0s); grow(h0s); grow(ie); grow(farNow); grow(farGap); grow(prevSlipS); grow(prevOnS); grow(szRec); grow(esI0);
         edg.Grow(n * kEG);   // (friction_edge: the items' group slots)
         for (size_t q = (size_t)ni * kEG; q < n * kEG; q++)
            edg[q] = EdgeG();
         grow(hW); grow(wSt); grow(wOk); grow(wEv); grow(rdWhy); grow(rdKind); grow(lVer); grow(lawK); grow(lawSt);   // (reads piece 1)
         grow(cpP);   // (step 3a piece 3: the new items' records the group's own, none)
         for (size_t k = (size_t)ni; k < n && k < cpOwn.size(); k++)
            cpOwn[k].on = false;
         for (int a = 0; a < nb; a++)
         {
            if (s->onlyBall >= 0 && s->onlyBall != a)
               continue;
            farNow[ni] = 1;   // (a skipped contact until the next attempt's start classifies it)
            farGap[ni] = 0.0;   // (no start read: gap 0, the check reports it reached, a join fault: brief_aftercheck rule 6)
            ie[ni].d1 = -1.0;   // (its end as a skipped contact's: Eval's far branch)
            Item &it = item[ni++];
            it = Item();
            it.a = a;
            it.s = sIdx;
         }
         if (carryPend && carrySt == stamp)   // (s8d: no ball or part moved: the items carried from the last solve's end keep their state; the new ones, k >= carryNi, read)
            carrySt = stamp + 1;
         stamp++;   // (every cached probe of the step's start is taken again)
         joinStamp = stamp;   // (reads piece 1: the counters' reason)
         return k0;
      }
      // the owner's mid-step join, after each attempt: the number of shapes it added (> 0: the attempt runs again); allow false (past kJoinRounds): add none, -1 if one is waiting;
      // solved: the attempt converged (only then its end is checked against the balls' reach). Unset: none (every use but the contact system's islands)
      std::function<int(bool, bool)> midJoin;
      // the owner's check of each accepted ball position (a step's kept centre: the energy reach's fault test), with the ball's Ball::finderQ; called only when both are set
      void (*acceptedAt)(void *q, const V3 &c) = nullptr;
      // the move of ball i in the current attempt (its centre's displacement over the step), m
      V3 MoveOf(const int i) const { return V3(x[6 * i], x[6 * i + 1], x[6 * i + 2]); }
      bool timeJoins = false;    // the owner's VPX_CHECK_PROFILE: time the attempts run again after a join (Solve)
      double joinRerunNs = 0.0;  // their time, ns, and how many (the owner reads and clears them)
      long joinReruns = 0;
      int joinRounds = 0;   // joins in the current step (Step)
      long joinCapHit = 0;  // attempts that found more after kJoinRounds joins in one step (the owner reads and clears it)
      // reads piece 5 (lead decision 2026-12-07): the owner's join found a new row already inside at the step's start (an engine fault): the step ends at its start, no Accept,
      // the cycle's steps end there (StepsOver returns with done short of dt, not a failure); set by the owner, cleared at StepsOver's start
      bool stopInside = false;
      static constexpr int kJoinRounds = 8;   // each round adds an object, so the rounds are bounded by the objects; more than this in one step is a fault, logged
      void AddPart(Part *const p)
      {
         part.b.Grow((size_t)np + 1);
         partOff.Grow((size_t)np + 1);
         part.b[np++] = p;
         pKept.resize((size_t)np, 1);   // (reads piece 1)
      }

      // After the balls and shapes are in: the contact list (every ball on every shape, every ball pair), with the touches already present
      void Configure()
      {
         {
            size_t n = set.ballPairs ? (size_t)nb * (nb - 1) / 2 : 0;
            for (int s = 0; s < ns; s++)
               n += shape[s]->onlyBall >= 0 ? 1 : nb;
            item.Grow(n);
            law.Grow(n);
            hNow.Grow(n);
            h1c.Grow(n);
            hmc.Grow(n);
            h1e.Grow(n);
            hme.Grow(n);
            eRd.Grow(n);
            d0s.Grow(n);
            h0s.Grow(n);
            ie.Grow(n);
            farNow.Grow(n);
            farGap.Grow(n);
            lastStart.Grow(n);   // (lasting_rule: each item's flag at the step's start)
            prevSlipS.Grow(n);
            prevOnS.Grow(n);
            szRec.Grow(n);
            edg.Grow(n * kEG);
            esI0.Grow(n);
            for (Buf<long> *b : { &wSt, &lVer, &lawSt })   // (reads piece 1)
               b->Grow(n);
            hW.Grow(n);
            wOk.Grow(n);
            wEv.Grow(n);
            rdWhy.Grow(n);
            rdKind.Grow(n);
            lawK.Grow(n);
            cpP.Grow(n);   // (step 3a piece 3: no item bound to a kept held record yet, the group's own records none)
            for (size_t k = 0; k < n; k++)
               cpP[k] = nullptr;
            for (CompactRec &r : cpOwn)
               r.on = false;
            size_t nU = 6 * (size_t)nb;
            for (int p = 0; p < np; p++)
               nU += part[p]->MaxDof();
            coordOff.Grow(np);
            nCoord = 0;
            for (int p = 0; p < np; p++)
            {
               coordOff[p] = nCoord;
               nCoord += part[p]->NumCoords();
            }
            ci.Grow(nCoord);
            cUnk.Grow(nCoord);
            qEnd.Grow(nCoord);
            qMid.Grow(nCoord);
            qF.Grow(nCoord);
            mlJii.Grow(nCoord);
            mlWork.Grow(np);
            mlGm.Grow(3 * (size_t)nb);
            mlDq.Grow(3 * (size_t)nb);
            mlIm.Grow(3 * (size_t)nb);
            mlOut.Grow(3 * (size_t)nb);
            loadF.Grow(np);
            carried = false;
            for (int s = 0; s < ns; s++)
               carried = carried || shape[s]->part >= 0;
            x.Grow(nU);
            evX.Grow(nU);   // (reads piece 1: the last Eval's move)
            icX.Grow(nU);
            resS.Grow(nU);
            stpS.Grow(nU);
            xPrevS.Grow(nU);
            stpPrevS.Grow(nU);
            trialS.Grow(nU);
            zeroS.Grow(nU);
            esRes.Grow(nU);
            idxS.Grow(nU);
            if ((int)nU > jStride)
            {
               jStride = (int)nU;
               jStore = Buf<double>();
               jStore.Grow(nU * nU);
               jacAnaS = Buf<double>();
               jacFdS = Buf<double>();
               jacFd10S = Buf<double>();
               jacFd100S = Buf<double>();
            }
            if (set.jacMode != 0)
            {
               const size_t nJ = (size_t)jStride;
               jacAnaS.Grow(nJ * nJ);
               jacFdS.Grow(nJ * nJ);
               if (JacFile() != nullptr)   // (VPX_GROUP_JAC_FILE: the two wider difference steps)
               {
                  jacFd10S.Grow(nJ * nJ);
                  jacFd100S.Grow(nJ * nJ);
               }
               xpS.Grow(nJ);
               rpS.Grow(nJ);
               rmS.Grow(nJ);
            }
            mlWg.Grow((size_t)np * (size_t)jStride);
            mlSnap.Grow(7 * (size_t)jStride);
            mlDmis.Grow((size_t)jStride);
            loadDF.Grow((size_t)np * 3 * (size_t)jStride);
            loadSnap.Grow(3 * (size_t)jStride);
            paX.Grow(nU);   // (touch_predict piece 2: PartAccel's own move, rows and Jacobian, so the solve's are not touched)
            paRes.Grow(nU);
            paJ.Grow(nU * nU);
            paQ.Grow(nCoord);
            paAcc.Grow(nCoord);
            paAccS.Grow(nCoord);   // (lasting_rule: PartAccelSlow's)
            paF.Grow((size_t)nb);
            paM.Grow((size_t)nb);
            paDone.Grow((size_t)np);
            paDoneS.Grow((size_t)np);
            for (int p = 0; p < np; p++)
               paSave.Grow(part[p]->StateBytes());
         }
         set.tolEndRes = 0.0;
         for (int p = 0; p < np; p++)
            set.tolEndRes = std::max(set.tolEndRes, part[p]->EndResidual());
         ni = 0;
         for (int a = 0; a < nb; a++)
            for (int s = 0; s < ns; s++)
            {
               if (shape[s]->onlyBall >= 0 && shape[s]->onlyBall != a)
                  continue;
               Item &it = item[ni++];
               it = Item();
               it.a = a;
               it.s = s;
            }
         if (set.ballPairs)
            for (int a = 0; a < nb; a++)
               for (int b = a + 1; b < nb; b++)
               {
                  Item &it = item[ni++];
                  it = Item();
                  it.a = a;
                  it.b = b;
               }
         for (int k = 0; k < ni; k++)
         {
            if (item[k].b < 0)   // reads piece 4 (ReadsDesign 2): a surface item is read by SetShapeItem (its owner calls it for every one), which reads it again or takes its kept read
            {
               readStats.configDropped++;
               continue;
            }
            Hit hp;
            Probe(item[k], ball, hp, false);
            if (hp.delta > 0.0)
            {
               TakeLaw(item[k], hp);
               item[k].touching = true;
            }
         }
         books = Books();
         stamp++;
      }

      // VPX_GROUP_BOOK_STEPS=2 (a diagnostic): every stored term of the group, one string: per ball place, kinetic, height; per item its depth, zero, squash, shear, roll; per part its energy
      std::string Terms() const
      {
         std::string o;
         char t[400];
         for (int i = 0; i < nb; i++)
         {
            const Ball &b = ball[i];
            snprintf(t, sizeof(t), "|b%d c=%.9g,%.9g,%.9g ke=%.9g pe=%.9g", i, b.c.x, b.c.y, b.c.z, (0.5 * b.m * b.v.Dot(b.v) + 0.5 * b.I() * b.w.Dot(b.w)) * 1e6, -b.m * set.g.Dot(b.c) * 1e6);
            o += t;
         }
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            Hit hp;
            Probe(it, ball, hp, false);
            const double vn = it.touching ? it.Energy(hp) : 0.0, vs = it.touching ? it.ShearE(hp.delta) : 0.0;
            const double vr = it.touching && set.rollModel == 1 ? it.RollE(hp.delta) : 0.0;
            snprintf(t, sizeof(t), "|i%d a%d b%d s%d t%d d=%.6g Vn=%.6g Vs=%.6g Vr=%.6g", k, it.a, it.b, it.s, it.touching ? 1 : 0, hp.delta * 1e6, vn * 1e6, vs * 1e6, vr * 1e6);
            o += t;
         }
         for (int q = 0; q < np; q++)
         {
            snprintf(t, sizeof(t), "|p%d E=%.9g", q, part[q]->Energy(ball, nb) * 1e6);
            o += t;
         }
         snprintf(t, sizeof(t), "|form=%.9g", FormEnergy(ball) * 1e6);
         return o + t;
      }
      double Energy(const bool written = false, const int caller = ReadStats::kEndBooks) const   // written: the cycle end's (reads piece 1): each touching item from the last Accept's written result, probed only with none (reads piece 4: or the cycle start's kept read, caller kPartEnergy)
      {
         double e = 0.0;
         for (int i = 0; i < nb; i++)
         {
            const Ball &b = ball[i];
            if (b.held)
               continue;   // (a held ball's motion and height are the kicker's: KickerDesign 1h)
            e += 0.5 * b.m * b.v.Dot(b.v) + 0.5 * b.I() * b.w.Dot(b.w) - b.m * set.g.Dot(b.c);
            if (nf > 0 && b.fieldScale != 0.0)
               e += FieldEnergy(b);
         }
         for (int k = 0; k < ni; k++)
            if (item[k].touching)
            {
               Hit hq;
               const Hit *w = !written ? nullptr : caller == ReadStats::kPartEnergy ? StartRead(k, caller) : Written(k, caller);
               if (w == nullptr)
               {
                  Probe(item[k], ball, hq, false);
                  w = &hq;
               }
               const Hit &hp = *w;
               e += item[k].Energy(hp) + item[k].ShearE(hp.delta);
               if (set.rollModel == 1)
                  e += item[k].RollE(hp.delta);   // (rolling and twist as the step stored them)
            }
         for (int p = 0; p < np; p++)
            e += part[p]->Energy(ball, nb);
         e += FormEnergy(ball);
         return e;
      }
      // the energy reach: what part p's contacts hold now: each touching ball-part item's stored energy (the same terms as Energy) and its compliant stops' squash (J)
      double PartContactJ(const int p) const
      {
         double e = part[p]->StopSquashJ();
         for (int k = 0; k < ni; k++)
            if (item[k].touching && item[k].b < 0 && item[k].s >= 0 && shape[item[k].s] != nullptr && shape[item[k].s]->part == p)
               e += ItemHeldJ(k);
         return std::max(e, 0.0);
      }
      // the energy reach: what the balls' touching items on shapes s0 .. s1 - 1 hold now (a cord's posts and plate: CordBand::heldJ) (J)
      double ShapesContactJ(const int s0, const int s1) const
      {
         double e = 0.0;
         for (int k = 0; k < ni; k++)
            if (item[k].touching && item[k].b < 0 && item[k].s >= s0 && item[k].s < s1)
               e += ItemHeldJ(k);
         return std::max(e, 0.0);
      }
      // one item's stored energy now: its squash and its shear (and rolling and twist) springs, as Energy counts them; depth: its depth there (m), when wanted
      double ItemHeldJ(const int k, double *const depth = nullptr) const
      {
         return ItemJ(k, Written(k, ReadStats::kEndBooks), depth);   // reads piece 1 (ReadsDesign 4): the last Accept's written result, probed only with none
      }
      // the same at the cycle's start (the energy check, ReadsDesign 5): from the kept read SetShapeItem took (reads piece 4), probed only with none
      double ItemStartJ(const int k, const int caller, double *const depth = nullptr) const
      {
         return ItemJ(k, StartRead(k, caller), depth);
      }
      // item k's stored energy at the read w (null: probed now)
      double ItemJ(const int k, const Hit *w, double *const depth) const
      {
         Hit hq;
         if (w == nullptr)
         {
            Probe(item[k], ball, hq, false);
            w = &hq;
         }
         const Hit &hp = *w;
         if (depth != nullptr)
            *depth = hp.delta;
         double e = item[k].Energy(hp) + item[k].ShearE(hp.delta);
         if (set.rollModel == 1)
            e += item[k].RollE(hp.delta);   // (as Energy)
         return e;
      }
      // What the ball's place stores in the group's fields; its slopes when wanted
      double FieldEnergy(const Ball &b, V3 *const grad = nullptr, M3 *const hess = nullptr) const
      {
         double e = 0.0;
         for (int f = 0; f < nf; f++)
         {
            V3 g;
            M3 hs;
            e += b.fieldScale * field[f]->Eval(b.c, b.R, grad != nullptr ? &g : nullptr, hess != nullptr ? &hs : nullptr);
            if (grad != nullptr)
               *grad = *grad + g * b.fieldScale;
            if (hess != nullptr)
               for (int i = 0; i < 3; i++)
                  for (int j = 0; j < 3; j++)
                     hess->a[i][j] += b.fieldScale * hs.a[i][j];
         }
         return e;
      }
      bool Touching(int k) const { return item[k].touching; }
      void ProbeItem(const int k, Hit &hp) const { Probe(item[k], ball, hp, false); }
      bool islandRing = false;   // (diagnostics: this use is a ring island, else a cord island; set by the caller)
      const Hit *StartHit(const int k) const { return nowStamp == stamp && k >= 0 && k < ni ? &hNow[k] : nullptr; }   // patch_friction (ridge arrival): item k's probe at the positions now (ChooseStep's), null when stale
      // hit_event (design 3.11 F2): item k's law (taken if it is not touching; with a carried surface's body in the mass it meets) and closing speed along its normal at the
      // state now (as ChooseStep's one() for the object, e = -1), from hp, its probe at the state now
      void ItemNow(const int k, const Hit &hp, Item &L, int &nq, double &dDot) const
      {
         const Item &it = item[k];
         const Ball &A = ball[it.a];
         nq = it.b < 0 ? hp.nc : 0;
         V3 vs;
         double invQ = 0.0;
         for (int j = 0; j < nq; j++)
         {
            const Part &pq = *part[shape[it.s]->part];
            const CoordInfo q = pq.Coord(hp.c[j].coord);
            const double sl = hp.c[j].slope * hp.grad;
            vs = vs + hp.c[j].V() * q.rate;
            invQ += sl * sl * (pq.DofOf(hp.c[j].coord) >= 0 ? q.invM : q.blockedSide == 0 || q.blockedSide * sl > 0.0 ? q.invMFree : 0.0);
         }
         L = it;
         if (!it.touching)
            TakeLaw(L, hp);   // (Preps)
         if (invQ > 0.0)
         {
            L.mRed = 1.0 / (1.0 / A.m + invQ);
            L.Prep();   // (the law's constants with this mass; else the item's, Prepped when its law was taken: piece 1d)
         }
         const V3 vr = it.b >= 0 ? A.v - ball[it.b].v : A.v - vs;
         dDot = -vr.Dot(hp.n);
      }
      // the Hertz contact time at closing speed v (paper p15c tc_of): 2.87 (m^2 / (reff E*^2 v))^(1/5), reff E*^2 = (0.75 kH)^2; v at least 1 mm/s
      static double HertzTc(const double kH, const double m, const double v)
      {
         const double k = 0.75 * kH;
         return 2.87 * std::pow(m * m / (k * k * std::max(v, 1e-3)), 0.2);
      }
      // hit_event F2 (design 3.11, CHANGED 2026-12-02): a hit's contact time from the full series law, the Hertz contact in series with the surface's bend kb (a wire switch):
      // tc = sqrt(tcH^2 + (pi sqrt(mRed / kb))^2), within 0.26 % of the law's integrated time (paper 16); kb 0: tcH
      static double HitTc(const double kH, const double kb, const double m, const double v)
      {
         const double tH = HertzTc(kH, m, v);
         if (kb <= 0.0)
            return tH;
         const double tB = 3.14159265358979323846 * std::sqrt(m / kb);
         return std::sqrt(tH * tH + tB * tB);
      }
      // hit_event F2: member k's frozen frame. The Hit probed at the freeze (the start of the point: frozen within a point, re-taken at each point's start), shifted linearly to
      // the trial: a = ball a's move since the freeze (a pair: less ball b's), dq_j each column's coordinate move in the trial (qT: a point is one accepted step, so the move
      // since the freeze is the trial's own), pm = sum V_j dq_j the surface point's move.
      // delta += grad (-n . a + sum slope_j dq_j); a term += -n_t . a + slope_t dq_0; a peak, the single peak, a patch (times its grad) and a piece
      // += n . (pm - a). n, grad, reff, columns, term normals and ids, patch and piece geometry and ids kept as at the freeze (the same pieces for patch_friction)
      void FrozenShift(const int k, const Ball *bs, const double *qT, Hit &h) const
      {
         const EvFrozen &fz = evFz[(size_t)k];
         const Item &it = item[k];
         h = fz.H;
         V3 a = bs[it.a].c - fz.cA;
         if (it.b >= 0)
            a = a - (bs[it.b].c - fz.cB);
         const int c0 = h.nc > 0 ? coordOff[shape[it.s]->part] : 0;
         double dq[7] = {}, sq = 0.0;
         V3 pm;
         for (int j = 0; j < h.nc; j++)
         {
            const int c = c0 + h.c[j].coord;
            dq[j] = qT[c];
            sq += h.c[j].slope * dq[j];
            pm = pm + h.c[j].V() * dq[j];
         }
         h.delta += h.grad * (-h.n.Dot(a) + sq);
         const V3 rel = pm - a;
         for (int j = 0; j < h.np; j++)
            h.pk[j].d += h.pk[j].n.Dot(rel);
         if (h.one.s != 0.0)
            h.one.d += h.one.n.Dot(rel);
         for (int j = 0; j < h.npat; j++)
            h.pat[j].d += h.pat[j].grad * h.pat[j].n.Dot(rel);
         for (int j = 0; j < h.npc; j++)
            if (h.pd[j].d != -1.0)   // (-1: no data)
               h.pd[j].d += h.pd[j].n.Dot(rel);
      }
      // a contact's start probe: a frozen member's frame as taken at the point's start (the state now), else the probe (BeginAttempt and the parts' rows take it)
      void ProbeStartOf(const int k, Hit &h) const
      {
         if (eventMode && k < (int)evFz.size() && evFz[(size_t)k].on)
            h = evFz[(size_t)k].H;
         else
            Probe(item[k], ball, h, false);
      }
      // hit_event F2: freeze member k at the state now (a point's start), only while it presses (an open contact's probe has no pressed patches or pieces: it is probed live
      // until it presses). live: item k's probe at the state now (EvJudge's SlowForces, the same positions: one geometry read per contact per point), its step-start entries
      // left out (as Probe). VPX_HIT_FROZEN_CHECK: the frozen slopes against central differences of the live probe (ball a's centre along x, y, z, each column's coordinate,
      // +-1e-7), relative to the larger of the slope and 1e-3
      void Freeze(const int k, const Hit &live)
      {
         if ((int)evFz.size() < ni)
            evFz.resize((size_t)ni);
         EvFrozen &fz = evFz[(size_t)k];
         const Item &it = item[k];
         fz.on = false;
         fz.H = live;
         fz.H.ne = 0;
         if (fz.H.delta <= 0.0)
            return;
         fz.on = true;
         fz.cA = ball[it.a].c;
         fz.cB = it.b >= 0 ? ball[it.b].c : V3();
         if (!FrozenCheckOn())
            return;
         touchStats.hitFreezeChecks++;
         const double e = 1e-7;
         std::vector<Ball> bp, bmn;
         for (int i = 0; i < nb; i++)
         {
            bp.push_back(ball[i]);
            bmn.push_back(ball[i]);
         }
         double worst = 0.0;
         const auto cmp = [&](const Hit &hp, const Hit &hm, const double an) {
            const double dp = hp.delta, dm = hm.delta;
            const double fd = (dp - dm) / (2.0 * e);
            worst = std::max(worst, std::fabs(fd - an) / std::max(std::fabs(an), 1e-3));
         };
         for (int i = 0; i < 3; i++)
         {
            V3 u;
            (i == 0 ? u.x : i == 1 ? u.y : u.z) = e;
            bp[(size_t)it.a].c = ball[it.a].c + u;
            bmn[(size_t)it.a].c = ball[it.a].c - u;
            Hit hp, hm;
            Probe(it, bp.data(), hp, false);
            Probe(it, bmn.data(), hm, false);
            bp[(size_t)it.a].c = ball[it.a].c;
            bmn[(size_t)it.a].c = ball[it.a].c;
            const double nI = i == 0 ? fz.H.n.x : i == 1 ? fz.H.n.y : fz.H.n.z;
            cmp(hp, hm, -fz.H.grad * nI);
         }
         if (fz.H.nc > 0)
         {
            const Shape *const sh = shape[it.s];
            const int c0 = coordOff[sh->part];
            std::vector<double> qp((size_t)nCoord, 0.0);
            for (int j = 0; j < fz.H.nc; j++)
            {
               Hit hp, hm;
               const size_t cj = (size_t)(c0 + fz.H.c[j].coord);
               qp[cj] = e;
               sh->trial = qp.data() + c0;
               Probe(it, ball, hp, false);
               qp[cj] = -e;
               Probe(it, ball, hm, false);
               sh->trial = nullptr;
               qp[cj] = 0.0;
               cmp(hp, hm, fz.H.grad * fz.H.c[j].slope);
            }
         }
         evWorstFd = std::max(evWorstFd, worst);
      }
      // hit_law_end (HitCostDesign E1): member k (touching; a ball on a surface or part) at the state now, hp its probe there, L its law, dDot its closing speed: opening and
      // its law's normal force F(d) + c(d) grad dDot at 0 or less (the solve's clamp max(0, fe + fd): the law has let go; from here its force stays 0 to depth 0, T4), it goes
      // open. What its springs hold is booked as the law's loss (squash: normal loss; shear and rolling springs: slip and rolling loss, the friction limit mu N being 0), and
      // its stretch and memory cleared. Energy() drops by exactly the booked loss (it counts touching items only). True: opened
      bool LawEnd(const int k, const Item &L, const Hit &hp, const double dDot)
      {
         const double d = hp.delta, rate = hp.grad * dDot;
         if (d <= 0.0 || rate >= 0.0 || L.F(d) + L.RateC(d) * rate > 0.0)
            return false;
         LawOpen(k);
         touchStats.hitLawEnds++;
         return true;
      }
      // hit_law_end, local_hit: item k opens by its law's own separation at the state now (LawEnd above; LocalHit's end): what its springs hold is booked as the law's loss,
      // its stretch and memory cleared
      void LawOpen(const int k)
      {
         Item &it = item[k];
         Hit hz;
         Probe(it, ball, hz, false);   // (as Energy reads it)
         books.normalLossJ += it.Energy(hz);
         books.slipJ += it.ShearE(hz.delta);
         if (set.rollModel == 1)
            books.rollJ += it.RollE(hz.delta);
         it.touching = false;
         it.lasting = false;
         it.xi = V3();
         it.sm = RubberContact::SlipMem();
         it.ra = RubberContact::RollAngle();
         for (ContactList::Entry &c : it.cl)   // (contact identity 2b-3: the contacts' springs, booked above, let go)
            ContactList::Release(c);
         lawSt[k] = 0;   // (reads piece 1: the step's kept law read: the item opened)
      }
      // hit_event F3, F4: each member judged at the state now (SlowForces' steady forces, the lasting test of 2.4 / 2.8); a member landed in this point (2) is a hit, not judged.
      // True: every member is open or lasting (the event ends)
      bool EvJudge()
      {
         for (int p = 0; p < np; p++)
         {
            paDone[p] = 0;
            paDoneS[p] = 0;
         }
         CycleListsNow();   // (entries_one_place: the judging start's lists, this cycle's)
         CarryDrop(3);   // (s8d: the judging start reads its own; a carried end state not taken here is counted)
         SlowForces(true);
         bool end = true;
         for (int k = 0; k < ni && k < (int)evMem.size(); k++)
         {
            if (evMem[(size_t)k] == 0)
               continue;
            Item &it = item[k];
            if (evMem[(size_t)k] == 2)
            {
               evMem[(size_t)k] = 1;
               it.lasting = false;
               end = false;
               continue;
            }
            const Hit &hp = hNow[k];
            if (hp.delta <= 0.0)   // open
            {
               it.lasting = false;
               continue;
            }
            Item L;
            int nq = 0;
            double dDot = 0.0, eV = 0.0, eU = 0.0;
            ItemNow(k, hp, L, nq, dDot);
            if (set.hitLawEnd && it.b < 0 && it.touching && LawEnd(k, L, hp, dDot))   // E1: the law's own separation: open
               continue;
            it.lasting = LastingTest(it, k, hp, nq, L, hp.delta, dDot, hp.n, eV, eU);
            if (!it.lasting)
               end = false;
         }
         return end;
      }
      // hit_event F2, F3 (design 3.11; paper p15j event()): the hit stepped through. Members: every contact closed now and the touches the step ended on (evNew); none: a
      // closed contact carried as a hit at a step's start. Points tc / hitPoints long (tc at the touch's closing speed; carried: the shortest over its hit members at
      // |closing speed|), each a Step of the whole group with no step choice (no touch prediction, stops by today's search), each member in its frame frozen at its freeze
      // (FrozenShift), a touch inside a point landed on it (Step) and joined; after each point every member judged (EvJudge); the event ends when every member is open or
      // lasting, or with the cycle (a hit still closed is carried into the next cycle's first step: an event again)
      template <class CapStep, class AfterStep>
      bool EventRun(const double dt, double &done, int &guard, const CapStep &capStep, const AfterStep &afterStep)
      {
         const bool carried = evNew.empty();
         const double t0 = done;
         const long evals0 = evalCount, rounds0 = books.rounds;   // (HitCostDesign counters: Evals and accepted Newton rounds in this event's points)
         touchStats.hitEvents += carried ? 0 : 1;
         touchStats.hitCarried += carried ? 1 : 0;
         evMem.assign((size_t)ni, 0);
         evFz.assign((size_t)ni, EvFrozen());
         evWorstLive = evWorstFd = 0.0;
         evWorstK = -1;
         evWorstMove = V3();
         double tc = std::numeric_limits<double>::infinity();
         double tcKb = 0.0, tcM = 0.0, tcV = 0.0;   // (VPX_HIT_TRACE: the member that set tc, its bend, the mass it meets, its closing speed)
         const auto takeTc = [&](const double kH, const double kb, const double m, const double v) {
            const double t = HitTc(kH, kb, m, v);
            if (t < tc)
            {
               tc = t;
               tcKb = kb;
               tcM = m;
               tcV = v;
            }
         };
         std::vector<char> hitStart((size_t)ni, 0);   // (a new touch, or a closed contact carried as a hit: not judged at the start)
         for (const EvTouch &t : evNew)
            if (t.k < ni)
            {
               evMem[(size_t)t.k] = 1;
               hitStart[(size_t)t.k] = 1;
               item[t.k].lasting = false;
               takeTc(law[t.k].kH, law[t.k].kb, t.mRed, std::fabs(t.v));
            }
         for (int k = 0; k < ni; k++)
            if (item[k].touching)
            {
               const bool hitNow = !item[k].lasting && evMem[(size_t)k] == 0;
               evMem[(size_t)k] = 1;
               hitStart[(size_t)k] = hitStart[(size_t)k] || hitNow ? 1 : 0;
               if (carried && hitNow)
               {
                  Hit hp;
                  Probe(item[k], ball, hp, false);
                  Item L;
                  int nq = 0;
                  double dDot = 0.0;
                  ItemNow(k, hp, L, nq, dDot);
                  takeTc(L.kH, L.kb, L.mRed, std::fabs(dDot));
               }
            }
         const int newK = carried ? -1 : evNew[0].k;
         evNew.clear();
         {   // (p15j: the members not new and not a hit are judged again at the event's start; a hit or a new touch is not)
            const std::vector<char> keep(evMem);
            for (int k = 0; k < ni; k++)
               if (evMem[(size_t)k] && hitStart[(size_t)k])
                  evMem[(size_t)k] = 2;
            EvJudge();
            evMem = keep;
         }
         double hp = std::isfinite(tc) ? tc / std::max(set.hitPoints, 1) : set.hMax;
         hp = std::max(hp, 1e-7);
         int pts = 0, landed = 0, joined = 0, members = 0;
         struct Off { bool &f; explicit Off(bool &b) : f(b) { f = true; } ~Off() { f = false; } } evOff(eventMode);
         while (done < dt - 1e-12)
         {
            for (int k = 0; k < ni && k < (int)evMem.size(); k++)   // F2 (CHANGED 2026-12-02): each member's frame re-taken at the point's start from EvJudge's probe here
               if (evMem[(size_t)k])
                  Freeze(k, hNow[k]);
            evPoint = pts + 1;
            diag = StepDiag();
            diag.rule = 20;   // (VPX_STEP_RULE: an event point; item: the touch that started it, -1 carried)
            diag.item = newK;
            const double h = capStep(std::min(hp, dt - done));
            evLanded.clear();
            cycDone = done;   // (the far test's t_s)
            const double taken = Step(h);
            if (books.failed || taken <= 0.0 || ++guard > 3000)
            {
               overWhy = books.failed ? 'F' : taken <= 0.0 ? 'Z' : 'G';
               evPoint = 0;
               return false;
            }
            done += taken;
            afterStep();
            pts++;
            if ((int)evMem.size() < ni)   // (an item joined in the cycle)
               evMem.resize((size_t)ni, 0);
            for (const int k : evLanded)
               if (k < ni && evMem[(size_t)k] == 0)
               {
                  evMem[(size_t)k] = 2;
                  landed++;
               }
            for (int k = 0; k < ni; k++)
               if (item[k].touching && evMem[(size_t)k] == 0)   // (closed in the point with no landing: joins as a hit)
               {
                  evMem[(size_t)k] = 2;
                  joined++;
               }
            int m = 0;
            for (int k = 0; k < ni; k++)
               m += evMem[(size_t)k] ? 1 : 0;
            members = std::max(members, m);
            if (EvJudge())
               break;
         }
         evPoint = 0;
         TouchStats &ts = touchStats;
         ts.hitPoints += pts;
         ts.hitEvals += evalCount - evals0;
         ts.hitRounds += books.rounds - rounds0;
         ts.hitLanded += landed;
         ts.hitJoined += joined;
         ts.hitMembersMax = std::max(ts.hitMembersMax, (long)members);
         ts.hitPointsMax = std::max(ts.hitPointsMax, (long)pts);
         ts.hitBallsMax = std::max(ts.hitBallsMax, (long)nb);
         ts.hitPartsMax = std::max(ts.hitPartsMax, (long)np);
         ts.hitLiveMax = std::max(ts.hitLiveMax, evWorstLive);
         ts.hitFdMax = std::max(ts.hitFdMax, evWorstFd);
         if (FILE *const f = HitTraceFile())
            fprintf(f, "%u,%.3f,%s,%d,%d,%d,%d,%d,%.3f,%.4f,%d,%d,%.6g,%d,%.6g,%.3g,%.3f,%.6g,%.6g,%.6g\n", phaseMs, t0 * 1e6, carried ? "carried" : "touch", newK, members, pts, nb, np, (done - t0) * 1e6, hp * 1e6,
                    landed, joined, evWorstLive * 1e6, evWorstK, evWorstMove.Length() * 1e6, evWorstFd,
                    std::isfinite(tc) ? tc * 1e6 : -1.0, tcKb, tcM * 1e3, tcV);
         return true;
      }
      // local_hit (HitDesign 2, 4): item k's read hp (at the state now) is a static surface read as ONE flat face: no part, union, peaks, columns, bend or turn, the ball's own
      // radius (a flat face's Hertz radius); pressed, a static mesh's ONE face with the read's normal its own; open, no pieces. The read alone cannot
      // see the faces the ball presses next (open: none listed; pressed: none past its face): LocalHit then asks the shape (Shape::OnePlane, build 2) once the reach is known
      bool LhFlat(const Item &it, const Hit &hp) const
      {
         if (it.b >= 0 || it.s < 0 || shape[it.s] == nullptr || shape[it.s]->part >= 0)
            return false;
         const double R = ball[it.a].R;
         if (hp.nc != 0 || hp.np != 0 || hp.grad != 1.0 || hp.curvDist != 0.0 || hp.kb != 0.0 || hp.ktb != 0.0 || !(std::fabs(hp.reff - R) <= 1e-12 * R))
            return false;
         if (hp.npat == 0)
            return true;
         if (hp.npat != 1 || hp.npc != 1 || hp.pc[0] < 0 || hp.pd[0].g.kind != 3 || hp.pat[0].pn != 1)
            return false;
         const RubberContact::PieceGeo &g = hp.pd[0].g;
         const V3 nf = (g.b - g.a).Cross(g.c - g.a);
         const double ln = nf.Length();
         return ln > 0.0 && std::fabs(nf.Dot(hp.n)) >= (1.0 - 1e-9) * ln;
      }
      // local_hit: the local state s written to the group: ball 0's centre (adds: the local additions since the last write), velocity, spin, its next first guess from the
      // step's acceleration; each contact pressed on its held plane touching with its stretch, tilt and twist (a touch that starts takes its law, as Accept), else open with
      // nothing stored; no piece memory (one face: the stretch is the item's own)
      void LhWrite(const LhSolve &S, const int *ks, const double *s, const int adds, const int bi = 0)   // (build 4: bi the ball, ks[c] < 0 a contact not in this group)
      {
         Ball &B = ball[bi];
         B.c = V3(s[0], s[1], s[2]);
         B.adds += adds;
         if (B.finderQ != nullptr && acceptedAt != nullptr)
            acceptedAt(B.finderQ, B.c);
         B.v = V3(s[3], s[4], s[5]);
         B.w = V3(s[6], s[7], s[8]);
         aLast[bi] = V3(S.acc[0], S.acc[1], S.acc[2]);
         alphaLast[bi] = V3(S.acc[3], S.acc[4], S.acc[5]);
         for (int c = 0; c < S.nc; c++)
         {
            if (ks[c] < 0)
               continue;
            Item &it = item[ks[c]];
            const double *x = s + 9 + 7 * c;
            if (S.Depth(c, s) > 0.0)
            {
               if (!it.touching)
               {
                  Hit hp;
                  Probe(it, ball, hp, false);
                  TakeLaw(it, hp);
                  it.lasting = false;
               }
               it.touching = true;
               it.xi = V3(x[0], x[1], x[2]);
               it.ra.th = V3(x[3], x[4], x[5]);
               it.ra.tw = x[6];
            }
            else
            {
               it.touching = false;
               it.lasting = false;
               it.xi = V3();
               it.ra = RubberContact::RollAngle();
            }
            it.sm = RubberContact::SlipMem();   // (friction_edge: no record from the local state)
         }
         stamp++;
         lastBump = 0;   // (s8d: a local hit wrote its balls: a carried end state is stale)
      }
      // local_hit (HitDesign 2-5): the hit stepped as its own problem instead of event points (EventRun). Taken when the group is one ball (no part, field, held or ball force,
      // brake or pair form) on the static law roll_model 1 / damping_integral / rolling_patch, and every contact closed now or touched now (evNew) is a static surface read as
      // ONE flat face (LhFlat) with the paper's law (no layer, no bend) and no zero or piece memory; every other surface the ball can reach within local_hit_hold contact times
      // joins with its gap (flat, else the hit is left to the event points). The hit set: the touches now and the closed contacts not lasting; a contact that closes inside the
      // hit joins it. Step: tc / local_hit_steps, tc the shortest over the hit set (HitTc at the closing speed the contact's normal energy gives, sqrt(dDot^2 + 2 V(d) / mRed),
      // a carried hit's own impact speed). Ends: (a) every contact of the hit set opens by its law (LhSolve::Opening): each still overlapped opens there (LawOpen: its stored
      // energy booked as the law's loss); (b) local_hit_hold contact times with no separation: the state handed to the lasting path as it is, the cycle's later hits on event
      // points (lhHanded); (c) build 4 (HitDesign 5, the carry): the next step would pass the cycle's end: the state at the last grid point is written (the ball starts the next
      // cycle that much behind, LhCarry::lag), the local problem saved per ball (LhCarry) and the cycle covered; the next cycle resumes it first (LhCarryIn, cr), on the same grid
      // with the same depth history and modes. A ball the owner gives no key is cut at the cycle's end as before (lhCut). Each step's losses go to the book (LhSolve::Losses).
      // A touch that starts or ends inside the hit is written with the state at that step's end and reported (afterStep: the script's hit, R5). The last write of an ended hit is
      // judged as an event's end (EvJudge: the lasting flags, hit_law_end); a carried one is not (it goes on). cr: a resumed hit (LhCarryIn has checked it and found its contacts,
      // lhKs). Returns 1: taken (time advanced), 0: left to the event points (nothing changed), -1: the cycle lost (the step guard)
      template <class AfterStep>
      int LocalHit(const double dt, double &done, int &guard, const AfterStep &afterStep, const int kind, LhCarry *const cr = nullptr)
      {
         TouchStats &ts = touchStats;
         const auto leave = [&ts](long &why) {
            why++;
            ts.lhLeft++;
            return 0;
         };
         if (cr == nullptr)
         {
            if (lhHanded)
               return leave(ts.lhLeftHanded);
            if (!LhGroupOk(0))
               return leave(ts.lhLeftGroup);
         }
         Ball &B = ball[0];
         static const bool chk = getenv("VPX_GROUP_STATS") != nullptr;   // (the book check: two Energy() reads per hit, outside the timed part)
         uint64_t ph[TouchStats::lpN] = {}, tq = __rdtsc();   // (build 3: this hit's phases, TouchStats lhPh)
         const auto lap = [&ph, &tq](const int p) { const uint64_t t = __rdtsc(); ph[p] += t - tq; tq = t; };
         const double eChk0 = chk ? Energy() + books.Losses() - books.driveJ : 0.0;
         lap(TouchStats::lpCheck0);
         const auto t0 = std::chrono::steady_clock::now();
         const double done0 = done;   // (build 4: a hit left before anything is written leaves done as it was)
         LhSolve &S = lhS;
         constexpr int kC = LhSolve::kC;
         int ks[kC];
         bool hitC[kC], prevOn[kC];
         double s[LhSolve::kS] = {}, y[LhSolve::kS] = {}, dprev[kC] = {}, d0s[kC] = {};
         double h = 0.0, tHold = 0.0, hPrev = 0.0, tl = 0.0, tLoc = done;   // (tLoc: the local time from the cycle's start; a resumed hit starts lag behind it)
         bool hasPrev = false;
         if (cr == nullptr)
         {
            S.nc = 0;
            S.m = B.m;
            S.I = B.I();
            S.R = B.R;
            S.g[0] = set.g.x;
            S.g[1] = set.g.y;
            S.g[2] = set.g.z;
            S.X0[0] = B.c.x;
            S.X0[1] = B.c.y;
            S.X0[2] = B.c.z;
            lhNew.assign((size_t)ni, 0);
            for (const EvTouch &t : evNew)
               if (t.k >= 0 && t.k < ni)
                  lhNew[(size_t)t.k] = 1;
            double tc = std::numeric_limits<double>::infinity();
            lhNearK.clear();
            lhNearD.clear();
            const auto add = [&](const int k, const Hit &hp, const bool hit) {   // contact c: item k's law now, its plane from hp
               const int c = S.nc++;
               Item &L = lhL[c];
               int nq = 0;
               double dDot = 0.0;
               ItemNow(k, hp, L, nq, dDot);
               ks[c] = k;
               hitC[c] = hit;
               prevOn[c] = hp.delta > 0.0;
               S.n[c][0] = hp.n.x;
               S.n[c][1] = hp.n.y;
               S.n[c][2] = hp.n.z;
               S.dA[c] = hp.delta;
               if (hit)
               {
                  const double vE = std::sqrt(dDot * dDot + (hp.delta > 0.0 ? 2.0 * L.V(hp.delta) / L.mRed : 0.0));
                  tc = std::min(tc, HitTc(L.kH, 0.0, L.mRed, vE));
               }
               return L.cL <= 0.0 && L.kb <= 0.0 && L.ktb <= 0.0 && L.kH > 0.0;   // (the paper's law: Hertz, no layer, no bend)
            };
            for (int k = 0; k < ni; k++)
            {
               const Item &it = item[k];
               Hit hp;
               Probe(it, ball, hp, false);
               if (!it.touching && !lhNew[(size_t)k])
               {
                  if (LhFlat(it, hp))
                     lhNearK.push_back(k);
                  else
                     lhNearK.push_back(-1 - k);
                  lhNearD.push_back(hp.delta);
                  continue;
               }
               if (!LhFlat(it, hp))
                  return leave(ts.lhLeftShape);
               if (S.nc >= kC)
                  return leave(ts.lhLeftMany);
               if (!add(k, hp, lhNew[(size_t)k] || !it.lasting))
                  return leave(ts.lhLeftLaw);
            }
            lap(TouchStats::lpProbe);
            if (!std::isfinite(tc) || !(tc > 0.0))
               return leave(ts.lhLeftGroup);
            h = tc / std::max(set.localHitSteps, 1.0);
            tHold = set.localHitHold * tc;
            hPrev = h;
            const double tReach = std::min(tHold, dt - done);   // (build 3: over the hold or to the cycle's end, whichever is first; a carried hit's next cycle is checked at its resume)
            const double reach = (B.v.Length() + set.g.Length() * tReach) * tReach;   // (how far the ball can go toward a surface over the hit: its speed and gravity's)
            for (size_t j = 0; j < lhNearK.size(); j++)
            {
               if (lhNearD[j] <= -reach)
                  continue;
               if (lhNearK[j] < 0)
                  return leave(ts.lhLeftNear);
               if (S.nc >= kC)
                  return leave(ts.lhLeftMany);
               Hit hp;
               Probe(item[lhNearK[j]], ball, hp, false);
               if (!add(lhNearK[j], hp, false))
                  return leave(ts.lhLeftLaw);
            }
            lap(TouchStats::lpNear);
            for (int c = 0; c < S.nc; c++)   // build 2: each contact's faces the ball can press over the hold are ONE plane, its held one (Shape::OnePlane); else the event points
               if (!shape[item[ks[c]].s]->OnePlane(B.c, B.R, reach, V3(S.n[c][0], S.n[c][1], S.n[c][2])))
                  return leave(ts.lhLeftPlane);
            lap(TouchStats::lpPlane);
            s[0] = B.c.x;
            s[1] = B.c.y;
            s[2] = B.c.z;
            s[3] = B.v.x;
            s[4] = B.v.y;
            s[5] = B.v.z;
            s[6] = B.w.x;
            s[7] = B.w.y;
            s[8] = B.w.z;
            for (int c = 0; c < S.nc; c++)
            {
               S.L[c] = lhL[c];   // (the law's values: plain data)
               S.rollOn[c] = lhL[c].tanDelta > 0.0 || lhL[c].rollingMu > 0.0;   // (Eval: rolling resistance acts with a loss tangent or a floor)
               for (int k = 0; k < 3; k++)
                  S.md[c][k] = LhSolve::Mode();
               const Item &it = item[ks[c]];
               double *x = s + 9 + 7 * c;
               if (it.touching)
               {
                  x[0] = it.xi.x;
                  x[1] = it.xi.y;
                  x[2] = it.xi.z;
                  x[3] = it.ra.th.x;
                  x[4] = it.ra.th.y;
                  x[5] = it.ra.th.z;
                  x[6] = it.ra.tw;
               }
            }
            S.Begin();
         }
         else   // build 4: the carried hit, as it was at the last grid point (LhCarryIn checked the group, the surfaces in reach and the planes; lhKs its contacts' items)
         {
            cr->Into(S);
            for (int c = 0; c < S.nc; c++)
            {
               ks[c] = lhKs[c];
               hitC[c] = cr->hitC[c];
               prevOn[c] = cr->prevOn[c];
               dprev[c] = cr->dprev[c];
            }
            std::memcpy(s, cr->s, sizeof(double) * (size_t)(9 + 7 * S.nc));
            h = cr->h;
            tHold = cr->tHold;
            hPrev = cr->hPrev;
            hasPrev = cr->hasPrev;
            tl = cr->tl;
            tLoc = -cr->lag;
            lap(TouchStats::lpProbe);
         }
         S.redo = 0;
         bool wrOn[kC];   // (build 3: each contact touching as last written to the engine: the loop reads no engine data)
         for (int c = 0; c < S.nc; c++)
            wrOn[c] = item[ks[c]].touching;
         const bool canCarry = B.key != nullptr;   // (build 4: a ball with no key is cut at the cycle's end, as build 3)
         static const bool impOn = ImpOn();   // (test tooling: each contact's impulse summed in plain data, given to the books at the end)
         double impF[kC][6] = {}, impG = 0.0;
         const int ns = 9 + 7 * S.nc;
         int why = 0, adds = 0;
         bool wrote = false;
         long steps = 0, rounds = 0;
         for (int k = 0; k < 4; k++)
            S.tk[k] = 0;
         S.dIts = 0;
         double lN = 0.0, lS = 0.0, lD = 0.0, lR = 0.0, lT = 0.0, riseMax = -1e30;   // (the hit's losses by kind and largest step rise, to the books at each write)
         const auto toBooks = [&]() {
            books.normalLossJ += lN;
            books.slipJ += lS;
            books.shearDampJ += lD;
            books.rollJ += lR;
            books.twistJ += lT;
            lN = lS = lD = lR = lT = 0.0;
            ts.lhRiseMax = std::max(ts.lhRiseMax, riseMax);
         };
         lap(TouchStats::lpCopy);
         while (true)
         {
            if (canCarry)
            {
               if (tLoc + h > dt + 1e-12)   // (build 4: the next step would pass the cycle's end: carried, the grid kept)
               {
                  why = 3;
                  break;
               }
               S.h = h;
            }
            else
            {
               const double left = dt - done;
               S.h = h < left - 1e-12 ? h : left;   // (no key: the last step cut at the cycle's end)
            }
            lap(TouchStats::lpLoop);
            const int r = S.Step(s, y, dprev, hPrev, hasPrev, d0s);
            lap(TouchStats::lpStep);
            if (r < 0)
            {
               if (!wrote && cr == nullptr)   // (nothing written: the event points take the hit from its start; build 4: done as it was)
               {
                  done = done0;
                  return leave(ts.lhLeftFail);
               }
               ts.lhFailLate++;
               why = 4;
               break;
            }
            S.Losses(s, y, lN, lS, lD, lR, lT);
            if (impOn)
            {
               for (int c = 0; c < S.nc; c++)
               {
                  double f[6];
                  S.ContactImp(c, f);
                  for (int k = 0; k < 6; k++)
                     impF[c][k] += f[k] * S.h;
               }
               impG += S.h;
            }
            riseMax = std::max(riseMax, S.rise);
            hPrev = S.h;
            hasPrev = true;
            for (int c = 0; c < S.nc; c++)
               dprev[c] = d0s[c];
            std::memcpy(s, y, sizeof(double) * (size_t)ns);
            tLoc += S.h;
            done = canCarry ? tLoc : done + S.h;
            tl += S.h;
            steps++;
            rounds += r;
            adds++;
            if (++guard > 3000)
            {
               toBooks();
               LhWrite(S, ks, s, adds);
               LhImp(S, ks, impF, impG, 0);
               evNew.clear();
               overWhy = 'G';
               return -1;
            }
            bool flip = false, sep = true;
            for (int c = 0; c < S.nc; c++)
            {
               const bool on = S.Depth(c, s) > 0.0;
               if (on && !prevOn[c])   // (a contact that closes inside the hit is a hit)
                  hitC[c] = true;
               prevOn[c] = on;
               flip = flip || on != wrOn[c];
               if (hitC[c] && !S.Opening(c, s))
                  sep = false;
            }
            if (sep)
            {
               why = 1;
               break;
            }
            if (!canCarry && done >= dt - 1e-12)
            {
               why = 3;
               break;
            }
            if (tl >= tHold * (1.0 - 1e-12))
            {
               why = 2;
               break;
            }
            if (flip)   // (a touch that starts or ends: written and reported now, R5)
            {
               lap(TouchStats::lpLoop);
               toBooks();
               LhWrite(S, ks, s, adds);
               for (int c = 0; c < S.nc; c++)
                  wrOn[c] = S.Depth(c, s) > 0.0;
               adds = 0;
               if (!wrote)
                  evNew.clear();
               wrote = true;
               ts.lhReports++;
               afterStep();
               lap(TouchStats::lpReport);
            }
         }
         lap(TouchStats::lpLoop);
         toBooks();
         LhWrite(S, ks, s, adds);
         LhImp(S, ks, impF, impG, 0);
         evNew.clear();
         lhLastSaved = nullptr;
         if (why == 1)
         {
            ts.lhSep++;
            for (int c = 0; c < S.nc; c++)
               if (hitC[c] && item[ks[c]].touching)
                  LawOpen(ks[c]);   // (its law has let go: open, its stored energy the law's loss)
         }
         else if (why == 2 || why == 4)
         {
            lhHanded = true;
            ts.lhHand += why == 2 ? 1 : 0;
         }
         else if (canCarry)   // build 4: carried into the next cycle (LhCarry), the cycle covered
         {
            std::vector<LhCarry> &st = LhStore();
            st.emplace_back();
            LhCarry &k = st.back();
            k.From(S);
            k.ball = B.key;
            k.cycle = LhCycle();
            k.kind = kind;
            for (int c = 0; c < S.nc; c++)
            {
               k.key[c] = shape[item[ks[c]].s]->Key();
               k.dprev[c] = dprev[c];
               k.hitC[c] = hitC[c];
               k.prevOn[c] = prevOn[c];
            }
            std::memcpy(k.s, s, sizeof(double) * (size_t)ns);
            k.h = h;
            k.hPrev = hPrev;
            k.hasPrev = hasPrev;
            k.tHold = tHold;
            k.tl = tl;
            k.lag = dt - tLoc;
            k.c = B.c;
            k.v = B.v;
            k.w = B.w;
            k.us = cr != nullptr ? cr->us : 0.0;
            k.steps = (cr != nullptr ? cr->steps : 0) + steps;
            lhLastSaved = &k;
            done = dt;
            ts.lhSaved++;
         }
         else
            ts.lhCut++;
         lap(TouchStats::lpWrite);
         if (lhLastSaved == nullptr)
         {
            evMem.assign((size_t)ni, 0);   // (judged as an event's end: the lasting flags of what still touches)
            for (int k = 0; k < ni; k++)
               evMem[(size_t)k] = item[k].touching ? 1 : 0;
            EvJudge();
         }
         lap(TouchStats::lpJudge);
         afterStep();
         lap(TouchStats::lpAfter);
         LhLog(S, ks, hitC, cr != nullptr ? "resume" : "new", why);
         ts.lhTaken += cr == nullptr ? 1 : 0;
         ts.lhSteps += steps;
         lhLastSteps = steps;
         ts.lhRounds += rounds;
         ts.lhRiseRedo += S.redo;
         const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
         ts.lhUs += us;
         ts.lhUsMax = std::max(ts.lhUsMax, us);
         if (chk)
         {
            const double e = Energy() + books.Losses() - books.driveJ - eChk0;
            ts.lhBookAbs = std::max(ts.lhBookAbs, std::fabs(e));
            ts.lhBookGain = std::max(ts.lhBookGain, e);
            ts.lhBookOver += std::fabs(e) > 1e-6 ? 1 : 0;
         }
         lap(TouchStats::lpCheck1);
         ph[TouchStats::lpSolveR] = S.tk[0];   // (inside lpStep)
         ph[TouchStats::lpDepth] = S.tk[1];
         ph[TouchStats::lpFinish] = S.tk[2];
         ph[TouchStats::lpEnergy] = S.tk[3];
         for (int p = 0; p < TouchStats::lpN; p++)
            ts.lhPh[kind][p] += ph[p];
         ts.lhPhHits[kind] += cr == nullptr ? 1 : 0;
         ts.lhPhSteps[kind] += steps;
         ts.lhPhRounds[kind] += rounds;
         ts.lhPhIts[kind] += S.dIts;
         return 1;
      }
      // local_hit: the group allows a local hit for ball bi (one ball: no part, field, held or ball force, brake or pair form, the static law's settings)
      bool LhGroupOk(const int bi) const
      {
         if (nb != 1 || np != 0 || nform > 0 || set.rollModel != 1 || !set.dampingIntegral || !set.rollingPatch)
            return false;
         const Ball &B = ball[bi];
         return !(B.held || (nf > 0 && B.fieldScale != 0.0) || (nbf > 0 && B.forceScale != 0.0) || B.brakeRate > 0.0 || B.fExt.Dot(B.fExt) > 0.0);
      }
      // local_hit build 4, test tooling (VPX_TEST_IMPULSES): the hit's impulses since the last call, by contact (its shape's name, as ImpAccept) and gravity's, into the books
      void LhImp(const LhSolve &S, const int *ks, double (*impF)[6], double &impG, const int bi)
      {
         if (!ImpOn())
            return;
         for (int c = 0; c < S.nc; c++)
         {
            if (ks[c] >= 0)
            {
               const Item &it = item[ks[c]];
               std::string name;
               if (shape[it.s] != nullptr)
                  name = shape[it.s]->Name();
               if (name.empty())
                  name = "shape" + std::to_string(it.s);
               ImpAdd(bi, name, V3(impF[c][0], impF[c][1], impF[c][2]), V3(impF[c][3], impF[c][4], impF[c][5]));
            }
            for (int k = 0; k < 6; k++)
               impF[c][k] = 0.0;
         }
         ImpAdd(bi, "gravity", V3(S.g[0], S.g[1], S.g[2]) * (S.m * impG), V3());
         impG = 0.0;
      }
      // local_hit build 4, diagnostic (VPX_LOCALHIT_LOG=<csv>, read once): one row per local hit's part (new, resume, back) and contact it struck: the table time (ms), how the
      // part ended (1 separation, 2 hold, 3 carried or cut, 4 failed, 0 handed back), the surface's name
      static FILE *LhLogFile()
      {
         static FILE *const f = []() -> FILE * {
            const char *const e = getenv("VPX_LOCALHIT_LOG");
            FILE *const o = e != nullptr && *e ? fopen(e, "w") : nullptr;
            if (o != nullptr)
               fprintf(o, "t_ms,part,why,surface\n");
            return o;
         }();
         return f;
      }
      void LhLog(const LhSolve &S, const int *ks, const bool *hitC, const char *const part, const int why)
      {
         FILE *const f = LhLogFile();
         if (f == nullptr)
            return;
         for (int c = 0; c < S.nc; c++)
            if (hitC[c] && ks[c] >= 0)
               fprintf(f, "%u,%s,%d,%s\n", phaseMs, part, why, shape[item[ks[c]].s] != nullptr ? shape[item[ks[c]].s]->Name().c_str() : "?");
         fflush(f);
      }
      // local_hit build 4 (HitDesign 5): the carried hits of this group's balls, at the cycle's start, before anything steps them. A carry holds when it was saved in the cycle
      // before and the ball starts where it was written, under the same gravity (else dropped: lhStale; the ball goes on from its written state, the event points' as any).
      // Resumed (LocalHit, cr) when the group is that ball alone and holds nothing that is not in the local problem: each held contact's surface found in the group, no other
      // surface of the group within the reach over the hit's time left (min(hold left, this cycle + lag)), each held contact's faces one plane over that reach. Else handed back
      // to the event points (LhHandBack). Returns -1: the cycle lost (the step guard)
      template <class AfterStep>
      int LhCarryIn(const double dt, double &done, int &guard, const AfterStep &afterStep)
      {
         std::vector<LhCarry> &st = LhStore();
         TouchStats &ts = touchStats;
         constexpr int kC = LhSolve::kC;
         for (int bi = 0; bi < nb; bi++)
         {
            const void *const key = ball[bi].key;
            size_t j = 0;
            while (key != nullptr && j < st.size() && st[j].ball != key)
               j++;
            if (key == nullptr || j == st.size())
               continue;
            LhCarry cr = st[j];
            st[j] = st.back();
            st.pop_back();
            const Ball &B = ball[bi];
            const auto same = [](const V3 &a, const V3 &b) { return a.x == b.x && a.y == b.y && a.z == b.z; };
            if (cr.cycle != LhCycle() - 1 || !same(B.c, cr.c) || !same(B.v, cr.v) || !same(B.w, cr.w) || !(set.g.x == cr.g[0] && set.g.y == cr.g[1] && set.g.z == cr.g[2]))
            {
               ts.lhStale++;
               continue;
            }
            int ks[kC];
            bool found = true;
            for (int c = 0; c < cr.nc; c++)
            {
               ks[c] = -1;
               for (int k = 0; k < ni && ks[c] < 0; k++)
               {
                  const Item &it = item[k];
                  if (it.a == bi && it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && shape[it.s]->Key() == cr.key[c])
                     ks[c] = k;
               }
               found = found && ks[c] >= 0;
            }
            long *back = nullptr;
            if (!LhGroupOk(bi))
               back = &ts.lhBackGroup;
            else if (!found)
               back = &ts.lhBackMissing;
            else
            {
               const double tR = std::min(cr.tHold - cr.tl, dt + cr.lag);
               const double reach = (B.v.Length() + set.g.Length() * tR) * tR;
               for (int k = 0; k < ni && back == nullptr; k++)
               {
                  bool held = false;
                  for (int c = 0; c < cr.nc; c++)
                     held = held || ks[c] == k;
                  if (held)
                     continue;
                  Hit hp;
                  Probe(item[k], ball, hp, false);
                  if (hp.delta > -reach)
                     back = &ts.lhBackNear;
               }
               for (int c = 0; c < cr.nc && back == nullptr; c++)
                  if (!shape[item[ks[c]].s]->OnePlane(B.c, B.R, reach, V3(cr.n[c][0], cr.n[c][1], cr.n[c][2])))
                     back = &ts.lhBackPlane;
            }
            if (back != nullptr)
            {
               (*back)++;
               ts.lhBack++;
               LhHandBack(cr, bi, ks, afterStep);
               continue;
            }
            ts.lhResumed++;
            for (int c = 0; c < cr.nc; c++)
               lhKs[c] = ks[c];
            const auto t0 = std::chrono::steady_clock::now();
            const int r = LocalHit(dt, done, guard, afterStep, cr.kind, &cr);
            if (r < 0)
               return -1;
            const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
            ts.kSteps[0][cr.kind] += lhLastSteps;
            ts.kUs[0][cr.kind] += us;
            XAdd(0, cr.kind, us, lhLastSteps, true);   // (build 5: a resumed piece; kinds 0 and 1 the same in both counters)
            if (lhLastSaved != nullptr)
               lhLastSaved->us += us;
            else
            {
               ts.kUsMax[0][cr.kind] = std::max(ts.kUsMax[0][cr.kind], cr.us + us);
               ts.xUsMax[0][cr.kind] = std::max(ts.xUsMax[0][cr.kind], cr.us + us);
            }
         }
         return 0;
      }
      // local_hit build 4: a carried hit handed back to the event points at the cycle's start: its last grid point brought to the cycle's start by one step of the lag (the
      // same method, its losses booked), written, the law's separation taken if every struck contact opens there, judged as an event's end; the cycle's hits then take the
      // event points (lhHanded). A step that fails loses the lag (lhBackFail: the ball starts that much behind, no energy can appear)
      template <class AfterStep>
      void LhHandBack(const LhCarry &cr, const int bi, const int *ks, const AfterStep &afterStep)
      {
         TouchStats &ts = touchStats;
         static const bool chk = getenv("VPX_GROUP_STATS") != nullptr;
         const double eChk0 = chk ? Energy() + books.Losses() - books.driveJ : 0.0;
         LhSolve &S = lhS;
         cr.Into(S);
         S.redo = 0;
         double s[LhSolve::kS] = {}, y[LhSolve::kS] = {}, d0s[LhSolve::kC] = {}, impF[LhSolve::kC][6] = {}, impG = 0.0;
         const int ns = 9 + 7 * S.nc;
         std::memcpy(s, cr.s, sizeof(double) * (size_t)ns);
         int adds = 0;
         if (cr.lag > 0.0)
         {
            S.h = cr.lag;
            const int r = S.Step(s, y, cr.dprev, cr.hPrev, cr.hasPrev, d0s);
            if (r < 0)
               ts.lhBackFail++;
            else
            {
               double lN = 0.0, lS = 0.0, lD = 0.0, lR = 0.0, lT = 0.0;
               S.Losses(s, y, lN, lS, lD, lR, lT);
               books.normalLossJ += lN;
               books.slipJ += lS;
               books.shearDampJ += lD;
               books.rollJ += lR;
               books.twistJ += lT;
               ts.lhRiseMax = std::max(ts.lhRiseMax, S.rise);
               if (ImpOn())
               {
                  for (int c = 0; c < S.nc; c++)
                  {
                     double f[6];
                     S.ContactImp(c, f);
                     for (int k = 0; k < 6; k++)
                        impF[c][k] = f[k] * S.h;
                  }
                  impG = S.h;
               }
               std::memcpy(s, y, sizeof(double) * (size_t)ns);
               adds = 1;
               ts.lhSteps++;
               ts.lhRounds += r;
            }
         }
         LhWrite(S, ks, s, adds, bi);
         LhImp(S, ks, impF, impG, bi);
         bool sep = true;
         for (int c = 0; c < S.nc; c++)
            if (cr.hitC[c] && !S.Opening(c, s))
               sep = false;
         if (sep)
            for (int c = 0; c < S.nc; c++)
               if (cr.hitC[c] && ks[c] >= 0 && item[ks[c]].touching)
                  LawOpen(ks[c]);
         evMem.assign((size_t)ni, 0);
         for (int k = 0; k < ni; k++)
            evMem[(size_t)k] = item[k].touching ? 1 : 0;
         EvJudge();
         afterStep();
         lhHanded = true;
         ts.kUsMax[0][cr.kind] = std::max(ts.kUsMax[0][cr.kind], cr.us);
         ts.xUsMax[0][cr.kind] = std::max(ts.xUsMax[0][cr.kind], cr.us);
         LhLog(S, ks, cr.hitC, "back", 0);
         if (chk)
         {
            const double e = Energy() + books.Losses() - books.driveJ - eChk0;
            ts.lhBookAbs = std::max(ts.lhBookAbs, std::fabs(e));
            ts.lhBookGain = std::max(ts.lhBookGain, e);
            ts.lhBookOver += std::fabs(e) > 1e-6 ? 1 : 0;
         }
      }
      // local_hit build 5: a ball-ball hit's group (LhPair: the two balls bm[0], bm[1] alone, no part, field, held or ball force, brake or pair form, the static law's
      // settings, the same mass and radius)
      bool LhPairOk(const int b0, const int b1) const
      {
         if (nb != 2 || np != 0 || nform > 0 || set.rollModel != 1 || !set.dampingIntegral || !set.rollingPatch)
            return false;
         for (const int bi : { b0, b1 })
         {
            const Ball &B = ball[bi];
            if (B.held || (nf > 0 && B.fieldScale != 0.0) || (nbf > 0 && B.forceScale != 0.0) || B.brakeRate > 0.0 || B.fExt.Dot(B.fExt) > 0.0)
               return false;
         }
         return ball[b0].m == ball[b1].m && ball[b0].R == ball[b1].R;
      }
      // local_hit build 5: the pair hit's state written to the group (as LhWrite): both balls, then each contact (the pair's stretch is ball a's against b)
      void LhPWrite(const LhPair &P, const int *ks, const double *s, const int adds, const int *bm)
      {
         for (int i = 0; i < 2; i++)
         {
            Ball &B = ball[bm[i]];
            B.c = V3(s[3 * i], s[3 * i + 1], s[3 * i + 2]);
            B.adds += adds;
            if (B.finderQ != nullptr && acceptedAt != nullptr)
               acceptedAt(B.finderQ, B.c);
            B.v = V3(s[6 + 3 * i], s[7 + 3 * i], s[8 + 3 * i]);
            B.w = V3(s[12 + 3 * i], s[13 + 3 * i], s[14 + 3 * i]);
            aLast[bm[i]] = V3(P.acc[6 * i], P.acc[6 * i + 1], P.acc[6 * i + 2]);
            alphaLast[bm[i]] = V3(P.acc[6 * i + 3], P.acc[6 * i + 4], P.acc[6 * i + 5]);
         }
         for (int c = 0; c < P.nc; c++)
         {
            if (ks[c] < 0)
               continue;
            Item &it = item[ks[c]];
            const double *x = s + 18 + 7 * c;
            if (P.Depth(c, s) > 0.0)
            {
               if (!it.touching)
               {
                  Hit hp;
                  Probe(it, ball, hp, false);
                  TakeLaw(it, hp);
                  it.lasting = false;
               }
               it.touching = true;
               it.xi = V3(x[0], x[1], x[2]);
               it.ra.th = V3(x[3], x[4], x[5]);
               it.ra.tw = x[6];
            }
            else
            {
               it.touching = false;
               it.lasting = false;
               it.xi = V3();
               it.ra = RubberContact::RollAngle();
            }
            it.sm = RubberContact::SlipMem();   // (friction_edge: no record from the local state)
         }
         stamp++;
         lastBump = 0;   // (s8d: a local hit wrote its balls: a carried end state is stale)
      }
      // local_hit build 5, test tooling (VPX_TEST_IMPULSES): the pair hit's impulses by contact and ball (named as ImpAccept), and gravity's
      void LhPImp(const LhPair &P, const int *ks, double (*impF)[2][6], double &impG, const int *bm)
      {
         if (!ImpOn())
            return;
         for (int c = 0; c < P.nc; c++)
         {
            if (ks[c] >= 0)
            {
               const Item &it = item[ks[c]];
               for (int i = 0; i < 2; i++)
               {
                  if (P.type[c] == 0 && P.ca[c] != i)
                     continue;
                  std::string name;
                  if (it.b >= 0)
                     name = "#" + std::to_string(i == 0 ? it.b : it.a);
                  else
                  {
                     if (shape[it.s] != nullptr)
                        name = shape[it.s]->Name();
                     if (name.empty())
                        name = "shape" + std::to_string(it.s);
                  }
                  ImpAdd(bm[i], name, V3(impF[c][i][0], impF[c][i][1], impF[c][i][2]), V3(impF[c][i][3], impF[c][i][4], impF[c][i][5]));
               }
            }
            for (int i = 0; i < 2; i++)
               for (int k = 0; k < 6; k++)
                  impF[c][i][k] = 0.0;
         }
         for (int i = 0; i < 2; i++)
            ImpAdd(bm[i], "gravity", V3(P.g[0], P.g[1], P.g[2]) * (P.m * impG), V3());
         impG = 0.0;
      }
      // local_hit build 5 (HitDesign 2-5, scope a): a ball-ball hit stepped as its own problem (LhPair), as LocalHit for one ball: taken when the group is the two balls alone
      // (LhPairOk) with their pair item (no zero, no piece memory, the paper's law) and every static contact closed now or touched now a flat face (LhFlat); every other
      // static surface either ball can reach over the hit joins with its gap (flat, else left). The pair always joins (with its gap when open). Step: tc /
      // local_hit_pair_steps, tc the shortest over the hit set. Ends as LocalHit: (a) every struck contact opens by its law, (b) local_hit_hold contact times, (c) the carry
      // (LhPairCarry, both balls). cr: a resumed hit, bm0 / bm1 its balls in this group (LhCarryIn has checked it, lhPKs its contacts). Returns 1 taken, 0 left, -1 the cycle lost
      template <class AfterStep>
      int LocalPair(const double dt, double &done, int &guard, const AfterStep &afterStep, const int kind, LhPairCarry *const cr = nullptr, const int bm0 = 0, const int bm1 = 1)
      {
         TouchStats &ts = touchStats;
         const auto leave = [&ts](long &why) {
            why++;
            ts.lhLeft++;
            ts.lhPLeft++;
            long *const r[8] = { &ts.lhLeftGroup, &ts.lhLeftShape, &ts.lhLeftLaw, &ts.lhLeftNear, &ts.lhLeftMany, &ts.lhLeftHanded, &ts.lhLeftFail, &ts.lhLeftPlane };
            for (int i = 0; i < 8; i++)
               ts.lhPWhy[i] += &why == r[i] ? 1 : 0;   // (the pair's own split of the reasons)
            return 0;
         };
         if (cr == nullptr && lhHanded)
            return leave(ts.lhLeftHanded);
         static const bool chk = getenv("VPX_GROUP_STATS") != nullptr;
         uint64_t ph[TouchStats::lpN] = {}, tq = __rdtsc();
         const auto lap = [&ph, &tq](const int p) { const uint64_t t = __rdtsc(); ph[p] += t - tq; tq = t; };
         const double eChk0 = chk ? Energy() + books.Losses() - books.driveJ : 0.0;
         lap(TouchStats::lpCheck0);
         const auto t0 = std::chrono::steady_clock::now();
         const double done0 = done;
         LhPair &P = lhP;
         constexpr int kC = LhPair::kC;
         int ks[kC], bm[2] = { bm0, bm1 };
         bool hitC[kC], prevOn[kC];
         double s[LhPair::kS] = {}, y[LhPair::kS] = {}, dprev[kC] = {}, d0s[kC] = {};
         double h = 0.0, tHold = 0.0, hPrev = 0.0, tl = 0.0, tLoc = done;
         bool hasPrev = false;
         if (cr == nullptr)
         {
            int kp = -1;
            for (int k = 0; k < ni && kp < 0; k++)
               if (item[k].b >= 0)
                  kp = k;
            if (kp < 0)
               return leave(ts.lhLeftGroup);
            bm[0] = item[kp].a;
            bm[1] = item[kp].b;
            if (!LhPairOk(bm[0], bm[1]))
               return leave(ts.lhLeftGroup);
            const Ball &B0 = ball[bm[0]];
            P.nc = 0;
            P.m = B0.m;
            P.I = B0.I();
            P.R = B0.R;
            P.g[0] = set.g.x;
            P.g[1] = set.g.y;
            P.g[2] = set.g.z;
            lhNew.assign((size_t)ni, 0);
            for (const EvTouch &t : evNew)
               if (t.k >= 0 && t.k < ni)
                  lhNew[(size_t)t.k] = 1;
            double tc = std::numeric_limits<double>::infinity();
            lhNearK.clear();
            lhNearD.clear();
            const auto add = [&](const int k, const Hit &hp, const bool hit) {
               const int c = P.nc++;
               Item &L = lhL[c];
               int nq = 0;
               double dDot = 0.0;
               ItemNow(k, hp, L, nq, dDot);
               const Item &it = item[k];
               ks[c] = k;
               hitC[c] = hit;
               prevOn[c] = hp.delta > 0.0;
               P.type[c] = it.b >= 0 ? 1 : 0;
               P.ca[c] = it.b >= 0 || it.a == bm[0] ? 0 : 1;
               const Ball &Bc = ball[it.a];
               P.n[c][0] = hp.n.x;
               P.n[c][1] = hp.n.y;
               P.n[c][2] = hp.n.z;
               P.dA[c] = hp.delta;
               P.X0[c][0] = Bc.c.x;
               P.X0[c][1] = Bc.c.y;
               P.X0[c][2] = Bc.c.z;
               if (hit)
               {
                  const double vE = std::sqrt(dDot * dDot + (hp.delta > 0.0 ? 2.0 * L.V(hp.delta) / L.mRed : 0.0));
                  tc = std::min(tc, HitTc(L.kH, 0.0, L.mRed, vE));
               }
               return L.cL <= 0.0 && L.kb <= 0.0 && L.ktb <= 0.0 && L.kH > 0.0;
            };
            for (int k = 0; k < ni; k++)
            {
               const Item &it = item[k];
               Hit hp;
               Probe(it, ball, hp, false);
               if (it.b >= 0)   // (the pair: always in the problem, with its gap when open)
               {
                  if (k != kp)
                     return leave(ts.lhLeftGroup);
                  if (P.nc >= kC)
                     return leave(ts.lhLeftMany);
                  if (!add(k, hp, lhNew[(size_t)k] || (it.touching && !it.lasting)))
                     return leave(ts.lhLeftLaw);
                  continue;
               }
               if (!it.touching && !lhNew[(size_t)k])
               {
                  if (LhFlat(it, hp))
                     lhNearK.push_back(k);
                  else
                     lhNearK.push_back(-1 - k);
                  lhNearD.push_back(hp.delta);
                  continue;
               }
               if (!LhFlat(it, hp))
                  return leave(ts.lhLeftShape);
               if (P.nc >= kC)
                  return leave(ts.lhLeftMany);
               if (!add(k, hp, lhNew[(size_t)k] || !it.lasting))
                  return leave(ts.lhLeftLaw);
            }
            lap(TouchStats::lpProbe);
            if (!std::isfinite(tc) || !(tc > 0.0))
               return leave(ts.lhLeftGroup);
            h = tc / std::max(set.localHitPairSteps, 1.0);
            tHold = set.localHitHold * tc;
            hPrev = h;
            const double tReach = std::min(tHold, dt - done);
            double reach[2];
            for (int i = 0; i < 2; i++)
               reach[i] = (ball[bm[i]].v.Length() + set.g.Length() * tReach) * tReach;
            for (size_t j = 0; j < lhNearK.size(); j++)
            {
               const int k = lhNearK[j] >= 0 ? lhNearK[j] : -1 - lhNearK[j];
               if (lhNearD[j] <= -reach[item[k].a == bm[0] ? 0 : 1])
                  continue;
               if (lhNearK[j] < 0)
                  return leave(ts.lhLeftNear);
               if (P.nc >= kC)
                  return leave(ts.lhLeftMany);
               Hit hp;
               Probe(item[k], ball, hp, false);
               if (!add(k, hp, false))
                  return leave(ts.lhLeftLaw);
            }
            lap(TouchStats::lpNear);
            for (int c = 0; c < P.nc; c++)
               if (P.type[c] == 0 && !shape[item[ks[c]].s]->OnePlane(ball[bm[P.ca[c]]].c, P.R, reach[P.ca[c]], V3(P.n[c][0], P.n[c][1], P.n[c][2])))
                  return leave(ts.lhLeftPlane);
            lap(TouchStats::lpPlane);
            for (int i = 0; i < 2; i++)
            {
               const Ball &B = ball[bm[i]];
               s[3 * i] = B.c.x;
               s[3 * i + 1] = B.c.y;
               s[3 * i + 2] = B.c.z;
               s[6 + 3 * i] = B.v.x;
               s[7 + 3 * i] = B.v.y;
               s[8 + 3 * i] = B.v.z;
               s[12 + 3 * i] = B.w.x;
               s[13 + 3 * i] = B.w.y;
               s[14 + 3 * i] = B.w.z;
            }
            for (int c = 0; c < P.nc; c++)
            {
               P.L[c] = lhL[c];
               P.rollOn[c] = lhL[c].tanDelta > 0.0 || lhL[c].rollingMu > 0.0;
               for (int k = 0; k < 3; k++)
                  P.md[c][k] = LhSolve::Mode();
               const Item &it = item[ks[c]];
               double *x = s + 18 + 7 * c;
               if (it.touching)
               {
                  x[0] = it.xi.x;
                  x[1] = it.xi.y;
                  x[2] = it.xi.z;
                  x[3] = it.ra.th.x;
                  x[4] = it.ra.th.y;
                  x[5] = it.ra.th.z;
                  x[6] = it.ra.tw;
               }
            }
            P.Begin();
         }
         else   // the carried pair hit, as it was at the last grid point
         {
            P = cr->P;
            for (int c = 0; c < P.nc; c++)
            {
               ks[c] = lhPKs[c];
               hitC[c] = cr->hitC[c];
               prevOn[c] = cr->prevOn[c];
               dprev[c] = cr->dprev[c];
            }
            std::memcpy(s, cr->s, sizeof(double) * (size_t)(18 + 7 * P.nc));
            h = cr->P.h;
            tHold = cr->tHold;
            hPrev = cr->hPrev;
            hasPrev = cr->hasPrev;
            tl = cr->tl;
            tLoc = -cr->lag;
            lap(TouchStats::lpProbe);
         }
         P.redo = 0;
         bool wrOn[kC];
         for (int c = 0; c < P.nc; c++)
            wrOn[c] = item[ks[c]].touching;
         const bool canCarry = ball[bm[0]].key != nullptr && ball[bm[1]].key != nullptr;
         static const bool impOn = ImpOn();
         double impF[kC][2][6] = {}, impG = 0.0;
         const int ns = 18 + 7 * P.nc;
         int why = 0, adds = 0;
         bool wrote = false;
         long steps = 0, rounds = 0;
         for (int k = 0; k < 4; k++)
            P.tk[k] = 0;
         P.dIts = 0;
         double lN = 0.0, lS = 0.0, lD = 0.0, lR = 0.0, lT = 0.0, riseMax = -1e30;
         const auto toBooks = [&]() {
            books.normalLossJ += lN;
            books.slipJ += lS;
            books.shearDampJ += lD;
            books.rollJ += lR;
            books.twistJ += lT;
            lN = lS = lD = lR = lT = 0.0;
            ts.lhRiseMax = std::max(ts.lhRiseMax, riseMax);
         };
         lap(TouchStats::lpCopy);
         while (true)
         {
            if (canCarry)
            {
               if (tLoc + h > dt + 1e-12)
               {
                  why = 3;
                  break;
               }
               P.h = h;
            }
            else
            {
               const double left = dt - done;
               P.h = h < left - 1e-12 ? h : left;
            }
            lap(TouchStats::lpLoop);
            const int r = P.Step(s, y, dprev, hPrev, hasPrev, d0s);
            lap(TouchStats::lpStep);
            if (r < 0)
            {
               if (!wrote && cr == nullptr)
               {
                  done = done0;
                  return leave(ts.lhLeftFail);
               }
               ts.lhFailLate++;
               why = 4;
               break;
            }
            P.Losses(s, y, lN, lS, lD, lR, lT);
            if (impOn)
            {
               for (int c = 0; c < P.nc; c++)
                  for (int i = 0; i < 2; i++)
                  {
                     double f[6];
                     P.ContactImp(c, i, f);
                     for (int k = 0; k < 6; k++)
                        impF[c][i][k] += f[k] * P.h;
                  }
               impG += P.h;
            }
            riseMax = std::max(riseMax, P.rise);
            hPrev = P.h;
            hasPrev = true;
            for (int c = 0; c < P.nc; c++)
               dprev[c] = d0s[c];
            std::memcpy(s, y, sizeof(double) * (size_t)ns);
            tLoc += P.h;
            done = canCarry ? tLoc : done + P.h;
            tl += P.h;
            steps++;
            rounds += r;
            adds++;
            if (++guard > 3000)
            {
               toBooks();
               LhPWrite(P, ks, s, adds, bm);
               LhPImp(P, ks, impF, impG, bm);
               evNew.clear();
               overWhy = 'G';
               return -1;
            }
            bool flip = false, sep = true;
            for (int c = 0; c < P.nc; c++)
            {
               const bool on = P.Depth(c, s) > 0.0;
               if (on && !prevOn[c])
                  hitC[c] = true;
               prevOn[c] = on;
               flip = flip || on != wrOn[c];
               if (hitC[c] && !P.Opening(c, s))
                  sep = false;
            }
            if (sep)
            {
               why = 1;
               break;
            }
            if (!canCarry && done >= dt - 1e-12)
            {
               why = 3;
               break;
            }
            if (tl >= tHold * (1.0 - 1e-12))
            {
               why = 2;
               break;
            }
            if (flip)
            {
               lap(TouchStats::lpLoop);
               toBooks();
               LhPWrite(P, ks, s, adds, bm);
               for (int c = 0; c < P.nc; c++)
                  wrOn[c] = P.Depth(c, s) > 0.0;
               adds = 0;
               if (!wrote)
                  evNew.clear();
               wrote = true;
               ts.lhReports++;
               afterStep();
               lap(TouchStats::lpReport);
            }
         }
         lap(TouchStats::lpLoop);
         toBooks();
         LhPWrite(P, ks, s, adds, bm);
         LhPImp(P, ks, impF, impG, bm);
         evNew.clear();
         lhPLastSaved = nullptr;
         if (why == 1)
         {
            ts.lhSep++;
            for (int c = 0; c < P.nc; c++)
               if (hitC[c] && item[ks[c]].touching)
                  LawOpen(ks[c]);
         }
         else if (why == 2 || why == 4)
         {
            lhHanded = true;
            ts.lhHand += why == 2 ? 1 : 0;
         }
         else if (canCarry)
         {
            std::vector<LhPairCarry> &st = LhPStore();
            st.emplace_back();
            LhPairCarry &k = st.back();
            k.P = P;
            k.P.h = h;
            k.ball[0] = ball[bm[0]].key;
            k.ball[1] = ball[bm[1]].key;
            k.cycle = LhCycle();
            k.kind = kind;
            for (int c = 0; c < P.nc; c++)
            {
               k.sk[c] = P.type[c] == 0 ? shape[item[ks[c]].s]->Key() : nullptr;
               k.dprev[c] = dprev[c];
               k.hitC[c] = hitC[c];
               k.prevOn[c] = prevOn[c];
            }
            std::memcpy(k.s, s, sizeof(double) * (size_t)ns);
            k.hPrev = hPrev;
            k.hasPrev = hasPrev;
            k.tHold = tHold;
            k.tl = tl;
            k.lag = dt - tLoc;
            for (int i = 0; i < 2; i++)
            {
               k.c[i] = ball[bm[i]].c;
               k.v[i] = ball[bm[i]].v;
               k.w[i] = ball[bm[i]].w;
            }
            k.us = cr != nullptr ? cr->us : 0.0;
            k.steps = (cr != nullptr ? cr->steps : 0) + steps;
            lhPLastSaved = &k;
            done = dt;
            ts.lhSaved++;
            ts.lhPSaved++;
         }
         else
            ts.lhCut++;
         lap(TouchStats::lpWrite);
         if (lhPLastSaved == nullptr)
         {
            evMem.assign((size_t)ni, 0);
            for (int k = 0; k < ni; k++)
               evMem[(size_t)k] = item[k].touching ? 1 : 0;
            EvJudge();
         }
         lap(TouchStats::lpJudge);
         afterStep();
         lap(TouchStats::lpAfter);
         ts.lhTaken += cr == nullptr ? 1 : 0;
         ts.lhPTaken += cr == nullptr ? 1 : 0;
         ts.lhSteps += steps;
         lhLastSteps = steps;
         ts.lhRounds += rounds;
         ts.lhRiseRedo += P.redo;
         const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
         ts.lhUs += us;
         ts.lhUsMax = std::max(ts.lhUsMax, us);
         if (chk)
         {
            const double e = Energy() + books.Losses() - books.driveJ - eChk0;
            ts.lhBookAbs = std::max(ts.lhBookAbs, std::fabs(e));
            ts.lhBookGain = std::max(ts.lhBookGain, e);
            ts.lhBookOver += std::fabs(e) > 1e-6 ? 1 : 0;
            ts.lhPBookAbs = std::max(ts.lhPBookAbs, std::fabs(e));
         }
         ts.lhPRiseMax = std::max(ts.lhPRiseMax, riseMax);
         lap(TouchStats::lpCheck1);
         ph[TouchStats::lpSolveR] = P.tk[0];
         ph[TouchStats::lpDepth] = P.tk[1];
         ph[TouchStats::lpFinish] = P.tk[2];
         ph[TouchStats::lpEnergy] = P.tk[3];
         for (int p = 0; p < TouchStats::lpN; p++)
            ts.lhPh[3][p] += ph[p];
         ts.lhPhHits[3] += cr == nullptr ? 1 : 0;
         ts.lhPhSteps[3] += steps;
         ts.lhPhRounds[3] += rounds;
         ts.lhPhIts[3] += P.dIts;
         return 1;
      }
      // local_hit build 5: a carried pair hit handed back to the event points at the cycle's start (as LhHandBack: one step of the lag, written, the law's separation if
      // every struck contact opens there, judged as an event's end)
      template <class AfterStep>
      void LhHandBackPair(const LhPairCarry &cr, const int *bm, const int *ks, const AfterStep &afterStep)
      {
         TouchStats &ts = touchStats;
         static const bool chk = getenv("VPX_GROUP_STATS") != nullptr;
         const double eChk0 = chk ? Energy() + books.Losses() - books.driveJ : 0.0;
         LhPair &P = lhP;
         P = cr.P;
         P.redo = 0;
         double s[LhPair::kS] = {}, y[LhPair::kS] = {}, d0s[LhPair::kC] = {}, impF[LhPair::kC][2][6] = {}, impG = 0.0;
         const int ns = 18 + 7 * P.nc;
         std::memcpy(s, cr.s, sizeof(double) * (size_t)ns);
         int adds = 0;
         if (cr.lag > 0.0)
         {
            P.h = cr.lag;
            const int r = P.Step(s, y, cr.dprev, cr.hPrev, cr.hasPrev, d0s);
            if (r < 0)
               ts.lhBackFail++;
            else
            {
               double lN = 0.0, lS = 0.0, lD = 0.0, lR = 0.0, lT = 0.0;
               P.Losses(s, y, lN, lS, lD, lR, lT);
               books.normalLossJ += lN;
               books.slipJ += lS;
               books.shearDampJ += lD;
               books.rollJ += lR;
               books.twistJ += lT;
               ts.lhRiseMax = std::max(ts.lhRiseMax, P.rise);
               ts.lhPRiseMax = std::max(ts.lhPRiseMax, P.rise);
               if (ImpOn())
               {
                  for (int c = 0; c < P.nc; c++)
                     for (int i = 0; i < 2; i++)
                     {
                        double f[6];
                        P.ContactImp(c, i, f);
                        for (int k = 0; k < 6; k++)
                           impF[c][i][k] = f[k] * P.h;
                     }
                  impG = P.h;
               }
               std::memcpy(s, y, sizeof(double) * (size_t)ns);
               adds = 1;
               ts.lhSteps++;
               ts.lhRounds += r;
            }
         }
         LhPWrite(P, ks, s, adds, bm);
         LhPImp(P, ks, impF, impG, bm);
         bool sep = true;
         for (int c = 0; c < P.nc; c++)
            if (cr.hitC[c] && !P.Opening(c, s))
               sep = false;
         if (sep)
            for (int c = 0; c < P.nc; c++)
               if (cr.hitC[c] && ks[c] >= 0 && item[ks[c]].touching)
                  LawOpen(ks[c]);
         evMem.assign((size_t)ni, 0);
         for (int k = 0; k < ni; k++)
            evMem[(size_t)k] = item[k].touching ? 1 : 0;
         EvJudge();
         afterStep();
         lhHanded = true;
         ts.xUsMax[0][3] = std::max(ts.xUsMax[0][3], (double)cr.us);
         if (chk)
         {
            const double e = Energy() + books.Losses() - books.driveJ - eChk0;
            ts.lhBookAbs = std::max(ts.lhBookAbs, std::fabs(e));
            ts.lhBookGain = std::max(ts.lhBookGain, e);
            ts.lhBookOver += std::fabs(e) > 1e-6 ? 1 : 0;
            ts.lhPBookAbs = std::max(ts.lhPBookAbs, std::fabs(e));
         }
      }
      // local_hit build 5: the carried pair hits of this group's balls at the cycle's start (as LhCarryIn): stale unless saved in the cycle before with both balls where they
      // were written; split (dropped) when this group holds one ball of the pair; resumed (LocalPair) when the group is the two balls alone (LhPairOk) with every held contact
      // found (the pair with the same a and b), no other surface within reach and each held face one plane over it; else handed back (LhHandBackPair). -1: the cycle lost
      template <class AfterStep>
      int LhPairIn(const double dt, double &done, int &guard, const AfterStep &afterStep)
      {
         std::vector<LhPairCarry> &st = LhPStore();
         TouchStats &ts = touchStats;
         constexpr int kC = LhPair::kC;
         size_t j = 0;
         while (j < st.size())
         {
            int bm[2] = { -1, -1 };
            if (st[j].cycle == LhCycle())   // (saved in this cycle, by a pair resumed above: not a carry into it)
            {
               j++;
               continue;
            }
            for (int bi = 0; bi < nb; bi++)
               for (int i = 0; i < 2; i++)
                  if (ball[bi].key != nullptr && ball[bi].key == st[j].ball[i])
                     bm[i] = bi;
            if (bm[0] < 0 && bm[1] < 0)
            {
               j++;
               continue;
            }
            lhPCr = st[j];
            LhPairCarry &cr = lhPCr;
            st[j] = st.back();
            st.pop_back();
            if (bm[0] < 0 || bm[1] < 0)
            {
               ts.lhPSplit++;
               continue;
            }
            const auto same = [](const V3 &a, const V3 &b) { return a.x == b.x && a.y == b.y && a.z == b.z; };
            bool fresh = cr.cycle == LhCycle() - 1 && set.g.x == cr.P.g[0] && set.g.y == cr.P.g[1] && set.g.z == cr.P.g[2];
            for (int i = 0; i < 2; i++)
               fresh = fresh && same(ball[bm[i]].c, cr.c[i]) && same(ball[bm[i]].v, cr.v[i]) && same(ball[bm[i]].w, cr.w[i]);
            if (!fresh)
            {
               ts.lhStale++;
               continue;
            }
            int ks[kC];
            bool found = true;
            for (int c = 0; c < cr.P.nc; c++)
            {
               ks[c] = -1;
               for (int k = 0; k < ni && ks[c] < 0; k++)
               {
                  const Item &it = item[k];
                  if (cr.P.type[c] == 1 ? it.a == bm[0] && it.b == bm[1] : it.a == bm[cr.P.ca[c]] && it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && shape[it.s]->Key() == cr.sk[c])
                     ks[c] = k;
               }
               found = found && ks[c] >= 0;
            }
            long *back = nullptr;
            if (!LhPairOk(bm[0], bm[1]))
               back = &ts.lhBackGroup;
            else if (!found)
               back = &ts.lhBackMissing;
            else
            {
               const double tR = std::min(cr.tHold - cr.tl, dt + cr.lag);
               for (int k = 0; k < ni && back == nullptr; k++)
               {
                  bool held = false;
                  for (int c = 0; c < cr.P.nc; c++)
                     held = held || ks[c] == k;
                  if (held)
                     continue;
                  const Ball &B = ball[item[k].a];
                  Hit hp;
                  Probe(item[k], ball, hp, false);
                  if (hp.delta > -(B.v.Length() + set.g.Length() * tR) * tR)
                     back = &ts.lhBackNear;
               }
               for (int c = 0; c < cr.P.nc && back == nullptr; c++)
               {
                  if (cr.P.type[c] != 0)
                     continue;
                  const Ball &B = ball[bm[cr.P.ca[c]]];
                  if (!shape[item[ks[c]].s]->OnePlane(B.c, B.R, (B.v.Length() + set.g.Length() * tR) * tR, V3(cr.P.n[c][0], cr.P.n[c][1], cr.P.n[c][2])))
                     back = &ts.lhBackPlane;
               }
            }
            if (back != nullptr)
            {
               (*back)++;
               ts.lhBack++;
               LhHandBackPair(cr, bm, ks, afterStep);
               continue;
            }
            ts.lhResumed++;
            for (int c = 0; c < cr.P.nc; c++)
               lhPKs[c] = ks[c];
            const auto t0 = std::chrono::steady_clock::now();
            const int r = LocalPair(dt, done, guard, afterStep, cr.kind, &cr, bm[0], bm[1]);
            if (r < 0)
               return -1;
            const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
            XAdd(0, 3, us, lhLastSteps, true);
            if (lhPLastSaved != nullptr)
               lhPLastSaved->us += us;
            else
               ts.xUsMax[0][3] = std::max(ts.xUsMax[0][3], cr.us + us);
         }
         return 0;
      }
      static std::vector<LhPairCarry> &LhPStore()
      {
         static std::vector<LhPairCarry> st;
         return st;
      }
      // local_hit build 5: the carry stores' purge at a cycle's start (ContactSystem::Step, after LhCycle moved on): a carry not saved in the cycle just ended can never be
      // resumed (its ball removed, or not stepped by a group with the key on): dropped. Returns how many
      static long LhPurge()
      {
         const long c = LhCycle() - 1;
         std::vector<LhCarry> &a = LhStore();
         std::vector<LhPairCarry> &b = LhPStore();
         const size_t n = a.size() + b.size();
         a.erase(std::remove_if(a.begin(), a.end(), [c](const LhCarry &k) { return k.cycle != c; }), a.end());
         b.erase(std::remove_if(b.begin(), b.end(), [c](const LhPairCarry &k) { return k.cycle != c; }), b.end());
         return (long)(n - a.size() - b.size());
      }
      // build 5 counters (TouchStats x*): one event's time by path (0 local hit, 1 event points) and kind (TouchStats::xKind), its steps or points; carried: a resumed piece
      void XAdd(const int path, const int kx, const double us, const long n, const bool carried)
      {
         TouchStats &ts = touchStats;
         ts.xHits[path][kx]++;
         ts.xCarried[path][kx] += carried ? 1 : 0;
         ts.xPts[path][kx] += n;
         ts.xUs[path][kx] += us;
         ts.xList[path][kx].push_back((float)us);
      }
      // local_hit build 4: the carried hits, per ball (LhCarry), and the owner's cycle count (ContactSystem::Step moves it on: a carry holds into the next cycle only)
      static std::vector<LhCarry> &LhStore()
      {
         static std::vector<LhCarry> st;
         return st;
      }
      static long &LhCycle()
      {
         static long n = 0;
         return n;
      }
      // the time a ball starts this cycle behind (a hit carried into it, LhCarry::lag; 0: none): its travel this cycle is over the cycle and this (the owner's travel bounds)
      static double LhLag(const void *const ballKey)
      {
         for (const LhCarry &k : LhStore())
            if (k.ball == ballKey && k.cycle == LhCycle() - 1)
               return k.lag;
         for (const LhPairCarry &k : LhPStore())   // (build 5: a ball of a carried pair hit)
            if ((k.ball[0] == ballKey || k.ball[1] == ballKey) && k.cycle == LhCycle() - 1)
               return k.lag;
         return 0.0;
      }
      // Steps until dt is covered. capStep: the caller's own bound on a step; afterStep: after each. False: a step failed, and done says how far it got (time is lost, no energy can appear)
      template <class CapStep, class AfterStep>
      bool StepsOver(const double dt, double &done, const CapStep &capStep, const AfterStep &afterStep)
      {
         done = 0.0;
         int guard = 0;
         overWhy = '?';
         stopBuf.clear();
         stopLines = 0;
         FILE *const pf = PhaseFile();
         struct CycOff { bool &f; explicit CycOff(bool &b) : f(b) {} ~CycOff() { f = false; } } cycOff(cycOn);   // part finder: the cycle's lists end with it
         endKeepSer = -1;   // (B1: no last Accept's end measure kept yet)
         CarryDrop(4);   // (s8d: a cycle's first step reads its own start state: the table script ran since; a carry still pending is counted)
         FinderCycleStart(dt);
         SkipCycleStart();
         stopInside = false;
         const bool ev = EvOn();
         if (ev)
            tpArmed.assign((size_t)ni, 1);
         lhHanded = false;   // (local_hit: a hand-over holds for its own cycle)
         evNew.clear();
         if (ev && set.localHit && !LhStore().empty() && LhCarryIn(dt, done, guard, afterStep) < 0)   // (local_hit build 4: a carried hit goes on before anything else steps its ball)
            return false;
         if (ev && set.localHit && !LhPStore().empty() && LhPairIn(dt, done, guard, afterStep) < 0)   // (build 5: and a carried ball-ball hit)
            return false;
         while (done < dt - 1e-12)
         {
            if (ev)   // hit_event F2, F3: a touch the last step ended on, or a closed contact carried as a hit: the event
            {
               bool hit = !evNew.empty();
               for (int k = 0; !hit && k < ni; k++)
                  hit = item[k].touching && !item[k].lasting;
               if (hit)
               {
                  TouchStats &ts = touchStats;
                  const uint64_t kq0 = __rdtsc();   // (build 3: the kind judgement's time, lhPh)
                  int kind = nb == 1 && np == 0 ? 0 : 2;   // (build 2 counters: the hit's kind, TouchStats kHits; judged before LocalHit clears evNew)
                  for (int k = 0; kind < 2 && k < ni; k++)
                  {
                     bool struck = item[k].touching && !item[k].lasting;
                     for (const EvTouch &t : evNew)
                        struck = struck || t.k == k;
                     if (!struck)
                        continue;
                     const Item &it = item[k];
                     if (it.b >= 0 || it.s < 0 || shape[it.s] == nullptr || shape[it.s]->part >= 0)
                        kind = 2;
                     else if (!shape[it.s]->Floor())
                        kind = 1;
                  }
                  const bool xCarry = evNew.empty();   // (build 5: the event's kind by what it holds, TouchStats x*; judged before LocalHit or EventRun changes the state)
                  int xKind = kind;
                  if (kind == 2)
                  {
                     if (nb >= 2)
                        xKind = np > 0 ? 6 : 3;
                     else
                     {
                        int rank = 0;   // (the struck member that names it: 4 ring, 3 flipper, 2 skirt, 1 other part or no shape, 0 static only)
                        for (int k = 0; k < ni; k++)
                        {
                           bool struck = item[k].touching && !item[k].lasting;
                           for (const EvTouch &t : evNew)
                              struck = struck || t.k == k;
                           if (!struck)
                              continue;
                           const Item &it = item[k];
                           int r = 0;
                           if (it.b >= 0 || it.s < 0 || shape[it.s] == nullptr)
                              r = 1;
                           else if (shape[it.s]->part >= 0)
                           {
                              static const int rOf[4] = { 1, 4, 2, 3 };   // (Shape::PartSurfaceKind: 0 other, 1 ring, 2 skirt, 3 flipper)
                              const int pk = shape[it.s]->PartSurfaceKind();
                              r = rOf[pk >= 0 && pk < 4 ? pk : 0];
                           }
                           rank = std::max(rank, r);
                        }
                        static const int kOf[5] = { 7, 5, 8, 4, 2 };
                        xKind = np == 0 && rank == 0 ? 5 : kOf[rank];
                     }
                  }
                  const auto kT0 = std::chrono::steady_clock::now();
                  if (set.localHit)   // local_hit (HitDesign): the hit as its own problem when it qualifies (LocalHit; build 5: two balls alone, LocalPair), else the event points
                  {
                     const uint64_t kq1 = __rdtsc();
                     if (ts.lhTsc0 == 0)   // (build 3: the phase clock's zero)
                     {
                        ts.lhTsc0 = kq1;
                        ts.lhClk0 = kT0;
                     }
                     const bool pair = nb == 2 && np == 0;
                     const int lh = pair ? LocalPair(dt, done, guard, afterStep, kind) : LocalHit(dt, done, guard, afterStep, kind);
                     if (lh < 0)
                        return false;
                     if (lh > 0)
                     {
                        const int pk = pair ? 3 : kind;   // (lhPh: kind 3 the pair hits)
                        ts.lhPh[pk][TouchStats::lpKind] += kq1 - kq0;
                        ts.lhPh[pk][TouchStats::lpTotal] += __rdtsc() - kq0;
                        const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - kT0).count();
                        ts.kHits[0][kind]++;
                        ts.kSteps[0][kind] += lhLastSteps;
                        ts.kUs[0][kind] += us;
                        XAdd(0, xKind, us, lhLastSteps, false);
                        double *const savedUs = pair ? (lhPLastSaved != nullptr ? &lhPLastSaved->us : nullptr) : (lhLastSaved != nullptr ? &lhLastSaved->us : nullptr);
                        if (savedUs != nullptr)   // (build 4: a carried hit's worst is its whole time, taken when it ends)
                           *savedUs += us;
                        else
                        {
                           ts.kUsMax[0][kind] = std::max(ts.kUsMax[0][kind], us);
                           ts.xUsMax[0][xKind] = std::max(ts.xUsMax[0][xKind], us);
                        }
                        continue;
                     }
                  }
                  const long pts0 = ts.hitPoints;
                  const auto evT0 = std::chrono::steady_clock::now();   // (local_hit counters: an event-point event's whole time, its points' afterStep included)
                  if (!EventRun(dt, done, guard, capStep, afterStep))
                     return false;
                  const auto evT1 = std::chrono::steady_clock::now();
                  const double evUs = std::chrono::duration<double, std::micro>(evT1 - evT0).count(), kUs = std::chrono::duration<double, std::micro>(evT1 - kT0).count();
                  touchStats.evTimed++;
                  touchStats.evUs += evUs;
                  touchStats.evUsMax = std::max(touchStats.evUsMax, evUs);
                  ts.kHits[1][kind]++;
                  ts.kSteps[1][kind] += ts.hitPoints - pts0;
                  ts.kUs[1][kind] += kUs;
                  ts.kUsMax[1][kind] = std::max(ts.kUsMax[1][kind], kUs);
                  XAdd(1, xKind, kUs, ts.hitPoints - pts0, xCarry);
                  ts.xUsMax[1][xKind] = std::max(ts.xUsMax[1][xKind], kUs);
                  continue;
               }
            }
            const uint64_t epT0 = EvProfOn() ? __rdtsc() : 0;   // (VPX_EVAL_PROF: the step's raw time, ChooseStep to Step's return)
            double hChoice;
            {
               EpScope eps(epChoose);
               CycleListsNow();   // (entries_one_place: the step start's lists, this cycle's)
               hChoice = std::min(ChooseStep(), dt - done);
            }
            double h;
            {
               PhaseScope ps(phDiag);   // (the owner's cap and its STEP_RULE row)
               EpScope eps(epCap);
               h = capStep(hChoice);
            }
            double usIn[phN];
            const long rounds0 = books.rounds, halv0 = books.halvings, caps0 = envStats.capsules;
            std::chrono::steady_clock::time_point tStep;
            if (pf != nullptr)
            {
               for (int i = 0; i < phN; i++)
                  usIn[i] = Clock().us[i];
               tStep = std::chrono::steady_clock::now();
            }
            const long epR0 = books.rounds;
            cycDone = done;   // (the far test's t_s)
            const double taken = Step(h);
            if (stopInside)   // (a joined row found inside: the cycle's steps end at the last accepted state)
               return true;
            if (EvProfOn())   // (VPX_EVAL_PROF: the step's raw time and counts; the file rewritten every 20000 steps)
            {
               EvProf &ep = EP();
               ep.rawStep += __rdtsc() - epT0;
               ep.steps++;
               ep.rounds += books.rounds - epR0;
               if (ep.steps % 20000 == 0)
                  EpWrite();
            }
            if (ClampFile() != nullptr)
               ClampFlush();
            double stepUs = 0.0, inStep = 0.0;
            if (pf != nullptr)
            {
               stepUs = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - tStep).count();
               for (int i = 0; i < phN; i++)
                  inStep += Clock().us[i] - usIn[i];
            }
            if (books.failed || taken <= 0.0 || (++guard > 3000 && GroupFixedStepS() <= 0.0))
            {
               overWhy = books.failed ? 'F' : taken <= 0.0 ? 'Z' : 'G';   // why the cycle was lost: F a failed step, Z a step of no length, G 3000 steps
               return false;
            }
            done += taken;
            if (ev)   // hit_event F1: every item armed by this step but the prediction that set it and ended with no touch
            {
               if ((int)tpArmed.size() < ni)
                  tpArmed.resize((size_t)ni, 1);
               std::fill(tpArmed.begin(), tpArmed.end(), (char)1);
               if (evDisarm >= 0 && evDisarm < ni)
                  tpArmed[(size_t)evDisarm] = 0;
            }
            {
               PhaseScope ps(phAfter);
               afterStep();
            }
            if (pf != nullptr)
            {
               PhaseClock &c = Clock();
               // (the counts: attempts = BeginAttempt calls, every solve of the step incl. failed ones, the halvings' and the stop search's; evals = Eval calls;
               // lin_solves = SolveLinear calls; capsules: the hinge probes' capsule checks over the step)
               fprintf(pf, "%u,%ld,%.4f,%ld,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%ld,%ld,%ld,%ld,%ld\n", phaseMs, ++phaseStep, h * 1e6, books.rounds - rounds0, stepUs, c.us[phChoose], c.us[phBegin],
                       c.us[phProbeEval], c.us[phProbeOther], c.us[phEvalRest], c.us[phLinear], c.us[phPartAfter], stepUs - inStep, c.us[phAfter], c.us[phDiag],
                       c.n[phBegin], c.n[phEvalRest], c.n[phLinear], books.halvings - halv0, envStats.capsules - caps0);
               for (int i = 0; i < phN; i++)
               {
                  c.us[i] = 0.0;
                  c.n[i] = 0;
               }
            }
         }
         return true;
      }
      // A carried surface's point speed now, from the hit's columns
      V3 SurfaceSpeed(const Shape &sh, const Hit &hp) const
      {
         V3 vs;
         for (int j = 0; j < hp.nc; j++)
            vs = vs + hp.c[j].V() * part[sh.part]->Coord(hp.c[j].coord).rate;
         return vs;
      }
      // StepListDesign 8 (s8b): item k's kept pieces (Item::pk: the surface's own record, so an item's copies share it and none is copied); none in event mode
      RubberContact::PieceKeep *PK(const Item &it) const { return eventMode ? nullptr : it.pk; }
      // B1 (StepListDesign 8.4, 8.5): at the cycle's start, item k (a ball against a surface with a frame, KeptCentre) is open by its kept bound: its kept gap stands and
      // gapB = g0 - |c - c0| > 0 (KeptCand, the step start's own test): every point of the surface is farther than R, so no read decides its touch
      bool OpenByBound(const int k) const
      {
         const Item &it = item[k];
         return it.gapHas && it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && KeptCentre(k, it.gapCn) && KeptCand(k);
      }
      // After Configure: a part's own contact goes on as it was kept (stretch, memory); touching where its depth is above 0
      void SetShapeItem(const int k, const V3 &xi, const RubberContact::RollAngle &ra = RubberContact::RollAngle(),
                        const Hit *const kept = nullptr,   // reads piece 4: the item's valid kept read from the last cycle (null: none)
                        CompactRec *const held = nullptr,   // step 3a piece 3: a fixed surface's kept held record (SurfaceState::held), bound to item k; null: the group's own
                        const RubberContact::SlipMem *const sm = nullptr)   // friction_edge: the stretch's kept grip / slip record (null: none)
      {   // (the item's kept gap and pieces: the owner's, given before this call; none: Item() as Configure and AddShapeMidStep made it)
         rdSer++;   // (pr: an item made: its reads' inputs are new)
         Item &it = item[k];
         Hit hp;
         if (held != nullptr)
            cpP[k] = held;
         {
            CompactRec &r = Rec(k);   // one set per item per cycle (StepListDesign 9b): the cycle's set is built from this cycle's list, the first time the item presses
            r.on = r.open = r.openEnd = false;
            r.held.clear();
            r.links.clear();
         }
         it.xi = xi;
         it.gapSkip = it.gapRead = false;
         it.sm = sm != nullptr ? *sm : RubberContact::SlipMem();
         it.ra = ra;
         if (kept != nullptr)   // reads piece 4 (ReadsDesign 2): every input of the read unchanged since the last Accept: its result, and the step's start takes it
         {
            hp = *kept;
            SeedStart(k, hp);
            readStats.taken[ReadStats::kSetShape]++;
         }
         else if (!OpenByBound(k))   // (the cycle's start read: over this cycle's list, the item's set; B1, StepListDesign 8.4, 8.5: an untouched surface whose kept bound is
         {                           // above 0 (KeptCand) is not touching: no read, hp open)
            Probe(it, ball, hp, false);
            readStats.probed[ReadStats::kSetShape]++;
            // B1 (StepListDesign 15): the setup read before the cycle (not a mid-step join), untouched, of a surface with a frame: at this centre and pose it IS the gap, kept
            // as the item's kept gap by the steps' own setter (the first step takes the bound: skipped, or read per piece within reach)
            if (!cycOn && !(hp.delta > 0.0) && it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && KeptCentre(k, it.gapCn))
            {
               KeptSet(k, hp);
               it.gapSetup = true;
               pieceStats.setupKept[0]++;
            }
         }
         it.touching = hp.delta > 0.0;
         it.lasting = false;   // (lasting_rule: the caller restores it with the stretch)
         if (it.touching)
            TakeLaw(it, hp);
         else
         {
            it.xi = V3();
            it.sm = RubberContact::SlipMem();
            it.ra = RubberContact::RollAngle();
         }
      }

      // What set the last ChooseStep (diagnostics for the offline trace; always kept): the rule (0 hMax, 1 normal stiffness, 3 arrival,
      // 4 turning, 5 floor 0.1 us, 7 a steady contact's normal stiffness at omegaHRest, 8 a part: partRule is its own), the contact (-1 = none) and that
      // contact's values at the choice
      struct StepDiag
      {
         // rule: 1 the unsteady clock, 3 arrival, 4 turning, 5 the floor, 6 within d of a slow touch (slowTouch: omN its om, unsteadyVal its dE m, unsteadyLim its swing A m),
         // 7 steady clock, 8 a part's rule (partRule), 9 a predicted touch, 20 an event point; an entry's own + 10
         int rule = 0, item = -1, partRule = -1;
         double delta = 0.0, dDot = 0.0, omN = 0.0;
         int unsteady = 0;                   // the steady test the contact failed, the first in order: 0 none (steady, or no test), 1 closing speed, 2 acceleration, 3 slip
         double unsteadyVal = 0.0, unsteadyLim = 0.0;   // that test's value and limit (m/s, m/s^2, m/s)
         int entry = -1;                     // >= 0: the contact's entry (Hit::en, step pieces) that set the step; rule is then its own + 10 (11 stiffness, 13 arrival, 17 steady clock); delta and dDot its
         // lasting_rule (VPX_STEP_RULE): the contact that would have set the step under the old rule (the contacts' rules only; a part's rule is not in it), that step (s),
         // its lasting state (-1 not tested, 0 a hit, 1 lasting) and its E_vib, E_unload (J)
         int oldItem = -1, oldLasting = -1;
         double oldH = 0.0, oldEVib = 0.0, oldEUnload = 0.0;
      };
      mutable StepDiag diag;
      mutable bool stepLasting = false;   // lasting_rule: the step ChooseStep chose has a lasting contact (its halvings are booked apart)

      // lasting_rule: the slow balance depth on law L, F(d) = f (F rising from 0). Newton from above the root (F convex in the Hertz part: it comes down to it), bisection as its net
      static double BalanceDepth(const Item &L, const double f)
      {
         if (!(f > 0.0) || !(L.kH > 0.0))
            return 0.0;
         double hi = std::pow(f / L.kH, 2.0 / 3.0) + (L.kb > 0.0 ? f / L.kb : 0.0);   // above the root: a layer only makes it shallower; the bend's share in series
         if (L.cL > 0.0)
            hi = std::min(hi, L.hL * (1.0 - 1e-9));
         double lo = 0.0, d = hi;
         for (int i = 0; i < 100; i++)
         {
            const double r = L.F(d) - f;
            (r > 0.0 ? hi : lo) = d;
            if (std::fabs(r) <= 1e-13 * f)
               break;
            const double k = L.K(d);
            double dn = k > 0.0 ? d - r / k : 0.5 * (lo + hi);
            if (!(dn > lo && dn < hi))
               dn = 0.5 * (lo + hi);
            if (std::fabs(dn - d) <= 1e-15 * d)
               break;
            d = dn;
         }
         return d;
      }
      // the depth an approach at closing speed v reaches on law L (all the closing energy into the squash): the stiffness while it lasts (ChooseStep; touch_predict's size d)
      double ReachDepth(const Item &L, const double v) const { return ReachDepth(L, v, L.mRed); }
      double ReachDepth(const Item &L, const double v, const double mRed) const   // (mRed: the mass the touch meets, a part's body with the ball's: ChooseStep's L.mRed)
      {
         const double eC = 0.5 * mRed * v * v;
         double lo = std::pow(2.5 * eC / L.kH, 0.4);   // the Hertz spring alone; a layer only makes it shallower
         if (L.cL > 0.0)
         {
            double hi = std::min(lo, L.hL);
            lo = 0.0;
            for (int r = 0; r < 50 && hi - lo > 1e-4 * hi; r++)
            {
               const double mid = 0.5 * (lo + hi);
               (L.V(mid) < eC ? lo : hi) = mid;
            }
         }
         if (L.kb > 0.0)   // springs in series (the bend): the closing energy shared by them, the squash the Hertz part of it
         {
            const double cS = 1.0 / L.kb;
            double uLo = 0.0, uHi = lo;
            for (int r = 0; r < 30 && uHi - uLo > 1e-3 * uHi; r++)
            {
               const double u = 0.5 * (uLo + uHi), f = L.kH * u * std::sqrt(u);
               (0.4 * f * u + 0.5 * f * f * cS < eC ? uLo : uHi) = u;
            }
            const double fE = L.kH * uHi * std::sqrt(uHi);
            lo = uHi + (L.kb > 0.0 ? fE / L.kb : 0.0);   // (the bend is in the depth; the part's give is in its solved angle, not in the depth)
         }
         return lo;
      }

      // touch_predict (runs/2026-11-22-touch-predict/design.md 2.1, 2.3): a ball not touching a fixed surface (an item or a static piece entry), a moving part's surface (an item, or
      // an entry: 2.1b, 2.2) or another ball (2.1b, 2.6). ChooseStep writes one per such item or entry it predicted; the next Step reads them while the positions
      // are the same (tpStamp == stamp): nothing else is kept between steps
      enum TouchKind { tkFixed = 0, tkPart = 1, tkPair = 2 };
      struct TouchPred
      {
         int k = -1, e = -1;      // the item and its entry (-1 the object)
         int kind = tkFixed;
         double gap = 0.0, v = 0.0, a = 0.0, d = 0.0;   // at the step's start: gap (m), closing speed (m/s), closing acceleration (m/s^2), the law's squash d at the arrival speed (m)
         double t = 0.0, hToday = 0.0;   // the predicted touch time d/2 short (inf: none), and today's limit for the item (the net: max(0.5 gap / v, its clock))
         double mRed = 0.0;       // the mass the touch meets (ChooseStep's L.mRed): d at the end's closing speed
         V3 n;                    // its normal at the start (the end's closing speed is taken along it)
         int nc = 0;              // a part's surface: its columns at the start, each as the group's coordinate (coordOff + coord) and its point speed per unit rate along n
         int cc[7] = {};          // (a part's entry: one column, column 0, with the entry's own slope)
         double cn[7] = {};
         bool past = false;       // (Step: went back this step, past or dipping (TouchEnd): its end traced on each later solve)
         bool cid = false;        // contact_identity (piece 2a): a touching item's entry
      };
      mutable std::vector<TouchPred> tpList;
      mutable long tpStamp = -1;
      mutable int tpSet = -1;     // the prediction that set the step (-1 none) and its h
      mutable double tpH = 0.0;
      bool tpCounted = false;     // (Step: the step's prediction is counted once)
      // hit_event (design 3.11 F1-F4): on with touch_predict and lasting_rule, never under VPX_GROUP_HFIX
      bool EvOn() const { return set.hitEvent && set.touchPredict && set.lastingRule && GroupFixedStepS() <= 0.0; }
      struct EvTouch { int k; double v, mRed; };   // a touch the accepted step ended on: its item, closing speed at the end (m/s), the mass it meets (kg)
      mutable std::vector<EvTouch> evNew;   // (TouchEnd: the last solve's touches; the step's own once accepted)
      mutable int evDisarm = -1;            // (TouchEnd: the prediction that set the step, not touched at its end: disarmed for the next step)
      mutable std::vector<char> tpArmed;    // per item: its prediction may set a step (F1: off after its own step ended without its touch, until a step that did not end on it)
      static constexpr int kEvBacks = 8;    // go-backs after which a past touch is taken where it is
      // the running event: eventMode (Step: a touch in a point is landed, F3), members (evMem: 0 none, 1 member, 2 landed this point: not judged at it), each member's frozen
      // frame (F2: the Hit probed at the point's start and the ball centres then; re-taken at each point's start)
      bool eventMode = false;
      std::vector<char> evMem;
      std::vector<int> evLanded;   // (Step: items landed in this point)
      struct EvFrozen { bool on = false; Hit H; V3 cA, cB; };
      std::vector<EvFrozen> evFz;
      // local_hit: a hit handed to the lasting path in this cycle (the cycle's later hits on event points); the local problem, its contacts' laws; scratch
      bool lhHanded = false;
      long lhLastSteps = 0;   // (build 2 counters: the last local hit's steps)
      LhCarry *lhLastSaved = nullptr;   // (build 4: the carry the last LocalHit saved, for its time; nullptr: it ended)
      int lhKs[LhSolve::kC] = {};       // (build 4: a resumed hit's contacts' items, LhCarryIn to LocalHit)
      LhSolve lhS;
      LhPair lhP;                       // (build 5: the pair hit's problem, a resumed one's carry, its contacts' items, the carry the last LocalPair saved)
      LhPairCarry lhPCr;
      int lhPKs[LhPair::kC] = {};
      LhPairCarry *lhPLastSaved = nullptr;
      Item lhL[LhSolve::kC];
      std::vector<char> lhNew;
      std::vector<int> lhNearK;
      std::vector<double> lhNearD;
      // compact_contact (StaticSurfaceDesign 11, step 3a; the held read for any number of features, heldplan 3 of 2026-12-11, piece A): an item's record (CompactRec, namespace
      // scope; its fields there). Held: a fixed surface pressed at the attempt's start, read by its features: its held set taken once per cycle (brief_heldA2; Shape::HeldSet:
      // every listed feature the ball can reach this cycle, no count limit), c0 the ball's query centre, gap2 the square of its travel bound; each end and mid read is the read
      // over that set (Shape::HeldRead: each held feature's own test, its node, the merge and patches every round; no list walk) while the trial stays within the cycle's reach;
      // outside it the record ends (today's read for the rest of the attempt, counted: a fault of the reach bound); a trial where no held feature presses takes today's read
      // (counted). The step's start: the written result (its entries over its list, StartEntriesKept) or the held read (its entries over the held set, HeldStart). Open (step 3a piece 2, brief_held2.md):
      // a fixed surface pressing nothing at the attempt's start, gap0 = -d0 its start read's gap (the nearest listed point's distance less R, within the list's completeness: the
      // unpressed read, FeatureProbe's rho_n), H that read; openEnd: its end read open too (no touch prediction reads its end gap's value). Step 3a piece 3: item k's record is
      // cpP[k], a fixed surface's kept one bound by SetShapeItem, else (null) the group's own cpOwn[k], reset at Configure
      mutable Buf<CompactRec *> cpP;
      mutable std::vector<CompactRec> cpOwn;
      CompactRec &Rec(const int k) const
      {
         CompactRec *const p = cpP[k];
         if (p != nullptr)
            return *p;
         if ((int)cpOwn.size() < ni)
            cpOwn.resize((size_t)ni);
         return cpOwn[(size_t)k];
      }
      // a pressed record's read over its set stands at ball positions bs: on (pressed and touching at its attempt's start; open never: built per step), its set built this cycle
      // (the set is the cycle's: one per item per cycle, StepListDesign 9) and the centre within the list's reach (|c - c0| < reach: the same one comparison as its reads)
      bool HeldKeep(const int k, const CompactRec &r, const Ball *bs) const
      {
         if (!r.on || r.open || r.held.empty())   // (lead review of phase 1: an open record is built again at every step's start from its fresh read, held2's rule:
            return false;                         // touch prediction reads its gap's value there, so that read stays a full read)
         const V3 a = HeldC(item[k], bs[item[k].a].c, nullptr) - r.c0;
         return a.Dot(a) < r.gap2;
      }
      // brief_heldC: item k's cycle list (a slide mesh's held query: CycleList's, this cycle's), null none (not built this cycle, a fixed surface or a ball pair)
      const NearList *HeldList(const int k) const
      {
         const Item &it = item[k];
         if (!cycOn || it.b >= 0 || it.s < 0 || shape[it.s] == nullptr || shape[it.s]->part < 0 || (size_t)k >= cycHas.size() || cycHas[(size_t)k] != 1
             || cycAS[(size_t)k] != std::make_pair(it.a, it.s) || !(cycL[(size_t)k].r >= 0.0))
            return nullptr;
         return &cycL[(size_t)k];
      }
      // brief_heldC: the centre a held record is read in: a fixed surface's the ball's centre c; a slide mesh's its rest-frame centre (Shape::RestCentre), its part's coordinates
      // moved by mv (the part's own, from its first; null: where they are), the probe's own centre (SlideMesh::Probe)
      V3 HeldC(const Item &it, const V3 &c, const double *const mv) const
      {
         V3 cr = c;
         if (shape[it.s]->part >= 0)
            shape[it.s]->RestCentre(c, mv, cr);
         return cr;
      }
      // brief_heldC: a held read's trial: a slide mesh's coordinates at q (qEnd, qMid; null: where they are), null for a fixed surface
      const double *HeldMove(const Item &it, const double *const q) const { return q != nullptr && shape[it.s]->part >= 0 ? q + coordOff[shape[it.s]->part] : nullptr; }
      static bool CompactCheckOn() { static const bool on = []() { const char *const e = getenv("VPX_COMPACT_CHECK"); return e != nullptr && atoi(e) != 0; }(); return on; }
      // VPX_COMPACT_CHECK (step 3a piece 1): a fixed surface's end + mid read pairs while compact_contact is on: 0 held (both), 1 full (by the surface's read, those after a fall
      // back and those with a read where no held feature pressed included), 2 fell back (a record ended by a trial outside its radius), 3 open (piece 2: both open, or the mid open
      // and the end read); logged together at 1, 2, 4, ... of their sum
      static void CpTally(const int i, const unsigned ms)
      {
         static std::atomic<long long> n[4];
         const long long was = n[0].load() + n[1].load() + n[2].load() + n[3].load();
         n[i].fetch_add(1);
         const long long c = was + 1;
         if (was == 0 || (c ^ was) > was)
            PLOGI << "compact_contact check tally: read pairs compact " << n[0].load() << ", open " << n[3].load() << ", full " << n[1].load() << ", fell back " << n[2].load() << " (table time " << ms << " ms)";
      }
      static void CpCount(std::atomic<long long> &n, const long long add, const char *what, const unsigned ms)   // running totals, logged at 1, 2, 4, ... (the bench never closes the table)
      {
         if (add <= 0)
            return;
         const long long was = n.fetch_add(add), c = was + add;
         if (was == 0 || (c ^ was) > was)
            PLOGI << "compact_contact: " << c << " " << what << " (table time " << ms << " ms)";
      }
      // compact_contact: item k's record at an attempt's start from its start read h0 (fromNow: the step-start read with the other pieces' entries): its state open (below)
      // or pressed: a fixed surface or slide mesh touching and pressed at the start (any patches and pieces; no union, no columns), read over its set for the cycle (one per item
      // per cycle, StepListDesign 9: Shape::HeldSet, every feature of its search list with its role, built the first time it presses in the cycle and kept to the cycle's
      // end; a touch or release changes the state, never the set). The state stands while the read stands (HeldKeep) and the touch state is the one it was set with. The
      // check mode tests every read against today's (VPX_COMPACT_CHECK)
      void CompactBegin(const int k, const Hit &h0, const bool fromNow)
      {
         rdSer++;   // (pr: a record begun changes its item's reads)
         CompactRec &r = Rec(k);
         const Item &it = item[k];
         static std::atomic<long long> nKept { 0 }, nEnd { 0 }, nBuilt { 0 }, nList { 0 }, nFeat { 0 }, nNone { 0 };
         if (set.compactContact && HeldKeep(k, r, ball) && it.touching == r.touch)   // the state stands: nothing to set
         {
            CpCount(nKept, 1, "pressed records standing at an attempt's start", pfMs);
            return;
         }
         if (r.on && !r.open)
            CpCount(nEnd, 1, "pressed records whose state changed at an attempt's start (touch, or the centre outside the reach: its set kept)", pfMs);
         r.on = false;
         r.open = false;
         r.openEnd = false;   // (every field a record is hashed by is set at every attempt, none left from an earlier state: brief_snap.md item 1)
         r.heldNow = false;
         r.touch = it.touching;
         r.R = ball[it.a].R;
         if (!set.compactContact || !fromNow)
            return;
         // step 3a piece 2, open (brief_held2.md; lead 26): a fixed surface not touching whose start read presses nothing, gap0 = -d0 > 0 (its nearest listed point's distance
         // less R; the list's completeness inside it: FeatureProbe's rho_n; -1 the probe's 'not there', not taken). A distance is 1-Lipschitz in c, so while |c - c0| < gap0 every
         // point of the surface is farther than R from c and the read presses nothing: its answer is open with no read (Eval takes it off on d1, dm <= 0, as the full read's).
         // The end gap's value is read by touch prediction (ChooseStep's HermiteDips on gEnd = -d1): an item with a prediction this step keeps its end read (openEnd false)
         // brief_heldC: a slide mesh read by its features (Shape::HeldSlide) as a fixed surface, in its rest frame (HeldC): its one column (n . a) is its read's, unchanged
         // brief_wireB: a hinge side's table (HeldSlide; Shape::HeldWire: its turning frame) the same, in its body frame (HeldC); its one column (the angle's) is its read's, unchanged
         const bool slide = it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && shape[it.s]->HeldSlide();
         // (bat step 2a, brief_bat2a: a part's table read writes every column its full read writes (GroupHeldColumns: a slide's one, a hinge side's turn, a bat's turn and pivot), so a
         // slide takes one column or more; a fixed surface none)
         const bool src = it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && (shape[it.s]->part < 0 || slide) && (slide ? h0.nc >= 1 : h0.nc == 0);   // (a hinge side's table: slide too)
         if (src && !it.touching && h0.delta < 0.0 && h0.delta > -1.0 && !(eventMode && k < (int)evFz.size() && evFz[(size_t)k].on))
         {
            bool tp = false;
            for (const TouchPred &p : tpList)
               tp = tp || p.k == k;
            r.on = true;
            r.open = true;
            r.openEnd = !tp;
            r.H = h0;
            r.H.ne = 0;
            r.c0 = HeldC(it, ball[it.a].c, nullptr);
            r.gap2 = h0.delta * h0.delta;
            return;
         }
         if (!src || !it.touching)
            return;
         if (eventMode && k < (int)evFz.size() && evFz[(size_t)k].on)
            return;
         if (!(h0.delta > 0.0))
            return;
         // the item's set (StepListDesign 9b-9c): its search's list for the cycle (a fixed mesh's finder list: c0 its query centre, reach its travel bound; a slide mesh's or
         // hinge side's cycle list, its rest or body frame, reach with the part's own move in the cycle), its roles, humps and links built here the first time the item
         // presses in the cycle (held empty: not built yet; SetShapeItem and a list remade inside the cycle empty it), kept to the cycle's end. The ball within the reach.
         V3 c0;
         double reach = 0.0;
         if (r.held.empty())
         {
            ContactList::HeldLinks().clear();   // (contact identity 2b-1: the set writes its links)
            const int nl = shape[it.s]->HeldSet(r.held, c0, reach, HeldList(k));
            if (nl < 0 || r.held.empty())
            {
               r.held.clear();
               CpCount(nNone, 1, "pressed records with no set (no list, or nothing in it)", pfMs);
               return;
            }
            r.links.assign(ContactList::HeldLinks().begin(), ContactList::HeldLinks().end());
            pieceStats.setBuilt++;
            CpCount(nBuilt, 1, "item sets built (roles, humps, links: once per item per cycle)", pfMs);
            CpCount(nList, nl, "listed features of the object at the set builds (sum)", pfMs);
            CpCount(nFeat, (long long)r.held.size(), "features in the sets built (sum, humps included)", pfMs);
         }
         else if (!shape[it.s]->HeldQuery(c0, reach, HeldList(k)))   // (the set's list: its query centre and reach, unchanged inside the cycle)
            return;
         const V3 a = HeldC(it, ball[it.a].c, nullptr) - c0;
         if (!(a.Dot(a) < reach * reach))
         {
            CpCount(nNone, 1, "pressed records not on: the ball outside its list's reach at an attempt's start (a fault of the reach bound)", pfMs);
            return;
         }
         r.on = true;
         r.c0 = c0;
         r.gap2 = reach * reach;
      }
      // a probe's resets of a kept and reused hit (Probe's, and the held read's before it writes)
      static void ProbeClear(Hit &hp)
      {
         hp.ne = 0;   // (step pieces: hits are kept and reused; only ProbeStart writes entries)
         hp.npp = 0;   // (entries_one_place: only a flipper's or hinge side's TableHit writes its passes and seg)
         hp.pseg = -1;
         hp.kb = 0.0;
         hp.ktb = 0.0;
         hp.nc = 0;   // (hits are kept and reused: a fixed surface writes no columns, and must not inherit a carried one's)
         hp.nh = 0;   // (the turning term's block: only the jet bumper's probes write it, skirt, ring and centre body)
         hp.npat = 0;   // (patch_friction: a static surface writes its patches)
         hp.nn = hp.nl = 0;   // (contact identity 2b-1: a static surface writes its pressed nodes)
         hp.one.s = 0.0;   // (push_average: a static surface writes its single peak)
         hp.gapFloor = -1.0;   // (a static surface's 'not there' writes its gap's floor)
         hp.off = false;       // (a switched-off surface says so)
      }
      // compact_contact: item k's read at the trial positions bs from its held record (Shape::HeldRead over its held set): 0 outside the cycle's reach (today's read takes it,
      // the record ends), 1 the held read in h, 2 inside it but no held feature presses (today's read for this trial). Counted (pieceStats): the reads and the held features they walk
      // brief_heldC: q the trial's coordinates (qEnd, qMid; null: where they are now), a slide mesh's read in its rest frame there (HeldC, Shape::trial)
      // inside: the trial's centre within the record's reach (the caller's one test, HeldInReach or ProbeMove's own)
      int CompactRead(const int k, const Ball *bs, Hit &h, const double *const q, const bool inside) const
      {
         const CompactRec &r = Rec(k);
         const Item &it = item[k];
         const Ball &A = bs[it.a];
         const double *const mv = HeldMove(it, q);
         if (!inside)
            return 0;
         ProbeClear(h);
         shape[it.s]->trial = mv;
         const bool listed = nearOn && it.nearK >= 0 && shape[it.s]->part >= 0;   // (brief_wireB: a part's read takes the list the full read takes here, Probe's rule: a hinge's far floor)
         if (listed)
            part[shape[it.s]->part]->nearNow = &nearL[(size_t)it.nearK];
         // (pr: the item's kept pieces, read only, as every trial's read takes them: a held piece whose bound says it cannot press is not tested, CoreSurf::FeatureReadHeld)
         RubberContact::PieceKeep *const pk = PK(it);
         RubberContact::PieceKeep *const pkWas = RubberContact::g_pieceKeep;
         if (pk != nullptr && !pk->renew)
         {
            pk->check = CarryCheckOn();
            RubberContact::g_pieceKeep = pk;
         }
         const bool on = shape[it.s]->HeldRead(A.c, A.R, r.held, h);
         RubberContact::g_pieceKeep = pkWas;
         if (listed)
            part[shape[it.s]->part]->nearNow = nullptr;
         shape[it.s]->trial = nullptr;
         pieceStats.setReads++;   // (one set per item per cycle: the pressed reads and the pieces they walk)
         pieceStats.setPieces += (long)r.held.size();
         return on ? 1 : 2;
      }
      // item k's trial centre (bs, a part's coordinates q; null: now) within its record's reach (CompactRead's 'inside')
      bool HeldInReach(const int k, const Ball *bs, const double *const q) const
      {
         const CompactRec &r = Rec(k);
         const Item &it = item[k];
         const V3 a = HeldC(it, bs[it.a].c, HeldMove(it, q)) - r.c0;
         return a.Dot(a) < r.gap2;
      }
      // the check class of a held read h: 0 one piece, 2 several pieces in one patch, 3 several patches (1: open)
      static int HeldClass(const Hit &h) { return h.npat > 1 ? 3 : h.npc > 1 ? 2 : 0; }
      // step 3a piece 3 (brief_held4.md): item k's read at a step's start (SlowForces) IS its pressed record's read over its set while that stands (HeldKeep): no full read.
      // Heldplan piece B (brief_heldA2): its step start's entries over the set (Shape::HeldStartEntries). An open item's start read stays a read (touch prediction reads its
      // gap's value). The cycle's start reads in full (SetShapeItem: the set is not built yet). False: none, today's read
      bool HeldStart(const int k, Hit &h) const
      {
         if (!set.compactContact)
            return false;
         const CompactRec &r = Rec(k);
         if (!HeldKeep(k, r, ball))
            return false;
         if (CompactRead(k, ball, h, nullptr, HeldInReach(k, ball, nullptr)) != 1)
            return false;
         const Item &it = item[k];
         shape[it.s]->HeldStartEntries(ball[it.a].c, ball[it.a].R, r.held, h);
         if (CompactCheckOn())
            CompactCheck(it, ball, h, "step start", HeldClass(h), true);
         return true;
      }
      // the first field in which hit a differs from hit b, null none (lengths by more than 1e-12 m, unit vectors and the gradient by more than 1e-9, counts, ids, signs and
      // kinds exactly): every field the static read writes (SurfaceShape::ProbeTail, HitPatches, Held): depth, normal, gradient, the radius raw and held, kb, ktb, turning
      // distance, the gap's floor, the counts (peaks, Hessian, terms, columns, patches, pieces), each peak and pass term (s, d, r, n, t, k2, own) or the one peak, each patch's
      // depth, normal, gradient, pieces and its deepest piece's geometry (gk, ga, gb, gc, ktG, ktW, ktS), each piece's id, depth, normal, geometry and neighbours, the seg
      // exact (pr: the reuse check): every tolerance 0, the fields equal bit for bit
      static const char *HeldDiff(const Hit &a, const Hit &b, const bool exact = false)
      {
         const double t12 = exact ? 0.0 : 1e-12, t9 = exact ? 0.0 : 1e-9;
         const auto B = [](const double x, const double y) { return std::memcmp(&x, &y, sizeof x) != 0; };   // (exact: the bits)
         const auto BV = [&](const V3 &x, const V3 &y) { return B(x.x, y.x) || B(x.y, y.y) || B(x.z, y.z); };
         const auto L = [&](const double x, const double y) { return exact ? B(x, y) : !(std::fabs(x - y) <= t12); };
         const auto U = [&](const V3 &x, const V3 &y) { return exact ? BV(x, y) : !((x - y).Length() <= t9); };
         const auto P = [&](const V3 &x, const V3 &y) { return exact ? BV(x, y) : !((x - y).Length() <= t12); };
         const auto T = [&](const RubberContact::PeakTerm &x, const RubberContact::PeakTerm &y) {
            return x.s != y.s || L(x.d, y.d) || L(x.r, y.r) || U(x.n, y.n) || U(x.t, y.t) || L(x.k2, y.k2) || (x.own >= 0) != (y.own >= 0);
         };
         if (L(a.delta, b.delta))
            return "delta";
         if (U(a.n, b.n))
            return "n";
         if (!(std::fabs(a.grad - b.grad) <= t9))
            return "grad";
         if (L(a.reff, b.reff))
            return "reff";
         if (L(a.rawReff, b.rawReff))
            return "rawReff";
         if (L(a.kb, b.kb) || L(a.ktb, b.ktb))
            return "kb / ktb";
         if (L(a.curvDist, b.curvDist))
            return "curvDist";
         if (L(a.gapFloor, b.gapFloor))
            return "gapFloor";
         if (a.np != b.np || a.nh != b.nh || a.nc != b.nc)
            return "np / nh / nc";
         {   // brief_wireB: the turning term's block (hs over the centre and columns, the normal's slope tn, each column's point speed and spin slopes tv, tw), relative to its size
            const auto Lr = [&](const double x, const double y) { return !(std::fabs(x - y) <= t12 * std::max(1.0, std::max(std::fabs(x), std::fabs(y)))); };
            for (int i = 0; i < a.nh; i++)
               for (int j = 0; j < a.nh; j++)
                  if (Lr(a.hs[i][j], b.hs[i][j]))
                     return "hs";
            for (int i = 0; i < 3; i++)
               for (int j = 0; j < a.nh; j++)
                  if (Lr(a.tn[i][j], b.tn[i][j]))
                     return "tn";
            for (int c = 0; a.nh > 0 && c < std::min(a.nc, 2); c++)
               for (int i = 0; i < 3; i++)
                  for (int j = 0; j < a.nh; j++)
                     if (Lr(a.tv[c][i][j], b.tv[c][i][j]) || Lr(a.tw[c][i][j], b.tw[c][i][j]))
                        return "tv / tw";
         }
         for (int j = 0; j < a.nc; j++)   // (brief_heldC: a slide mesh's column, its coordinate, slope n . a, point speed and spin)
            if (a.c[j].coord != b.c[j].coord || !(std::fabs(a.c[j].slope - b.c[j].slope) <= t9) || U(a.c[j].V(), b.c[j].V()) || U(a.c[j].W(), b.c[j].W()))
               return "column";
         if (a.off != b.off)
            return "off";
         if (a.np == 0 && T(a.one, b.one))
            return "one";
         for (int j = 0; j < a.np; j++)
            if (T(a.pk[j], b.pk[j]))
               return "pk";
         // P2b: a ring's own store entries (HitPeaks::own, OwnTake: a term's own Hessian M, a patch's two grip slope entries ktGrads), a's entry x against b's y, each value relative
         // to the larger of the two matrices' largest entries (a presence apart is T's or the patch geometry's)
         const auto Own = [&](const int x, const int y) {
            if (x < 0 || y < 0 || x >= a.pk.nOwn || y >= b.pk.nOwn)
               return false;
            const std::array<double, 9> &p = a.pk.own[(size_t)x], &q = b.pk.own[(size_t)y];
            double sc = 0.0;
            for (int e = 0; e < 9; e++)
               sc = std::max(sc, std::max(std::fabs(p[e]), std::fabs(q[e])));
            for (int e = 0; e < 9; e++)
               if (!(std::fabs(p[e] - q[e]) <= t12 * sc))
                  return true;
            return false;
         };
         if (a.np == 0 && Own(a.one.own, b.one.own))
            return "own M";
         for (int j = 0; j < a.np; j++)
            if (Own(a.pk[j].own, b.pk[j].own))
               return "own M";
         if (a.npat != b.npat || a.npc != b.npc)
            return "patches / pieces";
         for (int j = 0; j < a.npat; j++)
         {
            const HitPatch &x = a.pat[j], &y = b.pat[j];
            if (L(x.d, y.d))
               return "patch d";
            if (U(x.n, y.n))
               return "patch n";
            if (!(std::fabs(x.grad - y.grad) <= t9))
               return "patch grad";
            if (x.p0 != y.p0 || x.pn != y.pn)
               return "patch pieces";
            if (x.gk != y.gk || P(x.ga, y.ga) || P(x.gb, y.gb) || x.gc != y.gc || x.ktG != y.ktG || x.dnG != y.dnG || L(x.ktW, y.ktW) || L(x.ktS, y.ktS))
               return "patch geometry";
            if (x.ktG >= 0 && (Own(x.ktG, y.ktG) || Own(x.ktG + 1, y.ktG + 1)))   // (P2b: a ring patch's grip slopes and its normal's slope, values)
               return "ktGrads";
         }
         for (int j = 0; j < a.npc; j++)
         {
            const RubberContact::PieceData &x = a.pd[j], &y = b.pd[j];
            if (a.pc[j] != b.pc[j])
               return "piece id";
            if (L(x.d, y.d))
               return "piece d";
            if (U(x.n, y.n))
               return "piece n";
            if (x.g.kind != y.g.kind || P(x.g.a, y.g.a) || P(x.g.b, y.g.b) || P(x.g.c, y.g.c) || x.g.reg != y.g.reg || x.g.cur != y.g.cur)
               return "piece geometry";
            if (x.nbA != y.nbA || x.nbB != y.nbB || x.nbC != y.nbC || x.nbD != y.nbD)
               return "piece neighbours";
         }
         if (a.seg != b.seg)
            return "seg";
         if (!exact)
            return nullptr;
         // exact (fin B1): every other field a read writes, within its counts, bit for bit
         if (B(a.grad, b.grad))
            return "grad bits";
         if (B(a.rawKb, b.rawKb) || B(a.rawKtb, b.rawKtb))
            return "rawKb / rawKtb";
         if (a.fOn != b.fOn || BV(a.fx, b.fx) || BV(a.fy, b.fy) || BV(a.fz, b.fz) || BV(a.fp, b.fp))
            return "frame";
         for (int j = 0; j < a.nc; j++)
            for (int e = 0; e < 3; e++)
               if (B(a.c[j].slope, b.c[j].slope) || B(a.c[j].v[e], b.c[j].v[e]) || B(a.c[j].w[e], b.c[j].w[e]))
                  return "column bits";
         for (int i = 0; i < a.nh; i++)
            for (int j = 0; j < a.nh; j++)
               if (B(a.hs[i][j], b.hs[i][j]) || (i < 3 && B(a.tn[i][j], b.tn[i][j])))
                  return "hs / tn bits";
         for (int c = 0; c < a.nh - 3; c++)
            for (int i = 0; i < 3; i++)
               for (int j = 0; j < a.nh; j++)
                  if (B(a.tv[c][i][j], b.tv[c][i][j]) || B(a.tw[c][i][j], b.tw[c][i][j]))
                     return "tv / tw bits";
         const auto TE = [&](const RubberContact::PeakTerm &x, const RubberContact::PeakTerm &y) {
            return B(x.s, y.s) || B(x.d, y.d) || B(x.r, y.r) || BV(x.n, y.n) || BV(x.t, y.t) || B(x.k2, y.k2) || x.own != y.own;
         };
         if (TE(a.one, b.one))
            return "one bits";
         for (int j = 0; j < a.np; j++)
            if (TE(a.pk[j], b.pk[j]))
               return "pk bits";
         if (a.pk.nOwn != b.pk.nOwn)
            return "nOwn";
         for (int x = 0; x < a.pk.nOwn; x++)
            for (int e = 0; e < 9; e++)
               if (B(a.pk.own[(size_t)x][e], b.pk.own[(size_t)x][e]))
                  return "own bits";
         for (int j = 0; j < a.npat; j++)
         {
            const HitPatch &x = a.pat[j], &y = b.pat[j];
            if (B(x.grad, y.grad))
               return "patch grad bits";
         }
         if (a.nn != b.nn || a.nl != b.nl)
            return "nn / nl";
         for (int j = 0; j < a.nn; j++)
         {
            const ContactList::Node &x = a.nd[j], &y = b.nd[j];
            if (x.id != y.id || x.kind != y.kind || B(x.d, y.d) || B(x.g, y.g) || BV(x.n, y.n) || BV(x.p, y.p) || BV(x.nr, y.nr))
               return "node";
         }
         for (int j = 0; j < a.nl; j++)
            if (a.lk[j].a != b.lk[j].a || a.lk[j].b != b.lk[j].b)
               return "link";
         if (a.ne != b.ne)
            return "ne";
         for (int j = 0; j < a.ne; j++)
         {
            const HitEntry &x = a.en[j], &y = b.en[j];
            if (B(x.d, y.d) || BV(x.n, y.n) || B(x.slope, y.slope) || x.own != y.own || x.id != y.id || x.keep != y.keep)
               return "entry";
         }
         if (a.npp != b.npp || a.pseg != b.pseg)
            return "npp / pseg";
         for (int j = 0; j < a.npp; j++)
            if (TE(a.pp[j], b.pp[j]))
               return "pp";
         return nullptr;
      }
      // VPX_COMPACT_CHECK (diagnostic): today's read beside a compact one, counted by class: 1 open (the full read must press nothing too, a pressed one is a miss); a held
      // read (heldplan 4) 0 one piece, 2 several pieces in one patch, 3 several patches: every field the read writes compared (HeldDiff), the field logged; a miss = a field
      // apart (the first 20 logged, then at 2^n)
      // brief_heldC: source 'slide' (a slide mesh's record, its read at the trial's coordinates q: qEnd, qMid; null where they are) counted apart from the fixed surfaces' ('static');
      // brief_heldB: source 'tube' (a static tube's record: Shape::HeldTube) apart too
      // brief_wireB: source 'wire' (a hinge's wire shape: Shape::HeldWire) apart too; its reference reads the list the full read takes there (Probe's rule; a written step start's:
      // the list of the attempt that wrote it, written), and its entries (the hinge's table read writes them in every read) are compared at every read as at a step start
      void CompactCheck(const Item &it, const Ball *bs, const Hit &hc, const char *where, const int cls, const bool entriesIn = false, const double *const q = nullptr, const bool written = false) const
      {
         static std::atomic<long long> nChk { 0 }, nMiss { 0 }, nOpen { 0 }, nCls[4][4], nMissCls[4][4];
         static const char *const clsChk[4][4] = { { "compact reads checked, class one piece", "compact reads checked, class open", "compact reads checked, class several pieces in one patch",
                                                     "compact reads checked, class several patches" },
                                                   { "compact reads checked, source slide, class one piece", "compact reads checked, source slide, class open",
                                                     "compact reads checked, source slide, class several pieces in one patch", "compact reads checked, source slide, class several patches" },
                                                   { "compact reads checked, source tube, class one piece", "compact reads checked, source tube, class open",
                                                     "compact reads checked, source tube, class several pieces in one patch", "compact reads checked, source tube, class several patches" },
                                                   { "compact reads checked, source wire, class one piece", "compact reads checked, source wire, class open",
                                                     "compact reads checked, source wire, class several pieces in one patch", "compact reads checked, source wire, class several patches" } };
         static const char *const clsMiss[4][4] = { { "check misses, class one piece", "check misses, class open", "check misses, class several pieces in one patch",
                                                      "check misses, class several patches" },
                                                    { "check misses, source slide, class one piece", "check misses, source slide, class open",
                                                      "check misses, source slide, class several pieces in one patch", "check misses, source slide, class several patches" },
                                                    { "check misses, source tube, class one piece", "check misses, source tube, class open",
                                                      "check misses, source tube, class several pieces in one patch", "check misses, source tube, class several patches" },
                                                    { "check misses, source wire, class one piece", "check misses, source wire, class open",
                                                      "check misses, source wire, class several pieces in one patch", "check misses, source wire, class several patches" } };
         const int src = shape[it.s]->part >= 0 ? (shape[it.s]->HeldWire() ? 3 : 1) : shape[it.s]->HeldTube() ? 2 : 0;   // (brief_heldB: source 'tube', a static tube's record; brief_wireB 'wire')
         const bool entries = entriesIn || src == 3;
         Hit l;
         shape[it.s]->trial = HeldMove(it, q);   // (a slide mesh: today's read at the same coordinates)
         // (a slide mesh outside an attempt, a step start: today's read on its cycle list, as the attempt's reads that wrote its result; the tree's node order differs)
         // (a wire shape's written step start: the list of the attempt that wrote it; its other reads Probe's own rule)
         const NearList *const nl = src == 1 && !(nearOn && it.nearK >= 0) ? HeldList((int)(&it - &item[0])) : src == 3 && written && !nearOn && it.nearK >= 0 ? &nearL[(size_t)it.nearK] : nullptr;
         if (nl != nullptr)
            part[shape[it.s]->part]->nearNow = nl;
         Probe(it, bs, l, false, entriesIn);   // (a step start: today's step-start read, ProbeStart: its entries over the ball's list)
         if (nl != nullptr)
            part[shape[it.s]->part]->nearNow = nullptr;
         shape[it.s]->trial = nullptr;
         CpCount(nChk, 1, "compact reads checked against today's read", pfMs);
         CpCount(nCls[src][cls], 1, clsChk[src][cls], pfMs);
         // P2b: the reads where either answer has a groove, curved-feature or ring-span piece pressed (its pressed nodes' kinds, ContactList::kGroove / kCurve / kRing), counted
         // by kind beside the classes (a read with several kinds in each)
         static std::atomic<long long> nKind[3], nMissKind[3];
         static const char *const kindChk[3] = { "compact reads checked, piece kind groove", "compact reads checked, piece kind curve", "compact reads checked, piece kind ring span" };
         static const char *const kindMiss[3] = { "check misses, piece kind groove", "check misses, piece kind curve", "check misses, piece kind ring span" };
         int kinds = 0;
         for (int j = 0; j < hc.nn; j++)
            kinds |= hc.nd[j].kind >= ContactList::kGroove && hc.nd[j].kind <= ContactList::kRing ? 1 << (hc.nd[j].kind - ContactList::kGroove) : 0;
         for (int j = 0; j < l.nn; j++)
            kinds |= l.nd[j].kind >= ContactList::kGroove && l.nd[j].kind <= ContactList::kRing ? 1 << (l.nd[j].kind - ContactList::kGroove) : 0;
         const auto kindCount = [&](std::atomic<long long> *n, const char *const *what) {
            for (int x = 0; x < 3; x++)
               CpCount(n[x], (kinds >> x) & 1, what[x], pfMs);
         };
         kindCount(nKind, kindChk);
         if (cls == 1)
         {
            if (l.delta > 0.0)
            {
               kindCount(nMissKind, kindMiss);
               CpCount(nMissCls[src][1], 1, clsMiss[src][1], pfMs);
               const long long c = ++nMiss;
               if (c <= 20 || (c & (c - 1)) == 0)
                  PLOGW << "compact_contact check MISS " << c << " (open " << where << "): ms " << pfMs << " ball " << it.a << " s " << it.s << " today's depth " << l.delta * 1e6 << " um, start gap "
                        << -hc.delta * 1e6 << " um";
            }
            else
               CpCount(nOpen, 1, "checked reads both open (compact and today's depth <= 0: not compared)", pfMs);
            return;
         }
         const char *fld = (hc.delta > 0.0) != (l.delta > 0.0) ? "pressed" : HeldDiff(hc, l);
         if (fld == nullptr && entries)   // heldplan piece B: the step start's entries (each gap and normal, in order) against today's over the ball's list
         {
            // the held entries are today's restricted to the held set, in today's order: matched as a subsequence; each of today's left over is a listed feature off the held
            // set: a miss where it lies within the reach left (gap < reach - |c - c0|: its feature within R + reach of c0, so it should be held), else beyond the cycle's reach
            static std::atomic<long long> nEnt { 0 }, nEntMiss { 0 }, nEntOff { 0 }, nEntOffN { 0 };
            CpCount(nEnt, 1, "step-start entries checked (held set against the ball's list)", pfMs);
            const CompactRec &r = Rec((int)(&it - &item[0]));
            const double cd = (HeldC(it, bs[it.a].c, HeldMove(it, q)) - r.c0).Length(), left = std::sqrt(r.gap2) - cd, past = std::sqrt(r.gap2) + cd;
            int j = 0, off = 0, offIn = 0;
            double gMin = INFINITY;
            for (int x = 0; x < l.ne; x++)
            {
               if (j < hc.ne && !(std::fabs(hc.en[j].d - l.en[x].d) > 1e-12) && !((hc.en[j].n - l.en[x].n).Length() > 1e-9) && !(std::fabs(hc.en[j].slope - l.en[x].slope) > 1e-12)
                   && hc.en[j].own == l.en[x].own)   // (brief_wireB: a part's piece's own slope too)
               {
                  j++;
                  continue;
               }
               off++;
               gMin = std::min(gMin, -l.en[x].d);
               offIn += -l.en[x].d < left ? 1 : 0;
            }
            CpCount(nEntOff, off > 0 ? 1 : 0, "step starts whose list has entries off the held set (not a miss where beyond the cycle's reach)", pfMs);
            CpCount(nEntOffN, off, "entries off the held set (sum)", pfMs);
            if (j < hc.ne || offIn > 0)
            {
               fld = "entries";
               CpCount(nEntMiss, 1, "check misses, step-start entries (held lacks one within the reach, or has one today lacks)", pfMs);
               kindCount(nMissKind, kindMiss);
            }
            const long long c = nEntOff.load();
            if (off > 0 && (fld != nullptr || c <= 10 || (c & (c - 1)) == 0))
               PLOGW << "compact_contact check entries (" << where << (fld != nullptr ? ", MISS" : "") << "): ms " << pfMs << " ball " << it.a << " s " << it.s << " entries held " << hc.ne
                     << " today " << l.ne << ", matched " << j << ", off the set " << off << " (within the reach left " << offIn << "), nearest off gap " << gMin * 1e6
                     << " um; reach left " << left * 1e6 << " um, reach + |c - c0| " << past * 1e6 << " um";
            if (fld != nullptr)
               return;
         }
         if (fld != nullptr)
         {
            kindCount(nMissKind, kindMiss);
            CpCount(nMissCls[src][cls], 1, clsMiss[src][cls], pfMs);
            const long long c = ++nMiss;
            if (c <= 20 || (c & (c - 1)) == 0)   // (the first 20, then running totals at 2^n)
               PLOGW << "compact_contact check MISS " << c << " (" << where << ", class " << cls << ", field " << fld << "): ms " << pfMs << " ball " << it.a << " s " << it.s << " c (" << bs[it.a].c.x << ", " << bs[it.a].c.y << ", " << bs[it.a].c.z
                     << ") depth compact " << hc.delta * 1e6 << " today " << l.delta * 1e6 << " um, n compact (" << hc.n.x << ", " << hc.n.y << ", " << hc.n.z << ") today (" << l.n.x << ", " << l.n.y << ", " << l.n.z
                     << "), patches " << hc.npat << " / " << l.npat << " pieces " << hc.npc << " / " << l.npc << " first piece " << (hc.npc > 0 ? hc.pc[0] : -1) << " / " << (l.npc > 0 ? l.pc[0] : -1);
         }
      }
      int evPoint = 0;   // (VPX_EVAL_COST: the point of the running event being stepped, from 1; 0 = an ordinary step)
      mutable double evWorstLive = 0.0, evWorstFd = 0.0;
      mutable int evWorstK = -1;
      mutable V3 evWorstMove;   // (the worst live-frozen difference's item and its ball's move since the freeze)
      static bool FrozenCheckOn() { static const bool on = []() { const char *const e = getenv("VPX_HIT_FROZEN_CHECK"); return e != nullptr && atoi(e) != 0; }(); return on; }
      static FILE *HitTraceFile()   // VPX_HIT_TRACE=<csv> (diagnostic, read once): one row per event
      {
         static FILE *const f = []() -> FILE * {
            const char *const e = getenv("VPX_HIT_TRACE");
            if (e == nullptr || !*e)
               return nullptr;
            FILE *const o = fopen(e, "w");
            if (o != nullptr)
               fprintf(o, "t_ms,done_us,kind,new_item,members,points,balls,parts,dur_us,h_point_us,landed,joined,live_frozen_um,worst_item,worst_move_um,fd_rel,tc_us,tc_kb_Npm,tc_mRed_g,tc_v_mps\n");
            return o;
         }();
         return f;
      }   // (VPX_HIT_FROZEN_CHECK: this event's worst |live - frozen| depth, m, and worst FD relative error at a freeze)
      // touch_predict design 3.8: each part's armed stops at the step's start, as the part stated them (StopNow, no acceleration: a = 0). No time limit:
      // the Step checks each solve's end against them and goes back (StopEnd). The next Step reads them while the positions are the same (tpStamp == stamp); a part freed in
      // the step states its own again (ListStops)
      struct StopPred
      {
         int p = -1;
         StopNow s;
         double d = 0.0;            // (StopEnd, from each solve) d at the start: StopD at the start gap and closing rate with the solved step's closing acceleration (the resting term)
         bool nearStart = false;   // (StopEnd) within that d at the start: on the stop, not an event (design 2.4: the pin check before the search, nearD = d); passed: pinned there (design 3.2d), never re-solved
      };
      mutable std::vector<StopPred> spList;
      // touch_predict design 3.8f: the soft springs each part left out of this step's solve (Part::SpringsOut, listed at Step's start from the start state; step work, never
      // kept between steps). in: put back in this step (an engaged re-solve)
      struct SpringPred
      {
         int p = -1;
         SpringOut s;
         bool in = false;
      };
      std::vector<SpringPred> sgList;
      // the left-out springs back in when the step ends, whichever way Step returns (PartAccel, formed between steps, sees every spring in)
      struct SpringsBackIn
      {
         Group &g;
         ~SpringsBackIn()
         {
            for (const SpringPred &sp : g.sgList)
               if (!sp.in)
                  g.part[sp.p]->SpringIn(sp.s.id);
            g.sgList.clear();
         }
      };
      // part p's coordinates' move dq and end rate after a solve of length h (its own units; a coordinate with no unknown: its given move)
      void PartEnd(const int p, const double h, double *dq, double *r) const
      {
         const int nq = part[p]->NumCoords();
         for (int c = 0; c < nq; c++)
         {
            const int k = coordOff[p] + c;
            dq[c] = cUnk[k] >= 0 ? x[cUnk[k]] : ci[k].given;
            r[c] = EndRate(dq[c], ci[k].rate, h);
         }
      }
      // design 3.8f, the step's end against each left-out spring, after a solve of length h: its end gap and signed closing rate (Part::SpringGapEnd), its closing
      // acceleration (end rate - start rate) / h. Within d at the start with that acceleration (SpringD(gap, rate, aStep, omega)): back in, the same step solved again (engage
      // counts them; no go-back). Else past at the end or the Hermite cubic dipping below 0 inside the step: go back as a stop (StopEnd): the cubic's first root aimed
      // min(d, start gap) / 2 short, d at the cubic's 0-crossing speed with aStep, the spring still left out; several: the earliest. Past with no root short of the end:
      // back in, the same step again (its force in the solve from the start, as when engaged). Else an ordinary end (within d short and closing: engaged next step).
      // backs: the step's go-backs so far (the trace). dip: the go-back is a dip's. Returns the h to solve again (0: none; engage > 0: the same h)
      double SpringEnd(const double h, const int backs, int &engage, bool &dip)
      {
         engage = 0;
         dip = false;
         FILE *const tf = TouchTraceFile();
         double hBack = std::numeric_limits<double>::infinity();
         bool dipBack = false;
         constexpr int kMaxQ = 4;   // the most coordinates a part has (a body's 4 axes, BodyAxes::kMaxAxes; the ring 4; the bat 3): no allocation per call (ModelStandards 4d)
         for (SpringPred &sp : sgList)
         {
            if (sp.in)
               continue;
            assert(part[sp.p]->NumCoords() <= kMaxQ);
            double dq[kMaxQ], r[kMaxQ], gEnd = 0.0, vEnd = 0.0;
            PartEnd(sp.p, h, dq, r);
            if (!part[sp.p]->SpringGapEnd(sp.s.id, dq, r, gEnd, vEnd))
               continue;
            const double g0 = sp.s.gap, v0 = sp.s.v, om = sp.s.omega, aStep = (vEnd - v0) / h, d0 = StepFactList::SpringD(g0, v0, aStep, om);
            double d = d0;
            const char *out = nullptr;
            bool in = false;
            if (!(g0 > d0))
               out = "engage", in = true;
            else
            {
               const bool past = gEnd < 0.0, dips = !past && HermiteDips(g0, -v0, gEnd, -vEnd, h);
               if (past || dips)
               {
                  const double s0 = HermiteFirst(g0, -v0, gEnd, -vEnd, h, 0.0);   // (the crossing of 0, short side)
                  const double vX = s0 > 0.0 ? -HermiteRate(g0, -v0, gEnd, -vEnd, h, s0) : std::max(v0, 0.0);
                  d = StepFactList::SpringD(0.0, std::max(vX, 0.0), aStep, om);
                  const double s = HermiteFirst(g0, -v0, gEnd, -vEnd, h, 0.5 * std::min(d, g0));
                  if (s > 0.0)
                  {
                     if (s < hBack)
                     {
                        hBack = s;
                        dipBack = dips;
                     }
                     out = past ? "past" : "dip";
                  }
                  else
                  {
                     out = "noroot", in = true;
                     touchStats.springNoRoot++;
                  }
               }
               else if (backs > 0)
                  out = gEnd > d0 ? "short" : "open";
            }
            if (in)
            {
               part[sp.p]->SpringIn(sp.s.id);
               sp.in = true;
               engage++;
            }
            if (tf != nullptr && out != nullptr)
               fprintf(tf, "%u,part%d,%d,%.4f,%.5f,%.5g,%.4f,%d,%.4f,%.4f,%.5f,%s,spring\n", phaseMs, sp.p, sp.s.id, g0 * 1e6, v0, aStep, d * 1e6, backs, h * 1e6, gEnd * 1e6, vEnd, out);
         }
         if (engage > 0)
            return 0.0;
         dip = dipBack;
         return hBack < h ? hBack : 0.0;
      }
      // VPX_TOUCH_TRACE=<csv> (a diagnostic, read once; off: nothing changes): one row per predicted touch outcome; kind stop / spring: object part<p>, entry the stop's id
      // (a spring: its part's why)
      static FILE *TouchTraceFile()
      {
         static FILE *const tf = []() -> FILE * {
            const char *const e = getenv("VPX_TOUCH_TRACE");
            FILE *const o = e != nullptr && *e ? fopen(e, "w") : nullptr;
            if (o != nullptr)
               fprintf(o, "t_ms,object,entry,gap_um,v,a,d_um,tpred_us,h_us,endgap_um,endv,outcome,kind\n");
            return o;
         }();
         return tf;
      }
      // design 3.8b: part p's armed stops as StopsNow states them at the step's start into spList (no acceleration, no root: nothing limits the step); any it had there
      // before are replaced (a part freed by the step). 'Within d at the start' needs the acceleration: decided by StopEnd from each solve, not here
      void ListStops(const int p) const
      {
         spList.erase(std::remove_if(spList.begin(), spList.end(), [p](const StopPred &sp) { return sp.p == p; }), spList.end());
         StopNow sn[kMaxStopsNow];
         const int n = part[p]->StopsNow(nullptr, sn, kMaxStopsNow);
         for (int i = 0; i < n; i++)
         {
            StopPred sp;
            sp.p = p;
            sp.s = sn[i];
            spList.push_back(sp);
         }
      }

      // touch_predict piece 2 (design 2.2): a part's coordinates' accelerations at the state now, formed at most once per ChooseStep and only for a part whose surface an untouched
      // ball's item reaches within the longest step. One Newton correction of the part's own rows from the free move (each unknown at rate x h, the balls at v h with no spin change)
      // at h = kAccH: dx = -J^-1 R, R its rows from its Eval less h times the balls' loads on its coordinates now (each touching contact's start force, as fNet takes it, through
      // its columns' point speeds, as the group adds them), J its Jacobian block; a = 2 dx / h^2. The inertia row 2 m dq / h - 2 m v - h Q is -h Q on the free move: exact for a
      // constant mass, a pose-varying or linked inertia from the rows themselves (paper runs/2026-11-23-touch-p2paper P1-P2: <= 2.4e-6 relative at 1e-8 s, rounding ~1e-9 s).
      // A coordinate with no unknown (on a stop, a given move): 0 (P2 d); a massless one (no inertia row: its move is a balance, not an acceleration): 0.
      // The part's kept state is not written: its state records (PartRecords: state, lists, queue counts) are copied before and put back after, then AfterRestore re-makes what
      // derives from them (the bat's pivot, the cord's probe angle), as the net's retake does; its step work and attempt work are wiped at Step's start (WipeStepWork) and at each
      // attempt's start (BeginAttempt: WipeAttemptWork, then BeginStep makes its start values again) before the real solve reads them. Its Eval's diagnostics (last row terms)
      // are rewritten by every Eval of the real solve. Indexed by the part's coordinate; nullptr never (a failed Eval or a singular block: all 0)
      static constexpr double kAccH = 1e-8;   // (s) the free move's length (paper P1)
      mutable Buf<double> paX, paRes, paJ, paQ, paAcc;
      mutable Buf<V3> paF, paM;
      mutable Buf<unsigned char> paSave;
      mutable Buf<char> paDone, paDoneS;
      mutable Buf<double> paAccS;
      mutable Buf<char> lastStart;   // lasting_rule: each item's lasting flag at ChooseStep's start (the loop rewrites the flags in place)
      mutable Buf<V3> fSlowS;        // lasting_rule: each ball's net force from steady forces only now (ChooseStep)
      // lasting_rule (brief2): PartAccelSlow, the same from steady forces only: the balls' loads of the items lasting at the step's start only (lastStart), the part's Eval
      // with steadyOnly (no seat or compliant stop reaction), then SteadyHold (a seat or stop the steady forces press it onto holds it). Its own buffers (touch_predict's kept)
      const double *PartAccelSlow(const int p) const { return PartAccel(p, true); }
      const double *PartAccel(const int p, const bool slow = false) const
      {
         double *const acc = (double *)(slow ? paAccS : paAcc) + coordOff[p];
         char &done = slow ? paDoneS[p] : paDone[p];
         if (done)
            return acc;
         done = 1;
         Part &P = *part[p];
         const int nc = P.NumCoords();
         for (int c = 0; c < nc; c++)
            acc[c] = 0.0;
         int off = 6 * nb, nU = 6 * nb;   // (its unknowns' place and the unknowns' count, as NumUnk lays them out now)
         for (int q = 0; q < np; q++)
         {
            if (q == p)
               off = nU;
            nU += part[q]->NumDof();
         }
         const int nd = P.NumDof();
         if (nd == 0)
            return acc;
         touchStats.partEvals++;
         const double h = kAccH;
         const size_t sb = P.StateBytes();
         paSave.Grow(sb);   // (grows to the largest part's records once; no allocation after)
         P.SaveRecords(paSave);
         double *const X = paX, *const R = paRes, *const Jd = paJ, *const Q = paQ;
         V3 *const F = paF, *const M = paM;
         for (int i = 0; i < nb; i++)
         {
            const V3 g = ball[i].held ? ball[i].Given(h) : ball[i].v * h;
            X[6 * i] = g.x; X[6 * i + 1] = g.y; X[6 * i + 2] = g.z;
            X[6 * i + 3] = X[6 * i + 4] = X[6 * i + 5] = 0.0;
            F[i] = M[i] = V3();
         }
         for (int u = 6 * nb; u < nU; u++)
            X[u] = 0.0;
         for (int u = 0; u < nU; u++)
            R[u] = 0.0;
         std::fill(Jd, Jd + (size_t)nU * (size_t)nU, 0.0);
         // the balls' loads on its coordinates now: each touching contact on a surface it carries, its start force on the ball (fNet's) reversed, through each column's point speed
         V3 loadP;
         for (int c = 0; c < nc; c++)
            Q[c] = 0.0;
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            const Hit &hk = hNow[k];
            if (it.b >= 0 || !it.touching || hk.delta <= 0.0 || it.s < 0 || shape[it.s] == nullptr || shape[it.s]->part != p || (slow && !lastStart[k]))
               continue;
            const V3 f = hk.n * it.F(hk.delta) - it.xi * it.Kt(hk.delta);
            loadP = loadP - f;
            for (int j = 0; j < hk.nc; j++)
               Q[hk.c[j].coord] -= f.Dot(hk.c[j].V());
         }
         P.guessAccel = set.partGuessAccel;
         P.gripInStep = set.gripInStep;
         P.WipeAttemptWork();
         P.steadyOnly = slow;
         bool ok = P.BeginStep(ball, nb, h, X, off);
         for (int c = 0; ok && c < nc; c++)   // the free move (BeginStep's guess may carry the last step's acceleration: part_guess_accel)
            if (const int d = P.DofOf(c); d >= 0)
               X[off + d] = P.Coord(c).rate * h;
         if (ok)
         {
            P.Loads(Q, loadP);
            ok = P.Eval(X, off, h, F, M, R, Jac(Jd, nU));
         }
         if (ok)
         {
            // its block: rows and columns off .. off + nd - 1, the loads' share of its rows (as the group's Eval: Res -= h qF), then Gaussian elimination with partial pivoting
            for (int c = 0; c < nc; c++)
               if (const int d = P.DofOf(c); d >= 0)
                  R[off + d] -= h * Q[c];
            const auto Jb = [&](const int r, const int c) -> double & { return Jd[(size_t)(off + r) * (size_t)nU + (size_t)(off + c)]; };
            double *const b = R + off;
            for (int r = 0; r < nd; r++)
               b[r] = -b[r];
            for (int col = 0; ok && col < nd; col++)
            {
               int piv = col;
               for (int r = col + 1; r < nd; r++)
                  if (std::fabs(Jb(r, col)) > std::fabs(Jb(piv, col)))
                     piv = r;
               if (!(std::fabs(Jb(piv, col)) > 0.0))
               {
                  ok = false;
                  break;
               }
               if (piv != col)
               {
                  for (int c = 0; c < nd; c++)
                     std::swap(Jb(piv, c), Jb(col, c));
                  std::swap(b[piv], b[col]);
               }
               for (int r = col + 1; r < nd; r++)
               {
                  const double m = Jb(r, col) / Jb(col, col);
                  for (int c = col; c < nd; c++)
                     Jb(r, c) -= m * Jb(col, c);
                  b[r] -= m * b[col];
               }
            }
            for (int r = nd - 1; ok && r >= 0; r--)
            {
               double s = b[r];
               for (int c = r + 1; c < nd; c++)
                  s -= Jb(r, c) * b[c];
               b[r] = s / Jb(r, r);
            }
            for (int c = 0; ok && c < nc; c++)
               if (const int d = P.DofOf(c); d >= 0 && P.Coord(c).invM != 0.0 && !P.Coord(c).noInertia)
                  acc[c] = 2.0 * b[d] / (h * h);
         }
         P.steadyOnly = false;
         P.RestoreRecords(paSave);
         P.AfterRestore();
         if (slow && ok)
            P.SteadyHold(acc);   // (the state now: put back)
         return acc;
      }

      // lasting_rule (design 2.4 revised, brief2): the test of item k at depth delta > 0, closing speed dDot along n, from fSlowS and lastStart (SlowForces) and its probe hp
      // (nq: a carried surface's columns; L: its law, L.mRed the mass the touch meets): E_vib < E_unload (ChooseStep's, and hit_event's JudgeItem)
      bool LastingTest(const Item &it, const int k, const Hit &hp, const int nq, const Item &L, const double delta, const double dDot, const V3 &n, double &kEVib, double &kEUnload) const
      {
         const V3 *const fSlow = fSlowS;
         const Ball &A = ball[it.a];
         V3 aSlow = fSlow[it.a] * (1.0 / A.m);   // (brief2: steady forces only)
         if (it.b >= 0)
            aSlow = aSlow - (ball[it.b].held ? ball[it.b].heldA : fSlow[it.b] * (1.0 / ball[it.b].m));
         double aN = aSlow.Dot(n);
         if (nq > 0)
         {
            const double *const qa = PartAccelSlow(shape[it.s]->part);
            V3 aPt;
            for (int j = 0; j < nq; j++)
               aPt = aPt + hp.c[j].V() * qa[hp.c[j].coord];
            aN -= aPt.Dot(n);
         }
         const double mR = L.mRed;
         const double fOwn = it.touching && lastStart[k] ? it.F(delta) : 0.0;   // (fSlow's and PartAccelSlow's: a touching item lasting at the step's start only)
         const double fBal = std::max(0.0, fOwn - mR * aN);
         const double dBal = BalanceDepth(L, fBal);
         const double uBal = L.V(dBal);
         kEVib = 0.5 * mR * dDot * dDot + L.V(delta) - uBal - fBal * (delta - dBal);
         kEUnload = fBal * dBal - uBal;
         return kEVib < kEUnload || (kEVib == 0.0 && kEUnload == 0.0) || (it.lasting && fBal == 0.0);
      }
      // ChooseStep's start (also hit_event's judging, JudgeItem): fNetS, each ball's net force now, and fSlowS (lasting_rule), the same from steady forces only, with lastStart,
      // each item's lasting flag now; hNow, each item's step-start probe at the positions now
      void SlowForces(const bool tpOn) const
      {
         V3 *const fNet = fNetS;   // the net force on each ball now: gravity, each touching contact's spring and shear stretch; with touch_predict each part's own force (BallForceNow)
         for (int i = 0; i < nb; i++)
         {
            fNet[i] = (set.g * ball[i].m) + ball[i].fExt;
            if (nbf > 0 && ball[i].forceScale != 0.0)
               fNet[i] = fNet[i] + BallForceAt(ball[i], ball[i].c);
            if (nf > 0 && ball[i].fieldScale != 0.0)
            {
               V3 gf;
               FieldEnergy(ball[i], &gf);
               fNet[i] = fNet[i] - gf;
            }
         }
         FormEnergy(ball, fNet);
         // lasting_rule (brief2, design 2.4 revised): fSlow, each ball's net force from steady forces only: gravity, the held outside force, the fields (as fNet), the
         // contacts lasting at the step's start (lastStart: their flags before this step's tests) and, with touch_predict, the parts' own forces (a cord's stretch and grip).
         // Never a contact judged a hit (or untested) at the step's start
         V3 *const fSlow = fSlowS;
         for (int i = 0; set.lastingRule && i < nb; i++)
            fSlow[i] = fNet[i];
         for (int k = 0; set.lastingRule && k < ni; k++)
            lastStart[k] = item[k].lasting ? 1 : 0;
         // StepListDesign 8.5 (s8d): the last solve's end is this start, the same instant: what EndGaps measured there is taken as it is (no read, no gap measured)
         // while nothing moved since (stamp); an item not carried (no carry formed, positions moved, joined since) is read here as before, counted by why
         bool take = false;
         int whyM = 0;
         if (carryPend)
         {
            take = carrySt == stamp;
            if (!take)
            {
               pieceStats.notTaken[lastBump]++;
               whyM = 1;
            }
            carryPend = false;
         }
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            Hit &hp = hNow[k];   // kept: the step's start probes the same positions
            if (take && k < carryNi && cOk[(size_t)k] != 0)
            {
               it.gapTested = it.enWait = false;   // (its hNow, gapSkip, gapRead and lVer as the end left them)
               pieceStats.startCarried++;
            }
            else
            {
               pieceStats.startMeasured[take ? 2 : whyM]++;
               it.gapSkip = it.gapRead = it.gapTested = it.enWait = false;   // (kept gap: this start's own flags, set below)
               lVer[k] = nearVer;   // (s8c: this start's read, a written result or read here, is on the item's cycle list as it is now)
               const NearList *const sl = it.b < 0 ? HeldList(k) : nullptr;   // (a part's step-start entries over this cycle's list of the item; null: the whole shape)
               if (it.b < 0)
                  shape[it.s]->startList = sl;
               const int whyS = it.b < 0 ? WhyNotWritten(k) : -1;   // (this start's route, counted below)
               if (const Hit *const w = Written(k, ReadStats::kStepStart))   // reads piece 1: the last Accept's written result, its step-start entries built from it (no probe)
               {
                  hp = *w;
                  it.enWait = it.b < 0;   // (StepListDesign 8, s8b: its entries after this loop, per piece, with the step rule's reach whole)
               }
               else
               {
                  // StepListDesign 8 (s8b): an untouched surface not written (why4 / why6) with a frame waits for its read after this loop (fNet whole there: the step rule's
                  // reach, its pieces' reach); it adds nothing here (not touching). Every other start reads as before
                  it.gapSkip = KeptElig(k);
                  if (!it.gapSkip)
                     StartReadFull(k, hp, whyS);
                  if (!it.gapSkip && CycFirst())
                     pieceStats.firstRoute[2]++;
               }
               if (it.b < 0)
                  shape[it.s]->startList = nullptr;
            }
            if (it.touching && hp.delta > 0.0)
            {
               const V3 f = hp.n * it.F(hp.delta) - it.xi * it.Kt(hp.delta);
               fNet[it.a] = fNet[it.a] + f;
               if (it.b >= 0)
                  fNet[it.b] = fNet[it.b] - f;
               if (set.lastingRule && lastStart[k])
               {
                  fSlow[it.a] = fSlow[it.a] + f;
                  if (it.b >= 0)
                     fSlow[it.b] = fSlow[it.b] - f;
               }
            }
         }
         if (tpOn)   // touch_predict: each part's own force on a ball now, not through an item (a cord's stretch and grip; design.md 2.7)
            for (int p = 0; p < np; p++)
            {
               part[p]->BallForceNow(ball, nb, fNet);
               if (set.lastingRule)
                  part[p]->BallForceNow(ball, nb, fSlow);
            }
         for (int k = 0; k < ni; k++)   // (StepListDesign 8, s8b: each written result's step-start entries, per piece; enWait only for an item not carried)
            if (item[k].enWait)
               StartEntriesKept(k, KeptReach(k), false);
         // StepListDesign 8 (s8b), test (a): each waiting item is untouched (no read, no list entry) while its bound g0 - |c - c0| (in the surface's own frame) is beyond the
         // step rule's reach in any direction (KeptReach): ChooseStep drops it and its entries (each entry's gap at least the item's). The solver's far test is made once, at the
         // step's first attempt (BeginAttempt, test (b)). Else read here at the same positions with its kept pieces (StartReadKept: each piece measured only where its bound is
         // within that reach or it could be the nearest), and g0, c0 renewed
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            if (take && k < carryNi && cOk[(size_t)k] != 0)   // (s8d: carried from the end: counted where the step rule's reach is beyond the end's travel bound, nothing read)
            {
               const char c = cOk[(size_t)k];
               if (c == 1 || c == 3 || c == 2)
               {
                  const double reach = KeptReach(k);
                  if (c == 2 ? it.gapB <= reach : reach > cRt[(size_t)k])
                     pieceStats.beyond[c == 1 ? 0 : c == 3 ? 1 : 2]++;
               }
               continue;
            }
            if (!it.gapSkip)
               continue;
            const double reach = KeptReach(k);
            if (KeptCand(k) && it.gapB > reach)
            {
               pieceStats.keptSkipped[KeptKind(k)]++;
               if (CycFirst())
               {
                  pieceStats.firstRoute[0]++;
                  pieceStats.setupKept[1] += it.gapSetup;
               }
               if (CarryCheckOn())
                  KeptCheck(k);
               continue;
            }
            if (CycFirst())
            {
               pieceStats.firstRoute[1]++;
               pieceStats.setupKept[2] += it.gapSetup;
            }
            it.gapSkip = false;
            StartReadKept(k, reach);
            KeptRenew(k, hNow[k], false);
         }
      }
      bool CycFirst() const { return books.steps == 0 && !eventMode; }   // (B1 counters: a cycle's first step, no Accept yet)
      // item k's step-start full read (a held record standing here, else the step-start probe with its entries), counted by its route whyS (entries_carried; -1 not counted)
      void StartReadFull(const int k, Hit &hp, const int whyS) const
      {
         if (HeldStart(k, hp))   // step 3a piece 3: a held record standing here: its read and its entries over its held set (counted by HeldStart)
            ;
         else
         {
            startNear = HeldList(k);   // (s8c: a part's read on its cycle list, the one the attempts take: one read per step)
            startRd = true;
            Probe(item[k], ball, hp, false, true);   // (the step-start probe: a static surface's entries, step pieces)
            startRd = false;
            startNear = nullptr;
         }
         lVer[k] = nearVer;
         if (whyS >= 0 && hp.ne == 0)
            pieceStats.notRead[whyS & 15]++;   // (a start that read but built no entry: nothing in its list)
      }
      // StepListDesign 8 (s8b): item k's written result's step-start entries over the item's list (HeldList), each piece measured only where its kept bound is within R + the
      // step rule's reach (KeptReach), the rest carried by their bound (FeatureStepPiecesAll); VPX_CARRY_CHECK: against the entries in full
      // (s8d: reach, the pieces' reach: at a solve's end (atEnd, EndGaps) the travel bound EndReach, at a step start not carried the step rule's KeptReach; true: the touch
      // check's end measure taken)
      bool StartEntriesKept(const int k, const double reach, const bool atEnd) const
      {
         const Item &it = item[k];
         Hit &hp = hNow[k];
         thread_local Hit orig;
         if (CarryCheckOn())
            orig = hp;
         // s8c (StepListDesign 8.5): at Accept's end the touch check's end measure of the accepted Eval, at this same end centre and pose, is this start's: its entries
         // taken as they are (the unpressed ones not in the end read's answer, keep), nothing measured again. B1 (StepListDesign 15): at a cycle's first step the one of
         // the last cycle's last Accept, kept by the owner (Item::ek: the same centre bit for bit, the same faces), the same way
         const Hit *const s = atEnd ? ((size_t)k < endSer.size() && endSer[(size_t)k] == endSerial && endEv[(size_t)k] == evalSerial ? &hEndS[(size_t)k] : nullptr)
                                    : it.ek != nullptr && CycFirst() ? it.ek : nullptr;
         if (s != nullptr)
         {
            hp.ne = 0;
            for (int j = 0; j < s->ne; j++)
               if (s->en[j].keep)
               {
                  hp.en.Fit(hp.ne + 1);
                  hp.en[hp.ne++] = s->en[j];
               }
            if (atEnd)
               pieceStats.endTaken++;
            else
            {
               pieceStats.endKeep[1]++;
               if (CarryCheckOn())
               {
                  shape[it.s]->startList = HeldList(k);
                  CarryCheck(k, orig, hp, reach);
                  shape[it.s]->startList = nullptr;
               }
            }
            return true;
         }
         RubberContact::PieceKeep *const pk = PK(it);
         if (pk != nullptr)
         {
            pk->reach = reach;
            pk->renew = true;
         }
         RubberContact::PieceKeep *const pkWas = RubberContact::g_pieceKeep;
         RubberContact::g_pieceKeep = pk;
         shape[it.s]->startList = HeldList(k);
         shape[it.s]->StartEntries(ball[it.a].c, ball[it.a].R, hp);
         RubberContact::g_pieceKeep = pkWas;
         if (pk != nullptr)
            pk->renew = false;
         if (CarryCheckOn())
            CarryCheck(k, orig, hp, reach);
         shape[it.s]->startList = nullptr;
         return false;
      }
      // StepListDesign 8.4 (s8d): the pieces' reach of item k (a ball against a surface) over the next step, formed at this solve's end (its step h) with no forces: the ball's
      // travel bound over the longest step the rule may take, TravShare's form at the next step's start t_s = cycDone + h (+ the ball's lag) and hMax (the solver's far
      // test's own bound: every step of hMax or shorter travels no more), plus the part's speed bound sp hMax. INFINITY: no bound (the far test's preconditions not met, or
      // a part with no speed bound): every piece measured
      double EndReach(const int k, const double h) const
      {
         const Item &it = item[k];
         if (it.b >= 0 || it.s < 0 || shape[it.s] == nullptr || skNb != nb || it.a >= skNb)
            return INFINITY;
         const int p = shape[it.s]->part;
         const double sp = p < 0 ? 0.0 : PartSp(p);
         if (!(sp < INFINITY))
            return INFINITY;
         const Ball &A = ball[it.a];
         const double ts = cycDone + h + A.tbLag;
         return TravelSpeed(A.tbE, A.m, A.tbA, A.tbHv, ts + set.hMax) * set.hMax * (1.0 + 5.0 * DBL_EPSILON) + sp * set.hMax;
      }
      // StepListDesign 8.5 (s8d): at a kept solve's end (Accept), the next step's start state measured once, here, at the end centre and pose (the same instant as that
      // start): each written result with its entries per piece within EndReach (or the touch check's end measure of the accepted Eval, taken as it is); each untouched
      // item skipped by its bound beyond EndReach or read per piece within it (its kept pieces renewed); every other item read as the start read it. The next step's start
      // takes it while stamp is unchanged (SlowForces), with no read. A cycle's last step (the loop's own end test: done + h, the same doubles) and an event: none (the
      // table script runs before the next cycle's first step; an event judges its own start)
      void EndGaps(const double h)
      {
         CarryDrop(2);   // (a carry from an earlier end no step start took: another solve's end came first)
         endKeepSer = -1;
         if (eventMode)
            return;
         if (cycOn && !(cycDone + h < cycT - 1e-12))
         {
            endKeepSer = endSerial;   // (B1: the cycle's last Accept: its touch check's end measures, for the owner to keep, EndKept)
            endKeepEv = evalSerial;
            return;
         }
         const bool nearWas = nearOn;
         nearOn = false;   // (the reads as at a step start: no attempt's lists; a part's read takes its cycle list, startNear)
         if (cOk.size() < (size_t)ni)
         {
            cOk.resize((size_t)ni);
            cRt.resize((size_t)ni);
         }
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            Hit &hp = hNow[k];
            it.gapSkip = it.gapRead = it.gapTested = it.enWait = false;
            lVer[k] = nearVer;
            const double rt = EndReach(k, h);
            cRt[(size_t)k] = rt;
            char c = 4;
            const int whyS = it.b < 0 ? WhyNotWritten(k) : -1;
            if (it.b < 0)
               shape[it.s]->startList = HeldList(k);
            const Hit *const w = Written(k, ReadStats::kStepStart);
            if (w != nullptr)
            {
               hp = *w;
               c = 6;   // (a ball-ball written result: no entries)
            }
            else if (KeptElig(k))
               c = 3;
            else
               StartReadFull(k, hp, whyS);
            if (it.b < 0)
               shape[it.s]->startList = nullptr;
            if (w != nullptr && it.b < 0)
            {
               c = StartEntriesKept(k, rt, true) ? 5 : 1;
               if (c == 1)
                  pieceStats.endEntries++;
            }
            else if (c == 3)
            {
               if (KeptCand(k) && it.gapB > rt)
               {
                  it.gapSkip = true;
                  c = 2;
                  pieceStats.keptSkipped[KeptKind(k)]++;
                  pieceStats.endKeptSkip++;
                  if (CarryCheckOn())
                     KeptCheck(k);
               }
               else
               {
                  StartReadKept(k, rt);
                  KeptRenew(k, hNow[k], false);
                  pieceStats.endKeptRead++;
               }
            }
            else if (c == 4)
               pieceStats.endFullRead++;
            cOk[(size_t)k] = c;
         }
         nearOn = nearWas;
         carrySt = stamp;
         carryNi = ni;
         carryPend = true;
         pieceStats.endForms++;
      }
      // s8d: a carry formed at a solve's end and not taken by a step start, counted by why (PieceStats::notTaken)
      void CarryDrop(const int why) const
      {
         if (carryPend)
            pieceStats.notTaken[why]++;
         carryPend = false;
      }
      // StepListDesign 8 (s8b): an untouched item's step-start read into hNow[k] (its part's entries over its cycle list, HeldList) with its kept pieces renewed: pieces
      // within reach (the step rule's reach in any direction) or that could be the nearest measured, the rest carried by their bound
      void StartReadKept(const int k, const double reach) const
      {
         const Item &it = item[k];
         RubberContact::PieceKeep *const pk = PK(it);
         if (pk != nullptr)
         {
            pk->reach = reach;
            pk->renew = true;
            pk->caller = 0;
            pk->check = CarryCheckOn();
         }
         shape[it.s]->startList = HeldList(k);
         StartReadFull(k, hNow[k], WhyNotWritten(k));
         shape[it.s]->startList = nullptr;
         if (pk != nullptr)
            pk->renew = false;
      }
      // the step rule's reach in any direction over its longest step (ChooseStep's test along one normal is never more: its closing speed is at most |v| plus the part's
      // point speed bound sp, its a fNet's, now whole): max(|v| + sp, vFloor) hMax + |a| hMax^2 / 2 + 1e-9; INFINITY: a part with no speed bound
      double KeptReach(const int k) const
      {
         const Item &it = item[k];
         const int p = shape[it.s]->part;
         const double sp = p < 0 ? 0.0 : PartSp(p);
         if (!(sp < INFINITY))
            return INFINITY;
         const Ball &A = ball[it.a];
         const double aLen = (fNetS[it.a] * (1.0 / A.m)).Length();
         return std::max(A.v.Length() + sp, set.vFloor) * set.hMax + 0.5 * aLen * set.hMax * set.hMax + 1e-9;
      }
      // kept gap (StepListDesign 8.3): the ball's centre in the surface's own frame now: world for a fixed surface and a part's surface that never moves (a disc about its own
      // axis: FixedSurface), else the frame the part's read measures in at its pose now (KeptFrame: a button cap's, a plunger rod's, an autoplunger head's slide, a jet bumper's
      // skirt at its tilt and ring at its drop; RestCentre: a bat's body, a hinge's body, a drop target's or stand-up's slide). There a rigid surface stands still, so its
      // distance changes no faster than that centre moves. False: no such frame (a cord band, whose spans change shape): read every step as before
      bool KeptCentre(const int k, V3 &out) const
      {
         const Item &it = item[k];
         const Shape &sh = *shape[it.s];
         out = ball[it.a].c;
         return sh.part < 0 || sh.FixedSurface() || sh.KeptFrame(ball[it.a].c, out) || sh.RestCentre(ball[it.a].c, nullptr, out);
      }
      // the items the rule covers: no hit event running (its members' frames), an untouched surface with a frame (KeptCentre: its centre now into gapCn) whose step start is
      // not written: why4 (kNotRead: far or not read at the last Accept) or why6 (kCompact: an open held record, 11d)
      bool KeptElig(const int k) const
      {
         const Item &it = item[k];
         if (eventMode || it.b >= 0 || it.s < 0 || shape[it.s] == nullptr || it.touching)
            return false;
         const int why = WhyNotWritten(k);
         // B1 (StepListDesign 15): kNoAccept too (a cycle's first step, a rebuild, after a local hit): one rule at every step start, the bound covers any move since c0
         return (why == ReadStats::kNotRead || why == ReadStats::kCompact || why == ReadStats::kNoAccept) && KeptCentre(k, it.gapCn);
      }
      // a candidate to skip: a kept g0 at this ball's radius, no pressed held record standing (HeldStart would read it: its record kept as it is) and a bound above 0. The bound
      // gapB = g0 - |gapCn - c0|: never more than the surface's distance less R (FarGap's gap is never more; a distance is 1-Lipschitz in the centre, both in the same frame)
      bool KeptCand(const int k) const
      {
         const Item &it = item[k];
         if (!it.gapHas || it.gapR0 != ball[it.a].R)
            return false;
         if (set.compactContact && HeldKeep(k, Rec(k), ball))
            return false;
         it.gapB = it.gapG0 - (it.gapCn - it.gapC0).Length();
         return it.gapB > 0.0;
      }
      int KeptKind(const int k) const { return shape[item[k].s]->part >= 0 ? 1 : 0; }   // (the counters' split: 0 fixed, 1 a part's)
      // a step start's read made: g0 as FarGap forms it (a 'not there' read: its floor; no floor: 0, never skipped), c0 (gapCn, this start's) and R0 now; a switched-off surface
      // keeps nothing (it may be switched on: read every step as before). Counted: late (at the step's first attempt), made (a gap was kept, its bound within reach), none
      void KeptRenew(const int k, const Hit &hp, const bool late) const
      {
         const Item &it = item[k];
         (late ? pieceStats.keptLate : it.gapHas ? pieceStats.keptMade : pieceStats.keptNone)[KeptKind(k)]++;
         KeptSet(k, hp);
         it.gapRead = !late;
      }
      // item k's kept gap from its read hp at this centre (gapCn, KeptCentre) and pose: the steps' (KeptRenew) and the cycle start's setup read (SetShapeItem)
      void KeptSet(const int k, const Hit &hp) const
      {
         const Item &it = item[k];
         it.gapHas = !hp.off;
         it.gapG0 = hp.off ? 0.0 : hp.delta <= -1.0 ? std::max(hp.gapFloor, 0.0) : hp.gapFloor >= 0.0 ? std::min(-hp.delta, hp.gapFloor) : -hp.delta;
         it.gapC0 = it.gapCn;
         it.gapR0 = ball[it.a].R;
      }
      // VPX_CARRY_CHECK (diagnostics only): an untouched item also read in full into scratch: its bound must not exceed the read's gap (-delta; a 'not there' read's floor bounds
      // only the unlisted pieces: not compared). Counted (keptChk, keptBad), the first 3 logged
      void KeptCheck(const int k) const
      {
         thread_local Hit s;
         Probe(item[k], ball, s, false);
         pieceStats.keptChk++;
         if (s.off || s.delta <= -1.0 || !(item[k].gapB > -s.delta + 1e-12))
            return;
         if (++pieceStats.keptBad <= 3)
            PLOGW << std::setprecision(17) << "VPX_CARRY_CHECK kept gap: ball " << item[k].a << ", item " << k << " " << shape[item[k].s]->Name() << " part " << shape[item[k].s]->part
                  << ": bound " << item[k].gapB << " m above the read's gap " << -s.delta << " m";
      }
      // The step choice from the state now (accuracy only)
      double ChooseStep() const
      {
         PhaseScope ps(phChoose);
         double h = set.hMax;
         StepDiag dg;
         const bool tpOn = set.touchPredict && GroupFixedStepS() <= 0.0;   // (touch_predict; never under VPX_GROUP_HFIX)
         const bool ev = EvOn();   // (hit_event, design 3.11 F1, F4)
         if (ev && (int)tpArmed.size() < ni)   // (an item joined in the cycle: armed)
            tpArmed.resize((size_t)ni, 1);
         tpList.clear();
         tpSet = -1;
         spList.clear();
         for (int p = 0; (tpOn || set.lastingRule) && p < np; p++)   // (piece 2, lasting_rule: no part's start acceleration formed yet)
            paDone[p] = 0;
         for (int p = 0; set.lastingRule && p < np; p++)
            paDoneS[p] = 0;
         stepLasting = false;
         niStep = ni;   // (reads piece 1: an item added after this joined mid-step)
         double hOld = set.hMax;   // (lasting_rule diagnostics: the contacts' step under the old rule)
         SlowForces(tpOn);   // (s8d: the ball forces formed here; the gaps carried from the last solve's end, EndGaps)
         V3 *const fNet = fNetS;
         V3 *const fSlow = fSlowS;
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            if (it.gapSkip)   // StepListDesign 8 (s8b): untouched by its bound, beyond the reach below along any normal: the item and its entries dropped, as its read's test would (no read)
            {
               it.lasting = false;   // (lasting_rule: open, as the test below sets it)
               continue;
            }
            Hit &hp = hNow[k];
            const Ball &A = ball[it.a];
            // a carried surface: its point's speed now, and what the ball meets through it: the part's body at the contact
            const int nq = it.b < 0 ? hp.nc : 0;
            V3 vs;
            double invQ = 0.0;
            for (int j = 0; j < nq; j++)
            {
               const Part &pq = *part[shape[it.s]->part];
               const CoordInfo q = pq.Coord(hp.c[j].coord);
               const double sl = hp.c[j].slope * hp.grad;
               vs = vs + hp.c[j].V() * q.rate;
               invQ += sl * sl * (pq.DofOf(hp.c[j].coord) >= 0 ? q.invM : q.blockedSide == 0 || q.blockedSide * sl > 0.0 ? q.invMFree : 0.0);
            }
            // one object, or one entry of it (step pieces: another convex piece or a ridge of a static surface, Hit::en): the same rule. delta, n, curvDist: its depth,
            // normal and turning distance; e: its entry, -1 the object (runs/2026-11-22-ringcap design 2.5)
            int kLast = -1;   // (lasting_rule: the item's test, -1 not tested, 0 a hit, 1 lasting, and its energies: its entries follow it)
            double kEVib = 0.0, kEUnload = 0.0;
            // eSlope, eOwn (wireplan 3f): a hinge read's entry (e >= 0, nq > 0, HitEntry::own), its depth's slope on column 0: its closing speed -v . n + eSlope * rate, not the
            // object's point; every other entry as before
            const auto one = [&](const double delta, const V3 &n, const double curvDist, const int e, const double eSlope, const bool eOwn) {
               const bool partEntry = e >= 0 && nq > 0 && eOwn;
               const V3 vr = it.b >= 0 ? A.v - ball[it.b].v : partEntry ? A.v : A.v - vs;
               const double dDot = partEntry ? -vr.Dot(n) + eSlope * part[shape[it.s]->part]->Coord(hp.c[0].coord).rate : -vr.Dot(n);   // closing speed
               const V3 vt = vr - n * vr.Dot(n);   // the relative velocity across the normal (the turning rule's, below)
               // gapTurn (Settings): the gap's acceleration s'' = aRel . n + |vt|^2 / curvDist; turnAcc the second term (0 with no turning distance or the setting off)
               const double turnAcc = set.gapTurn && curvDist > 0.0 ? vt.Dot(vt) / curvDist : 0.0;
               const double vc = std::max(dDot, set.vFloor);
               // the reach over the longest step along normal n: distance under a steady acceleration, s = v h + a h^2 / 2, a the closing part of the net acceleration
               // now (fNet: gravity with the nudge, external, fields, touching contacts, with touch_predict the parts' own forces; a surface's own acceleration is not in it). Only a closing a widens the reach,
               // an opening one is not taken off: the test only decides whether the item is probed; probing one more costs one probe, dropping one that arrives is a fault
               V3 aRelNow = fNet[it.a] * (1.0 / A.m);
               if (it.b >= 0)
                  aRelNow = aRelNow - (ball[it.b].held ? ball[it.b].heldA : fNet[it.b] * (1.0 / ball[it.b].m));
               const auto reach = [&](const double v, const V3 &n) { return v * set.hMax + 0.5 * std::max(-aRelNow.Dot(n), 0.0) * set.hMax * set.hMax; };
               if (delta <= 0.0 && -delta >= reach(vc, n) + 1e-9)
               {
                  if (e < 0)
                     it.lasting = false;   // (lasting_rule: open)
                  if (e < 0 && it.gapRead)
                     pieceStats.keptThrown[KeptKind(k)]++;   // (kept gap's counter: a read this start made, dropped here)
                  return;   // cannot be reached within the longest step
               }
               Item L = it;
               if (!it.touching || e >= 0)   // (an entry: an untouched contact of the same material, its law from the item's probe)
                  TakeLaw(L, hp);   // (Preps)
               if (invQ > 0.0)
               {
                  L.mRed = 1.0 / (1.0 / A.m + invQ);
                  L.Prep();   // (the law's constants with this mass; else the item's, Prepped when its law was taken: piece 1d)
               }
               // the depth an approach at closing speed v reaches (all the closing energy into the squash): the stiffness while it lasts
               const auto reachDepth = [&](const double v) { return ReachDepth(L, v); };
               const double lo = reachDepth(vc);
               // the bounce's fastest rate at depth dE: m x'' + c x' + k x = 0 (c the law's own damping) decays at most at (c + sqrt(c^2 - 4 m k)) / 2m when overdamped,
               // else swings at omN. The mid-step damping takes a rate v to v (1 - z/2) / (1 + z/2), z = c h / m: on the spring's clock alone a damper past 2.56 times
               // critical reverses the rate in one step, a rebound the law has not (runs/2026-11-10-damped-clock/design.md)
               const auto fastRate = [&](const double dE, const double omN) {
                  const double m = L.mRed, k = L.K(dE), c = L.DampC(dE, L.F(dE));
                  return c * c > 4.0 * m * k ? (c + std::sqrt(c * c - 4.0 * m * k)) / (2.0 * m) : omN;
               };
               // an unsteady contact's clock at the expected depth dE: the bounce's fastest rate
               const auto unsteadyClock = [&](const double dE, double &omN) {
                  omN = std::sqrt(L.K(dE) / L.mRed);
                  const double r = fastRate(dE, omN);
                  return r > 0.0 ? set.omegaH / r : set.hMax;
               };
               const double dE = std::max(delta, lo);
               const double ktE = L.Kt(dE);
               const double omN = std::sqrt(L.K(dE) / L.mRed);
               // steady (Settings): by the motion, at the contact's own time scale. At the friction limit (Coulomb): a spring within mu N holds at most (mu N)^2 / (2 kt) of energy, so a slip with more than that
               // in 1/2 mt u^2 cannot be stopped by it: the contact slides, its force is mu N whatever the spring's stiffness, and the spring's time scale is not in the motion.
               bool steady = false;
               int why = 0;
               double whyVal = 0.0, whyLim = 0.0;
               if (set.vSteady > 0.0)
               {
                  if (delta > 0.0)
                  {
                     V3 u = A.v + A.w.Cross(n * (-(A.R - 0.5 * delta)));
                     if (it.b >= 0)
                        u = u - (ball[it.b].v + ball[it.b].w.Cross(n * (ball[it.b].R - 0.5 * delta)));
                     else
                        u = u - vs;   // (a fixed surface: 0)
                     const V3 ut = u - n * u.Dot(n);
                     const double slipNow = ut.Length();
                     V3 aRel = fNet[it.a] * (1.0 / A.m);
                     if (it.b >= 0)
                        aRel = aRel - (ball[it.b].held ? ball[it.b].heldA : fNet[it.b] * (1.0 / ball[it.b].m));
                     const double omNow = std::sqrt(L.K(delta) / L.mRed);
                     const double aN = set.gapTurn ? aRel.Dot(n) + turnAcc : aRel.Dot(n);   // the gap's acceleration (gapTurn)
                     steady = std::fabs(dDot) <= set.vSteady && std::fabs(aN) <= set.vSteady * omNow && (slipNow <= set.vSteady || (set.slideFree && slipNow * std::sqrt(ktE * L.mt) > L.ShearLimC() * L.F(dE)));
                     if (!steady)
                     {
                        if (std::fabs(dDot) > set.vSteady)
                           why = 1, whyVal = dDot, whyLim = set.vSteady;
                        else if (std::fabs(aN) > set.vSteady * omNow)
                           why = 2, whyVal = aN, whyLim = set.vSteady * omNow;
                        else
                           why = 3, whyVal = slipNow, whyLim = set.vSteady;
                     }
                  }
                  else
                  {
                     steady = dDot <= set.vSteady;
                     if (!steady)
                        why = 1, whyVal = dDot, whyLim = set.vSteady;
                  }
               }
               const double om = steady ? omN : fastRate(dE, omN);   // (a resting contact's rate is near 0 and the damping factor's size stays under 1: its spring's clock)
               double hs = om > 0.0 ? (steady ? set.omegaHRest : set.omegaH) / om : set.hMax;
               if (set.stepModel == 1 && steady && delta > 0.0)   // by the motion in its mode (Settings::stepModel)
               {
                  const double omR = std::sqrt(L.K(delta) / L.mRed);
                  V3 aRel = fNet[it.a] * (1.0 / A.m);
                  if (it.b >= 0)
                     aRel = aRel - (ball[it.b].held ? ball[it.b].heldA : fNet[it.b] * (1.0 / ball[it.b].m));
                  const double aN = set.gapTurn ? aRel.Dot(n) + turnAcc : aRel.Dot(n);   // the gap's acceleration (gapTurn)
                  const double x = dDot / omR, y = aN / (omR * omR), amp = std::sqrt(x * x + y * y);
                  const double hm = amp > 0.0 ? std::sqrt(12.0 * set.epsRest / amp) / omR : set.hMax;
                  hs = std::max(hs, std::min(hm, set.hMax));
                  if (set.swingCap && 2.0 * amp <= set.epsRest)
                     hs = set.hMax;
               }
               // lasting_rule (runs/2026-11-23-long-step/design.md 2.3, 2.4 revised, brief2): once per item, on its union depth (its entries follow it). The preload Fbal holds
               // the pair's relative normal acceleration at 0 from the STEADY forces but this contact's own: aSlow (fSlow's balls, a carried surface's point by PartAccelSlow:
               // gravity, springs, preloads, drives, the contacts lasting at the step's start; no hit, no seat or stop reaction) carries +n F / mRed of its own force only when it
               // was lasting at the start (fSlow: +n F on a, -n F on b; PartAccelSlow: its load), so Fbal = max(0, F_own [lasting at start, else 0] - mRed aSlow . n), L.mRed = 1 / (1/mA + 1/mB or invQ)
               // (a held ball: mA). d_bal: F(d_bal) = Fbal on the law; U the law's stored energy V (the one Gonzalez steps). E_vib = 1/2 mRed dDot^2 + U(d) - U(d_bal) - Fbal (d - d_bal),
               // E_unload = Fbal d_bal - U(d_bal). Lasting when E_vib < E_unload, or both 0, or it was lasting and Fbal is 0 (until it opens: d <= 0 clears it)
               if (set.lastingRule && e < 0 && !ev)   // (hit_event F4: judged only at touches and event ends, EventRun; carried here)
               {
                  bool last = false;
                  if (delta > 0.0)
                  {
                     last = LastingTest(it, k, hp, nq, L, delta, dDot, n, kEVib, kEUnload);
                     kLast = last ? 1 : 0;
                  }
                  it.lasting = last;
               }
               const bool lasting = set.lastingRule && it.lasting;
               if (lasting)
                  stepLasting = true;
               const auto oldLim = [&](const double c) {   // (diagnostics: the contacts' step under the old rule)
                  if (c < hOld)
                  {
                     hOld = c;
                     dg.oldItem = k;
                     dg.oldH = c;
                     dg.oldLasting = kLast;
                     dg.oldEVib = kEVib;
                     dg.oldEUnload = kEUnload;
                  }
               };
               const auto lim = [&](const double c, const int rule) {
                  oldLim(c);
                  if (c < h)
                  {
                     h = c;
                     dg.rule = e >= 0 ? rule + 10 : rule;
                     dg.item = k;
                     dg.entry = e;
                     dg.delta = delta;
                     dg.dDot = dDot;
                     dg.omN = omN;
                     dg.unsteady = why;
                     dg.unsteadyVal = whyVal;
                     dg.unsteadyLim = whyLim;
                  }
               };
               // touch_predict: an item not touching a fixed surface gets no clock (2.1b, e): its closing speed v, closing acceleration a (the reach test's), arrival speed
               // va = sqrt(v^2 + 2 a gap) and d the law's squash at va; the step ends at the smallest root t of gap - d/2 = v t + a t^2 / 2, taken closing (the stable form
               // 2 s / (v + sqrt(v^2 + 2 a s)), or (sqrt(v^2 + 2 a s) - v) / a where that has no positive denominator: a receding item inside d/2 takes the later, closing
               // crossing; none: no limit). Not an event, today's rule instead: a closing item within d at the start (J5), an arrival slower than vSteady (J7).
               // Piece 2: the same rule on a moving part's surface and on a ball pair. a = -(aBall - aPoint) . n: aBall the reach test's (a pair: a's less b's, b's a held ball's
               // heldA), aPoint the surface point's acceleration, its columns' point speeds (the ones that give vs) times the part's coordinate accelerations now (PartAccel, 2.2);
               // the centripetal part of a turning point left out (2.2: 2.3's re-solve takes it)
               bool tpDone = false;
               // contact_identity (ContactIdentityDesign 8, P0 RESULTS (f), piece 2a): a step ends when a held surface, or an edge shared by two pressed patches, starts
               // pressing. A touching item's entry (a surface not pressed at the step's start, a ridge between two pressed patches, a pass about to let go) takes the prediction
               // an untouched item's surface takes (predict(), 4.3 within d). A pressed piece that lets go ends no step (user 2026-12-11, brief cidp2a4): the law's push and its
               // friction limit mu N both fall continuously to 0 at depth 0, so a piece that comes out mid-step stays in its contact for the rest of the step with no force and
               // no jump. hit_event keeps its per-object events (none of this under it)
               const bool cid = !ev && it.touching && e >= 0;
               const int tpKind = !tpOn || (it.touching && !cid) ? -1 : it.b >= 0 ? tkPair : it.s < 0 || shape[it.s] == nullptr ? -1 : shape[it.s]->part >= 0 ? tkPart : nq == 0 ? tkFixed : -1;
               const double *const qAcc = tpKind == tkPart && nq > 0 ? PartAccel(shape[it.s]->part) : nullptr;
               // the root rule for one touch (gap, closing speed v, closing acceleration a): false = not an event (J5, J7; slowTouch: J5 alone); d the law's squash at the arrival speed, t the root
               const auto predict = [&](const double gap, const double v, const double a, double &d, double &t) {
                  const double va2 = v * v + 2.0 * a * gap;
                  const bool arrives = va2 >= 0.0 && (v > 0.0 || a > 0.0);
                  const double va = arrives ? std::sqrt(va2) : 0.0;
                  d = reachDepth(va);
                  if (ev)   // hit_event F1 (paper p15j gap0_t / j5_t0): every touch, within d at the start or not, ends the step at its gap-0 time under the constant closing a,
                  {         // 2 gap / (v + va); none (no limit, still checked at the end) when it does not arrive or the root is not > 0 (no zero-length step)
                     t = std::numeric_limits<double>::infinity();
                     const double q = v + va;
                     if (arrives && q > 0.0)
                     {
                        const double t0 = 2.0 * gap / q;
                        if (t0 > 0.0 && t0 < t)
                           t = t0;
                     }
                     return true;
                  }
                  if (set.slowTouch ? !(gap > d) : !(gap > d && (!arrives || va >= set.vSteady)))   // (within d at the start, closing or receding: on it, today's rule (design 2.4, user 2026-11-23: a receding touch within d went back step after step, 750 chunk strp2 hung); slowTouch: J7 deleted, an arrival at any speed is an event (SlowTouchDesign 4.2)
                     return false;
                  const double s = gap - 0.5 * d, disc = v * v + 2.0 * a * s;
                  t = std::numeric_limits<double>::infinity();
                  if (disc >= 0.0)
                  {
                     const double q = v + std::sqrt(disc);
                     const double tr = q > 0.0 ? 2.0 * s / q : a > 0.0 ? (std::sqrt(disc) - v) / a : -1.0;
                     if (tr > 0.0)
                        t = tr;
                  }
                  return true;
               };
               // its record (the columns of a part's surface for the end's closing speed), and the step ended at it when it is the earliest so far
               const auto record = [&](TouchPred &tp) {
                  tp.mRed = L.mRed;
                  tpList.push_back(tp);
                  if (ev && !tpArmed[(size_t)tp.k])   // (hit_event F1: disarmed, its own step ended without its touch: no limit until a step that did not end on it)
                     return false;
                  if (tp.t < h)
                  {
                     lim(tp.t, 9);
                     tpSet = (int)tpList.size() - 1;
                     tpH = tp.t;
                     return true;
                  }
                  return false;
               };
               // slowTouch (SlowTouchDesign 4.3, S5: one rule for every untouched item and term): within d (J5, not an event) and closing no faster than vSteady, the touch
               // lands as a contact of its own size: the phase law of a steady contact (stepModel 1's) at its arrival, not a clock at vFloor's depth. va = sqrt(v^2 + 2 a gap);
               // dE the deeper of the squash va reaches (all the closing energy into the law) and the static squash, F(dE) = mRed a (BalanceDepth; 0 when a <= 0); om =
               // sqrt(K(dE) / mRed) the stiffness's rate there; A = sqrt((va / om)^2 + (a / om^2)^2) the swing it lands with; the midpoint step's phase error (om h)^2 / 12 of A
               // within epsRest: h <= sqrt(12 epsRest / A) / om. A touch that cannot arrive (va^2 < 0, or v <= 0 and a <= 0, as predict's) sets none (S2). No floor, no swing cap.
               // The limit (infinity: none), and its dE, om, A for StepDiag
               const auto slowLim = [&](const double gap, const double v, const double a, double &dEw, double &omW, double &aW) {
                  const double va2 = v * v + 2.0 * a * gap;
                  if (!(va2 >= 0.0 && (v > 0.0 || a > 0.0)))
                     return std::numeric_limits<double>::infinity();
                  const double va = std::sqrt(va2);
                  dEw = std::max(reachDepth(va), a > 0.0 ? BalanceDepth(L, L.mRed * a) : 0.0);
                  omW = std::sqrt(L.K(dEw) / L.mRed);
                  // h_w = sqrt(12 epsRest / A) / om written as sqrt(12 epsRest / (A om^2)), A om^2 = sqrt(va^2 om^2 + a^2): the same value, finite as om -> 0 (a decelerating
                  // arrival that just reaches gap 0, va 0, a <= 0: dE 0, K 0), where A alone is 0 / 0
                  const double aom2 = std::sqrt(va * va * omW * omW + a * a);
                  aW = omW > 0.0 ? aom2 / (omW * omW) : 0.0;   // (StepDiag only)
                  const double hw = aom2 > 0.0 ? std::sqrt(12.0 * set.epsRest / aom2) : set.hMax;
                  return std::min(hw, set.hMax);
               };
               if (tpKind >= 0)
               {
                  V3 aPt;
                  for (int j = 0; qAcc != nullptr && j < nq; j++)
                     aPt = aPt + hp.c[j].V() * qAcc[hp.c[j].coord];
                  const double a0 = qAcc != nullptr ? -aRelNow.Dot(n) + (partEntry ? eSlope * qAcc[hp.c[0].coord] : aPt.Dot(n)) : -aRelNow.Dot(n);   // (a part's entry by its own slope)
                  // slowTouch 4.1: the gap's own acceleration, the steady test's s'' = aRel . n + |vt|^2 / curvDist with the sign of closing (turnAcc: 0 with no turning distance)
                  const double gap = -delta, a = set.slowTouch ? a0 - turnAcc : a0;
                  double d = 0.0, t = 0.0;
                  if (predict(gap, dDot, a, d, t))
                  {
                     TouchPred tp;
                     tp.k = k;
                     tp.e = e;
                     tp.kind = tpKind;
                     tp.gap = gap, tp.v = dDot, tp.a = a, tp.d = d, tp.t = t;
                     tp.hToday = delta < 0.0 && dDot > 0.0 ? std::max(set.arrivalShare * -delta / dDot, hs) : hs;
                     tp.n = n;
                     for (int j = 0; tpKind == tkPart && j < nq; j++)
                     {
                        tp.cc[j] = coordOff[shape[it.s]->part] + hp.c[j].coord;
                        tp.cn[j] = hp.c[j].V().Dot(n);
                     }
                     tp.nc = tpKind == tkPart ? nq : 0;
                     tp.cid = cid;
                     if (tpKind == tkPart && partEntry)   // (a part's entry carries column 0 with its own slope)
                     {
                        tp.nc = 1;
                        tp.cc[0] = coordOff[shape[it.s]->part] + hp.c[0].coord;
                        tp.cn[0] = eSlope;
                     }
                     record(tp);
                     tpDone = true;
                  }
                  else if (set.slowTouch && !(dDot > set.vSteady))   // slowTouch 4.3 b, c: within d, the touch's own phase law (rule 6) or none; faster: the arrival rule below (4.3 a)
                  {
                     double dEw = 0.0, omW = 0.0, aW = 0.0;
                     const double h0 = h;
                     lim(slowLim(gap, dDot, a, dEw, omW, aW), 6);
                     if (h < h0)
                        dg.omN = omW, dg.unsteady = 0, dg.unsteadyVal = dEw, dg.unsteadyLim = aW;
                     tpDone = true;
                  }
               }
               if (ev && !tpDone && e < 0 && it.touching)   // hit_event F4: a closed contact sets no clock (lasting: none; a hit: an event, EventRun)
                  oldLim(hs);
               else if (!tpDone && delta < 0.0 && dDot > 0.0)   // reached in about two steps, not overshot
               {
                  const double ha = set.arrivalShare * -delta / dDot;
                  lim(std::max(ha, hs), ha > hs ? 3 : 1);
               }
               else if (!tpDone)
               {
                  if (!lasting)
                     lim(hs, steady ? 7 : 1);
                  else
                     oldLim(hs);   // (lasting_rule: its clock sets no step; design 2.3)
               }
               if (curvDist > 0.0 && delta > -1e-4)   // rolling round a post or a ball
               {
                  const double sp = vt.Length();
                  if (sp > 1e-9)
                     lim(set.turnMaxRad * curvDist / sp, 4);
               }
            };
            one(hp.delta, hp.n, hp.curvDist, -1, 0.0, false);
            for (int e = 0; e < hp.ne; e++)   // (an item whose own answer is out of reach is still read for its entries)
               one(hp.en[e].d, hp.en[e].n, 0.0, e, hp.en[e].slope, hp.en[e].own);
         }
         // touch_predict design 3.8b: each part's armed stops listed for the Step's end check (no PartAccel, no time limit)
         for (int p = 0; tpOn && p < np; p++)
            ListStops(p);
         int springPart = -1;   // (touch_predict: the part whose predicted spring approach set the step: the cord-ball, a ball touch)
         double spG = 0.0, spV = 0.0, spA = 0.0, spD = 0.0, spT = 0.0;
         int spWhy = 0;
         for (int p = 0; p < np; p++)
         {
            StepFactList facts(set);
            if (tpOn)   // design 3.8f: the parts' own soft springs take no prediction (engaged within d, else no limit); the cord-ball's from the ball's fNet
            {
               facts.predictOn = true;
               facts.ballF = fNet;
            }
            part[p]->StepFacts(ball, nb, set, facts);
            const double hp = std::max(facts.H(), 1e-7);
            if (hp < h)
            {
               h = hp;
               dg = StepDiag();
               dg.rule = 8;
               dg.partRule = facts.Rule();
               springPart = facts.springSet ? p : -1;
               if (facts.springSet)
                  spG = facts.sGap, spV = facts.sV, spA = facts.sA, spD = facts.sD, spT = facts.sT, spWhy = facts.Rule();
            }
         }
         if (h < 1e-7)
            dg.rule = 5;
         if (dg.rule != 5 && dg.rule != 8 && dg.entry >= 0)   // (step pieces counter: an entry set the step)
            pieceStats.set++;
         if (dg.rule != 9 && dg.rule != 19)   // (touch_predict: a later limit took the step)
            tpSet = -1;
         if (tpSet >= 0 && tpList[(size_t)tpSet].cid)   // (contact_identity counter: a touching item's entry set the step)
            pieceStats.cidTouch++;
         if (dg.rule == 8 && springPart >= 0)   // (touch_predict: the cord-ball's predicted touch set the step)
         {
            touchStats.cordPred++;
            if (FILE *const tf = TouchTraceFile())
               fprintf(tf, "%u,part%d,%d,%.4f,%.5f,%.5g,%.4f,%.4f,%.4f,,,set,spring\n", phaseMs, springPart, spWhy, spG * 1e6, spV, spA, spD * 1e6, spT * 1e6, h * 1e6);
         }
         tpStamp = stamp;
         diag = dg;
         nowStamp = stamp;
         return std::max(h, 1e-7);
      }

      // touch_predict: the first s in (0, h) where the cubic Hermite of a gap's start and end values and rates (r = d gap / dt) reaches target (G(0) > target > G(h)):
      // its turning points split [0, h] into monotone pieces, the first piece that crosses is bisected to the last representable split. <= 0: none
      // the cubic c0 + c1 u + c2 u^2 + c3 u^3's turning points (roots of c1 + 2 c2 u + 3 c3 u^2) to turn(u), by the stable form q = -(c2 + sign(c2) sqrt(D)), roots q / (3 c3)
      // and c1 / q (design 3.8, paper fix 1: the plain form loses the inner point when c3 is rounding)
      template <class F> static void HermiteTurns(const double c1, const double c2, const double c3, const F &turn)
      {
         if (c3 != 0.0)
         {
            const double D = c2 * c2 - 3.0 * c1 * c3;
            if (D > 0.0)
            {
               const double q = -(c2 + std::copysign(std::sqrt(D), c2));   // (never 0: D > 0)
               turn(q / (3.0 * c3));
               turn(c1 / q);
            }
         }
         else if (c2 != 0.0)
            turn(-c1 / (2.0 * c2));
      }
      // design 3.8d: the Hermite cubic of a gap's start and end (values, rates r = d gap / dt) below 0 at a turning point inside (0, h): a crossing that comes back in the step
      static bool HermiteDips(const double g0, const double r0, const double g1, const double r1, const double h)
      {
         const double c1 = h * r0, c2 = 3.0 * (g1 - g0) - h * (2.0 * r0 + r1), c3 = 2.0 * (g0 - g1) + h * (r0 + r1);
         bool dips = false;
         HermiteTurns(c1, c2, c3, [&](const double u) {
            if (u > 0.0 && u < 1.0 && g0 + u * (c1 + u * (c2 + u * c3)) < 0.0)
               dips = true;
         });
         return dips;
      }
      // the same cubic's rate d gap / dt at s
      static double HermiteRate(const double g0, const double r0, const double g1, const double r1, const double h, const double s)
      {
         const double c1 = h * r0, c2 = 3.0 * (g1 - g0) - h * (2.0 * r0 + r1), c3 = 2.0 * (g0 - g1) + h * (r0 + r1), u = s / h;
         return (c1 + u * (2.0 * c2 + u * 3.0 * c3)) / h;
      }
      static double HermiteFirst(const double g0, const double r0, const double g1, const double r1, const double h, const double target)
      {
         const double c0 = g0 - target, c1 = h * r0, c2 = 3.0 * (g1 - g0) - h * (2.0 * r0 + r1), c3 = 2.0 * (g0 - g1) + h * (r0 + r1);   // on u = s / h
         const auto G = [&](const double u) { return c0 + u * (c1 + u * (c2 + u * c3)); };
         double br[4] = { 0.0, 1.0, 1.0, 1.0 };
         int nbr = 1;
         const auto turn = [&](const double u) {
            if (u > 0.0 && u < 1.0)
               br[nbr++] = u;
         };
         HermiteTurns(c1, c2, c3, turn);
         std::sort(br + 1, br + nbr);
         br[nbr++] = 1.0;
         for (int i = 0; i + 1 < nbr; i++)
         {
            double lo = br[i], hi = br[i + 1];
            if (!(G(lo) > 0.0 && G(hi) <= 0.0))
               continue;
            for (;;)
            {
               const double mid = 0.5 * (lo + hi);
               if (!(mid > lo && mid < hi))
                  break;
               (G(mid) > 0.0 ? lo : hi) = mid;
            }
            return lo * h;   // (the short side)
         }
         return -1.0;
      }

      // entries_carried (piece S3, StepListDesign 3d): entry e0 of item k (its step-start list, hNow[k]) at this solve's end: its piece's true gap gEnd, by the step-start
      // entry code (Shape::StartEntries over this cycle's list, in its end measure, RubberContact::g_entriesEndAll: every piece whose nearest point is its own, pressed or not, its
      // signed depth) at the ball's end centre c1, a moving part at its solved end pose (the solve's coordinates, as SetTrials), with the start read's pressed pieces, passes and
      // seg (the entry's role as at the start: a ridge measured as a ridge), matched by the piece's id. Built once per item per solve (endSerial). False: the piece's nearest
      // point is not its own at the end (not a separate press there: no touch from it)
      bool EndEntryGap(const int k, const HitEntry &e0, const V3 &c1, double &gEnd)
      {
         const Hit &s = EndMeasure(k, c1);
         for (int j = 0; j < s.ne; j++)
            if (s.en[j].id == e0.id)
            {
               gEnd = -s.en[j].d;
               return true;
            }
         return false;
      }
      // entries_carried (piece S3 round 2, StepListDesign 3d, user 2026-12-16: 'each listed piece's gap measured once per step, at the step's end, by the touch check; the
      // next step starts from that number'): item k's end measure for this solve (endSerial), built once: from this Eval's end read when it wrote one (its pressed pieces,
      // ridges and passes), else from the step-start read (a far item)
      const Hit &EndMeasure(const int k, const V3 &c1)
      {
         if (endSer.size() < (size_t)ni)
         {
            endSer.resize((size_t)ni, -1);
            endEv.resize((size_t)ni, -1);
            hEndS.resize((size_t)ni);
         }
         Hit &s = hEndS[(size_t)k];
         if (endSer[(size_t)k] != endSerial)
         {
            const Item &it = item[k];
            const Shape *const sh = shape[it.s];
            const bool wr = wEv[k] == evalSerial && rdWhy[k] == ReadStats::kOk;
            endEv[(size_t)k] = wr ? evalSerial : -1;   // (s8c: the Eval this end measure belongs to: the next step's start carries only the accepted Eval's)
            s = wr ? hW[k] : hNow[k];
            s.ne = 0;
            if (sh->part >= 0)
            {
               if (qTe.size() < (size_t)nCoord)
                  qTe.resize((size_t)nCoord);
               for (int c = 0; c < nCoord; c++)
                  qTe[(size_t)c] = cUnk[c] >= 0 ? x[cUnk[c]] : ci[c].given;
               sh->trial = qTe.data() + coordOff[sh->part];
            }
            sh->startList = HeldList(k);   // (over the item's set: its cycle list, a fixed surface's finder list)
            RubberContact::g_entriesEndAll = true;
            sh->StartEntries(c1, ball[it.a].R, s);
            RubberContact::g_entriesEndAll = false;
            sh->startList = nullptr;
            sh->trial = nullptr;
            endSer[(size_t)k] = endSerial;
            pieceStats.endMeasures++;
         }
         return s;
      }
      std::vector<long> endSer;   // (EndEntryGap: the solve each item's end measure belongs to; grown with the items, no allocation once grown)
      std::vector<long long> endEv;   // (EndMeasure: the Eval whose end read the measure was built from, -1 the step-start read's: the next start carries only the accepted Eval's)
      long endKeepSer = -1;           // B1 (StepListDesign 15): the cycle's last Accept's solve and Eval (EndGaps; -1: none, event mode, or not the last step yet)
      long long endKeepEv = -1;
      // B1: item k's touch check end measure of the cycle's last Accept (its accepted Eval's, as StartEntriesKept's atEnd branch takes it), for the owner to keep for the next
      // cycle's first step; null: none
      const Hit *EndKept(const int k) const
      {
         return endKeepSer >= 0 && (size_t)k < endSer.size() && endSer[(size_t)k] == endKeepSer && endEv[(size_t)k] == endKeepEv ? &hEndS[(size_t)k] : nullptr;
      }
      // entries_carried: the route of item k's step start (ReadStats::Why, kOk: its written result; Written's test, uncounted)
      int WhyNotWritten(const int k) const
      {
         if (wSt[k] != stamp)
            return stamp == energyStamp ? ReadStats::kEnergy : stamp == joinStamp ? ReadStats::kJoinStamp : ReadStats::kNoAccept;
         return wOk[k];
      }
      // VPX_CARRY_CHECK=1 (diagnostics only; read once): every written result's step-start entries built per piece (StartEntriesKept) also built in full into scratch (from
      // its written result orig, no kept pieces) and compared, every entry within the step rule's reach (gap <= reach: a carried piece's is beyond it), piece ids, gap and
      // normal bit for bit; counted (PieceStats chkCarries, chkMismatch), the first 20 mismatches logged. The ball's bytes must not change
      static bool CarryCheckOn() { static const bool on = []() { const char *const e = getenv("VPX_CARRY_CHECK"); return e != nullptr && atoi(e) != 0; }(); return on; }
      void CarryCheck(const int k, const Hit &orig, const Hit &hp, const double reach) const
      {
         const Item &it = item[k];
         const Shape *const sh = shape[it.s];
         thread_local Hit full;
         full = orig;
         sh->StartEntries(ball[it.a].c, ball[it.a].R, full);
         pieceStats.chkCarries++;
         thread_local std::vector<HitEntry> a, b;
         a.clear();
         b.clear();
         for (int j = 0; j < hp.ne; j++)
            if (!(-hp.en[j].d > reach))
               a.push_back(hp.en[j]);
         for (int j = 0; j < full.ne; j++)
            if (!(-full.en[j].d > reach))
               b.push_back(full.en[j]);
         const auto less = [](const HitEntry &x, const HitEntry &y) { return x.id != y.id ? x.id < y.id : x.d < y.d; };
         std::sort(a.begin(), a.end(), less);
         std::sort(b.begin(), b.end(), less);
         bool same = a.size() == b.size();
         for (size_t j = 0; same && j < a.size(); j++)
            same = a[j].id == b[j].id && a[j].d == b[j].d && a[j].n.x == b[j].n.x && a[j].n.y == b[j].n.y && a[j].n.z == b[j].n.z;
         if (same)
            return;
         if (pieceStats.chkMismatch++ < 20)
         {
            std::string s = "carry check MISMATCH " + std::to_string(pieceStats.chkMismatch) + ": ms " + std::to_string(pfMs) + " item " + std::to_string(k) + " ball "
                            + std::to_string(it.a) + " s " + std::to_string(it.s) + " " + sh->Name() + " part " + std::to_string(sh->part) + "; per piece";
            for (const HitEntry &e : a)
               s += " " + std::to_string(e.id) + "@" + std::to_string(e.d * 1e3);
            s += " mm; full";
            for (const HitEntry &e : b)
               s += " " + std::to_string(e.id) + "@" + std::to_string(e.d * 1e3);
            PLOGW << s << " mm";
         }
      }
      std::vector<Hit> hEndS;     // (EndEntryGap: each item's end measure)
      std::vector<double> qTe;    // (EndEntryGap: the solve's end coordinates, as SetTrials writes qEnd)
      long endSerial = 0;

      // touch_predict, the step's end (design 2.3 AMENDED 2026-11-23: ball touches take 3.8c-d's go-back, one rule with stops), after a solve of length h (the step was asked
      // for hTry). stage 0: checking; 1: the net taken (its solves only traced); 2: done. Per prediction: past at the end (touching), or not past and the Hermite cubic of the
      // solved gap (start gap and rate, end gap and rate) below 0 inside the step (a crossing that came back): go back, a re-solve at the cubic's first root aimed
      // min(d, start gap) / 2 short, d the law's squash (ReachDepth) at the cubic's closing speed where it crosses 0; several: the earliest (the caller takes the earliest of
      // touches, stops and seats; still past on that shorter step: the same again, no stage limit). Past with no root short of the end: netH = today's limit for that item
      // (the caller's counted net: WARN and notice, contactsystem.cpp). Not past, the prediction that set the step: taken (end gap in [0, d], d at the end's closing speed,
      // and closing) or short (end gap > d). The end's closing speed along the start normal; an entry's end gap the larger of the object's (its nearest piece, from the solve)
      // and its own face moved along its start normal. Piece 2 (design 2.3): a moving part's surface by its end probe at the part's solved end and the relative end speed (its
      // point's through the start columns), a ball pair by the pair's end depth and the two balls' end speeds; the same bands and go-back. backs: the step's go-backs so far
      // (the trace). dip: the go-back is a dip's (the end not past); kindBack, kindNet: the counters' kind of the touch that set the go-back's or the net's length. Returns
      // the go-back's h (0: none); netH >= 0: past with no root short of the end (the net's h; not < h: the step as solved)
      double TouchEnd(const double h, const double hTry, const int backs, int &stage, bool &dip, int &kindBack, double &netH, int &kindNet)
      {
         dip = false;
         netH = -1.0;
         FILE *const tf = TouchTraceFile();
         // (kind: fixed, part, term (entry = the term's index), pair (object: ball_pair)); d: the go-back's (past, dip) or at the end's closing speed; column 8 the step's go-backs
         const auto row = [&](const TouchPred &p, const double d, const double gEnd, const double vEnd, const char *const out) {
            if (tf == nullptr)
               return;
            static const char *const kKind[4] = { "fixed", "part", "pair", "term" };
            const int s = item[p.k].s;
            fprintf(tf, "%u,%s,%d,%.4f,%.5f,%.5g,%.4f,%d,%.4f,%.4f,%.5f,%s,%s\n", phaseMs, p.kind == tkPair || s < 0 ? "ball_pair" : shape[s]->Name().c_str(), p.e, p.gap * 1e6, p.v,
                    p.a, d * 1e6, backs, h * 1e6, gEnd * 1e6, vEnd, out, p.cid ? "touching" : kKind[p.kind]);   // (contact_identity: its kind)
         };
         if (stage >= 2)
            return 0.0;
         const bool ev = EvOn();
         evNew.clear();   // (hit_event: this solve's touches; kept only if the step is accepted on it)
         evDisarm = -1;
         endSerial++;   // (entries_carried: this solve's end measures, EndEntryGap: only the items it checks; Accept measures the rest of a kept solve at the same end)
         const bool counting = stage == 0 && !tpCounted && tpSet >= 0 && hTry == tpH;
         double hBack = std::numeric_limits<double>::infinity(), hNet = hBack, setG = 0.0, setV = 0.0, setD = 0.0;
         bool anyPast = false, anyBack = false, dipBack = false;
         for (size_t j = 0; j < tpList.size(); j++)
         {
            TouchPred &p = tpList[j];
            if (p.k >= ni)
               continue;
            const Item &it = item[p.k];
            const V3 dc(x[6 * it.a], x[6 * it.a + 1], x[6 * it.a + 2]);
            // slowTouch (kinematics of a distance, d|r|/dt = v_rel . r_hat(t); runs/2026-12-09-lead28/gbtrace.md items 5-7): the end gap's rate is the end relative velocity along
            // the END normal n1, the end probe's (ie n1: the one d1 is read from; a pair's along the end centres, as p.n), not the start normal p.n, whose turn over the step
            // (a pile riding a disc: w^2 D h) read as closing. An object (fixed, part, pair: its end gap the solve's end depth) takes n1; an entry or a term (its end gap
            // partly its own face moved along p.n, its end normal not formed) and a far item (no end probe) keep p.n. The gap's rate (V_ball - V_surface point) . n, all at the
            // end along the one n1: a part's surface point's velocity sum_j c_j.V() x rate_j with the END columns, its along-n1 parts ie cn1 (where nE = n1; else the start's p.cn)
            const bool endN = set.slowTouch && p.e < 0 && !farNow[p.k];
            const V3 &nE = endN ? ie[p.k].n1 : p.n;
            const double *const cnE = endN ? ie[p.k].cn1 : p.cn;
            double vEnd = -EndRate(dc, ball[it.a].v, h).Dot(nE);
            // piece 2: a moving surface's point at the end, its start columns at each coordinate's end rate (the inertia row's trapezoid, 2 dq / h - rate, a given move's too;
            // a pose-varying inertia's p1 / I1 differs by its change over the step, a band test only); its own face moved (an entry's rule, for a term) takes them too.
            // A pair: the other ball's end rate
            double qMove = 0.0;   // (the surface's move along n over the step: a term's own end gap)
            for (int j = 0; j < p.nc; j++)
            {
               const int c = p.cc[j];
               const double dq = cUnk[c] >= 0 ? x[cUnk[c]] : ci[c].given;
               vEnd += cnE[j] * EndRate(dq, ci[c].rate, h);
               qMove += p.cn[j] * dq;
            }
            if (p.kind == tkPair)
               vEnd += EndRate(V3(x[6 * it.b], x[6 * it.b + 1], x[6 * it.b + 2]), ball[it.b].v, h).Dot(nE);
            const double d1 = farNow[p.k] ? -1.0 : ie[p.k].d1;
            // the end gap: the object's (fixed or pair: the solve's end depth; a part's surface: its end probe at the part's solved end), an entry's or a term's the larger of that
            // and its own face moved along its start normal
            double gEnd = p.e < 0 ? -d1 : std::max(-d1, p.gap + dc.Dot(p.n) - qMove);
            // a listed piece's end gap (StepListDesign 3d) is its true distance to the real piece at the end (EndEntryGap), not a flat plane's through
            // the start's nearest point (an edge's, a corner's or a curve's could read 0 or less with nothing there); a piece whose nearest point is not its own at the end is
            // not a separate press there: no touch from it. A pass (no piece, id -1) as before
            if (p.e >= 0 && p.kind != tkPair && p.e < hNow[p.k].ne && hNow[p.k].en[p.e].id >= 0)
            {
               double gT = 0.0;
               const bool own = EndEntryGap(p.k, hNow[p.k].en[p.e], ball[it.a].c + dc, gT);
               if (!own)
               {
                  pieceStats.endNotOwn++;
                  if ((int)j == tpSet)
                  {
                     setG = std::numeric_limits<double>::infinity();
                     setV = vEnd;
                     setD = 0.0;
                     if (ev && hTry == tpH)
                        evDisarm = p.k;
                  }
                  continue;
               }
               pieceStats.endMatched++;
               gEnd = gT;
               pieceStats.endPast += gEnd < 0.0 ? 1 : 0;
            }
            const bool past = gEnd < 0.0, dips = stage == 0 && !past && HermiteDips(p.gap, -p.v, gEnd, -vEnd, h);   // (past: touching at the end)
            if (ev)   // hit_event F1, F3 (paper p15j): the prediction that set the step, or one that went back, at gap <= 1e-15 m or within d (at the end's speed) and closing is
            {         // the touch (no go-back; pressed in is taken: the event's first point covers it); any other past or dipping goes back to its gap-0 crossing (Hermite,
                      // short side) and on that solve is its touch; past with no root (inside at the start) is its touch; the set one not touched is disarmed (ChooseStep)
               const double dE = farNow[p.k] ? p.d : ReachDepth(law[p.k], std::max(vEnd, 0.0), p.mRed);
               const bool isSet = (int)j == tpSet, touchOK = gEnd <= 1e-15 || (gEnd <= dE && vEnd > 0.0);
               if (isSet)
               {
                  setG = gEnd;
                  setV = vEnd;
                  setD = dE;
               }
               if ((isSet || p.past || backs >= kEvBacks) && touchOK)
               {
                  evNew.push_back(EvTouch{ p.k, vEnd, p.mRed });
                  row(p, dE, gEnd, vEnd, "ev_touch");
                  continue;
               }
               if (!isSet && stage == 0 && (past || dips) && backs < kEvBacks)
               {
                  const double s0 = HermiteFirst(p.gap, -p.v, gEnd, -vEnd, h, 0.0);
                  if (s0 > 0.0)
                  {
                     anyBack = true;
                     p.past = true;
                     if (s0 < hBack)
                     {
                        hBack = s0;
                        dipBack = dips;
                        kindBack = p.kind;
                     }
                     row(p, dE, gEnd, vEnd, past ? "ev_past" : "ev_dip");
                     continue;
                  }
               }
               if (past)
               {
                  evNew.push_back(EvTouch{ p.k, vEnd, p.mRed });
                  row(p, dE, gEnd, vEnd, "ev_inside");
                  continue;
               }
               if (isSet && hTry == tpH)   // (the step ended where it predicted)
                  evDisarm = p.k;
               continue;
            }
            if (past && p.hToday < hNet)
            {
               hNet = p.hToday;
               kindNet = p.kind;
            }
            if (stage == 0 && (past || dips))   // go back (design 3.8c-d, as StopEnd)
            {
               anyPast = anyPast || past;
               anyBack = true;
               p.past = true;
               const double s0 = HermiteFirst(p.gap, -p.v, gEnd, -vEnd, h, 0.0);   // (the crossing of 0, short side)
               const double vX = s0 > 0.0 ? -HermiteRate(p.gap, -p.v, gEnd, -vEnd, h, s0) : std::max(p.v, 0.0);
               const double d = farNow[p.k] ? p.d : ReachDepth(law[p.k], std::max(vX, 0.0), p.mRed);
               const double s = HermiteFirst(p.gap, -p.v, gEnd, -vEnd, h, 0.5 * std::min(d, p.gap));
               if (s > 0.0 && s < hBack)
               {
                  hBack = s;
                  dipBack = dips;
                  kindBack = p.kind;
               }
               row(p, d, gEnd, vEnd, past ? "past" : "dip");
               continue;
            }
            const double dEnd = farNow[p.k] ? p.d : ReachDepth(law[p.k], std::max(vEnd, 0.0), p.mRed);
            const char *const band = past ? "past" : gEnd <= dEnd && vEnd > 0.0 ? "taken" : gEnd > dEnd ? "short" : "open";
            if ((p.past || past) && (stage == 1 || backs > 0))   // (a touch that went back this step: its end on each later solve; after the net: net_*)
            {
               char out[24];
               snprintf(out, sizeof out, "%s%s", stage == 1 ? "net_" : "", band);
               row(p, dEnd, gEnd, vEnd, out);
            }
            if ((int)j == tpSet)
            {
               setG = gEnd;
               setV = vEnd;
               setD = dEnd;
            }
         }
         if (counting)
         {
            tpCounted = true;
            const int ks = tpList[(size_t)tpSet].kind;
            touchStats.predicted[ks]++;
            if (!anyBack)
            {
               const bool taken = setG <= setD && setV > 0.0, shortL = setG > setD;
               touchStats.taken[ks] += taken ? 1 : 0;
               touchStats.shortL[ks] += shortL ? 1 : 0;
               row(tpList[(size_t)tpSet], setD, setG, setV, taken ? "taken" : shortL ? "short" : "open");
            }
         }
         if (stage == 1)   // (the net's solve traced: done)
         {
            stage = 2;
            return 0.0;
         }
         if (hBack < h)
         {
            dip = dipBack;
            return hBack;
         }
         if (anyPast)   // (past with no root short of the end: the net)
            netH = hNet;
         return 0.0;
      }

      // touch_predict design 3.8c-d, the step's end against each part's armed stops (listed at the start, ListStops), after a solve of length h. Each stop's end gap
      // gap - side dq + vs h and end closing rate side (2 dq / h - rate) - vs (its coordinate's move dq, as TouchEnd); its closing acceleration from the solved step,
      // (end rate - start rate) / h. Past at the end, or the Hermite cubic of the solved gap (start, end, rates) below 0 inside the step (a crossing that came back): go back,
      // a re-solve at the cubic's first root aimed min(d, start gap) / 2 short, d (3.3) at the cubic's closing speed where it crosses 0; several: the earliest. Not past:
      // within d (at the end's speed) and arriving: take = its index (the caller accepts on the stop); more than d short: an ordinary end. A stop within d at the start is
      // not checked here (on the stop: the pin check). backs: the go-backs this step so far (the trace). dip: the go-back is a dip's (the end not past). Returns the h to
      // solve again, 0 = none
      double StopEnd(const double h, const int backs, int &take, double &takeD, bool &dip)
      {
         take = -1;
         takeD = 0.0;
         dip = false;
         FILE *const tf = TouchTraceFile();
         const auto row = [&](const StopPred &sp, const double aStep, const double d, const double gEnd, const double vEnd, const char *const out) {
            if (tf != nullptr)
               fprintf(tf, "%u,part%d,%u,%.4f,%.5f,%.5g,%.4f,%d,%.4f,%.4f,%.5f,%s,stop\n", phaseMs, sp.p, sp.s.id, sp.s.gap * 1e6, sp.s.v, aStep, d * 1e6, backs, h * 1e6, gEnd * 1e6,
                       vEnd, out);
         };
         double hBack = std::numeric_limits<double>::infinity(), takeG = INFINITY;
         bool anyPast = false, dipBack = false;
         for (size_t j = 0; j < spList.size(); j++)
         {
            StopPred &sp = spList[j];
            const int c = coordOff[sp.p] + sp.s.coord;
            const double dq = cUnk[c] >= 0 ? x[cUnk[c]] : ci[c].given;
            const double gEnd = sp.s.gap - sp.s.side * dq + sp.s.vs * h, vEnd = sp.s.side * EndRate(dq, ci[c].rate, h) - sp.s.vs, aStep = (vEnd - sp.s.v) / h;
            // d at the start with the solved step's closing acceleration (3.3: the resting term of a part pressed on at v ~ 0); within it: on the stop (pin check, nearD)
            sp.d = StopD(sp.s.m, sp.s.k, sp.s.gap, std::max(sp.s.v, 0.0), aStep);
            sp.nearStart = sp.d > 0.0 && !(sp.s.gap > sp.d);
            if (sp.nearStart)   // (within d at the start: on the stop, not an event; passed, the search's pin check pins it with its d, design 3.2d: never re-solved)
               continue;
            const bool past = gEnd < 0.0, dips = !past && HermiteDips(sp.s.gap, -sp.s.v, gEnd, -vEnd, h);
            if (past || dips)
            {
               anyPast = true;
               const double s0 = HermiteFirst(sp.s.gap, -sp.s.v, gEnd, -vEnd, h, 0.0);   // (the crossing of 0, short side)
               const double vX = s0 > 0.0 ? -HermiteRate(sp.s.gap, -sp.s.v, gEnd, -vEnd, h, s0) : std::max(sp.s.v, 0.0);
               const double d = StopD(sp.s.m, sp.s.k, 0.0, std::max(vX, 0.0), aStep);
               const double s = HermiteFirst(sp.s.gap, -sp.s.v, gEnd, -vEnd, h, 0.5 * std::min(d, sp.s.gap));
               if (s > 0.0 && s < hBack)
               {
                  hBack = s;
                  dipBack = dips;
               }
               row(sp, aStep, d, gEnd, vEnd, past ? "past" : "dip");
               continue;
            }
            const double dEnd = StopD(sp.s.m, sp.s.k, gEnd, std::max(vEnd, 0.0), aStep);
            const bool taken = gEnd <= dEnd && vEnd > 0.0;
            if (taken && gEnd < takeG)
            {
               takeG = gEnd;
               take = (int)j;
               takeD = dEnd;
            }
            if (taken || backs > 0)
               row(sp, aStep, dEnd, gEnd, vEnd, taken ? "taken" : gEnd > dEnd ? "short" : "open");
         }
         if (!anyPast)
            return 0.0;
         take = -1;
         dip = dipBack;
         return hBack < h ? hBack : 0.0;   // (0: no root short of the end; the caller's pin check and net see the excess)
      }

      static constexpr double kOnStop = 1e-10;   // (rad) a part this close to its hard stop is on it
      // One step of at most hTry (halved while the solve fails; shortened to end on a part's hard stop). Returns the time taken, 0 = failed.
      // The events of a step, in order, one loop for every part: a body with no unknown freed by the step's forces, or one already on the stop it would pass, changes the unknowns, and the step is solved again;
      // otherwise a stop passed shortens the step to end on it.
      double Step(double hTry)
      {
         EpScope eps(epStepPre);   // (VPX_EVAL_PROF)
         const NearOff nearOff(nearOn);
         for (int p = 0; p < np; p++)   // what a part keeps over one step's attempts starts afresh (PartRecords)
            part[p]->WipeStepWork();
         double h = hTry;
         int tpStage = 0;   // (touch_predict: TouchEnd's stage)
         int tcBacks = 0;   // (touch_predict design 2.3 AMENDED: this step's go-backs for a predicted touch, TouchEnd)
         tpCounted = false;
         const bool tpOn = set.touchPredict && tpStamp == stamp && !tpList.empty() && GroupFixedStepS() <= 0.0;
         int spBacks = 0;   // (touch_predict design 3.8: this step's go-backs, StopEnd)
         const bool spPath = set.touchPredict && tpStamp == stamp && GroupFixedStepS() <= 0.0;   // (piece 3: this step's stops are on the prediction; any stop search is the net)
         int sgBacks = 0;   // (touch_predict design 3.8f: this step's go-backs for a left-out spring, SpringEnd)
         sgList.clear();
         for (int p = 0; spPath && p < np; p++)   // design 3.8f: the soft springs open by more than d at the start, left out of this step's solve
         {
            SpringOut so[kMaxSpringsOut];
            const int n = part[p]->SpringsOut(so, kMaxSpringsOut);
            for (int i = 0; i < n; i++)
            {
               SpringPred sp;
               sp.p = p;
               sp.s = so[i];
               sgList.push_back(sp);
            }
            touchStats.springOut += n;
         }
         const SpringsBackIn backIn{ *this };   // (every left-out spring back in when the step returns)
         evNew.clear();   // (hit_event: set by TouchEnd on this step's solves)
         evDisarm = -1;
         bool evLandTried = false;   // (hit_event F3: a point's landing is tried once)
         nHalveDiag = 0;
         joinRounds = 0;
         failContactBuf.clear();
         struct AtGuard { ~AtGuard() { touchStats.AtFlush(false); } } atGuard;   // (counters: a Step left without Accept throws its attempts)
         touchStats.AtFlush(false);
         int nextCause = TouchStats::kCFirst;   // (counters: why the next attempt of this step runs)
         for (;;)
         {
            touchStats.atCause = nextCause;
            if (Solve(h))
            {
               EpLap(epStepEnd);   // (VPX_EVAL_PROF: the end checks: merges, link order, touch / stop / spring go-backs)
               {
                  bool freed = false;
                  for (int p = 0; p < np; p++)
                     if (part[p]->FreedByStep())
                     {
                        freed = true;
                        if (spPath)   // touch_predict design 3.8g: its stops at the start as it states them now it has an unknown, checked at the end as any other
                           ListStops(p);
                     }
                  if (freed)
                  {
                     nextCause = TouchStats::kCFreed;
                     continue;
                  }
               }
               const int backsAll = tcBacks + spBacks + sgBacks;   // (the step's go-backs so far: the traces' column 8)
               double hSg = 0.0;   // (design 3.8f: a left-out spring's go-back, 0 none)
               bool sgDip = false;
               if (spPath && !sgList.empty())   // touch_predict design 3.8f: the step's end against the left-out springs
               {
                  int engage = 0;
                  hSg = SpringEnd(h, backsAll, engage, sgDip);
                  if (engage > 0)   // within d at the start with the solved step's acceleration (or past with no root): the same step again with it in
                  {
                     touchStats.springReSolve += engage;
                     nextCause = TouchStats::kCSpringIn;
                     continue;
                  }
               }
               double hTc = 0.0, hTcNet = -1.0;   // touch_predict design 2.3 AMENDED: a predicted touch's go-back (0 none); past with no root short of the end: the net's h (>= 0)
               bool tcDip = false;
               int tcKind = tkFixed, tcNetKind = tkFixed;
               if (tpOn && tpStage < 2)   // touch_predict: the step's end against its predicted touches
                  hTc = TouchEnd(h, hTry, backsAll, tpStage, tcDip, tcKind, hTcNet, tcNetKind);
               int spTake = -1;
               double spTakeD = 0.0, hSp = 0.0;
               bool spDip = false;
               if (spPath && !spList.empty())   // touch_predict design 3.8c-d: the step's end against the armed stops; past or dipping: go back (the stop search on this path)
                  hSp = StopEnd(h, backsAll, spTake, spTakeD, spDip);
               // one rule (design 2.3 AMENDED, 3.8c): the earliest go-back of the touches, stops and left-out springs; on the shorter step each is checked again
               if (hTc > 0.0 && !(hSp > 0.0 && hSp <= hTc) && !(hSg > 0.0 && hSg < hTc))
               {
                  tcBacks++;
                  touchStats.hermite[tcKind]++;
                  touchStats.dip[tcKind] += tcDip ? 1 : 0;
                  h = hTc;
                  nextCause = TouchStats::kCTouch;
                  continue;
               }
               if (hSg > 0.0 && !(hSp > 0.0 && hSp <= hSg))   // (a spring's go-back the earliest)
               {
                  sgBacks++;
                  touchStats.springDip += sgDip ? 1 : 0;
                  h = hSg;
                  nextCause = TouchStats::kCSpring;
                  continue;
               }
               if (hSp > 0.0)
               {
                  spBacks++;
                  touchStats.stopDip += spDip ? 1 : 0;
                  h = hSp;
                  nextCause = TouchStats::kCStop;
                  continue;
               }
               if (hTcNet >= 0.0)   // past a predicted touch with no root short of the end and no other go-back: the net, today's limit for that item (counted; WARN and notice)
               {
                  tpStage = 1;
                  touchStats.net[tcNetKind]++;
                  if (hTcNet < h)
                  {
                     h = hTcNet;
                     nextCause = TouchStats::kCNet;
                     continue;
                  }
               }
               if (StopExcess() <= 0.0)
               {
                  if (tcBacks > 0)   // (design 2.3 AMENDED: a touch's go-backs per step, as the stops'; more than 4 a finding, WARN: contactsystem.cpp)
                  {
                     touchStats.touchBack[std::min(tcBacks, 4) - 1]++;
                     touchStats.touchBackMany += tcBacks > 4 ? 1 : 0;
                  }
                  if (spBacks > 0)   // (design 3.8e: go-backs per step; more than 4 a finding, WARN: contactsystem.cpp)
                  {
                     touchStats.stopBack[std::min(spBacks, 4) - 1]++;
                     touchStats.stopBackMany += spBacks > 4 ? 1 : 0;
                  }
                  if (sgBacks > 0)   // (design 3.8f: a spring's go-backs per step, as the stops')
                     touchStats.springBack[std::min(sgBacks, 4) - 1]++;
                  if (spTake >= 0)   // within d of a stop and arriving: on it, the search's own Accept (its d at the end the part's nearness for this event, design 2.4)
                  {
                     touchStats.stop[TouchStats::kTaken]++;
                     Part &P = *part[spList[(size_t)spTake].p];
                     P.stopNear = spTakeD;
                     Accept(h, true);
                     P.stopNear = 0.0;
                     books.stopSteps++;
                     return h;
                  }
                  if (spPath && !spList.empty())
                     touchStats.stop[TouchStats::kShort]++;   // (an ordinary end with armed stops)
                  if (eventMode && !evLandTried)   // hit_event F3 (paper p15j land_ex): a contact open at the point's start, pressed at its end and not a member: the point
                  {                                // ends on its touch (Illinois false position on the point's length to a depth in (0, 2e-8] m, at most 8 solves), it joins
                     evLandTried = true;
                     int kl = -1;
                     double fr = 2.0;
                     for (int k = 0; k < ni; k++)
                        if (!farNow[k] && (k >= (int)evMem.size() || evMem[(size_t)k] == 0) && d0s[k] <= 0.0 && ie[k].d1 > 0.0)
                        {
                           const double f = -d0s[k] / (ie[k].d1 - d0s[k]);
                           if (f < fr)
                              fr = f, kl = k;
                        }
                     if (kl >= 0)
                     {
                        double lo = 0.0, hi = h, dlo = d0s[kl], dhi = ie[kl].d1, hb = h;
                        for (int itr = 0; itr < 8; itr++)
                        {
                           double hm = lo + (hi - lo) * (-dlo) / (dhi - dlo);
                           hm = std::min(std::max(hm, lo + 1e-3 * (hi - lo)), hi - 1e-3 * (hi - lo));
                           touchStats.atCause = TouchStats::kCLand;
                           if (!Solve(hm))
                              break;
                           const double dm = farNow[kl] ? -1.0 : ie[kl].d1;
                           if (dm > 0.0)
                           {
                              hi = hm;
                              dhi = dm;
                              hb = hm;
                           }
                           else
                           {
                              lo = hm;
                              dlo = dm;
                              dhi *= 0.5;
                           }
                           if (dhi > 0.0 && dhi < 2e-8 && hb < h)
                              break;
                        }
                        if (hb < h)
                           evLanded.push_back(kl);
                        h = hb;
                        nextCause = TouchStats::kCLandRe;
                        continue;   // (the point solved again at its landed length; the checks after the solve as any step)
                     }
                  }
                  Accept(h, false);
                  return h;
               }
               // the step that ends on the stop (Illinois false position on the step length), then solved again there (its end state is the one taken)
               EpLap(epStopSearch);   // (VPX_EVAL_PROF)
               evNew.clear();   // (hit_event: the search's end is not the solve TouchEnd judged)
               evDisarm = -1;
               const double *const zero = zeroS;
               // each stop on its own (one rule for every part): only the stops this step's move carries a body past count. A stop the body is on and leaving is none of
               // them: taken with the others it held the search's start at 0 and every step ended after ~1e-29 s (bench F4: 3000 steps, the cycle lost)
               crossS.assign(np, 0u);
               for (int p = 0; p < np; p++)
                  crossS[p] = part[p]->CrossingStops(x, partOff[p]);
               {
                  bool pinnedOne = false;
                  for (int p = 0; p < np; p++)
                  {
                     if (crossS[p] == 0u)
                        continue;
                     bool onIt = part[p]->StopExcess(zero, partOff[p], crossS[p]) > -kOnStop;   // on a stop the move would carry it past
                     double nearD = 0.0;   // touch_predict (design 2.4): on it = a crossed stop's start gap within its d (set by StopEnd from the solved step); that d its PinOnStop's nearness
                     for (size_t j = 0; spPath && j < spList.size(); j++)
                     {
                        const StopPred &sp = spList[j];
                        if (sp.p == p && (sp.s.id & crossS[p]) != 0u && sp.s.gap <= sp.d)
                           nearD = std::max(nearD, sp.d);
                     }
                     onIt = onIt || nearD > 0.0 || part[p]->StopsMassless(crossS[p]);   // (a stop reached with no inertia: on it at any crossing, Part::StopsMassless)
                     if (part[p]->StopExcess(x, partOff[p], crossS[p]) > 0.0 && onIt)   // (the solved move tested last: ArrivingAtStop and PinOnStop may use what it found)
                     {
                        part[p]->stopNear = nearD;
                        pinnedOne = part[p]->PinOnStop(x, partOff[p]) || pinnedOne;
                        part[p]->stopNear = 0.0;
                     }
                  }
                  if (StopTraceOn() && stopLines < 12)   // diagnostics, off by default: each stop check that found a stop passed
                  {
                     char t[200];
                     snprintf(t, sizeof t, "  stop check h %.6g us pinned %d:", h * 1e6, pinnedOne ? 1 : 0);
                     stopBuf += t;
                     for (int p = 0; p < np; p++)
                     {
                        snprintf(t, sizeof t, " [p%d ex0 %.6g ex %.6g %s]", p, part[p]->StopExcess(zero, partOff[p]), part[p]->StopExcess(x, partOff[p]), part[p]->StopNote().c_str());
                        stopBuf += t;
                     }
                     stopBuf += "\n";
                     stopLines++;
                  }
                  if (pinnedOne)
                  {
                     nextCause = TouchStats::kCPinned;
                     continue;
                  }
               }
               if (spPath)   // touch_predict piece 3: today's search is the net (counted; one WARN and notice per table start, contactsystem.cpp)
                  touchStats.stop[TouchStats::kNet]++;
               double lo = 0.0, flo = std::min(StopExcessOf(zero), -1e-30), hi = h, fhi = StopExcessOf(x), hBelow = 0.0;
               int side = 0;
               bool solvedBelow = false;   // x holds the solve at hBelow (the search ended on it): no need to solve it again
               WarmFromSolve(h);
               for (int it = 0; it < 80; it++)
               {
                  double hm = (lo * fhi - hi * flo) / (fhi - flo);
                  if (!(hm > lo && hm < hi))
                     hm = 0.5 * (lo + hi);
                  searchTrace = SearchTraceOn();
                  searchBuf.clear();
                  touchStats.atCause = TouchStats::kCSearch;
                  const bool solvedHm = Solve(hm);
                  searchTrace = false;
                  if (!solvedHm)
                  {
                     if (SearchTraceOn())   // diagnostics, off by default: the failing stop-search solve, round by round
                        fprintf(stderr, "SEARCH FAIL why %c it %d hm %.6g us (lo %.6g hi %.6g h %.6g) stop excess lo %.4g hi %.4g\n%s", failWhy, it, hm * 1e6, lo * 1e6, hi * 1e6, h * 1e6, flo, fhi, searchBuf.c_str());
                     warmOn = false;
                     return EnergyStep(hTry);
                  }
                  WarmFromSolve(hm);
                  const double f = StopExcessOf(x);
                  if (f <= 0.0)
                  {
                     hBelow = hm;
                     bool arriving = true;
                     for (int p = 0; p < np; p++)   // (each searched part's last StopExcess was at this move)
                        arriving = arriving && (crossS[p] == 0u || part[p]->ArrivingAtStop());
                     if (f > -kOnStop && arriving)
                     {
                        solvedBelow = true;
                        break;
                     }
                     lo = hm;
                     flo = f;
                     if (side == -1)
                        fhi *= 0.5;
                     side = -1;
                  }
                  else
                  {
                     hi = hm;
                     fhi = f;
                     if (side == 1)
                        flo *= 0.5;
                     side = 1;
                  }
               }
               const bool endOk = hBelow > 0.0 && (solvedBelow || (touchStats.atCause = TouchStats::kCBelow, Solve(hBelow)));
               warmOn = false;
               if (StopTraceOn() && stopLines <= 12)
               {
                  char t[120];
                  snprintf(t, sizeof t, "    -> hBelow %.6g us solvedBelow %d endOk %d\n", hBelow * 1e6, solvedBelow ? 1 : 0, endOk ? 1 : 0);
                  stopBuf += t;
               }
               if (!endOk)
                  return EnergyStep(hTry);
               Accept(hBelow, true);
               books.stopSteps++;
               return hBelow;
            }
            if (nHalveDiag < kHalveDiag)   // why this attempt failed (diagnostics)
            {
               if (RoundTraceOn() && nHalveDiag == 0)
                  failRoundBuf = roundBuf;
               if (ContactTraceNow() && nHalveDiag == 0)
                  failContactBuf = contactBuf;
               HalveDiag &hd = halveDiag[nHalveDiag++];
               hd = HalveDiag();   // (slots are reused: counts are this attempt's)
               hd.why = failWhy;
               hd.h = h;
               for (int p = 0; p < np; p++)
                  part[p]->KeepFailNote(nHalveDiag - 1, resS, partOff[p]);
               hd.rounds = lastRounds;
               const RoundDiag &rl = roundDiag[std::max(0, std::min(lastRounds, kRounds) - 1)];
               hd.moveC = rl.moveC;
               hd.moveW = rl.moveW;
               for (int r = 0; r < std::min(lastRounds, kRounds); r++)   // over the failed attempt's rounds
               {
                  hd.slipFlips += roundDiag[r].nSlipFlip;
                  hd.touchFlips += roundDiag[r].nOnFlip;
                  hd.maxSliding = std::max(hd.maxSliding, roundDiag[r].nSlip);
               }
               for (int k = 0; k < 6; k++)   // the last six rounds' rim-speed changes
               {
                  const int r = std::min(lastRounds, kRounds) - 6 + k;
                  hd.lastW[k] = r >= 0 ? roundDiag[r].moveW : 0.0;
               }
               {   // the last round's residual: its three largest rows in speed units (as rn weighs them), and the contacts' states
                  const double *const R = resS;
                  for (int u = 0; u < nUnk; u++)
                  {
                     double v = 0.0;
                     if (u < 6 * nb)
                        v = R[u] * (u % 6 < 3 ? 1.0 / ball[u / 6].m : ball[u / 6].R / ball[u / 6].I());
                     else
                        for (int c = 0; c < nCoord; c++)
                           if (cUnk[c] == u)
                              v = Massless(c) ? (mlJii[c] != 0.0 ? R[u] / mlJii[c] * (2.0 / h) : 0.0) : R[u] * ci[c].invM * ci[c].reach;
                     for (int t = 0; t < 3; t++)
                        if (hd.topRow[t] < 0 || std::fabs(v) > std::fabs(hd.topVal[t]))
                        {
                           for (int m = 2; m > t; m--)
                           {
                              hd.topRow[m] = hd.topRow[m - 1];
                              hd.topVal[m] = hd.topVal[m - 1];
                           }
                           hd.topRow[t] = u;
                           hd.topVal[t] = (float)v;
                           break;
                        }
                  }
                  for (int k = 0; k < ni && hd.nCon < HalveDiag::kCon; k++)
                     if (ie[k].active)
                     {
                        HalveDiag::Con &c = hd.con[hd.nCon++];
                        c.k = k;
                        c.slide = ie[k].slipping;
                        c.ut = (float)std::sqrt(ie[k].ut2);
                        c.fRatio = ie[k].lim > 0.0 ? (float)(ie[k].ftTr / ie[k].lim) : -1.0f;
                        c.d1 = (float)ie[k].d1;
                        if (set.frictionEdge && edg[(size_t)k * kEG].att == edgeAtt)   // (friction_edge: group 0's attempt mode)
                        {
                           const EdgeG &eg = edg[(size_t)k * kEG];
                           c.mode = eg.slip ? 2 : 1;
                           c.sw = eg.sw;
                           c.held = eg.held;
                        }
                     }
               }
               hd.nRound = std::min(lastRounds, kRounds);
               for (int r = 0; r < hd.nRound; r++)   // each round's move and residual (the halved line, AppendHalveNotes)
               {
                  hd.roundMv[r] = (float)roundDiag[r].mv;
                  hd.roundRn[r] = roundDiag[r].back ? -1.0f : (float)roundDiag[r].rn;
               }
            }
            if (stopInside)   // (reads piece 5: a joined row found inside: no halving, no Accept)
               return 0.0;
            h *= 0.5;
            nextCause = TouchStats::kCHalved;
            books.halvings++;
            if (stepLasting)
               books.lastingHalvings++;
            if (h < set.hMin)
               return EnergyStep(hTry);
         }
      }

      // diagnostics of the last solve: its rounds, and per round (the first kRounds) the largest Newton change of a ball's speed (moveC, m/s) and rim speed
      // (moveW = R |dw|, m/s), the share of the Newton move taken (scale), the contacts in play, those sliding, and how many changed between sticking and sliding
      // or between touching and not since the round before
      // why the last Step's attempts failed and were halved: P a part could not begin the step, B a part's forces could not be formed (the band's path would not
      // settle), G a first guess the layer check refused 60 times, N a residual not finite, L the linear solve, D a read's set solve failed (soft_sink)
      // singular, R a Newton move the layer check refused 60 times, C not solved within maxRounds, E the end evaluation not finite
      // roundMv, roundRn: per round (the first kRounds) the round's move max(ch, grip) and the residual norm rn it started from (m/s); rn -1 marks a line-search retake
      static constexpr int kRounds = 64;
      // topRow, topVal: the last round's three largest residual rows (unknown index; speed units, m/s, as rn weighs them); con: the contacts in play at the last round
      // (item k, sliding at mu N or sticking, mid-step slip speed m/s, trial friction over mu N, end depth m)
      struct HalveDiag
      {
         char why = '?'; double h = 0.0; int rounds = 0; double moveC = 0.0, moveW = 0.0; int slipFlips = 0, touchFlips = 0, maxSliding = 0; double lastW[6] = {}; int nRound = 0; float roundMv[kRounds] = {}, roundRn[kRounds] = {};
         int topRow[3] = { -1, -1, -1 }; float topVal[3] = {};
         static constexpr int kCon = 6;
         struct Con { int k = 0; bool slide = false, held = false; int mode = 0, sw = 0; float ut = 0.0f, fRatio = 0.0f, d1 = 0.0f; };   // (mode 0 none / 1 grip / 2 slip, sw, held: friction_edge's group 0, EdgeG)
         int nCon = 0; Con con[kCon];
      };
      static constexpr int kHalveDiag = 8;
      HalveDiag halveDiag[kHalveDiag];
      // the step's failed attempts as the log lines print them (the energy-step line and the halved line, contactsystem.cpp and AdvanceAlone; one format): per attempt
      // [why, h, rounds, move, rim, slip and touch flips, sliding]; with rounds, each round's move/residual (m/s, "b" a line-search retake). Called only when a line is printed
      void AppendHalveNotes(std::string &msg, const bool rounds) const
      {
         char s[260];
         for (int a = 0; a < nHalveDiag; a++)
         {
            const HalveDiag &hd = halveDiag[a];
            snprintf(s, sizeof s, " [%c h %.3g us rounds %d move %.3g rim %.3g slipFlips %d touchFlips %d sliding %d", hd.why, hd.h * 1e6, hd.rounds, hd.moveC, hd.moveW, hd.slipFlips, hd.touchFlips, hd.maxSliding);
            msg += s;
            if (rounds)
            {
               msg += " | move/rn";
               for (int r = 0; r < hd.nRound; r++)
               {
                  if (hd.roundRn[r] < 0.0f)
                     snprintf(s, sizeof s, " b");
                  else
                     snprintf(s, sizeof s, " %.2g/%.2g", hd.roundMv[r], hd.roundRn[r]);
                  msg += s;
               }
               msg += " | last res";
               for (int t = 0; t < 3 && hd.topRow[t] >= 0; t++)
               {
                  const int u = hd.topRow[t];
                  std::string name = UnkName(u);
                  if (u >= 6 * nb)   // a part's coordinate: the part's kind
                     for (int p = np - 1; p >= 0; p--)
                        if (partOff[p] <= u)
                        {
                           name += std::string("(") + typeid(*part[p]).name() + ")";
                           break;
                        }
                  snprintf(s, sizeof s, " %s %.2g", name.c_str(), hd.topVal[t]);
                  msg += s;
               }
               msg += " | contacts";
               for (int c = 0; c < hd.nCon; c++)
               {
                  const HalveDiag::Con &cn = hd.con[c];
                  const Item &it = item[cn.k];
                  snprintf(s, sizeof s, " c%d b%d %s%d %s ut %.3g mm/s f/muN %.4g d1 %.2g um mode %s sw %d held %d", cn.k, it.a, it.b >= 0 ? "ball" : "s", it.b >= 0 ? it.b : it.s, cn.slide ? "SLIDE" : "stick", cn.ut * 1e3, cn.fRatio, cn.d1 * 1e6, cn.mode == 2 ? "slip" : cn.mode == 1 ? "grip" : "-", cn.sw, cn.held ? 1 : 0);
                  msg += s;
               }
            }
            msg += "]";
         }
      }
      // the halved lines (one per step with a halved attempt, VPX_GROUP_ROUND_TRACE not needed) printed this table start, and those over the cap not printed (contactsystem.cpp: reset at
      // SetTable, the count of the rest at the table's end)
      static constexpr int kHalvedLines = 60;
      static int &HalvedLines() { static int n = 0; return n; }
      static long &HalvedNotPrinted() { static long n = 0; return n; }
      // Rule 8 diagnostic, always on, log only: after a step with a halved attempt, one INFO line (capped at kHalvedLines per table start); pre: the caller's own part (its names, its
      // balls) ahead of the attempts. Builds the string only for a line printed
      template <class Pre> void LogHalved(const Pre &pre) const
      {
         if (nHalveDiag == 0)
            return;
         if (HalvedLines() >= kHalvedLines)
         {
            HalvedNotPrinted()++;
            return;
         }
         HalvedLines()++;
         std::string msg = "Group step: halved,";
         pre(msg);
         msg += ", attempts";
         AppendHalveNotes(msg, true);
         for (int p = 0; p < np; p++)   // each part's own note of each failed attempt's last round (a bumper's skirt rows by term, a bat's rows)
            for (int a = 0; a < nHalveDiag; a++)
            {
               const std::string note = part[p]->FailNote(a);
               if (!note.empty())
                  msg += " | part " + std::to_string(p) + " (" + typeid(*part[p]).name() + ") attempt " + std::to_string(a) + ": " + note;
            }
         if (HalvedLines() == kHalvedLines)
            msg += " (no more of these lines this table start: the count of the rest comes at its end)";
         PLOGI << msg;
      }
      std::string roundBuf, failRoundBuf;   // VPX_GROUP_ROUND_TRACE: this attempt's rounds; the first failed attempt of the step
      mutable std::string probeTrace;       // VPX_GROUP_ROUND_TRACE: the carried surfaces' probes of the last Eval (end and mid, their pieces)
      // VPX_GROUP_JAC_WINDOW=<t0>-<t1> (ms of game time; with VPX_GROUP_JAC_MODE=1 or 2; a diagnostic, read once; unset = off): the difference Jacobian is formed (mode 2: and solved with) only in
      // solves inside that window (outside it a solve runs exactly as with VPX_GROUP_JAC_MODE=0); for solves that converge in that window, each round's
      // residual and evaluations, and every Jacobian entry (balls and parts) where the solve's own (a) and central differences (f) differ by more than 10 % and 1e-6
      // (jacWinBuf, written by the owner; 600 lines in all)
      static const double *JacWindowRange()
      {
         static const double *const w = []() -> const double * {
            static double v[2];
            const char *const e = getenv("VPX_GROUP_JAC_WINDOW");
            return e != nullptr && sscanf(e, "%lf-%lf", &v[0], &v[1]) == 2 ? v : nullptr;
         }();
         return w;
      }
      static bool JacWindow(const uint32_t ms)
      {
         const double *const w = JacWindowRange();
         return w != nullptr && ms >= w[0] && ms <= w[1];
      }
      // VPX_GROUP_JAC_FILE=<file> (a diagnostic, read once; unset = off: nothing formed or written; JetBumperDesign 2.2R d3): with VPX_GROUP_JAC_MODE=1 or 2, in each round
      // of a solve inside VPX_GROUP_JAC_WINDOW (none without the window), the central-difference Jacobian also at 10 and 100 times JacFd's step (JacFd10, JacFd100;
      // the extra Evals are undone by the round's Eval at x, as NumericJacobian's own), and to the file: "JACQ t <ms> ms step <n> h <us> us round <r> rn <rn>", then per part
      // coordinate with an unknown "  jac p<p> c<c> q<i> (round <r>): qq a/f1/f10/f100" (its own diagonal), and per ball "    row q vs b<i>:" and "    col q in b<i>:" with
      // six a/f1/f10/f100 (the ball's move x y z, spin x y z). a: the solve's own Jacobian, f1/f10/f100: the differences at 1, 10, 100 times the step. No cap: the window bounds it.
      // Also per round, after the JACQ line (static features piece 4c: the static contacts judged as the parts'): each contact of the round's Eval "  con b<i> with <surface (shape
      // s) | part p (shape s) | ball j> pieces <its end probe's pieces by PieceGeo kind, sorted: R region, E edge / segment, C corner / joint / point, F face, P plane, G groove; a
      // curved feature o circle edge, w hole wall, k cut cone, l rim loop, Y author cylinder, K author cone; - none> np <peaks> N <N> <slide|stick> d1 <um> kind <the pieces' kinds in
      // words, comma-separated (no pieces: the shape's, e.g. band (post wrap))> [obj <its owner's name>]", then per ball i and ball j "  jacb b<i> b<j> r<a>:" with six a/f1/f10/f100 (ball i's row a against ball j's move x y z, spin x y z)
      static FILE *JacFile()
      {
         static FILE *const f = []() -> FILE * { const char *const e = getenv("VPX_GROUP_JAC_FILE"); return e != nullptr && e[0] != 0 ? fopen(e, "w") : nullptr; }();
         return f;
      }
      bool jacFileNow = false;   // VPX_GROUP_JAC_FILE: this round's three difference Jacobians formed (in the window, the file on); its lines are written after the round's Eval
      bool jacFileDump = false;  // VPX_GROUP_JAC_FILE: the round's main Eval: each contact's kind into jacFileCon (written by JacFileRound)
      std::string jacFileCon;
      std::string jacWinBuf, jacWinTry;
      long jacWinLines = 0, evalCount = 0, evalCountRound = 0, jacWinTryEntries = 0;   // (jacWinLines: Jacobian entry lines written, 2000 in all)
      bool jacWinDump = false;   // the main Eval of a round in the window: each contact's state into jacWinCon (the last round's is kept with the converged solve)
      std::string jacWinCon;
      // VPX_GROUP_CLAMP_TRACE=<file> (diagnostics, read once; unset = off: nothing is formed or written): each Newton round of a step that has a carried surface's
      // contact (a wire), the round's point (move or retake) and verdict (kept, rejected = taken back shorter, done), and each such contact's switches; a step is
      // written only if its attempts took more than 10 rounds in all or one failed
      static FILE *ClampFile()
      {
         static FILE *const f = []() -> FILE * {
            const char *const e = getenv("VPX_GROUP_CLAMP_TRACE");
            return e != nullptr && *e ? fopen(e, "w") : nullptr;
         }();
         return f;
      }
      bool clampDump = false;            // the main Eval of a round: each carried surface's contact into clampCon
      std::string clampCon, clampStep;   // this round's contact lines; this step's rounds
      int clampAttempt = 0, clampRounds = 0, clampFails = 0;
      bool clampRetake = false;          // the next round's point is a line-search retake
      std::string UnkName(const int u) const
      {
         if (u < 6 * nb)
         {
            static const char *const ax[6] = { "x", "y", "z", "wx", "wy", "wz" };
            return "b" + std::to_string(u / 6) + "." + ax[u % 6];
         }
         for (int c = 0; c < nCoord; c++)
            if (cUnk[c] == u)
               return "q" + std::to_string(c);
         return "u" + std::to_string(u);
      }
      // diagnostics, off by default (VPX_GROUP_CONTACT_TRACE=1): per round of an attempt, each contact's depth, normal, push, friction against mu N, stick or slide, and each part's
      // state and row terms (Part::ContactNote); the first failed attempt of a step kept in failContactBuf, printed for the first kContactTraceSteps energy steps of a run (contactsystem.cpp)
      static bool ContactTraceOn() { static const bool on = []() { const char *const e = getenv("VPX_GROUP_CONTACT_TRACE"); return e != nullptr && atoi(e) != 0; }(); return on; }
      static constexpr int kContactTraceSteps = 3;
      static int &ContactTraceLeft() { static int n = kContactTraceSteps; return n; }   // steps still to print
      static bool ContactTraceNow() { return ContactTraceOn() && ContactTraceLeft() > 0; }
      struct ContactDiag { V3 n; double dm = 0.0, N = 0.0, fe = 0.0, fd = 0.0, ft = 0.0, ftTr = 0.0, lim = 0.0, ut = 0.0, qN = 0.0, qF = 0.0; int nq = 0; };   // an Eval's values, copied (never read back by the step)
      std::vector<ContactDiag> cDiag;
      std::string contactBuf, failContactBuf;
      // diagnostics, off by default (VPX_GROUP_HISTORY_TRACE=1): a group with a part keeps its last kHistory accepted steps (Accept), one line each: the energy over the step against its
      // books' change, each part, each ball, each contact touching or in play; printed with the run's first energy-step warning (contactsystem.cpp). Read only
      static bool HistoryTraceOn() { static const bool on = []() { const char *const e = getenv("VPX_GROUP_HISTORY_TRACE"); return e != nullptr && atoi(e) != 0; }(); return on; }
      static constexpr int kHistory = 50;
      std::string history[kHistory];
      long historyN = 0;          // steps kept so far (the newest at (historyN - 1) % kHistory)
      unsigned pfMs = 0;          // patch_friction: the table time at the cycle's start (ms), for its counter's log
      unsigned histMs = 0;        // the caller's table time at the cycle's start (ms) and how far the cycle is (s): the steps' times
      double histClock = 0.0;
      bool histInEnergy = false;  // an Accept inside EnergyStep (its move may be restored)
      long histCycle = 0;         // the caller's cycle count (a new cycle: the group was gathered again from the table)
      // the group's energy as Energy() sums it, by where it sits (J): the balls' motion, their place (gravity and fields), the contacts' springs, each part, the pair form
      static constexpr int kHistParts = 8;
      struct HistE { double tot = 0.0, ke = 0.0, pe = 0.0, con = 0.0, form = 0.0, parts[kHistParts] = {}; int nb = 0, np = 0, ni = 0, touching = 0; long cycle = -1, eSteps = -1; size_t sig = 0; bool valid = false; };
      HistE HistEnergy() const
      {
         HistE s;
         for (int i = 0; i < nb; i++)
         {
            const Ball &b = ball[i];
            if (b.held)
               continue;
            s.ke += 0.5 * b.m * b.v.Dot(b.v) + 0.5 * b.I() * b.w.Dot(b.w);
            s.pe += -b.m * set.g.Dot(b.c) + (nf > 0 && b.fieldScale != 0.0 ? FieldEnergy(b) : 0.0);
         }
         for (int k = 0; k < ni; k++)
            if (item[k].touching)
            {
               Hit hp;
               Probe(item[k], ball, hp, false);
               s.con += item[k].Energy(hp) + item[k].ShearE(hp.delta);
               if (set.rollModel == 1)
                  s.con += item[k].RollE(hp.delta);   // (as Energy)
               s.touching++;
            }
         double ep = 0.0;
         for (int p = 0; p < np; p++)
         {
            const double e = part[p]->Energy(ball, nb);
            ep += e;
            if (p < kHistParts)
               s.parts[p] = e;
            s.sig = s.sig * 1000003u + (size_t)(const void *)part[p];   // which parts: the group's name across cycles
         }
         s.form = FormEnergy(ball);
         s.tot = s.ke + s.pe + s.con + ep + s.form;
         s.nb = nb;
         s.np = np;
         s.ni = ni;
         s.cycle = histCycle;
         s.eSteps = books.energySteps;
         s.valid = true;
         return s;
      }
      HistE histLast[kHistParts];   // the last accepted step's end of each group seen (by sig), oldest replaced
      int histLastNext = 0;
      std::string HistoryDump() const
      {
         std::string o;
         for (long i = std::max(0L, historyN - kHistory); i < historyN; i++)
            o += history[i % kHistory] + "\n";
         return o;
      }
      void HistoryKeep(const double h, const HistE &s0, const Books &bk0)
      {
         char t[700];
         const HistE s1 = HistEnergy();
         const double dDrive = books.driveJ - bk0.driveJ, dLoss = books.Losses() - bk0.Losses(), E0 = s0.tot, E1 = s1.tot;
         // the gap: this step's start against the same group's last accepted end (energy that came in between steps or cycles, outside any step's books), by where it sits
         HistE *prev = nullptr;
         for (HistE &l : histLast)
            if (l.valid && l.sig == s0.sig)
               prev = &l;
         std::string gap;
         if (prev == nullptr)
            gap = " | gap: first step of this group seen";
         else
         {
            const HistE &a = *prev;
            int g = snprintf(t, sizeof t, " | gap %.5g uJ (ballKE %.4g ballPE %.4g contacts %.4g form %.4g", (s0.tot - a.tot) * 1e6, (s0.ke - a.ke) * 1e6, (s0.pe - a.pe) * 1e6, (s0.con - a.con) * 1e6, (s0.form - a.form) * 1e6);
            for (int p = 0; p < std::min(s0.np, kHistParts) && g < 600; p++)
               g += snprintf(t + g, sizeof t - g, " p%d %.4g", p, (s0.parts[p] - a.parts[p]) * 1e6);
            snprintf(t + g, sizeof t - g, ")%s%s%s nb %d->%d ni %d->%d touching %d->%d", s0.cycle != a.cycle ? " NEW-CYCLE" : " same-cycle", s0.eSteps != a.eSteps ? " ENERGY-STEP-BETWEEN" : "",
                     a.np != s0.np ? " PARTS-CHANGED" : "", a.nb, s0.nb, a.ni, s0.ni, a.touching, s0.touching);
            gap = t;
         }
         if (prev == nullptr)
         {
            prev = &histLast[histLastNext];
            histLastNext = (histLastNext + 1) % kHistParts;
         }
         *prev = s1;
         int n = snprintf(t, sizeof t, "  #%ld grp %04zx t %u ms + %.3f us h %.4g us%s | E0 %.9g E1 %.9g uJ dE %.5g drive %.5g loss %.5g rise %.5g uJ (normal %.4g slip %.4g shear %.4g twist %.4g roll %.4g part %.4g brake %.4g)",
                          historyN, s0.sig & 0xffff, histMs, histClock * 1e6, h * 1e6, histInEnergy ? " ENERGY-STEP" : "", E0 * 1e6, E1 * 1e6, (E1 - E0) * 1e6, dDrive * 1e6, dLoss * 1e6, (E1 - E0 - dDrive + dLoss) * 1e6,
                          (books.normalLossJ - bk0.normalLossJ) * 1e6, (books.slipJ - bk0.slipJ) * 1e6, (books.shearDampJ - bk0.shearDampJ) * 1e6, (books.twistJ - bk0.twistJ) * 1e6,
                          (books.rollJ - bk0.rollJ) * 1e6, (books.partLossJ - bk0.partLossJ) * 1e6, (books.spinBrakeJ - bk0.spinBrakeJ) * 1e6);
         std::string line(t, std::max(0, std::min(n, (int)sizeof t - 1)));
         line += gap;
         for (int p = 0; p < np; p++)
            line += " | p" + std::to_string(p) + " " + part[p]->HistoryNote();
         for (int i = 0; i < nb; i++)
         {
            const Ball &b = ball[i];
            snprintf(t, sizeof t, " | b%d c %.4f %.4f %.4f mm speed %.5g m/s KEt %.5g KEw %.5g uJ", i, b.c.x * 1e3, b.c.y * 1e3, b.c.z * 1e3, b.v.Length(), 0.5 * b.m * b.v.Dot(b.v) * 1e6, 0.5 * b.I() * b.w.Dot(b.w) * 1e6);
            line += t;
         }
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            const ItemEnd &e = ie[k];
            if (!it.touching && !e.active)
               continue;
            Hit hp;
            Probe(it, ball, hp, false);
            const double vn = it.touching ? it.Energy(hp) : 0.0, vs = it.touching ? it.ShearE(hp.delta) : 0.0;
            const double vr = it.touching && set.rollModel == 1 ? it.RollE(hp.delta) : 0.0;
            const bool cd = e.active && (int)cDiag.size() >= ni;
            snprintf(t, sizeof t, " | c%d b%d %s%d t%d d %.5g um (solve d1 %.5g) n_z %.4f N %.5g Ft %.4g muN %.4g %s V %.5g Vs %.4g Vr %.4g uJ", k, it.a, it.b >= 0 ? "ball b" : "s", it.b >= 0 ? it.b : it.s,
                     it.touching ? 1 : 0, hp.delta * 1e6, e.d1 * 1e6, hp.n.z, cd ? cDiag[k].N : 0.0, cd ? cDiag[k].ft : 0.0, cd ? cDiag[k].lim : 0.0, e.slipping ? "SLIDE" : "stick", vn * 1e6, vs * 1e6, vr * 1e6);
            line += t;
         }
         history[historyN % kHistory] = line;
         historyN++;
      }
      char overWhy = '?';                   // why StepsOver lost its cycle (F, Z, G)
      std::string stopBuf;                  // VPX_GROUP_STOP_TRACE=1: this cycle's stop checks (the first 12)
      int stopLines = 0;
      static bool StopTraceOn() { static const bool on = []() { const char *const e = getenv("VPX_GROUP_STOP_TRACE"); return e != nullptr && atoi(e) != 0; }(); return on; }
      // after an energy step: the balls and contacts it saved at the step's start, and the warm start then in hand, full precision (for an exact replay; m, m/s, rad/s)
      std::string StartNote() const
      {
         std::string msg;
         char z[700];
         for (int i = 0; i < nb; i++)
         {
            const Ball &b = esB0[i];
            snprintf(z, sizeof z, " [ball %d c %.17g %.17g %.17g v %.17g %.17g %.17g w %.17g %.17g %.17g m %.17g R %.17g fExt %.17g %.17g %.17g a %.17g %.17g %.17g alpha %.17g %.17g %.17g warmA %.17g %.17g %.17g warmAl %.17g %.17g %.17g warmOn %d]",
               i, b.c.x, b.c.y, b.c.z, b.v.x, b.v.y, b.v.z, b.w.x, b.w.y, b.w.z, b.m, b.R, b.fExt.x, b.fExt.y, b.fExt.z, esA0[i].x, esA0[i].y, esA0[i].z,
               esAl0[i].x, esAl0[i].y, esAl0[i].z, warmA[i].x, warmA[i].y, warmA[i].z, warmAl[i].x, warmAl[i].y, warmAl[i].z, (int)warmOn);
            msg += z;
         }
         for (int k = 0; k < ni; k++)
         {
            const Item &it = esI0[k];
            if (!it.touching && it.xi.x == 0.0 && it.xi.y == 0.0 && it.xi.z == 0.0)
               continue;
            snprintf(z, sizeof z, " [item %d a %d b %d s %d touching %d xi %.17g %.17g %.17g th %.17g %.17g %.17g tw %.17g]",
               k, it.a, it.b, it.s, (int)it.touching, it.xi.x, it.xi.y, it.xi.z, it.ra.th.x, it.ra.th.y, it.ra.th.z, it.ra.tw);
            msg += z;
         }
         return msg;
      }
      // back: a line-search round (the last move retaken shorter); grip: the parts' grip change after the move (m/s)
      // mv: the round's move max(ch, grip), as the no-progress rule reads it; rn: the residual norm the round started from (m/s)
      struct RoundDiag { double moveC = 0.0, moveW = 0.0, scale = 1.0, grip = 0.0, mv = 0.0, rn = 0.0; int nActive = 0, nSlip = 0, nSlipFlip = 0, nOnFlip = 0, back = 0; };
      RoundDiag roundDiag[kRounds];
      // Settings::jacMode: the solve's own Jacobian and the central-difference one at the last round of the last solve (rows: per ball the momentum residual 3,
      // then the spin residual 3; columns: per ball the move 3, then the spin change 3)
      Jac JacAna() { return Jac(jacAnaS, jStride); }
      Jac JacFd() { return Jac(jacFdS, jStride); }
      Jac JacFd10() { return Jac(jacFd10S, jStride); }     // VPX_GROUP_JAC_FILE: at 10 x JacFd's step
      Jac JacFd100() { return Jac(jacFd100S, jStride); }   // VPX_GROUP_JAC_FILE: at 100 x JacFd's step
      int jacRound = 0;
      int jacNow = 0;   // this solve's Settings::jacMode (with VPX_GROUP_JAC_WINDOW: the mode inside the window, 0 outside)

      // Test tooling, off by default (VPX_TEST_IMPULSES=1; read only: no value of a step depends on it): the impulse each force of the group gives each ball over the
      // accepted steps, h x the force and h x the torque about the ball's centre of the Eval the step was accepted on (implicit midpoint: m (v1 - v0) = h x their sum, to the
      // solve's tolerance). Keyed by group ball and source: a contact's shape Name() ("shape<s>" when it has none), "#<j>" for the pair with group ball j, "gravity",
      // "fext" (the held outside force), "field", "pairform", "brake" (the spin brake's torque), "part<p>" (a part's own force on a ball, the cord's), "energystep" (an
      // energy step's whole momentum change less gravity's: it has no force law). Summed over a use; the owner clears it (ImpClear) and keeps it only when it keeps the use's result.
      static bool ImpOn() { static const bool on = []() { const char *const e = getenv("VPX_TEST_IMPULSES"); return e != nullptr && atoi(e) != 0; }(); return on; }
      struct ImpSum { V3 J, L; };
      std::map<std::pair<int, std::string>, ImpSum> imp;
      void ImpClear() { imp.clear(); }
      void ImpAdd(const int b, const std::string &src, const V3 &J, const V3 &L)
      {
         if (J.x == 0.0 && J.y == 0.0 && J.z == 0.0 && L.x == 0.0 && L.y == 0.0 && L.z == 0.0)
            return;
         ImpSum &s = imp[std::make_pair(b, src)];
         s.J = s.J + J;
         s.L = s.L + L;
      }

   private:
      // ImpOn: the last Eval's forces by source. Per ball: gravity, fExt, the fields, the pair form (forces), the brake (torque); per item k, impIt[4k ..]: its force and
      // torque on ball a, then on ball b (a pair); per part and ball (p * nb + i): the part's own force and torque
      std::vector<V3> impG, impX, impFld, impForm, impBrake, impIt, impPF, impPM;
      void ImpAccept(const double h)
      {
         if (impG.size() < (size_t)nb || impIt.size() < 4 * (size_t)ni || impPF.size() < (size_t)np * nb)   // (no Eval of this shape before: a gap the check shows)
            return;
         for (int i = 0; i < nb; i++)
         {
            ImpAdd(i, "gravity", impG[i] * h, V3());
            ImpAdd(i, "fext", impX[i] * h, V3());
            ImpAdd(i, "field", impFld[i] * h, V3());
            ImpAdd(i, "pairform", impForm[i] * h, V3());
            ImpAdd(i, "brake", V3(), impBrake[i] * h);
         }
         for (int k = 0; k < ni; k++)
         {
            if (farNow[k])
               continue;
            const Item &it = item[k];
            const V3 *const o = &impIt[4 * (size_t)k];
            std::string name;
            if (it.b >= 0)
               name = "#" + std::to_string(it.b);
            else
            {
               if (shape[it.s] != nullptr)
                  name = shape[it.s]->Name();
               if (name.empty())
                  name = "shape" + std::to_string(it.s);
            }
            ImpAdd(it.a, name, o[0] * h, o[1] * h);
            if (it.b >= 0)
               ImpAdd(it.b, "#" + std::to_string(it.a), o[2] * h, o[3] * h);
         }
         for (int p = 0; p < np; p++)
            for (int i = 0; i < nb; i++)
               ImpAdd(i, "part" + std::to_string(p), impPF[(size_t)p * nb + i] * h, impPM[(size_t)p * nb + i] * h);
      }
      // an energy step's momentum change (EnergyStepCore): its own entry, the impulses of the Accepts inside it dropped (some are restored)
      double EnergyStep(const double hTry)
      {
         touchStats.AtFlush(false);   // (counters: the step's attempts thrown)
         if (stopInside)   // (reads piece 5: a joined row found inside: no energy step)
            return 0.0;
         evNew.clear();   // (hit_event: no touch is taken from a step that fell to the energy step)
         evDisarm = -1;
         if (!ImpOn())
            return EnergyStepCore(hTry);
         const std::map<std::pair<int, std::string>, ImpSum> imp0 = imp;
         std::vector<V3> v0((size_t)nb), w0((size_t)nb);
         for (int i = 0; i < nb; i++)
         {
            v0[i] = ball[i].v;
            w0[i] = ball[i].w;
         }
         const double hs = EnergyStepCore(hTry);
         imp = imp0;
         for (int i = 0; i < nb; i++)
         {
            const V3 G = set.g * ball[i].m * hs;
            ImpAdd(i, "gravity", G, V3());
            ImpAdd(i, "energystep", (ball[i].v - v0[i]) * ball[i].m - G, (ball[i].w - w0[i]) * ball[i].I());
         }
         return hs;
      }

      // scratch of the step being solved (no allocation)
      struct ItemEnd
      {
         bool active = false, slipping = false;
         double d0 = 0.0, d1 = 0.0;
         V3 n1;   // the end probe's normal (h1.n, d1's; a pair's along the end centres, b to a): TouchEnd's end closing rate (slowTouch); unset for a far item
         double cn1[7] = {};   // slowTouch: a part's surface, the end probe's columns along n1 (h1.c[j].V() . h1.n, j < h1.nc; Hit::c's size): TouchEnd's surface rate; 0 past h1.nc
         V3 xi1;
         RubberContact::RollAngle ra1;   // the rolling and twist springs' end angles (roll_model 1)
         double normalLoss = 0.0, slip = 0.0, shearDamp = 0.0, twist = 0.0, roll = 0.0;
         double memLossS = 0.0, memLossR = 0.0;   // patch_friction: the memory rule's loss booked in e.slip, e.roll (shear; rolling and twist), J
         double ut2 = 0.0, ftTr = 0.0, lim = 0.0;   // diagnostics, never read by the step: the mid-step slip speed squared (m2/s2), the trial friction force and mu N (N)
         // friction_edge (never read by the step): this Eval's slip losses below 0 (energy made: should not happen), J; grip groups over mu N trimmed, their excess (|Ft| - mu N) h (N s);
         // groups past the item's slots (kEG)
         double gsLoss = 0.0, edTrimEx = 0.0;
         int edTrim = 0, edOver = 0;
         RubberContact::SlipMem sm;   // friction_edge: the item's one stretch's grip / slip record at this Eval's end (several groups: group 0's; Accept keeps it as Item::sm)
      };
      Buf<Item> law;             // the law each contact uses in this step (held, or taken at the step's start)
      // Probes kept instead of repeated (a tube probe is most of a step's cost): the positions now (ChooseStep; valid while nowStamp == stamp), and the end and
      // mid-step positions of the move the range check accepted (the next Eval looks at the same positions)
      mutable Buf<Hit> hNow;
      mutable long nowStamp = -1;
      long stamp = 0;            // counts changes of the positions (Configure, Accept)
      // reads piece 1 (ReadsDesign 3, 4): each item's written result, the end read of the Eval the step was accepted on, copied inside Eval from its own read (never from
      // the trial cache h1c / hmc, which an untaken trial overwrites after the last Eval). Taken while wSt == stamp and wOk == kOk (Accept sets both): the next step's
      // start read and the cycle end's books take it instead of probing
      Buf<Hit> hW;
      Buf<long> wSt;               // the stamp Accept made it valid for (0 none; every stamp in use is >= 1)
      Buf<char> wOk;               // Accept's verdict: ReadStats::kOk, else why it is not taken
      Buf<long long> wEv;          // the Eval that read it (evalSerial)
      Buf<char> rdWhy;             // that read's own kind: kOk a probe, kEvent / kCompact not a probe
      mutable Buf<char> rdKind;    // item k's last end read by ProbeMove: kOk a probe, kEvent a frozen shift, kCompact a compact read
      Buf<double> evX;             // the last Eval's move xv (its first evN unknowns): Accept takes its written results only on the same x
      long long evalSerial = 0;
      int evN = -1;
      double evH = 0.0;
      long energyStamp = -1, joinStamp = -1;   // the stamp an energy step / a mid-step join left (for the counters)
      mutable int niStep = 0;      // the items at the step's start (ChooseStep): one added after it joined mid-step
      std::vector<char> pKept;     // each part's ReadKept at the last Accept (grown with the parts)
      // StepListDesign 8 (s8c): a listed part contact's one read per step is its step-start read hNow, made on its cycle list (startNear, HeldList); lVer: the list version
      // it was read on (nearVer): a list rebuilt inside the step reads it once more on the new list (a new set, not a repeat)
      mutable Buf<long> lVer;
      mutable const NearList *startNear = nullptr;   // (the step-start read of a part item: its cycle list; Probe takes it while startRd)
      mutable bool startRd = false;
      // StepListDesign 8.5 (s8d): the gaps measured at a solve's end for the next step's start (EndGaps): carrySt the stamp they were measured at, carryNi the items then,
      // cOk[k] item k's route there (0 none, 1 written with its entries per piece, 2 untouched skipped by its bound, 3 untouched read per piece, 4 read in full, 5 written
      // with the touch check's end measure, 6 a ball-ball written result), cRt[k] its pieces' reach (EndReach); carryPend: formed and not yet taken or dropped; lastBump:
      // why stamp last moved outside a solve (PieceStats::notTaken's index)
      mutable long carrySt = -1;
      mutable int carryNi = 0;
      mutable bool carryPend = false;
      mutable std::vector<char> cOk;
      mutable std::vector<double> cRt;
      mutable int lastBump = 5;
      long nearVer = 1;            // counts changes of the cycle lists (CycleList resets)
      // the law taken at the step's start from an unchanged start read, once per step (BeginAttempt): valid while lawSt == stamp (ChooseStep's copy, prepared with the
      // reduced mass, is its own)
      Buf<ContactLaw::Law> lawK;
      mutable Buf<long> lawSt;
      // StepListDesign 8 (s8c): item k's attempt start takes the step start's read hNow (a listed part's made on its cycle list, startNear): true. A list rebuilt inside
      // the step (nearVer moved): read once more there on the new list (a new set; its kept pieces: only those new to it measured), counted. False: positions moved since
      // the step's start, or a listed frozen event member (ProbeStartOf's frame)
      bool NowListed(const int k, const int caller) const
      {
         const Item &it = item[k];
         if (nowStamp != stamp)
            return false;
         if (it.nearK < 0)
            return true;
         if (eventMode && k < (int)evFz.size() && evFz[(size_t)k].on)
            return false;
         if (lVer[k] == nearVer)
         {
            readStats.taken[caller]++;
            return true;
         }
         it.gapSkip = false;
         StartReadKept(k, KeptReach(k));
         lVer[k] = nearVer;
         lawSt[k] = 0;   // (its law is taken again from this read)
         readStats.probed[caller]++;
         return true;
      }
      // TakeLaw into law[k] (law[k] = item[k] already) from the start read h0; once: h0 is the step's unchanged start read, so the law taken at the step's first attempt is
      // the same doubles: kept and put back (the Law part of law[k]) instead of taken again
      void TakeLawOnce(const int k, const Hit &h0, const bool once)
      {
         if (once && lawSt[k] == stamp)
         {
            static_cast<ContactLaw::Law &>(law[k]) = lawK[k];
            return;
         }
         TakeLaw(law[k], h0);
         lawSt[k] = 0;
         if (!once)
            return;
         lawK[k] = static_cast<const ContactLaw::Law &>(law[k]);
         lawSt[k] = stamp;
      }
      // the written result of item k, or null with why not counted (caller: ReadStats::Caller); Probe's answer at the positions now when not null
   public:
      // reads piece 4: item k's written result with no count (the cycle end keeps it for the next cycle: KeptRead), null none
      const Hit *WrittenPeek(const int k) const
      {
         if (wSt[k] != stamp || wOk[k] != ReadStats::kOk)
            return nullptr;
         return &hW[k];
      }
      // reads piece 4: a cycle-start user's read of item k: the kept read SetShapeItem took (counted taken), null none (counted probed: the caller reads)
      const Hit *StartRead(const int k, const int caller) const
      {
         const Hit *const w = WrittenPeek(k);
         (w != nullptr ? readStats.taken : readStats.probed)[caller]++;
         return w;
      }
      // reads piece 4: item k's kept read from the last cycle, taken at this cycle's start: its written result at this stamp (the step's start, the books and the raise take it)
      void SeedStart(const int k, const Hit &h)
      {
         hW[k] = h;   // (entries_carried: the cycle's first step start measures its entries over the cycle's new set, SlowForces)
         wSt[k] = stamp;
         wOk[k] = ReadStats::kOk;
      }
      // ball ib's fixed surfaces' lists remade inside the cycle (the finder's query made again after a solved end beyond the reach, ContactSurfaceHost::FinderInsideBall; the
      // finder counts and tells the fault): each of its fixed items' sets emptied with its list, as RemakeSet for a part's; counted as the ball's case (setRemade[0])
      void FixedSetsRemade(const int ib)
      {
         pieceStats.setRemade[0]++;
         for (int j = 0; j < ni; j++)
            if (item[j].a == ib && item[j].b < 0 && shape[item[j].s]->part < 0)
               RemakeSet(j);
      }
      const Hit *Written(const int k, const int caller) const
      {
         int why = ReadStats::kOk;
         if (wSt[k] != stamp)
            why = stamp == energyStamp ? ReadStats::kEnergy : stamp == joinStamp ? ReadStats::kJoinStamp : ReadStats::kNoAccept;
         else if (wOk[k] != ReadStats::kOk)
            why = wOk[k];
         if (why == ReadStats::kOk)
         {
            readStats.taken[caller]++;
            return &hW[k];
         }
         readStats.probed[caller]++;
         readStats.why[why]++;
         return nullptr;
      }

   private:
      Buf<Hit> h1c, hmc;
      // StepListDesign 8.1 (pr): each item's end and mid read of the last Eval that read it (h1e, hme; read in place), that Eval's serial (eRd), and the key of the last
      // Eval whose item loop ran whole (evKeyOk, at rdSer): an Eval at the same rdSer, h and move x takes each item read by that Eval from here, no read. rdSer counts every
      // change of a read's inputs other than the move (BeginAttempt, Accept, InRange's reads, an item made or its record begun); icX: InRange's move (VPX_CARRY_CHECK only)
      Buf<Hit> h1e, hme;
      Buf<long long> eRd;
      Buf<double> icX;
      long long rdSer = 0, evKeyRd = -1;
      bool evKeyOk = false;
      Buf<double> d0s;
      Buf<Hit> h0s;   // each item's start read of the attempt, whole (BeginAttempt)
      Buf<Ball> b1r, bmr;        // InRange's moved balls
      Buf<ItemEnd> ie;
      // patch_friction (piece 2b-1): one friction group of a step (Eval): its inputs (normal at the middle n, end gradient direction nD, depths, its load fe + fd = N, aE,
      // its chord slope kc and normal stiffness kn, the end gradient gm, its memory xi, ra) and the friction's results the slope reads
      struct FG
      {
         V3 n, nD, xi;
         RubberContact::RollAngle ra;
         double d0 = 0.0, d1 = 0.0, dm = 0.0, fe = 0.0, fd = 0.0, N = 0.0, aE = 0.0, dadfE = 0.0, kc = 0.0, kn = 0.0, gm[3 + 7] = {};
         Law::Path P;   // the group's depth path d0 -> d1 (contactlaw.h; GroupLoad, or the merged contact's for one group)   // (gm: on the ball's centre, then a carried surface's columns: P3b piece 2)
         // soft_cut (brief_d0slope 2): the middle depth dm's own gradient, -d dm/dcm (its middle patch's -n grad, several: their level form's; no middle patch: nD), and gmM its
         // slope as gm's (the rows take half: the middle moves half the end's move); soft_cut 0: mD = nD, gmM = gm
         V3 mD;
         double gmM[3 + 7] = {};
         bool touching = false;
         RubberContact::SlipMem sm, smEnd;   // friction_edge: the group's record read (the item's, or the contact's; none: default) and written (this Eval's end)
         int trCmn = -1, trFound = -1;   // (VPX_PATCH_TRACE: hm patches sharing a piece with the group (0: its reference plane); CidMemory's found (-1 not called, -2 not touching))
         // results
         V3 Ft, xi0, xi1, ut, FsTr, rA, rB, wr, wtR, mhR;
         V3 rlD1;                         // fix2b piece 1b: the rolling torque's change with the end depth, dMr/dd1 (roll_model 1; several groups: the group's own d1; 0 on B-lin)
         M3 RmS;
         RubberContact::RollAngle ra1;
         double kS = 0.0, kSp = 0.0, ctSp = 0.0, k0 = 0.0, k1 = 0.0, ct = 0.0, limS = 0.0, flTr = 0.0, kTw = 0.0, kkTw = 0.0, sRo = 0.0, rhoR = 0.0, wlR = 0.0;
         double twD1 = 0.0, twA = 0.0, twN = 0.0, twF = 0.0, limN = 0.0, limF = 0.0, twM = 0.0, twLim = 0.0;
         int twSt = 0;
         bool slipping = false, rollS = false;
         V3 kSpV, ctSpV;                  // dkS/dc1, dct/dc1 (a ring node's: ringG)
         double ks = 0.0, krs = 0.0, kws = 0.0;      // plan 2.4: the stiffness its memory was stored at (shared at a split, summed at a join), 0 none
         V3 Vg;                                      // P3: a rotating column's point speed at the group's own point, V_m + W x (x_g - x_m) (several groups only)
         double k0p = 0.0, kr0p = 0.0, kw0p = 0.0;   // (its start stiffness, as the block takes it: for the split's shares)
         double ktW0 = 0.0, ktW1 = 0.0;              // ring contact (R5): its start and end patch's HitPatch::ktW (a ring node: shear stiffness Gs ktW, not the law's Kt(d)); 0 unset
         double ktS1 = 0.0;                          // ring contact (F-a): its end patch's span total (HitPatch::ktS; the end missing: the start's); 0 unset
         V3 ktWg1, ktSg1;                            // brief_ring2 S3: their slopes on the ball's end centre (the end patch's; 0 none or the start's)
         bool ringG = false;                         // brief_ring2 S3: kS and ct move with the end centre through ktW1, ktS1 (kSpV, ctSpV), as B-lin's
         double heldS = 0.0, heldR = 0.0;   // (VPX_PATCH_CHECK: the shear and rolling + twist springs' held energy at the step's start, as the block takes it, J)
         // the turning term's friction half (a hit with Hit::nh; papers 30, 30b): the slip rate's normal part u . n; the factor the turned stretch took after its turn (the memory
         // rule, kS > k0); rolling (roll_model 1): the turned angle's factor after its turn, the step's spring krS, the trial torque's slope krS h / 2 + cr, lim / |trial| at the
         // limit (1 sticking), at the limit or not, the torque
         double un = 0.0, xiF = 1.0, thF = 1.0, krS = 0.0, slR = 0.0, rlR = 1.0;
         bool rlLim = false;
         V3 MrV;
         // the turning term (to-do 69-71): the group's normal G.n, its slope over the unknowns (the ball's centre, then a carried surface's columns; a ball pair: ball a's
         // centre, then ball b's) at the probe it is formed from, and how far that probe moves per unit of the unknowns (0.5 the middle, 1 the end); tOn false: not formed
         double tn[3][3 + 7] = {};
         double tS = 0.5;
         bool tOn = false;
      };
      mutable std::vector<long> chkAtt;   // (VPX_PATCH_CHECK: per item, the attempt last compared held vs book)
      std::vector<FG> fgS;                                   // (Eval's scratch, capacity reused)
      std::vector<int> fgEnd;                                // each end patch's group (-1 not pressed)
      // diagnostics VPX_PATCH_TRACE=t0-t1 (engine ms, read once): inside the window, one log line per Eval of a patch_friction contact (PTEV: each friction group's start and end
      // pieces, depths, load, stick/slip, memory found, stretch); 400 lines in all. Outside: a bool test only
      static bool PatchTraceWin(const uint32_t ms)
      {
         static const double *const w = []() -> const double * {
            static double v[2];
            const char *const e = getenv("VPX_PATCH_TRACE");
            return e != nullptr && sscanf(e, "%lf-%lf", &v[0], &v[1]) == 2 ? v : nullptr;
         }();
         return w != nullptr && ms >= w[0] && ms <= w[1];
      }
      mutable int trLines = 0;               // (VPX_PATCH_TRACE lines written)
      int trRound = 0, trFd = 0;             // (VPX_PATCH_TRACE: the solve's round; 1 inside NumericJacobian)
      long trAtt = 0;                        // (VPX_PATCH_TRACE: attempts started)
      static std::string TraceIds(const Hit &hh, const HitPatch &P) { std::string s; char b[24]; for (int q = 0; q < P.pn; q++) { snprintf(b, sizeof b, "%s%d", q ? "," : "", hh.pc[P.p0 + q]); s += b; } return s; }
      // patch_friction counters (running totals logged at 1, 2, 4, ...; the bench never closes the table): Evals with 2+ groups, joins, splits, memory pieces dropped unpressed
      static void PfCount(std::atomic<long long> &n, const long long add, const char *what, const unsigned ms)
      {
         if (add <= 0)
            return;
         const long long was = n.fetch_add(add), c = was + add;
         if (was == 0 || (c ^ was) > was)   // a power of 2 crossed (the top bit moved)
            PLOGI << "patch_friction: " << c << " " << what << " (table time " << ms << " ms)";
      }
      Buf<double> x;             // the unknowns: per ball the move (3) and the spin change (3), then the parts' own
      Buf<V3> aLast, alphaLast;  // each ball's acceleration and spin's over the last step (the next step's first guess)
      // what each function of a step works in
      mutable Buf<V3> fNetS;
      Buf<V3> evF, evM, evDc, evDw, evWm, esA0, esAl0;
      // the stop search's first guess: the accelerations of this step's last solve (same start state), so a re-solve at a nearby length starts near its answer
      Buf<V3> warmA, warmAl;
      void WarmFromSolve(double)
      {
         for (int i = 0; i < nb; i++)
         {
            // the force and torque the solve used (Eval's at its move), over the mass and inertia: the mean accelerations of that move (m dv = F h at a solution),
            // bounded by the forces however short h is (from the move itself, (dc - v h) 2 / h^2 is the solve's tolerance over h^2 when h is near zero)
            warmA[i] = evF[i] * ball[i].InvM();
            warmAl[i] = evM[i] * (1.0 / ball[i].I());
         }
         warmOn = true;
      }
      Buf<Ball> evB1, evBm, esB0;
      Buf<Item> esI0;
      Buf<double> resS, stpS, xPrevS, stpPrevS, trialS, zeroS, esRes, xpS, rpS, rmS, jStore, jacAnaS, jacFdS;
      Buf<double> jacFd10S, jacFd100S;   // VPX_GROUP_JAC_FILE: the central-difference Jacobian at 10 and 100 times JacFd's step (JacFd10, JacFd100; sized with jacFdS, only with the file on)
      Buf<char> prevSlipS, prevOnS;
      Buf<int> idxS;
      int jStride = 0;
      Buf<int> partOff;
      // the parts' coordinates, one list (coordOff: each part's first): as they are this attempt, the unknown of each (-1 = none), the moves a probe is at, the balls' reaction on each and on each part in this evaluation
      Buf<int> coordOff, cUnk;
      Buf<CoordInfo> ci;
      Buf<double> qEnd, qMid, qF;
      Buf<V3> loadF;
      // with the Jacobian: loadF's slope over every unknown, per part 3 rows (x, y, z) of stride jStride: the sum of its contacts' force slopes as the touching ball's own
      // rows take them (h d(force on the part)/du, / h); loadSnap: a contact's ball rows before its terms (LoadSlope; a pivot's Coulomb limit goes with this load)
      Buf<double> loadDF, loadSnap;
      // a massless coordinate (CoordInfo invM 0 with an unknown; runs/2026-11-19-standup-p2/design.md section 3): any this attempt (CoordsNow); each one's row slope at the last
      // Eval with the Jacobian (the line search's units, CoordRes2); per part the work the contacts' step-mean reaction does on it in an Eval (the energy correction); scratch
      bool anyMassless = false;
      Buf<double> mlJii, mlWork, mlGm, mlDq, mlIm, mlOut;
      // with the Jacobian: per part the slope of mlWork over every unknown (row p, stride jStride); each massless column's row as the contact's shear and spin terms
      // left it (mlSnap, 7 per contact: a Hit's columns); the mismatch's slope (mlDmis)
      Buf<double> mlWg, mlSnap, mlDmis;
      // the first guess (MasslessGuess): each contact a massless column reaches in the step, its coordinate c, its item k, its depth at the coordinate's move 0 (a: the start
      // depth d0 plus the balls' guessed moves and every other unknown's) and its slope s along the move
      struct MlContact
      {
         int c = 0, k = 0;
         double a = 0.0, s = 0.0, d0 = 0.0;
      };
      Buf<MlContact> mlCt;
      static constexpr int kGradMax = 3 + 7;   // a discrete gradient's entries: a ball's centre and a hit's columns (two balls: 6)
      // stick_zone_trial: each contact's linear model of its trial force along a move, written by a round's Eval (with the Jacobian) at its point
      struct StickRec
      {
         bool on = false;            // the shear patch slides at this point with N > 0
         V3 a, rA, rB, nm;           // the trial force kS xi0 + C ut; the levers; the normal
         double C = 0.0, mu = 0.0, N0 = 0.0;
         int A = -1, B = -1, nq = 0, nn = 0;
         V3 cV[kGradMax];            // a carried surface's column's contact-point velocity per unit rate
         int qU[kGradMax];           // its unknown (-1: a given move)
         double nG[kGradMax];        // N's slope on the unknown nIx (dN = sum nG d[nIx])
         int nIx[kGradMax];
      };
      Buf<StickRec> szRec;
      // friction_edge (KinkDesign 4): per item and friction group (slot k * kEG + g; a group past kEG takes the Eval's own test, counted), the attempt's mode and the round's
      // linear model along a move, written by the round's Eval (with the Jacobian) at its point, both modes: the grip force a = kS xi0 + C ut, the mean slip ut, C, mu, N
      static constexpr int kEG = 8;
      struct EdgeG
      {
         long att = -1;              // the attempt the mode below is for (edgeAtt); another: not set yet in this attempt
         bool slip = false, held = false;
         int sw = 0;                 // switches used in this attempt (0 / 1)
         bool on = false;            // the linear model below is this round's
         V3 a, ut, rA, rB, nm, du;   // (du, dN: the slip's and N's change over the round's move, EdgeStops)
         double C = 0.0, mu = 0.0, N0 = 0.0, sHit = 0.0, dN = 0.0;
         int A = -1, B = -1, nq = 0, nn = 0;
         V3 cV[kGradMax];
         int qU[kGradMax];
         double nG[kGradMax];
         int nIx[kGradMax];
      };
      Buf<EdgeG> edg;
      long edgeAtt = 0;              // the attempt count (BeginAttempt)
      long edAttStops = 0, edAttG2S = 0, edAttS2G = 0, edAttHeld = 0, edAttGuess = 0;   // this attempt's edge stops, switches (edAttGuess: in round 1's Eval) and holds (Accept adds the accepted attempt's to TouchStats)
      bool guessSwitchNow = false;   // (edge_guess_switch: set around round 1's Eval call only)
      double edAttJump = 0.0;        // this attempt's largest |Ft_after - Ft_before| / mu N at a switch
      std::vector<double> szCand;
      Buf<char> farNow;          // not touching and out of reach in this attempt
      Buf<double> farGap;        // a far item's gap saved at this attempt's start (FarGap; m): the after-step check compares against it (0: a mid-step join)
      std::vector<double> farTrMain, farTrOwn;   // per ball, this attempt: the main far test's travel share (m), OwnFar's travel (m; -1 none marked): the check's travel is OwnFar's if it marked any
      std::vector<double> farOwnV0, farOwnA;     // per ball: OwnFar's v0 (m/s) and a (m/s2), for a fault's log
      double farH = 0.0;          // this attempt's step (s)
      double cycDone = 0.0;       // the time done in the cycle at this step's start (s; set by the two Step callers): the far test's t_s = cycDone + the ball's lag
      // per contact, the pieces of its surface the ball can reach in this cycle (its cycle's list, Shape::CycleNear); every probe
      // of the attempt (start, middle, end, every Newton try) takes the same list. A piece off it has depth <= 0 at every place of the step (checked after the
      // solve: NearStillNear), so the merged depth, forces and energy are those of all its pieces. Outside an attempt (the step's choice, events) a probe takes all
      std::vector<NearList> nearL;
      struct NearOff { bool &f; explicit NearOff(bool &b) : f(b) { f = false; } ~NearOff() { f = false; } };   // a step's lists end with it (Step, EnergyStep)
      static bool NearAllOn() { static const bool on = []() { const char *const e = getenv("VPX_HINGE_NEAR_ALL"); return e != nullptr && atoi(e) != 0; }(); return on; }   // diagnostics: every list = all pieces (A/B)
      // the lists of this attempt: each contact's cycle list (CycleList). The far test's second solve (farOff), an explicit move (nearAll) and the
      // diagnostic VPX_HINGE_NEAR_ALL take every piece
      void BuildNear(const double h)
      {
         nearOn = false;
         if (nearL.size() < (size_t)ni)
            nearL.resize((size_t)ni);
         const bool all = farOff || NearAllOn() || nearAll;
         // the part finder: the cycle's lists (CycleList); a step outside a cycle's StepsOver, or one that takes every piece, takes all (never the per-step lists)
         nearCyc = !all;
         for (int k = 0; k < ni; k++)
         {
            Item &it = item[k];
            it.nearK = -1;
            if (it.b >= 0 || shape[it.s]->part < 0)
               continue;
            if (nearCyc && cycOn && CycleList(k))
            {
               nearL[(size_t)k] = cycL[(size_t)k];
               it.nearK = k;
            }
         }
         nearOn = true;
      }
      // the part finder: item k's cycle list, built once per cycle (and again after its ball's re-query) from the ball's centre at the cycle's start and its reach; false = not a
      // surface of pieces
      bool CycleList(const int k)
      {
         const Item &it = item[k];
         if (cycHas.size() <= (size_t)k)
         {
            cycHas.resize((size_t)k + 1, 0);
            cycL.resize((size_t)k + 1);
            cycAS.resize((size_t)k + 1, std::make_pair(-1, -1));
         }
         if (cycHas[(size_t)k] != 0 && cycAS[(size_t)k] == std::make_pair(it.a, it.s))
            return cycHas[(size_t)k] == 1;
         if (cycC0.size() <= (size_t)it.a)   // (a ball the cycle's start did not have: its query from where it is now)
         {
            const size_t n0 = cycC0.size();
            cycC0.resize((size_t)it.a + 1);
            cycReach.resize((size_t)it.a + 1);
            for (size_t i = n0; i < cycC0.size(); i++)
            {
               cycC0[i] = ball[i].c;
               cycReach[i] = ContactReachM(ball[i].v.Length(), 0.0, cycT);
            }
         }
         const Shape *const sh = shape[it.s];
         int pieces = 0;
         const bool ok = sh->CycleNear(cycC0[(size_t)it.a], ball[it.a].R, cycReach[(size_t)it.a], cycL[(size_t)k], pieces);
         cycHas[(size_t)k] = ok ? 1 : 2;
         cycAS[(size_t)k] = std::make_pair(it.a, it.s);
         if (ok && partFinderProf)
         {
            PartFinderCount &pc = partFinderCount[typeid(*part[sh->part]).name()];
            pc.lists++;
            pc.listLen += (long long)cycL[(size_t)k].ids.size();
            pc.pieces += pieces;
         }
         return ok;
      }
      // every part item's cycle list built before the step's start reads it (SlowForces: its entries over HeldList), the same query and list
      // CycleList gives BuildNear later in the step (shape and reach only, kept for the cycle)
      void CycleListsNow()
      {
         if (!cycOn)
            return;
         for (int k = 0; k < ni; k++)
            if (item[k].b < 0 && shape[item[k].s]->part >= 0)
               CycleList(k);
      }
      // the part finder, the cycle's start (StepsOver): each part's turn over the cycle from the island's balls' kinetic energy (spin included), each ball's query volume
      // (its centre now, its reach ContactReachM from its speed now; its acceleration is not known here: 0, the inside check covers it)
      void FinderCycleStart(const double T)
      {
         cycOn = true;
         cycT = T;
         double E = 0.0;
         for (int i = 0; i < nb; i++)
            E += 0.5 * ball[i].m * ball[i].v.Dot(ball[i].v) + 0.5 * ball[i].I() * ball[i].w.Dot(ball[i].w);
         for (int i = 0; i < nb; i++)   // the island's feed energy from the grouping (its balls' kinetic and stored energy and its parts' drive work), never less than its balls' energy now
            E = std::max(E, ball[i].feedE);
         cycE = E;
         for (int p = 0; p < np; p++)
            part[p]->CycleTurn(E, T);
         cycC0.resize((size_t)nb);
         cycReach.resize((size_t)nb);
         for (int i = 0; i < nb; i++)
         {
            cycC0[(size_t)i] = ball[i].c;
            cycReach[(size_t)i] = ContactReachM(ball[i].v.Length(), 0.0, T);
            cycReach[(size_t)i] = std::max(cycReach[(size_t)i], ball[i].reachS);   // (the grouping's travel: the feed energy given all to this ball, its forces as the drive)
         }
         std::fill(cycHas.begin(), cycHas.end(), (char)0);
         nearVer++;   // (reads piece 1: a listed start read is read again)
      }
      // the part finder, after the solve: the inside check of every ball with a listed contact at the move's middle and end (its centre within its reach of where the cycle's
      // query was made). Outside: the query again from the ball's solved place, its reach ContactReachM over the cycle's length T (at least the time left from this step's start, this
      // step included, so its own middle is inside; the group does not keep the time done) from its solved speed and the acceleration over the step just solved (the end rate 2 dc / h - v); its lists rebuilt, the attempt again.
      // Then the parts' range check (group A): a part whose solved move left the range its lists were sized for takes a new range, every list on it rebuilt, the attempt again
      // one set per item per cycle (StepListDesign 9d): a list remade inside a cycle is a fault of the reach bound (the safety net after a solved step beyond it), counted
      // always by cause (PieceStats::setRemade) and told once per cause per table start (one WARN and one on-screen notice, DevelopmentRules 8)
      static void SetRemade(const int cause, const char *const what)
      {
         pieceStats.setRemade[cause]++;
         ContactSystem::NoticeRetired(std::string("reach bound fault: ") + what + ": its lists remade inside the cycle (counted: the group stats' item_sets remade)");
      }
      // item k's set emptied with its list (its roles built again from the new list the next time it presses, CompactBegin); its pressed state ends with it
      void RemakeSet(const int k)
      {
         CompactRec &r = Rec(k);
         r.held.clear();
         r.links.clear();
         if (!r.open)
            r.on = false;
      }
      bool CycleStillInside(const double *xv, const double h)
      {
         bool inside = true;
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            if (it.nearK < 0)
               continue;
            const Ball &A = ball[it.a];
            const V3 dc(xv[6 * it.a], xv[6 * it.a + 1], xv[6 * it.a + 2]);
            const V3 &c0 = cycC0[(size_t)it.a];
            const double d = std::max((A.c + dc * 0.5 - c0).Length(), (A.c + dc - c0).Length());
            if (d <= cycReach[(size_t)it.a])
               continue;
            inside = false;
            const V3 v1 = EndRate(dc, A.v, h);
            cycC0[(size_t)it.a] = A.c + dc;
            cycReach[(size_t)it.a] = ContactReachM(v1.Length(), (v1 - A.v).Length() / h, cycT);
            SetRemade(0, "a solved step ended with a ball beyond its cycle reach");
            for (int j = 0; j < ni; j++)
               if (item[j].a == it.a && (size_t)j < cycHas.size())
               {
                  cycHas[(size_t)j] = 0;
                  if (item[j].b < 0 && shape[item[j].s]->part >= 0)   // (a part's cycle list is remade; a fixed surface's finder list is not)
                     RemakeSet(j);
               }
            nearVer++;   // (reads piece 1: a listed start read is read again)
            if (partFinderProf)
               partFinderCount[typeid(*part[shape[it.s]->part]).name()].requeries++;
         }
         double E = -1.0;
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            if (it.nearK < 0)
               continue;
            const int p = shape[it.s]->part;
            const double *const qe = (const double *)qEnd + coordOff[p];
            if (part[p]->CycleRangeHolds(qe))
               continue;
            inside = false;
            if (E < 0.0)   // the island's balls' kinetic energy now (spin included), as at the cycle's start
            {
               E = 0.0;
               for (int i = 0; i < nb; i++)
                  E += 0.5 * ball[i].m * ball[i].v.Dot(ball[i].v) + 0.5 * ball[i].I() * ball[i].w.Dot(ball[i].w);
               E = std::max(E, cycE);   // (and never less than the cycle's feed energy)
            }
            part[p]->CycleRegrow(qe, E, cycT);
            SetRemade(1, "a solved step ended with a part beyond its cycle range");
            for (int j = 0; j < ni; j++)
               if (item[j].b < 0 && shape[item[j].s]->part == p && (size_t)j < cycHas.size())
               {
                  cycHas[(size_t)j] = 0;
                  RemakeSet(j);
               }
            nearVer++;   // (reads piece 1: a listed start read is read again)
            if (partFinderProf)
               partFinderCount[typeid(*part[p]).name()].rangeRuns++;
         }
         if (!inside || !FinderCheckEnv())
            return inside;
         // check mode: every piece within R of its ball at the move's start, middle and end (the rigid piece at the trial angle) is on the list
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            if (it.nearK < 0)
               continue;
            const Shape *const sh = shape[it.s];
            const Ball &A = ball[it.a];
            const V3 dc(xv[6 * it.a], xv[6 * it.a + 1], xv[6 * it.a + 2]);
            const double *const qe = (const double *)qEnd + coordOff[sh->part], *const qm = (const double *)qMid + coordOff[sh->part];
            const std::vector<int> &l = cycL[(size_t)k].ids;
            const int m = sh->CycleMisses(A.c, A.R, 0.0, l) + sh->CycleMisses(A.c + dc * 0.5, A.R, qm[0], l) + sh->CycleMisses(A.c + dc, A.R, qe[0], l);
            PartFinderCount &pc = partFinderCount[typeid(*part[sh->part]).name()];
            pc.checks += 3;
            pc.misses += m;
            if (m > 0 && partFinderFirstMiss.empty())
            {
               char b[300];
               snprintf(b, sizeof b, "%s %s: %d piece(s) within R off the cycle list, ball at (%.5f %.5f %.5f) m, move (%.3g %.3g %.3g) m, cycle start (%.5f %.5f %.5f) reach %.4g m", typeid(*part[sh->part]).name(),
                        sh->Name().c_str(), m, A.c.x, A.c.y, A.c.z, dc.x, dc.y, dc.z, cycC0[(size_t)it.a].x, cycC0[(size_t)it.a].y, cycC0[(size_t)it.a].z, cycReach[(size_t)it.a]);
               partFinderFirstMiss = b;
            }
         }
         return inside;
      }
      // after the solve: every piece off a list is off its ball at the move's middle and end (the start: by its building). A solved move that carries a part past one of
      // its stops is never kept: Step cuts it back to the stop and solves again there, and that solve is checked (StepListDesign 9d: only a kept end is judged against the
      // reach; to-do 93: gates and a wire switch swung freely through their stop in the solve and read as beyond their cycle range)
      bool NearStillNear(const double *xv, const double h)
      {
         if (carried)
            SetTrials(xv);
         return !nearCyc || StopExcess(xv) > 0.0 || CycleStillInside(xv, h);
      }
      Buf<double> fieldE0;       // what each ball's place stores at the start of the attempt
      // out of reach: the gap is more than both bodies' speeds can close in twice the step. A body that picks up speed inside the step is what the check after the solve is for
      // energy skip test (runs/2026-11-15-finder-P6b2/paper.md candidate c), at the cycle's start from the grouping's feed: each part's top point speed (m/s) over the cycle,
      // sum over its coordinates of reach x sqrt(2 E invM) (1/2 I w^2 <= E), with E its own (what it holds before a ball touches it: one ball in the group, the item's own) or the most any
      // ball's group can hold (more balls; any held ball: a given motion, no energy bound). A coordinate with no mass (no unknown and none free) or no energy given: no bound
      std::vector<double> skPOwn, skPAll;
      // per part: a ball touched it (an item of the part pressed, depth > 0, at an accepted step's end) since the cycle's start; its own energy no longer bounds it, the group's does
      // (brief_touchedpart, to-do 76: a ball that spun a resting part and left within the cycle). Cleared at the cycle's start, set in Accept
      std::vector<char> skTouched;
      int skNb = -1;
      void SkipCycleStart()
      {
         skNb = nb;
         double E = 0.0;
         bool held = false, given = true;
         for (int i = 0; i < nb; i++)
         {
            E = std::max(E, ball[i].eTop);
            held = held || ball[i].held;
            given = given && ball[i].vTop >= 0.0;
         }
         if (!given)
            skNb = -1;   // (a ball with no feed: skip nothing this cycle)
         skPOwn.assign((size_t)np, INFINITY);
         skPAll.assign((size_t)np, INFINITY);
         skTouched.assign((size_t)np, 0);
         for (int k = 0; k < ni; k++)   // (a part an item touches at the cycle's start, pressed at the last accepted step's end: touched from the start)
         {
            const Item &it = item[k];
            if (it.touching && it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && shape[it.s]->part >= 0 && (size_t)shape[it.s]->part < skTouched.size())
               skTouched[(size_t)shape[it.s]->part] = 1;
         }
         for (int p = 0; p < np; p++)
         {
            double so = 0.0, sa = 0.0;
            for (int c = 0; c < part[p]->NumCoords(); c++)
            {
               const CoordInfo q = part[p]->Coord(c);
               const double im = q.invM > 0.0 ? q.invM : q.invMFree;
               if (im <= 0.0 || q.given != 0.0)
               {
                  so = sa = INFINITY;
                  break;
               }
               so += q.reach * std::sqrt(2.0 * std::max(part[p]->eOwnJ, 0.0) * im);
               sa += q.reach * std::sqrt(2.0 * E * im);
            }
            if (part[p]->eOwnJ >= 0.0)
               skPOwn[(size_t)p] = so;
            if (!held)
               skPAll[(size_t)p] = sa;
         }
      }
      // energy skip test: ball A's own bound on its speed over the step when all its ball-pair and moving-part items are skipped (paper_stage3.md section 1: before any of them
      // touches, only its static contacts, gravity, the nudge and magnets act on it, so 1/2 m v^2 <= its kinetic energy with spin + what its static contacts hold + the forces' work):
      // sqrt(v^2 + I w^2 / m + 2 E_static / m) + a h, a = aOwn + |fExt| / m; a held ball: its given speed |v| + |heldA| h. Taken only past the cycle's speed (both are bounds: the least holds)
      std::vector<char> skOwn;     // per ball: own in this attempt (set in the trip through the items)
      std::vector<int> skDef;      // the attempt's deferred items: static, not touching, not skipped by the cycle's speed (index only; own test and law after the trip)
      std::vector<Hit> skDefH;     // their start probes, for the law (as the trip took them)
      std::vector<double> skEs;    // per ball: what its touching static items hold at the attempt's start, J (-1: not summed yet; summed on the first own test that needs it)
      // the gap a far test takes from a start read of depth d0 (brief_aftercheck rule 7): never larger than the true gap. A switched-off surface: no gap to close (infinite); a read whose list
      // knows a floor (Hit::gapFloor: Room(c) - R, ListReach): min(-d0, floor), a 'not there' read (d0 <= -1) the floor alone (the -1 stand-in is never a gap); a 'not there' read with neither:
      // a fault, gap 0 (never far)
      double FarGap(const int k, const double d0, const Hit &h0) const
      {
         if (h0.off)
            return INFINITY;
         if (d0 <= -1.0)
         {
            if (h0.gapFloor >= 0.0)
               return h0.gapFloor;
            farFaultNoFloor++;
            if (farFaultNoFloor <= 3)
               PLOGW << std::setprecision(17) << "after-step check FAULT (no-floor read): ball " << item[k].a << ", item " << k << " shape " << (item[k].s >= 0 && shape[item[k].s] != nullptr ? shape[item[k].s]->Name() : std::string("?"))
                     << ", depth " << d0 << " m with no floor and not off: gap 0";
            return 0.0;
         }
         return h0.gapFloor >= 0.0 ? std::min(-d0, h0.gapFloor) : -d0;
      }
      // the far test's travel share of ball i over a step of h (rule 8): the speed bound at the step's end times h, TravelSpeed(.., t_s + h) h, t_s = time done in the cycle + its lag,
      // the same inputs as the cycle's list margin (ContactSystem ReachEnergy): each share's speed is at most the cycle end's, so the steps' shares sum to at most the margin TravelBound(T')
      double TravShare(const int i, const double h) const
      {
         const Ball &A = ball[i];
         const double ts = cycDone + A.tbLag;
         return TravelSpeed(A.tbE, A.m, A.tbA, A.tbHv, ts + h) * h * (1.0 + 5.0 * DBL_EPSILON);   // (TravelBound's (1 + 5 eps) margin: rule 2, brief_aftercheck2)
      }
      bool OwnFar(const int k, const Item &it, const double d0, const Hit &h0, const double h)
      {
         const Ball &A = ball[it.a];
         const double g = FarGap(k, d0, h0);
         if (g <= 0.0 || A.aOwn < 0.0)
            return false;
         skipOwnTested++;
         if (!A.held && skEs[(size_t)it.a] < 0.0)   // (a touching static item: what it holds now, as ItemHeldJ from this start's depth d0s; the trip probed them all)
         {
            skipEsComputed++;
            double es = 0.0;
            for (int q2 = 0; q2 < ni; q2++)
            {
               const Item &q = item[q2];
               if (q.a != it.a || q.b >= 0 || q.s < 0 || shape[q.s] == nullptr || shape[q.s]->part >= 0 || !q.touching)
                  continue;
               es += ItemHeldJ(q2);   // (the energy book's per-item energy: rule 4, brief_aftercheck2)
            }
            skEs[(size_t)it.a] = es;
         }
         // the distance at most the end speed times h, (v0 + a h) h (rule 8; paper_stage3: state at the step's start; the end speed as TravelSpeed says why), a held ball its given (|v| + |heldA| h) h
         const double v0 = A.held ? A.v.Length() : std::sqrt(A.v.Dot(A.v) + A.I() / A.m * A.w.Dot(A.w) + 2.0 * skEs[(size_t)it.a] / A.m);
         const double a = A.held ? A.heldA.Length() : A.aOwn + A.fExt.Length() / A.m;
         const double tr = (v0 + a * h) * h * (1.0 + 5.0 * DBL_EPSILON);   // (TravelBound's margin: rule 2, brief_aftercheck2)
         const bool beyond = g > tr;
         if (beyond)
         {
            skipOwnSkipped++;
            farTrOwn[(size_t)it.a] = tr;   // (per ball: the same travel for each of its items)
            farOwnV0[(size_t)it.a] = v0;
            farOwnA[(size_t)it.a] = a;
            farGap[k] = g;
         }
         return beyond;
      }
      // StepListDesign 8 (s8b), test (b): item k, untouched by its kept bound g at its step's start (SlowForces' test (a)): the solver's far test on the bound (OutOfReach's
      // form: g > the ball's travel share TravShare(a, h) + the part's speed bound sp h), made once per step at its first attempt's h. TravShare(a, h) h rises with h (the speed
      // bound TravelSpeed rises with t) and every later attempt of the step is shorter, so it holds for each of them. Its preconditions as OutOfReach's
      bool KeptFarAt(const int k, const double h) const
      {
         const Item &it = item[k];
         const double g = it.gapB;
         if (it.touching || skNb != nb || it.a >= skNb || !(g > 0.0))
            return false;
         const int p = shape[it.s]->part;
         const double sp = p < 0 ? 0.0 : PartSp(p);
         return sp < INFINITY && g > TravShare(it.a, h) + sp * h;
      }
      // item k found far by test (b), at an attempt's start: what a far item's start sets, with no read (farHb: depth -g, floor g, no part column, on; its record by
      // CompactBegin with no read: off; d0s -g, h0s farHb: read only by the trace print, Eval's far branch e.d0; farGap g, checked after the solve by FarStillFarRun as any
      // far item's)
      Hit farHb;
      void KeptFar(const int k)
      {
         const double g = item[k].gapB;
         farHb.off = false;
         farHb.delta = -g;
         farHb.gapFloor = g;
         farHb.nc = 0;
         farHb.ne = 0;
         if (set.compactContact)
            CompactBegin(k, farHb, false);
         d0s[k] = -g;
         h0s[k] = farHb;
         farGap[k] = g;
         farNow[k] = 1;
      }
      // the speed bound of part p's points the far test takes (OutOfReach): its own energy's while one ball and the part untouched this cycle, else the group's (INFINITY: none)
      double PartSp(const int p) const
      {
         if ((size_t)p >= skPAll.size())
            return INFINITY;
         return nb == 1 && (size_t)p < skTouched.size() && !skTouched[(size_t)p] ? skPOwn[(size_t)p] : skPAll[(size_t)p];
      }
      bool OutOfReach(const int k, const Item &it, const double d0, const double h, const Hit &h0)
      {
         if (it.touching || d0 > 0.0)
            return false;
         // gap > what both sides can close in h by the energy law (a gap equal to it is in reach)
         if (skNb != nb || it.a >= skNb || (it.b >= skNb))
            return false;
         const Ball &A = ball[it.a];
         const double g = FarGap(k, d0, h0);
         if (g <= 0.0)
            return false;
         farGap[k] = g;
         if (it.b >= 0)
         {
            const Ball &B = ball[it.b];
            if (!A.held && !B.held && A.eGroup == B.eGroup)   // (Cauchy-Schwarz: (|va| + |vb|)^2 <= 2 Etot (1/ma + 1/mb), squared: no sqrt)
               return g * g > 2.0 * std::max(A.eTop, B.eTop) * (1.0 / A.m + 1.0 / B.m) * h * h;
            return g > (A.vTop + B.vTop) * h;
         }
         double sp = 0.0;
         if (h0.nc > 0)
         {
            const int p = shape[it.s]->part;
            sp += nb == 1 && (size_t)p < skTouched.size() && !skTouched[(size_t)p] ? skPOwn[(size_t)p] : skPAll[(size_t)p];   // (a part touched this cycle: the group's bound)
         }
         return g > farTrMain[(size_t)it.a] + sp * h;   // (rule 8: the ball's travel share, the part's speed term as before)
      }
      // where the coordinates are at the end and the middle of the move xv, for the probes of a carried surface
      void SetTrials(const double *xv)
      {
         for (int c = 0; c < nCoord; c++)
         {
            const double q = cUnk[c] >= 0 ? xv[cUnk[c]] : ci[c].given;
            qEnd[c] = q;
            qMid[c] = 0.5 * q;
         }
      }
      // the probes of a move: at its end and its middle (a carried surface moves with its part's coordinates)
      void ProbeMove(const Item &it, const Ball *b1, const Ball *bm, Hit &h1, Hit &hm) const
      {
         const int kRd = (int)(&it - &item[0]);   // (reads piece 1: the kind of this read, for the written result)
         char *const rdK = kRd >= 0 && kRd < ni ? &rdKind[kRd] : nullptr;
         if (rdK != nullptr)
            *rdK = ReadStats::kOk;
         if (eventMode)   // hit_event F2: an event member pressed at its freeze: its frame frozen there, shifted to the trial (FrozenShift), no probe
         {
            const int k = (int)(&it - &item[0]);
            if (k >= 0 && k < ni && k < (int)evFz.size() && evFz[(size_t)k].on)
            {
               FrozenShift(k, b1, (const double *)qEnd, h1);
               FrozenShift(k, bm, (const double *)qMid, hm);
               if (rdK != nullptr)
                  *rdK = ReadStats::kEvent;
               if (FrozenCheckOn())   // (diagnostic: the live probe beside it; its worst depth difference over the event)
               {
                  const Shape *const sh = it.b < 0 ? (const Shape *)shape[it.s] : nullptr;
                  Hit l1;
                  if (sh != nullptr && sh->part >= 0)
                     sh->trial = (const double *)qEnd + coordOff[sh->part];
                  Probe(it, b1, l1, false);
                  if (sh != nullptr)
                     sh->trial = nullptr;
                  if (std::max(l1.delta, h1.delta) > 0.0 && std::fabs(l1.delta - h1.delta) > evWorstLive)
                  {
                     evWorstLive = std::fabs(l1.delta - h1.delta);
                     evWorstK = k;
                     evWorstMove = b1[it.a].c - evFz[(size_t)k].cA;
                  }
               }
               return;
            }
         }
         if (set.compactContact)   // compact_contact: a held record's read (open, region, edge, corner: CompactBegin); else, or once outside its radius, today's read
         {
            const int k = (int)(&it - &item[0]);
            CompactRec *const rp = k >= 0 && k < ni ? &Rec(k) : nullptr;
            if (rp != nullptr && rp->on)   // (step 3a piece 3: a held record stands across steps)
            {
               static std::atomic<long long> nOff { 0 };
               const CompactRec &r = *rp;
               const double *const qE = (const double *)qEnd, *const qM = (const double *)qMid;   // (brief_heldC: a slide mesh's trial coordinates; its reads in its rest frame there)
               const auto full = [&](const Ball *bs, Hit &h, const double *const q, const bool sp) {   // (today's read at the trial, a slide mesh's at its coordinates q)
                  shape[it.s]->trial = HeldMove(it, q);
                  Probe(it, bs, h, sp);
                  shape[it.s]->trial = nullptr;
               };
               const V3 a1 = HeldC(it, b1[it.a].c, HeldMove(it, qE)) - r.c0, am = HeldC(it, bm[it.a].c, HeldMove(it, qM)) - r.c0;
               // step 3a piece 2, open: the trial's end and middle inside gap0 (piece 3: the record held across steps, c0 not the step's start, so the middle is tested too); no
               // read, or the end's alone
               if (r.open && a1.Dot(a1) < r.gap2 && am.Dot(am) < r.gap2)
               {
                  hm = r.H;
                  if (r.openEnd)
                  {
                     h1 = r.H;
                     if (rdK != nullptr)
                        *rdK = ReadStats::kCompact;   // (not a written result: the next step's start reads anew)
                  }
                  else
                  {
                     const EpRead epr(false, 1);   // (VPX_EVAL_PROF: the end read)
                     full(b1, h1, qE, d0s[k] > 0.0);   // (room2: pressing at the step's start, StaticSurfaceDesign 11.3 rule c; touch prediction reads this end gap's value: a real read, pressing nothing here)
                  }
                  if (CompactCheckOn())
                  {
                     CpTally(3, pfMs);
                     if (r.openEnd)
                        CompactCheck(it, b1, h1, "end", 1, false, qE);
                     CompactCheck(it, bm, hm, "mid", 1, false, qM);
                  }
                  return;
               }
               // a held record: the end and mid reads over its held set while the trial stays within its radius; a read where no held feature presses is today's (counted,
               // the record kept); a trial outside the radius ends the record (today's reads for the rest of the attempt)
               const int e1 = r.open ? 0 : CompactRead(k, b1, h1, qE, a1.Dot(a1) < r.gap2), em = e1 != 0 ? CompactRead(k, bm, hm, qM, am.Dot(am) < r.gap2) : 0;
               if (e1 != 0 && em != 0)
               {
                  if (e1 == 2)
                  {
                     const EpRead epr(false, 1);   // (VPX_EVAL_PROF: the end read)
                     full(b1, h1, qE, d0s[k] > 0.0);   // (room2: pressing at the step's start, StaticSurfaceDesign 11.3 rule c)
                  }
                  // (a held end read is the full read's own answer: a written result as the full read's, so the next step's start is today's: its entries from it)
                  if (em == 2)
                  {
                     const EpRead epr(true, 1);   // (VPX_EVAL_PROF: the mid read)
                     full(bm, hm, qM, false);
                  }
                  rp->heldNow = e1 == 1 && em == 1;
                  if (CompactCheckOn())
                  {
                     CpTally(rp->heldNow ? 0 : 1, pfMs);
                     if (e1 == 1)
                        CompactCheck(it, b1, h1, "end", HeldClass(h1), false, qE);
                     if (em == 1)
                        CompactCheck(it, bm, hm, "mid", HeldClass(hm), false, qM);
                  }
                  return;
               }
               rp->on = false;
               rp->heldNow = false;
               if (!r.open)   // (a fault only: an open record leaving its start gap is the rule's own end)
                  CpCount(nOff, 1, "held records ended by a trial outside the cycle's reach (a fault of the reach bound, target 0; today's read for the rest of the attempt)", pfMs);
               if (CompactCheckOn())
                  CpTally(2, pfMs);
            }
            if (CompactCheckOn() && it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && (shape[it.s]->part < 0 || shape[it.s]->HeldSlide()))
               CpTally(1, pfMs);   // (a fixed surface's or a slide mesh's full read pair, below)
         }
         PhaseScope ps(Clock().cur == phEvalRest ? phProbeEval : phProbeOther);
         const Shape *const sh = it.b < 0 ? (const Shape *)shape[it.s] : nullptr;
         if (sh != nullptr && sh->part >= 0)
         {
            sh->trial = (const double *)qEnd + coordOff[sh->part];
            {
               const EpRead epr(false, 2);   // (VPX_EVAL_PROF: the end read)
               Probe(it, b1, h1, kRd >= 0 && kRd < ni && d0s[kRd] > 0.0);   // (room2: pressing at the step's start, StaticSurfaceDesign 11.3 rule c)
            }
            if (RoundTraceOn())   // diagnostics: each probe's pieces, for the round trace (Eval clears it)
               probeTrace += "    probe p" + std::to_string(sh->part) + " ball " + std::to_string(it.a) + " s" + std::to_string(it.s) + " end: " + part[sh->part]->LastProbeNote() + "\n";
            sh->trial = (const double *)qMid + coordOff[sh->part];
            {
               const EpRead epr(true, 2);   // (VPX_EVAL_PROF: the mid read)
               Probe(it, bm, hm, false);
            }
            if (RoundTraceOn())
               probeTrace += "    probe p" + std::to_string(sh->part) + " ball " + std::to_string(it.a) + " s" + std::to_string(it.s) + " mid: " + part[sh->part]->LastProbeNote() + "\n";
            sh->trial = nullptr;
            return;
         }
         const int epK = it.b >= 0 ? 3 : 1;
         {
            const EpRead epr(false, epK);   // (VPX_EVAL_PROF: the end read)
            Probe(it, b1, h1, kRd >= 0 && kRd < ni && d0s[kRd] > 0.0);   // (room2: pressing at the step's start, StaticSurfaceDesign 11.3 rule c; d0s set at the attempt's start)
            if (epr.on && epK == 1)
               RubberContact::EpHook().patches += h1.npat;
         }
         {
            const EpRead epr(true, epK);   // (VPX_EVAL_PROF: the mid read)
            Probe(it, bm, hm, false);
            if (epr.on && epK == 1)
               RubberContact::EpHook().patches += hm.npat;
         }
      }
      // VPX_EVAL_PROF (brief2): one probe read's scope: its sections (epPr*) in the item's kind, + 4 for the mid read; opens the probe's laps (EpHook().in) and counts the read
      struct EpRead
      {
         const bool on;
         EpScope sc;
         bool inSaved = false;
         EpRead(const bool mid, const int kind) : on(EvProfOn()), sc(epPrRead, on ? kind + (mid ? 4 : 0) : -1)
         {
            if (!on)
               return;
            RubberContact::EvalProfHook &hk = RubberContact::EpHook();
            inSaved = hk.in;
            hk.in = true;
            hk.reads[(kind == 1 ? 0 : 2) + (mid ? 1 : 0)]++;
         }
         ~EpRead()
         {
            if (on)
               RubberContact::EpHook().in = inSaved;
         }
      };
      // the coordinates as this attempt has them (after the parts' BeginStep)
      void CoordsNow()
      {
         anyMassless = false;
         for (int p = 0; p < np; p++)
         {
            const int n = part[p]->NumCoords();
            for (int c = 0; c < n; c++)
            {
               const int i = coordOff[p] + c, d = part[p]->DofOf(c);
               ci[i] = part[p]->Coord(c);
               cUnk[i] = d >= 0 ? partOff[p] + d : -1;
               anyMassless = anyMassless || (cUnk[i] >= 0 && ci[i].invM == 0.0);
            }
         }
      }
      bool Massless(const int c) const { return anyMassless && cUnk[c] >= 0 && ci[c].invM == 0.0; }   // a massless coordinate with an unknown (design section 3)
      // the parts' rows in the line search's speed units: over the mass, times the reach. A massless row (design section 3 c): its residual turned into a move by its own slope
      // (the last Jacobian's diagonal, mlJii), then into a speed (2 / h)
      double CoordRes2(const double *Res, const double h) const
      {
         double r = 0.0;
         for (int c = 0; c < nCoord; c++)
            if (cUnk[c] >= 0)
            {
               const double s = Massless(c) ? (mlJii[c] != 0.0 ? Res[cUnk[c]] / mlJii[c] * (2.0 / h) : 0.0) : Res[cUnk[c]] * ci[c].invM * ci[c].reach;
               r += s * s;
            }
         return r;
      }
      // After the solve: did a skipped contact get reached after all? Then the attempt runs again with none skipped.
      // the after-step check (FarStillFarRun below)
      bool FarStillFar(const double *xv)
      {
         if (!ContactProf::CheckOn())
            return FarStillFarRun(xv);
         const auto t0 = std::chrono::steady_clock::now();   // (VPX_CHECK_PROFILE: the call's time, diagnostics only)
         const bool r = FarStillFarRun(xv);
         bool any = false;
         for (int k = 0; k < ni && !any; k++)
            any = farNow[k] != 0;
         if (any)
         {
            const uint64_t ns = (uint64_t)std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
            RubberContact::PathStats &ps = RubberContact::pathStats;
            ps.calls++;
            ps.ns += ns;
            ps.nsWorst = std::max(ps.nsWorst, ns);
         }
         return r;
      }
      // the after-step check (brief_aftercheck, brief_aftercheck2): every far item against the gap saved at the attempt's start (farGap). A fixed surface (static, or a part's that never
      // moves): clear if the ball moved |dA| below its gap (a distance to a fixed surface shrinks no faster than the ball moves); a ball pair: closing = -(dA - dB) . u0, u0 the unit vector
      // from B's centre to A's at the start, below the pair's gap (on a straight relative path |r(t)| >= r(t) . u0 = |r0| - closing t); a surface its part carries: |dA| + m below its gap
      // (m its PathMotion). A gap reached or a mid-step join (gap 0): a fault, the attempt again all-in (false), logged
      void FarFaultLog(const char *const what, const int k, const double dLen, const double tr, const double extra) const
      {
         const Item &it = item[k];
         const Ball &A = ball[it.a];
         PLOGW << std::setprecision(17)   // (every term to 17 digits: a bound met to rounding shows as such)
                << "after-step check FAULT (" << what << "): ball " << it.a << ", item " << k << (it.b >= 0 ? " (pair with ball " + std::to_string(it.b) + ")" : std::string(" shape ") + (shape[it.s] != nullptr ? shape[it.s]->Name() : std::string("?")))
               << ", saved gap " << farGap[k] << " m, |dA| " << dLen << " m, travel " << tr << " m (" << (farTrOwn[(size_t)it.a] >= 0.0 ? "OwnFar" : "main") << "), closing/extra " << extra
               << " m; ef " << A.tbE << " J, m " << A.m << " kg, af " << A.tbA << " m/s2, hv " << A.tbHv << " m/s, t_s " << cycDone + A.tbLag << " s, h " << farH << " s; OwnFar v0 "
               << farOwnV0[(size_t)it.a] << " m/s, a " << farOwnA[(size_t)it.a] << " m/s2, Es " << (it.a < (int)skEs.size() ? skEs[(size_t)it.a] : -1.0) << " J";
      }
      bool FarStillFarRun(const double *xv)
      {
         if (carried)
            SetTrials(xv);   // (the solved trial: a carried surface's motion term, rule 6 brief_aftercheck2)
         for (int k = 0; k < ni; k++)
            if (farNow[k])
            {
               const Item &it = item[k];
               const Ball &A = ball[it.a];
               const V3 dA(xv[6 * it.a], xv[6 * it.a + 1], xv[6 * it.a + 2]);
               if (!(farGap[k] > 0.0))   // a mid-step join: no start read (rule 6)
               {
                  if (++farFaultJoin <= 3)
                     FarFaultLog("mid-step join", k, dA.Length(), -1.0, 0.0);
                  return false;
               }
               if (it.b >= 0)   // rule 4
               {
                  const Ball &B = ball[it.b];
                  const V3 dB(xv[6 * it.b], xv[6 * it.b + 1], xv[6 * it.b + 2]);
                  const V3 r0 = A.c - B.c;
                  const double D = r0.Length();
                  const double closing = -(dA - dB).Dot(r0) / D;   // (D > RA + RB: the pair's gap > 0)
                  if (closing < farGap[k])
                     continue;
                  if (++farFaultBound <= 3)
                     FarFaultLog("pair closed its gap", k, dA.Length(), -1.0, closing);
                  return false;
               }
               const Shape &sh = *shape[it.s];
               if (sh.part < 0 || sh.FixedSurface())   // rules 2-3
               {
                  const double tr = farTrOwn[(size_t)it.a] >= 0.0 ? farTrOwn[(size_t)it.a] : farTrMain[(size_t)it.a];   // (logged only)
                  const double dLen = dA.Length();
                  if (dLen < farGap[k])   // (rule 1, brief_aftercheck2: |dA| below every saved gap of the ball's far fixed items = below the smallest)
                     continue;
                  if (++farFaultBound <= 3)
                     FarFaultLog("gap reached", k, dLen, tr, 0.0);
                  return false;
               }
               // a surface its part carries (rule 6, brief_aftercheck2; rule 5, brief_aftercheck): every point of it that can touch the ball moves at most m over the step (PathMotion
               // from the solved trial, the ball's centre moving |dA|, P its middle), the ball's centre at most |dA|: the gap closes by at most |dA| + m. -1 (no motion term): a fault
               sh.trial = (const double *)qEnd + coordOff[sh.part];
               const double dLen = dA.Length(), m = sh.PathMotion(A.c + dA * 0.5, dLen, A.R);
               sh.trial = nullptr;
               if (m >= 0.0 && dLen + m < farGap[k])
                  continue;
               if (++farFaultBound <= 3)
                  FarFaultLog(m >= 0.0 ? "carried gap reached" : "carried, no motion term", k, dLen, -1.0, m);
               return false;
            }
         return true;
      }

      // the number of unknowns (the parts' own placed after the balls')
      int NumUnk()
      {
         int n = 6 * nb;
         for (int p = 0; p < np; p++)
         {
            partOff[p] = n;
            n += part[p]->NumDof();
         }
         return n;
      }
      std::vector<unsigned> crossS;   // per part, the stops the step's move carries it past (the stop search follows these only)
      double StopExcessOf(const double *xv) const
      {
         double e = -INFINITY;
         for (int p = 0; p < np; p++)
            if (crossS[p] != 0u)
               e = std::max(e, part[p]->StopExcess(xv, partOff[p], crossS[p]));
         return e;
      }
      double StopExcess(const double *xv = nullptr) const
      {
         double e = -INFINITY;
         for (int p = 0; p < np; p++)
            e = std::max(e, part[p]->StopExcess(xv ? xv : x, partOff[p]));
         return e;
      }

      // start: the step-start probe (ChooseStep): a shape's ProbeStart, which may write entries; every other probe writes none
      void Probe(const Item &it, const Ball *bs, Hit &hp, const bool startPressed, const bool start = false) const   // startPressed: the end read of a contact pressing at its step's start (d0 > 0; StaticSurfaceDesign 11.3 rule c); every other read false
      {
         if (EvalCostOn())   // (VPX_EVAL_COST: the row's geometry reads)
            ECost().probes++;
         const Ball &A = bs[it.a];
         ProbeClear(hp);
         if (it.b < 0)
         {
            const Shape *const sh = shape[it.s];
            // (s8c: a step-start read, startRd, takes the item's cycle list startNear: the list the attempts take, one read per step)
            const NearList *const nl = startRd ? (sh->part >= 0 ? startNear : nullptr) : nearOn && it.nearK >= 0 && sh->part >= 0 ? &nearL[(size_t)it.nearK] : nullptr;
            const bool listed = nl != nullptr;
            if (listed)
               part[sh->part]->nearNow = nl;
            // StepListDesign 8 (s8b): the item's kept pieces for its feature read: renewed by the step start's own read (StartReadKept sets renew), read-only by every other
            // (reach 0: only the nearest and whether a piece could press are needed there)
            RubberContact::PieceKeep *const pk = PK(it);
            RubberContact::PieceKeep *const pkWas = RubberContact::g_pieceKeep;
            if (pk != nullptr)
            {
               pk->lean = false;
               if (!pk->renew)
               {
                  pk->reach = 0.0;
                  pk->caller = start ? 1 : 2;
                  pk->check = CarryCheckOn();
               }
            }
            RubberContact::g_pieceKeep = pk;
            if (start)
               sh->ProbeStart(A.c, A.R, hp);
            else
               sh->Probe(A.c, A.R, hp, startPressed);
            RubberContact::g_pieceKeep = pkWas;
            if (listed)
               part[sh->part]->nearNow = nullptr;
            return;
         }
         const Ball &B = bs[it.b];
         double D;
         if (!RubberContact::SphereGap(A.c, B.c, A.R + B.R, hp.delta, hp.n, D))
            hp.n = V3(0.0, 0.0, 1.0);   // (the centres within 1e-12 m: no direction, the vertical)
         hp.grad = 1.0;
         hp.reff = A.R * B.R / (A.R + B.R);
         hp.curvDist = D;
      }
      // the law of a touch that starts: material, effective radius and layer from the surface (ball pairs: the pair's material, two equal bodies)
      void TakeLaw(Item &it, const Hit &hp) const
      {
         const Ball &A = ball[it.a];
         const RubberParams &rp = it.b >= 0 ? set.pair : shape[it.s]->rp;
         double E = rp.eMpa * 1e6;
         double Estar = E / (1.0 - rp.nu * rp.nu);
         const double G = E / (2.0 * (1.0 + rp.nu)), Gstar = G / (2.0 - rp.nu);
         double Gs = Gstar;
         if (it.b >= 0)   // two bodies of the same material: the compliances add
         {
            Estar *= 0.5;
            Gs *= 0.5;
         }
         it.reff = hp.reff;
         it.kb = it.b >= 0 ? 0.0 : hp.kb;
         it.ktb = it.b >= 0 ? 0.0 : hp.ktb;
         it.kH = 4.0 / 3.0 * Estar * std::sqrt(it.reff);
         it.hL = it.b >= 0 ? 0.0 : shape[it.s]->layerM;
         it.cL = it.hL > 0.0 ? it.kH * rp.betaLayer * it.reff * std::sqrt(it.reff) : 0.0;
         it.ktPerA = 8.0 * Gs * rp.shearScale;
         it.E = E;
         double invMt = 1.0 / A.m + A.R * A.R / A.I();
         it.mRed = A.m;
         if (it.b >= 0)
         {
            const Ball &B = ball[it.b];
            it.mRed = B.held ? A.m : A.m * B.m / (A.m + B.m);   // (a held ball: infinite mass, KickerDesign 1h)
            invMt += B.held ? 0.0 : 1.0 / B.m + B.R * B.R / B.I();
         }
         it.mt = 1.0 / invMt;
         it.alpha = rp.alphaSPerM;
         it.gammaKK = rp.gammaKK;
         it.tanDelta = rp.tanDelta;
         it.normalLoss = rp.normalLoss;
         it.shearTan = rp.shearTan;
         it.mu = rp.mu;
         it.rollingMu = rp.rollingMu;
         it.twist = rp.twist;
         it.Prep();   // the contact's constants, once (contactlaw.h)
      }
      // the depth a move may not reach: a layer squashed to nothing
      bool InRange(const double *xv)
      {
         if (carried)
            SetTrials(xv);
         trialCached = false;
         rdSer++;   // (pr: its reads may end a record)
         bool moved = false;
         for (int k = 0; k < ni; k++)
            if (!farNow[k] && law[k].cL > 0.0)
            {
               if (!moved)
               {
                  moved = true;
                  for (int i = 0; i < nb; i++)
                  {
                     b1r[i] = bmr[i] = ball[i];
                     const V3 dc(xv[6 * i], xv[6 * i + 1], xv[6 * i + 2]);
                     b1r[i].c = ball[i].c + dc;
                     bmr[i].c = ball[i].c + dc * 0.5;
                  }
               }
               const Ball *const b1 = b1r, *const bm = bmr;
               Hit &h1 = h1c[k], &hm = hmc[k];
               ProbeMove(item[k], b1, bm, h1, hm);
               const double lim = law[k].hL * (1.0 - 1e-9);
               if (h1.delta >= lim || hm.delta >= lim)
                  return false;
            }
         for (int p = 0; p < np; p++)
            if (!part[p]->InRange(xv, partOff[p]))
               return false;
         trialCached = true;   // the layered contacts' probes at this move are in h1c / hmc
         if (CarryCheckOn())
            std::memcpy((double *)icX, xv, sizeof(double) * (size_t)nUnk);
         return true;
      }

      // Gonzalez: gm + (df - gm . dq) / (dq^T W dq) W dq, so that the result . dq = df exactly; a mismatch within the rounding of f is left out. iM: each coordinate's
      // inverse mass or inertia (0: it takes no correction). byMass: W = M / M_0, the kinetic-energy metric (one unit for metres and radians, so each body's speed changes
      // by its own move; M_0 the first coordinate's, so the weights are mass ratios: runs/2026-11-10-gonzalez-metric/design.md). Else W = iM: a light part took a heavy
      // body's mismatch as a false force (the 15441 ms halvings on a wire switch)
      // dOut (when wanted, n x n row-major): the exact slope of out in dq, given dgm (n x n: d gm_a / d dq_c) and g1 (n: d df / d dq). With x = dq and
      // e = df - gm . x: d e / dx = g1 - gm - dgm^T x, d qq / dx = 2 W x, so d cf / dx = (g1 - gm - dgm^T x - 2 cf W x) / qq, and
      // d out_a / d x_c = dgm_ac + W_a x_a (d cf / dx_c) + cf W_a [a == c]. With the correction left out (cf = 0 by the noise or qq): dOut = dgm (the branch the push took)
      static void Gonzalez(const double *gm, double df, double dfNoise, const double *dq, const double *iM, int n, bool byMass, double *out, bool *cfZero = nullptr,
         const double *dgm = nullptr, const double *g1 = nullptr, double *dOut = nullptr)
      {
         const auto W = [&](int a) { return !byMass ? iM[a] : iM[a] > 0.0 ? iM[0] / iM[a] : 0.0; };
         double gdq = 0.0, qq = 0.0;
         for (int a = 0; a < n; a++)
         {
            gdq += gm[a] * dq[a];
            qq += dq[a] * W(a) * dq[a];
         }
         const bool corr = qq > 1e-300 && std::fabs(df - gdq) > dfNoise;
         const double cf = corr ? (df - gdq) / qq : 0.0;
         for (int a = 0; a < n; a++)
            out[a] = gm[a] + cf * W(a) * dq[a];
         if (cfZero != nullptr)   // (VPX_GROUP_CLAMP_TRACE: the correction left out)
            *cfZero = cf == 0.0;
         if (dOut != nullptr)
         {
            double dcf[6] = { 0, 0, 0, 0, 0, 0 };   // (n <= 6: a ball pair)
            for (int c = 0; corr && c < n; c++)
            {
               double s = g1[c] - gm[c] - 2.0 * cf * W(c) * dq[c];
               for (int a = 0; a < n; a++)
                  s -= dgm[a * n + c] * dq[a];
               dcf[c] = s / qq;
            }
            for (int a = 0; a < n; a++)
               for (int c = 0; c < n; c++)
                  dOut[a * n + c] = dgm[a * n + c] + W(a) * dq[a] * dcf[c] + (a == c ? cf * W(a) : 0.0);
         }
      }
      // The same elimination over the nonzero entries of each pivot row: a group's bodies touch few others
      // VPX_EVAL_COST (diagnostic; reads the group, writes only local copies and the cost book): the contact the law evaluates (active at this round's Eval) with the most
      // unknowns (its ball's 6 + the partner ball's 6 or its part's coordinate unknowns); its rows and columns of this round's Jacobian copied K = 25 times, each copy solved
      void EcSmallSolve(const Jac J) const
      {
         EvalCost &c = ECost();
         const auto tA = std::chrono::steady_clock::now();
         int idxU[64], nS = 0;
         for (int k = 0; k < ni; k++)
         {
            if (!ie[k].active || farNow[k])
               continue;
            const Item &it = item[k];
            int u[64], n = 0;
            const auto addBall = [&](const int b) {
               if (b >= 0 && !ball[b].held)
                  for (int a = 0; a < 6; a++)
                     u[n++] = 6 * b + a;
            };
            addBall(it.a);
            if (it.b >= 0)
               addBall(it.b);
            else
            {
               const int p = shape[it.s] != nullptr ? shape[it.s]->part : -1;
               for (int q = 0; p >= 0 && q < part[p]->NumCoords() && n < 64; q++)
                  if (cUnk[coordOff[p] + q] >= 0)
                     u[n++] = cUnk[coordOff[p] + q];
            }
            if (n > nS)
            {
               nS = n;
               std::copy(u, u + n, idxU);
            }
         }
         if (nS > 0)
         {
            constexpr int K = 25;
            std::vector<double> m((size_t)K * nS * nS), rhs((size_t)K * nS, 1.0);
            std::vector<int> piv((size_t)nS);
            for (int kk = 0; kk < K; kk++)
               for (int r = 0; r < nS; r++)
                  for (int q = 0; q < nS; q++)
                     m[(size_t)kk * nS * nS + (size_t)r * nS + q] = J[idxU[r]][idxU[q]];
            c.inSmall = true;
            const auto t1 = std::chrono::steady_clock::now();
            for (int kk = 0; kk < K; kk++)
               SolveLinear(Jac(m.data() + (size_t)kk * nS * nS, nS), rhs.data() + (size_t)kk * nS, nS, piv.data());
            const auto t2 = std::chrono::steady_clock::now();
            c.inSmall = false;
            c.smallUs = (EcUs(t1, t2) - c.ovRegion) / K;
            c.smallN = nS;
            c.smallDone = true;
         }
         c.diagUs += EcUs(tA, std::chrono::steady_clock::now());
      }
      static bool SolveLinear(const Jac A, double *b, int n, int *const idx)
      {
         PhaseScope ps(phLinear);
         EpScope eps(epLinear);   // (VPX_EVAL_PROF)
         struct EcLin   // VPX_EVAL_COST (diagnostic): the step's linear solves, their wall time and size (the timed copies' solves not counted)
         {
            const bool on;
            const int n;
            std::chrono::steady_clock::time_point t0;
            explicit EcLin(const int n_) : on(EvalCostOn() && !ECost().inSmall), n(n_)
            {
               if (on)
                  t0 = std::chrono::steady_clock::now();
            }
            ~EcLin()
            {
               if (!on)
                  return;
               EvalCost &c = ECost();
               c.linUs += EcUs(t0, std::chrono::steady_clock::now()) - c.ovRegion;
               c.lin++;
               c.linSize += n;
               c.linSizeMax = std::max(c.linSizeMax, (long)n);
               c.reads += 2;
            }
         } ecLin(n);
         for (int col = 0; col < n; col++)
         {
            int piv = col;
            double big = std::fabs(A[col][col]);
            for (int rw = col + 1; rw < n; rw++)
            {
               const double v = std::fabs(A[rw][col]);
               if (v > big)
               {
                  big = v;
                  piv = rw;
               }
            }
            if (big < 1e-300)
               return false;
            if (piv != col)
            {
               for (int k = col; k < n; k++)
                  std::swap(A[col][k], A[piv][k]);
               std::swap(b[col], b[piv]);
            }
            int nz = 0;
            const double *const ap = A[col];
            for (int k = col + 1; k < n; k++)
               if (ap[k] != 0.0)
                  idx[nz++] = k;
            const double ip = 1.0 / ap[col], bc = b[col];
            for (int rw = col + 1; rw < n; rw++)
            {
               double *const ar = A[rw];
               if (ar[col] == 0.0)
                  continue;
               const double f = ar[col] * ip;
               for (int q = 0; q < nz; q++)
                  ar[idx[q]] -= f * ap[idx[q]];
               ar[col] = 0.0;
               b[rw] -= f * bc;
            }
         }
         for (int rw = n - 1; rw >= 0; rw--)
         {
            double v = b[rw];
            const double *const ar = A[rw];
            for (int k = rw + 1; k < n; k++)
               if (ar[k] != 0.0)
                  v -= ar[k] * b[k];
            b[rw] = v / ar[rw];
         }
         return true;
      }
      static V3 MulV(const M3 &m, const V3 &v)
      {
         return V3(m.a[0][0] * v.x + m.a[0][1] * v.y + m.a[0][2] * v.z, m.a[1][0] * v.x + m.a[1][1] * v.y + m.a[1][2] * v.z, m.a[2][0] * v.x + m.a[2][1] * v.y + m.a[2][2] * v.z);
      }
      static void AddBlock(const Jac J, int r0, int c0, const M3 &m, double s)
      {
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               J[r0 + i][c0 + j] += s * m.a[i][j];
      }

      // Forces of the step at the unknowns xv: the residual R (and the approximate Jacobian J when given), the contacts' end values into ie[]
      // patch_friction (piece 2b-1): a group's load from its own depths, the same laws as the merged contact's (Item::Elastic's chord, the damping above Eval's friction):
      // fe the chord of F over d0 .. d1, kc its slope, fd the damping on d1 - d0, kn Newton's normal stiffness (as Eval's kn)
      void GroupLoad(const Item &L, const double h, FG &G) const
      {
         const double d0 = G.d0, d1 = G.d1, dm = G.dm;
         const bool di = set.dampingIntegral;
         G.P = L.PathOf(L.At(d0), L.At(d1));   // the group's path (contactlaw.h: each end's one square root; a friction group's depths: not held, so the contact's own stay held)
         double fe, kc;
         L.ElasticP(G.P, fe, kc);
         double cD, kkJac = 0.0, cDs = 0.0;
         const bool hcChord = false;   // (DampingP: Hunt-Crossley's chord slope in cDs)
         if (di)
            L.DampingP(G.P, fe, kc, cD, cDs);   // the law's integrated damping on the group's path
         else if (L.gammaKK > 0.0)
         {
            cD = L.KKStepMid(d0, d1, dm, kkJac);
            if (dm > 0.0 && L.normalLoss && L.tanDelta > 0.0)
               cD += L.tanDelta * std::sqrt(1.5 * L.F(dm) * L.mRed / dm);
         }
         else
            cD = L.DampC(dm, fe);
         const double dd = d1 - d0, fd = cD * dd / h;
         G.fe = fe;
         G.fd = fd;
         G.N = std::max(0.0, fe + fd);
         G.kc = kc;
         G.aE = G.dadfE = 0.0;
         if (di || set.rollingPatch)
            L.PatchOfForce(fe, G.aE, G.dadfE);
         const double cDp = L.gammaKK > 0.0 ? 0.0 : 1.5 * L.alpha * kc;   // (Hunt-Crossley's; KK's was never read: its slope is kkJac or dSl, piece 1d)
         const double dSl = cDs + (hcChord ? 1.5 * L.alpha * (fe + kc * dd) : 0.0);
         G.kn = fe + fd <= 0.0 ? 0.0 : di ? h * kc + dSl : L.gammaKK > 0.0 ? h * kc + kkJac : h * kc + cD + cDp * dd;
      }
      static bool SharePiece(const Hit &a, const HitPatch &pa, const Hit &b, const HitPatch &pb)
      {
         for (int i = 0; i < pa.pn; i++)
            for (int j = 0; j < pb.pn; j++)
               if (a.pc[pa.p0 + i] == b.pc[pb.p0 + j])
                  return true;
         return false;
      }
      // the turning term (to-do 69-71): a piece's own normal slope over the ball's centre, 3 x 3, n = (c - its nearest point) / r: a line piece of unit axis t
      // (I - n n^T - t t^T) / r, a point (t 0) (I - n n^T) / r, a plane (r 0) 0
      static void PieceDn(const V3 &n, const V3 &t, const double r, double D[3][3])
      {
         const double nv[3] = { n.x, n.y, n.z }, tv[3] = { t.x, t.y, t.z };
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               D[i][j] = r > 0.0 ? ((i == j ? 1.0 : 0.0) - nv[i] * nv[j] - tv[i] * tv[j]) / r : 0.0;
      }
      // a patch's normal slope at centre c from its deepest piece's geometry (HitPatch gk: 0 a plane, 1 a segment ga-gb, its ends points, 2 a point ga); false: no slope formed
      static bool PatchDn(const HitPatch &P, const V3 &c, double D[3][3])
      {
         if (P.gk == 0)
         {
            PieceDn(P.n, V3(), 0.0, D);
            return true;
         }
         if (P.gk != 1 && P.gk != 2)
            return false;
         V3 q = P.ga, t;
         if (P.gk == 1)
         {
            const V3 ab = P.gb - P.ga;
            const double L2 = ab.Dot(ab), s = L2 > 0.0 ? (c - P.ga).Dot(ab) / L2 : 0.0;
            if (s >= 1.0)
               q = P.gb;
            else if (s > 0.0)
            {
               q = P.ga + ab * s;
               t = ab * (1.0 / std::sqrt(L2));
            }
         }
         const V3 v = c - q;
         const double r = v.Length();
         if (!(r > 0.0))
            return false;
         PieceDn(v * (1.0 / r), t, r, D);
         return true;
      }
      // the turning term: the slope of a d^1.5 merged normal n = g / |g|, g = sum_k s_k d_k^1.5 n_k (FillGroup's rule over a group's middle patches; MergeBars' level form
      // over a probe's peaks and passes, FoldSum::Finish): (I - n n^T) / |g| sum_k s_k (d_k^1.5 dn_k + 1.5 d_k^0.5 n_k dd_k^T), dd_k = -grad_k n_k (the piece's depth slope)
      static void MergeDnAdd(const double s, const double d, const V3 &ddk, const V3 &nk, const double Dk[3][3], double S[3][3])
      {
         const double dd = std::max(d, 0.0), d15 = dd * std::sqrt(dd), w = 1.5 * std::sqrt(dd), nv[3] = { nk.x, nk.y, nk.z }, gv[3] = { ddk.x, ddk.y, ddk.z };
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               S[i][j] += s * (d15 * Dk[i][j] + w * nv[i] * gv[j]);
      }
      static void MergeDnAdd(const double s, const double d, const double grad, const V3 &nk, const double Dk[3][3], double S[3][3]) { MergeDnAdd(s, d, nk * -grad, nk, Dk, S); }
      // a patch's own depth slope grad d on the centre (PatchDnH's dd; brief_hinges3): a ring node's (ktG >= 0, no cut dent) exact own[ktG][6 .. 8] (d = F^(2/3)), else -n grad
      static V3 PatchDd(const Hit &h, const HitPatch &P)
      {
         if (P.dnG < 0 && P.ktG >= 0 && P.ktG < h.pk.nOwn)
         {
            const std::array<double, 9> &g = h.pk.own[(size_t)P.ktG];
            return V3(g[6], g[7], g[8]);
         }
         return P.n * -P.grad;
      }
      // the level form's chain rule (two Hertz contacts' stored energies add: d = s^0.4, s = sum_k d_k^2.5; brief_d0slope 2, brief_hinges3): given s and
      // g = sum_k d_k^1.5 grad d_k, -grad d = -s^-0.6 g (the sign of FG::nD / mD, minus the depth gradient). The one copy: FillGroup's middle depth (soft_cut) and end depth
      static V3 LevelSlope(const double s, const V3 &g) { return g * -std::pow(s, -0.6); }
      // brief_turnfix 2: a patch of hit h: a ring node's (ktG >= 0) normal slope is its own, dn_k/dc = (I - n_k n_k^T) / f_k + nTh_k dTh_k^T (FeatureRead's ring branch, the node
      // moving through its span's ends; the hit's own store at ktG + 1) and its depth slope own[ktG][6 .. 8]; a patch of cut dents (soft_cut, brief_cutturn: dnG >= 0) its own,
      // dn/dc = -(I - n n^T) sum_k Hess U_k / |sum_k grad U_k| (FeaturePressed; the hit's own store at dnG), depth slope -n grad; every other patch PatchDn and -n grad. False: no
      // slope formed
      static bool PatchDnH(const Hit &h, const HitPatch &P, const V3 &c, double D[3][3], V3 &dd)
      {
         if (P.dnG >= 0)
         {
            if (P.dnG >= h.pk.nOwn)
               return false;
            const std::array<double, 9> &a = h.pk.own[(size_t)P.dnG];
            for (int i = 0; i < 3; i++)
               for (int j = 0; j < 3; j++)
                  D[i][j] = a[3 * i + j];
            dd = P.n * -P.grad;
            return true;
         }
         if (P.ktG >= 0)
         {
            if (P.ktG + 1 >= h.pk.nOwn)
               return false;
            const std::array<double, 9> &a = h.pk.own[(size_t)P.ktG + 1];
            for (int i = 0; i < 3; i++)
               for (int j = 0; j < 3; j++)
                  D[i][j] = a[3 * i + j];
            dd = PatchDd(h, P);
            return true;
         }
         dd = P.n * -P.grad;
         if (!PatchDn(P, c, D))
            return false;
         h.TurnSlope(D);   // (part_contacts: c and the geometry in the read's frame, the slope turned to world; no frame (fOn false): as it is)
         return true;
      }
      static void MergeDnEnd(const V3 &n, const double gl, const double S[3][3], double D[3][3])
      {
         const double nv[3] = { n.x, n.y, n.z };
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
            {
               double a = 0.0;
               for (int k = 0; k < 3; k++)
                  a += ((i == k ? 1.0 : 0.0) - nv[i] * nv[k]) * S[k][j];
               D[i][j] = gl > 0.0 ? a / gl : 0.0;
            }
      }
      // a group's slope into FG::tn: the centre's 3 x 3, then a carried column j's. The one rule (brief_hinges2): column j moves the part rigidly, a part point x at
      // u_j(x) = V_j + W_j x (x - p_j) per unit q_j (V_j the point speed at p_j: Hit::fp); the normal is fixed in the part, n(c, q) = R n_body(R^T (c - O)), so
      // dn/dq_j = W_j x n - D u_j(c), D = dn/dc in world. A translating part (W 0): -D V_j (the probe at c - q V). cg: the ball's centre in the read's frame, given where the normal
      // moves with the part (a read's own normal; null: a start read's normal, fixed through the step, and the old callers); the W term needs the read's frame (Hit::fOn, part_contacts),
      // else it is not formed (to-do 62's gap, as before). scale 0.5 the middle probe, 1 the end's
      static void SetTurn(FG &G, const double D[3][3], const Hit &h, const double scale, const V3 *const cg = nullptr)
      {
         for (int i = 0; i < 3; i++)
         {
            for (int j = 0; j < 3; j++)
               G.tn[i][j] = D[i][j];
            for (int j = 0; j < h.nc && j < 7; j++)
            {
               const V3 v = h.c[j].V();
               G.tn[i][3 + j] = -(D[i][0] * v.x + D[i][1] * v.y + D[i][2] * v.z);
            }
         }
         for (int j = 0; j < h.nc && j < 7 && cg != nullptr && h.fOn; j++)
         {
            const V3 w = h.c[j].W();
            if (w.x == 0.0 && w.y == 0.0 && w.z == 0.0)
               continue;
            const V3 u = h.c[j].V() + w.Cross(h.ToWorld(*cg - h.fp)), wn = w.Cross(G.n);
            const double wv[3] = { wn.x, wn.y, wn.z };
            for (int i = 0; i < 3; i++)
               G.tn[i][3 + j] = wv[i] - (D[i][0] * u.x + D[i][1] * u.y + D[i][2] * u.z);
         }
         G.tS = scale;
         G.tOn = true;
      }
      // patch_friction: the start - end link by shared pieces (Coulomb friction's stretch is the rubber's at the same pieces of the surface: a start patch and an end patch that
      // share a piece hold one stretch): each pressed start patch i and pressed end patch j sharing a piece, join(i, n0 + j); take(x) whether patch x (start x < n0, end n0 + j)
      // takes part (CidGroups: the born patches, those holding no piece of a contact; every patch: the counters)
      template <class Take, class Join> static void ShareLinks(const Hit &h0, const Hit &h1, const Take &take, const Join &join)
      {
         const int n0 = h0.npat, n1 = h1.npat;
         for (int i = 0; i < n0; i++)
            if (h0.pat[i].d > 0.0 && take(i))
               for (int j = 0; j < n1; j++)
                  if (h1.pat[j].d > 0.0 && take(n0 + j) && SharePiece(h0, h0.pat[i], h1, h1.pat[j]))
                     join(i, n0 + j);
      }
      // patch_friction: a middle patch P (of hm) is group g's when it shares a piece with one of its start or end patches (gid: each start, then end patch's group)
      static bool MidShares(const Hit &h0, const Hit &h1, const Hit &hm, const HitPatch &P, const int *gid, const int g)
      {
         const int n0 = h0.npat, nn = n0 + h1.npat;
         for (int x = 0; x < nn; x++)
            if (gid[x] == g && SharePiece(hm, P, x < n0 ? h0 : h1, x < n0 ? h0.pat[x] : h1.pat[x - n0]))
               return true;
         return false;
      }
      // a friction group's inputs from its own patches (contact identity 2b-3: a contact's, CidGroups): gid the group of each start patch, then each end
      // patch (-1 none), inMid(p, P) whether middle patch p (P) is the group's. d0, d1 its start's and end's depth (several patches: the level form's one depth (sum d^2.5)^0.4), at the
      // middle its patches' level form and their normal (none: its reference patch's plane, the deepest end patch, else start patch), the end gradient from the reference
      template <class Mid> void FillGroup(const int g, const Hit &h0, const Hit &h1, const Hit &hm, const V3 &c0, const V3 &c1, const V3 &cm, const int *gid, const Mid &inMid,
                                          const Shape *const shO = nullptr, const double ballR = 0.0)   // (born_depth: the item's shape and ball radius, OwnDepthAt; null: none)
      {
         const int n0 = h0.npat, nn = n0 + h1.npat;
         const auto pat = [&](const int x) -> const HitPatch & { return x < n0 ? h0.pat[x] : h1.pat[x - n0]; };
         {
            FG &G = fgS[g];
            G = FG();
            double s0 = 0.0, s1 = 0.0;
            V3 g1;   // (sum d^1.5 of the end patches' own depth gradients, d1's level form: LevelSlope)
            int c0n = 0, c1n = 0, last0 = -1, last1 = -1, ref = -1;
            for (int x = 0; x < nn; x++)
            {
               if (gid[x] != g)
                  continue;
               const double d = pat(x).d;
               if (x < n0)
               {
                  s0 += d * d * std::sqrt(d);
                  c0n++;
                  last0 = x;
               }
               else
               {
                  s1 += d * d * std::sqrt(d);
                  g1 = g1 + PatchDd(h1, pat(x)) * (d * std::sqrt(d));
                  c1n++;
                  last1 = x;
               }
               if (ref < 0 || (x >= n0 && ref < n0) || ((x >= n0) == (ref >= n0) && d > pat(ref).d))   // the deepest end patch, else start patch
                  ref = x;
            }
            const HitPatch &R = pat(ref);
            const V3 cR = ref >= n0 ? c1 : c0, nR = (ref >= n0 ? h1 : h0).InFrame(R.n);   // (nR: its normal in the frame of its geometry and the centres, part_contacts: Hit::fOn; else R.n)
            const auto dist = [&R](const V3 &c) {
               return R.gk == 1 ? (c - RubberContact::SegNearest(R.ga, R.gb, c)).Length() : R.gk == 5 ? (c - RubberContact::GrooveNearest(R.ga, R.gb, c)).Length() : R.gk == 6 && R.gc != nullptr ? (c - RubberContact::CurveNearest(*R.gc, c)).Length() : (c - R.ga).Length();
            };   // (piece 5a: kind 5 a groove's cylinder)
            // plan 2.5 C1: the reference's deepest piece's signed depth at c (its depth falls as c moves along n). A flat reference patch (gk 0): soft_cut (brief_planegrad) the
            // first order of its own depth, d(c) = R.d - R.grad R.n . (c - cR): its gradient -R.grad R.n is the one the group's coded slope G.nD = R.n R.grad takes (below 1 a
            // patch spanning a fold, FoldSum::Finish, or a cut dent, |grad D|), so value and slope are one function; soft_cut 0: today (gradient length 1). Curved kinds: their distance
            const auto plane = [&](const V3 &c) {
               return R.gk == 0 ? (set.softCut ? R.d - R.grad * nR.Dot(c - cR) : R.d - nR.Dot(c - cR)) : R.d + dist(cR) - dist(c);
            };
            // soft_cut (brief_d0zero; P6Design 3.2, a contact born inside the step begins at depth 0): no pressed start patch is the start read's own answer that this surface did
            // not press at the step's start. plane(c0) stays where the reference's depth is its true gap at c0 with no dependence on the step's end (a plain face: the plane
            // distance; segments, grooves, curves: their distance function). A cut-dent reference (dnG >= 0) carries the equivalent depth of its own Hertz terms (level form),
            // whose gradient turns along the path, so its plane carried from the end to c0 moves with c1 by -(grad R.grad) . (c0 - c1) R.n (result_edgetrace): d0 = 0, fixed
            const bool bornCut = set.softCut && c0n == 0 && R.gk == 0 && R.dnG >= 0;
            if (bornCut)
            {
               static std::atomic<long long> nBornCut { 0 };
               PfCount(nBornCut, 1, "soft_cut friction groups born inside the step on a cut-dent reference, d0 = 0 (per Eval)", pfMs);
            }
            // born_depth (brief_bornd, lead 35; result_lipprint): a born group whose reference is a ring span's or rim cell's patch (gk 2, its one piece) has a depth that is its own
            // function of the centre (span: Fs^(2/3), cell: its dk), not its point's distance: plane(c0) from the end's point moved with c1 by (gamma - 1) n (gamma = |grad ds|),
            // a slope the load row does not take. d0 is that function at c0 (Shape::OwnDepthAt; c0 alone: its slope on c1 is 0, as the row takes it)
            double ownD0 = 0.0;
            const bool bornOwn = set.bornDepth && c0n == 0 && !bornCut && R.gk == 2 && R.pn == 1 && shO != nullptr && ref >= n0 && shO->OwnDepthAt(c0, ballR, h1.pc[R.p0], ownD0);
            if (bornOwn)
            {
               static std::atomic<long long> nBornOwn { 0 };
               PfCount(nBornOwn, 1, "born_depth friction groups born inside the step on a ring span / rim cell, d0 by its own depth at c0 (per Eval; one span / cell read each)", pfMs);
            }
            G.d0 = c0n == 1 ? pat(last0).d : c0n > 1 ? std::pow(s0, 0.4) : bornCut ? 0.0 : bornOwn ? ownD0 : plane(c0);
            G.d1 = c1n == 1 ? pat(last1).d : c1n > 1 ? std::pow(s1, 0.4) : plane(c1);
            G.ktW0 = c0n == 1 ? pat(last0).ktW : 0.0;   // ring contact (R5): a ring node's line grip (its own piece id: one start and one end patch); the end missing: the start's
            G.ktW1 = c1n == 1 ? pat(last1).ktW : c1n == 0 ? G.ktW0 : 0.0;
            G.ktS1 = c1n == 1 ? pat(last1).ktS : c1n == 0 && c0n == 1 ? pat(last0).ktS : 0.0;
            if (c1n == 1 && pat(last1).ktG >= 0 && pat(last1).ktG < h1.pk.nOwn)   // (brief_ring2 S3: the end patch's grip slopes)
            {
               const std::array<double, 9> &a = h1.pk.own[(size_t)pat(last1).ktG];
               G.ktWg1 = V3(a[0], a[1], a[2]);
               G.ktSg1 = V3(a[3], a[4], a[5]);
            }
            double sm = 0.0;
            V3 gn, gdm;   // (gdm: sum d^1.5 of the middle patches' own depth gradients, dm's level form: grad dm = sm^-0.6 gdm)
            int cmn = 0, lastM = -1;
            double tS[3][3] = {}, tD[3][3] = {};   // the turning term: the merged normal's sum (MergeDnAdd), the last middle patch's own slope
            bool tOk = true;
            for (int p = 0; p < hm.npat; p++)
            {
               const HitPatch &P = hm.pat[p];
               if (P.d <= 0.0)
                  continue;
               if (!inMid(p, P))
                  continue;
               const double d15 = P.d * std::sqrt(P.d);
               sm += P.d * d15;
               gn = gn + P.n * d15;
               cmn++;
               lastM = p;
               V3 ddp = P.n * -P.grad;   // (its own depth gradient on cm: PatchDnH's when it forms one, else -n grad)
               if (PatchDnH(hm, P, cm, tD, ddp))
                  MergeDnAdd(1.0, P.d, ddp, P.n, tD, tS);
               else
                  tOk = false;
               gdm = gdm + ddp * d15;
            }
            G.trCmn = cmn;
            if (cmn == 1)
            {
               G.dm = hm.pat[lastM].d;
               G.n = hm.pat[lastM].n;
               if (tOk)
                  SetTurn(G, tD, hm, 0.5, &cm);
            }
            else if (cmn > 1)
            {
               G.dm = std::pow(sm, 0.4);
               const double l = gn.Length();
               G.n = l > 0.0 ? gn * (1.0 / l) : R.n;
               if (tOk && l > 0.0)
               {
                  MergeDnEnd(G.n, l, tS, tD);
                  SetTurn(G, tD, hm, 0.5, &cm);
               }
            }
            else
            {
               G.dm = plane(cm);
               G.n = R.n;
               V3 ddR;
               if (ref >= n0)   // (the end patch's normal: it moves with the end centre, factor 1)
               {
                  if (PatchDnH(h1, R, c1, tD, ddR))
                     SetTurn(G, tD, h1, 1.0, &c1);
               }
               else   // (a start patch's: fixed)
                  SetTurn(G, tD, hm, 0.5);
            }
            G.nD = R.n * R.grad;
            if (ref == last1 && c1n == 1 && R.ktG >= 0 && R.ktG < h1.pk.nOwn)   // brief_ringpatch: a ring node's end patch: its depth dk = F_k^(2/3)'s exact slope (own[6 .. 8], -d d1/dc)
            {
               const std::array<double, 9> &a = h1.pk.own[(size_t)R.ktG];
               G.nD = V3(-a[6], -a[7], -a[8]);
            }
            if (c1n > 1 && s1 > 0.0)   // brief_hinges3: 2+ end patches: d1 is their level form, so its gradient is the form's own (LevelSlope), not the deepest one's
               G.nD = LevelSlope(s1, g1);
            G.gm[0] = -G.nD.x;
            G.gm[1] = -G.nD.y;
            G.gm[2] = -G.nD.z;
            for (int j = 0; j < hm.nc && j < 7; j++)   // P3b piece 2: a translating column's depth slope, the group's own (nD . V: peak3.py; slope x grad is the merged contact's)
               G.gm[3 + j] = G.nD.Dot(hm.c[j].V());
            // soft_cut (brief_d0slope 2): dm is the middle patches' own depth (one: its d; several: (sum d^2.5)^0.4), so its gradient on cm is theirs, not the end
            // reference's: one patch its own (PatchDnH's dd: -n grad, a ring node's exact own[6 .. 8]); several d dm/dcm = sm^-0.6 sum d^1.5 dd_p (the chain rule of the level
            // form); none, dm = plane(cm) from the reference: nD (its value moves with the reference as d1's). soft_cut 0: nD (today)
            G.mD = set.softCut && cmn > 0 ? LevelSlope(sm, gdm) : G.nD;
            G.gmM[0] = -G.mD.x;
            G.gmM[1] = -G.mD.y;
            G.gmM[2] = -G.mD.z;
            for (int j = 0; j < hm.nc && j < 7; j++)
               G.gmM[3 + j] = G.mD.Dot(hm.c[j].V());
         }
      }
      // contact identity 2b-3 (brief_cidp2b3; ContactIdentityDesign 5.4; P6Design 4.4): the step's friction groups are the item's contacts (Item::cl, fixed through the step's
      // rounds: decided at events, StaticSurfaceDesign 11.5). A read's patch (h0, h1, hm) is the contact's that holds one of its pieces (by the piece id; CidOf); a patch holding
      // pieces of two contacts (a crease pressed inside the step): the lower-numbered contact's, counted. A contact with a pressed start or end patch is a group (fgCon: its
      // contact), filled by FillGroup from its own patches. 2b-3b (brief_cidp2b3b): the pressed patches holding no piece of a contact (a face that started pressing inside the
      // step; every patch of a first touch, the list empty) are grouped among themselves by shared pieces (a start and an end patch sharing a piece hold one
      // stretch, ShareLinks; a middle patch in no contact is a group's when it shares a piece with it, MidShares), each a BORN group (fgCon -1): its stretch starts at zero (the
      // rubber unstretched where it first touches; CidBorn), its load on its own path (GroupLoad), its end memory carried into the contact formed from it at the step's end
      // (ContactListAccept: an entry of the list before the match). The contacts' groups first, in the list's order, then the born ones in their first patch's order. Returns the
      // count; gStart, fgEnd: each start and end patch's group
      int CidGroups(const Item &it, const Hit &h0, const Hit &h1, const Hit &hm, const V3 &c0, const V3 &c1, const V3 &cm, const std::vector<std::pair<int, int>> &links, const double ballR)
      {
         const int n0 = h0.npat, n1 = h1.npat, nn = n0 + n1, nc = (int)it.cl.size();
         fgEnd.assign(n1, -1);
         gStart.assign(n0, -1);
         fgCon.clear();
         cidTwo = cidNone = 0;
         cidNoneD = 0.0;
         cidBornN = cidNoGroup = cidNoGroupMid = cidBornMiss = cidBornShare = 0;
         thread_local std::vector<int> con, cg, midG, par, root;
         std::vector<int> &gid = cidGid;
         gid.assign(nn, -1);
         con.assign(nn, -1);
         cg.assign(nc, -1);
         midG.assign(hm.npat, -1);
         cidMidC.assign(hm.npat, -1);
         for (int x = 0; x < nn; x++)   // (each pressed start and end patch's contact, -1 none)
         {
            const HitPatch &P = x < n0 ? h0.pat[x] : h1.pat[x - n0];
            if (P.d > 0.0)
               con[x] = CidOf(it, x < n0 ? h0 : h1, P, links);
         }
         for (int p = 0; p < hm.npat; p++)
            if (hm.pat[p].d > 0.0)
               cidMidC[p] = CidOf(it, hm, hm.pat[p], links);
         for (int x = 0; x < nn; x++)   // (the contacts pressed at an end are the groups, in the list's order)
            if (con[x] >= 0)
               cg[con[x]] = -2;
         int ng = 0;
         for (int j = 0; j < nc; j++)
            if (cg[j] == -2)
            {
               cg[j] = ng++;
               fgCon.push_back(j);
            }
         for (int x = 0; x < nn; x++)
            if (con[x] >= 0)
               gid[x] = cg[con[x]];
         for (int p = 0; p < hm.npat; p++)
            if (cidMidC[p] >= 0)
               midG[p] = cg[cidMidC[p]];   // (a contact pressed only at the middle: no group, -1)
         par.resize(nn);   // (the born patches: linked by shared pieces)
         root.assign(nn, -1);
         for (int x = 0; x < nn; x++)
            par[x] = x;
         const auto find = [&](int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
         const auto pressed = [&](const int x) { return (x < n0 ? h0.pat[x] : h1.pat[x - n0]).d > 0.0; };
         ShareLinks(h0, h1, [&](const int x) { return con[x] < 0; }, [&](const int a, const int b) { par[find(b)] = find(a); });
         for (int x = 0; x < nn; x++)
            if (pressed(x) && con[x] < 0)
            {
               const int r = find(x);
               if (root[r] < 0)
               {
                  root[r] = ng++;
                  fgCon.push_back(-1);
                  cidBornN++;
               }
               gid[x] = root[r];
            }
         for (int x = 0; x < nn; x++)
            cidNoGroup += pressed(x) && gid[x] < 0 ? 1 : 0;
         ShareLinks(h0, h1, [](const int) { return true; }, [&](const int a, const int b) { cidBornShare += (con[a] < 0) != (con[b] < 0) ? 1 : 0; });   // (counter: a born and a contact's patch sharing a piece)
         if ((int)fgS.size() < std::max(ng, 1))
            fgS.resize(std::max(ng, 1));
         if (ng == 0)
         {
            for (int p = 0; p < hm.npat; p++)
               cidNoGroupMid += hm.pat[p].d > 0.0 ? 1 : 0;
            fgS[0] = FG();   // (none: the block's first-group reads see an empty group)
            return 0;
         }
         for (int i = 0; i < n0; i++)
            gStart[i] = gid[i];
         for (int j = 0; j < n1; j++)
            fgEnd[j] = gid[n0 + j];
         for (int g = 0; g < ng; g++)
            FillGroup(g, h0, h1, hm, c0, c1, cm, gid.data(), [&](const int p, const HitPatch &P) { return fgCon[(size_t)g] >= 0 ? midG[p] == g : cidMidC[p] < 0 && MidShares(h0, h1, hm, P, gid.data(), g); }, it.b < 0 ? shape[it.s] : nullptr, ballR);
         for (int p = 0; p < hm.npat; p++)   // (a pressed middle patch in no group: its contact pressed only at the middle, or a born one sharing no piece with a born group)
            if (hm.pat[p].d > 0.0 && midG[p] < 0)
            {
               bool in = false;
               for (int g = 0; g < ng && !in && cidMidC[p] < 0; g++)
                  in = fgCon[(size_t)g] < 0 && MidShares(h0, h1, hm, hm.pat[p], gid.data(), g);
               cidNoGroupMid += in ? 0 : 1;
            }
         return ng;
      }
      // contact identity 2b-3b: a born group's start memory: none (the rubber unstretched where it first touches: the stretch, angles and slip record zero, stored at no stiffness),
      // as a new patch's (no memory)
      static void CidBorn(FG &G)
      {
         G.touching = false;
         G.xi = V3();
         G.ra = RubberContact::RollAngle();
         G.sm = RubberContact::SlipMem();
         G.ks = G.krs = G.kws = 0.0;
         G.trFound = -2;
      }
      // contact identity 2b-3b: born group g's entry for the list before the match (ContactListAccept): its surfaces the pieces of its patches (start, end and middle), each
      // with its kind from the pressed node of the same id in that patch's read (Hit::nd; a piece with no node: counted, left out), its point, normal and depth the deepest such
      // node's at the end read, else the middle, else the start (Form's rule), c the ball's centre at the step's end
      void CidBornEntry(const Hit &h0, const Hit &h1, const Hit &hm, const int g, const V3 &cEnd, ContactList::Entry &e)
      {
         const int n0 = h0.npat, nn = n0 + h1.npat;
         e.surfs.clear();
         e.d = -1.0;
         e.c = cEnd;
         e.how = 'B';
         int best = -1;   // (the read the point comes from: 2 the end, 1 the middle, 0 the start)
         const auto add = [&](const Hit &h, const HitPatch &P, const int rank) {
            for (int q = 0; q < P.pn; q++)
            {
               const int id = h.pc[P.p0 + q];
               int f = -1;
               for (int j = 0; j < h.nn && f < 0; j++)
                  f = h.nd[j].id == id ? j : -1;
               if (f < 0)
               {
                  cidBornMiss++;
                  continue;
               }
               const ContactList::Node &nd = h.nd[f];
               e.surfs.push_back({ nd.id, nd.kind });
               if (rank > best || (rank == best && nd.d > e.d))
               {
                  best = rank;
                  e.d = nd.d;
                  e.n = nd.n;
                  e.nr = nd.nr;
                  e.p = nd.p;
               }
            }
         };
         for (int x = 0; x < nn; x++)
            if (cidGid[(size_t)x] == g)
               add(x < n0 ? h0 : h1, x < n0 ? h0.pat[x] : h1.pat[x - n0], x < n0 ? 0 : 2);
         for (int p = 0; p < hm.npat; p++)
            if (hm.pat[p].d > 0.0 && cidMidC[p] < 0 && MidShares(h0, h1, hm, hm.pat[p], cidGid.data(), g))
               add(hm, hm.pat[p], 1);
         std::sort(e.surfs.begin(), e.surfs.end());
         e.surfs.erase(std::unique(e.surfs.begin(), e.surfs.end()), e.surfs.end());
      }
      // contact identity 2b-3: the contact of item it's list holding a piece of patch P of read h (-1 none); two: the lower-numbered (Entry::serial). Counts both cases (CidGroups)
      // A smooth seam is one contact (P6Design 2, ContactIdentityDesign 2; user 2026-12-14, brief_rubcarry2: one rule for every object): a patch holding no contact's piece whose
      // piece is linked in the held set (links: the item's record's HeldLinks, Match's) to a piece a contact holds (a rubber's segment and the joint at its end, a mesh's edge and
      // its corner, a region and its edge) is that contact's, the same rule: the contact's piece moved across the seam inside the step, so its stretch, rolling and twist carry
      // over in this step (no born group)
      int CidOf(const Item &it, const Hit &h, const HitPatch &P, const std::vector<std::pair<int, int>> &links)
      {
         const int nc = (int)it.cl.size();
         int c = -1;
         bool two = false;
         for (int pass = 0; pass < 2 && c < 0; pass++)   // (0: a piece the contact holds; 1: none such, a piece linked to one it holds)
            for (int q = 0; q < P.pn; q++)
               for (int j = 0; j < nc; j++)
                  if (j != c && (pass == 0 ? ContactList::HasId(it.cl[(size_t)j], h.pc[P.p0 + q]) : ContactList::LinkedId(it.cl[(size_t)j], h.pc[P.p0 + q], links)))
                  {
                     two = two || c >= 0;
                     if (c < 0 || it.cl[(size_t)j].serial < it.cl[(size_t)c].serial)
                        c = j;
                  }
         cidTwo += two ? 1 : 0;
         if (c < 0)
         {
            cidNone++;
            cidNoneD = std::max(cidNoneD, P.d);
         }
         return c;
      }
      std::vector<int> fgCon;                  // contact identity 2b-3: each friction group's contact (its index in Item::cl; CidGroups)
      int cidTwo = 0, cidNone = 0;             // (CidGroups' last call: patches holding pieces of two contacts, pressed patches in none and the deepest of those, m)
      double cidNoneD = 0.0;
      std::vector<int> cidGid, cidMidC;        // 2b-3b (CidGroups' last call): each start, then end patch's group (-1 none); each middle patch's contact (-1 none)
      int cidBornN = 0, cidNoGroup = 0, cidNoGroupMid = 0, cidBornMiss = 0, cidBornShare = 0;   // (its born groups, pressed start / end and middle patches in no group, born pieces with no node,
                                                                                          // start - end pairs of a born and a contact's patch sharing a piece)
      // MergeBars' level form on n pieces (paper/p2b_avg.py roles()): the pressed (d > 0) taken deepest first (ties on index); a piece that touches two groups joins them at its own
      // depth, the shallower group's peak passing there (a group's peak is its root). role[i]: +1 a peak, -1 per pass, 0 none; a peak passing at its own depth adds nothing.
      // adj(i, j): the pieces' merge-tree neighbours. Scratch kept per thread (no allocation per step once grown)
      template <class Adj> static void LevelRoles(const int n, const double *d, const Adj &adj, int *role)
      {
         thread_local std::vector<int> ord, parent, passat;
         thread_local std::vector<unsigned char> onf, passed;
         ord.clear();
         for (int i = 0; i < n; i++)
         {
            role[i] = 0;
            if (d[i] > 0.0)
               ord.push_back(i);
         }
         const auto deeper = [d](const int a, const int b) { return d[a] != d[b] ? d[a] > d[b] : a < b; };
         std::sort(ord.begin(), ord.end(), deeper);
         parent.resize(n);
         passat.assign(n, -1);
         onf.assign(n, 0);
         passed.assign(n, 0);
         for (int i = 0; i < n; i++)
            parent[i] = i;
         const auto find = [&](int x) {
            while (parent[x] != x)
            {
               parent[x] = parent[parent[x]];
               x = parent[x];
            }
            return x;
         };
         for (const int x : ord)
         {
            onf[x] = 1;
            for (int y = 0; y < n; y++)
            {
               if (y == x || !onf[y] || !adj(x, y))
                  continue;
               const int rx = find(x), ry = find(y);
               if (rx == ry)
                  continue;
               int keep = rx, lose = ry;
               if (deeper(ry, rx))
                  std::swap(keep, lose);
               passed[lose] = 1;
               passat[lose] = x;
               parent[lose] = keep;
            }
         }
         for (const int i : ord)
         {
            if (passed[i] && d[passat[i]] == d[i])
               continue;
            if (!passed[i] && find(i) != i)
               continue;
            role[i]++;
            if (passed[i])
               role[passat[i]]--;
         }
      }
      // the pieces' merge-tree neighbours from their ids (RubberContact::PieceData's pair)
      static bool PieceAdj(const int ia, const RubberContact::PieceData &a, const int ib, const RubberContact::PieceData &b)
      {
         return a.nbA == ib || a.nbB == ib || b.nbA == ia || b.nbB == ia;
      }
      std::vector<int> gStart;   // patch_friction: each start patch's group (CidGroups)
      // contact identity 2b-3: group G's memory from its contact e (matched at the last event, ContactList::Match): the stretch, the rolling and twist angles, the stiffnesses
      // they were stored at (ks, krs, kws: plan 2.4's memory rule onto the group's start stiffness, in the block) and the friction_edge record. While the item touches; none before
      static void CidMemory(const Item &it, const ContactList::Entry &e, FG &G)
      {
         G.touching = it.touching;
         G.xi = it.touching ? e.xi : V3();
         G.ra = it.touching ? e.ra : RubberContact::RollAngle();
         G.sm = it.touching ? e.sm : RubberContact::SlipMem();
         G.ks = it.touching ? e.kt : 0.0;
         G.krs = it.touching ? e.kr : 0.0;
         G.kws = it.touching ? e.kw : 0.0;
         G.trFound = it.touching ? 1 : -2;
      }
      // a friction group's start stiffness as its step takes it (plan 2.4's split shares, k0p): the law's at its start depth; a ring node's line grip (R5) for the shear
      static void GroupStartK(const Item &L, FG &G)
      {
         G.k0p = L.KtP(G.P.p0);
         G.kr0p = L.KrP(G.P.p0);
         G.kw0p = L.KtwP(G.P.p0);
         if (G.ktW0 > 0.0 || G.ktW1 > 0.0)   // ring contact (R5): a ring node's start stiffness, the line grip (as the shear block's k0)
            G.k0p = L.ktPerA / 8.0 * (G.ktW0 > 0.0 ? G.ktW0 : G.ktW1);
      }
      // contact identity 2b-3: per item, the last Eval's contact groups' end memory (each group's contact c, its end stretch and angles, the end stiffness they are stored at,
      // its friction_edge record), the Eval that wrote it (evalSerial) and its counts (groups, patches in two contacts, pressed patches in none and the deepest, m): ContactListAccept
      // writes the accepted Eval's into Item::cl before the match
      struct CidEnd
      {
         int c = 0;
         V3 xi;
         RubberContact::RollAngle ra;
         double kt = 0.0, kr = 0.0, kw = 0.0;
         RubberContact::SlipMem sm;
      };
      struct CidStat
      {
         long long ev = -1;
         int g = 0, two = 0, none = 0;
         double noneD = 0.0;
         int born = 0, noGroup = 0, noGroupMid = 0, bornMiss = 0, bornShare = 0;   // (2b-3b: born groups, pressed patches in no group, born pieces with no node, born-contact shares)
         bool first = false;                                         // (2b-3b: the Eval ran on an empty list, a first touch)
      };
      std::vector<std::vector<CidEnd>> cidEnd;
      std::vector<std::vector<ContactList::Entry>> cidBornE;   // contact identity 2b-3b: per item, the last Eval's born groups' entries (CidBornEntry, their end memory) for the match
      std::vector<CidStat> cidSt;

      bool Eval(double h, const double *xv, double *Res, const Jac J, bool useCache)
      {
         PhaseScope ps(phEvalRest);
         EpScope eps(epEvalPre, 0);   // (VPX_EVAL_PROF: Eval's sections below are laps in this scope)
         if (EvProfOn())
         {
            EP().evals++;
            if (J)
               EP().evalsJ++;
         }
         evalCount++;
         touchStats.solveEvals++;
         books.evals++;
         // StepListDesign 8.1 (pr): the last Eval's reads stand where nothing a read takes has changed (rdSer) and the move and step are the same bit for bit: each item it
         // read is taken from h1e / hme (reuseOf: that Eval's serial; -1 none)
         const long long reuseOf = evKeyOk && evKeyRd == rdSer && evN == nUnk && evH == h && std::memcmp((const double *)evX, xv, sizeof(double) * (size_t)nUnk) == 0 ? evalSerial : -1;
         evKeyOk = false;
         evKeyRd = rdSer;
         evalSerial++;   // (reads piece 1: the reads of this Eval, and its move, for Accept)
         const long long setFail0 = RubberContact::SetFailures();   // (soft_sink: a failed set solve in this Eval's reads fails it, below)
         evN = nUnk;
         evH = h;
         std::memcpy((double *)evX, xv, sizeof(double) * (size_t)nUnk);
         struct EcEval   // VPX_EVAL_COST (diagnostic): this Eval's wall time, before the item loop and after it (the parts' own Eval apart); read only by the cost row
         {
            const bool on = EvalCostOn();
            std::chrono::steady_clock::time_point t0, tL0, tL1;
            bool l0 = false, l1 = false;
            EcEval()
            {
               if (!on)
                  return;
               t0 = std::chrono::steady_clock::now();
               EvalCost &c = ECost();
               c.curTouch = c.curOff = c.curFar = 0;
            }
            void LoopStart() { if (on) { tL0 = std::chrono::steady_clock::now(); l0 = true; } }
            void LoopEnd() { if (on) { tL1 = std::chrono::steady_clock::now(); l1 = true; } }
            ~EcEval()
            {
               if (!on)
                  return;
               const auto t1 = std::chrono::steady_clock::now();
               EvalCost &c = ECost();
               c.evals++;
               c.evalUs += EcUs(t0, t1);
               c.reads += 2 + (l0 ? 1 : 0) + (l1 ? 1 : 0);
               if (l0)
                  c.preUs += EcUs(t0, tL0);
               if (l1)
                  c.postUs += EcUs(tL1, t1);   // (the parts' own Eval is booked apart and taken out below)
               c.lastTouch = c.curTouch;
               c.lastOff = c.curOff;
               c.lastFar = c.curFar;
            }
         } ecEval;
         if (RoundTraceOn())
            probeTrace.clear();
         const int nU = nUnk;
         V3 *const F = evF, *const M = evM, *const dc = evDc, *const dw = evDw, *const wm = evWm;
         Ball *const b1 = evB1, *const bm = evBm;
         double posScale = 0.1;
         for (int i = 0; i < nb; i++)
         {
            dc[i] = ball[i].held ? ball[i].Given(h) : V3(xv[6 * i], xv[6 * i + 1], xv[6 * i + 2]);   // (a held ball: its given move, spin 0)
            dw[i] = ball[i].held ? V3() : V3(xv[6 * i + 3], xv[6 * i + 4], xv[6 * i + 5]);
            wm[i] = ball[i].w + dw[i] * 0.5;
            b1[i] = bm[i] = ball[i];
            b1[i].c = ball[i].c + dc[i];
            bm[i].c = ball[i].c + dc[i] * 0.5;
            F[i] = ball[i].held ? V3() : set.g * ball[i].m + ball[i].fExt;   // (a held ball: no gravity; F gathers the contacts' forces on it)
            M[i] = V3();
            posScale = std::max(posScale, std::fabs(ball[i].c.x) + std::fabs(ball[i].c.y) + std::fabs(ball[i].c.z));
         }
         const bool impOn = ImpOn();   // (test tooling: the forces by source, read only)
         if (impOn)
         {
            for (std::vector<V3> *const v : { &impG, &impX, &impFld, &impForm, &impBrake })
               v->assign((size_t)nb, V3());
            impIt.assign(4 * (size_t)ni, V3());
            impPF.assign((size_t)np * nb, V3());
            impPM.assign((size_t)np * nb, V3());
            for (int i = 0; i < nb; i++)
            {
               impG[i] = set.g * ball[i].m;
               impX[i] = ball[i].fExt;
            }
         }
         if (J)
            for (int r = 0; r < nU; r++)
               for (int c = 0; c < nU; c++)
                  J[r][c] = 0.0;
         const double noiseD = 16.0 * 2.220446049250313e-16 * posScale;
         if (carried)
         {
            SetTrials(xv);
            for (int c = 0; c < nCoord; c++)
               qF[c] = 0.0;
            for (int p = 0; p < np; p++)
               loadF[p] = V3();
            for (int u = 0; J && u < np * 3 * jStride; u++)
               loadDF[u] = 0.0;
            for (int p = 0; anyMassless && p < np; p++)
            {
               mlWork[p] = 0.0;
               for (int u = 0; J && u < nU; u++)
                  mlWg[(size_t)p * jStride + u] = 0.0;
            }
         }
         driveW = 0.0;
         for (int i = 0; i < nb; i++)
            driveW += ball[i].fExt.Dot(dc[i]);
         // the place-dependent forces (BallForce): read at the midpoint, a drive as fExt is (its work the midpoint force times the move); its slope in the Jacobian
         for (int i = 0; nbf > 0 && i < nb; i++)
            if (ball[i].forceScale != 0.0)
            {
               M3 sf;
               const V3 f = BallForceAt(ball[i], bm[i].c, J ? &sf : nullptr);
               F[i] = F[i] + f;
               driveW += f.Dot(dc[i]);
               if (impOn)
                  impX[i] = impX[i] + f;   // (test tooling: booked with fExt, the held drive it replaces)
               if (J)
                  AddBlock(J, 6 * i, 6 * i, sf, -0.5 * h);   // (R = inertia - F h; the midpoint moves half as far as the end)
            }
         // the spin brake: on the mid-step spin across its axis, so it can only take energy, and that energy is what Accept books
         for (int i = 0; i < nb; i++)
            if (ball[i].brakeRate > 0.0)
            {
               const double c = ball[i].brakeRate * ball[i].I();
               M[i] = M[i] - (wm[i] - ball[i].brakeAxis * wm[i].Dot(ball[i].brakeAxis)) * c;
               if (J)
                  AddBlock(J, 6 * i + 3, 6 * i + 3, M3::Tangent(ball[i].brakeAxis), 0.5 * h * c);   // (the mid-step spin moves half as far as the end)
            }
         if (impOn)
            for (int i = 0; i < nb; i++)
            {
               impBrake[i] = M[i];    // (M starts at zero: the brake is its only term so far)
               impFld[i] = F[i];      // (the fields' and the pair form's: by the change they make to F)
            }
         // the fields' stored energy: its discrete gradient over the ball's move (Gonzalez), so the work it does is the exact difference at any step length
         for (int i = 0; nf > 0 && i < nb; i++)
            if (ball[i].fieldScale != 0.0)
            {
               V3 gf;
               M3 hf;
               const double e1 = FieldEnergy(b1[i]);
               FieldEnergy(bm[i], &gf, J ? &hf : nullptr);
               const double gm[3] = { gf.x, gf.y, gf.z }, dq[3] = { dc[i].x, dc[i].y, dc[i].z }, iM[3] = { 1.0 / ball[i].m, 1.0 / ball[i].m, 1.0 / ball[i].m };
               double gd[3];
               Gonzalez(gm, e1 - fieldE0[i], 16.0 * 2.220446049250313e-16 * std::fabs(e1) + gf.Length() * noiseD, dq, iM, 3, set.gonzalezMass, gd);
               F[i] = F[i] - V3(gd[0], gd[1], gd[2]);
               if (J)
                  AddBlock(J, 6 * i, 6 * i, hf, 0.5 * h);   // (the midpoint moves half as far as the end)
            }
         if (impOn)
            for (int i = 0; i < nb; i++)
            {
               impFld[i] = F[i] - impFld[i];
               impForm[i] = F[i];
            }
         // the pair form: each term's discrete gradient over the move (Gonzalez), so its work is the exact change of -g q. Its Jacobian (set.formReach, PairFormDesign 3b):
         // the force on the term's balls is g gd(x), x = the move dq (3, or 6 for a pair), gd = Gonzalez(gm, q1 - q0, ...) with gm = grad q at the midpoint c0 + x / 2 and
         // q1 = q(c0 + x). So d gm / dx = H(cm) / 2 (H: PairForm::Curv, the term's Hessian) and d (q1 - q0) / dx = grad q(c1); Gonzalez gives d gd / dx from them (its
         // comment). The residual row is inertia - F h, so the term adds -h g d gd / dx into its balls' rows and columns, the cross blocks of a pair included
         for (int t = 0; t < nform; t++)
         {
            const PairForm::Term &T = form[t];
            const bool two = T.b >= 0;
            const double c0a[3] = { ball[T.a].c.x, ball[T.a].c.y, ball[T.a].c.z }, c1a[3] = { b1[T.a].c.x, b1[T.a].c.y, b1[T.a].c.z }, cma[3] = { bm[T.a].c.x, bm[T.a].c.y, bm[T.a].c.z };
            double c0b[3] = { 0, 0, 0 }, c1b[3] = { 0, 0, 0 }, cmb[3] = { 0, 0, 0 };
            if (two)
            {
               c0b[0] = ball[T.b].c.x, c0b[1] = ball[T.b].c.y, c0b[2] = ball[T.b].c.z;
               c1b[0] = b1[T.b].c.x, c1b[1] = b1[T.b].c.y, c1b[2] = b1[T.b].c.z;
               cmb[0] = bm[T.b].c.x, cmb[1] = bm[T.b].c.y, cmb[2] = bm[T.b].c.z;
            }
            double gm[6] = { 0, 0, 0, 0, 0, 0 };
            const double q0 = PairForm::Q(T, c0a, two ? c0b : nullptr), q1 = PairForm::Q(T, c1a, two ? c1b : nullptr);
            PairForm::Q(T, cma, two ? cmb : nullptr, gm, gm + 3);
            const double dq[6] = { dc[T.a].x, dc[T.a].y, dc[T.a].z, two ? dc[T.b].x : 0.0, two ? dc[T.b].y : 0.0, two ? dc[T.b].z : 0.0 };
            const double iM[6] = { ball[T.a].InvM(), ball[T.a].InvM(), ball[T.a].InvM(), two ? ball[T.b].InvM() : 0.0, two ? ball[T.b].InvM() : 0.0, two ? ball[T.b].InvM() : 0.0 };
            double gd[6];
            const int nq = two ? 6 : 3;
            if (J && set.formReach)
            {
               double g1[6] = { 0, 0, 0, 0, 0, 0 }, dgm[36], dgd[36];
               PairForm::Q(T, c1a, two ? c1b : nullptr, g1, g1 + 3);
               PairForm::Curv(T, cma, two ? cmb : nullptr, dgm);
               for (int a = 0; a < nq * nq; a++)
                  dgm[a] *= 0.5;   // (the midpoint moves half as far as the end)
               Gonzalez(gm, q1 - q0, 16.0 * 2.220446049250313e-16 * std::fabs(q1) + noiseD, dq, iM, nq, set.gonzalezMass, gd, nullptr, dgm, g1, dgd);
               for (int a = 0; a < nq; a++)
                  for (int c = 0; c < nq; c++)
                     J[6 * (a < 3 ? T.a : T.b) + a % 3][6 * (c < 3 ? T.a : T.b) + c % 3] -= h * T.g * dgd[a * nq + c];
            }
            else
               Gonzalez(gm, q1 - q0, 16.0 * 2.220446049250313e-16 * std::fabs(q1) + noiseD, dq, iM, nq, set.gonzalezMass, gd);
            F[T.a] = F[T.a] + V3(gd[0], gd[1], gd[2]) * T.g;
            if (two)
               F[T.b] = F[T.b] + V3(gd[3], gd[4], gd[5]) * T.g;
         }
         if (impOn)
            for (int i = 0; i < nb; i++)
               impForm[i] = F[i] - impForm[i];

         ecEval.LoopStart();
         for (int k = 0; k < ni; k++)
         {
            struct EcItem   // VPX_EVAL_COST (diagnostic): this item's body, by kind at its end (out of reach / probed, not touching / touching, with or without the Jacobian)
            {
               const bool on;
               const bool isFar, jac;
               const ItemEnd &e;
               std::chrono::steady_clock::time_point t0;
               EcItem(const bool far_, const bool jac_, const ItemEnd &e_) : on(EvalCostOn()), isFar(far_), jac(jac_), e(e_)
               {
                  if (on)
                     t0 = std::chrono::steady_clock::now();
               }
               ~EcItem()
               {
                  if (!on)
                     return;
                  EvalCost &c = ECost();
                  const double us = EcUs(t0, std::chrono::steady_clock::now()) - c.ovRegion;
                  c.regions++;
                  c.reads += 2;
                  if (isFar)
                  {
                     c.nFar++;
                     c.curFar++;
                     c.farUs += us;
                  }
                  else if (e.active)
                  {
                     c.curTouch++;
                     (jac ? c.nTouchJ : c.nTouch)++;
                     (jac ? c.touchJUs : c.touchUs) += us;
                  }
                  else
                  {
                     c.nOff++;
                     c.curOff++;
                     c.offUs += us;
                  }
               }
            } ecItem(farNow[k] != 0, J ? true : false, ie[k]);
            const Item &it = item[k];
            EpLap(epItemHead, it.b >= 0 ? 3 : (shape[it.s] != nullptr && shape[it.s]->part >= 0) ? 2 : 1);   // (VPX_EVAL_PROF: this item's kind)
            // impOn: this contact's force and torque on its balls, by the change it makes to F and M (taken on every way out of the loop's body)
            struct ImpItem
            {
               const V3 *F, *M;
               V3 *o;
               int a, b;
               V3 f0a, m0a, f0b, m0b;
               ImpItem(const V3 *F_, const V3 *M_, V3 *o_, const int a_, const int b_) : F(F_), M(M_), o(o_), a(a_), b(b_)
               {
                  if (o == nullptr)
                     return;
                  f0a = F[a];
                  m0a = M[a];
                  if (b >= 0)
                  {
                     f0b = F[b];
                     m0b = M[b];
                  }
               }
               ~ImpItem()
               {
                  if (o == nullptr)
                     return;
                  o[0] = F[a] - f0a;
                  o[1] = M[a] - m0a;
                  o[2] = b >= 0 ? F[b] - f0b : V3();
                  o[3] = b >= 0 ? M[b] - m0b : V3();
               }
            } impItem(F, M, impOn ? &impIt[4 * (size_t)k] : nullptr, it.a, it.b);
            const Item &L = law[k];
            ItemEnd &e = ie[k];
            e.ut2 = e.ftTr = e.lim = 0.0;   // (diagnostics: this Eval's own)
            if (J)
            {
               szRec[k].on = false;   // (stick_zone_trial: written below for a sliding patch)
               if (set.frictionEdge)   // (friction_edge: each group's linear model, written below)
                  for (int g = 0; g < kEG; g++)
                     edg[(size_t)k * kEG + g].on = false;
            }
            if (farNow[k])
            {
               e = ItemEnd();
               e.active = false;
               e.d0 = d0s[k];
               e.d1 = -1.0;
               if (EvProfOn())
                  EP().itFar++;
               continue;
            }
            e = ItemEnd();
            EpLap(epProbe);
            Hit &h1w = h1e[k], &hmw = hme[k];   // (pr: the item's reads, in place; read again unless the last Eval read them at this same move)
            if (useCache && L.cL > 0.0)
            {
               if (CarryCheckOn() && std::memcmp((const double *)icX, xv, sizeof(double) * (size_t)nUnk) != 0)
                  pieceStats.staleCache++;
               h1w = h1c[k];
               hmw = hmc[k];
               eRd[k] = evalSerial;
               pieceStats.evRead++;
            }
            else if (reuseOf >= 0 && eRd[k] == reuseOf)
            {
               eRd[k] = evalSerial;
               pieceStats.evReuse++;
               if (CarryCheckOn())   // (VPX_CARRY_CHECK: read again into scratch and compared)
               {
                  thread_local Hit c1, cm;
                  c1 = kNone;
                  cm = kNone;
                  ProbeMove(it, b1, bm, c1, cm);
                  pieceStats.reuseChk++;
                  const char *const d1 = HeldDiff(c1, h1w, true), *const dm = d1 != nullptr ? d1 : HeldDiff(cm, hmw, true);
                  if (dm != nullptr)
                  {
                     if (pieceStats.reuseBad++ == 0)   // (the first: its field, end or mid, item and shape)
                        PLOGW << "eval reuse check: a reused read differs from a fresh one at '" << dm << "' (" << (d1 != nullptr ? "end" : "mid") << " read, item " << k
                              << ", ball " << it.a << ", other ball " << it.b << ", shape " << it.s << ", part " << (it.b < 0 && shape[it.s] != nullptr ? shape[it.s]->part : -1) << ")";
                  }
               }
            }
            else
            {
               h1w = kNone;   // (no read yet: operator= writes the scalars and the zero counts, no temporary built)
               hmw = kNone;
               ProbeMove(it, b1, bm, h1w, hmw);
               eRd[k] = evalSerial;
               pieceStats.evRead++;
               if (CarryCheckOn())   // (fin B3, VPX_CARRY_CHECK: the in-place read against the read before pr: a new Hit, no held piece skipped; every field bit for bit)
               {
                  Hit f1, fm;
                  RubberContact::g_heldSkipOff = true;
                  ProbeMove(it, b1, bm, f1, fm);
                  RubberContact::g_heldSkipOff = false;
                  pieceStats.evFreshChk++;
                  const char *const d1 = HeldDiff(f1, h1w, true), *const dm = d1 != nullptr ? d1 : HeldDiff(fm, hmw, true);
                  if (dm != nullptr && pieceStats.evFreshBad++ == 0)
                     PLOGW << "eval fresh check: an in-place read differs from a new Hit's at '" << dm << "' (" << (d1 != nullptr ? "end" : "mid") << " read, item " << k << ", ball "
                           << it.a << ", other ball " << it.b << ", shape " << it.s << ", part " << (it.b < 0 && shape[it.s] != nullptr ? shape[it.s]->part : -1) << ")";
               }
            }
            const Hit &h1 = h1w, &hm = hmw;
            {   // reads piece 1: the written result, this Eval's own end read (Accept takes it if this Eval is the accepted one). A part contact on its cycle list: the
                // list's read (reads piece 2: its unlisted pieces are outside the cycle's reach, KeepDesign 4.2)
               const char why = rdKind[k];
               wEv[k] = evalSerial;
               rdWhy[k] = why;
               if (why == ReadStats::kOk)
               {
                  hW[k] = h1;
               }
            }
            EpLap(epOpen);
            const double d0 = d0s[k], d1 = h1.delta, dm = hm.delta;
            e.d0 = d0;
            e.d1 = d1;
            e.n1 = h1.n;
            for (int j = 0; set.slowTouch && j < h1.nc; j++)   // (the same columns, same order, as the start probe's hp.c that TouchPred's cc / cn index: each shape writes a fixed list)
               e.cn1[j] = h1.c[j].V().Dot(h1.n);
            if (d0 <= 0.0 && d1 <= 0.0 && dm <= 0.0)
            {
               if (clampDump && it.b < 0 && hm.nc > 0)   // VPX_GROUP_CLAMP_TRACE: a carried surface's contact that is off at this Eval
               {
                  char ln[200];
                  snprintf(ln, sizeof ln, "  c k %d ball %d part %d %s off d0 %.5g dm %.5g d1 %.5g um\n", k, it.a, shape[it.s] != nullptr ? shape[it.s]->part : -1, shape[it.s] != nullptr ? shape[it.s]->Name().c_str() : "-", d0 * 1e6, dm * 1e6,
                           d1 * 1e6);
                  clampCon += ln;
               }
               if (EvProfOn())
                  EP().itOff++;
               continue;
            }
            e.active = true;
            EpLap(epSetup);
            if (EvProfOn())
            {
               EP().itTouch++;
               EP().itTouchK[EP().kind & 3]++;
            }
            const bool pr = it.b >= 0;
            const int na = pr ? 6 : 3;
            const int nq = pr ? 0 : hm.nc;   // a carried surface's columns
            const int qc0 = nq > 0 ? coordOff[shape[it.s]->part] : 0;
            const V3 &nm = hm.n;
            // [Contact] the elastic seam (multi-contact piece 1): the elastic force, its gradients and its slope come from the law's Item::Elastic; here only the move's
            // coordinates (ball a's centre, then ball b's, or the columns' coordinates) and their inverse masses
            double gm[kGradMax], dq[kGradMax], iM[kGradMax], gd[kGradMax];
            const Ball &A = ball[it.a];
            dq[0] = dc[it.a].x; dq[1] = dc[it.a].y; dq[2] = dc[it.a].z;
            iM[0] = iM[1] = iM[2] = 1.0 / A.m;
            if (pr)
            {
               dq[3] = dc[it.b].x; dq[4] = dc[it.b].y; dq[5] = dc[it.b].z;
               iM[3] = iM[4] = iM[5] = ball[it.b].InvM();   // (a held ball takes none of the correction: infinite mass)
            }
            for (int j = 0; j < nq; j++)
            {
               const int cj = qc0 + hm.c[j].coord;
               dq[3 + j] = qEnd[cj];
               iM[3 + j] = cUnk[cj] >= 0 ? ci[cj].invM : 0.0;   // (a move given to it takes none of the correction: only the unknowns do)
            }
            const Hit &h0 = h0s[k];
            EpLap(epElastic);
            const Item::ElasticEnd el = L.Elastic(h0, h1, hm, d0, dq, iM, na, nq, noiseD, set, clampDump, J ? true : false, gm, gd);
            const bool cf0U = el.cf0U;
            const double dd = el.dd, fe = el.fe;
            EpLap(epDamp);
            // [Contact] damping_integral (di): each damping by its integrated form over the step; cDs its exact slope d(c (d1 - d0))/d d1 (Hunt-Crossley without a bend: its
            // chord's, 1.5 alpha (fe + kc dd), taken in the slope below: hcChord). 0: the committed forms (KK by KKStepMid, the loss tangent and the bend factor at dm)
            const bool di = set.dampingIntegral;
            double cD, kkJac = 0.0, cDs = 0.0;
            const bool hcChord = false;   // (the law's DampingP gives Hunt-Crossley's chord slope 1.5 alpha (fe + kc dd) in cDs)
            if (di)
               L.DampingP(el.P, fe, el.kc, cD, cDs);   // the law's integrated damping on the step's path (contactlaw.h)
            else if (L.gammaKK > 0.0)
            {
               cD = L.KKStepMid(d0, d1, dm, kkJac);
               if (dm > 0.0 && L.normalLoss && L.tanDelta > 0.0)
                  cD += L.tanDelta * std::sqrt(1.5 * L.F(dm) * L.mRed / dm);
            }
            else
               cD = L.DampC(dm, fe);
            // [Contact] damping_integral: the patch of the step's mean elastic force fe (F(dE) = fe), aE, and its slope daE/dfe: the twist limit takes it (no cusp where a
            // contact arrives or leaves within the step: fe and N are step means); [Contact] rolling_patch: rolling resistance takes it too
            const bool rpP = set.rollingPatch;
            double aE = 0.0, dadfE = 0.0;
            if (di || rpP)
               L.PatchOfForce(fe, aE, dadfE);
            const double fd = cD * dd / h;
            const double N = std::max(0.0, fe + fd);   // a contact pushes, it cannot pull (Hertz, no adhesion)
            e.normalLoss = (N - fe) * dd;              // (cD dd^2 / h while it pushes; all the spring's release once damping would make it pull)
            EpLap(epPatch);
            // The per-patch friction (piece 2b-1; plan runs/2026-11-22-per-peak 2.1, 2.4, 2.5b): a static mesh's or tube's friction, damping, rolling and twist per friction group
            // (CidGroups: each contact's own patches), each with its own normal, depths, load fe + fd and memory (CidMemory). One group: today's inputs,
            // the same arithmetic: the block below runs once per group and keeps its results in fgS for the slope. The push (gd N) stays the merged contact's. Not in this build:
            // the B-lin stiffness average (a group's stiffness is PatchMeans on its own one depth), ridge arrival, turn terms
            // P3b piece 2 (runs/2026-11-23-targets-patch peak3.py): also a surface its part translates along one column (no spin, W = 0: SlideMesh), its patch geometry in the
            // mesh's rest frame, so the groups' centres are taken there (Shape::RestCentre: start, end and middle at the part's move qEnd, qMid; the probes' own shifts)
            const bool slideCol = nq == 1 && hm.c[0].w[0] == 0.0 && hm.c[0].w[1] == 0.0 && hm.c[0].w[2] == 0.0;
            // P3 (runs/2026-11-23-hinge-patch q0..q4; wireplan 3a): also a hinge side read as bars and joints (one rotating column), keyed on the hinge read itself: its shape has
            // a body frame (RestCentre: only a hinge side today), so a rotating part that someday writes patches in another frame (a bat, a disc) does not take this path unnoticed
            // (turnplan 4); its patches and their geometry in the body frame (ProbeTable); one group: today's arithmetic
            // brief_batcid: the same for a part whose one SOLVED column turns and whose other columns are GIVEN (no unknown, no spin: the bat's pivot, CoordInfo.given): a
            // contact's slip is the ball's surface point speed less the part's at that point over EVERY column (a given one's point speed its V, no spin); only the solved column
            // is a Newton unknown (cUnk). oneTurn: column 0 is the turning one, each group's own point speed on it (GF.Vg), the given columns' V the same at every point
            bool restGiven = nq >= 2;
            for (int j = 1; restGiven && j < nq; j++)
            {
               const V3 Wj = hm.c[j].W();
               restGiven = cUnk[qc0 + hm.c[j].coord] < 0 && Wj.x == 0.0 && Wj.y == 0.0 && Wj.z == 0.0;
            }
            V3 rcBody;
            const bool hingeCol = (nq == 1 || (restGiven && (hm.c[0].w[0] != 0.0 || hm.c[0].w[1] != 0.0 || hm.c[0].w[2] != 0.0)))
                                  && !slideCol && shape[it.s] != nullptr && shape[it.s]->RestCentre(A.c, nullptr, rcBody);
            const bool oneTurn = nq == 1 || hingeCol;   // (one column with its own per-group point speed: column 0)
            const bool pfPath = !pr && (nq == 0 || slideCol || hingeCol) && (h0.npat > 0 || h1.npat > 0);
            // contact identity 2b-3 (ContactIdentityDesign 5.4; brief_cidp2b3): a fixed static surface with contacts (Item::cl, formed and matched at events) takes each contact as
            // its own friction group (CidGroups: the patches holding its surfaces, filled by FillGroup; its load on its own path, GroupLoad; its memory
            // on the contact, CidMemory), one contact too. 2b-3b: a pressed patch in no contact is in a
            // born group (CidGroups), its stretch from zero; an item whose reads carry pressed nodes (a surface read by its features: it forms contacts at events) with an empty
            // list (a first touch) takes this path too, its patches all born. A surface whose reads carry no nodes forms no contacts: the one-group fill.
            // part_contacts (brief_slides): a surface its part translates along one column (slideCol) the same, its groups' centres in its rest frame (below) and each group's
            // column speed its own (GF.Vg: the column's point speed, no spin); a hinge side turning on its one column (hingeCol, brief_hinges2) the same, its centres in its body frame
            // and each group's normal slope on the column by SetTurn's one rule (the read's frame as data, Hit::fOn)
            const bool cidF = (!it.cl.empty() || h0.nn > 0 || h1.nn > 0 || hm.nn > 0) && !pr && (nq == 0 || slideCol || hingeCol);
            V3 fc0 = A.c, fc1 = b1[it.a].c, fcm = bm[it.a].c;   // (a static surface: the world centres)
            if ((pfPath || cidF) && nq > 0)
            {
               const Shape *const shR = shape[it.s];
               const int pR = shR->part;
               if (!shR->RestCentre(A.c, nullptr, fc0) || !shR->RestCentre(b1[it.a].c, (const double *)qEnd + coordOff[pR], fc1)
                   || !shR->RestCentre(bm[it.a].c, (const double *)qMid + coordOff[pR], fcm))
               {
                  fc0 = A.c;   // (no rest frame: world, as before; no part writes patches without one today)
                  fc1 = b1[it.a].c;
                  fcm = bm[it.a].c;
               }
            }
            // compact_contact: its held read (one flat region, read by its plane) writes its pressed node, so it is a contact on the list as any other (cidF): its memory is its
            // entry's (CidMemory, cidEnd); a read with no nodes forms no contacts and takes the one-group fill, its memory the item's one stretch
            const int ngF = cidF ? CidGroups(it, h0, h1, hm, fc0, fc1, fcm, Rec(k).links, A.R) : 0;
            const bool multiF = ngF > 1 || cidF;   // (contact identity: each contact's own group values, however many)
            const int ngLoop = multiF ? ngF : 1;
            if (fgS.empty())
               fgS.resize(1);
            if (hingeCol && pfPath)   // P3 code 2 counters (always on)
            {
               static std::atomic<long long> nHingePf { 0 }, nHingeMulti { 0 };
               PfCount(nHingePf, 1, "hinge contacts on the per-patch path (per Eval)", pfMs);
               PfCount(nHingeMulti, multiF ? 1 : 0, "hinge Evals with 2 or more friction groups", pfMs);
            }
            if (!multiF)
            {
               FG &G = fgS[0];
               G = FG();
               G.n = nm;
               G.nD = h1.n * h1.grad;   // (the end depth d1's gradient direction n1 grad1, -d d1/dc: the friction's d1 slopes read it, ModelStandards 3e; was the mid normal)
               G.d0 = d0;
               G.d1 = d1;
               G.dm = dm;
               G.P = el.P;
               G.fe = fe;
               G.fd = fd;
               G.N = N;
               G.aE = aE;
               G.dadfE = dadfE;
               G.touching = it.touching;
               G.xi = it.xi;
               G.ra = it.ra;
               G.sm = it.touching ? it.sm : RubberContact::SlipMem();
               // the turning term: the one group's normal is the middle probe's nm; its slope over the unknowns (a ball pair: n = (cA - cB) / L, (I - n n^T) / L on A's centre,
               // its negative on B's; Hit::nh: the probe's own; a static surface or a translating part's (nq 0, or SlideMesh on the per-patch path): the probe's merge rule, the
               // level form's peaks and passes (2 or more peaks), its one peak (r, t), else its one pressed patch's geometry). Not formed (turnOn off): any other part (to-do 62)
               double tD[3][3] = {};
               if (pr)
               {
                  PieceDn(nm, V3(), hm.curvDist, tD);
                  for (int i = 0; i < 3; i++)
                     for (int j = 0; j < 3; j++)
                     {
                        G.tn[i][j] = tD[i][j];
                        G.tn[i][3 + j] = -tD[i][j];
                     }
                  G.tOn = hm.curvDist > 0.0;
               }
               else if (hm.nh == na + nq)
               {
                  for (int i = 0; i < 3; i++)
                     for (int j = 0; j < na + nq; j++)
                        G.tn[i][j] = hm.tn[i][j];
                  G.tOn = true;
               }
               else if (nq == 0 || (pfPath && slideCol && hm.npat > 0))
               {
                  bool ownPk = false;
                  for (int t = 0; t < hm.np; t++)
                     ownPk = ownPk || hm.pk[t].own >= 0;
                  if (hm.np >= 2 && ownPk)   // brief_turnfix 3: a ring peak's normal from its own Hessian: the merged depth's H = (M - 1.5 D^0.5 g g^T) / D^1.5 (PeakHessian, its
                  {                          // own M for a ring peak), then as NormalSlope: dn = -(I - n n^T) H / |g|; never PieceDn's plane reading
                     const double gmv[3] = { -nm.x * hm.grad, -nm.y * hm.grad, -nm.z * hm.grad }, nv[3] = { nm.x, nm.y, nm.z };
                     double H[3][3];
                     if (hm.grad > 0.0 && PeakHessian(hm.pk, hm.np, gmv, H))
                     {
                        for (int i = 0; i < 3; i++)
                           for (int j = 0; j < 3; j++)
                           {
                              const double nd = nv[0] * H[0][j] + nv[1] * H[1][j] + nv[2] * H[2][j];
                              tD[i][j] = -(H[i][j] - nv[i] * nd) / hm.grad;
                           }
                        SetTurn(G, tD, hm, 0.5);
                     }
                  }
                  else if (hm.np >= 2)
                  {
                     double S[3][3] = {}, Dk[3][3];
                     V3 g;
                     for (int t = 0; t < hm.np; t++)
                     {
                        const RubberContact::PeakTerm &T = hm.pk[t];
                        PieceDn(T.n, T.t, T.r, Dk);
                        MergeDnAdd(T.s, T.d, 1.0, T.n, Dk, S);
                        const double dd = std::max(T.d, 0.0);
                        g = g + T.n * (T.s * dd * std::sqrt(dd));
                     }
                     const double gl = g.Length();
                     if (gl > 0.0)
                     {
                        MergeDnEnd(nm, gl, S, tD);
                        SetTurn(G, tD, hm, 0.5);
                     }
                  }
                  else if (hm.one.s > 0.0 && hm.one.own < 0)   // (a ring one peak: the nh 3 path above, OwnHessHit)
                  {
                     PieceDn(hm.one.n, hm.one.t, hm.one.r, tD);
                     SetTurn(G, tD, hm, 0.5);
                  }
                  else if (hm.npat > 0)
                  {
                     int top = -1;
                     for (int p = 0; p < hm.npat; p++)
                        if (hm.pat[p].d > 0.0 && (top < 0 || hm.pat[p].d > hm.pat[top].d))
                           top = p;
                     V3 ddT;
                     if (top >= 0 && PatchDnH(hm, hm.pat[top], fcm, tD, ddT))
                        SetTurn(G, tD, hm, 0.5);
                  }
               }
            }
            else
               for (int g = 0; g < ngF; g++)
               {
                  FG &Gg = fgS[g];
                  GroupLoad(L, h, Gg);
                  if (cidF && fgCon[(size_t)g] >= 0)
                     CidMemory(it, it.cl[(size_t)fgCon[(size_t)g]], Gg);
                  else if (cidF)
                     CidBorn(Gg);
               }
            if (pfPath && ngF > 0)   // plan 2.4's memory rule: each group's start stiffness (the patch rule from its stored ks to it runs in the block below; ks, krs, kws the
               for (int g = 0; g < ngLoop; g++)   // contact's own, CidMemory; a split's shares were taken at its event, ContactListAccept)
                  GroupStartK(L, fgS[g]);
            EpLap(epPush);
            F[it.a] = F[it.a] - V3(gd[0], gd[1], gd[2]) * N;   // the push (a massless part's contact: its spring is in the part's U*, only the damping here)
            if (pr)
               F[it.b] = F[it.b] - V3(gd[3], gd[4], gd[5]) * N;
            double accSlip = 0.0, accShear = 0.0, accRoll = 0.0, accTwist = 0.0;
            double qf[7];   // (a carried surface's coordinates: the push once, then each group's friction and moments, P3b piece 2)
            for (int j = 0; j < nq; j++)
               qf[j] = -gd[3 + j] * N;
            if (nq > 0)
               loadF[shape[it.s]->part] = loadF[shape[it.s]->part] + V3(gd[0], gd[1], gd[2]) * N;
            for (int gF = 0; gF < ngLoop; gF++)
            {
            EpLap(epTang);
            FG &GF = fgS[gF];
            GF.smEnd = RubberContact::SlipMem();   // (friction_edge: written below where the group has a shear spring)
            const V3 &nm = GF.n;
            const double dm = GF.dm, d0 = GF.d0, d1 = GF.d1, fe = GF.fe, fd = GF.fd, N = GF.N, aE = GF.aE, dadfE = GF.dadfE;
            if (multiF)
               e.slip = e.shearDamp = e.roll = e.twist = 0.0;

            // the contact point and the mid-step slip rate
            const double dmp = std::max(dm, 0.0);
            const V3 rA = nm * (-(A.R - 0.5 * dmp));
            const V3 rB = pr ? nm * (ball[it.b].R - 0.5 * dmp) : V3();
            // P3 (q2_power, q3_jac): several groups on a rotating column: each group's own point speed V_g = V_m + W x (x_g - x_m), x_m the column's point (the merged probe's
            // pb), x_g the group's (rA); its depth slope nD . V_g. One group, or no spin: V_m (bit for bit)
            GF.Vg = nq > 0 ? hm.c[0].V() : V3();
            if (multiF && oneTurn)
            {
               const V3 W = hm.c[0].W();
               if (W.x != 0.0 || W.y != 0.0 || W.z != 0.0)
               {
                  GF.Vg = GF.Vg + W.Cross(rA - hm.n * (-(A.R - 0.5 * std::max(hm.delta, 0.0))));
                  // brief_batcid3: d1 is the END depth, so its slope on the column is nD . (the part's point speed at the end centre c1): the end read's column speed at its own
                  // point (c1 + h1.n (-(R - d1+ / 2))) carried to c1 by W1 x (c1 - that point). Any point on the line through c1 along nD gives the same (nD . (W x nD) = 0); the
                  // middle point (Vg) is off by nD . (W x (c1 - cm - rA)): the ball's half-step move and rA's tilt from nD (batcid2)
                  GF.gm[3] = GF.nD.Dot(h1.c[0].V() - h1.c[0].W().Cross(h1.n * (-(A.R - 0.5 * std::max(h1.delta, 0.0)))));
                  GF.gmM[3] = GF.mD.Dot(GF.Vg);   // (soft_cut: dm's own; soft_cut 0 mD = nD)
               }
            }
            V3 u = dc[it.a] * (1.0 / h) + wm[it.a].Cross(rA);
            if (pr)
               u = u - (dc[it.b] * (1.0 / h) + wm[it.b].Cross(rB));
            for (int j = 0; j < nq; j++)
               u = u - (multiF && oneTurn && j == 0 ? GF.Vg : hm.c[j].V()) * (dq[3 + j] / h);   // (a given column: its V, no spin; dq its given move)
            const V3 ut = u - nm * u.Dot(nm);
            GF.un = u.Dot(nm);   // (the turning term's slope of ut: its normal part)
            // the shear spring: its stretch turned into the contact plane (length kept), the midpoint force, the Coulomb limit
            V3 xi0 = GF.touching ? GF.xi : V3();
            {
               const double l0 = xi0.Length();
               V3 xp = xi0 - nm * xi0.Dot(nm);
               const double lp = xp.Length();
               xi0 = lp > 1e-300 ? xp * (l0 / lp) : V3();
            }
            // the patch rule (contactlaw.h): a patch that grows holds the force, one that shrinks holds the stretch; the spring's fall is a loss.
            // [Contact] patch_path (pp): the step's spring kS and damper ct are their means over the depth path (u^0.5, u^0.25: Item::PatchMeans; kSp, ctSp their slopes in d1);
            // the stretch goes from k0 to kS by the rule here, and from kS to k1 after the move (below). 0: kS = k1 = Kt(d1), the damper from k1
            const bool pp = set.patchPath;
            Item::Pows pM, pS;
            if (pp)
               L.PatchMeansP(GF.P, pM, pS);
            const double ktU = pp ? L.KtU() : 0.0, ctU = pp ? L.ShearCU() : 0.0;   // Kt and its damper per u^0.5, u^0.25 (the contact's constants, Prep)
            double k0 = 0.0, k1 = 0.0;
            k0 = L.KtP(GF.P.p0);
            k1 = L.KtP(GF.P.p1);
            // ring contact (StaticSurfaceDesign 8 R5, option B): a ring node's patch (HitPatch::ktW, unset for every other patch) has the line law's grip Gs kt W in place of
            // the law's Kt(d) (Gs = ktPerA / 8, the law's own shear modulus): its start and end stiffness, the step's spring kS = k1 and its damper the span's shared by stiffness (lead F-a;
            // their slopes in the end depth kSp, ctSp 0: kt W moves with the span, not with the node's depth). The shared lines that read it: here, ct below, k0p (memory)
            const bool ringKt = GF.ktW0 > 0.0 || GF.ktW1 > 0.0;
            if (ringKt)
            {
               k0 = L.ktPerA / 8.0 * (GF.ktW0 > 0.0 ? GF.ktW0 : GF.ktW1);
               k1 = L.ktPerA / 8.0 * (GF.ktW1 > 0.0 ? GF.ktW1 : GF.ktW0);
            }
            double kS = ringKt ? k1 : pp ? ktU * pM.p05 : k1, kSp = !ringKt && pp ? ktU * pS.p05 : 0.0, ctSp = !ringKt && pp ? ctU * pS.p025 : 0.0;
            // a bend across in series (Item::ktb, a wire switch's bent wire): Kt is no power of u, so its mean over the path is by the quadrature or its integral (Item::MeanOver,
            // KtIntegral) and its slope by MeanSlope; the damper shearTan sqrt(kS mt) on that mean
            const bool bendT = pp && L.ktb > 0.0;
            if (bendT)
            {
               kS = Item::MeanOver(d0, d1, [&L](const double d) { return L.Kt(d); }, [&L](const double d) { return L.KtIntegral(d); });
               kSp = Item::MeanSlope(d0, d1, [&L](const double d) { return L.Kt(d); }, [&L](const double d) { return L.KtSlope(d); }, kS);
               ctSp = L.ShearCSlope(kS) * kSp;
            }
            GF.xiF = 1.0;   // (the factors the turned stretch takes below: the turning term's slope of its turn)
            if (GF.ks > 0.0 && k0 > GF.ks)   // plan 2.4's memory rule: from the stiffness it was stored at to k0 (grows: holds the force; shrinks: holds the stretch), a loss (booked below)
            {
               xi0 = xi0 * (GF.ks / k0);
               GF.xiF *= GF.ks / k0;
            }
            const double held = 0.5 * k0 * xi0.Dot(xi0);
            GF.heldS = held;
            if (kS > k0)
            {
               xi0 = xi0 * (k0 / kS);
               GF.xiF *= k0 / kS;
            }
            e.slip = held - 0.5 * kS * xi0.Dot(xi0);
            // the patch: the spring kS and the damper ct side by side, in series with the Coulomb slip. The trial force (no slip) is the spring's midpoint force and the
            // damper's; past mu N the patch slips along the trial and the spring's end stretch is the one that carries the limit force with the damper. The force is
            // continuous across stick and slip.
            V3 Ft, xi1, FsTr;
            double ct = 0.0, limS = 0.0, flTr = 0.0;
            bool slipping = false;
            struct
            {
               bool ringG = false;
               V3 kSpV, ctSpV;
            } ringSp;   // brief_ring2 S3: a ring node's kS = k1 = Gs ktW1 and ct = ShearC(K) k1 / K (K = Gs ktS1) moving with the end centre (their exact slopes; B-lin's form below)
            if (kS > 0.0)
            {
               const V3 xtr = xi0 + ut * h;
               // (ring contact, lead F-a: the span's damper ShearC(K), K = Gs ktS the span's total grip, shared by stiffness k1 / K, as the paper (E_ring_fric.py))
               ct = bendT ? L.ShearC(kS) : ringKt ? (GF.ktS1 > 0.0 ? L.ShearC(L.ktPerA / 8.0 * GF.ktS1) * k1 / (L.ktPerA / 8.0 * GF.ktS1) : L.ShearC(k1)) : pp ? ctU * pM.p025 : L.ShearC(k1);
               if (ringKt && !bendT && GF.ktW1 > 0.0 && (GF.ktWg1.Dot(GF.ktWg1) > 0.0 || GF.ktSg1.Dot(GF.ktSg1) > 0.0))
               {
                  const double Gs = L.ktPerA / 8.0;
                  const V3 dk1 = GF.ktWg1 * Gs;
                  ringSp.ringG = true;
                  ringSp.kSpV = dk1;
                  if (GF.ktS1 > 0.0)
                  {
                     const double K = Gs * GF.ktS1, sc = L.ShearC(K);
                     const V3 dK = GF.ktSg1 * Gs;
                     ringSp.ctSpV = dK * (L.ShearCSlope(K) * k1 / K - sc * k1 / (K * K)) + dk1 * (sc / K);
                  }
                  else
                     ringSp.ctSpV = dk1 * L.ShearCSlope(k1);
               }
               Ft = (xi0 + xtr) * (0.5 * kS) + ut * ct;
               FsTr = Ft;
               const double lim = L.ShearLimC() * N, fl = Ft.Length();
               limS = lim;
               flTr = fl;
               e.ut2 = ut.Dot(ut);   // (diagnostics, copies only: the halved line's contact states)
               e.ftTr = fl;
               e.lim = lim;
               xi1 = xtr;
               // friction_edge (KinkDesign 4): the group's mode is the attempt's (EdgeG), set at its first Eval of the attempt from its record (the mode the last accepted step
               // ended in) or, with none, from the law at the step's start; changed only by the edge stop (EdgeStops). 0: this Eval's own test on its trial force
               bool slipMode = fl > lim;
               if (set.frictionEdge && gF >= kEG)   // (past the item's slots: this Eval's own test, counted; ItemEnd::edOver)
                  e.edOver++;
               else if (set.frictionEdge)
               {
                  EdgeG &eg = edg[(size_t)k * kEG + gF];
                  if (eg.att != edgeAtt)
                  {
                     eg.att = edgeAtt;
                     eg.sw = 0;
                     eg.held = false;
                     const RubberContact::SlipMem &m = GF.sm;
                     if (m.set)
                        eg.slip = m.slip;
                     else   // no record: the law at the step's start state (start velocities, start normal and contact point, the stored stretch)
                     {
                        const V3 n0 = h0.n;
                        const bool h0c = h0.nc == nq;   // (the start probe's columns, where it has the mid's)
                        const double d0p = std::max(d0, 0.0);
                        const V3 rA0 = n0 * (-(A.R - 0.5 * d0p));
                        V3 u0 = A.v + A.w.Cross(rA0);
                        if (pr)
                           u0 = u0 - (ball[it.b].v + ball[it.b].w.Cross(n0 * (ball[it.b].R - 0.5 * d0p)));
                        for (int j = 0; j < nq; j++)
                        {
                           const Column &cS = h0c ? h0.c[j] : hm.c[j];
                           V3 Vs = cS.V();
                           if (multiF && oneTurn)   // (the group's own point on a rotating column; a given column has no spin: its V)
                           {
                              const V3 W = cS.W();
                              if (W.x != 0.0 || W.y != 0.0 || W.z != 0.0)
                                 Vs = Vs + W.Cross(rA0 - (h0c ? h0.n : hm.n) * (-(A.R - 0.5 * std::max(h0c ? h0.delta : hm.delta, 0.0))));
                           }
                           u0 = u0 - Vs * ci[qc0 + hm.c[j].coord].rate;
                        }
                        u0 = u0 - n0 * u0.Dot(n0);
                        V3 xs = GF.touching ? GF.xi : V3();   // the stored stretch on the start plane (length kept), the memory rule to k0
                        {
                           const double l0 = xs.Length();
                           const V3 xp = xs - n0 * xs.Dot(n0);
                           const double lp = xp.Length();
                           xs = lp > 1e-300 ? xp * (l0 / lp) : V3();
                        }
                        if (GF.ks > 0.0 && k0 > GF.ks)
                           xs = xs * (GF.ks / k0);
                        const double Cg = 0.5 * k0 * h + L.ShearC(k0);
                        const double lim0 = L.ShearLimC() * L.FP(GF.P.p0);   // mu F(d0): 0 for a contact not pressed at the start
                        eg.slip = (lim0 <= 0.0 && u0.Length() > 0.0) || (xs * k0 + u0 * Cg).Length() > lim0;
                     }
                  }
                  slipMode = eg.slip;
                  // edge_guess_switch: round 1's Eval at the first guess only; a free grip group over mu N here (EdgeStops' s = 0 test on the same a, mu, N) is switched now:
                  // the slip branch below forms its force, stretch, losses, record and (slipping) its slope rows; no grip copy kept
                  if (guessSwitchNow && !slipMode && eg.sw == 0 && !eg.held && Ft.Dot(Ft) - L.ShearLimC() * L.ShearLimC() * N * N > 0.0)
                  {
                     eg.slip = true;
                     eg.sw = 1;
                     slipMode = true;
                     edAttG2S++;
                     edAttGuess++;
                     const double ul = ut.Length();   // (the force change at the switch / mu N, as EdgeApply's at s = 0: diagnostics)
                     if (lim > 0.0)
                        edAttJump = std::max(edAttJump, ((ul > 0.0 ? ut * (lim / ul) : V3()) - Ft).Length() / lim);
                  }
               }
               if (slipMode && set.frictionEdge)
               {
                  // friction_edge's slip (KinkDesign 4e): mu N straight against the step's mean slip ut (Coulomb's kinetic friction), no damper share; the stretch never
                  // raised, only lowered to the cap (kS |xi1| <= mu N). Losses: mu N |ut| h (the slip's work) + the spring's release 0.5 kS (|xi0|^2 - |xi1|^2), both >= 0
                  const double ul = ut.Length();
                  Ft = ul > 0.0 ? ut * (lim / ul) : V3();
                  const double kx = kS * xi0.Length();
                  xi1 = kx > lim ? xi0 * (lim / kx) : xi0;
                  slipping = true;
                  e.slipping = true;
                  const double lossS = lim * ul * h + 0.5 * kS * (xi0.Dot(xi0) - xi1.Dot(xi1));
                  e.slip += lossS;
                  if (lossS < 0.0)   // (energy made: should not happen)
                     e.gsLoss += lossS;
               }
               else if (slipMode)
               {
                  Ft = fl > 0.0 ? Ft * (lim / fl) : V3();
                  // Ft = kS (xi0 + xi1) / 2 + ct (xi1 - xi0) / h, so the slip xtr - xi1 = (trial - Ft) / (kS / 2 + ct / h) lies along Ft: its loss Ft . slip >= 0
                  const double cs = 0.5 * kS + ct / h;
                  xi1 = (Ft - xi0 * (0.5 * kS - ct / h)) * (1.0 / cs);
                  slipping = true;
                  e.slipping = true;
                  e.slip += Ft.Dot(xtr - xi1);
               }
               else if (set.frictionEdge && fl > lim)   // friction_edge's grip over mu N (a held back-crossing, or rounding; KinkDesign 4c, K2): the end stretch lowered to kS |xi1| = mu N
               {                                        // (a loss in the book, as the slip's lowering), counted with its excess impulse (|Ft| - mu N) h at Accept
                  const double kx = kS * xi1.Length();
                  if (kx > lim)
                  {
                     const V3 xl = xi1 * (lim / kx);
                     e.slip += 0.5 * kS * (xi1.Dot(xi1) - xl.Dot(xl));
                     xi1 = xl;
                  }
                  e.edTrim++;
                  e.edTrimEx += (fl - lim) * h;
               }
               if (set.frictionEdge)   // friction_edge: the group's record at this Eval's end (Accept keeps the accepted Eval's: Item::sm; a contact's on its list entry, cidEnd)
               {
                  GF.smEnd.set = true;
                  GF.smEnd.slip = slipMode;
               }
            }
            {
               const V3 dxi = xi1 - xi0;   // the damper's loss over its own stretch (ct ut^2 h while it sticks)
               e.shearDamp = slipping ? (set.frictionEdge ? 0.0 : ct * dxi.Dot(dxi) / h) : ct * ut.Dot(ut) * h;   // (friction_edge's slip: no damper force, no damper loss)
            }
            if (pp && kS > 0.0)   // patch_path: the stretch from kS to the end's patch k1 by the patch rule (a loss), stored on k1: the next step starts on it
            {
               const double heldS = 0.5 * kS * xi1.Dot(xi1);
               if (k1 > kS)
                  xi1 = xi1 * (kS / k1);
               e.slip += heldS - 0.5 * k1 * xi1.Dot(xi1);
            }
            e.xi1 = xi1;
            if (gF == 0)   // (friction_edge: the item's one record; several groups: group 0's)
               e.sm = GF.smEnd;
            F[it.a] = F[it.a] - Ft;
            M[it.a] = M[it.a] + rA.Cross(Ft * -1.0);
            if (pr)
            {
               F[it.b] = F[it.b] + Ft;
               M[it.b] = M[it.b] + rB.Cross(Ft);
            }
            // on a carried surface's coordinates: the same work with the other sign
            for (int j = 0; j < nq; j++)
               qf[j] += Ft.Dot(multiF && oneTurn && j == 0 ? GF.Vg : hm.c[j].V());   // (P3: the group's own point speed)
            if (nq > 0)
               loadF[shape[it.s]->part] = loadF[shape[it.s]->part] + Ft;
            EpLap(epTangTrace);   // (VPX_EVAL_PROF)
            if (ContactTraceNow() || HistoryTraceOn())   // (diagnostics: copies only)
            {
               if ((int)cDiag.size() < ni)
                  cDiag.resize(ni);
               ContactDiag &cd = cDiag[k];
               cd.n = nm;
               cd.dm = dm;
               cd.N = N;
               cd.fe = fe;
               cd.fd = fd;
               cd.ft = Ft.Length();
               cd.ftTr = flTr;
               cd.lim = limS;
               cd.ut = ut.Length();
               cd.nq = nq;
               cd.qN = nq > 0 ? -gd[3] * N : 0.0;
               cd.qF = nq > 0 ? Ft.Dot(hm.c[0].V()) : 0.0;
            }
            EpLap(epRollTwist);   // (VPX_EVAL_PROF)
            // twist and rolling resistance on the mid-step spin (relative to the other ball, or the surface)
            V3 wr = pr ? wm[it.a] - wm[it.b] : wm[it.a];
            for (int j = 0; j < nq; j++)
               wr = wr - hm.c[j].W() * (dq[3 + j] / h);
            const double am = !rpP || !di || set.rollModel != 1 ? L.A(dm) : 0.0;   // (the mid depth's patch: read only by rolling_patch 0, damping_integral 0 or roll_model 0; piece 1d)
            double kTw = 0.0, sRo = 0.0, rhoR = 0.0, wlR = 0.0, kkTw = 0.0;
            double limN = 0.0;   // rolling at the limit (roll_model 1): d lim / dN = muRr R, the torque along mhR (leverRollSlope)
            double limF = 0.0;   // rolling_patch: rolling at the limit, d lim / dfe through the patch aE (muRr between its floor and cap), on h dfe/du; limN then R (muRr + N dmuRr/dN)
            const double aR = rpP ? aE : am;   // rolling resistance's patch: rolling_patch, the step's mean elastic force's aE; 0, the mid depth's a(dm)
            // twist (roll_model 1; twistSlope): sticking dMw/dd1 (twD1); at the limit dMw/d dm (twA) and dMw/dN (twN). twSt 0 none, 1 stick, 2 limit; twM, twLim the torque and
            // its limit (diagnostics)
            double twD1 = 0.0, twA = 0.0, twN = 0.0, twM = 0.0, twLim = 0.0;
            double twF = 0.0;   // damping_integral: dMw/dfe at the limit (the limit's patch aE), on h dfe/du (h kc gm)
            int twSt = 0;
            V3 wtR, mhR;
            V3 rlD1;   // (fix2b piece 1b: dMr/dd1, the rolling torque's d1 slope; the Jacobian's)
            M3 RmS;
            bool rollS = false;
            e.ra1 = RubberContact::RollAngle();
            if (set.rollModel == 1)
            {
               // the rolling and twist stick springs (roll_model 1): the patch's tilting and torsion springs with a damper side by side, in series with rolling
               // (twisting) at the limit, taken as the shear spring is (patch rule, midpoint torque, stick or roll on the total trial torque)
               RubberContact::RollAngle r0 = GF.touching ? GF.ra : RubberContact::RollAngle();
               {
                  const double l0 = r0.th.Length();
                  const V3 tp = r0.th - nm * r0.th.Dot(nm);
                  const double lp = tp.Length();
                  r0.th = lp > 1e-300 ? tp * (l0 / lp) : V3();
               }
               // patch_path: the step's springs krS, kwS and dampers are their means over the depth path (u^1.5, u^0.75), the patch rule from the start's to them here and
               // from them to the end's after each move; 0: krS = kr1, kwS = kw1, the dampers from them
               const double kr0 = L.KrP(GF.P.p0), kr1 = L.KrP(GF.P.p1), kw0 = L.KtwP(GF.P.p0), kw1 = L.KtwP(GF.P.p1);
               const double krU = pp ? L.KrU() : 0.0, kwU = pp ? L.KtwU() : 0.0;   // Kr, Ktw per u^1.5 (a^3 = reff^1.5 u^1.5)
               const double krS = pp ? krU * pM.p15 : kr1, kwS = pp ? kwU * pM.p15 : kw1;
               GF.thF = 1.0;   // (the factors the turned angle takes below: the turning term's slope of its turn)
               if (GF.krs > 0.0 && kr0 > GF.krs)   // plan 2.4's memory rule (rolling and twist), as the shear's above
               {
                  r0.th = r0.th * (GF.krs / kr0);
                  GF.thF *= GF.krs / kr0;
               }
               if (GF.kws > 0.0 && kw0 > GF.kws)
                  r0.tw *= GF.kws / kw0;
               const double held = 0.5 * kr0 * r0.th.Dot(r0.th) + 0.5 * kw0 * r0.tw * r0.tw;
               GF.heldR = held;
               if (krS > kr0)
               {
                  r0.th = r0.th * (kr0 / krS);
                  GF.thF *= kr0 / krS;
               }
               if (kwS > kw0)
                  r0.tw *= kw0 / kwS;
               e.roll = held - 0.5 * krS * r0.th.Dot(r0.th) - 0.5 * kwS * r0.tw * r0.tw;   // the patch's change: a loss >= 0
               if (di ? L.twist && kwS > 0.0 && N > 0.0 : L.twist && kwS > 0.0 && N > 0.0 && am > 0.0)   // (damping_integral: no switch on dm; with no patch on the step's path, kwS = 0, there is no twist spring or damper)
               {
                  const double wn = wr.Dot(nm);
                  const double cwU = pp ? L.TwistCU(A.R) : 0.0;   // patch_path: the damper per u^0.75 (Prep's constant)
                  const double cw = pp ? cwU * pM.p075 : L.TwistC(kw1, A.R);
                  const double twTr = r0.tw + wn * h;
                  double Mw = 0.5 * kwS * (r0.tw + twTr) + cw * wn;
                  const double limW = L.TwistLimC(di ? aE : am) * N;
                  double tw1 = twTr;
                  kkTw = 0.5 * kwS * h + cw;   // the resisting torque's slope in wn while it sticks; 0 at the limit
                  if (std::fabs(Mw) > limW)
                  {
                     Mw = Mw > 0.0 ? limW : -limW;
                     const double cs = 0.5 * kwS + cw / h;
                     tw1 = (Mw - r0.tw * (0.5 * kwS - cw / h)) / cs;
                     e.twist = Mw * (twTr - tw1) + cw * (tw1 - r0.tw) * (tw1 - r0.tw) / h;
                     kkTw = 0.0;
                     twSt = 2;
                     if (set.twistSlope)   // Mw = s 3 pi/16 mu a(dm) N: its change with dm and with N (damping_integral: a(fe) N, with fe and N)
                     {
                        const double cl = (Mw > 0.0 ? 1.0 : -1.0) * L.TwistLimCSlope();
                        if (di)
                        {
                           twF = cl * dadfE * N;
                           twN = cl * aE;
                        }
                        else
                        {
                           twA = cl * L.ASlope(dm) * N;
                           twN = cl * am;
                        }
                     }
                  }
                  else
                  {
                     e.twist = cw * wn * wn * h;
                     twSt = 1;
                     if (set.twistSlope)   // Mw = kwS tw0' + (kwS h / 2 + cw) wn: kwS = Ktw(d1) ~ a^3 (patch_path: its mean), cw ~ sqrt(kwS) (its mean); a growing patch holds kwS tw0' = kw0 tw0
                     {
                        if (pp)   // the means' exact slopes in d1
                           twD1 = kwU * pS.p15 * ((kwS > kw0 ? 0.0 : r0.tw) + 0.5 * h * wn) + cwU * pS.p075 * wn;
                        else
                        {
                           const double kw1p = L.KtwSlopeP(GF.P.p1);
                           const double cwp = L.TwistCSlope(kw1, A.R) * kw1p;
                           twD1 = kw1p * ((kw1 > kw0 ? 0.0 : r0.tw) + 0.5 * h * wn) + cwp * wn;
                        }
                     }
                  }
                  if (pp)   // patch_path: the twist from kwS to the end's patch kw1 by the patch rule (a loss), stored on kw1
                  {
                     const double heldS = 0.5 * kwS * tw1 * tw1;
                     if (kw1 > kwS)
                        tw1 *= kwS / kw1;
                     e.roll += heldS - 0.5 * kw1 * tw1 * tw1;
                  }
                  twM = Mw;
                  twLim = limW;
                  e.ra1.tw = tw1;
                  kTw = kkTw > 0.0 ? 1.0 : 0.0;   // (the Jacobian's gate)
                  M[it.a] = M[it.a] - nm * Mw;
                  if (pr)
                     M[it.b] = M[it.b] + nm * Mw;
                  for (int j = 0; j < nq; j++)
                     qf[j] += Mw * nm.Dot(hm.c[j].W());
               }
               if ((L.tanDelta > 0.0 || L.rollingMu > 0.0) && N > 0.0 && aR > 0.0 && krS > 0.0)   // (rolling_patch: no switch on dm, the patch aE of the step's fe)
               {
                  const V3 wt = wr - nm * wr.Dot(nm);
                  const double muP = L.RollMuP(N, aR);   // the law's own value, before its cap and floor
                  const double muRr = L.RollMu(muP);
                  const double lim = muRr * A.R * N;
                  const double cr = pp ? L.RollCU(A.R) * pM.p075 : L.RollC(kr1, A.R);   // (patch_path: the damper's mean, u^0.75; Prep's constant)
                  const V3 thTr = r0.th + wt * h;
                  V3 Mr = (r0.th + thTr) * (0.5 * krS) + wt * cr;
                  V3 th1 = thTr;
                  const double ml = Mr.Length(), sl = 0.5 * krS * h + cr;
                  const M3 Pt = M3::Tangent(nm);
                  GF.krS = krS;   // (the turning term's slope of the rolling torque: the spring, the trial's slope, at the limit lim / |trial|)
                  GF.slR = sl;
                  GF.rlLim = ml > lim;
                  GF.rlR = ml > lim ? lim / ml : 1.0;
                  // fix2b piece 1b (paper 32: runs/2026-12-04-skirt-paper sum32 item 2, p32.py roll()): the trial torque's change with the end depth d1,
                  // dMtr/dd1 = dkr ((krS > kr0 ? 0 : th0) + h wt / 2) + dcr wt (a growing patch holds krS th0' = kr0 th0: no d1 in it); patch_path: the means' exact slopes
                  // dkr = krU pS.p15, dcr = RollCU pS.p075; 0: at d1, dkr = 3 kr1 a'/a, dcr = R DamperSlope(kr1) dkr. Several groups: the same per group, on the group's own
                  // depth path GF.P (pS) and end gradient (the Jacobian's gE = GF.gm), as the twist's twD1.
                  V3 dMtr;
                  const V3 thA = (krS > kr0 ? V3() : r0.th) + wt * (0.5 * h);
                  {
                     const double dkr = pp ? krU * pS.p15 : L.KrSlopeP(GF.P.p1);
                     const double dcr = pp ? L.RollCU(A.R) * pS.p075 : L.RollCSlope(kr1, A.R) * dkr;
                     dMtr = thA * dkr + wt * dcr;
                  }
                  if (ml > lim)
                  {
                     // rolls: the torque at the limit along the trial; the roll thTr - th1 lies along it, its loss Mr . roll >= 0
                     Mr = Mr * (lim / ml);
                     const double cs = 0.5 * krS + cr / h;
                     th1 = (Mr - r0.th * (0.5 * krS - cr / h)) * (1.0 / cs);
                     const V3 dth = th1 - r0.th;
                     e.roll += Mr.Dot(thTr - th1) + cr * dth.Dot(dth) / h;
                     const V3 mh = Mr * (1.0 / lim);
                     const M3 Q = M3::Outer(mh, mh);
                     for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                           RmS.a[i][j] = lim / ml * sl * (Pt.a[i][j] - Q.a[i][j]);
                     limN = muRr * A.R;
                     // rolling_patch: muRr = 2.34 tanDelta N / (pi aE^2 E) between floor and cap: the limit's slopes in N and aE (muRr held at the cap or the floor)
                     if (rpP)
                     {
                        double limA;
                        L.RollLimSlopes(muP, N, aR, A.R, limN, limA);
                        limF = limA * dadfE;
                     }
                     mhR = mh;
                     rlD1 = (MulV(Pt, dMtr) - mh * mh.Dot(dMtr)) * (lim / ml);   // (piece 1b: at the limit, the trial's change across mh; along mh: limN, limF)
                  }
                  else
                  {
                     e.roll += cr * wt.Dot(wt) * h;
                     for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                           RmS.a[i][j] = sl * Pt.a[i][j];
                     rlD1 = dMtr;   // (piece 1b: sticking, the trial torque's own)
                  }
                  if (pp)   // patch_path: the tilt from krS to the end's patch kr1 by the patch rule (a loss), stored on kr1
                  {
                     const double heldS = 0.5 * krS * th1.Dot(th1);
                     if (kr1 > krS)
                        th1 = th1 * (krS / kr1);
                     e.roll += heldS - 0.5 * kr1 * th1.Dot(th1);
                  }
                  e.ra1.th = th1;
                  rollS = true;
                  GF.MrV = Mr;
                  M[it.a] = M[it.a] - Mr;
                  if (pr)
                     M[it.b] = M[it.b] + Mr;
                  for (int j = 0; j < nq; j++)
                     qf[j] += Mr.Dot(hm.c[j].W());
               }
            }
            else if (L.twist && N > 0.0 && am > 0.0)
            {
               const double wn = wr.Dot(nm);
               kTw = L.TwistLimC(am) * N;
               const double Mtw = -kTw * std::tanh(wn / 2.0);
               M[it.a] = M[it.a] + nm * Mtw;
               if (pr)
                  M[it.b] = M[it.b] - nm * Mtw;
               for (int j = 0; j < nq; j++)
                  qf[j] -= Mtw * nm.Dot(hm.c[j].W());
               e.twist = -Mtw * wn * h;
            }
            if (set.rollModel != 1 && (L.tanDelta > 0.0 || L.rollingMu > 0.0) && N > 0.0 && aR > 0.0)   // (rolling_patch: the same patch aE; no slope of rho here, as with 0)
            {
               const V3 wt = wr - nm * wr.Dot(nm);
               const double wl = wt.Length();
               const double rho = L.RollLimC(N, aR, A.R) * N;
               sRo = wl > 1e-9 ? rho * std::tanh(wl / set.rollSmooth) / wl : rho / set.rollSmooth;
               rhoR = rho;
               wlR = wl;
               wtR = wt;
               const V3 Mr = wt * -sRo;
               M[it.a] = M[it.a] + Mr;
               if (pr)
                  M[it.b] = M[it.b] - Mr;
               for (int j = 0; j < nq; j++)
                  qf[j] -= Mr.Dot(hm.c[j].W());
               e.roll = sRo * wt.Dot(wt) * h;
            }
            EpLap(epGroupStore);   // (VPX_EVAL_PROF)
            GF.Ft = Ft;
            GF.xi0 = xi0;
            GF.xi1 = xi1;
            GF.ut = ut;
            GF.FsTr = FsTr;
            GF.rA = rA;
            GF.rB = rB;
            GF.wr = wr;
            GF.wtR = wtR;
            GF.mhR = mhR;
            GF.rlD1 = rlD1;
            GF.RmS = RmS;
            GF.ra1 = e.ra1;
            GF.kS = kS;
            GF.kSp = kSp;
            GF.ctSp = ctSp;
            GF.k0 = k0;
            GF.k1 = k1;
            GF.ct = ct;
            GF.limS = limS;
            GF.flTr = flTr;
            GF.kTw = kTw;
            GF.kkTw = kkTw;
            GF.sRo = sRo;
            GF.rhoR = rhoR;
            GF.wlR = wlR;
            GF.twD1 = twD1;
            GF.kSpV = ringSp.ringG ? ringSp.kSpV : V3();
            GF.ctSpV = ringSp.ringG ? ringSp.ctSpV : V3();
            GF.ringG = ringSp.ringG;
            GF.twA = twA;
            GF.twN = twN;
            GF.twF = twF;
            GF.limN = limN;
            GF.limF = limF;
            GF.twM = twM;
            GF.twLim = twLim;
            GF.twSt = twSt;
            GF.slipping = slipping;
            GF.rollS = rollS;
            if (multiF)
            {
               accSlip += e.slip;
               accShear += e.shearDamp;
               accRoll += e.roll;
               accTwist += e.twist;
            }
            }
            EpLap(epPatchPost);   // (VPX_EVAL_PROF)
            if (ngF > 0 && trLines < 400 && PatchTraceWin(pfMs))   // (VPX_PATCH_TRACE: this Eval's friction groups)
            {
               trLines++;
               char b[512];
               snprintf(b, sizeof b, "PTEV ms %u evc %ld att %ld rnd %d fd %d h %.6g us k %d a %d s %d c %.9g %.9g %.9g cl0 %d n0 %d n1 %d nm %d ngF %d",
                        pfMs, evalCount, trAtt, trRound, trFd, h * 1e6, k, it.a, it.s, b1[it.a].c.x, b1[it.a].c.y, b1[it.a].c.z, (int)it.cl.size(),
                        h0.npat, h1.npat, hm.npat, ngF);
               std::string s = b;
               for (int g = 0; g < ngF; g++)
               {
                  const FG &Gg = fgS[g];
                  std::string si, se;
                  for (int i = 0; i < h0.npat; i++)
                     if (gStart[i] == g)
                        si += "[" + TraceIds(h0, h0.pat[i]) + "]";
                  for (int j = 0; j < h1.npat; j++)
                     if (fgEnd[j] == g)
                        se += "[" + TraceIds(h1, h1.pat[j]) + "]";
                  snprintf(b, sizeof b, " | g%d s%s e%s d0 %.6g dm %.6g d1 %.6g cmn %d N %.6g %s found %d xi0 %.6g xi1 %.6g n %.6f %.6f %.6f", g, si.c_str(), se.c_str(),
                           Gg.d0 * 1e6, Gg.dm * 1e6, Gg.d1 * 1e6, Gg.trCmn, Gg.N, Gg.slipping ? "slip" : "stick", Gg.trFound,
                           Gg.xi0.Length() * 1e6, Gg.xi1.Length() * 1e6, Gg.n.x, Gg.n.y, Gg.n.z);
                  s += b;
               }
               PLOGI << s;
            }
            if ((ngF > 0 || cidF) && it.touching)   // patch_friction (plan 2.4): the memory read (the item's or through the pieces, the stored-stiffness rule, a join's parallel rule, a group that is gone) (GroupMemory: a join's parallel rule, a group that is gone): the springs'
            {                                       // energy the book holds at the start (ShearE, RollE) less what the groups hold after the rule is the rule's loss, booked in this step (>= 0)
               double hS = 0.0, hR = 0.0;
               for (int g = 0; g < ngLoop; g++)
               {
                  hS += fgS[g].heldS;
                  hR += fgS[g].heldR;
               }
               const double lS = (it.touching ? it.ShearE(d0) : 0.0) - hS, lR = (it.touching && set.rollModel == 1 ? it.RollE(d0) : 0.0) - hR;
               e.memLossS = lS > 0.0 ? lS : 0.0;   // (a negative one is not booked: it shows in the held check)
               e.memLossR = lR > 0.0 ? lR : 0.0;
            }
            if (pfPath && RubberContact::PatchCheckEnv() && trFd == 0)   // VPX_PATCH_CHECK: the groups' held energy at the start vs the book's (Energy: ShearE, Kr / Ktw at the depth), once per attempt
            {
               if ((int)chkAtt.size() < ni)
                  chkAtt.resize(ni, -1);
               if (chkAtt[k] != trAtt)
               {
                  chkAtt[k] = trAtt;
                  double heldSum = 0.0;
                  for (int g = 0; g < ngLoop; g++)
                     heldSum += fgS[g].heldS + fgS[g].heldR;
                  const double bookS = it.touching ? it.ShearE(d0) : 0.0;
                  const double bookR = it.touching && set.rollModel == 1 ? it.RollE(d0) : 0.0;
                  const double diff = heldSum + e.memLossS + e.memLossR - (bookS + bookR);   // (held plus the memory loss booked in this step)
                  RubberContact::HeldCheck()[0]++;
                  for (int g = 0; g < ngLoop; g++)   // kind C: a group's start stiffness against the stiffness its memory was stored at (plan 2.4)
                  {
                     const FG &Gg = fgS[g];
                     if (Gg.ks <= 0.0 || std::fabs(Gg.k0 - Gg.ks) <= 1e-9 * std::max(Gg.k0, Gg.ks))
                        continue;
                     const long long cC = ++RubberContact::HeldCheck()[3];
                     if (cC > 20)
                        continue;
                     std::ostringstream o;
                     o << "KINDC ms " << pfMs << " item " << k << " s " << it.s << " ngF " << ngF << " g " << g
                       << " island " << (islandRing ? "ring" : "cord") << " reff " << L.reff << " firstStep " << (books.steps == 0)
                       << " | k0 " << Gg.k0 << " ks " << Gg.ks << " kr0 " << Gg.kr0p << " krs " << Gg.krs << " kw0 " << Gg.kw0p << " kws " << Gg.kws << " | start pieces";
                     for (int i = 0; i < h0.npat; i++)
                     {
                        if (ngF > 0 && gStart[i] != g)
                           continue;
                        const HitPatch &P = h0.pat[i];
                        thread_local std::vector<double> dd;
                        thread_local std::vector<int> rl;
                        dd.resize(P.pn);
                        rl.resize(P.pn);
                        for (int q = 0; q < P.pn; q++)
                           dd[q] = h0.pd[P.p0 + q].d;
                        LevelRoles(P.pn, dd.data(), [&](const int x, const int y) { return PieceAdj(h0.pc[P.p0 + x], h0.pd[P.p0 + x], h0.pc[P.p0 + y], h0.pd[P.p0 + y]); }, rl.data());
                        for (int q = 0; q < P.pn; q++)
                           o << " [" << h0.pc[P.p0 + q] << " " << dd[q] * 1e6 << " r" << rl[q] << "]";
                     }
                     PLOGI << o.str();
                  }
                  if (std::fabs(diff) > 1e-12)
                  {
                     const long long c = ++RubberContact::HeldCheck()[1];
                     if (c <= 20)
                     {
                        std::ostringstream o;
                        o << "HELDCHK ms " << pfMs << " item " << k << " s " << it.s << " ball " << it.a << " ngF " << ngF << " memLoss " << (e.memLossS + e.memLossR) * 1e6 << " uJ"
                          << " d0 " << d0 * 1e6 << " um, Kt(d0) " << L.Kt(d0) << " held " << heldSum * 1e6 << " uJ (shear+roll per group below), book " << (bookS + bookR) * 1e6
                          << " uJ (ShearE " << bookS * 1e6 << ", rolling " << bookR * 1e6 << ", RollE " << (it.touching ? it.RollE(d0) * 1e6 : 0.0) << "), diff " << diff * 1e6 << " uJ |";
                        for (int g = 0; g < ngLoop; g++)
                        {
                           const FG &Gg = fgS[g];
                           o << " g" << g << " k0 " << Gg.k0 << " Kt(g d0) " << L.Kt(Gg.d0) << " d0 " << Gg.d0 * 1e6 << " xi0 " << Gg.xi0.Length() * 1e6
                             << " um heldS " << Gg.heldS * 1e6 << " heldR " << Gg.heldR * 1e6 << " pieces";
                           for (int i = 0; i < h0.npat; i++)   // (its start patches' pieces: id, depth um; t = 0 roles over each patch's own pieces)
                           {
                              if (ngF > 0 && gStart[i] != g)
                                 continue;
                              const HitPatch &P = h0.pat[i];
                              thread_local std::vector<double> dd;
                              thread_local std::vector<int> rl;
                              dd.resize(P.pn);
                              rl.resize(P.pn);
                              for (int q = 0; q < P.pn; q++)
                                 dd[q] = h0.pd[P.p0 + q].d;
                              LevelRoles(P.pn, dd.data(), [&](const int x, const int y) { return PieceAdj(h0.pc[P.p0 + x], h0.pd[P.p0 + x], h0.pc[P.p0 + y], h0.pd[P.p0 + y]); }, rl.data());
                              for (int q = 0; q < P.pn; q++)
                                 o << " [" << h0.pc[P.p0 + q] << " " << dd[q] * 1e6 << " r" << rl[q] << "]";
                           }
                        }
                        PLOGI << o.str();
                     }
                  }
               }
            }
            if (multiF)
            {
               static std::atomic<long long> nEvalMulti { 0 };
               PfCount(nEvalMulti, 1, "Evals with 2 or more friction groups", pfMs);
            }
            if (ngF > 0 || cidF)   // patch_friction: each group's end memory (contact identity: on its contact, cidEnd; ContactListAccept)
            {
               if (cidF)   // contact identity 2b-3: each group's end memory for its contact, stored at its end stiffness (the shear's k1, rolling and twist at its end depth)
               {
                  if (cidEnd.size() < (size_t)ni)
                  {
                     cidEnd.resize(ni);
                     cidSt.resize(ni);
                  }
                  if (cidBornE.size() < (size_t)ni)
                     cidBornE.resize(ni);
                  std::vector<CidEnd> &ce = cidEnd[k];
                  std::vector<ContactList::Entry> &be = cidBornE[k];
                  ce.clear();
                  be.clear();
                  for (int g = 0; g < ngF; g++)
                  {
                     const FG &Gg = fgS[g];
                     if (fgCon[(size_t)g] >= 0)
                        ce.push_back({ fgCon[(size_t)g], Gg.xi1, Gg.ra1, Gg.k1, L.KrP(Gg.P.p1), L.KtwP(Gg.P.p1), Gg.smEnd });
                     else   // (2b-3b: a born group's entry, its end memory at its end stiffness as a contact's)
                     {
                        be.emplace_back();
                        ContactList::Entry &e = be.back();
                        CidBornEntry(h0, h1, hm, g, fc1, e);   // (the end centre in the frame its nodes are in: a static surface's world, a slide mesh's rest frame at qEnd)
                        e.xi = Gg.xi1;
                        e.ra = Gg.ra1;
                        e.kt = Gg.k1;
                        e.kr = L.KrP(Gg.P.p1);
                        e.kw = L.KtwP(Gg.P.p1);
                        e.sm = Gg.smEnd;
                     }
                  }
                  cidSt[k] = CidStat { evalSerial, ngF, cidTwo, cidNone, cidNoneD, cidBornN, cidNoGroup, cidNoGroupMid, cidBornMiss, cidBornShare, it.cl.empty() };
               }
               if (multiF)   // the item's one stretch and angles (the energy book, a following one-group step's start): the groups' by the parallel rule at their end stiffness
               {
                  e.slip = accSlip;
                  e.shearDamp = accShear;
                  e.roll = accRoll;
                  e.twist = accTwist;
                  V3 sx, sth;
                  double wt = 0.0, wrS = 0.0, ww = 0.0, stw = 0.0;
                  for (int g = 0; g < ngF; g++)
                  {
                     const FG &Gg = fgS[g];
                     if (Gg.d1 <= 0.0)
                        continue;
                     // (ring contact, brief_f12 F1: a ring node's shear spring the force's own, Gs ktW (FG::k1), not the point law)
                     const double kt = Gg.ktW0 > 0.0 || Gg.ktW1 > 0.0 ? Gg.k1 : L.KtP(Gg.P.p1), kr = L.KrP(Gg.P.p1), kw = L.KtwP(Gg.P.p1);
                     sx = sx + Gg.xi1 * kt;
                     sth = sth + Gg.ra1.th * kr;
                     stw += Gg.ra1.tw * kw;
                     wt += kt;
                     wrS += kr;
                     ww += kw;
                  }
                  e.xi1 = wt > 0.0 ? sx * (1.0 / wt) : V3();
                  e.ra1.th = wrS > 0.0 ? sth * (1.0 / wrS) : V3();
                  e.ra1.tw = ww > 0.0 ? stw / ww : 0.0;
               }
               e.slip += e.memLossS;   // (the memory rule's loss, above; after the groups' sum)
               e.roll += e.memLossR;
            }
            EpLap(epMassless);   // (VPX_EVAL_PROF)
            // (one group, or the first: the code below until the slope reads these; the slope runs per group)
            const V3 &Ft = fgS[0].Ft, &xi0 = fgS[0].xi0, &xi1 = fgS[0].xi1, &ut = fgS[0].ut, &rA = fgS[0].rA, &rB = fgS[0].rB;
            const bool slipping = fgS[0].slipping;
            const double limS = fgS[0].limS, kS = fgS[0].kS, ct = fgS[0].ct, twM = fgS[0].twM, twLim = fgS[0].twLim;
            const int twSt = fgS[0].twSt;
            bool mlCol[7] = {};     // a massless coordinate's column (design section 3 a): its row takes the push at the step's end
            double mlSlope[7] = {};  // its end normal force's slope dN1/dd1 (N/m)
            for (int j = 0; j < nq; j++)
            {
               const int cj = qc0 + hm.c[j].coord;
               if (Massless(cj))
               {
                  // rule C (runs/2026-11-19-standup-p2/design.md section 2 C): the force balance at the step's end, so the contacts' push on it is the end probe's; the
                  // work the step's mean reaction does on it is kept for the energy correction (MasslessEnergy)
                  mlCol[j] = true;
                  mlWork[shape[it.s]->part] += qf[j] * dq[3 + j];
                  V3 FtAll = Ft;   // P3b piece 2: the friction of every group (one: its own)
                  for (int g = 1; multiF && g < ngLoop; g++)
                     FtAll = FtAll + fgS[g].Ft;
                  qF[cj] += MasslessPush(L, h1, j, d0, d1, h, FtAll, mlSlope[j]);
                  if (multiF && oneTurn)   // P3: a rotating column's lever per group at the end column: sum Ft_g . W x (x_g - x_m1) (no spin: 0)
                  {
                     const V3 W1 = h1.c[j].W(), rM1 = h1.n * (-(A.R - 0.5 * std::max(h1.delta, 0.0)));
                     if (W1.x != 0.0 || W1.y != 0.0 || W1.z != 0.0)
                        for (int g = 0; g < ngLoop; g++)
                           qF[cj] += fgS[g].Ft.Dot(W1.Cross(fgS[g].rA - rM1));
                  }
               }
               else
                  qF[cj] += qf[j];
            }

            if (clampDump && nq > 0)   // VPX_GROUP_CLAMP_TRACE: this carried surface's contact at this Eval (read only): the residual's switches
            {
               const char kk = L.gammaKK > 0.0 ? 'K' : 'H';
               // meff: the mass along the contact's normal, 1 / sum_j iM_j gd_j^2 (the inverse masses and Newton's gd), g (-1: no unknown takes the correction); ks: the law's
               // dF/dd at d1, N/m; cD: this round's damper, N s/m; vn0: the closing rate at the step's start, the mid gradient gm on the start's speeds and rates, m/s
               double wSum = 0.0, vn0 = 0.0;
               for (int j = 0; j < na + nq; j++)
                  wSum += iM[j] * gd[j] * gd[j];
               vn0 += gm[0] * A.v.x + gm[1] * A.v.y + gm[2] * A.v.z;
               if (pr)
                  vn0 += gm[3] * ball[it.b].v.x + gm[4] * ball[it.b].v.y + gm[5] * ball[it.b].v.z;
               for (int j = 0; j < nq; j++)
                  vn0 += gm[3 + j] * ci[qc0 + hm.c[j].coord].rate;
               char ln[600];
               snprintf(ln, sizeof ln, "  c k %d ball %d part %d %s on d0 %.5g dm %.5g d1 %.5g um fe %.6g fd %.6g N %.6g clamp %d slide %d kk %c cf0 %d meff %.6g g ks %.6g N/m cD %.6g Ns/m vn0 %.6g m/s tw %c Mw %.4g limW %.4g N m\n", k, it.a,
                        shape[it.s] != nullptr ? shape[it.s]->part : -1, shape[it.s] != nullptr ? shape[it.s]->Name().c_str() : "-", d0 * 1e6, dm * 1e6, d1 * 1e6, fe, fd, N, fe + fd <= 0.0 ? 1 : 0, slipping ? 1 : 0, kk, cf0U ? 1 : 0,
                        wSum > 0.0 ? 1e3 / wSum : -1.0, L.K(d1), cD, vn0, "-sl"[twSt], twM, twLim);
               clampCon += ln;
            }
            EpLap(epJac);   // (VPX_EVAL_PROF)
            if (J)
            {
               // normal: h dfN/dd1 g g^T on the centres; the chord's exact slope (F(d1) - chord) / (d1 - d0) (K / 2 for a vanishing change), the damping's
               // c / h and its change with the end depth (Hunt-Crossley 1.5 alpha x the chord's slope; Kuwabara-Kono gamma a' at dm, which moves half as far as d1)
               const double kc = el.kc;   // (the elastic seam's)
               const double cDp = L.gammaKK > 0.0 ? 0.0 : 1.5 * L.alpha * kc;   // (Hunt-Crossley's; KK's was never read: its slope is kkJac or dSl, piece 1d)
               const double dSl = cDs + (hcChord ? 1.5 * L.alpha * (fe + kc * dd) : 0.0);   // damping_integral: the damping's exact slope (all its laws)
               const double kn = fe + fd <= 0.0 ? 0.0 : di ? h * kc + dSl : L.gammaKK > 0.0 ? h * kc + kkJac : h * kc + cD + cDp * (d1 - d0);
               int ix[kGradMax];   // each gradient entry's unknown; -1 = a given move
               for (int p = 0; p < na; p++)
                  ix[p] = (p < 3 ? 6 * it.a : 6 * it.b) + p % 3;
               for (int j = 0; j < nq; j++)
                  ix[3 + j] = cUnk[qc0 + hm.c[j].coord];
               // a carried surface: the ball's force rows before this contact's terms (its slope on the part's load, loadDF, is their change below)
               for (int k = 0; nq > 0 && k < 3; k++)
                  std::memcpy((double *)loadSnap + (size_t)k * jStride, J[6 * it.a + k], sizeof(double) * (size_t)nU);
               // g1: the END depth d1's gradient over the unknowns (d1 = h1.delta: the end probe's own gradient, ModelStandards 3e), taken once per contact and read by every
               // d1 slope below (the push's kn gd g1^T, N's slope kn g1 / h, the friction's, twist's and rolling's d1 terms; several friction groups: each group's own end
               // gradient G.gm). The ball's centre -n1 grad1, a ball pair's second ball +n1 (as gm), the columns' slope x grad1
               double g1[kGradMax];
               for (int j = 0; j < kGradMax; j++)
                  g1[j] = 0.0;
               g1[0] = -h1.n.x * h1.grad;
               g1[1] = -h1.n.y * h1.grad;
               g1[2] = -h1.n.z * h1.grad;
               if (pr)
               {
                  g1[3] = h1.n.x;
                  g1[4] = h1.n.y;
                  g1[5] = h1.n.z;
               }
               for (int j = 0; j < nq; j++)
                  g1[3 + j] = h1.c[j].slope * h1.grad;
               // the push's Newton column (kn gm g1^T: N is a function of d1) from g1, every contact (slopegap.md item 3, brief_hinges4); read by the push block below and the
               // massless work slope
               // peak_slope (P2a-3): a static surface with 2 or more peaks: the push P = N gd (N = fe + fd) by the product rule, in place of today's kn gm gm^T below:
               // h dP/du = kn gd g1^T + h N dgd/du, g1 the end depth's gradient on the ball's centre; Gonzalez gd = gm + lam W u, lam = (dd - gm . u) / (u . W u), so
               // dgd/du = H / 2 + lam W + (W u) dlam^T, dlam = (g1 - gm - (H / 2) u - 2 lam W u) / (u . W u); H / 2 alone where Gonzalez left its correction out
               // (H the merged depth's Hessian, PeakHessian; paper check runs/2026-11-22-per-peak/paper/dampslope.py form A3: exact to 2e-5 of |J|)
               // A carried surface (a translating target mesh) takes it too when every column is a translation (no spin: a turning column breaks H_cq = -H v):
               // its depth is a function of c - sum q_j v_j, so over (c, q) its Hessian is H4 = E^T H E, E's column for the centre the unit vectors, for q_j -v_j
               // (paper runs/2026-11-23-targets-patch/peak2.py: worst 6.8e-11 of |J|)
               double pkH[3][3];
               bool slideCols = true;
               for (int j = 0; j < nq; j++)
                  slideCols = slideCols && hm.c[j].w[0] == 0.0 && hm.c[j].w[1] == 0.0 && hm.c[j].w[2] == 0.0;
               const bool pkOn = !el.avg && hm.np > 0 && slideCols && !pr && fe > 0.0 && fe + fd > 0.0 && PeakHessian(hm.pk, hm.np, gm, pkH);
               if (el.avg)   // push_average: P = N gd, gd Gonzalez on g_bar; h dP/du = kn gd g1^T + h N (dgb + lam W + (W u) dlam^T) (paper endslope/avg.py push())
               {
                  if (fe + fd > 0.0)
                  {
                     // dgb = (dA - g_bar dS^T) / S, dA = 2 (F'm gm gm^T + Fm Hm) + F'1 g1 g1^T + F1 H1, dS = 2 F'm gm + F'1 g1 (hm moves half the move); S = 0: Hm / 2.
                     // Hk the probe's depth Hessian on the centre: a static surface that gives its own (Hit::nh 3, hs: the jet bumper's centre body, paper 33), 2+ peaks the level
                     // form's (PeakHessian), one peak from its r and axis t, 0 a face's inside or unpressed
                     const auto depthHess = [](const Hit &hk, const double dk, const double *gk, double H[3][3]) {
                        for (int p = 0; p < 3; p++)
                           for (int q = 0; q < 3; q++)
                              H[p][q] = 0.0;
                        if (dk <= 0.0)
                           return;
                        if (hk.nh == 3)
                        {
                           for (int p = 0; p < 3; p++)
                              for (int q = 0; q < 3; q++)
                                 H[p][q] = hk.hs[p][q];
                        }
                        else if (hk.np > 0)
                        {
                           if (!PeakHessian(hk.pk, hk.np, gk, H))
                              for (int p = 0; p < 3; p++)
                                 for (int q = 0; q < 3; q++)
                                    H[p][q] = 0.0;
                        }
                        else if (hk.one.s != 0.0 && hk.one.r != 0.0)   // (piece 5a: r signed, < 0 inside a concave surface)
                        {
                           const double n[3] = { hk.one.n.x, hk.one.n.y, hk.one.n.z }, t[3] = { hk.one.t.x, hk.one.t.y, hk.one.t.z };
                           for (int p = 0; p < 3; p++)
                              for (int q = 0; q < 3; q++)
                                 H[p][q] = -((p == q ? 1.0 : 0.0) - n[p] * n[q] - t[p] * t[q]) / hk.one.r;
                           if (hk.one.k2 != 0.0)   // static_curves (surface bundle A): - k2' t t^T
                              for (int p = 0; p < 3; p++)
                                 for (int q = 0; q < 3; q++)
                                    H[p][q] -= hk.one.k2 * t[p] * t[q];
                        }
                        else if (hk.one.s != 0.0 && hk.one.k2 != 0.0)   // static_curves: a straight generator (r = 0, a cone) curving along t only: - k2' t t^T
                        {
                           const double t[3] = { hk.one.t.x, hk.one.t.y, hk.one.t.z };
                           for (int p = 0; p < 3; p++)
                              for (int q = 0; q < 3; q++)
                                 H[p][q] = -hk.one.k2 * t[p] * t[q];
                        }
                     };
                     const double N = fe + fd;   // (g1: the contact's end gradient, above)
                     double Hm[3][3], H1[3][3], dgb[3][3];
                     depthHess(hm, dm, gm, Hm);
                     if (el.S > 0.0)
                     {
                        depthHess(h1, d1, g1, H1);
                        const double kM = L.KP(el.pm), k1 = L.KP(el.P.p1);   // (the mid and end points' s: no root, piece 1d)
                        for (int p = 0; p < 3; p++)
                           for (int q = 0; q < 3; q++)
                           {
                              const double dA = 2.0 * (kM * gm[p] * gm[q] + el.Fm * Hm[p][q]) + k1 * g1[p] * g1[q] + el.F1 * H1[p][q];
                              dgb[p][q] = (dA - el.gb[p] * (2.0 * kM * gm[q] + k1 * g1[q])) / el.S;
                           }
                     }
                     else
                        for (int p = 0; p < 3; p++)
                           for (int q = 0; q < 3; q++)
                              dgb[p][q] = 0.5 * Hm[p][q];
                     double W[3], Wu[3], uWu = 0.0, gu = 0.0;
                     for (int a = 0; a < 3; a++)
                     {
                        W[a] = !set.gonzalezMass ? iM[a] : iM[a] > 0.0 ? iM[0] / iM[a] : 0.0;   // (Gonzalez's weights)
                        Wu[a] = W[a] * dq[a];
                        gu += el.gb[a] * dq[a];
                        uWu += dq[a] * W[a] * dq[a];
                     }
                     const double lam = uWu > 1e-300 && std::fabs(d1 - d0 - gu) > noiseD ? (d1 - d0 - gu) / uWu : 0.0;   // (Gonzalez's cf, its noise test)
                     double dlam[3] = {};
                     if (lam != 0.0)
                        for (int q = 0; q < 3; q++)
                           dlam[q] = (g1[q] - el.gb[q] - (dgb[0][q] * dq[0] + dgb[1][q] * dq[1] + dgb[2][q] * dq[2]) - 2.0 * lam * Wu[q]) / uWu;
                     for (int p = 0; p < 3; p++)
                        if (ix[p] >= 0)
                           for (int q = 0; q < 3; q++)
                              if (ix[q] >= 0)
                                 J[ix[p]][ix[q]] += kn * gd[p] * g1[q] + h * N * (dgb[p][q] + (p == q ? lam * W[p] : 0.0) + Wu[p] * dlam[q]);
                  }
               }
               else if (!pkOn && !(hm.nh == na + nq && !pr && fe + fd > 0.0))
               {   // (braced: the turning branch below belongs to this chain, not to the inner if; unbraced it took neither block, diag1 12-07)
                  for (int p = 0; p < na + nq; p++)
                     if (ix[p] >= 0 && !(p >= na && mlCol[p - na]))
                        for (int q = 0; q < na + nq; q++)
                           if (ix[q] >= 0)
                              J[ix[p]][ix[q]] += kn * gm[p] * g1[q];
                  // every contact (ball pair, static, slide, hinge; columns included): the push is N = fe + fd, a function of the END depth d1, so N's change is
                  // dN = (kn / h) dd1 with dd1 = g1 . du (g1 the end probe's gradient, above; a ball pair: -n1 on ball a's centre, +n1 on ball b's). The row keeps gm (the
                  // force's direction); the column is g1. gm g1^T differs from gm gm^T by the turn of the normal over half the step (a pile turning at w: n1 lies w h / 2 ahead
                  // of nm), kn n (g1 - gm)^T (slopegap.md item 3; brief_hinges4, result_suread.md)
               }
               else if (!pkOn)   // turning term (2.2R i3 piece 2; paper 24b terms 4, 5): a carried surface whose probe gives the depth's Hessian Hs over (centre, columns): P = N gd, gd Gonzalez on gm,
               {                 // h dP/du = kn gd g1^T + h N (Hs / 2 + lam W + (W u) dlam^T), dlam = (g1 - gm - (Hs / 2) u - 2 lam W u) / (u . W u) (peak_slope's form with the full Hessian)
                  const int nt = na + nq;
                  const double N = fe + fd;
                  double W[kGradMax], Wu[kGradMax], Hu[kGradMax], uWu = 0.0, gu = 0.0;   // (g1: the contact's end gradient, above)
                  for (int a = 0; a < nt; a++)
                  {
                     W[a] = !set.gonzalezMass ? iM[a] : iM[a] > 0.0 ? iM[0] / iM[a] : 0.0;   // (Gonzalez's weights)
                     Wu[a] = W[a] * dq[a];
                     gu += gm[a] * dq[a];
                     uWu += dq[a] * W[a] * dq[a];
                     Hu[a] = 0.0;
                     for (int b = 0; b < nt; b++)
                        Hu[a] += hm.hs[a][b] * dq[b];
                  }
                  const double lam = uWu > 1e-300 && std::fabs(d1 - d0 - gu) > noiseD ? (d1 - d0 - gu) / uWu : 0.0;   // (Gonzalez's cf, its noise test)
                  double dlam[kGradMax] = {};
                  if (lam != 0.0)
                     for (int q = 0; q < nt; q++)
                        dlam[q] = (g1[q] - gm[q] - 0.5 * Hu[q] - 2.0 * lam * Wu[q]) / uWu;
                  for (int p = 0; p < nt; p++)
                     if (ix[p] >= 0 && !(p >= na && mlCol[p - na]))
                        for (int q = 0; q < nt; q++)
                           if (ix[q] >= 0)
                              J[ix[p]][ix[q]] += kn * gd[p] * g1[q] + h * N * (0.5 * hm.hs[p][q] + (p == q ? lam * W[p] : 0.0) + Wu[p] * dlam[q]);
               }
               // peak_slope: the push's product-rule slope (above); hm is the middle probe: it moves half the move. Friction, rolling and twist unchanged.
               if (pkOn)
               {
                  // (na 3 here: !pr. Entries 3 + j: the columns, g1 their end slope x grad, W from their inverse mass by the same rule, u their move; nq 0: today's arithmetic)
                  const int nt = na + nq;
                  const double N = fe + fd;
                  double W[kGradMax], Wu[kGradMax], Hu[kGradMax], uWu = 0.0, gu = 0.0;   // (g1: the contact's end gradient, above)
                  double ur[3] = { dq[0], dq[1], dq[2] };   // the centre's move relative to the mesh: u_c - sum v_j u_qj
                  for (int j = 0; j < nq; j++)
                     for (int a = 0; a < 3; a++)
                        ur[a] -= hm.c[j].v[a] * dq[3 + j];
                  for (int a = 0; a < nt; a++)
                  {
                     W[a] = !set.gonzalezMass ? iM[a] : iM[a] > 0.0 ? iM[0] / iM[a] : 0.0;   // (Gonzalez's weights)
                     Wu[a] = W[a] * dq[a];
                     gu += gm[a] * dq[a];
                     uWu += dq[a] * W[a] * dq[a];
                     if (a < 3)
                        Hu[a] = pkH[a][0] * ur[0] + pkH[a][1] * ur[1] + pkH[a][2] * ur[2];   // Hu_c = H (u_c - v u_q)
                  }
                  for (int j = 0; j < nq; j++)   // Hu_q = -v^T H u_c + (v^T H v) u_q = -v^T (Hu_c)
                     Hu[3 + j] = -(hm.c[j].v[0] * Hu[0] + hm.c[j].v[1] * Hu[1] + hm.c[j].v[2] * Hu[2]);
                  const auto H4 = [&](const int p, const int q) {   // [[H, -H v], [-v^T H, v^T H v]]
                     if (p < 3 && q < 3)
                        return pkH[p][q];
                     double hq[3];
                     for (int r = 0; r < 3; r++)
                        hq[r] = q < 3 ? pkH[r][q] : -(pkH[r][0] * hm.c[q - 3].v[0] + pkH[r][1] * hm.c[q - 3].v[1] + pkH[r][2] * hm.c[q - 3].v[2]);
                     return p < 3 ? hq[p] : -(hm.c[p - 3].v[0] * hq[0] + hm.c[p - 3].v[1] * hq[1] + hm.c[p - 3].v[2] * hq[2]);
                  };
                  const double lam = uWu > 1e-300 && std::fabs(d1 - d0 - gu) > noiseD ? (d1 - d0 - gu) / uWu : 0.0;   // (Gonzalez's cf, its noise test)
                  double dlam[kGradMax] = {};
                  if (lam != 0.0)
                     for (int q = 0; q < nt; q++)
                        dlam[q] = (g1[q] - gm[q] - 0.5 * Hu[q] - 2.0 * lam * Wu[q]) / uWu;
                  for (int p = 0; p < nt; p++)
                     if (ix[p] >= 0 && !(p >= na && mlCol[p - na]))   // (a massless row: its slope below)
                        for (int q = 0; q < nt; q++)
                           if (ix[q] >= 0)
                              J[ix[p]][ix[q]] += kn * gd[p] * g1[q] + h * N * (0.5 * H4(p, q) + (p == q ? lam * W[p] : 0.0) + Wu[p] * dlam[q]);
                  if (PeakSlopeCheckEnv())   // check mode (VPX_PATCH_CHECK=1): the list's first peak alone, unturned, gives today's slope (H = 0 to rounding)
                  {
                     static std::atomic<long long> nChk { 0 }, nBad { 0 };
                     HitPeaks one;
                     one[0] = hm.pk[0];
                     one[0].s = 1.0;
                     one[0].r = 0.0;
                     one[0].k2 = 0.0;
                     one[0].own = -1;   // (ring contact: the unturned point form, as every other peak)
                     const double g1[3] = { -one[0].n.x, -one[0].n.y, -one[0].n.z };
                     double H1[3][3], w = 0.0;
                     if (PeakHessian(one, 1, g1, H1))
                        for (int p = 0; p < 3; p++)
                           for (int q = 0; q < 3; q++)
                              w = std::max(w, std::abs(H1[p][q]) * one[0].d / 1.5);   // relative to the peak's own 1.5 d^0.5 / d^1.5
                     const long long c = ++nChk, b = w > 1e-12 ? ++nBad : nBad.load();
                     if ((c & (c - 1)) == 0 || (w > 1e-12 && b <= 20))   // running totals at 1, 2, 4, ... lists (the bench never closes the table), and the first 20 misses
                        PLOGI << "peak_slope check: " << c << " lists, " << b << " with one peak not today's slope (this one " << w << ", np " << hm.np << ")";
                  }
               }
               // a massless row (rule C): -h times the end push's slope, h s1 dN1/dd1 g1 over the unknowns (g1 the end depth's gradient: the ball's centre -n1 grad1, the
               // columns' slope x grad1); the shear's push keeps its slope below
               for (int j = 0; j < nq; j++)
                  if (mlCol[j] && ix[na + j] >= 0 && mlSlope[j] > 0.0)
                  {
                     const double s1 = h1.c[j].slope * h1.grad, a = h * s1 * mlSlope[j];
                     const int qi = ix[na + j];
                     for (int q = 0; q < 3; q++)
                        if (ix[q] >= 0)
                           J[qi][ix[q]] += a * -(q == 0 ? h1.n.x : q == 1 ? h1.n.y : h1.n.z) * h1.grad;
                     for (int jj = 0; jj < nq; jj++)
                        if (ix[na + jj] >= 0)
                           J[qi][ix[na + jj]] += a * h1.c[jj].slope * h1.grad;
                  }
               if (jacFileDump)   // VPX_GROUP_JAC_FILE: this contact's kind at the round's Eval (read only; the format at JacFile)
               {
                  const int sp = !pr && shape[it.s] != nullptr ? shape[it.s]->part : -1;
                  char with[40], kinds[20], ln[200];
                  if (pr)
                     snprintf(with, sizeof with, "ball %d", it.b);
                  else if (sp >= 0)
                     snprintf(with, sizeof with, "part %d (shape %d)", sp, it.s);
                  else
                     snprintf(with, sizeof with, "surface (shape %d)", it.s);
                  // each piece's kind in words (curved features: o cut rim / author end ring, w hole wall, k cut cone, l rim loop, Y author cylinder, K author cone)
                  const auto pieceWord = [](const RubberContact::PieceGeo &g) -> const char * {
                     if (g.kind == 6 && g.cur != nullptr)
                     {
                        const RubberContact::CurveShape &s = *g.cur;
                        const bool arc = s.da < 2.0 * kPi - 1e-9;
                        switch (s.kind)
                        {
                        case 0: return s.tag == 2 ? "shared ring (join)" : s.tag == 1 ? (s.nSide < 2 ? "shape ring (open)" : s.regionOut < 0 ? "shape ring (cap)" : "shape ring (plane)") : "cut rim";
                        case 1: return "hole wall";
                        case 2: return "cut cone";
                        case 4: return "rim loop";
                        case 5: return arc ? "author cylinder arc" : "author cylinder";
                        case 6: return arc ? "author cone arc" : "author cone";
                        default: return "curve ?";
                        }
                     }
                     switch (g.kind)
                     {
                     case 0: return "region plane";
                     case 1: return "edge / segment";
                     case 2: return "corner / joint";
                     case 3: return "mesh face";
                     case 4: return "polygon face";
                     case 5: return "groove";
                     default: return "piece ?";
                     }
                  };
                  std::string words;
                  int nk = 0;
                  for (int q = 0; q < h1.npc && nk < 16; q++)
                  {
                     const int gk = h1.pd[q].g.kind, ck = gk == 6 && h1.pd[q].g.cur != nullptr ? h1.pd[q].g.cur->kind : -1;
                     kinds[nk++] = gk == 6 ? (ck >= 0 && ck <= 6 ? "owk?lYK"[ck] : '?') : gk >= 0 && gk <= 5 ? "PECFRG"[gk] : '?';
                     const std::string w = pieceWord(h1.pd[q].g);
                     if (("," + words + ",").find("," + w + ",") == std::string::npos)
                        words += (words.empty() ? "" : ",") + w;
                  }
                  std::sort(kinds, kinds + nk);
                  if (nk == 0)
                     kinds[nk++] = '-';
                  kinds[nk] = 0;
                  if (words.empty())   // (no pieces: the shape's own kind)
                  {
                     const std::string tn = pr ? std::string("ball") : shape[it.s] != nullptr ? typeid(*shape[it.s]).name() : std::string("?");
                     words = tn.find("PostShape") != std::string::npos ? "band (post wrap)" : tn.find("PlateTube") != std::string::npos ? "band (plate tube)"
                           : tn.find("SkirtShape") != std::string::npos ? "jet skirt" : tn.find("RevolveShape") != std::string::npos ? "jet revolve" : tn.find("PlaneShape") != std::string::npos ? "plane"
                           : tn.find("DiscGroup") != std::string::npos ? "disc part" : tn.find("HingeGroup") != std::string::npos ? "hinge part" : tn.find("SurfaceShape") != std::string::npos ? "surface (no piece)" : tn;
                  }
                  const std::string nm = !pr && shape[it.s] != nullptr ? shape[it.s]->Name() : std::string();
                  snprintf(ln, sizeof ln, "  con b%d with %s pieces %s np %d N %.5g %s d1 %.5g um", it.a, with, kinds, h1.np, N, slipping ? "slide" : "stick", d1 * 1e6);
                  jacFileCon += ln;
                  jacFileCon += " kind " + words + (nm.empty() ? std::string() : " obj " + nm) + "\n";
               }
               if (jacWinDump)   // VPX_GROUP_JAC_WINDOW: this contact's state at this Eval (read only)
               {
                  const int sp = !pr && shape[it.s] != nullptr ? shape[it.s]->part : -1;
                  char with[40], ln[780];
                  if (pr)
                     snprintf(with, sizeof with, "ball %d", it.b);
                  else if (sp >= 0)
                     snprintf(with, sizeof with, "part %d (shape %d)", sp, it.s);
                  else
                     snprintf(with, sizeof with, "surface (shape %d)", it.s);
                  snprintf(ln, sizeof ln, "  contact k %d ball %d with %s: d0 %.5g dm %.5g d1 %.5g um n (%.4f %.4f %.4f) N %.5g fe %.5g fd %.5g cD %.4g kc %.5g kn %.5g | %s ut (%.3g %.3g %.3g) m/s xi0 (%.3g %.3g %.3g) xi1 (%.3g %.3g %.3g) um Ft (%.4g %.4g %.4g) muN %.4g kS %.4g ct %.4g tw %c Mw %.4g limW %.4g\n",
                           k, it.a, with, d0 * 1e6, dm * 1e6, d1 * 1e6, nm.x, nm.y, nm.z, N, fe, fd, cD, kc, kn, slipping ? "slide" : "stick", ut.x, ut.y, ut.z, xi0.x * 1e6, xi0.y * 1e6, xi0.z * 1e6,
                           xi1.x * 1e6, xi1.y * 1e6, xi1.z * 1e6, Ft.x, Ft.y, Ft.z, limS, kS, ct, "-sl"[twSt], twM, twLim);
                  jacWinCon += ln;
               }
               // a massless column (MasslessEnergy's slope): its row as it stands before the shear's and the spins' terms, so their share of the mean reaction's slope is the change below
               for (int j = 0; j < nq; j++)
                  if (mlCol[j] && ix[3 + j] >= 0)
                     for (int u = 0; u < nU; u++)
                        mlSnap[(size_t)j * jStride + u] = J[ix[3 + j]][u];
               // shear: the tangential force Ft changes with the slip rate ut (dFt/dut = Cm, in the contact plane) and with the depth d1 (dFt/dd1 = fd1).
               // ut = sp (dc_p / h + 1/2 Skew(r_p)^T dw_p) projected, d1 changes by -sq n1 grad1 . dc_q (the end probe's gradient, nD); on ball p the force is -sp Ft at r_p. So, for the residual of p:
               //    d/d dc_q: sp sq [Cm; Skew(r_p) Cm] - h sp sq [fd1; Skew(r_p) fd1] n^T,   d/d dw_q: 1/2 h sp sq [Cm; Skew(r_p) Cm] Skew(r_q)^T
               // The spring's force is kS xi0 + kS ut h / 2 (kS = k1, or patch_path: its mean over the path), and a growing patch holds kS xi0 (= k0 xi0 before the hold): g = kS'(d1) ((kS > k0 ? 0 : xi0) + ut h / 2) is its change with d1.
               // Sticking: Cm = (kS h / 2 + ct) Pt, fd1 = g + ct'(d1) ut (ct grows with the patch too: shearTan sqrt(mt / k1) k1' / 2, or patch_path its mean's slope).
               // Sliding (Ft = lim f^, f^ along the total trial force T = kS xi0 + (kS h / 2 + ct) ut): Cm = (lim / |T|) (kS h / 2 + ct) (Pt - f^ f^^T),
               // fd1 = mu N'(d1) f^ + (lim / |T|) (Pt - f^ f^^T) (g + gc), N' = kn / h, the normal row's own slope.
               const M3 Pt = M3::Tangent(nm);
               const int nbod = pr ? 2 : 1;
               const int bi[2] = { it.a, it.b };
               const V3 rr[2] = { rA, rB };
               const double sg[2] = { 1.0, -1.0 };
               const double knO = kn, kcO = kc;
               const double *const gmO = gm;
               // the turning term's friction half (per group, below): each friction group's own normal slope GF.tn (FillGroup; one group: the fill), formed for a static surface,
               // a ball pair, a surface its part translates along one column (SlideMesh: V constant, W 0) and a probe that gives the slopes of n, V and W (Hit::nh: the jet bumper)
               for (int gF = 0; gF < ngLoop; gF++)   // patch_friction: the friction's slope per group (one: today's inputs)
               {
               const FG &GF = fgS[gF];
               const bool turnOn = GF.tOn;
               const bool ownV = multiF && oneTurn;   // (P3: each group's own point speed V_g on column 0; no spin: V_m; a given column j > 0: its V)
               const V3 &nm = GF.n, &nD = GF.nD, &Ft = GF.Ft, &xi0 = GF.xi0, &ut = GF.ut, &FsTr = GF.FsTr, &rA = GF.rA, &rB = GF.rB, &wr = GF.wr, &wtR = GF.wtR, &mhR = GF.mhR;
               const M3 &RmS = GF.RmS;
               const double dm = GF.dm, d1 = GF.d1, N = GF.N, kn = multiF ? GF.kn : knO, kc = multiF ? GF.kc : kcO;
               const bool pp = set.patchPath;
               const double *const gm = multiF ? GF.gmM : gmO;   // (the middle depth dm's slope, read below with its half: soft_cut the group's middle patches' own, FG::gmM; soft_cut 0 = GF.gm)
               const double *const gE = multiF ? GF.gm : g1;   // the end depth d1's gradient: every d1 slope below (several groups: the group's own end gradient)
               const double kS = GF.kS, kSp = GF.kSp, ctSp = GF.ctSp, k0 = GF.k0, k1 = GF.k1, ct = GF.ct, limS = GF.limS, flTr = GF.flTr, kTw = GF.kTw, kkTw = GF.kkTw;
               const double sRo = GF.sRo, rhoR = GF.rhoR, wlR = GF.wlR, twD1 = GF.twD1, twA = GF.twA, twN = GF.twN, twF = GF.twF, limN = GF.limN, limF = GF.limF;
               const bool slipping = GF.slipping, rollS = GF.rollS;
               const M3 Pt = M3::Tangent(nm);
               const V3 rr[2] = { rA, rB };
               if (kS > 0.0)
               {
                  M3 Cm;
                  V3 fd1;
                  // the spring's and damper's change with d1: patch_path, the means' exact slopes (kSp, ctSp); 0: at d1, KtSlope and ct's through it
                  const double kp = pp ? kSp : L.KtSlope(d1);
                  const V3 g = ((kS > k0 ? V3() : xi0) + ut * (0.5 * h)) * kp;
                  const V3 gc = pp ? ut * ctSp : ut * (L.ShearCSlope(k1) * kp);
                  const double C = 0.5 * kS * h + ct;
                  if (!slipping)
                  {
                     for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                           Cm.a[i][j] = C * Pt.a[i][j];
                     fd1 = g + gc;
                  }
                  else if (set.frictionEdge)   // friction_edge's slip, Ft = mu N ut / |ut|: d Ft / d ut = (mu N / |ut|) (Pt - u^ u^T); the load's slope mu u^ dN; no spring or damper term
                  {
                     const double ul = ut.Length();
                     const V3 uh = ul > 0.0 ? ut * (1.0 / ul) : V3();
                     const double r = ul > 0.0 ? limS / ul : 0.0;
                     const M3 Q = M3::Outer(uh, uh);
                     for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                           Cm.a[i][j] = r * (Pt.a[i][j] - Q.a[i][j]);
                     fd1 = uh * (L.ShearLimC() * kn / h);
                  }
                  else if (flTr > 0.0)
                  {
                     const V3 fh = FsTr * (1.0 / flTr);
                     const M3 Q = M3::Outer(fh, fh);
                     const double r = limS / flTr;
                     M3 Pf;
                     for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                        {
                           Pf.a[i][j] = Pt.a[i][j] - Q.a[i][j];
                           Cm.a[i][j] = r * C * Pf.a[i][j];
                        }
                     const double dN = kn / h;
                     const V3 gt = g + gc;
                     const V3 Pg(Pf.a[0][0] * gt.x + Pf.a[0][1] * gt.y + Pf.a[0][2] * gt.z, Pf.a[1][0] * gt.x + Pf.a[1][1] * gt.y + Pf.a[1][2] * gt.z,
                                 Pf.a[2][0] * gt.x + Pf.a[2][1] * gt.y + Pf.a[2][2] * gt.z);
                     fd1 = fh * (L.ShearLimC() * dN) + Pg * r;
                  }
                  M3 Dn = M3::Outer(fd1, nD);   // (nD: the end depth's gradient direction, n1 grad1; several groups: the group's own)
                  if (GF.ringG)   // kS and ct change with the end position through each piece (kSpV, ctSpV), h dF/dc1 = a1 kSpV^T + a2 ctSpV^T, on Dn's -h (brief_ring2 S3: a ring node's, the same form)
                  {
                     const V3 base = (kS > k0 ? V3() : xi0) + ut * (0.5 * h);
                     V3 a1, a2;
                     if (!slipping)
                     {
                        a1 = base;
                        a2 = ut;
                     }
                     else if (set.frictionEdge)   // (friction_edge's slip: kS and ct are not in the force: a1 = a2 = 0)
                     {
                     }
                     else if (flTr > 0.0)   // past the limit: the trial's change projected off its direction, times lim / |trial|
                     {
                        const V3 fh = FsTr * (1.0 / flTr);
                        const M3 Q = M3::Outer(fh, fh);
                        const double r = limS / flTr;
                        M3 Pf;
                        for (int i = 0; i < 3; i++)
                           for (int j = 0; j < 3; j++)
                              Pf.a[i][j] = Pt.a[i][j] - Q.a[i][j];
                        a1 = MulV(Pf, base) * r;
                        a2 = MulV(Pf, ut) * r;
                     }
                     const M3 D1 = M3::Outer(a1, GF.kSpV), D2 = M3::Outer(a2, GF.ctSpV);
                     for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                           Dn.a[i][j] -= D1.a[i][j] + D2.a[i][j];
                  }
                  if (set.stickZoneTrial && !set.frictionEdge && !multiF && slipping && limS > 0.0 && flTr > 0.0)   // (patch_friction: one item's record: one group only)   // stick_zone_trial: the trial force's linear model along a move (kS, ct, stretch, geometry held)
                  {
                     StickRec &sr = szRec[k];
                     sr.on = true;
                     sr.a = FsTr;
                     sr.C = C;
                     sr.mu = L.ShearLimC();
                     sr.N0 = N;
                     sr.A = it.a;
                     sr.B = pr ? it.b : -1;
                     sr.rA = rA;
                     sr.rB = rB;
                     sr.nm = nm;
                     sr.nq = nq;
                     for (int j = 0; j < nq; j++)
                     {
                        sr.cV[j] = hm.c[j].V();
                        sr.qU[j] = ix[3 + j];
                     }
                     sr.nn = 0;   // N's slope over the unknowns (h dN/du = kn g1: the end depth's gradient), over h
                     if (kn != 0.0)
                        for (int p = 0; p < na + nq; p++)
                           if (ix[p] >= 0)
                           {
                              sr.nG[sr.nn] = kn / h * gE[p];
                              sr.nIx[sr.nn++] = ix[p];
                           }
                  }
                  if (set.frictionEdge && gF < kEG)   // friction_edge: the group's linear model along a move at this point (EdgeStops), both modes: its grip force, slip, C, N
                  {
                     EdgeG &er = edg[(size_t)k * kEG + gF];
                     er.on = true;
                     er.a = FsTr;
                     er.ut = ut;
                     er.C = C;
                     er.mu = L.ShearLimC();
                     er.N0 = N;
                     er.A = it.a;
                     er.B = pr ? it.b : -1;
                     er.rA = rA;
                     er.rB = rB;
                     er.nm = nm;
                     er.nq = nq;
                     for (int j = 0; j < nq; j++)
                     {
                        er.cV[j] = ownV && j == 0 ? GF.Vg : hm.c[j].V();
                        er.qU[j] = ix[3 + j];
                     }
                     er.nn = 0;   // N's slope over the unknowns (h dN/du = kn gE: the end depth's gradient), over h
                     if (kn != 0.0)
                        for (int q = 0; q < na + nq; q++)
                           if (ix[q] >= 0)
                           {
                              er.nG[er.nn] = kn / h * gE[q];
                              er.nIx[er.nn++] = ix[q];
                           }
                  }
                  for (int p = 0; p < nbod; p++)
                     for (int q = 0; q < nbod; q++)
                     {
                        const double ss = sg[p] * sg[q];
                        const M3 Sp = M3::Skew(rr[p]), SqT = M3::Skew(rr[q]).T();
                        AddBlock(J, 6 * bi[p], 6 * bi[q], Cm, ss);
                        AddBlock(J, 6 * bi[p], 6 * bi[q], Dn, -h * ss);
                        AddBlock(J, 6 * bi[p], 6 * bi[q] + 3, Cm * SqT, 0.5 * h * ss);
                        AddBlock(J, 6 * bi[p] + 3, 6 * bi[q], Sp * Cm, ss);
                        AddBlock(J, 6 * bi[p] + 3, 6 * bi[q], Sp * Dn, -h * ss);
                        AddBlock(J, 6 * bi[p] + 3, 6 * bi[q] + 3, Sp * Cm * SqT, 0.5 * h * ss);
                     }
                  // a carried surface's coordinates: ut has -v dq / h, d1 has +slope dq; the force on q is +Ft . v
                  for (int i = 0; i < nq; i++)
                  {
                     const int qi = cUnk[qc0 + hm.c[i].coord];
                     const V3 vi = ownV && i == 0 ? GF.Vg : hm.c[i].V();
                     if (qi >= 0)   // its row against the ball: -vi^T Cm + h (vi . fd1) n^T; against the spin: -1/2 h vi^T Cm Skew(r)^T
                     {
                        const V3 cTv = MulV(Cm.T(), vi);
                        const V3 rc = cTv * -1.0 + nD * (h * vi.Dot(fd1));   // (nD: the end depth's gradient direction; several groups the group's own, peak3.py)
                        const V3 rw = MulV(M3::Skew(rA), cTv) * (-0.5 * h);
                        const int ia = 6 * it.a;
                        J[qi][ia] += rc.x; J[qi][ia + 1] += rc.y; J[qi][ia + 2] += rc.z;
                        J[qi][ia + 3] += rw.x; J[qi][ia + 4] += rw.y; J[qi][ia + 5] += rw.z;
                     }
                     const double li = gE[3 + i];   // (d1's slope on column i: the end probe's slope x grad1; several groups: each its own, GF.gm: nD . v, its turning column at the end centre)
                     if (qi >= 0)   // the ball's rows against it: h dFt / dq = -Cm v + h slope fd1
                     {
                        const V3 dFq = MulV(Cm, vi) * -1.0 + fd1 * (h * li);
                        const V3 dMq = MulV(M3::Skew(rA), dFq);
                        const int ia = 6 * it.a;
                        J[ia][qi] += dFq.x; J[ia + 1][qi] += dFq.y; J[ia + 2][qi] += dFq.z;
                        J[ia + 3][qi] += dMq.x; J[ia + 4][qi] += dMq.y; J[ia + 5][qi] += dMq.z;
                     }
                     for (int j = 0; j < nq && qi >= 0; j++)
                     {
                        const int qj = cUnk[qc0 + hm.c[j].coord];
                        if (qj >= 0)
                           J[qi][qj] += vi.Dot(MulV(Cm, ownV && j == 0 ? GF.Vg : hm.c[j].V())) - h * vi.Dot(fd1) * gE[3 + j];   // (d1's slope on column j: gE, as li above)
                     }
                  }
                  // leverRollSlope: the contact point moves with the mid depth, d rr_p / du_j = s_p (gm_j / 4) n (dm moves half the depth's change), so the slip takes
                  // (gm_j / 4) wS, wS = sum_p wm_p x n. On ball p's force row (h s_p Ft) and spin row (h s_p rr_p x Ft), every unknown the depth moves:
                  //    h gm_j s_p Cm wS / 4,   h gm_j (n x Ft / 4 + s_p rr_p x Cm wS / 4)
                  if (set.leverRollSlope && dm > 0.0)
                  {
                     V3 wS;
                     for (int p = 0; p < nbod; p++)
                        wS = wS + wm[bi[p]].Cross(nm);
                     const V3 fw = MulV(Cm, wS) * 0.25, nF = nm.Cross(Ft) * 0.25;
                     for (int p = 0; p < nbod; p++)
                     {
                        const V3 fr = fw * sg[p], mr = nF + rr[p].Cross(fw) * sg[p];
                        const int ib = 6 * bi[p];
                        for (int j = 0; j < na + nq; j++)
                           if (ix[j] >= 0)
                           {
                              const double c = h * gm[j];
                              J[ib][ix[j]] += c * fr.x; J[ib + 1][ix[j]] += c * fr.y; J[ib + 2][ix[j]] += c * fr.z;
                              J[ib + 3][ix[j]] += c * mr.x; J[ib + 4][ix[j]] += c * mr.y; J[ib + 5][ix[j]] += c * mr.z;
                           }
                     }
                     if (turnOn)   // the turning term (paper 30's drA, its dm part): the same lever on the carried surface's rows, -h V_i . fw gm_j (the ball's rows above)
                        for (int i = 0; i < nq; i++)
                        {
                           const int qi = cUnk[qc0 + hm.c[i].coord];
                           if (qi < 0 || mlCol[i])
                              continue;
                           const double vf = hm.c[i].V().Dot(fw);
                           for (int j = 0; j < na + nq; j++)
                              if (ix[j] >= 0)
                                 J[qi][ix[j]] += -h * gm[j] * vf;
                        }
                  }
               }
               // twist and rolling on the spins
               if (kTw > 0.0)
               {
                  const double wn = wr.Dot(nm), sh = 1.0 / std::cosh(wn / 2.0);
                  const M3 nn = M3::Outer(nm, nm);
                  for (int p = 0; p < nbod; p++)
                     for (int q = 0; q < nbod; q++)
                        AddBlock(J, 6 * bi[p] + 3, 6 * bi[q] + 3, nn, set.rollModel == 1 ? h * 0.5 * kkTw * sg[p] * sg[q] : h * kTw * 0.25 * sh * sh * sg[p] * sg[q]);
                  const double kk = set.rollModel == 1 ? kkTw : kTw * 0.5 * sh * sh;   // dMtw / d(wn) = -kk; d(wn) / d(dq) = -nw / h
                  const int iw = 6 * it.a + 3;
                  for (int i = 0; i < nq; i++)
                  {
                     const int qi = cUnk[qc0 + hm.c[i].coord];
                     if (qi < 0)
                        continue;
                     const double nwi = nm.Dot(hm.c[i].W());
                     J[iw][qi] += -kk * nwi * nm.x; J[iw + 1][qi] += -kk * nwi * nm.y; J[iw + 2][qi] += -kk * nwi * nm.z;
                     J[qi][iw] += -0.5 * h * kk * nwi * nm.x; J[qi][iw + 1] += -0.5 * h * kk * nwi * nm.y; J[qi][iw + 2] += -0.5 * h * kk * nwi * nm.z;
                     for (int j = 0; j < nq; j++)
                     {
                        const int qj = cUnk[qc0 + hm.c[j].coord];
                        if (qj >= 0)
                           J[qi][qj] += kk * nwi * nm.Dot(hm.c[j].W());
                     }
                  }
               }
               // twistSlope: the twist torque's change with the depth, h dMw/du_j = h g1_j twD1 + h gm_j twA / 2 + twN h dN/du_j (d d1/du = g1, the end probe's gradient;
               // d dm/du = gm / 2, the middle probe's; h dN/du = kn g1). Ball p's spin row holds h s_p n Mw, a carried part's row -h (n . W_i) Mw
               if (set.twistSlope && (twD1 != 0.0 || twA != 0.0 || twN != 0.0 || twF != 0.0))
                  for (int j = 0; j < na + nq; j++)
                  {
                     if (ix[j] < 0)
                        continue;
                     double c = h * (gE[j] * twD1 + gm[j] * 0.5 * twA) + twN * (kn * gE[j]);   // (gE: d1's gradient; gm: dm's, half the move)
                     if (di)   // damping_integral: dMw/dfe on h dfe/du (h kc g1)
                        c += twF * (h * kc * gE[j]);
                     for (int p = 0; p < nbod; p++)
                     {
                        const int iw = 6 * bi[p] + 3;
                        const double cs = c * sg[p];
                        J[iw][ix[j]] += cs * nm.x; J[iw + 1][ix[j]] += cs * nm.y; J[iw + 2][ix[j]] += cs * nm.z;
                     }
                     for (int i = 0; i < nq; i++)
                     {
                        const int qi = cUnk[qc0 + hm.c[i].coord];
                        if (qi >= 0)
                           J[qi][ix[j]] += -c * nm.Dot(hm.c[i].W());
                     }
                  }
               if (sRo > 0.0 || rollS)
               {
                  // the rolling torque -rho tanh(|wt| / s) wt^ : its derivative along wt^ is rho sech^2 / s, across it rho tanh / |wt| (sRo); roll_model 1: the spring's (RmS)
                  M3 Rm;
                  if (rollS)
                     Rm = RmS;
                  else if (wlR > 1e-9)
                  {
                     const V3 wh = wtR * (1.0 / wlR);
                     const M3 Q = M3::Outer(wh, wh);
                     const double sh = 1.0 / std::cosh(wlR / set.rollSmooth);
                     const double along = rhoR / set.rollSmooth * sh * sh;
                     for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                           Rm.a[i][j] = along * Q.a[i][j] + sRo * (Pt.a[i][j] - Q.a[i][j]);
                  }
                  else
                     for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                           Rm.a[i][j] = sRo * Pt.a[i][j];
                  for (int p = 0; p < nbod; p++)
                     for (int q = 0; q < nbod; q++)
                        AddBlock(J, 6 * bi[p] + 3, 6 * bi[q] + 3, Rm, h * 0.5 * sg[p] * sg[q]);
                  const int iw = 6 * it.a + 3;
                  for (int i = 0; i < nq; i++)
                  {
                     const int qi = cUnk[qc0 + hm.c[i].coord];
                     if (qi < 0)
                        continue;
                     const V3 Re = MulV(Rm, hm.c[i].W());
                     J[iw][qi] += -Re.x; J[iw + 1][qi] += -Re.y; J[iw + 2][qi] += -Re.z;
                     J[qi][iw] += -0.5 * h * Re.x; J[qi][iw + 1] += -0.5 * h * Re.y; J[qi][iw + 2] += -0.5 * h * Re.z;
                     for (int j = 0; j < nq; j++)
                     {
                        const int qj = cUnk[qc0 + hm.c[j].coord];
                        if (qj >= 0)
                           J[qi][qj] += Re.Dot(hm.c[j].W());
                     }
                  }
               }
               // fix2b piece 1b: the rolling torque's change with the end depth (roll_model 1), h dMr/du_j = h g1_j rlD1 (d d1/du = g1, the end probe's gradient; paper 32):
               // ball p's spin row h s_p rlD1 g1_j, a carried surface's row -h (W_i . rlD1) g1_j, as the twist's twD1 above (several groups: gE the group's own end gradient).
               if (rollS && (GF.rlD1.x != 0.0 || GF.rlD1.y != 0.0 || GF.rlD1.z != 0.0))
                  for (int j = 0; j < na + nq; j++)
                  {
                     if (ix[j] < 0)
                        continue;
                     const double c = h * gE[j];
                     for (int p = 0; p < nbod; p++)
                     {
                        const int iw = 6 * bi[p] + 3;
                        const double cs = c * sg[p];
                        J[iw][ix[j]] += cs * GF.rlD1.x; J[iw + 1][ix[j]] += cs * GF.rlD1.y; J[iw + 2][ix[j]] += cs * GF.rlD1.z;
                     }
                     for (int i = 0; i < nq; i++)
                     {
                        const int qi = cUnk[qc0 + hm.c[i].coord];
                        if (qi >= 0)
                           J[qi][ix[j]] += -c * GF.rlD1.Dot(hm.c[i].W());
                     }
                  }
               // leverRollSlope: rolling at the limit, ball p's spin row h s_p mhR lim changes with N by s_p mhR muRr R (h dN/du_j); h dN/du = kn g1 (g1 the end depth's
               // gradient). rolling_patch: limN = R (muRr + N dmuRr/dN), and limF = d lim/dfe through the patch aE on h dfe/du (h kc g1)
               if (set.leverRollSlope && limN > 0.0)
                  for (int p = 0; p < nbod; p++)
                  {
                     const V3 mr = mhR * (limN * sg[p]), mf = mhR * (limF * sg[p]);
                     const int iw = 6 * bi[p] + 3;
                     for (int j = 0; j < na + nq; j++)
                        if (ix[j] >= 0)
                        {
                           const double c = kn * gE[j];
                           J[iw][ix[j]] += c * mr.x; J[iw + 1][ix[j]] += c * mr.y; J[iw + 2][ix[j]] += c * mr.z;
                           if (limF != 0.0)
                           {
                              const double cF = h * kc * gE[j];
                              J[iw][ix[j]] += cF * mf.x; J[iw + 1][ix[j]] += cF * mf.y; J[iw + 2][ix[j]] += cF * mf.z;
                           }
                        }
                  }
               if (turnOn && set.leverRollSlope && limN > 0.0)   // the turning term (paper 30's dlim): the same change with N on the carried surface's rows, -(W_i . mhR) (limN h dN/du_j + limF h dfe/du_j)
                  for (int i = 0; i < nq; i++)
                  {
                     const int qi = cUnk[qc0 + hm.c[i].coord];
                     if (qi < 0 || mlCol[i])
                        continue;
                     const double mw = mhR.Dot(hm.c[i].W());
                     for (int j = 0; j < na + nq; j++)
                        if (ix[j] >= 0)
                           J[qi][ix[j]] += -mw * (limN * kn * gE[j] + limF * h * kc * gE[j]);   // (N's slope kn g1, as the turning normal branch's)
                  }
               // turning term, the friction half (JetBumperDesign 2.2R i3; papers 30, 30b: runs/2026-12-04-skirt-paper p30.py fric(), sum30 item 2): a carried surface whose probe
               // gives the slopes of its normal n, its columns' point speeds V_j and spins W_j over (the ball's centre, the columns) (Hit::tn, tv, tw; hm is the middle probe: it moves
               // half the move, 0.5 per unknown). The shear, twist and rolling slopes above hold n, V and W fixed; here what their change adds, per unknown p:
               //    drA = -(R - dm+ / 2) dn;  du = Wm x drA - sum_j dV_j dq_j / h;  dut = Pt du - n (ut . dn) - (u . n) dn;  the turned stretch's slope (|x| / |xp|) (I - xp^ xp^^T) dxp,
               //    dxp = -((x . n) dn + n (x . dn)), times its factor after the turn (xiF);  dFtr = kS dxi0 + (kS h / 2 + ct) dut, dFt = dFtr sticking, (lim / |Ftr|) (I - f f^T) dFtr sliding;
               //    dwr = -sum_j dW_j dq_j / h;  twist: dMw = kkTw (n . dwr + wr . dn) (0 at its limit);  rolling: dwt = Pt dwr - n (wr . dn) - (wr . n) dn, the turned angle's slope
               //    (thF), dMr = krS dth0 + sl dwt, at its limit (lim / |trial|) (I - m m^T) of it.
               // Rows (the ball's -h F, -h M; the column's -h qf): force h dFt; spin h (rA x dFt + drA x Ft + dn Mw + n dMw + dMr); column i -h (V_i . dFt + Ft . dV_i + dMw (n . W_i)
               //    + Mw (W_i . dn + n . dW_i) + W_i . dMr + Mr . dW_i). A static surface (nq 0): dn alone, no column rows. dn: the group's own (GF.tn, times GF.tS: 0.5 from the
               //    middle probe, 1 from the end's); dV, dW only where the probe gives them (Hit::nh), else 0 (a translating part: V constant, W 0).
               // A ball pair (brief_turn rule 2): dn over both balls' centres, drB = +(RB - dm+ / 2) dn, du takes - wB x drB; ball b's rows: force -h dFt, spin -h (rB x dFt + drB x Ft
               //    + dn Mw + n dMw + dMr) (wr = wA - wB: no change with the positions)
               if (turnOn)
               {
                  const double lev = A.R - 0.5 * std::max(dm, 0.0), levB = pr ? ball[it.b].R - 0.5 * std::max(dm, 0.0) : 0.0;
                  const bool nhOn = hm.nh == na + nq;
                  const V3 &Wm = wm[it.a];
                  const bool twOn = set.rollModel == 1 && GF.twSt > 0, roOn = set.rollModel == 1 && rollS;
                  const V3 x0 = GF.touching ? GF.xi : V3(), th0 = GF.touching ? GF.ra.th : V3();   // (the stored stretch and angle before their turn, as the Eval takes them)
                  const auto turnSlope = [&nm](const V3 &x, const V3 &dn) {   // the turn into the plane, length kept: x' = (|x| / |xp|) xp, xp = x - n (n . x)
                     const double l0 = x.Length();
                     const V3 xp = x - nm * x.Dot(nm);
                     const double lp = xp.Length();
                     if (!(lp > 1e-300))
                        return V3();
                     const V3 dxp = (dn * x.Dot(nm) + nm * x.Dot(dn)) * -1.0;
                     return (dxp - xp * (xp.Dot(dxp) / (lp * lp))) * (l0 / lp);
                  };
                  const double Mw = GF.twM;
                  const V3 &Mr = GF.MrV;
                  const int ia = 6 * it.a;
                  for (int p = 0; p < na + nq; p++)
                  {
                     const int q = ix[p];
                     if (q < 0)
                        continue;
                     const V3 dn = V3(GF.tn[0][p], GF.tn[1][p], GF.tn[2][p]) * GF.tS, drA = dn * -lev, drB = dn * levB;
                     V3 dV[7], dW[7], du = Wm.Cross(drA), dwr;
                     if (pr)
                        du = du - wm[it.b].Cross(drB);
                     for (int j = 0; j < nq && nhOn; j++)
                     {
                        dV[j] = V3(hm.tv[j][0][p], hm.tv[j][1][p], hm.tv[j][2][p]) * 0.5;
                        dW[j] = V3(hm.tw[j][0][p], hm.tw[j][1][p], hm.tw[j][2][p]) * 0.5;
                        du = du - dV[j] * (dq[3 + j] / h);
                        dwr = dwr - dW[j] * (dq[3 + j] / h);
                     }
                     V3 dFt, dMr;
                     double dMw = 0.0;
                     if (kS > 0.0)
                     {
                        const V3 dut = MulV(Pt, du) - nm * ut.Dot(dn) - dn * GF.un;
                        if (slipping && set.frictionEdge)   // (friction_edge's slip, Ft = mu N ut / |ut|: the slip's turn only, (mu N / |ut|) (I - u^ u^T) dut; no spring)
                        {
                           const double ul = ut.Length();
                           const V3 uh = ul > 0.0 ? ut * (1.0 / ul) : V3();
                           dFt = ul > 0.0 ? (dut - uh * uh.Dot(dut)) * (limS / ul) : V3();
                        }
                        else
                           dFt = dut * (0.5 * kS * h + ct) + turnSlope(x0, dn) * (kS * GF.xiF);
                        if (slipping && !set.frictionEdge && flTr > 0.0)
                        {
                           const V3 f = FsTr * (1.0 / flTr);
                           dFt = (dFt - f * f.Dot(dFt)) * (limS / flTr);
                        }
                     }
                     if (twOn)
                        dMw = kkTw * (nm.Dot(dwr) + wr.Dot(dn));
                     if (roOn)
                     {
                        const V3 dwt = MulV(Pt, dwr) - nm * wr.Dot(dn) - dn * wr.Dot(nm);
                        dMr = dwt * GF.slR + turnSlope(th0, dn) * (GF.krS * GF.thF);
                        if (GF.rlLim)
                           dMr = (dMr - mhR * mhR.Dot(dMr)) * GF.rlR;
                     }
                     const V3 dMs = rA.Cross(dFt) + drA.Cross(Ft) + (twOn ? dn * Mw + nm * dMw : V3()) + dMr;
                     J[ia][q] += h * dFt.x; J[ia + 1][q] += h * dFt.y; J[ia + 2][q] += h * dFt.z;
                     J[ia + 3][q] += h * dMs.x; J[ia + 4][q] += h * dMs.y; J[ia + 5][q] += h * dMs.z;
                     if (pr)
                     {
                        const int ib = 6 * it.b;
                        const V3 dMb = rB.Cross(dFt) + drB.Cross(Ft) + (twOn ? dn * Mw + nm * dMw : V3()) + dMr;
                        J[ib][q] -= h * dFt.x; J[ib + 1][q] -= h * dFt.y; J[ib + 2][q] -= h * dFt.z;
                        J[ib + 3][q] -= h * dMb.x; J[ib + 4][q] -= h * dMb.y; J[ib + 5][q] -= h * dMb.z;
                     }
                     for (int i = 0; i < nq; i++)
                     {
                        const int qi = cUnk[qc0 + hm.c[i].coord];
                        if (qi < 0 || mlCol[i])
                           continue;
                        const V3 Vi = hm.c[i].V(), Wi = hm.c[i].W();
                        double a = Vi.Dot(dFt) + Ft.Dot(dV[i]);
                        if (twOn)
                           a += dMw * nm.Dot(Wi) + Mw * (Wi.Dot(dn) + nm.Dot(dW[i]));
                        if (roOn)
                           a += Wi.Dot(dMr) + Mr.Dot(dW[i]);
                        J[qi][q] += -h * a;
                     }
                  }
               }
               }
               // the part's load (loadF += gd N + Ft, the force on it): its slope over every unknown is the change this contact made to the ball's force rows, which
               // take h d(-force on the ball)/du = h d(force on the part)/du (one ball: a pair has no carried columns)
               if (nq > 0)
               {
                  double *const dL = (double *)loadDF + (size_t)shape[it.s]->part * 3 * jStride;
                  for (int k = 0; k < 3; k++)
                  {
                     const double *const row = J[6 * it.a + k], *const sn = (const double *)loadSnap + (size_t)k * jStride;
                     for (int u = 0; u < nU; u++)
                        dL[(size_t)k * jStride + u] += (row[u] - sn[u]) / h;
                  }
               }
               // a massless column: the slope of the work its contact's mean reaction does on it, qf q (MasslessEnergy), over every unknown: q dqf/du + qf on its own.
               // dqf/du: the normal push -gd N by the slope a coordinate with mass takes in its row (h d(gd N)/du, above), the shear's and the spins' by their change to the row
               for (int j = 0; j < nq; j++)
                  if (mlCol[j] && ix[3 + j] >= 0)
                  {
                     const int qi = ix[3 + j], p3 = 3 + j;
                     double *const wg = (double *)mlWg + (size_t)shape[it.s]->part * jStride;
                     const double *const sn = (const double *)mlSnap + (size_t)j * jStride;
                     const double wq = dq[p3];
                     for (int u = 0; u < nU; u++)
                        wg[u] -= wq * (J[qi][u] - sn[u]) / h;
                     if (fe + fd > 0.0)
                        for (int q = 0; q < na + nq; q++)
                           if (ix[q] >= 0)
                           {
                              const double a = kn * gm[p3] * g1[q];   // (the push block's column: g1)
                              wg[ix[q]] -= wq * a / h;
                           }
                     wg[qi] += qf[j];
                  }
            }
         }
         ecEval.LoopEnd();
         evKeyOk = evKeyRd == rdSer && RubberContact::SetFailures() == setFail0;   // (pr: this Eval's reads stand for the next Eval at the same move; not after a failed set solve, which fails it)
         EpLap(epEvalPost, 0);   // (VPX_EVAL_PROF: after the item loop)
         if (anyMassless)
            MasslessEnergy(xv, dc, F, J, h);
         if (carried)
            for (int p = 0; p < np; p++)
               if (part[p]->NumCoords() > 0)
               {
                  part[p]->Loads((const double *)qF + coordOff[p], loadF[p]);
                  part[p]->LoadSlope(J ? (const double *)loadDF + (size_t)p * 3 * jStride : nullptr, jStride, nU);
               }
         struct EcParts   // VPX_EVAL_COST (diagnostic): the parts' own Eval, booked apart from the rest after the loop
         {
            const bool on = EvalCostOn();
            std::chrono::steady_clock::time_point t0;
            EcParts()
            {
               if (on)
                  t0 = std::chrono::steady_clock::now();
            }
            ~EcParts()
            {
               if (!on)
                  return;
               EvalCost &c = ECost();
               const double us = EcUs(t0, std::chrono::steady_clock::now());
               c.partsUs += us;
               c.postUs -= us;
               c.reads += 2;
            }
         };
         std::optional<EcParts> ecParts;
         EpLap(epParts, 2);   // (VPX_EVAL_PROF: the parts' own Eval, kind part)
         ecParts.emplace();
         for (int p = 0; p < np; p++)
         {
            if (impOn)
               for (int i = 0; i < nb; i++)
               {
                  impPF[(size_t)p * nb + i] = F[i];
                  impPM[(size_t)p * nb + i] = M[i];
               }
            if (!part[p]->Eval(xv, partOff[p], h, F, M, Res, J))
            {
               partEvalFailed = true;
               return false;
            }
            if (impOn)
               for (int i = 0; i < nb; i++)
               {
                  impPF[(size_t)p * nb + i] = F[i] - impPF[(size_t)p * nb + i];
                  impPM[(size_t)p * nb + i] = M[i] - impPM[(size_t)p * nb + i];
               }
         }
         EpLap(epResid, 0);   // (VPX_EVAL_PROF)
         ecParts.reset();
         if (carried)
            for (int c = 0; c < nCoord; c++)
            {
               if (cUnk[c] >= 0)
                  Res[cUnk[c]] -= h * qF[c];
               else
                  driveW -= qF[c] * qEnd[c];   // a given move does this work on the balls: a drive
            }
         for (int i = 0; i < nb; i++)
         {
            const Ball &b = ball[i];
            if (b.held)   // infinite mass (KickerDesign 1h): its rows are its given move, met exactly (residual 0, a row and column of its own); what the contacts' forces on it do over
            {             // that move is the kicker's work on the group, a drive (0 for a parked ball)
               driveW -= F[i].Dot(dc[i]);
               for (int a = 0; a < 6; a++)
               {
                  Res[6 * i + a] = 0.0;
                  if (J)
                  {
                     for (int c = 0; c < nU; c++)
                        J[6 * i + a][c] = J[c][6 * i + a] = 0.0;
                     J[6 * i + a][6 * i + a] = a < 3 ? InertiaSlope(b.m, h) : b.I();
                  }
               }
               continue;
            }
            const V3 rc = InertiaRow(dc[i], b.v, b.m, h) - F[i] * h;
            const V3 rw = dw[i] * b.I() - M[i] * h;
            Res[6 * i] = rc.x; Res[6 * i + 1] = rc.y; Res[6 * i + 2] = rc.z;
            Res[6 * i + 3] = rw.x; Res[6 * i + 4] = rw.y; Res[6 * i + 5] = rw.z;
            if (J)
               for (int a = 0; a < 3; a++)
               {
                  J[6 * i + a][6 * i + a] += InertiaSlope(b.m, h);
                  J[6 * i + 3 + a][6 * i + 3 + a] += b.I();
               }
         }
         if (J && anyMassless)   // (each massless row's slope: the line search's units, CoordRes2)
            for (int c = 0; c < nCoord; c++)
               if (Massless(c))
                  mlJii[c] = J[cUnk[c]][cUnk[c]];
         if (RubberContact::SetFailures() != setFail0)   // (soft_sink: a read's set solve failed: no answer is taken, the step halves; ModelStandards 2b)
         {
            setEvalFailed = true;
            return false;
         }
         for (int a = 0; a < nU; a++)
            if (!std::isfinite(Res[a]))
               return false;
         return true;
      }

      // the first guess of a massless coordinate (design section 1 a: a massless face follows the ball): its own row, the part's force against its contacts' push at the step's end
      // by the full end-push law (EndNormal, as the solve's row: MasslessPush), solved exactly by the part (Part::MasslessGuess) along the depths linearized at the step's
      // start in its own move dq, the balls' guessed moves (x, filled before the parts' BeginStep) and every other unknown held: depth d = a + s dq, a = d0 + g . dc (g = -n grad,
      // the ball's guessed move dc; plus a carried coordinate's slope times its guessed move), s = slope x grad. Every contact the step can reach counts, touching at the start or
      // not (a touch that starts inside the step: its start probe's terms carried on). Each contact's start probe is taken again here; nothing per round, and the part's solve
      // evaluates the law only. One massless column per contact (piece 2's face): with more, each coordinate's guess holds the others' at 0
      struct MlRow : MasslessRow
      {
         const Group *g = nullptr;
         int c = 0;
         double h = 0.0;
         double Push(const double dq, double &dPush) const override
         {
            double P = 0.0;
            dPush = 0.0;
            for (int e = 0; e < g->mlN; e++)
            {
               const MlContact &m = g->mlCt[e];
               if (m.c != c)
                  continue;
               double nS;
               const double N = EndNormal(g->law[m.k], m.d0, m.a + m.s * dq, h, nS);
               P -= m.s * N;
               dPush -= m.s * m.s * nS;
            }
            return P;
         }
      };
      int mlN = 0;   // (mlCt's entries this attempt)
      void MasslessGuess(const double h)
      {
         mlN = 0;
         for (int k = 0; k < ni; k++)
         {
            const Item &it = item[k];
            if (farNow[k] || it.b >= 0 || it.s < 0 || shape[it.s] == nullptr || shape[it.s]->part < 0)
               continue;
            const int p = shape[it.s]->part;
            Hit hq;   // (as BeginAttempt takes the start: no copy; a listed one's once per step, reads piece 1)
            const Hit *h0p = &hq;
            if (NowListed(k, ReadStats::kAttempt))
               h0p = &hNow[k];
            else
            {
               ProbeStartOf(k, hq);   // (hit_event: a frozen member's frame)
               readStats.probed[ReadStats::kAttempt]++;
            }
            const Hit &h0 = *h0p;
            double a = d0s[k] - h0.grad * h0.n.Dot(V3(x[6 * it.a], x[6 * it.a + 1], x[6 * it.a + 2]));
            for (int j = 0; j < h0.nc; j++)
            {
               const int c = coordOff[p] + h0.c[j].coord;
               if (!Massless(c) && cUnk[c] >= 0)
                  a += h0.c[j].slope * h0.grad * x[cUnk[c]];
            }
            for (int j = 0; j < h0.nc; j++)
            {
               const int c = coordOff[p] + h0.c[j].coord;
               if (!Massless(c))
                  continue;
               mlCt.Grow((size_t)mlN + 1);
               MlContact &m = mlCt[mlN++];
               m.c = c;
               m.k = k;
               m.a = a;
               m.s = h0.c[j].slope * h0.grad;
               m.d0 = d0s[k];
            }
         }
         for (int p = 0; p < np; p++)
            for (int c = coordOff[p]; c < coordOff[p] + part[p]->NumCoords(); c++)
            {
               if (!Massless(c))
                  continue;
               // where the part's solve starts: the move that keeps the touching contacts' depths (least squares over them; with one, its own: the part's first Newton step is
               // then the row linearized at the start depth). Its tolerance: the solver's on depth (a ball's move within tolV h / 2: Solve's convergence test), as a move of
               // c by its steepest contact
               MlRow row;
               row.g = this;
               row.c = c;
               row.h = h;
               double num = 0.0, den = 0.0, sMax = 0.0;
               for (int e = 0; e < mlN; e++)
                  if (mlCt[e].c == c)
                  {
                     const MlContact &m = mlCt[e];
                     sMax = std::max(sMax, std::fabs(m.s));
                     if (m.d0 > 0.0)
                     {
                        num += m.s * (m.d0 - m.a);
                        den += m.s * m.s;
                     }
                  }
               row.start = den > 0.0 ? num / den : -INFINITY;
               row.tol = sMax > 0.0 ? 0.5 * set.tolV * h / sMax : INFINITY;
               part[p]->MasslessGuess(c - coordOff[p], row, x, partOff[p]);
            }
      }

      // a contact's normal force at the step's end on a massless coordinate (rule C, design section 2 C): N1 = max(0, F(d1) + c(d1) (d1 - max(d0, 0)) / h), the law's elastic
      // force and its damping at the end depth on the step's depth rate (as the paper, runs/2026-11-19-standup-p2/paper_kk.py). nSlope: dN1/dd1 (0 when N1 is 0)
      static double EndNormal(const Item &L, const double d0, const double d1, const double h, double &nSlope)
      {
         double N1 = 0.0;
         nSlope = 0.0;
         if (d1 > 0.0)
         {
            const double f = L.F(d1), c = L.DampC(d1, f), rate = (d1 - std::max(d0, 0.0)) / h;
            N1 = f + c * rate;
            if (N1 > 0.0)
            {
               const double e = 1e-6 * d1;   // (the damping coefficient's slope by a central difference: Newton's only)
               const double cp = (L.DampC(d1 + e, L.F(d1 + e)) - L.DampC(d1 - e, L.F(d1 - e))) / (2.0 * e);
               nSlope = L.K(d1) + cp * rate + c / h;
            }
            else
               N1 = 0.0;
         }
         return N1;
      }
      // a contact's push on a massless coordinate at the step's end: its end normal force (EndNormal) on the end column (-slope1 N1), and the shear's push on its point
      // (Ft . v: the step's, the shear has no end value of its own). nSlope: dN1/dd1 (0 when N1 is 0)
      static double MasslessPush(const Item &L, const Hit &h1, const int j, const double d0, const double d1, const double h, const V3 &Ft, double &nSlope)
      {
         return -h1.c[j].slope * h1.grad * EndNormal(L, d0, d1, h, nSlope) + Ft.Dot(h1.c[j].V());
      }
      // the energy correction of a massless coordinate (design section 3 b): per part, its contacts' stored change, its own (MasslessStoredChange) and the step's losses on those
      // contacts, less the work the contacts' forces do on the balls; by the contacts' own energy books (every contact's forces on the balls and on the part, its mean reaction qf,
      // do minus its stored change and loss) that mismatch is the part's stored change less the work its contacts' mean reaction does on it (mlWork). It is added to the balls
      // touching the part as a Gonzalez correction in the mass metric, the part's weight 0: the ball, the only body with mass, pays the blade's energy. In 1-D the ball's force is
      // then (dU + dV + loss) / dc (paper_kk.py). Its full slope goes in Newton's Jacobian (the mismatch's through mlWg, the metric's through the balls' moves)
      void MasslessEnergy(const double *xv, const V3 *dc, V3 *F, const Jac J, const double h)
      {
         for (int p = 0; p < np; p++)
         {
            bool ml = false;
            for (int c = coordOff[p]; c < coordOff[p] + part[p]->NumCoords(); c++)
               ml = ml || Massless(c);
            if (!ml)
               continue;
            const double dV = part[p]->MasslessStoredChange(xv, partOff[p], nullptr), mis = dV - mlWork[p];
            int n = 0;
            for (int i = 0; i < nb; i++)
            {
               bool touches = false;
               for (int k = 0; k < ni && !touches; k++)
                  touches = ie[k].active && item[k].a == i && item[k].b < 0 && shape[item[k].s] != nullptr && shape[item[k].s]->part == p;
               if (!touches || ball[i].held)
                  continue;
               for (int a = 0; a < 3; a++)
               {
                  mlGm[n + a] = 0.0;
                  mlDq[n + a] = a == 0 ? dc[i].x : a == 1 ? dc[i].y : dc[i].z;
                  mlIm[n + a] = 1.0 / ball[i].m;
               }
               n += 3;
            }
            if (n == 0)
               continue;
            Gonzalez(mlGm, mis, 16.0 * 2.220446049250313e-16 * (std::fabs(dV) + std::fabs(mlWork[p])), mlDq, mlIm, n, set.gonzalezMass, mlOut);
            // its slope (with the Jacobian): out_a = cf W_a dq_a, cf = mis / qq, qq = sum_a W_a dq_a^2 (W the metric's weights, as Gonzalez's), so on ball row a over unknown u
            // h W_a (dq_a dcf/du + cf [u = a]), dcf/du = (dmis/du - cf dqq/du) / qq, dqq/du = 2 W_u dq_u on the balls' own moves; dmis/du = the part's stored change's slope less
            // mlWork's (mlWg). The smooth law's slope inside the rounding band Gonzalez leaves out too
            double cfS = 0.0, qqS = 0.0;
            const auto Wt = [&](const int a) { return !set.gonzalezMass ? mlIm[a] : mlIm[a] > 0.0 ? mlIm[0] / mlIm[a] : 0.0; };
            if (J)
            {
               for (int a = 0; a < n; a++)
                  qqS += mlDq[a] * Wt(a) * mlDq[a];
               if (qqS > 1e-300)
               {
                  cfS = mis / qqS;
                  double *const dm = mlDmis;
                  for (int u = 0; u < nUnk; u++)
                     dm[u] = 0.0;
                  part[p]->MasslessStoredChange(xv, partOff[p], dm);
                  const double *const wg = (const double *)mlWg + (size_t)p * jStride;
                  for (int u = 0; u < nUnk; u++)
                     dm[u] -= wg[u];
                  int s = 0;
                  for (int i = 0; i < nb; i++)
                  {
                     bool touches = false;
                     for (int k = 0; k < ni && !touches; k++)
                        touches = ie[k].active && item[k].a == i && item[k].b < 0 && shape[item[k].s] != nullptr && shape[item[k].s]->part == p;
                     if (!touches || ball[i].held)
                        continue;
                     for (int a = 0; a < 3; a++)
                        dm[6 * i + a] -= cfS * 2.0 * Wt(s + a) * mlDq[s + a];
                     s += 3;
                  }
                  for (int u = 0; u < nUnk; u++)
                     dm[u] /= qqS;   // (dcf/du)
               }
            }
            n = 0;
            for (int i = 0; i < nb; i++)
            {
               bool touches = false;
               for (int k = 0; k < ni && !touches; k++)
                  touches = ie[k].active && item[k].a == i && item[k].b < 0 && shape[item[k].s] != nullptr && shape[item[k].s]->part == p;
               if (!touches || ball[i].held)
                  continue;
               const V3 corr(mlOut[n], mlOut[n + 1], mlOut[n + 2]);
               F[i] = F[i] - corr;
               if (J && qqS > 1e-300)
                  for (int a = 0; a < 3; a++)
                  {
                     const int r = 6 * i + a;
                     const double w = h * Wt(n + a);
                     for (int u = 0; u < nUnk; u++)
                        J[r][u] += w * mlDq[n + a] * mlDmis[u];
                     J[r][r] += w * cfS;
                  }
               if (ImpOn())   // (test tooling: booked on the ball's first contact with the part, the force it corrects)
                  for (int k = 0; k < ni; k++)
                     if (ie[k].active && item[k].a == i && item[k].b < 0 && shape[item[k].s] != nullptr && shape[item[k].s]->part == p)
                     {
                        impIt[4 * (size_t)k] = impIt[4 * (size_t)k] - corr;
                        break;
                     }
               n += 3;
            }
         }
      }

      // VPX_GROUP_JAC_FILE: one round's lines (the format at JacFile), from JacAna and the three difference Jacobians this round formed; stack buffers only
      void JacFileRound(const double h, const int round, const double rn)
      {
         FILE *const f = JacFile();
         const Jac Ja = JacAna(), F1 = JacFd(), F10 = JacFd10(), F100 = JacFd100();
         fprintf(f, "JACQ t %u ms step %ld h %.6g us round %d rn %.6g\n", phaseMs, books.steps + 1, h * 1e6, round, rn);   // (step: the group's step being solved, its books' count + 1)
         const auto ent = [&](const int r, const int c) { fprintf(f, " %.9g/%.9g/%.9g/%.9g", Ja[r][c], F1[r][c], F10[r][c], F100[r][c]); };
         fputs(jacFileCon.c_str(), f);   // (static features piece 4c: the contacts, then the balls' rows against every ball)
         for (int b = 0; b < nb; b++)
            for (int j = 0; j < nb; j++)
               for (int a = 0; a < 6; a++)
               {
                  fprintf(f, "  jacb b%d b%d r%d:", b, j, a);
                  for (int c = 0; c < 6; c++)
                     ent(6 * b + a, 6 * j + c);
                  fprintf(f, "\n");
               }
         for (int p = 0; p < np; p++)
            for (int c = 0; c < part[p]->NumCoords(); c++)
            {
               const int i = coordOff[p] + c, qi = cUnk[i];
               if (qi < 0)
                  continue;
               fprintf(f, "  jac p%d c%d q%d (round %d): qq", p, c, i, round);
               ent(qi, qi);
               fprintf(f, "\n");
               for (int b = 0; b < nb; b++)
                  for (int side = 0; side < 2; side++)   // 0: the coordinate's row against the ball's unknowns; 1: the ball's rows against the coordinate
                  {
                     fprintf(f, "    %s b%d:", side == 0 ? "row q vs" : "col q in", b);
                     for (int a = 0; a < 6; a++)
                        side == 0 ? ent(qi, 6 * b + a) : ent(6 * b + a, qi);
                     fprintf(f, "\n");
                  }
            }
         fflush(f);
      }
      // Settings::jacMode: the residual's Jacobian at x by central differences, into jacFd (diagnostic; overwrites ie[], so an Eval at x must follow).
      // scale, out (VPX_GROUP_JAC_FILE): the difference step times scale, into out (JacFd10, JacFd100); default the solve's own: step x 1 into jacFd
      void NumericJacobian(double h, const double scale = 1.0, const Jac out = Jac())
      {
         const int nU = nUnk;
         double *const xp = xpS, *const rp = rpS, *const rm = rmS;
         const Jac jacFd = out ? out : JacFd();
         for (int c = 0; c < nU; c++)
         {
            for (int a = 0; a < nU; a++)
               xp[a] = x[a];
            const bool spin = c < 6 * nb && c % 6 >= 3;
            const double e = scale * (spin ? 1e-6 * (std::fabs(x[c]) + 1.0) : 1e-7 * (std::fabs(x[c]) + 1e-6));
            xp[c] = x[c] + e;
            touchStats.evFd += 2;
            const bool okP = Eval(h, xp, rp, nullptr, false);
            xp[c] = x[c] - e;
            const bool okM = Eval(h, xp, rm, nullptr, false);
            for (int r = 0; r < nU; r++)
               jacFd[r][c] = okP && okM ? (rp[r] - rm[r]) / (2.0 * e) : 0.0;
         }
      }

      // A step no solve can do: the implicit equation has no root (the energy has a step in it within the move, so the force that closes the energy grows as e / |dq| however short the step), or a
      // path that will not form. The same state would fail again for ever, so time goes on with the only law that needs no solve, the energy: every body takes the move the solve would have started
      // from (its speed and the force at the solve's first guess, one explicit round, stable within the step rule's omega h) with the path's elements kept, and whatever that costs in stored energy and height
      // is paid by all the speeds together (the discrete gradient's correction: the change acts along the motion). Energy that falls is booked as a loss, so nothing can be gained. What the speeds cannot pay
      // is taken shorter; speeds too small to pay for any move turn back: no move, no change in energy. The next step starts from a new state and goes back to the solve.
      double EnergyStepCore(const double hTry)
      {
         struct InEnergy { bool &f; explicit InEnergy(bool &b) : f(b) { f = true; } ~InEnergy() { f = false; } } inEnergy(histInEnergy);
         struct EsStamp { long &e; const long &s; ~EsStamp() { e = s; } } esStamp { energyStamp, stamp };   // (reads piece 1: the stamp it leaves, the counters' reason)   // (diagnostics: the history's label)
         const NearOff nearOff(nearOn);
         nearAll = true;   // (its explicit moves are not checked against a list: every piece)
         const double E0 = Energy();
         Ball *const b0 = esB0;
         Item *const i0 = esI0;
         V3 *const a0 = esA0, *const al0 = esAl0;
         const Books bk0 = books;
         for (int i = 0; i < nb; i++)
         {
            b0[i] = ball[i];
            a0[i] = aLast[i];
            al0[i] = alphaLast[i];
         }
         for (int k = 0; k < ni; k++)
            i0[k] = item[k];
         for (int p = 0; p < np; p++)
            part[p]->SaveState();
         const auto Restore = [&]() {
            for (int i = 0; i < nb; i++)
            {
               ball[i] = b0[i];
               aLast[i] = a0[i];
               alphaLast[i] = al0[i];
            }
            for (int k = 0; k < ni; k++)
               item[k] = i0[k];
            for (int p = 0; p < np; p++)
               part[p]->RestoreState();
            books = bk0;
            stamp++;
            lastBump = 1;   // (s8d: an energy step's restore: a carry formed before it is stale)
         };
         const auto Done = [&]() {
            for (int p = 0; p < np; p++)
               part[p]->AfterEnergyStep();
         };
         double *const Res = esRes;
         double h = hTry;
         for (int tries = 0; tries < 12; tries++, h *= 0.5)
         {
            partEvalFailed = false;
            const bool begun = BeginAttempt(h);
            for (int p = 0; p < np && begun; p++)
               part[p]->HoldArcs();
            bool formed = begun && (touchStats.evEnergy++, Eval(h, x, Res, nullptr, trialCached));
            if (formed)   // one explicit round: the force at the guess, the bodies' own masses in place of Newton's matrix
            {
               for (int i = 0; i < nb; i++)
                  for (int a = 0; a < 3; a++)
                  {
                     x[6 * i + a] -= Res[6 * i + a] * h / (2.0 * ball[i].m);
                     x[6 * i + 3 + a] -= Res[6 * i + 3 + a] / ball[i].I();
                  }
               for (int p = 0; p < np; p++)
                  part[p]->ExplicitMove(Res, partOff[p], h, x);
               for (int i = 0; i < nb && formed; i++)
                  formed = x[6 * i] * x[6 * i] + x[6 * i + 1] * x[6 * i + 1] + x[6 * i + 2] * x[6 * i + 2] <= set.maxMoveM * set.maxMoveM;
               formed = formed && InRange(x) && StopExcess() <= 0.0 && (touchStats.evEnergy++, Eval(h, x, Res, nullptr, trialCached));
            }
            if (formed)
            {
               Accept(h, false);
               const double ex = Energy() - E0;
               double K = 0.0;
               for (int i = 0; i < nb; i++)
                  if (!ball[i].held)
                     K += 0.5 * ball[i].m * ball[i].v.Dot(ball[i].v) + 0.5 * ball[i].I() * ball[i].w.Dot(ball[i].w);
               for (int p = 0; p < np; p++)
                  K += part[p]->KineticJ();
               if (!(ex < K) && tries < 11)   // it cannot be paid: shorter (the path keeps its elements, so the energy has no step in it now)
               {
                  Restore();
                  continue;
               }
               if (!(ex < K))   // the speeds are too small to pay for any move
               {
                  Restore();
                  for (int i = 0; i < nb; i++)
                     if (!ball[i].held)   // (a held ball's speed is given)
                        ball[i].v = ball[i].v * -1.0;
                  for (int p = 0; p < np; p++)
                     part[p]->ScaleSpeeds(-1.0);
                  Done();
                  books.steps++;
                  books.energySteps++;
                  books.energyBounces++;
                  return hTry;
               }
               if (ex > 0.0)
               {
                  const double s = std::sqrt(1.0 - ex / K);
                  for (int i = 0; i < nb; i++)
                     if (!ball[i].held)
                     {
                        ball[i].v = ball[i].v * s;
                        ball[i].w = ball[i].w * s;
                     }
                  for (int p = 0; p < np; p++)
                     part[p]->ScaleSpeeds(s);
               }
               if (Energy() - E0 > 1e-9)   // (paid only to rounding: a change too large for the speeds to close)
               {
                  Restore();
                  if (tries < 11)
                     continue;
                  for (int i = 0; i < nb; i++)
                     if (!ball[i].held)
                        ball[i].v = ball[i].v * -1.0;
                  for (int p = 0; p < np; p++)
                     part[p]->ScaleSpeeds(-1.0);
                  Done();
                  books.steps++;
                  books.energySteps++;
                  books.energyBounces++;
                  return hTry;
               }
               const Books after = books;
               books = bk0;
               books.steps = after.steps;
               books.hMinUsed = after.hMinUsed;
               books.maxDepthM = after.maxDepthM;
               books.through = after.through;
               books.energySteps++;
               books.partLossJ += E0 - Energy();   // (only energy that has gone: what the speeds paid is closed to rounding)
               Done();
               stamp++;
               lastBump = 1;
               return h;
            }
            Restore();
         }
         // no move can be formed at any length (a force that cannot be formed at all): the balls go on by their speeds alone, the path follows them, and the same closure applies; what cannot be paid turns back
         Restore();
         for (int i = 0; i < nb; i++)
         {
            if (ball[i].held)   // (its given move)
            {
               ball[i].c = ball[i].c + ball[i].Given(hTry);
               ball[i].v = ball[i].v + ball[i].heldA * hTry;
            }
            else
               ball[i].c = ball[i].c + ball[i].v * hTry;
            ball[i].adds++;
            if (ball[i].finderQ != nullptr && acceptedAt != nullptr)
               acceptedAt(ball[i].finderQ, ball[i].c);
         }
         for (int p = 0; p < np; p++)
            part[p]->BallsMoved(ball, nb);
         stamp++;
         {
            const double ex = Energy() - E0;
            double K = 0.0;
            for (int i = 0; i < nb; i++)
               if (!ball[i].held)
                  K += 0.5 * ball[i].m * ball[i].v.Dot(ball[i].v) + 0.5 * ball[i].I() * ball[i].w.Dot(ball[i].w);
            for (int p = 0; p < np; p++)
               K += part[p]->KineticJ();
            if (!(ex < K))
            {
               Restore();
               for (int i = 0; i < nb; i++)
                  if (!ball[i].held)
                     ball[i].v = ball[i].v * -1.0;
               for (int p = 0; p < np; p++)
                  part[p]->ScaleSpeeds(-1.0);
               books.energyBounces++;
            }
            else if (ex > 0.0)
            {
               const double sf = std::sqrt(1.0 - ex / K);
               for (int i = 0; i < nb; i++)
                  if (!ball[i].held)
                  {
                     ball[i].v = ball[i].v * sf;
                     ball[i].w = ball[i].w * sf;
                  }
               for (int p = 0; p < np; p++)
                  part[p]->ScaleSpeeds(sf);
            }
            books.partLossJ += E0 - Energy();
         }
         Done();
         books.steps++;
         books.energySteps++;
         books.energyFree++;
         stamp++;
         lastBump = 1;
         return hTry;
      }

      // The start of an attempt: the law of each touch, the first guess
      bool BeginAttempt(double h)
      {
         EpScope eps(epBegin);   // (VPX_EVAL_PROF)
         PhaseScope ps(phBegin);
         const int nU = nUnk = NumUnk();
         rdSer++;   // (pr: the reads' inputs change here)
         edgeAtt++;   // (friction_edge: every group's mode is set again at its first Eval of this attempt)
         edAttStops = edAttG2S = edAttS2G = edAttHeld = edAttGuess = 0;
         edAttJump = 0.0;
         BuildNear(h);
         // energy skip test: one trip through the items (runs/2026-11-15-finder-P6b2/paper_stage3.md section 1). A ball is own when all its ball-pair and moving-part items are
         // skipped by the cycle's speed. A ball's static items not touching and not skipped by it are deferred; after the trip, an own ball's are tested on its own bound (OwnFar)
         const bool oneTrip = !farOff && skNb == nb;
         farH = h;
         farTrOwn.assign((size_t)nb, -1.0);
         farOwnV0.assign((size_t)nb, 0.0);
         farOwnA.assign((size_t)nb, 0.0);
         farTrMain.assign((size_t)nb, 0.0);
         for (int i = 0; oneTrip && i < nb; i++)
            farTrMain[(size_t)i] = TravShare(i, h);   // (rule 8: each ball's share once per attempt)
         if (oneTrip)
         {
            skOwn.assign((size_t)nb, 1);
            for (int p = 0; p < np; p++)   // (a ball a part pushes directly is not own: rule 3, brief_aftercheck2)
               for (int i = 0; i < nb; i++)
                  if (part[p]->PushesBall(i))
                     skOwn[(size_t)i] = 0;
            skEs.assign((size_t)nb, -1.0);
            skDef.clear();
            skDefH.clear();
            skipTripAttempts++;
            skipTripItems += ni;
         }
         for (int k = 0; k < ni; k++)
         {
            // the start read: the step start's (no copy); a listed part contact's on its cycle list, once per step (reads piece 1); else probed
            Hit hq;
            const bool fromNow = NowListed(k, ReadStats::kAttempt);   // (s8c: a listed part's too: its step start's read on its cycle list)
            if (fromNow && item[k].gapSkip)   // StepListDesign 8 (s8b): untouched at its step's start by its bound; test (b) once, at this step's first (longest) attempt
            {
               const Item &ik = item[k];
               if (!ik.gapTested)
               {
                  ik.gapTested = true;
                  ik.gapH = h;
                  ik.gapFar = KeptFarAt(k, h);
               }
               if (ik.gapFar && !farOff && h <= ik.gapH)
               {
                  KeptFar(k);
                  continue;
               }
               ik.gapSkip = false;   // (not far by the bound, or the far test's second solve, farOff, which takes every item: read now at the step start's positions)
               StartReadKept(k, KeptReach(k));
               KeptRenew(k, hNow[k], true);
            }
            bool once = fromNow;   // (the law below: taken once per step from an unchanged start read)
            const Hit *h0p = &hq;
            if (fromNow)
               h0p = &hNow[k];
            else
            {
               ProbeStartOf(k, hq);   // (hit_event: a frozen member's frame)
               readStats.probed[ReadStats::kAttempt]++;
            }
            const Hit &h0 = *h0p;
            if (set.compactContact)
               CompactBegin(k, h0, fromNow);   // (compact_contact: this attempt's record, or none; brief_heldC: a slide mesh's start read on its cycle list)
            d0s[k] = h0.delta;
            h0s[k] = h0;   // the whole start read (Hit's own copy: every field, so no reader of h0s sees a field left from an earlier attempt)
            farNow[k] = !farOff && OutOfReach(k, item[k], h0.delta, h, h0);
            if (farNow[k])
               continue;
            if (oneTrip)
            {
               if (item[k].b < 0 && item[k].s >= 0 && shape[item[k].s] != nullptr && shape[item[k].s]->part < 0)
               {
                  if (!item[k].touching)
                  {
                     skDef.push_back(k);
                     skDefH.push_back(h0);
                     continue;
                  }
               }
               else   // (a ball pair or a moving part not skipped: it can feed both its balls in the step)
               {
                  skOwn[(size_t)item[k].a] = 0;
                  if (item[k].b >= 0)
                     skOwn[(size_t)item[k].b] = 0;
               }
            }
            law[k] = item[k];
            if (!item[k].touching)
               TakeLawOnce(k, h0, once);
         }
         if (oneTrip)   // (the law is per item: taking it after the trip changes no sum)
         {
            skipDeferred += (long long)skDef.size();
            for (size_t j = 0; j < skDef.size(); j++)
            {
               const int k = skDef[j];
               if (skOwn[(size_t)item[k].a] && OwnFar(k, item[k], d0s[k], skDefH[j], h))
               {
                  farNow[k] = true;
                  continue;
               }
               law[k] = item[k];
               TakeLawOnce(k, skDefH[j], nowStamp == stamp);   // (s8c: only static items are deferred: their start read is hNow)
            }
         }
         for (int i = 0; nf > 0 && i < nb; i++)
            fieldE0[i] = ball[i].fieldScale != 0.0 ? FieldEnergy(ball[i]) : 0.0;
         for (int i = 0; i < nb; i++)
         {
            // the first guess: the last step's accelerations carried on, or in the stop search this step's own from its last solve (a guess only: the solve's
            // answer does not depend on it)
            const V3 &ag = warmOn ? warmA[i] : aLast[i], &alg = warmOn ? warmAl[i] : alphaLast[i];
            const V3 g0 = ball[i].held ? ball[i].Given(h) : (ball[i].v + ag * (0.5 * h)) * h, w0 = ball[i].held ? V3() : alg * h;
            x[6 * i] = g0.x; x[6 * i + 1] = g0.y; x[6 * i + 2] = g0.z;
            x[6 * i + 3] = w0.x; x[6 * i + 4] = w0.y; x[6 * i + 5] = w0.z;
         }
         if (eventMode && set.squashFirst)   // (squash_first, HitCostDesign E2: the balls' normal moves from their contacts' normal rows; a start guess only)
            SquashFirst(h);
         for (int p = 0; p < np; p++)
         {
            part[p]->guessAccel = set.partGuessAccel;
            part[p]->gripInStep = set.gripInStep;
            part[p]->WipeAttemptWork();   // (an attempt's own values start afresh: PartRecords)
            if (!part[p]->BeginStep(ball, nb, h, x, partOff[p]))
            {
               failWhy = 'P';
               return false;
            }
         }
         CoordsNow();
         if (anyMassless)
            MasslessGuess(h);
         for (int it = 0; !InRange(x); it++)   // a first guess past a layer's range is shortened
         {
            if (it == 60)
            {
               failWhy = 'G';
               return false;
            }
            for (int a = 0; a < nU; a++)
               x[a] *= 0.5;
            PinHeld(h);
         }
         return true;
      }
      // squash_first (HitCostDesign E2; paper runs/2026-12-04-hitcost forma6.scalar, formD.py): each ball not held whose pressed contacts (start depth > 0) are all static
      // surfaces on their frozen frame (an event point's members: depth d1 = d0 - grad n . dc exactly, FrozenShift), and that touches no part and no
      // ball: its move along each contact's normal n solved from that normal row alone, m (2 s / h - 2 v0 . n) = h (N(d0, d1) grad + m g . n + the other pressed contacts'
      // normal forces along n, held per sweep), s = n . dc, the tangential move held at the carried guess. N = max(0, fe + fd), the solve's own normal law (Eval: the chord fe,
      // the damping cD dd / h with damping_integral's means, or the committed forms), its slope dN/dd1 = kc + d(cD dd)/dd1 / h (damping_integral 0: the coefficient's own
      // slope left out). Scalar Newton per contact to m max(|v1n|, 1) |dv1n| < 1e-9 J, Gauss-Seidel sweeps over a ball's contacts (one sweep for one contact). A start guess
      // only: a ball whose solve does not converge keeps the carried guess (counted)
      void SquashFirst(const double h)
      {
         thread_local std::vector<int> sk;
         thread_local std::vector<double> nk;
         thread_local std::vector<Law::Pt> p0q;   // each solved contact's start point (d0s), once per squash solve (contactlaw.h)
         p0q.resize((size_t)ni);
         const auto normal = [&](const int k, const V3 &dcv, double &slope) -> double {
            touchStats.hitSqEvals++;
            const Item &L = law[k];
            const Hit &h0 = h0s[k];
            const double d0 = d0s[k], d1 = d0 - h0.grad * h0.n.Dot(dcv), dd = d1 - d0;
            const Law::Path P = L.PathOf(p0q[(size_t)k], L.At(d1));   // (the start point once per squash solve: p0q)
            double fe, kc;
            L.ElasticP(P, fe, kc);
            double cD = 0.0, cS = 0.0;   // cS: d(cD dd)/dd1
            if (set.dampingIntegral)
               L.DampingP(P, fe, kc, cD, cS);   // the law's normal-only entry (contactlaw.h)
            else
            {
               const double dm = 0.5 * (d0 + d1);
               if (L.gammaKK > 0.0)
               {
                  double j = 0.0;
                  cD = L.KKStepMid(d0, d1, dm, j);
                  if (dm > 0.0 && L.normalLoss && L.tanDelta > 0.0)
                     cD += L.tanDelta * std::sqrt(1.5 * L.F(dm) * L.mRed / dm);
               }
               else
                  cD = L.DampC(dm, fe);
               cS = cD;
            }
            const double N = fe + cD * dd / h;
            if (!(N > 0.0))
            {
               slope = 0.0;
               return 0.0;
            }
            slope = kc + cS / h;
            return N;
         };
         for (int i = 0; i < nb; i++)
         {
            const Ball &B = ball[i];
            if (B.held)
               continue;
            sk.clear();
            bool ok = true;
            for (int k = 0; k < ni && ok; k++)
            {
               const Item &it = item[k];
               if (farNow[k] || (it.a != i && it.b != i) || d0s[k] <= 0.0)
                  continue;
               ok = it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && shape[it.s]->part < 0 && k < (int)evFz.size() && evFz[(size_t)k].on;
               sk.push_back(k);
               p0q[(size_t)k] = law[k].AtHeld(d0s[k]);   // (held: the step's start point, piece 1d)
            }
            if (!ok || sk.empty())
               continue;
            const V3 keep(x[6 * i], x[6 * i + 1], x[6 * i + 2]);
            V3 dc = keep;
            const double m = B.m;
            nk.assign(sk.size(), 0.0);
            bool conv = false;
            for (int sweep = 0; sweep < 8 && ok; sweep++)
            {
               for (size_t a = 0; a < sk.size() && sk.size() > 1; a++)   // (the contacts' normal forces at the sweep's start: the others' are held in each scalar solve)
               {
                  double sl = 0.0;
                  nk[a] = normal(sk[a], dc, sl);
               }
               bool still = true;
               for (size_t a = 0; a < sk.size() && ok; a++)
               {
                  const int k = sk[a];
                  const V3 &n = h0s[k].n;
                  const double g = h0s[k].grad, v0n = B.v.Dot(n);
                  double fo = m * set.g.Dot(n);
                  for (size_t b = 0; b < sk.size(); b++)
                     if (b != a)
                        fo += nk[b] * h0s[sk[b]].grad * h0s[sk[b]].n.Dot(n);
                  double s = n.Dot(dc);
                  bool done1 = false;
                  for (int itn = 0; itn < 30; itn++)
                  {
                     double sl = 0.0;
                     const double N = normal(k, dc, sl);
                     const double r = m * (2.0 * s / h - 2.0 * v0n) - h * (N * g + fo);
                     const double dr = 2.0 * m / h + h * g * g * sl;
                     double ds = -r / dr;
                     if (law[k].cL > 0.0)   // (the layer's range: the depth stays under its thickness)
                        while (d0s[k] - g * (s + ds) >= law[k].hL * (1.0 - 1e-6) && std::fabs(ds) > 1e-15)
                           ds *= 0.5;
                     s += ds;
                     dc = dc + n * ds;
                     if (!std::isfinite(s))
                     {
                        ok = false;
                        break;
                     }
                     if (m * std::max(std::fabs(2.0 * s / h - v0n), 1.0) * std::fabs(2.0 * ds / h) < 1e-9)
                     {
                        done1 = true;
                        still = still && itn == 0;
                        break;
                     }
                     still = false;
                  }
                  ok = ok && done1;
               }
               if (ok && still)
               {
                  conv = true;
                  break;
               }
               if (ok && sk.size() == 1)   // (one contact: its scalar solve is the whole solve)
               {
                  conv = true;
                  break;
               }
            }
            if (!conv)
            {
               touchStats.hitSqFail++;
               continue;   // (the carried guess kept)
            }
            touchStats.hitSqBalls++;
            x[6 * i] = dc.x;
            x[6 * i + 1] = dc.y;
            x[6 * i + 2] = dc.z;
         }
      }
      // a held ball's unknowns: its given move, spin 0 (its rows keep them: residual 0, a row and column of their own)
      void PinHeld(const double h)
      {
         for (int i = 0; i < nb; i++)
            if (ball[i].held)
            {
               const V3 g = ball[i].Given(h);
               x[6 * i] = g.x; x[6 * i + 1] = g.y; x[6 * i + 2] = g.z;
               x[6 * i + 3] = x[6 * i + 4] = x[6 * i + 5] = 0.0;
            }
      }

      // Solve one step of h from the state now (the end values stay in x and ie[])
      // shared_finder re-engage (build 3): a surface the ball's inside check found joins as a skipped contact (far) when the step's path can reach its box (the owner's test), with no re-run
      // of its own: the check after the solve (FarStillFar) runs the attempt again only when a skipped contact is reached. Finds made by the checks' own probes are joined the same way and
      // tested by FarStillFar again, so nothing found is left at the step's end.
      bool Solve(double h)
      {
         EpScope eps(epSolveIn);   // (VPX_EVAL_PROF)
         nearAll = false;
         // VPX_CHECK_PROFILE (timeJoins, set by the owner; diagnostics only): an attempt run again in a step with a join (FarStillFar reached a contact, or a join after an all-in attempt)
         const auto t = [&]() { return timeJoins ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point(); };
         const auto timedRerun = [&](const std::chrono::steady_clock::time_point t0) {
            if (timeJoins && joinRounds > 0)
            {
               joinRerunNs += std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
               joinReruns++;
            }
         };
         for (;;)
         {
            if (stopInside)
               return false;
            farOff = false;
            const bool ok0 = SolveOnce(h);
            Joined(ok0);   // (joined as skipped contacts; a failed attempt halves the step with them in)
            if (!ok0 || stopInside)
               return false;
            bool again = false;
            for (;;)
            {
               if (!FarStillFar(x))
               {
                  const auto t0 = t();
                  touchStats.atCause = TouchStats::kCFar;
                  farResolves++;
                  farOff = true;
                  const bool ok = SolveOnce(h);
                  farOff = false;
                  timedRerun(t0);
                  const bool joinedNow = Joined(ok);
                  if (stopInside)
                     return false;
                  if (joinedNow)
                  {
                     touchStats.atCause = TouchStats::kCJoin;
                     again = true;   // found in the all-in attempt: the attempt again, its new contacts classified at its start
                     break;
                  }
                  return ok;   // (its lists hold every piece)
               }
               if (!NearStillNear(x, h))   // a ball centre outside its query volume: its re-query (CycleStillInside), the attempt again
               {
                  touchStats.atCause = TouchStats::kCNear;
                  again = true;
                  break;
               }
               const bool joinedNow = Joined(true);   // (the converged attempt's end)
               if (stopInside)
                  return false;
               if (!joinedNow)
                  return true;
               // found by the checks' own probes: joined as skipped contacts, tested by FarStillFar again
            }
            if (again)
               continue;
         }
      }
      // shared_finder re-engage: the owner's join after an attempt (midJoin); true = a shape was added, run the attempt again. Bounded per step (kJoinRounds): past it, a fault logged once per table use.
      // solved: the attempt converged (its end is checked against each ball's reach; a failed attempt's is not: its x is a leftover trial)
      bool Joined(const bool solved)
      {
         if (!midJoin)
            return false;
         if (joinRounds >= kJoinRounds)
         {
            if (midJoin(false, solved) < 0)
               joinCapHit++;   // (the owner logs it as a fault after the cycle's steps)
            return false;
         }
         if (midJoin(true, solved) <= 0)
            return false;
         joinRounds++;
         return true;
      }
      // diagnostics, off by default (VPX_GROUP_ROUND_TRACE=1): each round of an attempt, the residual by row in speed units and the parts' row terms; the first failed attempt of a step kept in failRoundBuf
      static bool RoundTraceOn() { static const bool on = []() { const char *const e = getenv("VPX_GROUP_ROUND_TRACE"); return e != nullptr && atoi(e) != 0; }(); return on; }
      bool searchTrace = false;
      std::string searchBuf;
      static bool SearchTraceOn() { static const bool on = []() { const char *const e = getenv("VPX_GROUP_SEARCH_TRACE"); return e != nullptr && atoi(e) != 0; }(); return on; }
      bool SolveOnce(double h)   // (the attempt counters by cause around SolveOnceT)
      {
         TouchStats &ts = touchStats;
         const int c = ts.atCause;
         const long e0 = ts.solveEvals;
         const bool ok = SolveOnceT(h);
         const long e = ts.solveEvals - e0;
         ts.atN[c]++;
         if (!ok)
         {
            ts.atFailN++;
            ts.atFailEv += e;
         }
         if (ts.atLastCause >= 0)
            ts.atPend[ts.atLastCause] += ts.atLastEv;
         ts.atLastCause = c;
         ts.atLastEv = e;
         return ok;
      }
      bool SolveOnceT(double h)
      {
         if (ClampFile() == nullptr)
            return SolveOnceCore(h);
         clampAttempt++;
         clampRetake = false;
         const bool ok = SolveOnceCore(h);
         if (!ok)
            clampFails++;
         char ln[120];
         snprintf(ln, sizeof ln, "A att %d h %.4g us %s\n", clampAttempt, h * 1e6, ok ? "converged" : "failed");
         clampStep += ln;
         return ok;
      }
      // VPX_GROUP_CLAMP_TRACE: the step's rounds to the file if it took more than 10 rounds or an attempt failed, and it had a carried surface's contact
      void ClampFlush()
      {
         if (clampStep.find("  c k ") != std::string::npos && (clampRounds > 10 || clampFails > 0))
         {
            fprintf(ClampFile(), "S t %u step %ld attempts %d rounds %d failed %d\n%s", phaseMs, phaseStep + 1, clampAttempt, clampRounds, clampFails, clampStep.c_str());
            fflush(ClampFile());
         }
         clampStep.clear();
         clampAttempt = clampRounds = clampFails = 0;
      }
      bool SolveOnceCore(double h)
      {
         if (RoundTraceOn())
            roundBuf.clear();
         if (ContactTraceNow())
            contactBuf.clear();
         jacWinTry.clear();
         jacWinCon.clear();
         jacWinTryEntries = 0;
         jacNow = set.jacMode != 0 && JacWindowRange() != nullptr ? (JacWindow(phaseMs) ? set.jacMode : 0) : set.jacMode;
         setEvalFailed = false;
         const long long setFail0 = RubberContact::SetFailures();
         if (!BeginAttempt(h))
            return false;
         if (RubberContact::SetFailures() != setFail0)   // (soft_sink: the attempt's start read a failed set solve: the attempt fails, the step halves)
         {
            setEvalFailed = true;
            failWhy = 'D';
            return false;
         }
         const int nU = nUnk;
         const Jac J(jStore, jStride);
         double *const Res = resS, *const stp = stpS;
         bool converged = false;
         int round = 1;
         char *const prevSlip = prevSlipS, *const prevOn = prevOnS;
         double *const xPrev = xPrevS, *const stpPrev = stpPrevS;
         double scalePrev = 0.0, rnPrev = INFINITY;
         double scaleFull = 0.0;           // stick_zone_trial: the move's full scale; its stick-zone candidates szCand[iCand ..] still to try, then the full move
         int nCand = 0, iCand = 0;
         bool fullTried = true;
         int back = 0;
         bool retook = false, candTrial = false;   // (counters only: the move now tried is a line-search retake; a stick-zone candidate)
         bool gripMoved = false, endValuesHere = false;
         bool readFresh = false;   // (reads piece 2: the solve ends on a point its last Eval did not read: the end Eval reads it, no trial cache)
         double lastCh = INFINITY;
         int stallCount = 0, sinceBest = 0;
         double stallMin = 0.0, bestMove = INFINITY;
         trAtt++;   // (VPX_PATCH_TRACE's attempt, round and difference-Jacobian marks)
         for (; round <= set.maxRounds; round++)
         {
            trRound = round;
            jacFileNow = jacNow != 0 && JacFile() != nullptr && JacWindow(phaseMs);   // (VPX_GROUP_JAC_FILE: in the window only)
            if (jacNow != 0)
            {
               trFd = 1;
               NumericJacobian(h);   // into jacFd (the Eval calls it makes are undone by the Eval below)
               if (jacFileNow)   // (VPX_GROUP_JAC_FILE: at 10 and 100 times the step, likewise undone)
               {
                  NumericJacobian(h, 10.0, JacFd10());
                  NumericJacobian(h, 100.0, JacFd100());
               }
               trFd = 0;
            }
            partEvalFailed = false;
            // the quick test (RoundCostDesign W1): after a tiny move, this round's one Eval (with J) is tested first: its residual within tolRes ends the solve there (its J
            // unread), else its J goes on to the solve. One Eval at this x, never a second
            const bool quick = jacNow == 0 && round > 1 && lastCh < set.tolCheckMove && !gripMoved;
            const auto resOk = [&]() {
               double rc = 0.0;
               for (int i = 0; i < nb; i++)
               {
                  const double ic = 1.0 / ball[i].m, iw = ball[i].R / ball[i].I();
                  for (int a = 0; a < 3; a++)
                     rc += Res[6 * i + a] * Res[6 * i + a] * ic * ic + Res[6 * i + 3 + a] * Res[6 * i + 3 + a] * iw * iw;
               }
               rc += CoordRes2(Res, h);
               return rc <= set.tolRes * set.tolRes;
            };
            thread_local std::vector<double> chkRes;   // VPX_CARRY_CHECK: the Eval without J at this x (the old quick Eval), its Res and verdict, against the one Eval's
            bool chkOk = false, chkPass = false;
            const bool chkQuick = quick && CarryCheckOn();
            if (chkQuick)
            {
               chkOk = Eval(h, x, Res, nullptr, trialCached);
               chkPass = chkOk && resOk();
               chkRes.assign(Res, Res + nUnk);
            }
            jacWinDump = jacNow != 0 && jacWinLines < 2000 && JacWindow(phaseMs);
            if (jacWinDump)   // VPX_GROUP_JAC_WINDOW: the balls at the start and this round's move (read only)
            {
               jacWinCon.clear();
               char ln[300];
               for (int i = 0; i < nb; i++)
               {
                  snprintf(ln, sizeof ln, "  ball %d v (%.5g %.5g %.5g) m/s w (%.5g %.5g %.5g) rad/s move (%.5g %.5g %.5g) um unknowns 3-5 (%.5g %.5g %.5g)\n", i, ball[i].v.x, ball[i].v.y, ball[i].v.z,
                           ball[i].w.x, ball[i].w.y, ball[i].w.z, x[6 * i] * 1e6, x[6 * i + 1] * 1e6, x[6 * i + 2] * 1e6, x[6 * i + 3], x[6 * i + 4], x[6 * i + 5]);
                  jacWinCon += ln;
               }
            }
            clampDump = ClampFile() != nullptr;
            clampCon.clear();
            jacFileDump = jacFileNow;   // (VPX_GROUP_JAC_FILE: the contacts' kinds of this round's Eval)
            jacFileCon.clear();
            const long guessBefore = edAttGuess;
            guessSwitchNow = set.frictionEdge && set.edgeGuessSwitch && round == 1;   // (edge_guess_switch: round 1's Eval, at the first guess, only)
            const long outBefore = RubberContact::g_trialOut;   // (StepListDesign 9d: a trial point of this Eval beyond a ball's energy reach, counted by the finder's inside check)
            touchStats.evQuick += quick ? 1 : 0;
            bool evOk = Eval(h, x, Res, J, trialCached);
            const bool pass = quick && evOk && resOk();
            if (chkQuick)
            {
               pieceStats.quickJChk++;
               const bool same = chkOk == evOk && chkPass == pass && std::memcmp(chkRes.data(), Res, sizeof(double) * (size_t)nUnk) == 0;
               if (!same && pieceStats.quickJBad++ == 0)   // (the first: its verdicts and first differing row)
               {
                  int r = 0;
                  while (r < nUnk && std::memcmp(&chkRes[r], &Res[r], sizeof(double)) == 0)
                     r++;
                  PLOGW << "quick J check: the one Eval differs from the Eval without J at the same x (ok " << chkOk << "/" << evOk << ", pass " << chkPass << "/" << pass
                        << ", first Res row " << r << (r < nUnk ? "" : " (none)") << ")";
               }
            }
            if (pass)
            {
               touchStats.lsRetakeOk += retook ? 1 : 0;   // (counters: the move tried was kept)
               touchStats.szOk += candTrial ? 1 : 0;
               touchStats.evQuickOk++;
               converged = true;
               endValuesHere = true;
               clampDump = false;   // (VPX_GROUP_CLAMP_FILE: no dump of a round that ends here)
               break;
            }
            touchStats.evRound++;
            pieceStats.trialOut += RubberContact::g_trialOut != outBefore ? 1 : 0;   // (counted only: the trial is read with the cycle's list as it is)
            guessSwitchNow = false;
            if (evOk && jacNow != 0 && edAttGuess > guessBefore)   // (VPX_GROUP_JAC_MODE only: the differences were of the grip law; again on the switched law, then this Eval again)
            {
               const bool dmpF = jacFileDump, dmpW = jacWinDump, dmpC = clampDump;   // (the dumps stay the first Eval's: the same point, the switched law)
               jacFileDump = jacWinDump = clampDump = false;
               trFd = 1;
               NumericJacobian(h);
               if (jacFileNow)
               {
                  NumericJacobian(h, 10.0, JacFd10());
                  NumericJacobian(h, 100.0, JacFd100());
               }
               trFd = 0;
               partEvalFailed = false;
               evOk = Eval(h, x, Res, J, trialCached);
               jacFileDump = dmpF;
               jacWinDump = dmpW;
               clampDump = dmpC;
            }
            jacFileDump = false;
            jacWinDump = false;
            clampDump = false;
            if (!evOk)
            {
               failWhy = setEvalFailed ? 'D' : partEvalFailed ? 'B' : 'N';
               lastRounds = round;
               return false;
            }
            if (jacNow != 0)
            {
               for (int r = 0; r < nU; r++)
                  for (int c = 0; c < nU; c++)
                  {
                     JacAna()[r][c] = J[r][c];
                     if (jacNow == 2)
                        J[r][c] = JacFd()[r][c];
                  }
               jacRound = round;
            }
            // Line search: the residual in speed units (momentum / m, spin / (I / R)); a Newton move that did not reduce it is taken back and retaken half as
            // long (a solve can otherwise hop between two points where the law has a kink, e.g. the normal force's clamp at zero as a ball leaves).
            double rn = 0.0;
            for (int i = 0; i < nb; i++)
            {
               const double ic = 1.0 / ball[i].m, iw = ball[i].R / ball[i].I();
               for (int a = 0; a < 3; a++)
                  rn += Res[6 * i + a] * Res[6 * i + a] * ic * ic + Res[6 * i + 3 + a] * Res[6 * i + 3 + a] * iw * iw;
            }
            rn += CoordRes2(Res, h);
            rn = std::sqrt(rn);
            if (jacFileNow)   // VPX_GROUP_JAC_FILE (diagnostics, read only): this round's part rows and columns, the solve's own (a) against the differences at 1, 10, 100 x the step
               JacFileRound(h, round, rn);
            if (jacNow != 0 && jacWinLines < 2000 && JacWindow(phaseMs))   // VPX_GROUP_JAC_WINDOW (diagnostics, read only)
            {
               char ln[240];
               snprintf(ln, sizeof ln, "JACWIN t %u ms h %.4g us round %d rn %.6g evals %ld%s\n", phaseMs, h * 1e6, round, rn, evalCount - evalCountRound,
                        round > 1 && !gripMoved && rn > rnPrev * (1.0 - 1e-4) && rn > set.tolV ? " (no drop: backtrack)" : "");
               jacWinTry += ln;
               evalCountRound = evalCount;
               const Jac Ja = JacAna(), Jf = JacFd();
               for (int r = 0; r < nU; r++)
                  for (int c = 0; c < nU; c++)
                  {
                     const double a = Ja[r][c], f = Jf[r][c], d = std::fabs(a - f);
                     if (d > 1e-6 && d > 0.1 * std::max(std::fabs(a), std::fabs(f)))
                     {
                        snprintf(ln, sizeof ln, "  row %s col %s a %.6g f %.6g\n", UnkName(r).c_str(), UnkName(c).c_str(), a, f);
                        jacWinTry += ln;
                        jacWinTryEntries++;
                     }
                  }
            }
            if (ClampFile() != nullptr)   // VPX_GROUP_CLAMP_TRACE: this round's point and verdict (the same test as the line search below), then its contacts
            {
               const bool rej = round > 1 && !gripMoved && rn > rnPrev * (1.0 - 1e-4) && rn > set.tolV && back < 30;
               char ln[200];
               snprintf(ln, sizeof ln, "R t %u step %ld att %d round %d %s %s rn %.6g h %.4g us\n", phaseMs, phaseStep + 1, clampAttempt, round, clampRetake ? "retake" : "move",
                        rej ? "rejected" : "kept", rn, h * 1e6);
               clampStep += ln;
               clampStep += clampCon;
               clampRounds++;
               clampRetake = false;
            }
            bool backHere = false;   // (reads piece 2: x put back to the move's start below, off this round's Eval: a solve ending this round reads it again)
            // (a part's grip changed since the last round: the residual moved for that too, so no comparison this round)
            if (round > 1 && !gripMoved && rn > rnPrev * (1.0 - 1e-4) && rn > set.tolV && back < 30)
            {
               bool ok = false;
               candTrial = false;
               while (!ok && (iCand < nCand || !fullTried || scalePrev > 1e-9))
               {
                  candTrial = iCand < nCand;
                  if (iCand < nCand)   // stick_zone_trial: the next stick-zone candidate, then the full move, then halves of it
                     scalePrev = scaleFull * szCand[iCand++];
                  else if (!fullTried)
                  {
                     scalePrev = scaleFull;
                     fullTried = true;
                  }
                  else
                     scalePrev *= 0.5;
                  for (int a = 0; a < nU; a++)
                     x[a] = xPrev[a] + stpPrev[a] * scalePrev;
                  ok = InRange(x);
               }
               back++;
               if (ok)
               {
                  touchStats.lsRetakes++;   // (counters only)
                  touchStats.szTried += candTrial ? 1 : 0;
                  retook = true;
                  if (round <= kRounds)
                  {
                     RoundDiag rb;
                     rb.scale = scalePrev;
                     rb.back = 1;
                     roundDiag[round - 1] = rb;
                  }
                  clampRetake = true;   // (VPX_GROUP_CLAMP_TRACE: the next round evaluates the shorter move)
                  continue;
               }
               for (int a = 0; a < nU; a++)   // nothing shorter is in range: go on from where the move started
                  x[a] = xPrev[a];
               InRange(x);
               backHere = true;
            }
            if (!backHere)   // (counters only: the move tried is kept)
            {
               touchStats.lsRetakeOk += retook ? 1 : 0;
               touchStats.szOk += candTrial ? 1 : 0;
            }
            retook = candTrial = false;
            back = 0;
            rnPrev = rn;
            RoundDiag rd;
            for (int k = 0; k < ni; k++)
            {
               const bool on = ie[k].d1 > 0.0;
               rd.nActive += ie[k].active ? 1 : 0;
               rd.nSlip += ie[k].slipping ? 1 : 0;
               if (round > 1)
               {
                  rd.nSlipFlip += ie[k].slipping != prevSlip[k] ? 1 : 0;
                  rd.nOnFlip += on != prevOn[k] ? 1 : 0;
               }
               prevSlip[k] = ie[k].slipping;
               prevOn[k] = on;
            }
            for (int a = 0; a < nU; a++)
               stp[a] = -Res[a];
            if (EvalCostOn() && !ECost().smallDone && nU > 0)   // VPX_EVAL_COST (diagnostic, local copies only): once per step, the dense solve of one touching contact's bodies
               EcSmallSolve(J);
            if (nU > 0 && !SolveLinear(J, stp, nU, idxS))
            {
               failWhy = 'L';
               lastRounds = round;
               return false;
            }
            double scale = 1.0;
            for (int i = 0; i < nb; i++)
            {
               const double sc = std::sqrt(stp[6 * i] * stp[6 * i] + stp[6 * i + 1] * stp[6 * i + 1] + stp[6 * i + 2] * stp[6 * i + 2]);
               const double sw = std::sqrt(stp[6 * i + 3] * stp[6 * i + 3] + stp[6 * i + 4] * stp[6 * i + 4] + stp[6 * i + 5] * stp[6 * i + 5]);
               if (sc > set.maxMoveM)
                  scale = std::min(scale, set.maxMoveM / sc);
               if (sw > set.maxSpinStep)
                  scale = std::min(scale, set.maxSpinStep / sw);
            }
            for (int c = 0; c < nCoord; c++)
               if (cUnk[c] >= 0 && ci[c].maxMove > 0.0 && std::fabs(stp[cUnk[c]]) > ci[c].maxMove)
                  scale = std::min(scale, ci[c].maxMove / std::fabs(stp[cUnk[c]]));
            double *const trial = trialS;
            int tries = 0;
            for (; tries < 60; tries++, scale *= 0.5)
            {
               for (int a = 0; a < nU; a++)
                  trial[a] = x[a] + stp[a] * scale;
               if (InRange(trial))
                  break;
            }
            if (tries == 60)
            {
               failWhy = 'R';
               lastRounds = round;
               return false;
            }
            bool moved = true;   // (a Newton move within the tolerance is not taken: the evaluation just made stays the step's end values, no further evaluation)
            double ch = 0.0;
            bool settled = true;
            for (int c = 0; c < nCoord; c++)
               if (cUnk[c] >= 0)
               {
                  const double rate = std::fabs(stp[cUnk[c]]) * scale / h;
                  if (ci[c].settle > 0.0)
                     settled = settled && rate <= ci[c].settle;
                  else
                     ch = std::max(ch, 2.0 * rate * ci[c].reach);
               }
            for (int i = 0; i < nb; i++)
            {
               const double sc = std::sqrt(stp[6 * i] * stp[6 * i] + stp[6 * i + 1] * stp[6 * i + 1] + stp[6 * i + 2] * stp[6 * i + 2]) * scale;
               const double sw = std::sqrt(stp[6 * i + 3] * stp[6 * i + 3] + stp[6 * i + 4] * stp[6 * i + 4] + stp[6 * i + 5] * stp[6 * i + 5]) * scale;
               ch = std::max(ch, std::max(2.0 * sc / h, sw * ball[i].R));
               rd.moveC = std::max(rd.moveC, 2.0 * sc / h);
               rd.moveW = std::max(rd.moveW, sw * ball[i].R);
            }
            moved = !((set.newtonEnergyTol ? NewtonEnergyLeft(stp, scale, h) <= set.newtonELim && !(set.tolEndRes > 0.0 && rn > set.tolEndRes) : ch <= set.tolV) && settled);
            lastCh = ch;
            // stick_zone_trial: the move's convergence and progress measures (ch) stay the full move's; the first trial is the first stick-zone candidate in range
            scaleFull = scale;
            nCand = iCand = 0;
            fullTried = true;
            if (set.stickZoneTrial && !set.frictionEdge && moved)   // (friction_edge: no mode changes inside a step, so no stick-zone trials)
            {
               nCand = StickCandidates(stp, scale, h);
               while (iCand < nCand)
               {
                  const double sc = scale * szCand[iCand++];
                  for (int a = 0; a < nU; a++)
                     trial[a] = x[a] + stp[a] * sc;
                  if (InRange(trial))
                  {
                     scale = sc;
                     fullTried = false;
                     candTrial = true;   // (counters only)
                     touchStats.szTried++;
                     break;
                  }
               }
               if (fullTried && nCand > 0)   // (none in range: the full move, its range check last so its probes are the cached ones)
               {
                  for (int a = 0; a < nU; a++)
                     trial[a] = x[a] + stp[a] * scale;
                  InRange(trial);
               }
            }
            bool edgeSw = false;   // friction_edge (KinkDesign 4b): the move cut at the first group's bend, that group switched there
            if (set.frictionEdge && moved)
            {
               const double sE = EdgeStops(stp, scale, h);
               bool cut = false;
               if (sE < 1.0)
               {
                  const double sc = scale * sE;
                  for (int a = 0; a < nU; a++)
                     trial[a] = x[a] + stp[a] * sc;
                  cut = InRange(trial);
                  if (cut)
                     scale = sc;
                  else   // (the cut point out of range: the move as it was, its range check last so its probes are the cached ones)
                  {
                     for (int a = 0; a < nU; a++)
                        trial[a] = x[a] + stp[a] * scale;
                     InRange(trial);
                  }
               }
               EdgeApply(cut ? sE : 1.0, cut);
               if (cut)
               {
                  edAttStops++;
                  edgeSw = true;
               }
            }
            for (int a = 0; a < nU; a++)
            {
               xPrev[a] = x[a];
               stpPrev[a] = stp[a];
               if (moved)
                  x[a] = trial[a];
            }
            scalePrev = scale;
            // the parts' grip on the new move (held through the next round's Newton move); with grip_in_step each Eval works it out itself: nothing moves between rounds
            double gch = 0.0;
            if (!set.gripInStep)
               for (int p = 0; p < np; p++)
                  gch = std::max(gch, part[p]->UpdateGrip(x, h));
            gripMoved = gch > set.tolV || edgeSw;   // (friction_edge: a mode switched at the cut: the next round's residual is of the new law, not compared)
            rd.scale = scale;
            rd.grip = gch;
            rd.mv = std::max(ch, gch);
            rd.rn = rn;
            if (RoundTraceOn())
            {
               char line[400];
               int n = snprintf(line, sizeof line, "  r%d h %.4g us rn %.4g |", round, h * 1e6, rn);
               for (int i = 0; i < nb && n < 300; i++)
               {
                  const double ic = 1.0 / ball[i].m, iw = ball[i].R / ball[i].I();
                  n += snprintf(line + n, sizeof line - n, " b%d v %.3g %.3g %.3g w %.3g %.3g %.3g |", i, Res[6 * i] * ic, Res[6 * i + 1] * ic, Res[6 * i + 2] * ic, Res[6 * i + 3] * iw, Res[6 * i + 4] * iw, Res[6 * i + 5] * iw);
               }
               for (int c = 0; c < nCoord && n < 360; c++)
                  if (cUnk[c] >= 0)
                     n += snprintf(line + n, sizeof line - n, " q%d %.3g step %.3g |", c, Res[cUnk[c]] * ci[c].invM * ci[c].reach, stp[cUnk[c]] * scale);
               snprintf(line + n, sizeof line - n, " ch %.3g grip %.3g settled %d moved %d", ch, gch, settled ? 1 : 0, moved ? 1 : 0);
               roundBuf += line;
               for (int p = 0; p < np; p++)
                  roundBuf += " || " + part[p]->RowNote();
               roundBuf += "\n";
               roundBuf += probeTrace;
               if (jacNow != 0)   // VPX_GROUP_JAC_MODE: each part coordinate's row and column, the solve's own Jacobian (a) vs central differences (f), against itself and each ball it couples to (move x y z, spin x y z)
                  for (int c = 0; c < nCoord; c++)
                  {
                     const int qi = cUnk[c];
                     if (qi < 0)
                        continue;
                     const Jac Ja = JacAna(), Jf = JacFd();
                     char jl[200];
                     snprintf(jl, sizeof jl, "    jac q%d (round %d): qq a %.6g f %.6g\n", c, jacRound, Ja[qi][qi], Jf[qi][qi]);
                     roundBuf += jl;
                     const double floorF = 1e-9 * std::fabs(Jf[qi][qi]);
                     for (int i = 0; i < nb; i++)
                     {
                        bool any = false;
                        for (int a = 0; a < 6; a++)
                           any = any || Ja[qi][6 * i + a] != 0.0 || Ja[6 * i + a][qi] != 0.0 || std::fabs(Jf[qi][6 * i + a]) > floorF || std::fabs(Jf[6 * i + a][qi]) > floorF;
                        if (!any)
                           continue;
                        for (int side = 0; side < 2; side++)   // 0: the coordinate's row against the ball's unknowns; 1: the ball's rows against the coordinate
                        {
                           int n = snprintf(jl, sizeof jl, "      %s b%d:", side == 0 ? "row q vs" : "col q in", i);
                           for (int a = 0; a < 6 && n < 180; a++)
                           {
                              const double va = side == 0 ? Ja[qi][6 * i + a] : Ja[6 * i + a][qi], vf = side == 0 ? Jf[qi][6 * i + a] : Jf[6 * i + a][qi];
                              n += snprintf(jl + n, sizeof jl - n, " %.4g/%.4g", va, vf);
                           }
                           snprintf(jl + n, sizeof jl - n, "\n");
                           roundBuf += jl;
                        }
                     }
                  }
            }
            if (ContactTraceNow() && (int)cDiag.size() >= ni)
            {
               // the values of this round's evaluation at x (before its Newton move): forces N, depths um, slip speed mm/s, generalized forces on the part's coordinate (N m for a hinge)
               char line[600];
               snprintf(line, sizeof line, "  r%d h %.4g us rn %.4g ch %.3g scale %.3g grip %.3g moved %d\n", round, h * 1e6, rn, ch, scale, gch, moved ? 1 : 0);
               contactBuf += line;
               for (int k = 0; k < ni; k++)
               {
                  const Item &it = item[k];
                  const ItemEnd &e = ie[k];
                  const ContactDiag &cd = cDiag[k];
                  int n = snprintf(line, sizeof line, "    c%d b%d %s%d", k, it.a, it.b >= 0 ? "ball b" : "s", it.b >= 0 ? it.b : it.s);
                  if (!e.active)
                     snprintf(line + n, sizeof line - n, " off d0 %.4g d1 %.4g um\n", e.d0 * 1e6, e.d1 * 1e6);
                  else
                     snprintf(line + n, sizeof line - n, " d0 %.4g d1 %.4g dm %.4g um n %.4f %.4f %.4f (nz %.4f) N %.5g (spring %.5g damp %.4g) Ft %.5g lim muN %.5g trial %.5g %s slip %.4g mm/s | q-force N %.4g F %.4g\n",
                              e.d0 * 1e6, e.d1 * 1e6, cd.dm * 1e6, cd.n.x, cd.n.y, cd.n.z, cd.n.z, cd.N, cd.fe, cd.fd, cd.ft, cd.lim, cd.ftTr, e.slipping ? "SLIDE" : "stick", cd.ut * 1e3, cd.qN, cd.qF);
                  contactBuf += line;
               }
               for (int p = 0; p < np; p++)
               {
                  snprintf(line, sizeof line, "    p%d ", p);
                  contactBuf += line + part[p]->ContactNote(xPrev, partOff[p], h, Res) + "\n";   // (xPrev: the point this round evaluated)
               }
            }
            if (searchTrace)
            {
               char line[200];
               snprintf(line, sizeof line, "  round %d h %.6g us rn %.4g ch %.4g grip %.4g scale %.3g back %d", round, h * 1e6, rn, ch, gch, scale, back);
               searchBuf += line;
               for (int p = 0; p < np; p++)
                  searchBuf += " | part res " + std::to_string(Res[partOff[p]]) + " " + part[p]->SearchNote(x, partOff[p], h);
               searchBuf += "\n";
            }
            if (round <= kRounds)
               roundDiag[round - 1] = rd;
            if (!moved && !gripMoved && set.tolEndRes > 0.0 && rn > set.tolEndRes)
            {
               failWhy = 'S';
               lastRounds = round;
               return false;
            }
            if (!moved && !gripMoved)
            {
               converged = true;
               endValuesHere = !backHere;   // (reads piece 2: x put back by the line search: this round's Eval was at the rejected point; the end values are read at x below)
               if (backHere)
               {
                  readFresh = true;
                  readStats.exits[ReadStats::kLineSearch]++;
               }
               break;
            }
            // Solved to the forces' own noise: the moves (and grip changes) have stayed below tolNoise for stallRounds rounds without halving in that time. A
            // force cannot be resolved below its rounding; the energy left over is about m v x the move (6e-12 J at 2.5 m/s and 3e-11 m/s), far under the books' 1 uJ.
            {
               const double mv = std::max(ch, gch);
               // Not converging: the same answer as maxRounds would give (a force with a kink the rounds cannot settle on: a ball joining the cord at the very end of a step).
               if (mv < 0.5 * bestMove)
               {
                  bestMove = mv;
                  sinceBest = 0;
               }
               else if (++sinceBest >= set.noProgressRounds && mv > set.tolNoise)
                  break;
               if (settled && mv <= set.tolNoise)
               {
                  if (stallCount == 0 || mv < 0.5 * stallMin)
                  {
                     stallMin = mv;
                     stallCount = 1;
                  }
                  else if (++stallCount >= set.stallRounds)
                  {
                     if (set.tolEndRes > 0.0 && rn > set.tolEndRes)
                     {
                        failWhy = 'S';
                        lastRounds = round;
                        return false;
                     }
                     if (set.tolEndRes > 0.0)
                     {
                        for (int a = 0; a < nU; a++)
                           x[a] = xPrev[a];
                        readFresh = true;   // (reads piece 2: the trial cache is the untaken move's; the end values are read at x below)
                        readStats.exits[ReadStats::kNoiseStop]++;
                     }
                     converged = true;
                     books.noiseStops++;
                     break;
                  }
               }
               else
                  stallCount = 0;
            }
         }
         lastRounds = std::min(round, set.maxRounds);
         if (!converged)
         {
            failWhy = 'C';
            return false;
         }
         failWhy = 'E';
         if (!jacWinTry.empty())   // (VPX_GROUP_JAC_WINDOW: a solve that converged)
         {
            if (jacWinLines < 2000)   // (the rounds' lines, then the contacts as the last round's Eval had them)
            {
               jacWinBuf += jacWinTry;
               jacWinBuf += "  contacts at the last round:\n" + jacWinCon;
               jacWinLines += jacWinTryEntries;
            }
            jacWinTry.clear();
         }
         if (endValuesHere)
            return true;
         // the end values at the solution; an exit whose x is not the last move's (readFresh, reads piece 2) reads every contact at x, none from the trial cache
         touchStats.evEnd++;
         return Eval(h, x, Res, nullptr, trialCached && !readFresh);
      }

      // newton_energy_tol (Settings::newtonEnergyTol): the energy Newton's move d x scale could still change at the point x evaluated, J (INFINITY: a massless
      // coordinate's move over tolV, as a speed at its reach, or a body near rest whose speed change is over the sleep-safe cap)
      double NewtonEnergyLeft(const double *d, const double scale, const double h) const
      {
         const double vF = set.newtonVFloor;
         // sleep-safe cap: a body whose speed at its reach could be within kSleepBand of the rest rule's limit (RestWatch: kMoveM per kCycleS, 1e-6 m/s) has its
         // speed change held to kSleepCap, so the error left cannot keep a body at rest from reading still (nor make a moving one read still)
         constexpr double vSleep = RestWatch::kMoveM / RestWatch::kCycleS, kSleepCap = 0.1 * vSleep, kSleepBand = 10.0 * vSleep;
         const auto capped = [&](const double speed, const double change) { return change > kSleepCap && speed - change <= kSleepBand; };
         double e = 0.0;
         for (int i = 0; i < nb; i++)
         {
            const Ball &b = ball[i];
            const V3 dc(d[6 * i], d[6 * i + 1], d[6 * i + 2]), dw(d[6 * i + 3], d[6 * i + 4], d[6 * i + 5]);
            const double v1 = EndRate(V3(x[6 * i], x[6 * i + 1], x[6 * i + 2]), b.v, h).Length(), w1 = (b.w + V3(x[6 * i + 3], x[6 * i + 4], x[6 * i + 5])).Length();
            const double dv = dc.Length() * scale * (2.0 / h), dW = dw.Length() * scale;
            if (capped(v1, dv) || capped(w1 * b.R, dW * b.R))
               return INFINITY;
            e += b.m * std::max(v1, vF) * dv + b.I() * std::max(w1, vF / b.R) * dW;
         }
         for (int c = 0; c < nCoord; c++)
         {
            const int u = cUnk[c];
            if (u < 0 || ci[c].settle > 0.0)
               continue;
            const double dr = std::fabs(d[u]) * scale * (2.0 / h);
            if (ci[c].invM == 0.0)
            {
               if (dr * ci[c].reach > set.tolV)
                  return INFINITY;
               continue;
            }
            const double r1 = std::fabs(EndRate(x[u], ci[c].rate, h));
            if (capped(r1 * ci[c].reach, dr * ci[c].reach))
               return INFINITY;
            e += std::max(r1, ci[c].reach > 0.0 ? vF / ci[c].reach : 0.0) * dr / ci[c].invM;
         }
         return e;
      }
      // stick_zone_trial: the line search's first trials for Newton's move d x scale (the full move the line search tries first): per contact sliding at the point
      // the round evaluated (szRec), the middle of the part of (0, 1] where its trial force a + s b lies inside mu N(s), N(s) = N0 + s dN >= 0; b = C dut, dut the slip
      // rate's change over the move by ut's own form (ut = Pt (dc_a / h + wm_a x rA - dc_b / h - wm_b x rB - sum_j cV_j q_j / h), wm = w + dw / 2), the normal, levers,
      // kS, ct and stretch held at the point. A contact whose stick interval contains s = 1 (the full move already ends inside its zone) gives no candidate: only
      // one whose interval ends before s = 1 does. Into szCand, ascending, duplicates dropped; returns how many.
      int StickCandidates(const double *d, double scale, double h)
      {
         szCand.clear();
         for (int k = 0; k < ni; k++)
         {
            const StickRec &sr = szRec[k];
            if (!sr.on)
               continue;
            const int ia = 6 * sr.A;
            V3 du = V3(d[ia], d[ia + 1], d[ia + 2]) * (1.0 / h) + (V3(d[ia + 3], d[ia + 4], d[ia + 5]) * 0.5).Cross(sr.rA);
            if (sr.B >= 0)
            {
               const int ib = 6 * sr.B;
               du = du - (V3(d[ib], d[ib + 1], d[ib + 2]) * (1.0 / h) + (V3(d[ib + 3], d[ib + 4], d[ib + 5]) * 0.5).Cross(sr.rB));
            }
            for (int j = 0; j < sr.nq; j++)
               if (sr.qU[j] >= 0)
                  du = du - sr.cV[j] * (d[sr.qU[j]] / h);
            du = du - sr.nm * du.Dot(sr.nm);
            const V3 b = du * (sr.C * scale);
            double dN = 0.0;
            for (int i = 0; i < sr.nn; i++)
               dN += sr.nG[i] * d[sr.nIx[i]];
            dN *= scale;
            // |a + s b|^2 <= (mu (N0 + s dN))^2: qa s^2 + qb s + qc <= 0
            const double m2 = sr.mu * sr.mu;
            const double qa = b.Dot(b) - m2 * dN * dN, qb = 2.0 * sr.a.Dot(b) - 2.0 * m2 * sr.N0 * dN, qc = sr.a.Dot(sr.a) - m2 * sr.N0 * sr.N0;
            const double disc = qb * qb - 4.0 * qa * qc;
            if (disc < 0.0 || std::fabs(qa) < 1e-300)
               continue;
            const double sq = std::sqrt(disc);
            const double r0 = std::min((-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa)), r1 = std::max((-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa));
            const double ivLo[2] = { qa > 0.0 ? r0 : -INFINITY, r1 }, ivHi[2] = { qa > 0.0 ? r1 : r0, INFINITY };
            double best = INFINITY;
            bool endIn = false;
            for (int v = 0; v < (qa > 0.0 ? 1 : 2); v++)
            {
               double lo = ivLo[v], hi = ivHi[v];
               if (dN < 0.0)   // N(s) >= 0: the normal force cannot pull
                  hi = std::min(hi, -sr.N0 / dN);
               else if (dN > 0.0)
                  lo = std::max(lo, -sr.N0 / dN);
               if (lo <= 1.0 && hi >= 1.0)   // the full move already ends inside this contact's stick zone: no candidate from it
                  endIn = true;
               const double lo2 = std::max(lo, 0.0), hi2 = std::min(hi, 1.0);
               if (hi2 <= lo2 || hi2 <= 0.0)
                  continue;
               const double s = 0.5 * (lo2 + hi2);
               if (s > 0.0)
                  best = std::min(best, s);
            }
            if (!endIn && best < 1.0)
               szCand.push_back(best);
         }
         std::sort(szCand.begin(), szCand.end());
         szCand.erase(std::unique(szCand.begin(), szCand.end()), szCand.end());
         return (int)szCand.size();
      }

      // friction_edge (KinkDesign 4b, 4c): for Newton's move d x scale, each friction group's fraction s of the move where it reaches its bend, by its linear model at the
      // round's point (EdgeG, written by the round's Eval): grip, the first s in [0, 1] where |a + s b| = mu (N0 + s dN) is crossed outward (b = C du; already over at
      // s = 0: 0); slip, (ut + s du) . u^ = 0, s = -|ut| / (du . u^) where du . u^ < 0 (du: the mean slip's change over the move by ut's own form, as StickCandidates).
      // Each group's own s in sHit (2: none in [0, 1]); returns the smallest over the groups free to switch (not held, not a grip group that already switched once).
      double EdgeStops(const double *d, double scale, double h)
      {
         double sMin = 2.0;
         for (int k = 0; k < ni; k++)
            for (int g = 0; g < kEG; g++)
            {
               EdgeG &er = edg[(size_t)k * kEG + g];
               er.sHit = 2.0;
               if (!er.on || er.att != edgeAtt || er.held)
                  continue;
               const int ia = 6 * er.A;
               V3 du = V3(d[ia], d[ia + 1], d[ia + 2]) * (1.0 / h) + (V3(d[ia + 3], d[ia + 4], d[ia + 5]) * 0.5).Cross(er.rA);
               if (er.B >= 0)
               {
                  const int ib = 6 * er.B;
                  du = du - (V3(d[ib], d[ib + 1], d[ib + 2]) * (1.0 / h) + (V3(d[ib + 3], d[ib + 4], d[ib + 5]) * 0.5).Cross(er.rB));
               }
               for (int j = 0; j < er.nq; j++)
                  if (er.qU[j] >= 0)
                     du = du - er.cV[j] * (d[er.qU[j]] / h);
               du = (du - er.nm * du.Dot(er.nm)) * scale;
               double dN = 0.0;
               for (int i = 0; i < er.nn; i++)
                  dN += er.nG[i] * d[er.nIx[i]];
               dN *= scale;
               er.du = du;
               er.dN = dN;
               double s = 2.0;
               if (!er.slip)
               {
                  const V3 b = du * er.C;
                  const double m2 = er.mu * er.mu;
                  const double qa = b.Dot(b) - m2 * dN * dN, qb = 2.0 * er.a.Dot(b) - 2.0 * m2 * er.N0 * dN, qc = er.a.Dot(er.a) - m2 * er.N0 * er.N0;   // q(s) = |a + s b|^2 - (mu N(s))^2
                  if (qc > 0.0)   // over the limit at this point: the bend is here
                     s = 0.0;
                  else if (std::fabs(qa) <= 1e-12 * (std::fabs(qb) + std::fabs(qc)) || qa == 0.0)
                  {
                     if (qb > 0.0)
                        s = -qc / qb;
                  }
                  else
                  {
                     const double disc = qb * qb - 4.0 * qa * qc;
                     if (disc >= 0.0)
                     {
                        const double sq = std::sqrt(disc);
                        const double r0 = std::min((-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa)), r1 = std::max((-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa));
                        if (qa > 0.0)   // outside beyond [r0, r1], which holds s = 0: out at r1
                           s = std::max(r1, 0.0);
                        else if (r0 >= 0.0)   // outside inside (r0, r1), s = 0 not in it: out at r0 when ahead
                           s = r0;
                     }
                  }
               }
               else
               {
                  const double ul = er.ut.Length();
                  if (ul > 0.0)
                  {
                     const double dd = du.Dot(er.ut) / ul;
                     if (dd < 0.0)
                        s = -ul / dd;
                  }
               }
               er.sHit = s <= 1.0 ? s : 2.0;
               if (!(er.sw > 0 && !er.slip))
                  sMin = std::min(sMin, er.sHit);
            }
         return sMin;
      }
      // friction_edge: the move cut at sCut (< 1: doSwitch) or taken whole (sCut 1): the groups free to switch whose bend is at sCut switch mode there (a slip group that
      // switched once goes to grip held); a grip group that switched once and crosses within sCut is held on grip. Counted per attempt (Accept adds the accepted one's); the
      // force change at a switch by the linear models, |Ft_after - Ft_before| / mu N(sCut) (grip a + s b, slip mu N(s) u(s) / |u(s)|)
      void EdgeApply(const double sCut, const bool doSwitch)
      {
         for (int k = 0; k < ni; k++)
            for (int g = 0; g < kEG; g++)
            {
               EdgeG &er = edg[(size_t)k * kEG + g];
               if (er.sHit > sCut || er.sHit > 1.0)
                  continue;
               if (er.sw > 0 && !er.slip)   // a back-crossing: held on grip for the rest of the attempt
               {
                  er.held = true;
                  edAttHeld++;
                  continue;
               }
               if (!doSwitch)
                  continue;
               const double Ns = std::max(er.N0 + sCut * er.dN, 0.0), lim = er.mu * Ns;
               const V3 Fg = er.a + er.du * (er.C * sCut);
               const V3 us = er.ut + er.du * sCut;
               const double ul = us.Length(), u0l = er.ut.Length();
               const V3 Fs = ul > 1e-12 ? us * (lim / ul) : u0l > 0.0 ? er.ut * (lim / u0l) : V3();
               if (lim > 0.0)
                  edAttJump = std::max(edAttJump, (Fs - Fg).Length() / lim);
               if (er.slip)
               {
                  edAttS2G++;
                  if (er.sw > 0)
                  {
                     er.held = true;
                     edAttHeld++;
                  }
               }
               else
                  edAttG2S++;
               er.slip = !er.slip;
               er.sw = 1;
            }
      }

      // VPX_CONTACT_LIST=<csv> (contact identity 2b-1, a diagnostic, read once; off: nothing changes): one row per accepted step per fixed static surface item with contacts
      // before or now (ContactListAccept): t_ms, ball, object, contacts now, the event's counts (same, kept, join, split, near, born, ended; all 0 but same: no event), then per
      // contact its number, how it came (ContactList::Entry::how), depth um, normal, surfaces (kind:id, the read's piece id less 2^28: a feature's index, a ring span's after them; '+')
      static FILE *ContactListFile()
      {
         static FILE *const tf = []() -> FILE * {
            const char *const e = getenv("VPX_CONTACT_LIST");
            FILE *const o = e != nullptr && *e ? fopen(e, "w") : nullptr;
            if (o != nullptr)
               fprintf(o, "t_ms,ball,object,n,same,kept,join,split,near,born,ended,contacts\n");
            return o;
         }();
         return tf;
      }
      // contact identity piece 2b-1 (brief_cidp2b1; ContactIdentityDesign 5.5, 8 P0 RESULTS (a), P2; P6Design 3.2-3.3), after an accepted step: each fixed static surface item
      // pressing at the step's end forms its contacts from its end read's pressed nodes (Hit::nd chained through Hit::lk, ContactList::Form) and matches them to its list
      // (Item::cl, ContactList::Match: an event when the contacts' surfaces changed; a contact continues only onto the same surface or one linked to it in the item's held set,
      // CompactRec::links: none without a held record); an item not pressing ends its list. With no written end read (a joined item, a read not
      // taken) the list stands until a later accepted step's.
      // Piece 2b-3 (brief_cidp2b3): the list carries the friction memory. First each contact takes its friction group's end memory from the accepted Eval (cidEnd; a contact with
      // no group there is released: its energy was booked by that Eval's memory rule); then the match hands it on (a split shares each stored stiffness among the parts by their
      // start stiffness, CidStartK). What the books' springs held before the event (ShearE, RollE: the contacts', or the item's one stretch before its first contacts) less what
      // they hold after is the event's loss, booked (slip, roll) while the item touches; a rise is counted, never booked (energy enters only through drives)
      void ContactListAccept()
      {
         FILE *const tf = ContactListFile();
         thread_local std::vector<ContactList::Entry> cur;
         thread_local std::vector<std::array<double, 3>> k0;
         long stepG = 0, stepB = 0;
         bool stepOwn = false, stepFirst = false;
         for (int k = 0; k < ni; k++)
         {
            Item &it = item[k];
            if (it.b >= 0 || it.s < 0 || shape[it.s] == nullptr)
               continue;
            if (k < (int)cidSt.size() && cidSt[(size_t)k].ev == evalSerial)   // (2b-3: the accepted Eval ran this item's contact groups)
            {
               for (ContactList::Entry &c : it.cl)
                  ContactList::Release(c);
               for (const CidEnd &m : cidEnd[(size_t)k])
               {
                  ContactList::Entry &c = it.cl[(size_t)m.c];
                  c.xi = m.xi;
                  c.ra = m.ra;
                  c.kt = m.kt;
                  c.kr = m.kr;
                  c.kw = m.kw;
                  c.sm = m.sm;
               }
               // 2b-3b: each born group joins the list before the match as an entry (its surfaces, its end memory; numbered after the list's), so the match carries it into the
               // contact formed from it by its own rules; one whose surfaces press in no contact at the end ends there (released, booked below). The list kept in Form's order
               // (by first surface), as the contacts now are
               int next = 1;
               for (const ContactList::Entry &c : it.cl)
                  next = std::max(next, c.serial + 1);
               for (const ContactList::Entry &b : cidBornE[(size_t)k])
               {
                  it.cl.push_back(b);
                  it.cl.back().serial = next++;
               }
               if (!cidBornE[(size_t)k].empty())
                  std::stable_sort(it.cl.begin(), it.cl.end(), [](const ContactList::Entry &a, const ContactList::Entry &b) {
                     return !a.surfs.empty() && (b.surfs.empty() || a.surfs.front() < b.surfs.front());
                  });
               const CidStat &s = cidSt[(size_t)k];
               stepOwn = true;
               stepG += s.g;
               stepB += s.born;
               stepFirst = stepFirst || s.first;
               pieceStats.cidTwo += s.two;
               pieceStats.cidNone += s.none;
               pieceStats.cidNoneD = std::max(pieceStats.cidNoneD, s.noneD);
               pieceStats.cidNoGroup += s.noGroup;
               pieceStats.cidNoGroupMid += s.noGroupMid;
               pieceStats.cidBornMiss += s.bornMiss;
               pieceStats.cidBornShare += s.bornShare;
            }
            const Hit *const w = !farNow[k] && ie[k].d1 > 0.0 ? WrittenPeek(k) : nullptr;
            if (w == nullptr && !farNow[k] && ie[k].d1 > 0.0)
               continue;   // (pressing, no end read: the list stands)
            if (w == nullptr && it.cl.empty())
               continue;
            const double dB = w != nullptr ? w->delta : 0.0;   // (the depth the books read the item's springs at: the written end read's)
            const bool roll = set.rollModel == 1;
            const double s0 = it.touching ? it.ShearE(dB) : 0.0, r0 = it.touching && roll ? it.RollE(dB) : 0.0;
            cur.clear();
            k0.clear();
            // the ball's centre in the frame the end read's nodes are in (part_contacts): a part's rest frame where it has one, where the part is now (the accepted end, as the end
            // read's trial qEnd: Shape::RestCentre), else the world's
            V3 cEnd = ball[it.a].c, cRest;
            if (shape[it.s]->RestCentre(ball[it.a].c, nullptr, cRest))
               cEnd = cRest;
            if (w != nullptr)
            {
               ContactList::Form(w->nd, w->nn, w->lk, w->nl, cEnd, cur);
               CidStartK(law[k], *w, cur, k0);
            }
            const ContactList::Counts n = ContactList::Match(it.cl, cur, cEnd, Rec(k).links, &k0);   // (continuity only onto a linked surface: the record's held set's links)
            if (tf != nullptr && (n.ended > 0 || !cur.empty()))
            {
               fprintf(tf, "%u,%d,%s,%d,%d,%d,%d,%d,%d,%d,%d,", phaseMs, it.a, shape[it.s]->Name().c_str(), (int)cur.size(), n.same, n.kept, n.join, n.split, n.point, n.born, n.ended);
               for (const ContactList::Entry &e : cur)
               {
                  fprintf(tf, " #%d%c %.4f (%.4f %.4f %.4f) ", e.serial, e.how, e.d * 1e6, e.n.x, e.n.y, e.n.z);
                  for (size_t j = 0; j < e.surfs.size(); j++)
                     fprintf(tf, "%s%d:%d", j > 0 ? "+" : "", e.surfs[j].kind, e.surfs[j].id - (1 << 28));   // (less CoreSurf::kFeatPiece)
               }
               fprintf(tf, "\n");
            }
            const bool had = !it.cl.empty();
            it.cl.assign(cur.begin(), cur.end());
            if (had && cur.empty())   // (its last contact ended: the item's one stretch, the contacts' shadow, lets go with it)
            {
               it.xi = V3();
               it.ra = RubberContact::RollAngle();
               it.sm = RubberContact::SlipMem();
            }
            if (it.touching)   // (the books' springs across the event)
            {
               const double s1 = it.ShearE(dB), r1 = roll ? it.RollE(dB) : 0.0, rise = s1 + r1 - s0 - r0;
               books.slipJ += std::max(s0 - s1, 0.0);
               books.rollJ += std::max(r0 - r1, 0.0);
               pieceStats.cidLossJ += std::max(s0 - s1, 0.0) + std::max(r0 - r1, 0.0);
               pieceStats.cidRiseMax = std::max(pieceStats.cidRiseMax, rise);
               const bool event = n.same != (int)cur.size() || n.ended > 0;
               pieceStats.cidEvents += event ? 1 : 0;
               pieceStats.cidRises += event && rise > 0.0 ? 1 : 0;
            }
         }
         if (stepOwn)   // (counters: accepted steps with contact groups, their groups summed and the most in one step)
         {
            pieceStats.cidSteps++;
            pieceStats.cidGroups += stepG;
            pieceStats.cidGroupsMax = std::max(pieceStats.cidGroupsMax, stepG);
            pieceStats.cidBorn += stepB;
            pieceStats.cidBornMax = std::max(pieceStats.cidBornMax, stepB);
            pieceStats.cidBornSteps += stepB > 0 ? 1 : 0;
            pieceStats.cidFirst += stepFirst ? 1 : 0;
         }
      }
      // contact identity 2b-3: each contact of cur (formed from the end read w) its start stiffness as its next step takes it (k0: shear, rolling, twist; Match's split shares):
      // its patches in w (those holding its surfaces), their level form's one depth (sum d^2.5)^0.4 (one patch: its depth; a ring node's: its line grip), GroupStartK there
      void CidStartK(const Item &L, const Hit &w, const std::vector<ContactList::Entry> &cur, std::vector<std::array<double, 3>> &k0) const
      {
         k0.assign(cur.size(), std::array<double, 3> { 0.0, 0.0, 0.0 });
         for (size_t i = 0; i < cur.size(); i++)
         {
            double s = 0.0, d1p = 0.0, ktW = 0.0;
            int np = 0;
            for (int p = 0; p < w.npat; p++)
            {
               const HitPatch &P = w.pat[p];
               bool in = false;
               for (int q = 0; q < P.pn && !in; q++)
                  in = ContactList::HasId(cur[i], w.pc[P.p0 + q]);
               if (!in || !(P.d > 0.0))
                  continue;
               s += P.d * P.d * std::sqrt(P.d);
               d1p = P.d;
               ktW = P.ktW;
               np++;
            }
            if (np == 0)
               continue;
            FG G;
            G.P.p0 = L.At(np == 1 ? d1p : std::pow(s, 0.4));
            G.ktW0 = np == 1 ? ktW : 0.0;
            GroupStartK(L, G);
            k0[i] = { G.k0p, G.kr0p, G.kw0p };
         }
      }
      void Accept(double h, bool onStop)
      {
         EpScope eps(epAccept);   // (VPX_EVAL_PROF)
         rdSer++;   // (pr: the reads' inputs change here)
         touchStats.AtFlush(true);   // (counters: the last attempt is the one accepted; none after EnergyStep's flush)
         nearOn = false;   // (from here the balls are at the step's end: the probes take every piece)
         const bool hist = np > 0 && HistoryTraceOn();   // (diagnostics, read only)
         const HistE histS0 = hist ? HistEnergy() : HistE();
         const Books histBk0 = hist ? books : Books();
         if (ImpOn())   // (test tooling: the impulses of the Eval this step was accepted on)
            ImpAccept(h);
         PinHeld(h);   // (a held ball's move: given)
         for (int p = 0; p < np; p++)   // before the balls move: a part reads their state at the step's start
         {
            double dJ = 0.0, lJ = 0.0;
            bool thr = false;
            part[p]->Accept(x, partOff[p], h, onStop, dJ, lJ, thr);
            pKept[(size_t)p] = part[p]->ReadKept() ? 1 : 0;
            books.driveJ += dJ;
            books.partLossJ += lJ;
            books.through = books.through || thr;
         }
         for (int i = 0; i < nb; i++)
         {
            Ball &b = ball[i];
            const V3 dc(x[6 * i], x[6 * i + 1], x[6 * i + 2]), dw(x[6 * i + 3], x[6 * i + 4], x[6 * i + 5]);
            if (b.brakeRate > 0.0)
            {
               const V3 wmid = b.w + dw * 0.5, wa = wmid - b.brakeAxis * wmid.Dot(b.brakeAxis);
               books.spinBrakeJ += b.brakeRate * b.I() * wa.Dot(wa) * h;
            }
            b.c = b.c + dc;
            b.adds++;
            if (b.finderQ != nullptr && acceptedAt != nullptr)
               acceptedAt(b.finderQ, b.c);
            b.v = EndRate(dc, b.v, h);
            b.w = b.w + dw;
            aLast[i] = evF[i] * b.InvM();            // the next step's first guess: the force and torque of the move taken (Eval's at it), not (v1 - v0) / h, which is
            alphaLast[i] = b.held ? V3() : evM[i] * (1.0 / b.I());   // the solve's tolerance over h for a step near zero long (a stop search on a stop: 5.7e12 m/s^2, a guess 88 km off)
         }
         double gsGainStep = 0.0;   // (friction_edge: the energy this step's slip losses below 0 made, J)
         if (set.frictionEdge)   // (friction_edge: the accepted attempt's edge stops, switches and holds, diagnostics)
         {
            touchStats.edgeStops += edAttStops;
            touchStats.edgeMaxStep = std::max(touchStats.edgeMaxStep, edAttStops);
            touchStats.edgeG2S += edAttG2S;
            touchStats.edgeGuess += edAttGuess;
            touchStats.edgeS2G += edAttS2G;
            touchStats.edgeHeld += edAttHeld;
            touchStats.edgeJump = std::max(touchStats.edgeJump, edAttJump);
         }
         for (int k = 0; k < ni; k++)
         {
            Item &it = item[k];
            const ItemEnd &e = ie[k];
            if (farNow[k])
               continue;
            touchStats.edgeTrims += e.edTrim;   // (friction_edge: grip groups over mu N trimmed, their excess impulse; groups past the slots)
            touchStats.edgeExcessNs += e.edTrimEx;
            touchStats.edgeOver += e.edOver;
            if (e.gsLoss < 0.0)   // friction_edge (rule 8): a slip loss below 0, energy made (should not happen): counted, WARN (contactsystem.cpp)
            {
               touchStats.gsMade++;
               gsGainStep -= e.gsLoss;
            }
            if (e.d1 > 0.0)
            {
               if (!it.touching)
               {
                  const V3 keep = it.xi;
                  it = law[k];
                  it.xi = keep;
               }
               it.touching = true;
               if (it.b < 0 && it.s >= 0 && shape[it.s] != nullptr && shape[it.s]->part >= 0 && (size_t)shape[it.s]->part < skTouched.size())   // (the far test: this part touched this cycle)
                  skTouched[(size_t)shape[it.s]->part] = 1;
               it.xi = e.xi1;
               it.sm = e.sm;
               it.ra = e.ra1;
            }
            else
            {
               it.touching = false;
               it.lasting = false;   // (lasting_rule: opened)
               it.xi = V3();
               it.sm = RubberContact::SlipMem();
               it.ra = RubberContact::RollAngle();
            }
            books.normalLossJ += e.normalLoss;
            books.slipJ += e.slip;
            books.shearDampJ += e.shearDamp;
            books.twistJ += e.twist;
            books.rollJ += e.roll;
            books.maxDepthM = std::max(books.maxDepthM, e.d1);
            const double rMin = it.b >= 0 ? std::min(ball[it.a].R, ball[it.b].R) : ball[it.a].R;
            if (e.d1 >= rMin)
               books.through = true;
         }
         if (gsGainStep != 0.0)   // (friction_edge: the made energy's sum and its most in one step)
         {
            touchStats.gsGainJ += gsGainStep;
            touchStats.gsGainMaxJ = std::max(touchStats.gsGainMaxJ, gsGainStep);
         }
         stamp++;
         {   // reads piece 1 (ReadsDesign 3): the accepted Eval's own reads become the written results for this stamp, where a probe now gives the same answer
            const bool xSame = evN == nUnk && evH == h && std::memcmp((const double *)evX, (const double *)x, sizeof(double) * (size_t)nUnk) == 0;
            const char gWhy = set.localHit ? (char)ReadStats::kLocalHit : xSame ? (char)ReadStats::kOk : (char)ReadStats::kOtherExit;
            for (int k = 0; k < ni; k++)
            {
               const Item &it = item[k];
               char w = wEv[k] != evalSerial ? (char)ReadStats::kNotRead : rdWhy[k];
               if (w == ReadStats::kOk)
                  w = gWhy;
               if (w == ReadStats::kOk && k >= niStep)
                  w = ReadStats::kJoined;
               if (w == ReadStats::kOk && it.b < 0 && shape[it.s]->part >= 0 && !pKept[(size_t)shape[it.s]->part])
                  w = ReadStats::kPose;
               wOk[k] = w;
               wSt[k] = stamp;
            }
         }
         ContactListAccept();   // (contact identity 2b-1: the contacts formed and matched at the step's end, from the written end reads above)
         books.driveJ += driveW;
         books.steps++;
         books.rounds += lastRounds;
         books.maxRounds = std::max(books.maxRounds, lastRounds);
         books.hMinUsed = std::min(books.hMinUsed, h);
         {
            PhaseScope ps(phPartAfter);
            for (int p = 0; p < np; p++)
               part[p]->AfterStep(*this);
         }
         if (hist)
            HistoryKeep(h, histS0, histBk0);
         if (hist)
            histClock += h;
         EndGaps(h);   // (s8d, StepListDesign 8.5: the next step's gaps measured once, here at the solve's end; the next start forms only the forces)
         lastBump = 5;
      }
   };

   // [Contact] the elastic seam (multi-contact piece 1): today's elastic force, moved here unchanged (same operations, same order). The compression's discrete gradient
   // over the move (ball a's centre, then ball b's, or the columns' coordinates).
   inline Item::ElasticEnd Item::Elastic(const Hit &h0, const Hit &h1, const Hit &hm, const double d0, const double *dq, const double *iM, const int na, const int nq, const double noiseD,
                                         const Settings &set, const bool trace, const bool wantKc, double *gm, double *gd) const
   {
      ElasticEnd o;
      const double d1 = h1.delta, dm = hm.delta;
      o.P = PathOf(AtHeld(d0), AtHeld(d1));   // (the contact's own path: its points held, the start computed once per step as the last step's end; piece 1d)
      const V3 &nm = hm.n;
      gm[0] = -nm.x * hm.grad; gm[1] = -nm.y * hm.grad; gm[2] = -nm.z * hm.grad; gm[3] = nm.x; gm[4] = nm.y; gm[5] = nm.z;
      for (int j = 6; j < Group::kGradMax; j++)
         gm[j] = 0.0;
      for (int j = 0; j < nq; j++)
         gm[3 + j] = hm.c[j].slope * hm.grad;
      // push_average: one ball on a static surface pushes along the elastic force's path average (Simpson on the three probes), in this exact form (gm byte-equal on a flat face)
      o.avg = set.pushAverage && na == 3 && nq == 0;
      if (o.avg)
      {
         const double F0 = FP(o.P.p0);
         o.pm = PtOf(dm, o.P.p1.s, false);   // (the probed mid depth: not the contact's own path, so not held; its s only)
         o.Fm = FP(o.pm);
         o.F1 = FP(o.P.p1);
         o.S = F0 + 4.0 * o.Fm + o.F1;
         const double g0[3] = { -h0.n.x * h0.grad, -h0.n.y * h0.grad, -h0.n.z * h0.grad }, g1[3] = { -h1.n.x * h1.grad, -h1.n.y * h1.grad, -h1.n.z * h1.grad };
         double gbA[Group::kGradMax];
         for (int j = 0; j < Group::kGradMax; j++)
            gbA[j] = gm[j];
         if (o.S > 0.0)
            for (int j = 0; j < 3; j++)
               gbA[j] = gm[j] + (F0 * (g0[j] - gm[j]) + o.F1 * (g1[j] - gm[j])) / o.S;
         for (int j = 0; j < 3; j++)
            o.gb[j] = gbA[j];
         Group::Gonzalez(gbA, d1 - d0, noiseD, dq, iM, na + nq, set.gonzalezMass, gd, trace ? &o.cf0U : nullptr);
      }
      else
         Group::Gonzalez(gm, d1 - d0, noiseD, dq, iM, na + nq, set.gonzalezMass, gd, trace ? &o.cf0U : nullptr);
      // the elastic force fe gd does dU exactly over the move; the damping acts along gd on the rate gd . dq / h: its loss cD (gd . dq)^2 / h is exact for any gd, so no misfit
      // reaches the part through it. (A massless part's spring is in its U*: not here.) The chord and its exact slope: the law's ElasticP
      const double dd = d1 - d0;
      double kcP = 0.0;
      ElasticP(o.P, o.fe, kcP);
      o.dd = dd;
      o.dE = o.fe * dd;
      if (wantKc)
         o.kc = kcP;
      return o;
   }

   // The one energy book of every group, with or without balls (a diagnostic, read once). VPX_GROUP_BOOK=<file>: one row per cycle: its books, and how much the energy rose over them.
   // VPX_GROUP_BOOK_STEPS=1: the rises per step too (an energy sum per step). A part's own split stays the part's.
   inline FILE *GroupBookFile()
   {
      static FILE *const f = []() -> FILE * {
         const char *const e = getenv("VPX_GROUP_BOOK");
         FILE *const o = e != nullptr && *e ? fopen(e, "w") : nullptr;
         if (o != nullptr)
            fprintf(o, "t_ms,alone,dt_us,nb,np,touch,steps,rounds,maxRounds,halvings,stopSteps,energySteps,failed,E0_mJ,E1_mJ,drive_uJ,loss_uJ,book_uJ,rises_uJ,maxRise_uJ,us,maxDepth_mm,coil_uJ,brake_uJ,lastingHalvings\n");
         return o;
      }();
      return f;
   }
   class CycleBook
   {
   public:
      explicit CycleBook(const Group &group) : g(group), f(GroupBookFile())
      {
         if (f == nullptr)
            return;
         static const bool on = []() { const char *const e = getenv("VPX_GROUP_BOOK_STEPS"); return e != nullptr && atoi(e) != 0; }();
         perStep = on;
         static const bool terms = []() { const char *const e = getenv("VPX_GROUP_BOOK_STEPS"); return e != nullptr && atoi(e) >= 2; }();
         if (terms)
            startTerms = g.Terms();
         e0 = g.Energy();
         for (int p = 0; p < g.np; p++)
            e0 -= g.part[p]->PendingNetJ();   // an impact taken at CycleBegin (a driven stop's touch) is in Energy() and in this cycle's drive and loss: open the book before it
         t0 = std::chrono::steady_clock::now();
      }
      void AfterStep()
      {
         if (f == nullptr || !perStep)
            return;
         const double now = g.Energy() - e0 + g.books.Losses() - g.books.driveJ, rise = now - last;
         if (rise > 1e-9 && RubberContact::PatchCheckEnv())   // (VPX_PATCH_CHECK: the first 20 step rises > 1e-9 J, with the touching items' memory kind)
         {
            const long long c = ++RubberContact::HeldCheck()[2];
            if (c <= 20)
            {
               std::ostringstream o;
               o << "BOOKRISE ms " << g.pfMs << " step " << g.books.steps << " rise " << rise * 1e6 << " uJ, items";
               for (int k = 0; k < g.ni; k++)
                  if (g.item[k].touching)
                     o << " [" << k << " s " << g.item[k].s << " cl " << g.item[k].cl.size() << "]";
               PLOGI << o.str();
            }
         }
         rises += std::max(rise, 0.0);
         maxRise = std::max(maxRise, rise);
         last = now;
      }
      void End(const int tMs, const bool alone, const double dt, const bool failed) const
      {
         if (f == nullptr)
            return;
         const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
         const double e1 = g.Energy(), l = g.books.Losses(), d = g.books.driveJ;
         int touch = 0;
         for (int k = 0; k < g.ni; k++)
            touch += g.Touching(k) ? 1 : 0;
         fprintf(f, "%d,%d,%.3f,%d,%d,%d,%ld,%ld,%d,%ld,%ld,%ld,%d,%.9f,%.9f,%.6f,%.6f,%.6f,%.6f,%.6f,%.1f,%.5f,%.6f,%.6f,%ld\n", tMs, alone ? 1 : 0, dt * 1e6, g.nb, g.np, touch, g.books.steps, g.books.rounds, g.books.maxRounds, g.books.halvings, g.books.stopSteps, g.books.energySteps, failed ? 1 : 0,
                 e0 * 1e3, e1 * 1e3, d * 1e6, l * 1e6, (e1 - e0 + l - d) * 1e6, rises * 1e6, maxRise * 1e6, us, g.books.maxDepthM * 1e3, g.books.coilJ * 1e6, g.books.spinBrakeJ * 1e6, g.books.lastingHalvings);
         if (!startTerms.empty())   // (uJ, um, m)
            fprintf(f, "T,%d,%.3f,start%s\nT,%d,%.3f,end%s\n", tMs, dt * 1e6, startTerms.c_str(), tMs, dt * 1e6, g.Terms().c_str());
         fflush(f);
      }

   private:
      const Group &g;
      FILE *const f;
      bool perStep = false;
      double e0 = 0.0, last = 0.0, rises = 0.0, maxRise = 0.0;
      std::string startTerms;
      std::chrono::steady_clock::time_point t0;
   };

   // A part with no ball this cycle: the same solve, no balls, on the engine's settings and step floor (EngineSettings); one function for every part. False: a step could not be solved (time is lost,
   // no energy can appear: the next cycle goes on from here). kind: the part's kind as RestWatch counts it (its work booked there). out: the group's books of this cycle, when wanted.
   inline bool AdvanceAlone(Part &p, const double dt, const int tMs, const int kind, Books *const out = nullptr)
   {
      static Group g;
      g.BeginUse();
      g.phaseMs = (uint32_t)tMs;   // (trace rows: the game time)
      g.set = EngineSettings();
      g.AddPart(&p);
      g.Configure();
      CycleBook book(g);
      double done = 0.0;
      const double hFix = GroupFixedStepS();
      double stepStart = 0.0;
      const bool ok = g.StepsOver(dt, done, [&](const double h) { return hFix > 0.0 ? std::min(hFix, dt - done) : h; }, [&]() {
         book.AfterStep();
         g.LogHalved([&](std::string &msg) {   // (the halved line: Group::LogHalved)
            char s[200];   // (a part keeps no name: its kind, and its state after the step)
            snprintf(s, sizeof s, " t=%d ms + %.1f us, step %.3f us, part alone [%s], balls 0, state", tMs, stepStart * 1e6, (done - stepStart) * 1e6, typeid(p).name());
            msg += s + p.HistoryNote();
         });
         stepStart = done;
      });
      book.End(tMs, true, dt, !ok);
      RestWatch::BookWork(kind, g.books);
      if (out != nullptr)
         *out = g.books;
      return ok;
   }
   // A part's cycle alone, as every part's host runs it: the step, and the part's counters (a step not solved, the detector of rule 8; steps taken, cost; of them on energy alone, rule 8). The steps taken
   inline int AloneCycle(Part &p, const double dt, const int tMs, const int kind, long &failedSteps, long &aloneSteps, long &energySteps)
   {
      Books bk;
      if (!AdvanceAlone(p, dt, tMs, kind, &bk))
         failedSteps++;   // (time is lost, no energy can appear: the next cycle goes on from here)
      aloneSteps += bk.steps;
      energySteps += bk.energySteps;
      return (int)bk.steps;
   }
}
