// license:GPLv3+

#include "core/stdafx.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <list>
#include <map>
#include <sstream>

#include "parts/ball.h"
#include "parts/flipper.h"
#include "contactsystem.h"
#include "contactsurfacehost.h"
#include "kickerarm.h"
#include "contactparthost.h"
#include "hitball.h"
#include "hitflipper.h"
#include "magnet.h"
#include "magnetballs.h"
#include "magnetcore.h"
#include "turntable.h"
#include "contactprof.h"
#include "contacthingepart.h"
#include "contactmovingpart.h"
#include <map>
#include <unordered_map>
#include "physicsini.h"
#include "testdriver.h"
void ContactTraceBall(const char *stage, const HitBall *pb, bool items, int island);   // VPX_TRACE_BALL (end of file)
static bool TraceBallOn() { static const bool on = []() { const char *const e = getenv("VPX_TRACE_BALL"); return e != nullptr && *e != 0; }(); return on; }   // (ContactTraceBall's switch: a ball named)
#include "ui/live/LiveUI.h"
#include "PhysicsEngine.h"
#include "physics/cordband.h"
#include "physics/materials.h"
#include "input/InputManager.h"

namespace
{
   constexpr double U = ContactSystem::kMetresPerUnit;
   constexpr double VS = ContactSystem::kVelocityScale;
   constexpr double kMassUnitKg = ContactSystem::kMassUnitKg;
   // Energy steps with a moving part in the group, this table start: per part, and the lines logged so far (rule 8; CordIsland, ReleaseHost)
   std::map<std::string, long> g_partEnergy;
   int g_partEnergyLines = 0;
   bool g_partEnergyTold = false;
}

// VPX_RELOOK_TRACE=1 (diagnostics, TestingPlaybook 8; read once): each ball's energy-reach bound terms (ReachEnergy, every cycle), printed by the finder at an energy-reach re-look
// (ContactSurfaceHost::FinderInsideQ, declared there). Off: no string is built
bool RelookTraceOn()
{
   static const bool on = [] { const char *const e = std::getenv("VPX_RELOOK_TRACE"); return e != nullptr && e[0] == '1'; }();
   return on;
}
std::unordered_map<const HitBall *, std::string> &RelookTerms()
{
   static std::unordered_map<const HitBall *, std::string> m;
   return m;
}

// the part cull (runs/2026-11-20-part-cull/design.md): the table's moving parts and cord bands in the registry's order, listed at the first cycle of a table start
// (ContactSystemImpl::CullLists); each band's outline box (world, m) fixed when its cord is made; each body's travel bound this cycle (m, by its index in the cycle's bodies; set by
// CullPrepare for g_cullCy only); the misses told (check mode, once per part or band per table start); the work counters (diagnostics, logged every 1000 cycles)
namespace
{
   // heldJ: its cord's heldJ + its sling coil's CoilWorkBound this contact cycle (J; CullPrepare, the cord on), read by every ReachEnergy round; heldCycle: the cycle it belongs to (0 = none)
   struct CullBand { ContactHost *host = nullptr; ContactSurfaceHost *band = nullptr; double lo[3] = { 0.0, 0.0, 0.0 }, hi[3] = { 0.0, 0.0, 0.0 }; bool box = false; uint64_t heldCycle = 0; double heldJ = 0.0; };
   std::vector<ContactHost *> g_cullParts;
   std::vector<CullBand> g_cullBands;
   std::vector<char> g_cullPartTold, g_cullBandTold;
   bool g_cullListed = false, g_cullNamed = false;
   size_t g_cullRegSize = 0;
   std::vector<double> g_cullTravel;
   const void *g_cullCy = nullptr;
   double g_cullE = 0.0;
   std::vector<double> g_cullCap, g_cullA, g_cullAH;   // one-pass bound: each cull part's EnergyCap this cycle (J; -1 = off), its aLin (J^0.5) and aHertz (J^0.6); sized once per table start (CullPrepare)
   uint64_t g_cullLeftOut = 0, g_cullCapTests = 0;   // part caps left out of E (no body reaches the part at Efull) of those tested
   double g_cullBoundUs = 0.0;   // check mode: the bound's own time (us, summed)
   // one-pass bound: E = E0 + aL sqrt(E) closed in one step (the larger root): sqrt(E) = (aL + sqrt(aL^2 + 4 E0)) / 2; aL = 0: E0
   inline double SqrtClosedE(const double E0, const double aL)
   {
      if (!(aL > 0.0))
         return E0;
      const double r = 0.5 * (aL + std::sqrt(aL * aL + 4.0 * std::max(E0, 0.0)));
      return r * r;
   }
   // one-pass bound (design.md AGREED items 5, 5b): E <= E0 + aL sqrt(E) + aH E^0.4 (aL: linear stops' squash, aH: Hertz stops'), one pass. E^0.4 is concave, so its tangent at c lies
   // above it: E^0.4 <= 0.6 c^0.4 + 0.4 c^-0.6 E; with s = 0.4 aH c^-0.6 < 1, (1 - s) E <= E0 + 0.6 aH c^0.4 + aL sqrt(E), closed as above. c = the larger of the sqrt form's E
   // (aH = 0: E0, as item 5b states) and aH^(5/3): the root E satisfies E >= aH E^0.4, so E >= aH^(5/3), and both are <= E (a nearer tangent, still above). Then s <= 0.4: a bound always
   // exists, at a table start with E0 ~ 0 too (the sqrt form alone gave s >= 1 there: no bound). Paper: runs/2026-11-23-lead17/hertzbound/onepass.py (200 000 cases: never below the
   // exact root, at most 1.29 x it, never above the sqrt-form tangent's bound)
   inline double OnePassE(const double E0, const double aL, const double aH)
   {
      double c = SqrtClosedE(E0, aL);
      if (!(aH > 0.0))
         return c;
      c = std::max(c, std::pow(aH, 5.0 / 3.0));
      const double s = c > 0.0 ? 0.4 * aH * std::pow(c, -0.6) : INFINITY;
      if (!(s < 1.0))
         return INFINITY;   // (only if aH^(5/3) underflows to 0 with E0 = 0: the caller's no-bound path)
      return SqrtClosedE((E0 + 0.6 * aH * std::pow(c, 0.4)) / (1.0 - s), aL / (1.0 - s));
   }
   // the contact table (KeepDesign 2.8): the object tree's build (for this host numbering; again when the cull lists or a band's box change); the cycle count
   bool g_tableTreeDirty = true;
   uint64_t g_tableTreeEpoch = 0, g_tableCycle = 0;
   uint64_t g_contactCycle = 0;   // the contact cycle's number (ReadsDesign 6): counted once at the start of every ContactSystem::Step; what is computed once per cycle is kept with it
   uint64_t g_keptEpoch = 1;      // reads piece 4: the settings' reload count (ReloadChangedIni): a kept read of another count is not taken
   uint64_t g_cullCycles = 0, g_cullTests = 0, g_cullSkipped = 0, g_cullBandTests = 0, g_cullBandSkipped = 0, g_cullMisses = 0, g_cullNoBound = 0, g_cullGatherDiff = 0;
}

namespace ContactSystem
{
   static bool s_unified = false, s_unifiedSet = false;
   static std::filesystem::path s_iniFile;   // the table's physics ini (PhysicsIni::FindUnified at SetTable; empty = none): every reader reads this one file
   static std::filesystem::file_time_type s_iniTime{};   // its write time when the readers last read it (SetTable, ReloadChangedIni)
   static bool s_aircoreInStep = false;     // [Features] aircore_in_step of this table (physicsini.h), read likewise: 1 = an air-core coil's pull is read at each step's midpoint (AircorePullForce, CordIsland); 0 = held for the cycle as before
   static std::set<std::string> s_retiredTold;   // the retired-setting notices told since this table started (NoticeRetired: one WARN and one notice each per table start)
   static long s_touchNetTold = 0;   // touch_predict: the nets told this table start (GroupStep::touchStats.net; reset with it at SetTable)
   static long s_stopNetTold = 0;    // touch_predict piece 3: the stop nets told this table start (GroupStep::touchStats.stop[kNet])
   static long s_stopBackTold = 0;   // touch_predict design 3.8: the steps with more than 4 stop go-backs told this table start (GroupStep::touchStats.stopBackMany)
   static long s_heldSlipTold = 0;   // friction_edge: the negative slip losses told this table start (GroupStep::touchStats.gsMade)
   static long s_touchBackTold = 0;  // touch_predict design 2.3 AMENDED: the steps with more than 4 touch go-backs told this table start (GroupStep::touchStats.touchBackMany)

   void SetTable(const std::filesystem::path &tableFile)
   {
      g_partEnergy.clear();
      g_partEnergyLines = 0;
      g_partEnergyTold = false;
      GroupStep::Group::HalvedLines() = 0;   // (the halved lines: capped per table start)
      GroupStep::Group::HalvedNotPrinted() = 0;
      const std::filesystem::path file = PhysicsIni::FindUnified(tableFile);
      s_iniFile = file;
      s_iniTime = {};
      if (!file.empty())
      {
         std::error_code ec;
         s_iniTime = std::filesystem::last_write_time(file, ec);   // (before the readers read it: a save after this is seen at the next focus gain)
      }
      PhysicsIni::Features f;
      const bool found = !file.empty() && PhysicsIni::ReadFeatures(file, f);
      s_unified = found && f.unified;   // no file, no [Features] or no  unified = 1  = stock VPX physics
      s_unifiedSet = true;
      s_aircoreInStep = s_unified && f.aircoreInStep;
      s_retiredTold.clear();
      GroupStep::touchStats = GroupStep::TouchStats();   // (touch_predict counters: one play)
      s_touchNetTold = 0;
      s_stopNetTold = 0;
      s_stopBackTold = 0;
      s_touchBackTold = 0;
      s_heldSlipTold = 0;
      g_cullListed = g_cullNamed = false;   // (the part cull: its lists, told misses and counters per table start)
      g_tableTreeDirty = true;   // (the contact table: its tree per table start)
      g_cullParts.clear();
      g_cullBands.clear();
      g_cullTravel.clear();
      g_cullCy = nullptr;
      g_cullCycles = g_cullTests = g_cullSkipped = g_cullBandTests = g_cullBandSkipped = g_cullMisses = g_cullNoBound = g_cullGatherDiff = 0;
      g_cullCap.clear();
      g_cullA.clear();
      g_cullAH.clear();
      g_cullLeftOut = g_cullCapTests = 0;
      g_cullBoundUs = 0.0;
      GroupStep::partFinderProf = ContactProf::CheckOn() || GroupStep::FinderCheckEnv();   // (its counters: diagnostics only)
      GroupStep::partFinderCount.clear();
      GroupStep::skipOwnTested = GroupStep::skipOwnSkipped = GroupStep::skipEsComputed = GroupStep::skipTripItems = GroupStep::skipDeferred = GroupStep::skipTripAttempts = 0;
      GroupStep::partFinderFirstMiss.clear();
      ContactSettings::StartPlay(tableFile);   // (after the switch above: the settings ask it)
      if (s_unified)
      {
         PLOGI << "Contact system: unified engine on (" << file.string() << "; the unified cycle: no stock search, Collide or Contact)";
         for (const std::string &key : f.retiredOff)   // a setting whose 0 once sent an object or a law to stock (PhysicsIni::RETIRED)
            NoticeRetired(key + " = 0 is ignored: no stock path on the unified engine");
         PLOGI << "Contact system: [Features] aircore_in_step = " << (s_aircoreInStep ? 1 : 0) << (s_aircoreInStep ? " (an air-core coil's pull read at each step's midpoint)" : " (an air-core coil's pull held for the cycle)");
      }
      else
         PLOGI << "Contact system: stock VPX physics, every new model off (" << (file.empty() ? std::string("no physics ini") : file.string() + " has no [Features] unified = 1") << ")";
   }

   void ReloadChangedIni()
   {
      if (!s_unifiedSet || s_iniFile.empty())
         return;   // (no table read yet, or no physics ini at table load: nothing to look at)
      std::error_code ec;
      const auto t = std::filesystem::last_write_time(s_iniFile, ec);
      if (ec || t == s_iniTime)
         return;   // (unchanged; or gone or locked: everything keeps its settings, the next focus gain looks again)
      s_iniTime = t;
      PLOGI << "Physics ini " << s_iniFile.string() << " changed: reloading [Contact], the magnets and every contact host (the bats included); [Features] take the next play";
      ContactSettings::Reload();
      Magnets::Reload();
      ContactHost::ReloadAll();
      g_keptEpoch++;   // (reads piece 4: every kept read is read again)
   }

   bool Unified()
   {
      if (!s_unifiedSet)
         PLOGE << "Contact system: Unified() asked before the table's physics ini was read (SetTable); answering stock";
      return s_unified;
   }

   void NoticeRetired(const std::string &msg)
   {
      if (!s_retiredTold.insert(msg).second)
         return;
      PLOGW << msg;
      if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(msg, 8000);
   }

   int Islands::Root(int i)
   {
      while (m_parent[i] != i)
         i = m_parent[i] = m_parent[m_parent[i]];
      return i;
   }

   void Islands::Build(const int n, const std::vector<std::pair<int, int>> &edges, const std::vector<std::pair<int, int>> &links)
   {
      m_parent.resize(n);
      for (int i = 0; i < n; i++)
         m_parent[i] = i;
      for (const auto &e : edges)
         m_parent[Root(e.first)] = Root(e.second);
      for (const auto &e : links)   // (balls on one band: connected without interacting)
         m_parent[Root(e.first)] = Root(e.second);
      count = 0;
      for (int root = 0; root < n; root++)
      {
         if (Root(root) != root)
            continue;
         if (count == list.size())
            list.emplace_back();
         Island &isl = list[count++];
         isl.members.clear();
         isl.edges.clear();
         isl.edgeIdx.clear();
         for (int i = 0; i < n; i++)
            if (Root(i) == root)
               isl.members.push_back(i);
         for (size_t k = 0; k < edges.size(); k++)
            if (Root(edges[k].first) == root)
            {
               isl.edges.push_back(edges[k]);
               isl.edgeIdx.push_back((int)k);
            }
      }
   }

}

// ---- The cycle's step -------------------------------------------------------------------------------------------------------------------------------------------------
// One physics cycle of every ball held by a force-model contact (the playfield, a post, a disc, ...). Each ball is advanced through the same substeps as before (its own surface
// contacts, gravity, magnets), but balls that touch each other are stepped TOGETHER, in lockstep: at every substep each ball's surface forces and the ball-to-ball Hertz forces
// are summed, then all of them are integrated. A stack of balls (balls pulled together by a magnet, a ball resting on another) is therefore one coupled system: the force through
// the stack is the weight plus the pull, with no stock impulse or position push in between.
//
// Phases: GatherBalls + GatherFree (SI state of every body) -> FindIslands -> per island: SetupIsland, Substeps (SurfaceForces + PairForces, then Integrate with the Sources),
// StepFailed or WriteBack -> Finish (releases, pair bookkeeping, deferred events).
using namespace RubberContact;

// The balls the contact system holds in an engine-stepped contact (a post, a wall rubber, the playfield, a disc): the rubbers each one touches, the shear state and the
// bookkeeping for the log and the release. HitBall::m_contact points at the ball's entry.
static std::list<BallContact> g_engaged;
// one entry per ball counters (diagnostics only, deterministic; running totals logged every 10 s of table time and at the table's end, ReleaseHost): the nets that should never fire (stock: a stock collider found a ball
// on a converted surface; snap: a snapshot restore with a changed entry list),
// items joined / left between cycles, and the tightness: per kind, the ball-surface pairs kept in a ball's solve at a cycle's end and those that touched in that cycle
struct QueryEngageCounts
{
   uint64_t made = 0, cleared = 0, snap = 0, joined = 0, left = 0, cycles = 0, foundInside = 0;   // foundInside: a ball found inside a band's cord (no zero: the cord pushes)
   std::map<std::string, std::pair<uint64_t, uint64_t>> kept;   // kind -> (kept, touched)
};
static QueryEngageCounts g_qe;
static std::map<std::string, std::pair<double, int>> g_partWorkMax;   // the energy reach: per part type, the largest work of one part in one cycle, J, and the table time (ms) of it (diagnostics only)
static void QueryEngageLog(const char *const when)   // the one entry per ball counters' line (running totals; diagnostics only)
{
   std::ostringstream o;
   o << "Query engage (" << when << "): cycles " << g_qe.cycles << ", entries made " << g_qe.made << ", items cleared " << g_qe.cleared << "; nets: snapshot " << g_qe.snap;
   if (ContactProf::CheckOn())   // (the joined / left counters run with VPX_CHECK_PROFILE only)
      o << "; items joined " << g_qe.joined << ", left " << g_qe.left;
   o << ", found inside a band " << g_qe.foundInside << "; tightness (kept in solve at cycle end / touched in the cycle):";
   for (const auto &k : g_qe.kept)
      o << " [" << k.first << " " << k.second.first << " / " << k.second.second << "]";
   PLOGI << o.str();
   std::ostringstream w;
   w << "Energy reach part work (" << when << "): largest per cycle per part type, J (table ms):";
   for (const auto &k : g_partWorkMax)
      w << " [" << k.first << " " << k.second.first << " (" << k.second.second << ")]";
   PLOGI << w.str();
}
static double g_cycleS = 0.0;       // the cycle in seconds, as ContactSystem::Step was given it (the parts and cords advanced alone after it read it)
static std::vector<const HitBall *> g_placed;   // the balls placed since the last cycle: the load saw their position changed outside the engine, or loaded them first (NotePlaced)
static std::vector<const HitBall *> g_placedNew;   // (reads piece 5: of them, the balls loaded for the first time: the push-out's log names the cause)
// a placement (GroupStepDesign 17.4): a position move no step did, and no fault; the None triggers judge the ball where it is. Called by the load only (OwnLoad).
static void NotePlaced(const HitBall *const ball)
{
   g_placed.push_back(ball);
   if (g_pplayer != nullptr && g_pplayer->m_physics != nullptr)
      g_pplayer->m_physics->m_noneZones.Placed(ball);   // the None triggers judge it where it is (placement rule)
}
// reads piece 5 (ReadsDesign 1, P6Design 3.5): the balls a new row found inside with no placement (an engine fault: the energy reach and touch prediction must catch every
// contact): the next cycle's push-out takes them (cause "new row"); and the running count of those faults
static std::vector<const HitBall *> g_pushFault;
static uint64_t g_pushFaults = 0;
static ContactSystem::CycleStats g_last;
static std::vector<std::function<void()>> g_deferred;      // events raised inside the step, fired after it (Finish)
// The test driver's cost split of this cycle (docs/unified-physics/TestMatrixDesign.txt section 3 point 10 b-d): null unless the driver times the cycle in detail. Per island: what set each
// substep (TestDriver::ContactCost::Why) and the smallest substep.
void ContactSystem::DeferEvent(std::function<void()> f) { g_deferred.push_back(std::move(f)); }
static constexpr float kFlipperHorizonVpt = 1.0f;   // trace only: VPX time units (1 VPT = 10 ms) a bat is looked ahead for in the flip_clear numbers
struct TempKept /* TEMP alone (runs/2026-12-21-lead42/brief_alone.md): one ball alone on the playfield, its contact kept from cycle to cycle, no rebuild */
{ /* TEMP */
   bool on = false; /* TEMP */
   HitBall *pb = nullptr; /* TEMP: the kept ball */
   BallContact *e = nullptr; /* TEMP: its entry (checked against pb->m_contact) */
   const ContactSurface *host = nullptr; /* TEMP: the playfield row's surface */
   int surf = 0; /* TEMP */
   RubberContact::V3 c0; /* TEMP: the centre at entry */
   double C = 0.0; /* TEMP: the clearance (m): travel from c0 before anything but the plane could reach the ball */
   Vertex3Ds ext; /* TEMP: gravity + nudge at entry (HitBall::ExternalVelocityIncrement(false)) */
   std::vector<const ContactMovingPart *> parts; /* TEMP: every moving part (the quiet test) */
   GroupStep::TempAloneOffer k; /* TEMP: the local problem and state */
   const ContactSurface *pendHost = nullptr; /* TEMP: the offer's row, captured at the island's write-back */
   int pendSurf = 0; /* TEMP */
   HitBall *pendPb = nullptr; /* TEMP */
   BallContact *pendE = nullptr; /* TEMP */
   long n2 = 0; /* TEMP alone2 build 1: kept cycles since entry */
   long passWhy[2] = {}; /* TEMP build 2: entry search passes refused: 0 another mesh object listed, 1 OnePlane false */
   long entries = 0, cycles = 0, noEntry = 0, why[10] = {}, searchQ = 0; /* TEMP: why: 0 ball set, 1 script move, 2 held / sleep, 3 magnet / drag, 4 nudge, 5 part awake, 6 clearance, 7 step fail / rise, 8 opened */
   double searchUs = 0.0, cSum = 0.0, cMin = 1e30, riseMax = -1e30, bookAbs = 0.0, lN = 0.0, lS = 0.0, lD = 0.0, lR = 0.0, lT = 0.0; /* TEMP */
   const ContactSurface *hosts[GroupStep::LhSolve::kC] = {}, *pendHosts[GroupStep::LhSolve::kC] = {}; /* TEMP keptHit: each held contact's row (0: the playfield) */
   int surfs[GroupStep::LhSolve::kC] = {}, pendSurfs[GroupStep::LhSolve::kC] = {}; /* TEMP keptHit */
   bool hitting = false, hitC[GroupStep::LhSolve::kC] = {}, seen[GroupStep::LhSolve::kC] = {}, prevOn[GroupStep::LhSolve::kC] = {}; /* TEMP keptHit: a hit in progress (carried across cycles) */
   double hHit = 0.0, tHold = 0.0, tl = 0.0; /* TEMP keptHit: the hit's step, hold time, time in the hit */
   long heldEntries = 0, heldCont = 0, passHeldOP = 0, hits[3] = {}, hitCycles = 0, hitSteps = 0, hitSep = 0, hitHold = 0, hitCarry = 0, hitEvents = 0; /* TEMP keptHit: hits by kind 0 playfield landing, 1 wall (|nz| < 0.5), 2 ramp floor / other */
   double hitUs = 0.0, hitCycUsMax = 0.0, keptUs = 0.0; /* TEMP keptHit: time in hit cycles, in all kept cycles */
   long long sbSteps[3] = {}; /* TEMP sub: short squash steps by the same bins */
   long shSteps[3] = {}, shCyc[3] = {}, bookOver = 0, hitBalN = 0, hitBalOver = 0; /* TEMP short: steps and cycles by bin (0 at rest |v| < 0.01 m/s, 1 rolling, 2 hit cycle); per-cycle book rises over 1 uJ; hit balances read, over 1 uJ */
   double bookRiseMax = -1e30, hitBalMax = -1e30, wMaxMax = 0.0, hitE0 = 0.0, hitL = 0.0, shUs[3] = {}; /* TEMP short: largest per-cycle book rise, per-hit balance rise; largest w; the open hit's start energy and losses; us by bin */
   double hCarry = 0.0; /* TEMP hitsplit: an open hit's made booked out of earlier cycles' books */
   double tOver = 0.0, chMin = 1e30, chMax = 0.0, chRat = 0.0; long chEnt = 0, chExB = 0, chTch = 0, chCut = 0; /* TEMP consth: a hit's last step past the cycle's end (the next cycle starts there); per open hit: step min / max, largest hHit / the share rule's h, entry steps halved, exit pieces halved, steps cut by a touch, by the exit cut */
   double trCr[18] = {}, trV = 0.0, trRes = 0.0, trResAll = 0.0; long trSteps = 0; int trC = -1; /* TEMP verlet build 1: the open hit's energy made by term (ShortStep cr bins), its touch speed, largest step residual; its steps and contact */
   std::map<std::string, long> stopBy; /* TEMP keptHit build 2: per entry search, the host that set the clearance (N: not held, listed; H: a held plane's own OnePlane; B: box of a non-mesh host; P: a part's reach; none: 0.1 m cap) */
   std::string lastStop; /* TEMP keptHit build 2 */
}; /* TEMP */
static TempKept g_kept; /* TEMP */

struct ContactSystemImpl
{
   static void StepBalls(double dt);   // dt: seconds
   static void Release(HitBall *ball, const char *why, bool remove = false);   // remove: the ball leaves play (one entry per ball: only then is its entry erased; otherwise its items are cleared)
   static bool EngageImpl(HitBall *pb);   // a ball a band takes with no entry yet (EngageBand)
   static void EngageNear(double dt);   // dt: the cycle in seconds
   // one entry per ball: the ball's one entry, made when it has none (its first cycle, or the first collider to find it before that); no seat, no items: its query fills them
   static BallContact &EnsureOne(HitBall *const pb)
   {
      if (pb->m_contact != nullptr)
         return *pb->m_contact;
      BallContact rb;
      rb.ball = pb;
      rb.posStart = pb->m_d.m_pos;
      g_engaged.push_back(std::move(rb));
      pb->m_contact = &g_engaged.back();
      g_qe.made++;
      return g_engaged.back();
   }
   // every ball in play (not locked in a kicker) has its entry from its first cycle
   static void EnsureEntries()
   {
      for (auto *const ball : g_pplayer->m_vball)
      {
         HitBall *const pb = &ball->m_hitBall;
         if (pb->m_contact == nullptr && PairEligible(pb))
            EnsureOne(pb);
      }
   }

   // A ball in the step: its SI state, the substep's forces, and what the step needs to know about it.
   struct Body
   {
      ContactHost *o = nullptr;   // the rubber that engaged the ball (its settings drive the step)
      BallContact *e = nullptr;    // its engagement; null = a free ball that only joined an island through a pair
      HitBall *pb = nullptr;
      BallSI bs;
      V3 c, v, w;
      V3 a, al;                 // the ball's acceleration (m/s^2) and spin acceleration (rad/s^2) over its last group step: its owned first guess (ball_guess_kept), carried as v and w
      V3 extBaseVS;             // m/s per physics step: gravity and nudge (the part that does not depend on the position)
      Vertex3Ds posStart;
      double lScale = 1.0;
      bool magnetsOn = false;
      bool dragged = false;     // the debug mouse drags the ball: held against gravity and the nudge (Ball::fExt), no magnets
      bool extTaken = false;    // Sources::Begin took this cycle's gravity and nudge out of the velocity (they act in the substeps)
      double endPair = 0.0;     // the energy check: its half of what its ball pairs hold at the island's end
      double magAcc = 0.0;      // m/s2: the magnets' acceleration of this ball at the start of the step (the substep bound)
      double eddyRate = -1.0;   // eddy-current braking of the spin across the coil field, 1/s: evaluated once per cycle (negative = not yet); eddyDir = the field direction
      V3 eddyDir;
      double eStart = 0.0, eScale = 0.0;   // the energy check: the ball's energy at the cycle's start, and what the allowance is a share of
      ContactSurfaceHost *band = nullptr;   // a band that holds the ball (the group step takes the whole island)
      bool held = false;           // a ball a kicker holds (parked) or carries (KickerDesign 1h): infinite mass in the pair law, its velocity given (v), no gravity, spin 0
      V3 heldA;                    // its given acceleration, m/s2 (the arm's path's centripetal pull; 0 parked)
      double feedE = -1.0, reachS = -1.0;   // the energy reach (ReachEnergy): its group's feed energy (J) and its travel over the cycle (m); -1 = not set
      double tbE = -1.0, tbA = 0.0, tbHv = 0.0;   // the travel bound's inputs this cycle (ReachEnergy, the list margin's TravelBound): its group's feed energy (J), forces' acceleration (m/s2), held speed (m/s); tbE -1 = not set
      double vTop = -1.0, eTop = -1.0;      // energy skip test (ReachEnergy): its top speed over the cycle (m/s, EnergyReach's v_max plus a held ball's given speed) and its group's energy at that speed, 1/2 m v_max^2 (J); -1 = not set
      int eGroup = -1;                      // energy skip test: its energy group (ReachEnergy's root)
      double magReach = 0.0;  // the energy reach: |a magnet's pull| on it now, m/s2 (Sources::Begin; on or off the playfield model); reach_max_pull: the magnets' terms over its reach (ReachMagSettle)
      double magFixed = 0.0;  // reach_max_pull: the terms that do not grow with the reach, m/s2: |the held ball-to-ball part| + each air-core or circuit magnet's |pull| at its centre now (Sources::ReachAccFrom)
      bool magCells = false;  // reach_max_pull: a cells magnet carries current: its term grows with the reach (settled with it: ReachMagSettle)
      double gravAcc = 0.0;   // the energy reach: |gravity + nudge| on it, m/s2 (Sources::Begin; 0 for a held ball, whose motion is given), whether or not the substeps take it
      // the energy bound's per-body terms of this contact cycle (ReadsDesign 6), computed once in CullPrepare and read by every ReachEnergy round: boundE its kinetic energy + spin + endStored (J;
      // not held), boundA gravAcc + magReach (m/s2), boundHv a held ball's 2 (|v| + |heldA| T) (m/s); boundCycle: the cycle they belong to (0 = not computed: a lone ball's own cycle)
      uint64_t boundCycle = 0;
      double boundE = 0.0, boundA = 0.0, boundHv = 0.0;
   };

   struct BallHit
   {
      HitBall *a, *b;
      float speed;
   };

   // A ball started touching a surface of a part: the part's script hit event (threshold, duplicate filter) and, for the playfield, the table's impact event
   struct PartHit
   {
      const ContactSurface *s;
      HitBall *pb;
      float speed;        // along the surface normal, engine velocity units
      Vertex3Ds normal;   // from the surface to the ball
   };

   struct Cycle
   {
      double dt = 0.0;   // s
      const ContactSettings *cs = nullptr;
      std::vector<Body> bodies;
      std::vector<std::pair<HitBall *, const char *>> releases;
      std::vector<BallHit> hitEvents;    // deferred events: dispatched after the write-back
      std::vector<PartHit> partHits;     // likewise
      float hitFloor = 0.5f;             // slowest impact anything but a part's own hit event looks at (the plungers' 0.5, the table's hit_speed_min)
      std::vector<std::pair<int, int>> pairs;
      ContactSystem::Islands islands;
      RubberParams rpBall;               // steel on steel: Hertz with the pair's effective modulus (half of one ball's), no thin layer, no loss tangent
      int steps = 1;                     // the current island's substeps
      std::vector<std::pair<int, int>> links;
      std::vector<int> ballOrder;        // the bodies sorted along the table's x axis by their centre at the cycle start (SortBallsX; ball pair candidates)
      std::vector<std::pair<int, int>> near0;   // the ball pairs whose x intervals [x - R, x + R] overlap (i < j, in i, j order): every pair that may touch now (FindIslands)
      std::vector<double> near0Gap;             // each near0 pair's gap at the cycle start, |ci - cj| - Ri - Rj (m; FindIslands' seeds, read again by ReachEnergy: no step between)
      std::vector<int> pairRec;                 // each pairs entry's record (its number in g_pairRef, contact identity P1; -1 = none): found once when the seeds are made, set at creation (NewPair); erased only after the cycle
      std::vector<std::pair<const HitBall *, int>> ballBody;   // each body's ball -> its index in bodies, sorted by the ball (GatherBalls, once per cycle; BodyOf)
      uint64_t cycleNo = 0;                     // the contact cycle's number (g_contactCycle) for the step's own cycle; 0 = a lone ball's cycle (LoneReach, SleepParts): nothing stored is read
      bool regather = false;                    // the gather again after a push-out: the ball pair miss check is skipped (it ran on the positions the step left), its grouping still kept
   };

   // Sources: anything that acts on one body with no partner. Gravity and the nudge act in the substeps, not as one kick per physics step (a contact stepped without gravity
   // and kicked once per step rattles at the step rate); a magnet's pull follows the ball, so it is evaluated at every substep. Both are velocity increments.
   struct Sources
   {
      // Gravity and nudge: the engine has added this step's increment to the ball already (the stock contacts of everything else rely on it): this cycle's share of it is taken
      // back here and given back in small pieces, so the step ends with the same total.
      // Only while the playfield is one of the surfaces of the contact, or the ball has no contact at all: with the stock plane contact under it the ball needs the engine's kick to stay on the plane.
      // the energy reach: gravity and the nudge act on every ball every cycle, whichever model gives them (the stock engine's kick or the substeps): the drive's acceleration
      // (ReachEnergy's forces term; also a new ball's early query, EngageNear). Reads only: the ball's velocity is not changed here
      static void ReachAcc(Body &w)
      {
         HitBall *const pb = w.pb;
         const Vertex3Ds g = pb->ExternalVelocityIncrement(false);
         ReachAccFrom(w, g, pb->m_magnetic && Magnets::Active() ? pb->ExternalVelocityIncrement(true) : g);
      }
      // the same from the increments already taken (g: without the magnets, a: with them; Begin takes each once)
      static void ReachAccFrom(Body &w, const Vertex3Ds &g, const Vertex3Ds &a)
      {
         w.gravAcc = V3(g.x * VS, g.y * VS, g.z * VS).Length() / PHYSICS_STEPTIME_S;
         // a magnet's pull on a magnetic ball while a coil carries current, whether or not the substeps give it (the stock increment gives it to a ball off the playfield model);
         // reach_max_pull 0: at the ball's place now (the field's change over the cycle's travel is not bounded); 1 (MagnetReachDesign 3a, 3c): each cells magnet's largest pull over the
         // box the ball's reach covers, here the reach 0 (the ball's place; ReachMagSettle grows it with the reach), + each other magnet's and the held ball-to-ball part's magnitude now
         w.magReach = w.magFixed = 0.0;
         w.magCells = false;
         if (w.pb->m_magnetic && Magnets::Active())
         {
            if (!Magnets::ReachMaxPull())
               w.magReach = V3((a.x - g.x) * VS, (a.y - g.y) * VS, (a.z - g.z) * VS).Length() / PHYSICS_STEPTIME_S;
            else
            {
               const HitBall *const pb = w.pb;
               const float p[3] = { pb->m_d.m_pos.x, pb->m_d.m_pos.y, pb->m_d.m_pos.z };   // (the place ExternalVelocityIncrement reads)
               const double pair = V3(pb->m_magPair[0] * VS, pb->m_magPair[1] * VS, pb->m_magPair[2] * VS).Length();
               w.magFixed = (pair + Magnets::OtherPullsInc(p, pb->m_d.m_radius, pb->m_d.m_mass) * VS) / PHYSICS_STEPTIME_S;
               const double c[3] = { w.c.x, w.c.y, w.c.z };
               w.magReach = w.magFixed + Magnets::CellsReachAcc(c, w.bs.R, pb->m_d.m_mass, 0.0, &w.magCells);
            }
         }
      }

      // reach_max_pull (MagnetReachDesign 3b): the magnets' term of a ball whose reach is s: its fixed terms + each cells magnet's largest pull over the box s covers (ReachAccFrom)
      static double ReachMagAt(const Body &w, const double s)
      {
         const double c[3] = { w.c.x, w.c.y, w.c.z };
         return w.magFixed + Magnets::CellsReachAcc(c, w.bs.R, w.pb->m_d.m_mass, s);
      }
      // the reach and the pull settle together: the term over the box the ball's reach s covers; true when it grew (the caller works the reach out again). The term only grows, and as a read
      // of a cell envelope it takes finitely many values as s grows, so the settle ends
      static bool ReachMagSettle(Body &w, const double s)
      {
         if (!w.magCells)
            return false;
         const double m = ReachMagAt(w, s);
         if (!(m > w.magReach))
            return false;
         w.magReach = m;
         w.boundA = w.gravAcc + m;   // (the cycle's kept term, read by the next ReachEnergy round)
         return true;
      }

      static void Begin(Body &w, const double dt, const bool always = false)
      {
         HitBall *const pb = w.pb;
         if (w.held)   // a ball a kicker holds is not stepped (KickerDesign 1h): no gravity, nudge or magnets were given, none are taken or owed
         {
            w.extTaken = true;
            w.magnetsOn = false;
            w.magAcc = 0.0;
            w.extBaseVS = V3();
            return;
         }
         const Vertex3Ds extBase = pb->ExternalVelocityIncrement(false);   // the part that does not depend on the position
         const Vertex3Ds extInc = pb->m_magnetic && Magnets::Active() ? pb->ExternalVelocityIncrement(true) : extBase;   // gravity, nudge, magnets at the start position (no magnet: the same)
         ReachAccFrom(w, extBase, extInc);
         // the engine added nothing (HitBall::UpdateVelocities): every ball's gravity, nudge and magnets act in the substeps; the velocity is the true one, left as it is
         BallControl *const ballControl = g_pplayer->m_physics->GetBallControl();
         w.dragged = ballControl != nullptr && pb->m_pBall == ballControl->GetDraggedBall();
         w.extTaken = true;
         w.extBaseVS = V3(extBase.x * VS, extBase.y * VS, extBase.z * VS);
         w.magnetsOn = !w.dragged && pb->m_magnetic && Magnets::Active();
         w.magAcc = w.magnetsOn ? V3((extInc.x - extBase.x) * VS, (extInc.y - extBase.y) * VS, (extInc.z - extBase.z) * VS).Length() / PHYSICS_STEPTIME_S : 0.0;
      }

      // Eddy-current braking of the ball's spin across the coil field, the one form for the old loop and the group: a steel sphere turning at w in a field B feels a torque (2 pi / 15) sigma R^5 B^2 w
      // against the part of w across B (a spin about the field lines induces nothing). Its rate and direction into the body. The field changes little within a cycle: one evaluation per cycle, at the ball's place then.
      static void EddyBrake(Body &w)
      {
         if (w.eddyRate >= 0.0)
            return;
         w.eddyRate = 0.0;
         if (!w.magnetsOn)
            return;
         const float mp[3] = { (float)(w.c.x / U), (float)(w.c.y / U), (float)(w.c.z / U) };
         const double sigma = Magnets::EddyConductivity();
         double Bf[3];
         if (sigma > 0.0 && Magnets::FieldAt(mp, w.pb->m_d.m_radius, Bf))
         {
            const double b2 = Bf[0] * Bf[0] + Bf[1] * Bf[1] + Bf[2] * Bf[2];
            if (b2 > 1e-8)
            {
               w.eddyDir = V3(Bf[0], Bf[1], Bf[2]) / std::sqrt(b2);
               const double R2 = w.bs.R * w.bs.R;
               w.eddyRate = (2.0 * M_PI / 15.0) * sigma * R2 * R2 * w.bs.R * b2 / w.bs.Inertia();
            }
         }
      }
   };

   // The constants of a body come from the ball's radius, mass and inertia each cycle
   // Always on (DevelopmentRules 8): a ball whose centre, velocity or spin is not a finite number reached the step: a fault upstream (a freed ball, a script, a solver). Reported only,
   // never repaired: one WARN and one on-screen notice per table start (EndTable resets it), naming the ball, its place in the player's ball list (-1 = not a ball in play) and its state.
   inline static bool s_nonFiniteTold = false;
   static void NonFiniteBall(const HitBall *const pb)
   {
      s_nonFiniteTold = true;
      const char *const name = TestDriver::BallName(pb);
      int index = -1;
      for (size_t i = 0; i < g_pplayer->m_vball.size(); i++)
         if (&g_pplayer->m_vball[i]->m_hitBall == pb)
            index = (int)i;
      const Vertex3Ds &p = pb->m_d.m_pos, &v = pb->m_d.m_vel, &am = pb->m_angularmomentum;
      std::ostringstream o;
      o << "Contact: ball " << (name != nullptr ? name : "") << " (index " << index << " of " << g_pplayer->m_vball.size() << " balls in play) has a non-finite state at t=" << g_pplayer->m_time_msec
        << " ms: centre (" << p.x << ", " << p.y << ", " << p.z << ") velocity (" << v.x << ", " << v.y << ", " << v.z << ") spin (" << am.x << ", " << am.y << ", " << am.z
        << "): a fault upstream, reported only (once per table start)";
      PLOGW << o.str();
      if (g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(o.str(), 8000);
   }
   static void LoadBody(Body &w, HitBall *const pb)
   {
      if (!s_nonFiniteTold)
      {
         const Vertex3Ds &p = pb->m_d.m_pos, &v = pb->m_d.m_vel, &am = pb->m_angularmomentum;
         if (!(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z) && std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z) && std::isfinite(am.x) && std::isfinite(am.y) && std::isfinite(am.z)))
            NonFiniteBall(pb);
      }
      w.pb = pb;
      w.bs.R = (double)pb->m_d.m_radius * U;
      w.bs.m = kMassUnitKg * (double)pb->m_d.m_mass;
      w.lScale = (double)pb->Inertia() * DEFAULT_STEPTIME_S;
      w.posStart = pb->m_d.m_pos;
      Vertex3Ds aU;
      w.held = KickerHold::Held(pb, &aU);
      w.heldA = V3((double)aU.x, (double)aU.y, (double)aU.z) * (U / (DEFAULT_STEPTIME_S * DEFAULT_STEPTIME_S));   // U/VPT^2 -> m/s2
   }

   // ---- the ball's owned state (to-do 1.51, runs/2026-11-21-ball-state/design.md; HitBall::m_own) ----
   // The load's change test, part by part (design 3.1-3.4): position, velocity and spin each keep the exact double while their floats are what the engine last wrote for them
   // (a script writing back the very float it read changes nothing); a part whose floats differ was changed outside the engine and takes the float, which replaces the owned
   // value (a script that sets only the velocity leaves the exact position). A changed position, or a ball's first load (no state yet), is a placement (NotePlaced).
   // Idempotent: the floats it takes become the recorded ones, so every later load in the cycle sees no change. A change smaller than the float's step is not seen (design 5.2: no work).
   static void OwnLoad(HitBall *const pb)
   {
      HitBall::OwnState &s = pb->m_own;
      const bool first = !s.set;
      if (first)   // (a new ball has no last step: the straight-line first guess; a placement keeps them, as it keeps v and w)
         for (int i = 0; i < 3; i++)
            s.a[i] = s.al[i] = 0.0;
      if (first || !(pb->m_d.m_pos == s.pos))
      {
         s.pos = pb->m_d.m_pos;
         s.c[0] = (double)s.pos.x * U; s.c[1] = (double)s.pos.y * U; s.c[2] = (double)s.pos.z * U;
         NotePlaced(pb);
         if (first)
            g_placedNew.push_back(pb);
      }
      if (first || !(pb->m_d.m_vel == s.vel))
      {
         s.vel = pb->m_d.m_vel;
         s.v[0] = (double)s.vel.x * VS; s.v[1] = (double)s.vel.y * VS; s.v[2] = (double)s.vel.z * VS;
      }
      if (first || !(pb->m_angularmomentum == s.am))
      {
         s.am = pb->m_angularmomentum;
         const double wScale = 1.0 / ((double)pb->Inertia() * DEFAULT_STEPTIME_S);
         s.w[0] = (double)s.am.x * wScale; s.w[1] = (double)s.am.y * wScale; s.w[2] = (double)s.am.z * wScale;
      }
      s.set = true;
   }
   static V3 OwnC(const HitBall *const pb) { return V3(pb->m_own.c[0], pb->m_own.c[1], pb->m_own.c[2]); }   // (after the load: every ball has a state)
   static V3 OwnV(const HitBall *const pb) { return V3(pb->m_own.v[0], pb->m_own.v[1], pb->m_own.v[2]); }
   static V3 OwnW(const HitBall *const pb) { return V3(pb->m_own.w[0], pb->m_own.w[1], pb->m_own.w[2]); }
   static V3 OwnA(const HitBall *const pb) { return V3(pb->m_own.a[0], pb->m_own.a[1], pb->m_own.a[2]); }   // (the ball's last acceleration and spin's: ball_guess_kept)
   static V3 OwnAl(const HitBall *const pb) { return V3(pb->m_own.al[0], pb->m_own.al[1], pb->m_own.al[2]); }
   // The engine's one write of a ball's state (design 4.1: the step's write-back, the sleep's zero, an engagement's seat): the owned doubles and the floats together, the floats
   // recorded as written, so the next load sees no outside change. Writing the floats does no work (17.5): the ball goes on from the doubles.
   static void WriteBall(HitBall *const pb, const V3 &c, const V3 &v, const V3 &w)
   {
      HitBall::OwnState &s = pb->m_own;
      const double lScale = (double)pb->Inertia() * DEFAULT_STEPTIME_S;
      s.c[0] = c.x; s.c[1] = c.y; s.c[2] = c.z;
      s.v[0] = v.x; s.v[1] = v.y; s.v[2] = v.z;
      s.w[0] = w.x; s.w[1] = w.y; s.w[2] = w.z;
      pb->m_d.m_pos = Vertex3Ds((float)(c.x / U), (float)(c.y / U), (float)(c.z / U));
      pb->m_d.m_vel = Vertex3Ds((float)(v.x / VS), (float)(v.y / VS), (float)(v.z / VS));
      pb->m_angularmomentum = Vertex3Ds((float)(w.x * lScale), (float)(w.y * lScale), (float)(w.z * lScale));
      s.pos = pb->m_d.m_pos;
      s.vel = pb->m_d.m_vel;
      s.am = pb->m_angularmomentum;
      s.set = true;
   }
   static void WriteMoved(HitBall *const pb, const V3 &c, const V3 &v, const V3 &w, const V3 &a, const V3 &al, const Vertex3Ds &posStart) /* TEMP alone2: the step's write of a ball moved for the whole cycle (WriteBack's tail) */
   { /* TEMP */
      WriteBall(pb, c, v, w); /* TEMP */
      HitBall::OwnState &own = pb->m_own;   // (with them, its last acceleration and spin's: the next cycle's first guess, ball_guess_kept) /* TEMP (moved) */
      own.a[0] = a.x; own.a[1] = a.y; own.a[2] = a.z; /* TEMP (moved) */
      own.al[0] = al.x; own.al[1] = al.y; own.al[2] = al.z; /* TEMP (moved) */
      const Vertex3Ds ds = pb->m_d.m_pos - posStart; /* TEMP (moved) */
      pb->m_lastEventSqrDist += ds.LengthSquared(); /* TEMP (moved) */
#ifdef C_DYNAMIC /* TEMP (moved) */
      pb->m_drsq = ds.LengthSquared(); /* TEMP (moved) */
#endif /* TEMP (moved) */
      pb->m_rubberAdvanced = true;   // the ball has been moved for the whole cycle (else HitBall::UpdateDisplacements moves its floats again) /* TEMP (moved) */
   } /* TEMP */
   // TEMP alone: back to today's path; the contact's state handed back to its records (as the island's write-back keeps them) so the next full cycle continues the same contact
   static void TempAloneLeave(const int why) /* TEMP */
   { /* TEMP */
      TempKept &k = g_kept; /* TEMP */
      k.on = false; /* TEMP */
      k.why[why]++; /* TEMP */
      HitBall *const pb = k.pb; /* TEMP */
      bool alive = false; /* TEMP */
      for (auto *const b : g_pplayer->m_vball) /* TEMP */
         alive = alive || &b->m_hitBall == pb; /* TEMP */
      if (!alive || pb->m_contact != k.e) /* TEMP: the ball is gone: nothing to hand back */
         return; /* TEMP */
      k.hitting = false; /* TEMP keptHit: a hit in progress is today's path's from here (its contacts handed back as they are) */
      k.tOver = 0.0; /* TEMP consth: today's path takes the ball as it is (up to one hit step past the cycle's end) */
      for (int c = 0; c < k.k.S.nc; c++) /* TEMP keptHit: every held contact's state to its own row */
      { /* TEMP */
      if (k.hosts[c] == nullptr) /* TEMP keptHit */
         continue; /* TEMP keptHit */
      ContactMem &km = k.e->Mem(k.hosts[c], k.surfs[c]); /* TEMP keptHit (was the playfield's only) */
      const double *const x = k.k.s + 9 + 7 * c; /* TEMP keptHit */
      const bool t = k.k.S.Depth(c, k.k.s) > 0.0; /* TEMP keptHit */
      km.touching = t; /* TEMP */
      km.lasting = t && km.lasting; /* TEMP */
      km.xi = t ? V3(x[0], x[1], x[2]) : V3(); /* TEMP */
      km.ra = RubberContact::RollAngle(); /* TEMP */
      if (t) /* TEMP */
      { /* TEMP */
         km.ra.th = V3(x[3], x[4], x[5]); /* TEMP */
         km.ra.tw = x[6]; /* TEMP */
      } /* TEMP */
      km.sm = RubberContact::SlipMem(); /* TEMP: (as LhWrite: no record from the local state) */
      if (!t) /* TEMP */
         km.reff = 0.0; /* TEMP */
      else if (!(km.reff > 0.0)) /* TEMP keptHit: a held plane touched in the kept frame: its radius the ball's (LhFlat's reff = R) */
         km.reff = k.k.S.R; /* TEMP keptHit */
      for (SurfaceContact &it : k.e->items) /* TEMP */
         if (it.r == k.hosts[c]) /* TEMP keptHit */
         { /* TEMP */
            it.touching = t; /* TEMP */
            SurfaceState &ss = it.Surf(k.surfs[c]); /* TEMP keptHit */
            ss.endKept.Clear(); /* TEMP */
            ss.keptGap.on = false; /* TEMP */
            ss.keptGap.ClearPieces(); /* TEMP */
            break; /* TEMP */
         } /* TEMP */
      } /* TEMP keptHit */
   } /* TEMP */
   // TEMP alone: a cycle LeanTry took whole (its offer, the row captured at the island's write-back) becomes the kept ball when it is the only ball. Clearance C: the largest r
   // (doubling from LeanTry's one-cycle reach to 0.1 m, the entry search's cost cap; then 4 halvings) for which the ball's finder query out to r lists no static mesh host but the
   // playfield and OnePlane holds (one region of normal n, no outline edge, corner, curve or groove within R + r); then each fixed non-mesh host's box distance less R and each
   // moving part's CullDist less R (the part cull's reach)
   static void TempAloneEnter(const double dt) /* TEMP */
   { /* TEMP */
      TempKept &k = g_kept; /* TEMP */
      GroupStep::TempAloneOffer &o = GroupStep::TempAlone(); /* TEMP */
      const bool offered = o.on && k.pendPb != nullptr; /* TEMP */
      HitBall *const pb = k.pendPb; /* TEMP */
      o.on = false; /* TEMP */
      k.pendPb = nullptr; /* TEMP */
      if (!offered) /* TEMP */
         return; /* TEMP */
      if (g_pplayer->m_vball.size() != 1 || &g_pplayer->m_vball[0]->m_hitBall != pb || pb->m_contact != k.pendE) /* TEMP */
      { /* TEMP */
         k.noEntry++; /* TEMP */
         return; /* TEMP */
      } /* TEMP */
      const SurfaceContact *row = nullptr; /* TEMP */
      for (const SurfaceContact &it : k.pendE->items) /* TEMP */
         if (it.r == k.pendHost) /* TEMP */
         { /* TEMP */
            row = &it; /* TEMP */
            break; /* TEMP */
         } /* TEMP */
      if (row == nullptr) /* TEMP */
      { /* TEMP */
         k.noEntry++; /* TEMP */
         return; /* TEMP */
      } /* TEMP */
      const auto t0 = std::chrono::steady_clock::now(); /* TEMP */
      const V3 c(o.s[0], o.s[1], o.s[2]), v(o.s[3], o.s[4], o.s[5]), n(o.S.n[0][0], o.S.n[0][1], o.S.n[0][2]); /* TEMP */
      BallSI bs; /* TEMP */
      bs.R = o.S.R; /* TEMP */
      bs.m = o.S.m; /* TEMP */
      const double gl = std::sqrt(o.S.g[0] * o.S.g[0] + o.S.g[1] * o.S.g[1] + o.S.g[2] * o.S.g[2]); /* TEMP */
      const double reach1 = (v.Length() + gl * dt) * dt; /* TEMP: LeanTry's one-cycle reach */
      thread_local std::vector<ContactHost *> hosts; /* TEMP */
      const int nH = o.S.nc; /* TEMP keptHit: the held contacts (0 the playfield) */
      const SurfaceContact *rows[GroupStep::LhSolve::kC] = {}; /* TEMP keptHit: each held plane's row on the ball's list (none: not held) */
      rows[0] = row; /* TEMP keptHit */
      for (int j = 1; j < nH; j++) /* TEMP keptHit */
         for (const SurfaceContact &it : k.pendE->items) /* TEMP keptHit */
            if (k.pendHosts[j] != nullptr && it.r == k.pendHosts[j]) /* TEMP keptHit */
            { /* TEMP keptHit */
               rows[j] = &it; /* TEMP keptHit */
               break; /* TEMP keptHit */
            } /* TEMP keptHit */
      const auto pass = [&](const double r) { /* TEMP */
         k.searchQ++; /* TEMP */
         ContactSurfaceHost::FinderQueryAt(pb, c, bs.R, r + 1e-9); /* TEMP build 2: every object, no candidate restriction; 1 nm over r: QueryRoom's rounding room (OnePlane needs room > r) */
         hosts.clear(); /* TEMP */
         ContactSurfaceHost::FinderHosts(pb, hosts); /* TEMP */
         for (ContactHost *const h : hosts) /* TEMP */
            if (static_cast<const ContactSurface *>(h) != k.pendHost) /* TEMP */
            { /* TEMP keptHit: a held plane's host passes when its own faces within R + r are one plane, its held one (OnePlane); any other host stops the clearance */
               int j = 1; /* TEMP keptHit */
               while (j < nH && !(rows[j] != nullptr && static_cast<const ContactSurface *>(h) == k.pendHosts[j])) /* TEMP keptHit */
                  j++; /* TEMP keptHit */
               if (j >= nH) /* TEMP keptHit */
                  return k.lastStop = "N:" + h->Name(), k.passWhy[0]++, false; /* TEMP build 2 */
               if (!k.pendHosts[j]->OnePlane(bs, *rows[j], c, r, V3(o.S.n[j][0], o.S.n[j][1], o.S.n[j][2]))) /* TEMP keptHit */
                  return k.lastStop = "H:" + h->Name(), k.passHeldOP++, false; /* TEMP keptHit: the held plane's own edge, corner or other face within reach (the wall-edge cap) */
            } /* TEMP keptHit */
         return k.pendHost->OnePlane(bs, *row, c, r, n) || (k.lastStop = "F:playfield OnePlane", k.passWhy[1]++, false); /* TEMP build 2 */
      }; /* TEMP */
      double lo = 0.0, hi = 0.0; /* TEMP */
      if (pass(reach1)) /* TEMP */
      { /* TEMP */
         lo = reach1; /* TEMP */
         while (lo < 0.1) /* TEMP */
         { /* TEMP */
            if (pass(2.0 * lo)) /* TEMP */
               lo *= 2.0; /* TEMP */
            else /* TEMP */
            { /* TEMP */
               hi = 2.0 * lo; /* TEMP */
               break; /* TEMP */
            } /* TEMP */
         } /* TEMP */
         for (int i = 0; hi > 0.0 && i < 4; i++) /* TEMP */
         { /* TEMP */
            const double m = 0.5 * (lo + hi); /* TEMP */
            if (pass(m)) /* TEMP */
               lo = m; /* TEMP */
            else /* TEMP */
               hi = m; /* TEMP */
         } /* TEMP */
      } /* TEMP */
      double C = lo; /* TEMP */
      std::string stop = hi > 0.0 || lo == 0.0 ? k.lastStop : std::string("none (0.1 m cap)"); /* TEMP keptHit build 2: the refusal at the search's last failed pass */
      k.parts.clear(); /* TEMP */
      for (ContactHost *const h : ContactHost::Registry()) /* TEMP */
      { /* TEMP */
         if (ContactMovingPart *const mp = h->MovingPart()) /* TEMP */
         { /* TEMP */
            k.parts.push_back(mp); /* TEMP */
            if (h->m_enabled && h->m_set.contact && mp->CullDist(c) - bs.R < C) /* TEMP keptHit build 2 (the stop's name) */
            { /* TEMP keptHit build 2 */
               C = mp->CullDist(c) - bs.R; /* TEMP */
               stop = "P:" + h->Name(); /* TEMP keptHit build 2 */
            } /* TEMP keptHit build 2 */
            continue; /* TEMP */
         } /* TEMP */
         if (h->FinderObjIndex() >= 0 || static_cast<const ContactSurface *>(h) == k.pendHost || !h->m_enabled || !h->m_set.contact) /* TEMP */
            continue; /* TEMP */
         const FRect3D &bb = h->m_hitBBox; /* TEMP */
         const double px = c.x / U, py = c.y / U, pz = c.z / U; /* TEMP */
         const double dx = std::max({ (double)bb.left - px, 0.0, px - (double)bb.right }), dy = std::max({ (double)bb.top - py, 0.0, py - (double)bb.bottom }), /* TEMP */
                      dz = std::max({ (double)bb.zlow - pz, 0.0, pz - (double)bb.zhigh }); /* TEMP */
         if (std::sqrt(dx * dx + dy * dy + dz * dz) * U - bs.R < C) /* TEMP keptHit build 2 (the stop's name) */
         { /* TEMP keptHit build 2 */
            C = std::sqrt(dx * dx + dy * dy + dz * dz) * U - bs.R; /* TEMP */
            stop = "B:" + h->Name(); /* TEMP keptHit build 2 */
         } /* TEMP keptHit build 2 */
      } /* TEMP */
      k.stopBy[(C > reach1 ? "entered " : "refused ") + stop]++; /* TEMP keptHit build 2 */
      k.searchUs += std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count(); /* TEMP */
      if (!(C > reach1)) /* TEMP */
      { /* TEMP */
         k.noEntry++; /* TEMP */
         return; /* TEMP */
      } /* TEMP */
      k.on = true; /* TEMP */
      k.pb = pb; /* TEMP */
      k.e = k.pendE; /* TEMP */
      k.host = k.pendHost; /* TEMP */
      k.surf = k.pendSurf; /* TEMP */
      for (int j = 0; j < GroupStep::LhSolve::kC; j++) /* TEMP keptHit: the held rows (a held plane with no row on the ball's list: none, never handed back; its contact stays in the problem) */
      { /* TEMP keptHit */
         k.hosts[j] = j == 0 ? k.pendHost : j < nH && rows[j] != nullptr ? k.pendHosts[j] : nullptr; /* TEMP keptHit */
         k.surfs[j] = j == 0 ? k.pendSurf : k.pendSurfs[j]; /* TEMP keptHit */
         k.hitC[j] = k.seen[j] = false; /* TEMP keptHit */
         k.prevOn[j] = j < nH && o.S.Depth(j, o.s) > 0.0; /* TEMP keptHit */
      } /* TEMP keptHit */
      k.hitting = false; /* TEMP keptHit */
      k.tOver = 0.0; /* TEMP consth */
      k.heldEntries += nH > 1 ? 1 : 0; /* TEMP keptHit */
      k.heldCont += nH - 1; /* TEMP keptHit */
      k.c0 = c; /* TEMP */
      k.C = C; /* TEMP */
      k.ext = pb->ExternalVelocityIncrement(false); /* TEMP */
      k.k = o; /* TEMP */
      k.entries++; /* TEMP */
      k.n2 = 0; /* TEMP alone2 */
      { /* TEMP alone2 build 1: at entry, the offered state (s0) against the ball's owned state (s1: c, v) and its floats (fl, m); dxv: offered x - owned x */
         const double own[6] = { pb->m_own.c[0], pb->m_own.c[1], pb->m_own.c[2], pb->m_own.v[0], pb->m_own.v[1], pb->m_own.v[2] }; /* TEMP */
         const double fl[3] = { pb->m_d.m_pos.x * U, pb->m_d.m_pos.y * U, pb->m_d.m_pos.z * U }; /* TEMP */
         GroupStep::TempA2Row("enter", g_contactCycle, g_pplayer->m_time_msec, 1, k.entries, dt, o.s, own, own, fl, o.s[0] - own[0], o.S.Depth(0, o.s), o.S.Depth(0, own), o.dprev[0], o.hPrev); /* TEMP */
      } /* TEMP */
      k.cSum += C; /* TEMP */
      k.cMin = std::min(k.cMin, C); /* TEMP */
   } /* TEMP */
   // TEMP alone: a kept ball's cycle: the leave tests, then the held plane in closed form (LhSolve::Depth), one LhSolve step, the ball written once (WriteBall), the losses booked.
   // False: today's path takes this cycle (the state handed back first)
   static bool TempAloneCycle(const double dt) /* TEMP */
   { /* TEMP */
      TempKept &k = g_kept; /* TEMP */
      if (!k.on) /* TEMP */
         return false; /* TEMP */
      HitBall *const pb = k.pb; /* TEMP */
      const auto &vb = g_pplayer->m_vball; /* TEMP */
      GroupStep::TempAloneOffer &o = k.k; /* TEMP */
      GroupStep::LhSolve &S = o.S; /* TEMP */
      int why = -1; /* TEMP */
      if (vb.size() != 1 || &vb[0]->m_hitBall != pb || pb->m_contact != k.e || !pb->m_own.set) /* TEMP: another ball, or this one gone */
         why = 0; /* TEMP */
      else if (std::memcmp(pb->m_own.c, o.s, sizeof(double) * 3) != 0 || std::memcmp(pb->m_own.v, o.s + 3, sizeof(double) * 3) != 0 || std::memcmp(pb->m_own.w, o.s + 6, sizeof(double) * 3) != 0) /* TEMP alone2: a script or driver move: the owned state (LoadBalls has taken any outside change into it) is no longer the kept state the last kept cycle wrote */
         why = 1; /* TEMP */
      else if (KickerHold::Held(pb) || pb->m_d.m_lockedInKicker || pb->m_sleepGroup != 0) /* TEMP */
         why = 2; /* TEMP */
      else if (Magnets::Active() || (g_pplayer->m_physics->GetBallControl() != nullptr && pb->m_pBall == g_pplayer->m_physics->GetBallControl()->GetDraggedBall())) /* TEMP: any magnet on; a dragged ball */
         why = 3; /* TEMP */
      else if (!(pb->ExternalVelocityIncrement(false) == k.ext)) /* TEMP: a nudge (gravity + nudge changed) */
         why = 4; /* TEMP */
      else /* TEMP */
         for (const ContactMovingPart *const mp : k.parts) /* TEMP: every moving part, the turntable disc included */
            if (!PartQuiet(mp)) /* TEMP */
            { /* TEMP */
               why = 5; /* TEMP */
               break; /* TEMP */
            } /* TEMP */
      if (why < 0) /* TEMP */
      { /* TEMP */
         const V3 c(o.s[0], o.s[1], o.s[2]), v(o.s[3], o.s[4], o.s[5]); /* TEMP */
         const double gl = std::sqrt(S.g[0] * S.g[0] + S.g[1] * S.g[1] + S.g[2] * S.g[2]); /* TEMP */
         if ((c - k.c0).Length() + (v.Length() + gl * dt) * dt >= k.C) /* TEMP: travel since entry + this cycle's reach */
            why = 6; /* TEMP */
      } /* TEMP */
      if (why >= 0) /* TEMP */
      { /* TEMP */
         TempAloneLeave(why); /* TEMP */
         return false; /* TEMP */
      } /* TEMP */
      static const bool chk = getenv("VPX_GROUP_STATS") != nullptr; /* TEMP: the book check, untimed runs only */
      const auto tK0 = std::chrono::steady_clock::now(); /* TEMP keptHit */
      const double e0 = chk ? S.Energy(o.s) : 0.0; /* TEMP */
      // TEMP keptHit: the cycle in steps on the same LhSolve: no hit -> one step to the cycle's end, or one step to the earliest predicted touch of a held plane not touching
      // (TouchRoot at gap 0: hit_event F1's gap-0 time under the constant closing a, here gravity's); a hit (a held plane that closes) -> steps of tc / local_hit_steps (LocalHit's
      // HitTc at the closing speed the contact's energy gives) until every hit contact opens by its law (LhSolve::Opening) or local_hit_hold tc (it stays as a lasting contact);
      // a hit that reaches the cycle's end goes on next cycle. All or nothing: a failed step or a rise over 1 uJ writes nothing and today's path takes the whole cycle
      constexpr int kC = GroupStep::LhSolve::kC; /* TEMP keptHit */
      const int nc = S.nc, ns = 9 + 7 * nc; /* TEMP keptHit */
      double s[GroupStep::LhSolve::kS], y[GroupStep::LhSolve::kS] = {}, dp[kC], d0s[kC] = {}, vTouch[kC] = {}; /* TEMP keptHit */
      std::memcpy(s, o.s, sizeof(s)); /* TEMP keptHit */
      std::memcpy(dp, o.dprev, sizeof(dp)); /* TEMP keptHit */
      static const bool constH = []() { const char *const e = getenv("VPX_TEMP_CONSTH"); return e != nullptr && atoi(e) == 1; }(); /* TEMP consth (brief_consth.md): a hit stepped at one h (hHit, from the stiffness at the peak depth its closing energy reaches) to its end, across cycle ends; the entry and the exit's last piece sized by TrapStep */
      double hP = o.hasPrev ? o.hPrev : dt, hHit = k.hHit, tHold = k.tHold, tl = k.tl, t = constH ? k.tOver : 0.0; /* TEMP keptHit (consth: from the last hit step's end past the cycle's end) */
      bool hasP = o.hasPrev, hitting = k.hitting, hitC[kC], seen[kC], prevOn[kC], wr0[kC], started[kC] = {}; /* TEMP keptHit */
      std::memcpy(hitC, k.hitC, sizeof(hitC)); /* TEMP keptHit */
      std::memcpy(seen, k.seen, sizeof(seen)); /* TEMP keptHit */
      std::memcpy(prevOn, k.prevOn, sizeof(prevOn)); /* TEMP keptHit */
      for (int c = 0; c < nc; c++) /* TEMP keptHit */
         wr0[c] = S.Depth(c, s) > 0.0; /* TEMP keptHit */
      double lN = 0.0, lS = 0.0, lD = 0.0, lR = 0.0, lT = 0.0, riseMax = -1e30; /* TEMP */
      long steps = 0, hitStepsC = 0, sepC = 0, holdC = 0, kinds[3] = {}; /* TEMP keptHit */
      const bool hitIn = hitting; /* TEMP keptHit: a hit carried in from the last cycle */
      static const bool shortOn = []() { const char *const e = getenv("VPX_TEMP_SHORT"); return e != nullptr && atoi(e) == 1; }(); /* TEMP short: plain explicit steps (LhSolve::ShortStep) in place of S.Step */
      static const double share = []() { const char *const e = getenv("VPX_TEMP_SHORT_SHARE"); return e != nullptr && *e ? atof(e) : 0.2; }(); /* TEMP short: h = share / w_max (semi-implicit Euler stable for w h < 2; energy error ~ (w h)^2) */
      static const double shareRest = []() { const char *const e = getenv("VPX_TEMP_SHARE_REST"); return e != nullptr && *e ? atof(e) : share; }(); /* TEMP rest: the share for a step with no hit in progress and no predicted touch in it (Verlet stable to w h < 2); unset = the hit share */
      double eHit0 = k.hitE0, lHit = k.hitL, wMx = 0.0; /* TEMP short */
      static const bool verletOn = []() { const char *const e = getenv("VPX_TEMP_VERLET"); return e != nullptr && atoi(e) == 1; }(); /* TEMP verlet build 2: velocity Verlet (LhSolve::VerletStep) in place of ShortStep's semi-implicit Euler */
      static const bool stepWOn = []() { const char *const e = getenv("VPX_TEMP_STEPW"); return e != nullptr && atoi(e) == 1; }(); /* TEMP verlet build 2: the step's w from the stiffness at the deepest depth the step can reach (ShortForce) */
      static const bool exitCutOn = []() { const char *const e = getenv("VPX_TEMP_EXITCUT"); return e != nullptr && atoi(e) == 1; }(); /* TEMP exit (brief_exit.md): VerletStep ends a step where an opening pressed contact's depth reaches 0 */
      static const bool subOn = []() { const char *const e = getenv("VPX_TEMP_SUB"); return e != nullptr && atoi(e) == 1; }(); /* TEMP sub (brief_sub.md): a rest-share Verlet step steps the squash alone at the short step inside it */
      static const bool subAvgOn = []() { const char *const e = getenv("VPX_TEMP_SUBAVG"); return e == nullptr || atoi(e) != 0; }(); /* TEMP sub2: the end's Coulomb cap and patch from the push averaged over the short steps (on unless =0) */
      const long long sub0 = GroupStep::LhSolve::subSteps; /* TEMP sub: the count at this cycle's start */
      GroupStep::LhSolve::SF vF; /* TEMP verlet build 2: the last step's end force, kept within this cycle */
      bool vFOk = false; /* TEMP */
      double crS[18] = {}, crCyc[18] = {}, resCyc = 0.0; /* TEMP verlet build 1:this step's energy made by term, the cycle's, the cycle's largest step residual (E end + losses - E start - the terms' sum) */
      static FILE *const trf = []() { const char *const p = getenv("VPX_TEMP_TERMS"); FILE *const q = p != nullptr && *p ? fopen(p, "w") : nullptr; if (q != nullptr) { fprintf(q, "kind,t_ms,c,v_ms,bal_uJ,sum_uJ,res_uJ,steps"); for (int b = 0; b < 18; b++) fprintf(q, ",b%d", b); fprintf(q, "\n"); } return q; }(); /* TEMP verlet build 1: H a hit's terms (touch to its end), C a kept cycle's (book rise over 1 uJ), uJ */
      const auto trRow = [](const char *kind, const int c, const double v, const double bal, const double *cr, const double res, const long st) { /* TEMP verlet build 1 */
         if (trf == nullptr) /* TEMP */
            return; /* TEMP */
         double sm = 0.0; /* TEMP */
         for (int b = 0; b < 18; b++) /* TEMP */
            sm += cr[b]; /* TEMP */
         fprintf(trf, "%s,%u,%d,%.5f,%.5g,%.5g,%.3g,%ld", kind, g_pplayer->m_time_msec, c, v, bal * 1e6, sm * 1e6, res * 1e6, st); /* TEMP */
         for (int b = 0; b < 18; b++) /* TEMP */
            fprintf(trf, ",%.5g", cr[b] * 1e6); /* TEMP */
         fprintf(trf, "\n"); /* TEMP */
      }; /* TEMP verlet build 1 */
      const auto closing = [&S](const int c, const double *x) { return -(S.n[c][0] * x[3] + S.n[c][1] * x[4] + S.n[c][2] * x[5]); }; /* TEMP keptHit */
      const auto startHit = [&](const int c, const double vc) { /* TEMP keptHit: LocalHit's step: tc / local_hit_steps at the closing speed the contact's energy gives */
         hitC[c] = true; /* TEMP */
         if (hitting) /* TEMP: a contact that closes inside the hit joins it */
            return; /* TEMP */
         if (shortOn && chk) /* TEMP short: the hit's balance starts here */
         { /* TEMP */
            eHit0 = S.Energy(s); /* TEMP */
            lHit = 0.0; /* TEMP */
            for (int b = 0; b < 18; b++) /* TEMP verlet build 1: the terms from the step the contact closed in (zero before a step: the balance's window plus that step) */
               k.trCr[b] = crS[b]; /* TEMP */
            k.trV = vc; /* TEMP */
            k.trC = c; /* TEMP */
            k.trRes = 0.0; /* TEMP */
            k.trSteps = 0; /* TEMP */
         } /* TEMP */
         const auto &L = S.L[c]; /* TEMP */
         const double d = S.Depth(c, s); /* TEMP */
         const double vE = std::sqrt(std::max(vc, 0.0) * std::max(vc, 0.0) + (d > 0.0 ? 2.0 * L.V(d) / L.mRed : 0.0)); /* TEMP */
         const double tc = GroupStep::Group::HitTc(L.kH, 0.0, L.mRed, vE); /* TEMP */
         hitting = true; /* TEMP */
         tl = 0.0; /* TEMP */
         hHit = tc / std::max(o.hitSteps, 1.0); /* TEMP */
         tHold = o.hold * tc; /* TEMP */
         if (constH) /* TEMP consth: the hit's one step: the share rule (VerletStep's share / w, share / (c/m)) at the state moved to the peak depth its energy reaches (DPk, DOfE): ShortForce there, no copy of its stiffness rules */
            hHit = S.HitH(c, s, d, vc, share, dt); /* TEMP anyhit: consth's piece moved into LhSolve::HitH (shared with LocalHit) */
         k.chMin = 1e30; /* TEMP consth: the hit's step counters (both paths) */
         k.chMax = k.chRat = 0.0; /* TEMP consth */
         k.chEnt = k.chExB = k.chTch = k.chCut = 0; /* TEMP consth */
         kinds[c == 0 ? 0 : std::fabs(S.n[c][2]) < 0.5 ? 1 : 2]++; /* TEMP: 0 playfield landing, 1 wall, 2 ramp floor / other */
      }; /* TEMP keptHit */
      while (t < dt - 1e-12) /* TEMP keptHit */
      { /* TEMP */
         for (int b = 0; b < 18; b++) /* TEMP verlet build 1 */
            crS[b] = 0.0; /* TEMP */
         double h = constH && hitting ? hHit : dt - t; /* TEMP (consth: a hit's step, past the cycle's end too) */
         int cT = -1, cN = -1; /* TEMP (consth: cN the contact closing now) */
         bool touchNow = false; /* TEMP rest: a held plane not touching closes now (stepped by ShortStep / VerletStep, no approach step) */
         bool zl[kC] = {}; /* TEMP sub3: contact at depth exactly 0 and leaving at this step's start */
         for (int c = 0; c < nc; c++) /* TEMP sub3 */
            if (const double d = S.Depth(c, s); std::fabs(d) <= 1e-12 && closing(c, s) < 0.0) /* TEMP sub3 */
            { /* TEMP sub3 */
               zl[c] = d == 0.0; /* TEMP sub3 */
               (zl[c] ? GroupStep::LhSolve::zLeave : GroupStep::LhSolve::zNear)++; /* TEMP sub3 */
            } /* TEMP sub3 */
         if (hitting && !shortOn) /* TEMP (short: the touch roots in a hit too; ShortStep sets its own step) */
            h = std::min(hHit, dt - t); /* TEMP: the last hit step cut at the cycle's end */
         else /* TEMP: the predicted touch (Requirements J1: one rule, TouchRoot) of each held plane not touching */
            for (int c = 0; c < nc; c++) /* TEMP */
               if (const double d = S.Depth(c, s); d <= 0.0) /* TEMP */
               { /* TEMP */
                  const double tr = GroupStep::TouchRoot(-d, closing(c, s), -(S.n[c][0] * S.g[0] + S.n[c][1] * S.g[1] + S.n[c][2] * S.g[2]), 0.0); /* TEMP */
                  if (shortOn && tr < 1e-9) /* TEMP short: closing now: stepped by ShortStep from its closing energy, no zero-length approach */
                  { /* TEMP rest */
                     touchNow = true; /* TEMP rest: a touch inside this step: the hit share */
                     cN = cN < 0 ? c : cN; /* TEMP consth: the first contact closing now */
                     continue; /* TEMP */
                  } /* TEMP rest */
                  if (tr < h) /* TEMP */
                  { /* TEMP */
                     h = tr; /* TEMP */
                     cT = c; /* TEMP */
                  } /* TEMP */
               } /* TEMP */
         if (cT >= 0 && zl[cT]) /* TEMP sub3 */
            GroupStep::LhSolve::zCut++; /* TEMP sub3 */
         if (cT >= 0 && h < 1e-9) /* TEMP: at the touch now: the hit starts without an approach step */
         { /* TEMP */
            startHit(cT, closing(cT, s)); /* TEMP */
            continue; /* TEMP */
         } /* TEMP */
         if (constH && verletOn && shortOn && cN >= 0 && !hitting) /* TEMP consth: a contact closing now starts the hit before its entry step (the entry is a hit step: hHit and TrapStep) */
         { /* TEMP consth */
            startHit(cN, closing(cN, s)); /* TEMP consth */
            h = cT >= 0 ? std::min(h, hHit) : hHit; /* TEMP consth: the hit's step, or a nearer touch */
         } /* TEMP consth */
         S.h = h; /* TEMP */
         const double lSum0 = lN + lS + lD + lR + lT; /* TEMP short */
         if (shortOn) /* TEMP short: one plain step (its h at most the cycle's rest or the next touch); no energy rule (lead 2026-12-21: recorded, not fallen back) */
         { /* TEMP */
            for (int c = 0; c < nc; c++) /* TEMP: the depth history, as S.Step leaves it */
               d0s[c] = S.Depth(c, s); /* TEMP */
            const double shareStep = hitting || cT >= 0 || touchNow ? share : shareRest; /* TEMP rest: a step with no hit in progress and no predicted touch in it takes the rest share */
            const bool cH = constH && verletOn && hitting; /* TEMP consth: a hit step: h fixed (hHit or the touch), only the entry and the exit's last piece shortened (TrapStep) */
            if (cH) /* TEMP consth */
            { /* TEMP consth */
               if (cT >= 0) /* TEMP consth: a new touch shortened it */
                  k.chTch++; /* TEMP consth */
               if (!vFOk) /* TEMP consth: the start force (VerletStep takes it as its f0: the same call it makes) */
               { /* TEMP consth */
                  S.ShortForce(s, h, shareStep, stepWOn, vF); /* TEMP consth */
                  vFOk = true; /* TEMP consth */
               } /* TEMP consth */
               if (chk) /* TEMP consth: the share rule's h against hHit, for the report */
                  k.chRat = std::max(k.chRat, hHit * std::max(std::sqrt(vF.w2), vF.cm) / share); /* TEMP consth */
               h = S.HitTrim(s, h, vF, k.chEnt, k.chExB); /* TEMP anyhit: consth's piece moved into LhSolve::HitTrim (shared with LocalHit) */
            } /* TEMP consth */
            if (verletOn) /* TEMP verlet build 2 */
               S.h = S.VerletStep(s, y, h, cH ? 1e30 : shareStep, lN, lS, lD, lR, lT, wMx, chk, chk ? crS : nullptr, stepWOn, vF, vFOk, exitCutOn, subOn && shareStep != share, subAvgOn); /* TEMP (exit: exitCutOn; sub: rest-share steps only; sub2: subAvgOn) (consth: share 1e30: h as given) */
            else /* TEMP */
               S.h = S.ShortStep(s, y, h, shareStep, lN, lS, lD, lR, lT, wMx, chk, chk ? crS : nullptr, stepWOn); /* TEMP (verlet build 1: the terms, stats runs only) */
            if (cH && S.h < h) /* TEMP consth: the exit cut ended it at d = 0 */
               k.chCut++; /* TEMP consth */
            if (chk && hitting) /* TEMP consth: the hit's step lengths */
            { /* TEMP consth */
               k.chMin = std::min(k.chMin, S.h); /* TEMP consth */
               k.chMax = std::max(k.chMax, S.h); /* TEMP consth */
            } /* TEMP consth */
         } /* TEMP */
         const int r = shortOn ? 1 : S.Step(s, y, dp, hasP ? hP : S.h, hasP, d0s); /* TEMP */
         if (r < 0 || (!shortOn && S.rise > 1e-6) || steps >= (shortOn ? 100000 : 3000)) /* TEMP: a failed step, a rise over 1 uJ or the step guard: nothing written */
         { /* TEMP */
            TempAloneLeave(7); /* TEMP */
            return false; /* TEMP */
         } /* TEMP */
         if (!shortOn) /* TEMP short: ShortStep booked its own */
            S.Losses(s, y, lN, lS, lD, lR, lT); /* TEMP */
         if (shortOn && hitting) /* TEMP short */
            lHit += lN + lS + lD + lR + lT - lSum0; /* TEMP */
         if (shortOn && chk) /* TEMP verlet build 1: the step's made energy against the terms' sum; the terms into the cycle's and the open hit's */
         { /* TEMP */
            double sm = 0.0; /* TEMP */
            for (int b = 0; b < 18; b++) /* TEMP */
            { /* TEMP */
               sm += crS[b]; /* TEMP */
               crCyc[b] += crS[b]; /* TEMP */
               if (hitting) /* TEMP */
                  k.trCr[b] += crS[b]; /* TEMP */
            } /* TEMP */
            const double res = std::fabs(S.Energy(y) + lN + lS + lD + lR + lT - lSum0 - S.Energy(s) - sm); /* TEMP */
            resCyc = std::max(resCyc, res); /* TEMP */
            k.trResAll = std::max(k.trResAll, res); /* TEMP */
            if (hitting) /* TEMP */
            { /* TEMP */
               k.trRes = std::max(k.trRes, res); /* TEMP */
               k.trSteps++; /* TEMP */
            } /* TEMP */
         } /* TEMP */
         k.wMaxMax = std::max(k.wMaxMax, wMx); /* TEMP short */
         riseMax = std::max(riseMax, S.rise); /* TEMP */
         hP = S.h; /* TEMP */
         hasP = true; /* TEMP */
         for (int c = 0; c < nc; c++) /* TEMP */
            dp[c] = d0s[c]; /* TEMP */
         std::memcpy(s, y, sizeof(double) * (size_t)ns); /* TEMP */
         t += S.h; /* TEMP */
         steps++; /* TEMP */
         for (int c = 0; c < nc; c++) /* TEMP sub3 */
            if (zl[c] && cT != c && S.Depth(c, s) > 0.0) /* TEMP sub3: started at 0 leaving, pressed now, the step not cut at its touch */
               GroupStep::LhSolve::zBack++; /* TEMP sub3 */
         if (hitting) /* TEMP */
         { /* TEMP */
            tl += S.h; /* TEMP */
            hitStepsC++; /* TEMP */
         } /* TEMP */
         for (int c = 0; c < nc; c++) /* TEMP: a contact that closes is a hit (LocalHit's rule) */
         { /* TEMP */
            const bool on = S.Depth(c, s) > 0.0; /* TEMP */
            if (on && !prevOn[c]) /* TEMP */
            { /* TEMP */
               started[c] = true; /* TEMP */
               vTouch[c] = closing(c, s); /* TEMP */
               startHit(c, vTouch[c]); /* TEMP */
            } /* TEMP */
            prevOn[c] = on; /* TEMP */
            seen[c] = seen[c] || (on && hitC[c]); /* TEMP */
         } /* TEMP */
         if (cT >= 0 && !hitting) /* TEMP: the approach step ended at the predicted touch, the plane not yet pressed: the hit starts here */
         { /* TEMP */
            vTouch[cT] = closing(cT, s); /* TEMP */
            startHit(cT, vTouch[cT]); /* TEMP */
         } /* TEMP */
         if (hitting) /* TEMP: the end of the hit: every hit contact pressed and let go by its law, or the hold */
         { /* TEMP */
            bool sep = true; /* TEMP */
            for (int c = 0; c < nc; c++) /* TEMP */
               if (hitC[c] && (!seen[c] || !S.Opening(c, s))) /* TEMP */
                  sep = false; /* TEMP */
            if (sep || tl >= tHold * (1.0 - 1e-12)) /* TEMP */
            { /* TEMP */
               sepC += sep ? 1 : 0; /* TEMP */
               holdC += sep ? 0 : 1; /* TEMP */
               if (shortOn && chk) /* TEMP short: the hit's balance, touch to its end: E end + losses - E start */
               { /* TEMP */
                  const double bal = S.Energy(s) + lHit - eHit0; /* TEMP */
                  k.hitBalMax = std::max(k.hitBalMax, bal); /* TEMP */
                  k.hitBalN++; /* TEMP */
                  k.hitBalOver += bal > 1e-6 ? 1 : 0; /* TEMP */
                  trRow("H", k.trC, k.trV, bal, k.trCr, k.trRes, k.trSteps); /* TEMP verlet build 1 */
                  if (trf != nullptr) /* TEMP consth: K row: t_ms, c, whole (terms' sum), body (whole - b2 - b3), entry (b2), exit (b3), bal, uJ; steps; h min / max / hHit, us; hHit x the share rule's w / share; entry halved, exit halved, touch cut, exit cut */
                  { /* TEMP consth */
                     double sm = 0.0; /* TEMP consth */
                     for (int b = 0; b < 18; b++) /* TEMP consth */
                        sm += k.trCr[b]; /* TEMP consth */
                     fprintf(trf, "K,%u,%d,%.5g,%.5g,%.5g,%.5g,%.5g,%ld,%.4g,%.4g,%.4g,%.4g,%ld,%ld,%ld,%ld\n", g_pplayer->m_time_msec, k.trC, sm * 1e6, (sm - k.trCr[2] - k.trCr[3]) * 1e6, k.trCr[2] * 1e6, k.trCr[3] * 1e6, bal * 1e6, k.trSteps, k.chMin * 1e6, k.chMax * 1e6, constH ? hHit * 1e6 : 0.0, k.chRat, k.chEnt, k.chExB, k.chTch, k.chCut); /* TEMP consth */
                  } /* TEMP consth */
               } /* TEMP */
               hitting = false; /* TEMP */
               for (int c = 0; c < kC; c++) /* TEMP */
                  hitC[c] = seen[c] = false; /* TEMP */
            } /* TEMP */
         } /* TEMP */
      } /* TEMP keptHit */
      k.tOver = constH ? std::max(0.0, t - dt) : 0.0; /* TEMP consth: the last hit step's end past the cycle's end (the ball written there; the next cycle starts there) */
      k.lN += lN; /* TEMP */
      k.lS += lS; /* TEMP */
      k.lD += lD; /* TEMP */
      k.lR += lR; /* TEMP */
      k.lT += lT; /* TEMP */
      k.riseMax = std::max(k.riseMax, riseMax); /* TEMP */
      if (chk) /* TEMP */
         k.bookAbs = std::max(k.bookAbs, std::fabs(S.Energy(s) + lN + lS + lD + lR + lT - e0)); /* TEMP */
      if (chk && shortOn) /* TEMP short: the cycle's signed rise */
      { /* TEMP */
         static const bool hitSplit = []() { const char *const e = getenv("VPX_TEMP_HITSPLIT"); return e != nullptr && atoi(e) == 1; }(); /* TEMP hitsplit (brief_hitsplit.md): a hit open at the cycle's end is checked whole: its made so far (sum of its terms, k.trCr) leaves this cycle's book and joins the cycle it ends in */
         double hm = 0.0; /* TEMP hitsplit: the open hit's made so far (all its cycles) */
         for (int b = 0; b < 18 && hitSplit && hitting; b++) /* TEMP hitsplit */
            hm += k.trCr[b]; /* TEMP hitsplit */
         if (hitSplit && hitting && vFOk) /* TEMP hitsplit: the check of (1): Verlet's open term (h^2/8m)|F|^2 + (h^2/8I)|T|^2 at the end force, h the last step's, vs the open hit's terms (sum - b2) */
         { /* TEMP hitsplit */
            double q = 0.0; /* TEMP hitsplit */
            for (int c = 0; c < 6; c++) /* TEMP hitsplit */
               q += S.h * S.h * vF.F[c] * vF.F[c] / (8.0 * (c < 3 ? S.m : S.I)); /* TEMP hitsplit */
            trRow("Q", k.trC, S.h * 1e6, q, k.trCr, 0.0, k.trSteps); /* TEMP hitsplit: v_ms column = the last step's h, us */
         } /* TEMP hitsplit */
         const double rs = S.Energy(s) + lN + lS + lD + lR + lT - e0 + (hitSplit ? k.hCarry - hm : 0.0); /* TEMP (hitsplit: + the hit carried in, - the hit still open) */
         k.hCarry = hm; /* TEMP hitsplit */
         k.bookRiseMax = std::max(k.bookRiseMax, rs); /* TEMP */
         k.bookOver += rs > 1e-6 ? 1 : 0; /* TEMP */
         if (rs > 1e-6) /* TEMP verlet build 1: a cycle over 1 uJ, its terms */
            trRow("C", -1, std::sqrt(s[3] * s[3] + s[4] * s[4] + s[5] * s[5]), rs, crCyc, resCyc, steps); /* TEMP */
      } /* TEMP */
      k.hitE0 = eHit0; /* TEMP short: an open hit's balance carried */
      k.hitL = lHit; /* TEMP */
      std::memcpy(o.dprev, dp, sizeof(dp)); /* TEMP keptHit */
      o.hPrev = hP; /* TEMP */
      o.hasPrev = true; /* TEMP */
      std::memcpy(o.s, s, sizeof(double) * (size_t)ns); /* TEMP keptHit */
      k.hitting = hitting; /* TEMP keptHit: carried to the next cycle */
      k.hHit = hHit; /* TEMP keptHit */
      k.tHold = tHold; /* TEMP keptHit */
      k.tl = tl; /* TEMP keptHit */
      std::memcpy(k.hitC, hitC, sizeof(hitC)); /* TEMP keptHit */
      std::memcpy(k.seen, seen, sizeof(seen)); /* TEMP keptHit */
      std::memcpy(k.prevOn, prevOn, sizeof(prevOn)); /* TEMP keptHit */
      WriteMoved(pb, V3(s[0], s[1], s[2]), V3(s[3], s[4], s[5]), V3(s[6], s[7], s[8]), V3(S.acc[0], S.acc[1], S.acc[2]), V3(S.acc[3], S.acc[4], S.acc[5]), Vertex3Ds(pb->m_d.m_pos)); /* TEMP alone2 (a copy: WriteBall overwrites m_pos): the write WriteBack makes (moved for the cycle: no second float move); a, al the next first guess as LhWrite's aLast / alphaLast */
      { /* TEMP keptHit: the script's Hit event of each held plane that started touching in the cycle, as the write-back's (its closing speed at the touch), dispatched after the step */
         static Cycle kcy; /* TEMP */
         kcy.partHits.clear(); /* TEMP */
         kcy.hitEvents.clear(); /* TEMP */
         kcy.releases.clear(); /* TEMP */
         kcy.hitFloor = std::min(0.5f, g_pplayer->m_physics->HitSpeedMin()); /* TEMP */
         static FILE *const evf = []() { const char *const p = getenv("VPX_TEMP_SHORT_EV"); FILE *const q = p != nullptr && *p ? fopen(p, "w") : nullptr; if (q != nullptr) fprintf(q, "t_ms,c,started,wr0,vtouch_ms,vn,floor,fired\n"); return q; }(); /* TEMP short build 2: each kept touch's event test */
         for (int c = 0; c < nc; c++) /* TEMP */
         { /* TEMP */
            if (evf != nullptr && started[c]) /* TEMP short build 2: a touch that began this cycle */
               fprintf(evf, "%u,%d,%d,%d,%.5f,%.4f,%.3f,", g_pplayer->m_time_msec, c, (int)started[c], (int)wr0[c], vTouch[c], vTouch[c] / VS, kcy.hitFloor); /* TEMP */
            bool fired = false; /* TEMP short build 2 */
            if (started[c] && !wr0[c] && k.hosts[c] != nullptr) /* TEMP */
            { /* TEMP */
               const float vn = (float)(vTouch[c] / VS); /* TEMP */
               const HitObject *const ho = k.hosts[c]->HitEventObject(); /* TEMP */
               const V3 nn(S.n[c][0], S.n[c][1], S.n[c][2]); /* TEMP */
               if ((vn >= kcy.hitFloor || (ho != nullptr && ho->m_fe && vn >= ho->m_threshold)) && k.hosts[c]->HitEventWanted(nn)) /* TEMP */
               { /* TEMP */
                  kcy.partHits.push_back({ k.hosts[c], pb, vn, Vertex3Ds((float)nn.x, (float)nn.y, (float)nn.z) }); /* TEMP */
                  k.hitEvents++; /* TEMP */
                  fired = true; /* TEMP */
               } /* TEMP */
            } /* TEMP */
            if (evf != nullptr && started[c]) /* TEMP short build 2: a touch that began this cycle */
               fprintf(evf, "%d\n", (int)fired), fflush(evf); /* TEMP */
         } /* TEMP */
         if (!kcy.partHits.empty()) /* TEMP */
            s_pendingCy = &kcy; /* TEMP */
      } /* TEMP keptHit */
      k.cycles++; /* TEMP */
      TempAloneKept().push_back(g_pplayer->m_time_msec); /* TEMP */
      const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - tK0).count(); /* TEMP keptHit */
      k.keptUs += us; /* TEMP keptHit */
      for (int j = 0; j < 3; j++) /* TEMP keptHit */
         k.hits[j] += kinds[j]; /* TEMP keptHit */
      { /* TEMP short: steps and time per kept cycle by bin: 0 at rest (|v| < 0.01 m/s at the end), 1 rolling, 2 a hit cycle */
         const int bin = hitIn || hitStepsC > 0 ? 2 : s[3] * s[3] + s[4] * s[4] + s[5] * s[5] < 1e-4 ? 0 : 1; /* TEMP */
         k.shSteps[bin] += steps; /* TEMP */
         k.sbSteps[bin] += GroupStep::LhSolve::subSteps - sub0; /* TEMP sub: this cycle's short squash steps */
         k.shCyc[bin]++; /* TEMP */
         k.shUs[bin] += us; /* TEMP */
      } /* TEMP short */
      if (hitIn || hitStepsC > 0) /* TEMP keptHit: a hit cycle */
      { /* TEMP */
         k.hitCycles++; /* TEMP */
         k.hitUs += us; /* TEMP */
         k.hitCycUsMax = std::max(k.hitCycUsMax, us); /* TEMP */
         k.hitSteps += hitStepsC; /* TEMP */
         k.hitSep += sepC; /* TEMP */
         k.hitHold += holdC; /* TEMP */
         k.hitCarry += hitting ? 1 : 0; /* TEMP */
      } /* TEMP */
      return true; /* TEMP (keptHit: contact 0 opening no longer leaves: a landing is a held plane's hit) */
   } /* TEMP */

   // SI state of a ball: its owned state, after the change test (the floats only where something outside the engine changed them)
   static void LoadState(Body &w)
   {
      HitBall *const pb = w.pb;
      OwnLoad(pb);
      w.c = OwnC(pb);
      w.v = OwnV(pb);
      w.w = OwnW(pb);
      w.a = OwnA(pb);
      w.al = OwnAl(pb);
      if (w.held)
         w.w = V3();   // (spin zero: KickerDesign 1h)
   }

   // ---- the part cull (runs/2026-11-20-part-cull/design.md) ----
   // the table's moving parts and cord bands, in the registry's order, once per table start (and again if the registry grows)
   static void CullLists()
   {
      const std::vector<ContactHost *> &reg = ContactHost::Registry();
      if (g_cullListed && g_cullRegSize == reg.size())
         return;
      g_cullListed = true;
      g_cullNamed = false;
      g_tableTreeDirty = true;   // (contact table: the tree holds the lists' items)
      g_cullRegSize = reg.size();
      g_cullParts.clear();
      g_cullBands.clear();
      for (ContactHost *const o : reg)
      {
         if (o->FinderObjIndex() < 0 && o->MovingPart() != nullptr)
            g_cullParts.push_back(o);
         if (ContactSurfaceHost *const b = o->BandHost(); b != nullptr && b->CordModel())
         {
            CullBand cb;
            cb.host = o;
            cb.band = b;
            g_cullBands.push_back(cb);
         }
      }
      g_cullPartTold.assign(g_cullParts.size(), 0);
      g_cullBandTold.assign(g_cullBands.size(), 0);
   }
   // a band's region, fixed (design 2R, amended: a ball only pushes a band inward, so its cord stays inside its outline): a box round its outline with the sling plate over its whole
   // stroke, the cord's thickness included. The full test with no ball held (BandQueryGap: each span's rest line and each post's cord circle less rc and the span's bend, and on the
   // plate the face now less rc and its move this cycle) lies inside it: each span's ends and each post's circle grown by rc + |bendMost| + the plate's whole stroke move, the
   // plate's face edges at the two ends of its stroke grown by rc + that move (a box round the outline, not the outline itself). The plate's stroke: the face's offset y(phi) for phi
   // in [0, PhiStop], at both ends and where dy = 0 ((a + rc) sin t = -h, t = phi + rest; CordFixed::Part::Limit)
   static void CullBandBox(CullBand &cb)
   {
      const CordFixed::Part &p = *cb.band->Cord()->fixed;
      double yMin = 0.0, yMax = 0.0, plate = 0.0;
      if (p.geo.hasPlate)
      {
         const double stop = p.PhiStop();
         const auto y = [&p](const double ph) { double yy = 0.0, dy = 0.0; p.Limit(ph, yy, dy); return yy; };
         yMin = std::min(y(0.0), y(stop));
         yMax = std::max(y(0.0), y(stop));
         const double ar = p.pl.a + p.rc;
         if (std::fabs(ar) > std::fabs(p.pl.h))
            for (const double t : { std::asin(-p.pl.h / ar), GroupStep::kPi - std::asin(-p.pl.h / ar) })
               if (t - p.pl.rest > 0.0 && t - p.pl.rest < stop)
               {
                  yMin = std::min(yMin, y(t - p.pl.rest));
                  yMax = std::max(yMax, y(t - p.pl.rest));
               }
         plate = yMax - yMin;
      }
      for (int k = 0; k < 3; k++)
      {
         cb.lo[k] = INFINITY;
         cb.hi[k] = -INFINITY;
      }
      const auto add = [&cb](const RubberContact::V3 &q, const double g) {
         const double v[3] = { q.x, q.y, q.z };
         for (int k = 0; k < 3; k++)
         {
            cb.lo[k] = std::min(cb.lo[k], v[k] - g);
            cb.hi[k] = std::max(cb.hi[k], v[k] + g);
         }
      };
      for (const CordFixed::Span &sp : p.span)
      {
         add(sp.A, p.rc + std::fabs(sp.bendMost) + plate);
         add(sp.B, p.rc + std::fabs(sp.bendMost) + plate);
      }
      for (const CordFixed::Part::Circle &q : p.circles)
         if (!q.twin)
            add(RubberContact::V3(q.x, q.y, p.zc), q.r + p.rc + plate);
      if (p.geo.hasPlate)
      {
         const CordFixed::Span &sp = p.span[(size_t)p.pl.span];
         for (const double yy : { yMin, yMax })
            for (const double x : { p.pl.x0, p.pl.x1 })
               add(sp.A + sp.t * x + sp.yh * (p.pl.sgn * yy), p.rc + plate);
      }
      cb.box = true;
      g_tableTreeDirty = true;   // (contact table: the band goes in the tree by this box)
      PLOGI << "Part cull: band " << cb.host->Name() << " outline box x " << cb.lo[0] << " .. " << cb.hi[0] << ", y " << cb.lo[1] << " .. " << cb.hi[1] << ", z " << cb.lo[2] << " .. " << cb.hi[2]
            << " m (plate stroke move " << plate * 1e3 << " mm)";
   }
   static double CullBandDist(const CullBand &cb, const RubberContact::V3 &c)
   {
      const double dx = std::max({ cb.lo[0] - c.x, 0.0, c.x - cb.hi[0] }), dy = std::max({ cb.lo[1] - c.y, 0.0, c.y - cb.hi[1] }), dz = std::max({ cb.lo[2] - c.z, 0.0, c.z - cb.hi[2] });
      return std::sqrt(dx * dx + dy * dy + dz * dz);
   }
   // check mode (VPX_FINDER_CHECK=1): a part or band the cull left out that the full test takes: a missed candidate (DevelopmentRules 8: WARN and on screen, once per part or band per table start)
   static void CullMiss(const char *const kind, const std::string &name, char &told, const Body &w, const double full, const double bound, const double travel)
   {
      g_cullMisses++;
      if (told)
         return;
      told = 1;
      const char *const ball = TestDriver::BallName(w.pb);
      std::ostringstream o;
      o << "Part cull: ball " << (ball != nullptr ? ball : "") << " can reach " << kind << " " << name << " this cycle by the full test (" << full * 1e3 << " mm, within its travel "
        << w.reachS * 1e3 << " mm) but the cull left it out (its region less R " << bound * 1e3 << " mm, the ball's travel bound " << travel * 1e3 << " mm) at t=" << g_pplayer->m_time_msec
        << " ms: a missed candidate (check mode; first for this " << kind << ")";
      PLOGW << o.str();
      if (g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(o.str(), 6000);
   }
   // ---- the contact table (KeepDesign 2.8; the only row path) ----
   // a new row, as every gather makes one today
   static SurfaceContact TableFresh(ContactHost *const o)
   {
      SurfaceContact it;
      it.r = o;
      it.rp = o->m_set.ToParams();
      it.hLayer = o->LayerM();
      return it;
   }
   // reads piece 4 (ReadsDesign 6, lead 2026-12-07): a parked moving part's row reset as a new row (the park, the take-back) keeps its gap bound, where it was taken and its cycle
   static void LbCarry(SurfaceContact &it, const SurfaceContact &was)
   {
      it.lbGap = was.lbGap;
      it.lbC = was.lbC;
      it.lbCycle = was.lbCycle;
      it.lbOn = was.lbOn;
      it.lbParked = was.lbParked;
      it.lbMove = was.lbMove;
      it.lbMoveCycle = was.lbMoveCycle;
   }
   // the ball's host -> slot lookup, rebuilt from the rows when the hosts were numbered again, the registry's size changed or rows were added outside the table (2.8a)
   static void TableLookup(BallContact &e)
   {
      const size_t n = ContactHost::Registry().size();
      if (e.slotOfEpoch == ContactHost::s_tableEpoch && e.slotOfN == n && e.slotUse.size() == e.items.size())
         return;
      e.slotUse.resize(e.items.size(), 0u);
      e.slotOf.assign(n, -1);
      for (size_t i = 0; i < e.items.size(); i++)
         if (e.items[i].r != nullptr)
         {
            const int k = static_cast<const ContactHost *>(e.items[i].r)->m_tableIdx;
            if (k >= 0 && (size_t)k < n)
               e.slotOf[(size_t)k] = (int)i;
         }
      e.slotOfEpoch = ContactHost::s_tableEpoch;
      e.slotOfN = n;
   }
   // o's slot (a row out of the solve included), -1 none
   static int TableSlot(BallContact &e, const ContactHost *const o)
   {
      TableLookup(e);
      const int k = o->m_tableIdx;
      if (k >= 0 && (size_t)k < e.slotOf.size())
         return e.slotOf[(size_t)k];
      for (size_t i = 0; i < e.items.size(); i++)   // (a host not numbered: its slot by search)
         if (e.items[i].r == static_cast<const ContactSurface *>(o))
            return (int)i;
      return -1;
   }
   // a new row: the lowest free slot, else appended (rows never move)
   static int TableTake(BallContact &e, SurfaceContact &&it)
   {
      TableLookup(e);
      e.MemDrop(it.r);   // (contact identity P1: a new row starts from no memory, as its SurfaceState did)
      size_t i = 0;
      while (i < e.items.size() && e.items[i].r != nullptr)
         i++;
      if (i == e.items.size())
      {
         e.items.push_back(std::move(it));
         e.slotUse.push_back(0u);
      }
      else
         e.items[i] = std::move(it);
      const int k = static_cast<const ContactHost *>(e.items[i].r)->m_tableIdx;
      if (k >= 0 && (size_t)k < e.slotOf.size())
         e.slotOf[(size_t)k] = (int)i;
      return (int)i;
   }
   // a row leaves: its slot reset and free, its reuse counter + 1 (today's drop writes nothing back either)
   static void TableFree(BallContact &e, const size_t i)
   {
      TableLookup(e);
      const int k = static_cast<const ContactHost *>(e.items[i].r)->m_tableIdx;
      if (k >= 0 && (size_t)k < e.slotOf.size() && e.slotOf[(size_t)k] == (int)i)
         e.slotOf[(size_t)k] = -1;
      e.MemDrop(e.items[i].r);   // (contact identity P1: the row's friction memory goes with it, as its SurfaceState did)
      e.items[i] = SurfaceContact();
      e.slotUse[i]++;
   }
   // the object tree over the mesh objects, every non-mesh host but the bands (its m_hitBBox: a moving part's whole sweep) and every cord band with its cull box (2.8b), built whole
   // when the hosts were numbered again, the cull lists were made again or a band's box first appeared (before this cycle's queries). A band host is not entered by its m_hitBBox:
   // no path gives a band a new row (EngageImpl, the table rules and the mid-step join skip it; m_set.band is fixed at load), so that entry would never be used
   static void TableTreeEnsure()
   {
      if (!g_tableTreeDirty && g_tableTreeEpoch == ContactHost::s_tableEpoch)
         return;
      g_tableTreeDirty = false;
      g_tableTreeEpoch = ContactHost::s_tableEpoch;
      std::vector<ContactSurfaceHost::TableBox> items;
      for (ContactHost *const o : ContactHost::Registry())
         if (o->FinderObjIndex() < 0 && !o->m_set.band)
         {
            const FRect3D &bb = o->m_hitBBox;
            ContactSurfaceHost::TableBox t;
            t.host = o;
            t.lo = RubberContact::V3((double)bb.left * U, (double)bb.top * U, (double)bb.zlow * U);
            t.hi = RubberContact::V3((double)bb.right * U, (double)bb.bottom * U, (double)bb.zhigh * U);
            items.push_back(t);
         }
      for (size_t j = 0; j < g_cullBands.size(); j++)
         if (g_cullBands[j].box)   // (a band with no box yet is culled by nothing: every ball's candidate, as today)
         {
            const CullBand &cb = g_cullBands[j];
            ContactSurfaceHost::TableBox t;
            t.host = cb.host;
            t.band = (int)j;
            t.lo = RubberContact::V3(cb.lo[0], cb.lo[1], cb.lo[2]);
            t.hi = RubberContact::V3(cb.hi[0], cb.hi[1], cb.hi[2]);
            items.push_back(t);
         }
      ContactSurfaceHost::TableTree(items);
   }
   // the ball's one query of the cycle (2.8c), centred on its owned centre w.c; the radius holds R + the table bound around posStart too (|w.c - posStart| added: every test's centre
   // within the query, no margin). No bound: every enabled object is a candidate
   static void TableQueryBall(BallContact &e, HitBall *const pb, const V3 &c, const Vertex3Ds &posStart, const double R, const double travel)
   {
      e.candCycle = g_tableCycle;
      if (travel < 0.0)
      {
         e.candAll = true;
         e.cand.clear();
         e.candBands.clear();
         ContactSurfaceHost::TableCandAll(pb);
         return;
      }
      e.candAll = false;
      const V3 cs((double)posStart.x * U, (double)posStart.y * U, (double)posStart.z * U);
      const double r = std::max(R, (double)pb->m_d.m_radius * U) + travel + (c - cs).Length();
      ContactSurfaceHost::TableQuery(pb, c, r, e.cand, e.candBands);
   }
   // the part-1 rules on the table (2.8c, before the grouping): the mesh rows and the fixed non-mesh rows as they are; a moving part's row kept while the part test holds
   // (CullDist less R within the travel bound; no bound: every enabled part), freed otherwise; a row out of the solve (left out at the last gather) counts as no row: taken back as a
   // new row or freed; a candidate moving part with no row gets one (not a band)
   static void TablePart1(BallContact &e, const Vertex3Ds &pos, const float radiusU, const double cullTravel)
   {
      const V3 c((double)pos.x * U, (double)pos.y * U, (double)pos.z * U);
      const double R = (double)radiusU * U;
      thread_local std::vector<const ContactHost *> farRows;   // the rows freed by the distance test below: the candidates' test (add) would give the same answer (same point, same travel)
      farRows.clear();
      for (size_t i = 0; i < e.items.size(); i++)
      {
         SurfaceContact &it = e.items[i];
         if (it.r == nullptr || it.r->FinderObjIndex() >= 0 || it.r->MovingPart() == nullptr)
            continue;
         ContactHost *const o = const_cast<ContactHost *>(static_cast<const ContactHost *>(it.r));
         bool keep = o->m_enabled && o->m_set.contact && !(it.outRow && o->m_set.band);
         if (keep && cullTravel >= 0.0)
         {
            g_cullTests++;
            if (o->MovingPart()->CullDist(c) - R > cullTravel)
            {
               g_cullSkipped++;
               keep = false;
               farRows.push_back(o);
            }
         }
         if (!keep)
            TableFree(e, i);
         else if (it.outRow)
         {
            const SurfaceContact was = std::move(it);
            it = TableFresh(o);   // taken back: a new row, as today's re-add
            LbCarry(it, was);     // (reads piece 4: its gap bound goes with it)
         }
      }
      const auto add = [&](ContactHost *const o) {
         if (o->FinderObjIndex() >= 0 || o->MovingPart() == nullptr || !o->m_enabled || !o->m_set.contact || o->m_set.band || TableSlot(e, o) >= 0)
            return;
         if (!farRows.empty() && std::find(farRows.begin(), farRows.end(), o) != farRows.end())
            return;   // (freed by the same test above)
         if (cullTravel >= 0.0)
         {
            g_cullTests++;
            if (o->MovingPart()->CullDist(c) - R > cullTravel)
            {
               g_cullSkipped++;
               return;
            }
         }
         TableTake(e, TableFresh(o));
      };
      if (e.candAll)
         for (ContactHost *const o : ContactHost::Registry())
            add(o);
      else
         for (ContactHost *const o : e.cand)
            add(o);
   }
   // the part-2 rules on the table (2.8c, after the grouping): a mesh row kept while its object is among the ball's query's (FinderHosts) and on the contact model, freed
   // otherwise; a found object with no row gets one (not a band)
   static void TablePart2(BallContact &e)
   {
      thread_local std::vector<ContactHost *> found;
      ContactSurfaceHost::FinderHosts(e.ball, found);
      for (size_t i = 0; i < e.items.size(); i++)
      {
         const SurfaceContact &it = e.items[i];
         if (it.r == nullptr || it.r->FinderObjIndex() < 0)
            continue;
         const ContactHost *const o = static_cast<const ContactHost *>(it.r);
         if (!o->m_set.contact || std::find(found.begin(), found.end(), o) == found.end())
            TableFree(e, i);
      }
      for (ContactHost *const o : found)
         if (o->m_set.contact && !o->m_set.band && TableSlot(e, o) < 0)
            TableTake(e, TableFresh(o));
   }
   // once per cycle before the grouping (design 1b): an upper bound on any group's feed in ReachEnergy, E = every body's kinetic energy and spin and what its contacts held (endStored),
   // every live ball pair's stored energy (at the last cycle's end, endHeld), every cord's (heldJ) and its sling coil's work bound (CoilWorkBound), every part's squash (squashJ) and the caps of the parts some
   // ball can reach (EnergyCap) with their stops' squash closed in one pass (OnePassE; runs/2026-11-20-energy-bound/design.md, AGREED 2026-11-20). No group can be fed more (energy
   // conservation). Each body's travel bound: EnergyReach(0, E, its mass, every body's forces (gravity, nudge, magnets) summed, T) plus every held ball's given speed x T. No bound (a
   // closed form with none): no cull this cycle (logged)
   // a ball's index in the cycle's bodies (the table GatherBalls made, ReadsDesign 6); -1 = not a body this cycle
   static int BodyOf(const Cycle &cy, const HitBall *const pb)
   {
      const auto f = std::lower_bound(cy.ballBody.begin(), cy.ballBody.end(), std::make_pair(pb, -1));
      return f != cy.ballBody.end() && f->first == pb ? f->second : -1;
   }
   static void CullPrepare(Cycle &cy, const size_t first)
   {
      CPROF(CullPrepare);
      CullLists();
      g_cullCycles++;
      g_cullCy = &cy;
      const double T = cy.dt;
      const size_t nw = cy.bodies.size();
      double Eb = 0.0, af = 0.0, hv = 0.0;
      for (size_t i = 0; i < nw; i++)   // (each body's terms kept for this cycle's ReachEnergy rounds, ReadsDesign 6)
      {
         Body &w = cy.bodies[i];
         w.boundCycle = cy.cycleNo;
         w.boundE = w.boundHv = 0.0;
         if (w.held)
            hv += w.boundHv = 2.0 * (w.v.Length() + w.heldA.Length() * T);
         else
            Eb += w.boundE = 0.5 * w.bs.m * w.v.Dot(w.v) + 0.5 * w.bs.Inertia() * w.w.Dot(w.w) + (w.e != nullptr ? std::max(w.e->endStored, 0.0) : 0.0);
         af += w.boundA = w.gravAcc + w.magReach;
      }
      for (const BallContact &e : g_engaged)   // (each record's two bodies by the cycle's ball -> body table, BodyOf; the records on their balls' lists, contact identity P1)
         for (const ContactMem &ps : e.mem)
         {
            if (ps.surf != ContactMem::kBallPair)
               continue;
            const int ia = BodyOf(cy, ps.pa), ib = BodyOf(cy, ps.pb);
            if (ia >= 0 && ib >= 0)
               Eb += std::max(ps.endHeld, 0.0);   // (a record made at this cycle's start holds 0: the push-out leaves no new pair inside)
         }
      for (CullBand &cb : g_cullBands)
      {
         if (cb.host->m_set.band && cb.host->m_enabled)
            cb.band->CordEnsure();   // (as BandQuery does this cycle: the cord is made once)
         if (!cb.band->CordOn())
            continue;
         cb.heldCycle = cy.cycleNo;   // (kept for this cycle's ReachEnergy rounds: BandHeldJ)
         Eb += cb.heldJ = cb.band->Cord()->heldJ + cb.band->Cord()->fixed->CoilWorkBound(T);
         if (!cb.box)
            CullBandBox(cb);
      }
      for (ContactHost *const o : g_cullParts)
         if (o->m_enabled && o->m_set.contact)
            Eb += o->MovingPart()->squashJ;
      const bool check = GroupStep::FinderCheckEnv();
      const auto t0 = check ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point();
      double E = -1.0;
      {
         // E = Eb + the caps of the parts some ball can reach (EnergyCap: each from its state now, no move)
         // + the squash of stops past their touch, aLin sqrt(E) (linear) + aHertz E^0.4 (Hertz), closed in one pass (OnePassE). Locality (item 2) with no circle:
         // first Efull with EVERY part's cap (an upper bound on any E below), each body's travel and each part's region at Efull (the cull's own test, the part-1 rules); a part no body
         // reaches at Efull is reached by none at any smaller E (travel and region only grow with E), so its cap is left out of E. E <= Efull, so the cull at E is inside the test at Efull
         const size_t np = g_cullParts.size();
         g_cullCap.resize(np);
         g_cullA.resize(np);
         g_cullAH.resize(np);
         double capAll = 0.0, aAll = 0.0, hAll = 0.0;
         {
            CPROF(BoundCaps);
            for (size_t k = 0; k < np; k++)
            {
               ContactHost *const o = g_cullParts[k];
               g_cullCap[k] = -1.0;
               g_cullA[k] = g_cullAH[k] = 0.0;
               if (o->m_enabled && o->m_set.contact)
               {
                  ContactMovingPart *const mp = o->MovingPart();
                  g_cullCap[k] = mp->EnergyCap(T, g_cullA[k], g_cullAH[k]);
                  mp->capCycle = cy.cycleNo;   // (kept for this cycle's ReachEnergy rounds)
                  mp->capJ = g_cullCap[k];
                  mp->capA = g_cullA[k];
                  mp->capH = g_cullAH[k];
                  capAll += g_cullCap[k];
                  aAll += g_cullA[k];
                  hAll += g_cullAH[k];
               }
            }
         }
         double Efull;
         {
            CPROF(BoundClosed);
            Efull = OnePassE(Eb + capAll, aAll, hAll);
         }
         E = Efull;
         if (std::isfinite(Efull))
         {
            CPROF(BoundLocality);
            for (ContactHost *const o : g_cullParts)
               o->MovingPart()->CullCycle(Efull, T);
            g_cullTravel.assign(nw, -1.0);
            for (size_t i = 0; i < nw; i++)
               g_cullTravel[i] = TravelBound(Efull, cy.bodies[i].bs.m, af, hv, T + GroupStep::Group::LhLag(cy.bodies[i].pb));   // (local_hit build 4: a carried hit's ball moves over its lag too)
            // reach_max_pull (MagnetReachDesign 3b): the cull's travels and the magnets' terms settle together too, so no travel the grouping settles at (its energy and forces are this
            // cull's or less) is above the cull's: each ball's term over the box its travel at Efull covers, the forces' sum again, every travel again, until no term grows. The terms are the
            // cull's own (ReachEnergy settles each ball's from its reach at the cycle's start)
            bool magCull = false;
            for (size_t i = 0; i < nw && Magnets::ReachMaxPull(); i++)
               magCull = magCull || cy.bodies[i].magCells;
            if (magCull)
            {
               std::vector<double> mc(nw);
               for (size_t i = 0; i < nw; i++)
                  mc[i] = cy.bodies[i].magReach;
               for (bool more = true; more;)
               {
                  more = false;
                  for (size_t i = 0; i < nw; i++)
                     if (cy.bodies[i].magCells)
                     {
                        const double m = Sources::ReachMagAt(cy.bodies[i], g_cullTravel[i]);
                        if (m > mc[i])
                        {
                           mc[i] = m;
                           more = true;
                        }
                     }
                  if (!more)
                     break;
                  af = 0.0;
                  for (size_t i = 0; i < nw; i++)
                     af += cy.bodies[i].gravAcc + mc[i];
                  for (size_t i = 0; i < nw; i++)
                     g_cullTravel[i] = TravelBound(Efull, cy.bodies[i].bs.m, af, hv, T + GroupStep::Group::LhLag(cy.bodies[i].pb));
               }
            }
            double E0 = Eb, a = 0.0, h = 0.0;
            for (size_t k = 0; k < np; k++)
            {
               if (g_cullCap[k] < 0.0)
                  continue;
               ContactHost *const o = g_cullParts[k];
               bool reached = o->m_set.band;   // (a band's host: the band's own rule, BandQuery; always counted)
               for (size_t i = 0; i < nw && !reached; i++)
               {
                  const Body &w = cy.bodies[i];
                  const RubberContact::V3 c((double)w.posStart.x * U, (double)w.posStart.y * U, (double)w.posStart.z * U);   // (as the part-1 rules)
                  reached = o->MovingPart()->CullDist(c) - (double)w.pb->m_d.m_radius * U <= g_cullTravel[i];
               }
               if (reached)
               {
                  E0 += g_cullCap[k];
                  a += g_cullA[k];
                  h += g_cullAH[k];
               }
               else
                  g_cullLeftOut++;
               g_cullCapTests++;
            }
            CPROF(BoundClosed);
            E = OnePassE(E0, a, h);
         }
         if (check)
            g_cullBoundUs += std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
      }
      if (!g_cullNamed && E >= 0.0)   // (once per table start: the bound's terms)
      {
         std::ostringstream o;
         o << "Part cull: the table's energy bound at t=" << g_pplayer->m_time_msec << " ms: " << E * 1e3 << " mJ; balls, stored, cords and squash " << Eb * 1e3
           << " mJ; each part's cap (mJ), aLin and aHertz (EnergyCap):";
         for (ContactHost *const o2 : g_cullParts)
            if (o2->m_enabled && o2->m_set.contact)
            {
               double a = 0.0, ah = 0.0;
               const double cap = o2->MovingPart()->EnergyCap(T, a, ah);
               o << " " << o2->Name() << " " << cap * 1e3 << " (aLin " << a << ", aHertz " << ah << ")";
            }
         PLOGI << o.str();
      }
      g_cullTravel.clear();
      if (!(E >= 0.0) || !std::isfinite(E))
      {
         if (g_cullNoBound++ == 0)
            PLOGW << "Part cull: no bound on the table's energy (a closed form with none) at t=" << g_pplayer->m_time_msec << " ms: every moving part and band is a candidate this cycle (first of this table start)";
         return;
      }
      g_cullE = E;
      {
         CPROF(CullRegions);
         g_cullTravel.assign(nw, -1.0);
         for (size_t i = first; i < nw; i++)
            g_cullTravel[i] = TravelBound(E, cy.bodies[i].bs.m, af, hv, T + GroupStep::Group::LhLag(cy.bodies[i].pb));   // (local_hit build 4: and its lag)
         for (ContactHost *const o : g_cullParts)
            o->MovingPart()->CullCycle(E, T);
      }
      if (!g_cullNamed)   // (once per table start: what the cull covers; a part with no region is a candidate for every ball)
      {
         g_cullNamed = true;
         std::string none;
         for (ContactHost *const o : g_cullParts)
            if (o->MovingPart()->CullDist(o->MovingPart()->Origin()) == -INFINITY)
               none += " " + o->Name();
         size_t boxes = 0;
         for (const CullBand &cb : g_cullBands)
            boxes += cb.box ? 1 : 0;
         for (ContactHost *const o : g_cullParts)
            if (const std::string note = o->MovingPart()->RegionNote(E, T); !note.empty())
               PLOGI << "Part cull: " << o->Name() << " region (mm): " << note;
         PLOGI << "Part cull: " << g_cullParts.size() << " moving parts, " << g_cullBands.size() << " cord bands (" << boxes << " with an outline box); parts with no region (a candidate for every ball):"
               << (none.empty() ? std::string(" none") : none);
      }
      if (g_cullCycles % 1000 == 0)   // (diagnostics: the running totals)
         PLOGI << "Part cull totals: " << g_cullCycles << " cycles; ball-part tests " << g_cullTests << ", culled " << g_cullSkipped << "; ball-band tests " << g_cullBandTests << ", bands skipped "
               << g_cullBandSkipped << "; misses (check mode) " << g_cullMisses << ", gather test differences (check mode) " << g_cullGatherDiff << ", cycles with no bound " << g_cullNoBound
               << "; E now " << g_cullE * 1e3 << " mJ; part caps left out (no ball reaches the part) " << g_cullLeftOut << " of " << g_cullCapTests << "; check mode: the bound's time " << g_cullBoundUs / (double)g_cullCycles
               << " us per cycle";
   }
   // check mode (VPX_FINDER_CHECK=1), after the grouping: every moving part the cull left out of a ball's list gets the full test (ReachEnergy's: its gap now less its move at the
   // ball's group feed, or its region less R, within the ball's travel); one it takes is a miss (CullMiss)
   static void CullCheck(Cycle &cy)
   {
      if (g_cullCy != &cy || g_cullTravel.empty() || !GroupStep::FinderCheckEnv())
         return;
      for (size_t i = 0; i < cy.bodies.size() && i < g_cullTravel.size(); i++)
      {
         const Body &w = cy.bodies[i];
         if (w.e == nullptr || g_cullTravel[i] < 0.0)
            continue;
         for (size_t k = 0; k < g_cullParts.size(); k++)
         {
            ContactHost *const o = g_cullParts[k];
            if (!o->m_enabled || !o->m_set.contact || BallHasRow(*w.e, o))
               continue;
            ContactMovingPart *const mp = o->MovingPart();
            mp->SetBall(w.bs);
            const double gap = -mp->Probe(w.c).delta, full = std::max(gap - mp->EnergyMove(w.c, w.feedE, cy.dt, nullptr), mp->CycleRegionDist(w.c, cy.dt, w.feedE) - w.bs.R);
            if (full <= w.reachS)
               CullMiss("part", o->Name(), g_cullPartTold[k], w, full, mp->CullDist(w.c) - w.bs.R, g_cullTravel[i]);
         }
      }
   }

   // VPX_MATERIAL_DUMP (materials.h): every host's and the ball pair's law inputs (the moving parts dumped themselves when built); the file is written once
   static void MaterialDumpWrite()
   {
      for (const ContactHost *h : ContactHost::Registry())
         h->MaterialDump();
      const ContactSettings &cs = ContactSettings::Get();
      RubberParams rp;   // the ball pair as the cycle builds it (cy.rpBall)
      rp.eMpa = cs.ballEMpa * 0.5;
      rp.nu = cs.ballNu;
      rp.alphaSPerM = cs.ballAlpha;
      rp.mu = cs.ballMu;
      rp.tanDelta = cs.ballTanDelta;
      Materials::Dump("ball pair", "", "ball", rp);
      Materials::DumpValue("ball pair", "", "ball", "ballRollingResistance", cs.ballRollingResistance);
      Materials::DumpWrite();
   }

   // The balls held by a force-model contact
   static void GatherBalls(Cycle &cy)
   {
      CPROF(GatherBalls);
      ContactSurfaceHost::FinderBuild();   // shared_finder: the index over every static mesh, once before the first cycle (P1: only check mode reads it)
      if (Materials::DumpOn() && !Materials::g_dumped)   // VPX_MATERIAL_DUMP: once, at the first cycle (every part built)
         MaterialDumpWrite();
      ContactSurfaceHost::FinderTotals(false);   // shared_finder P2a: counts the cycle; the query's totals once a second of table time
      g_tableCycle++;   // (the contact table's cycle count: a ball's query is read only in its own cycle)
      const double dt = cy.dt;
      const size_t first = cy.bodies.size();
      for (auto eit = g_engaged.begin(); eit != g_engaged.end();)
      {
         BallContact &e = *eit++;   // (a release below erases only this entry)
         if (e.ball->m_sleepGroup != 0)   // pile sleep: held where it is, its contact state kept (SleepInStep)
            continue;
         ContactHost *const o = e.host;   // null for a ball only a band holds
         if (o != nullptr && !o->m_set.contact)   // switched off in the ini while a ball is engaged
         {
            e.host = nullptr;   // one entry per ball: the entry stays; the gather below drops the host's items (a host switched off is no candidate)
         }
         {
            HitBall *const pb = e.ball;
            if (KickerHold::Held(pb) || pb->m_d.m_lockedInKicker)   // held by a kicker (KickerDesign 1h: no surface contacts): the kicker holds it, not the contact
            {
               if (e.RowCount() > 0)   // one entry per ball: every row freed (2.8d), its entry kept
                  g_qe.cleared++;
               for (size_t i = 0; i < e.items.size(); i++)
                  if (e.items[i].r != nullptr)
                     TableFree(e, i);
               continue;
            }
            e.lastHosts.clear();   // (counters: the items before this cycle's gather; diagnostics only, VPX_CHECK_PROFILE)
            if (ContactProf::CheckOn())
               for (const SurfaceContact &it : e.Rows())
                  e.lastHosts.push_back(it.r);
            Body w;
            w.o = e.host;
            w.e = &e;
            LoadBody(w, pb);
            LoadState(w);
            w.band = e.band;
            Sources::Begin(w, dt);   // (it reads only the ball's floor items, which the part-1 rules keep as they are)
            cy.bodies.push_back(std::move(w));
         }
      }
      // the cycle's ball -> body table (BodyOf; every body of the step's cycle is gathered here: none is added later in the cycle)
      cy.ballBody.clear();
      for (size_t i = 0; i < cy.bodies.size(); i++)
         cy.ballBody.emplace_back(cy.bodies[i].pb, (int)i);
      std::sort(cy.ballBody.begin(), cy.ballBody.end());
      // the part cull (runs/2026-11-20-part-cull/design.md): every body's travel bound from all the energy on the table first (it needs every body), then each ball's moving parts
      // (the part-1 rules; the static mesh query waits for the ball's energy travel: GatherStatic) and the refresh
      CullPrepare(cy, first);
      TableTreeEnsure();   // the contact table: the object tree, before this cycle's queries
      for (size_t k = first; k < cy.bodies.size(); k++)
      {
         Body &w = cy.bodies[k];
         BallContact &e = *w.e;
         {
            CPROF(Regather);
            const double travel = g_cullTravel.empty() ? -1.0 : g_cullTravel[k];   // (no bound on the table's energy: every part, as a new ball's first query)
            TableQueryBall(e, w.pb, w.c, w.posStart, w.bs.R, travel);   // the ball's one query, then the part-1 rules on its rows and candidates
            TablePart1(e, w.posStart, w.pb->m_d.m_radius, travel);
         }
         {
            CPROF(RefreshCycle);
            for (SurfaceContact &it : e.Rows())
               if (it.r->FinderObjIndex() < 0)   // (the static mesh items: GatherStatic, after the grouping)
                  it.r->Refresh(it, w.bs.R, 2.0 * w.v.Length() * dt + 0.005, w.c);   // a surface: the faces the ball can reach this cycle
         }
      }
   }

   // the energy reach (runs/2026-11-14-reach-p1b/brief.md; design.md section 3, "result per ball"): after the grouping (ReachEnergy: each ball's travel from its energy, grown
   // to a fixed point by what it can reach and be fed by), each engaged ball's one query of the cycle, out to that travel: its static mesh surfaces come from it, before any solve.
   // Nothing joins later except by the inside check (a ball outside its query: a bound too small, logged as a fault)
   // the energy gather (runs/2026-11-15-finder-P6b3/brief_B2-1.md): after the grouping, a ball's non-mesh surfaces are those its travel this cycle (reachS) can reach.
   // A moving part (a grouping candidate when the part cull leaves it in, the part-1 rules): kept when grouped with the ball. A fixed analytic surface: its bounding box less R, a
   // true lower bound of its distance. A band joins only by the band model (kept, never added). No margin, no rescan: every cycle from the grouping.
   static void GatherNonMesh(Body &w, const double T)
   {
      BallContact &e = *w.e;
      const double reach = std::max(w.reachS, 0.0);
      const Vertex3Ds &pos = w.posStart;
      const float boxU = w.pb->m_d.m_radius + 20.0f + 10.0f;   // (counters only: the old box)
      static std::map<std::string, std::pair<uint64_t, uint64_t>> s_kind;   // per host kind: kept that the box would not hold; held by the box that cannot be reached (diagnostics)
      static uint64_t s_calls = 0;
      const auto kind = [&](const ContactHost *const o, const bool keep) {
         const FRect3D &bb = o->m_hitBBox;
         const bool box = !(pos.x < bb.left - boxU || pos.x > bb.right + boxU || pos.y < bb.top - boxU || pos.y > bb.bottom + boxU || pos.z < bb.zlow - boxU || pos.z > bb.zhigh + boxU);
         if (keep != box)
         {
            auto &k = s_kind[std::string(o->MovingPart() != nullptr ? "part " : "fixed ") + typeid(*o).name()];
            (keep ? k.first : k.second)++;
         }
      };
      const auto boxKeep = [&](const ContactHost *const o) {
         const FRect3D &bb = o->m_hitBBox;
         const double dx = std::max({ (double)bb.left - pos.x, 0.0, (double)pos.x - bb.right }), dy = std::max({ (double)bb.top - pos.y, 0.0, (double)pos.y - bb.bottom }),
                      dz = std::max({ (double)bb.zlow - pos.z, 0.0, (double)pos.z - bb.zhigh });
         return std::sqrt(dx * dx + dy * dy + dz * dz) * U - w.bs.R <= reach;
      };
      for (size_t i = 0; i < e.items.size(); i++)   // the rows
      {
         SurfaceContact &it = e.items[i];
         if (it.r == nullptr || it.outRow || it.r->FinderObjIndex() >= 0)
            continue;
         ContactHost *const o = const_cast<ContactHost *>(static_cast<const ContactHost *>(it.r));
         const bool usable = o->m_enabled && o->m_set.contact;
         bool keep = false, park = false;
         if (usable)
         {
            if (ContactMovingPart *const mp = o->MovingPart())
            {
               mp->SetBall(w.bs);
               keep = !it.partOut;
               park = it.partOut;   // (2.8c: the row stays, out of the solve, reset as today's drop and re-add leaves it)
               // check mode: a row the grouping skipped by its bound (reads piece 4) has no read gap: the true gap is read here for the check only (never reachGap, never the grouping)
               const double gapChk = GroupStep::FinderCheckEnv() && it.lbSkipped ? -mp->Probe(w.c).delta : it.reachGap;
               if (GroupStep::FinderCheckEnv() && it.lbSkipped && keep != (keep || std::max(gapChk - mp->EnergyMove(w.c, w.feedE, T, nullptr), mp->CycleRegionDist(w.c, T, w.feedE) - w.bs.R) <= reach))
               {
                  if (GroupStep::readStats.skipMiss++ < 20)
                     PLOGW << "Part skip miss (check mode): " << o->Name() << " skipped by its gap bound " << it.lbGap * 1e3 << " mm, true gap " << gapChk * 1e3 << " mm passes the grouping's test at t="
                           << g_pplayer->m_time_msec << " ms (first 20 printed, all counted)";
               }
               else if (GroupStep::FinderCheckEnv() && keep != (keep || std::max(gapChk - mp->EnergyMove(w.c, w.feedE, T, nullptr), mp->CycleRegionDist(w.c, T, w.feedE) - w.bs.R) <= reach))
               {
                  if (g_cullGatherDiff++ == 0)
                     PLOGW << "Part cull: the energy gather's repeated part test keeps " << o->Name() << " (left out of the ball's group) at t=" << g_pplayer->m_time_msec
                           << " ms: the repeat is not a copy of ReachEnergy's test (check mode; first of this table start)";
               }
            }
            else
               keep = boxKeep(o);
            kind(o, keep);
         }
         if (keep)
            continue;
         if (park)
         {
            const SurfaceContact was = std::move(it);
            it = TableFresh(o);
            it.outRow = true;
            LbCarry(it, was);     // (reads piece 4: its gap bound goes with it, parked)
            it.lbParked = true;
         }
         else
            TableFree(e, i);
      }
      const auto add = [&](ContactHost *const o) {   // a fixed non-mesh candidate with no row
         if (o->FinderObjIndex() >= 0 || o->MovingPart() != nullptr || !o->m_enabled || !o->m_set.contact || o->m_set.band || TableSlot(e, o) >= 0)
            return;
         const bool keep = boxKeep(o);
         kind(o, keep);
         if (keep)
            TableTake(e, TableFresh(o));
      };
      if (e.candAll)
         for (ContactHost *const o : ContactHost::Registry())
            add(o);
      else
         for (ContactHost *const o : e.cand)
            add(o);
      if (++s_calls % 10000 == 0)
      {
         std::ostringstream o;
         o << "Energy gather: " << s_calls << " ball queries; per kind (added beyond the box / box items out of reach):";
         for (const auto &k : s_kind)
            o << " [" << k.first << " " << k.second.first << " / " << k.second.second << "]";
         PLOGI << o.str();
      }
   }

   static void GatherStatic(Cycle &cy)
   {
      for (Body &w : cy.bodies)
      {
         if (w.e == nullptr)
            continue;
         HitBall *const pb = w.pb;
         BallContact &e = *w.e;
         // the query's centre is where the step starts the ball: its owned state
         ContactSurfaceHost::FinderQuery(pb, w.c, w.v, w.bs.R, cy.dt, std::max(w.reachS, 0.0));
         e.reachS = w.reachS;   // (the stock net's log reads it)
         e.reachMs = g_pplayer->m_time_msec;
         {
            CPROF(Regather);
            TablePart2(e);   // the contact table: the part-2 rules
            GatherNonMesh(w, cy.dt);
         }
         ContactSurfaceHost::FinderBind(pb, e.items, true);
         {
            CPROF(RefreshCycle);
            for (SurfaceContact &it : e.Rows())
               if (it.r->FinderObjIndex() >= 0)
                  it.r->Refresh(it, w.bs.R, 2.0 * w.v.Length() * cy.dt + 0.005, w.c);
         }
         ContactSurfaceHost::FinderCheckGather(pb, e.items, w.c, w.bs.R);   // check mode only (VPX_FINDER_CHECK=1)
         // (counters: items joined and left since the last cycle's gather; diagnostics only, VPX_CHECK_PROFILE)
         if (ContactProf::CheckOn())
         {
            for (const SurfaceContact &it : e.Rows())
               if (std::find(e.lastHosts.begin(), e.lastHosts.end(), it.r) == e.lastHosts.end())
                  g_qe.joined++;
            for (const void *const h : e.lastHosts)
               if (!BallHasRow(e, static_cast<const ContactHost *>(static_cast<const ContactSurface *>(h))))   // (every row's surface is a host: no cast at run time)
                  g_qe.left++;
         }
      }
   }


   // island reach: a ball and a moving part share an island only if the ball can reach the part's surface within this cycle (the reachable set over the cycle, runs/2026-11-05-island-reach/design.md).
   // A ball's travel: the speeds of every ball of its group (a hit hands speed on), what their forces add, and twice the speed of each part in the group (a ball leaves a moving surface at up to twice
   // its speed). A part's travel: its whole range of motion once a ball can reach it (a hit can move it anywhere it can go), else what its own drives give it (its energy reach, EnergyMove). Grown to a fixed point:
   // the bounds only grow. A part no ball can reach is left out of every ball's solve (partOut) and moves alone; one a ball reaches is in that ball's island only. The gap is to its real surface (Probe).

   // ball pairs by a sorted list (to-do 1.34 P8; finder design.md section 3): the bodies kept sorted along the table's x axis by their centre at the cycle start, from last cycle's
   // order (insertion sort: the list is nearly sorted). Two balls can touch in the cycle only if their x intervals [x - R - r, x + R + r] overlap (r: each one's travel over the cycle):
   // |dx| <= |ci - cj|, so gap = |ci - cj| - Ri - Rj <= ri + rj needs |dx| <= Ri + ri + Rj + rj. The list only finds the candidates; the pair's own test decides.
   // Diagnostic (VPX_PAIR_CHECK=1): the old every-pair tests run beside the candidate ones and count each pair the candidates missed (logged with the running counters)
   inline static std::vector<const HitBall *> s_ballOrderLast;
   static inline uint64_t s_pairCheckTests = 0, s_pairCheckMissed = 0;
   static bool PairCheckOn() { static const bool on = [] { const char *const e = std::getenv("VPX_PAIR_CHECK"); return e != nullptr && e[0] == '1'; }(); return on; }
   static void PairCheckMiss(const Cycle &cy, const int i, const int j, const char *const what, const double gap, const double reach)
   {
      s_pairCheckMissed++;
      static int lines = 0;
      if (lines++ >= 30)
         return;
      const char *const ni = TestDriver::BallName(cy.bodies[i].pb), *const nj = TestDriver::BallName(cy.bodies[j].pb);
      PLOGW << "Pair check: " << what << " pair " << (ni != nullptr ? ni : "?") << " and " << (nj != nullptr ? nj : "?") << " gap " << gap * 1e3 << " mm, reach " << reach * 1e3
            << " mm, not among the sorted list's candidates (t " << g_pplayer->m_time_msec << " ms)";
   }
   static void SortBallsX(Cycle &cy)
   {
      const int nw = (int)cy.bodies.size();
      std::vector<int> &ord = cy.ballOrder;
      ord.clear();
      std::vector<char> in((size_t)nw, 0);
      for (const HitBall *const pb : s_ballOrderLast)   // last cycle's order, the balls still bodies; then the new ones
         for (int i = 0; i < nw; i++)
            if (!in[(size_t)i] && cy.bodies[i].pb == pb)
            {
               ord.push_back(i);
               in[(size_t)i] = 1;
               break;
            }
      for (int i = 0; i < nw; i++)
         if (!in[(size_t)i])
            ord.push_back(i);
      for (int a = 1; a < nw; a++)   // insertion sort by x (ties keep their order)
      {
         const int k = ord[(size_t)a];
         int b = a - 1;
         for (; b >= 0 && cy.bodies[ord[(size_t)b]].c.x > cy.bodies[k].c.x; b--)
            ord[(size_t)b + 1] = ord[(size_t)b];
         ord[(size_t)b + 1] = k;
      }
      s_ballOrderLast.resize((size_t)nw);
      for (int a = 0; a < nw; a++)
         s_ballOrderLast[(size_t)a] = cy.bodies[ord[(size_t)a]].pb;
   }
   // the candidate pairs (i < j), sorted in i, j order (the order the every-pair loops used): x intervals overlap with r[i] each ball's travel (null: 0)
   static void BallPairCandidates(const Cycle &cy, const double *const r, std::vector<std::pair<int, int>> &out)
   {
      out.clear();
      const std::vector<int> &ord = cy.ballOrder;
      const int nw = (int)ord.size();
      const auto hw = [&](const int i) { return cy.bodies[i].bs.R + (r != nullptr ? r[i] : 0.0); };
      double hwMax = 0.0;
      for (int i = 0; i < nw; i++)
         hwMax = std::max(hwMax, hw(i));
      for (int a = 0; a < nw; a++)
      {
         const int i = ord[(size_t)a];
         const double hi = hw(i);
         for (int b = a + 1; b < nw; b++)
         {
            const int j = ord[(size_t)b];
            const double dx = cy.bodies[j].c.x - cy.bodies[i].c.x;   // (>= 0: sorted)
            if (dx > hi + hwMax)
               break;   // every later ball is farther along x
            if (dx <= hi + hw(j))
               out.emplace_back(std::min(i, j), std::max(i, j));
         }
      }
      std::sort(out.begin(), out.end());
   }

   // ball pair reach rule 8: two balls in different islands last cycle that overlap at this cycle's start were missed by the bound. Checked on the positions the step left: once per
   // cycle, in the first gather (the gather again after a push-out compares with this cycle's grouping, not the last's: skipped); a pair with a ball placed since the last cycle is
   // skipped (the placement put it there, not the step; the push-out handles it)
   inline static std::vector<std::pair<const HitBall *, uintptr_t>> s_ballGroupLast;   // (ball, its group) of the last cycle: its island's root ball, or its sleep group (held balls)
   static void BallPairMissCheck(const Cycle &cy, const std::vector<double> &bgap)
   {
      if (cy.regather)
         return;
      const int nw = (int)cy.bodies.size();
      const auto rootOf = [](const HitBall *pb) -> uintptr_t { for (const auto &g : s_ballGroupLast) if (g.first == pb) return g.second; return 0; };
      const auto placed = [](const HitBall *pb) { return std::find(g_placed.begin(), g_placed.end(), pb) != g_placed.end(); };
      for (const auto &pr : cy.near0)   // (an overlap is among the touch candidates)
         if (const int i = pr.first, j = pr.second; bgap[(size_t)i * nw + j] < 0.0)
            {
               if (placed(cy.bodies[i].pb) || placed(cy.bodies[j].pb))
                  continue;
               const uintptr_t ri = rootOf(cy.bodies[i].pb), rj = rootOf(cy.bodies[j].pb);
               if (ri == 0 || rj == 0 || ri == rj)
                  continue;
               static int warned = 0;
               const char *const ni = TestDriver::BallName(cy.bodies[i].pb), *const nj = TestDriver::BallName(cy.bodies[j].pb);
               std::ostringstream o;
               o << "Ball pair reach: balls " << (ni != nullptr ? ni : "") << " and " << (nj != nullptr ? nj : "") << " overlap " << -bgap[(size_t)i * nw + j] * 1e3 << " mm, in different islands last cycle (a missed contact)";
               PLOGW << o.str();
               if (warned++ == 0 && g_pplayer->m_liveUI != nullptr)
                  g_pplayer->m_liveUI->PushNotification(o.str(), 6000);
            }
   }
   // ball pair reach diagnostic: a pair the energy test groups (not in contact at the cycle start), logged when that grouping starts, with the terms of each V (200 lines at most)
   inline static std::vector<std::pair<const HitBall *, const HitBall *>> s_pairReachLast, s_pairReachNow;
   template <class Terms> static void BallPairReachLog(const Cycle &cy, const int i, const int j, const double gap, Terms terms)
   {
      const std::pair<const HitBall *, const HitBall *> key(cy.bodies[i].pb, cy.bodies[j].pb);
      s_pairReachNow.push_back(key);
      static int lines = 0;
      if (lines >= 200 || std::find(s_pairReachLast.begin(), s_pairReachLast.end(), key) != s_pairReachLast.end())
         return;
      lines++;
      const char *const ni = TestDriver::BallName(cy.bodies[i].pb), *const nj = TestDriver::BallName(cy.bodies[j].pb);
      const V3 &ci = cy.bodies[i].c, &cj = cy.bodies[j].c;
      PLOGI << "Ball pair reach t=" << g_pplayer->m_time_msec << ": " << (ni != nullptr ? ni : "?") << " (" << ci.x << " " << ci.y << " " << ci.z << ") and " << (nj != nullptr ? nj : "?") << " (" << cj.x << " "
            << cj.y << " " << cj.z << ") gap " << gap * 1e3 << " mm < (Vi + Vj) T: i " << terms(i) << "; j " << terms(j);
   }
   template <class Find> static void BallPairMissKeep(const Cycle &cy, Find &find)
   {
      s_ballGroupLast.clear();
      for (int i = 0; i < (int)cy.bodies.size(); i++)
         s_ballGroupLast.emplace_back(cy.bodies[i].pb, (uintptr_t)cy.bodies[find(i)].pb);
      for (auto *const b : g_pplayer->m_vball)   // held (asleep) this cycle: grouped by sleep group, checked at its held position when it wakes
         if (b->m_hitBall.m_sleepGroup != 0)
            s_ballGroupLast.emplace_back(&b->m_hitBall, (uintptr_t)b->m_hitBall.m_sleepGroup);
   }

   // PartsInSolve counters (deterministic, diagnostics only; printed on the "Energy reach rounds" line): parts in island solves summed over the island solves, of them at rest,
   // a part at rest PartsInSolve left out whose ball is inside it at the next cycle's start (a miss: rule 8, WARN once per table start), and the release test's outcomes by reason
   static inline uint64_t s_solveParts = 0, s_solveIslands = 0, s_solveRest = 0, s_solveMiss = 0, s_relClear = 0, s_relTimeout = 0, s_relHeld = 0;
   struct Edge { int i, p; SurfaceContact *it; double gap; bool on; };   // island reach: a ball and a moving part in its list: the gap from its probe now; on = grouped
   // the energy reach (runs/2026-11-14-reach-p1/brief.md; design_reach.md sections 1, 4a, 4b): ReachLinks with the one energy reach (rubbercontact.h EnergyReach). Grown to a
   // fixed point (the bounds only grow), each round from the groups as they are:
   //  - a group's energy: its balls' kinetic energy (spin included) and what their contacts hold (the stored energy at the last cycle's end, endStored, and the ball pairs' now);
   //    a held ball's given motion as a speed (a ball leaves it at up to twice its speed); its balls' forces (gravity and nudge, magnets) as the drive
   //  - each grouped part's work: its kinetic energy and its drives' work over its move, the move from its group's balls' energy (EnergyMove); the group's feed energy is the
   //    group's energy plus its parts' work, all given to one ball: its travel EnergyReach(0, feed, m, forces, T) plus the held balls' given speed x T
   //  - a ball joins a part when gap <= its travel + the part's move at the ball (the feed energy of the ball's group and of the part's);
   //    two balls when gap <= the sum of their travels (ball pair reach)
   // Each body keeps its travel and its group's feed energy (Body::reachS, feedE: the group step's cycle turns and lists); the ball's one static mesh query of the cycle reaches its
   // travel (GatherStatic, after this). Static surfaces feed no energy (what a contact holds is in endStored), so they do not change the fixed point
   // NOTE: the fixed point stops at the first round that adds nothing: each round adds a part edge or ball pair or stops (no round cap)
   // what a band's cord holds and its sling coil's work bound this cycle (J): the value CullPrepare kept for this cycle, else computed (a lone ball's cycle, a cord made later in the cycle)
   static double BandHeldJ(const Cycle &cy, ContactSurfaceHost *const b, const double T)
   {
      if (cy.cycleNo != 0)
         for (const CullBand &cb : g_cullBands)
            if (cb.band == b)
            {
               if (cb.heldCycle == cy.cycleNo)
                  return cb.heldJ;
               break;
            }
      return b->Cord()->heldJ + b->Cord()->fixed->CoilWorkBound(T);
   }
   static void ReachEnergy(Cycle &cy, std::vector<Edge> &edges, const std::vector<ContactMovingPart *> &parts, const bool ballPairs)
   {
      const int nw = (int)cy.bodies.size(), np = (int)parts.size();
      const double T = cy.dt;
      if (nw == 0)
         return;
      std::vector<int> root(nw);
      for (int i = 0; i < nw; i++)
         root[i] = i;
      const auto find = [&](int i) { while (root[i] != i) i = root[i] = root[root[i]]; return i; };
      const auto unite = [&](const int a, const int b) { root[find(a)] = find(b); };
      for (const auto &pr : cy.pairs)
         unite(pr.first, pr.second);
      for (const auto &lk : cy.links)
         unite(lk.first, lk.second);
      std::vector<int> partBall(np, -1);   // the first ball that can reach it
      std::vector<char> paired;
      std::vector<double> bgap;
      std::vector<std::pair<int, int>> cand;   // a round's candidate ball pairs (BallPairCandidates)
      if (ballPairs)
      {
         paired.assign((size_t)nw * nw, 0);
         bgap.assign((size_t)nw * nw, std::numeric_limits<double>::quiet_NaN());   // (each pair's gap, measured when it is first a candidate)
         for (const auto &pr : cy.pairs)
            paired[(size_t)pr.first * nw + pr.second] = 1;
         for (size_t k = 0; k < cy.near0.size(); k++)   // (the seeds' gaps, FindIslands: the same centres)
            bgap[(size_t)cy.near0[k].first * nw + cy.near0[k].second] = cy.near0Gap[k];
         BallPairMissCheck(cy, bgap);
         if (PairCheckOn())   // (diagnostic: every overlapping pair among the candidates)
            for (int i = 0; i < nw; i++)
               for (int j = i + 1; j < nw; j++)
               {
                  const double gap = (cy.bodies[i].c - cy.bodies[j].c).Length() - cy.bodies[i].bs.R - cy.bodies[j].bs.R;
                  s_pairCheckTests++;
                  if (gap < 0.0 && std::isnan(bgap[(size_t)i * nw + j]))
                     PairCheckMiss(cy, i, j, "overlapping (rule 8 check)", gap, 0.0);
               }
      }
      std::vector<double> pairHeld(cy.pairs.size(), 0.0);   // what each ball pair holds (its stored energy at the last cycle's end)
      for (size_t k = 0; k < cy.pairs.size(); k++)
         if (k < cy.pairRec.size() && cy.pairRec[k] >= 0)   // (its record, found when the seeds were made)
            pairHeld[k] = std::max(PairMem(cy.pairRec[k]).endHeld, 0.0);
      const size_t nPairs0 = cy.pairs.size();
      std::vector<double> eb(nw), af(nw), hv(nw), ef(nw), sb(nw), wp(np), gw(nw), gh(nw);
      std::vector<int> np2(nw);   // the full feed: the grouped parts of each group (by its root ball); gw: their work and squash
      int rounds = 0;
      // the one-pass energy bound (runs/2026-11-20-energy-bound/design.md; the cull's law, CullPrepare): each part's work is its EnergyCap, from its state now with no feed, so a group's feed
      // is its balls' energy + its parts' caps and squash, with its stops' squash closed in one pass (OnePassE: its parts' aLin and aHertz): no sweeps. Caps once per call
      static std::vector<double> s_cap, s_capA, s_capH;   // (each part's cap, aLin and aHertz this call; grown only, no allocation once sized)
      if (s_cap.size() < (size_t)np)
      {
         s_cap.resize(np);
         s_capA.resize(np);
         s_capH.resize(np);
      }
      for (int p = 0; p < np; p++)
      {
         if (cy.cycleNo != 0 && parts[p]->capCycle == cy.cycleNo)   // (computed once this cycle, CullPrepare)
         {
            s_cap[p] = parts[p]->capJ;
            s_capA[p] = parts[p]->capA;
            s_capH[p] = parts[p]->capH;
            continue;
         }
         s_capA[p] = s_capH[p] = 0.0;
         s_cap[p] = parts[p]->EnergyCap(T, s_capA[p], s_capH[p]);
      }
      bool magSettle = false;   // (reach_max_pull: a ball with a cells magnet's term, which grows with its travel)
      for (int i = 0; i < nw && Magnets::ReachMaxPull(); i++)
         magSettle = magSettle || cy.bodies[i].magCells;
      for (bool grew = true; grew;)
      {
         grew = false;
         rounds++;
         std::fill(eb.begin(), eb.end(), 0.0);
         std::fill(af.begin(), af.end(), 0.0);
         std::fill(hv.begin(), hv.end(), 0.0);
         for (int i = 0; i < nw; i++)
         {
            const Body &w = cy.bodies[i];
            const int g = find(i);
            const bool kept = cy.cycleNo != 0 && w.boundCycle == cy.cycleNo;   // (its terms computed once this cycle, CullPrepare)
            if (w.held)
               hv[g] += kept ? w.boundHv : 2.0 * (w.v.Length() + w.heldA.Length() * T);
            else
               eb[g] += kept ? w.boundE : 0.5 * w.bs.m * w.v.Dot(w.v) + 0.5 * w.bs.Inertia() * w.w.Dot(w.w) + (w.e != nullptr ? std::max(w.e->endStored, 0.0) : 0.0);
            af[g] += kept ? w.boundA : w.gravAcc + w.magReach;
            if (w.band != nullptr && w.band->CordOn())   // a band that holds the ball: what its cord holds (CordBand::heldJ), once per group
            {
               bool first = true;
               for (int j = 0; j < i && first; j++)
                  first = !HoldsBand(cy.bodies[j], w.band);
               if (first)   // (and its sling coil's work bound for this cycle: CordFixed::Part::CoilWorkBound)
                  eb[g] += BandHeldJ(cy, w.band, T);
            }
            if (w.e != nullptr)
               for (ContactSurfaceHost *const b : w.e->bandsMore)   // each other band that holds it, likewise once per group
                  if (b->CordOn())
                  {
                     bool first = true;
                     for (int j = 0; j < i && first; j++)
                        first = !HoldsBand(cy.bodies[j], b);
                     if (first)
                        eb[g] += BandHeldJ(cy, b, T);
                  }
         }
         for (size_t k = 0; k < nPairs0; k++)
            eb[find(cy.pairs[k].first)] += pairHeld[k];
         ef = eb;
         for (int p = 0; p < np; p++)
            wp[p] = partBall[p] >= 0 ? s_cap[p] : 0.0;
         for (int p = 0; p < np && ContactProf::CheckOn(); p++)   // (diagnostics only, VPX_CHECK_PROFILE)
            if (partBall[p] >= 0)
            {
               auto &k = g_partWorkMax[typeid(*parts[p]).name()];
               if (wp[p] > k.first)
                  k = { wp[p], g_pplayer->m_time_msec };
            }
         for (int p = 0; p < np; p++)
            if (partBall[p] >= 0)
               ef[find(partBall[p])] += wp[p] + parts[p]->squashJ;   // (its kinetic energy is in its work; what its contacts held at the last cycle's end, MovingPartState::squashJ)
         {   // (each group's stops' squash past their touch: E = E0 + aLin sqrt(E) + aHertz E^0.4 over its grouped parts, closed in one pass; no bound: INFINITY)
            std::fill(gw.begin(), gw.end(), 0.0);
            std::fill(gh.begin(), gh.end(), 0.0);
            for (int p = 0; p < np; p++)
               if (partBall[p] >= 0)
               {
                  gw[find(partBall[p])] += s_capA[p];
                  gh[find(partBall[p])] += s_capH[p];
               }
            for (int i = 0; i < nw; i++)
               if (find(i) == i && (gw[i] > 0.0 || gh[i] > 0.0))
                  ef[i] = OnePassE(ef[i], gw[i], gh[i]);
         }
         for (int i = 0; i < nw; i++)
         {
            const int g = find(i);
            sb[i] = TravelBound(ef[g], cy.bodies[i].bs.m, af[g], hv[g], T + GroupStep::Group::LhLag(cy.bodies[i].pb));   // (local_hit build 4: a carried hit's ball moves over the cycle and its lag, LhCarry)
         }
         if (magSettle)   // reach_max_pull (MagnetReachDesign 3b): each ball's magnets' term over the box its travel covers; one that grew: every travel again before anything joins on it
         {
            bool more = false;
            for (int i = 0; i < nw; i++)
               more = Sources::ReachMagSettle(cy.bodies[i], sb[i]) || more;
            if (more)
            {
               grew = true;
               continue;
            }
         }
         for (Edge &ed : edges)
         {
            if (ed.on)
               continue;
            const int gi = find(ed.i), pb = partBall[ed.p];
            const double E = ef[gi] + (pb >= 0 && find(pb) != gi ? ef[find(pb)] : 0.0);
            const Body &w = cy.bodies[ed.i];
            if (!std::isfinite(E) || std::max(ed.gap - parts[ed.p]->EnergyMove(w.c, E, T, nullptr), parts[ed.p]->CycleRegionDist(w.c, T, E) - w.bs.R) <= sb[ed.i])   // (no bound: joined)
            {
               ed.on = grew = true;
               if (pb < 0)
                  partBall[ed.p] = ed.i;
               else if (find(ed.i) != find(pb))
                  unite(ed.i, pb);
            }
         }
         if (ballPairs)
         {
            BallPairCandidates(cy, sb.data(), cand);
            if (PairCheckOn())   // (diagnostic: the every-pair energy test, before this round joins anything; sb is fixed for the round)
               for (int i = 0; i < nw; i++)
                  for (int j = i + 1; j < nw; j++)
                  {
                     const double gap = (cy.bodies[i].c - cy.bodies[j].c).Length() - cy.bodies[i].bs.R - cy.bodies[j].bs.R;
                     s_pairCheckTests++;
                     if (!paired[(size_t)i * nw + j] && gap <= sb[i] + sb[j] && !std::binary_search(cand.begin(), cand.end(), std::make_pair(i, j)))
                        PairCheckMiss(cy, i, j, "energy", gap, sb[i] + sb[j]);
                  }
            for (const auto &pr : cand)
               if (const int i = pr.first, j = pr.second; !paired[(size_t)i * nw + j])
               {
                  double &gij = bgap[(size_t)i * nw + j];
                  if (std::isnan(gij))
                     gij = (cy.bodies[i].c - cy.bodies[j].c).Length() - cy.bodies[i].bs.R - cy.bodies[j].bs.R;
                  if (gij <= sb[i] + sb[j])
                  {
                     BallPairReachLog(cy, i, j, bgap[(size_t)i * nw + j], [&](const int k) {   // (the terms of the travel, read before the pair joins the groups)
                        const int g = find(k);
                        std::ostringstream o;
                        o << "travel " << sb[k] * 1e3 << " mm = energy " << eb[g] * 1e3 << " mJ + parts' work " << (ef[g] - eb[g]) * 1e3 << " mJ, forces " << af[g] << " m/s2, held " << hv[g] << " m/s, |v| " << cy.bodies[k].v.Length();
                        return o.str(); });
                     paired[(size_t)i * nw + j] = 1;
                     cy.pairs.emplace_back(i, j);
                     cy.pairRec.push_back(-1);   // (no record: every record of two bodies is a seed)
                     unite(i, j);
                     grew = true;
                  }
               }
         }
      }
      if (ballPairs)
      {
         BallPairMissKeep(cy, find);
         std::swap(s_pairReachLast, s_pairReachNow);
         s_pairReachNow.clear();
      }
      for (const Edge &ed : edges)
      {
         const int pb = partBall[ed.p];
         if (pb < 0 || find(ed.i) != find(pb))
            ed.it->partOut = true;   // solved in another island, or alone
         else if (ed.on && ed.i != pb)
            cy.links.emplace_back(pb, ed.i);
      }
      for (int i = 0; i < nw; i++)
      {
         Body &w = cy.bodies[i];
         w.reachS = sb[i];
         w.feedE = ef[find(i)];
         double vm = 0.0;   // energy skip test: the top speed (rubbercontact.h EnergyReach) and the group's energy at it, Etot = feed + the forces' work over the cycle
         EnergyReach(0.0, ef[find(i)], w.bs.m, af[find(i)], T + GroupStep::Group::LhLag(w.pb), &vm);
         w.vTop = vm + hv[find(i)];
         w.tbE = ef[find(i)];   // (the step's far test: its share of this travel bound, TravelBound over the step's time in the cycle)
         w.tbA = af[find(i)];
         w.tbHv = hv[find(i)];
         w.eTop = 0.5 * w.bs.m * vm * vm;
         w.eGroup = find(i);
      }
      if (RelookTraceOn())   // VPX_RELOOK_TRACE: each ball's bound term by term, from this call's last round (the finder prints it at a re-look)
      {
         const auto pname = [&](const int p) {   // (its kind, origin in mm and state note)
            const V3 a = parts[p]->Origin();
            std::ostringstream n;
            n << typeid(*parts[p]).name() << " at (" << a.x * 1e3 << ", " << a.y * 1e3 << ", " << a.z * 1e3 << ") mm " << parts[p]->StateNote();
            return n.str(); };
         for (int i = 0; i < nw; i++)
         {
            const Body &w = cy.bodies[i];
            if (w.pb == nullptr)
               continue;
            const int g = find(i);
            int nb = 0;
            for (int j = 0; j < nw; j++)
               nb += find(j) == g ? 1 : 0;
            std::ostringstream o;
            o << "T " << T * 1e3 << " ms, m " << w.bs.m << " kg, |v| " << w.v.Length() << " m/s, own KE " << 0.5 * w.bs.m * w.v.Dot(w.v) * 1e3 << " mJ, spin " << 0.5 * w.bs.Inertia() * w.w.Dot(w.w) * 1e3
              << " mJ, endStored " << (w.e != nullptr ? w.e->endStored * 1e3 : 0.0) << " mJ, held " << w.held << "; group balls " << nb << ", E0 (balls, stored, pairs, bands) " << eb[g] * 1e3 << " mJ; parts in E1:";
            for (int p = 0; p < np; p++)
               if (partBall[p] >= 0 && find(partBall[p]) == g)
                  o << " [" << pname(p) << " work " << wp[p] * 1e3 << " mJ, squash " << parts[p]->squashJ * 1e3 << " mJ, aLin " << s_capA[p] << ", aHertz " << s_capH[p] << "]";
            o << "; aLin sum " << gw[g] << " J^0.5, aHertz sum " << gh[g] << " J^0.6; E1 " << ef[g] * 1e3 << " mJ; travel inputs: v from E1 " << std::sqrt(2.0 * std::max(ef[g], 0.0) / w.bs.m)
              << " m/s, acceleration " << af[g] << " m/s2 (own gravity " << w.gravAcc << ", magnets " << w.magReach << "), hv " << hv[g] << " m/s; travel " << sb[i] * 1e3 << " mm; parts left out:";
            for (int p = 0; p < np; p++)
               if (partBall[p] < 0 || find(partBall[p]) != g)
               {
                  o << " [" << pname(p) << (partBall[p] < 0 ? " (no ball)" : " (other group)");
                  o << " cap " << s_cap[p] * 1e3 << " mJ";
                  for (const Edge &ed : edges)
                     if (ed.i == i && ed.p == p)
                     {
                        const int pb = partBall[p];
                        const double E = ef[g] + (pb >= 0 && find(pb) != g ? ef[find(pb)] : 0.0);
                        o << ", in list: gap " << ed.gap * 1e3 << " mm, part move at E " << parts[p]->EnergyMove(w.c, E, T, nullptr) * 1e3 << " mm, region dist " << (parts[p]->CycleRegionDist(w.c, T, E) - w.bs.R) * 1e3 << " mm";
                     }
                  o << "]";
               }
            RelookTerms()[w.pb] = o.str();
         }
      }
      for (int p = 0; p < np; p++)   // energy skip test: what each part can hold before any ball touches it: its cap (EnergyCap: its own kinetic energy and drive work) and its contacts' squash, its stops' squash closed in one pass
      {
         parts[p]->eOwnJ = OnePassE(s_cap[p] + parts[p]->squashJ, s_capA[p], s_capH[p]);
      }
      static uint64_t nCyc = 0, nRounds = 0;   // the fixed point's rounds per cycle (diagnostics: logged every 10000 cycles)
      static int worst = 0;
      static uint64_t nMulti = 0, nGrown = 0;   // the full feed diagnostics: groups with two or more grouped parts, part moves fed by another part's work or squash
      std::fill(np2.begin(), np2.end(), 0);
      std::fill(gw.begin(), gw.end(), 0.0);
      for (int p = 0; p < np; p++)
         if (partBall[p] >= 0)
         {
            np2[find(partBall[p])]++;
            gw[find(partBall[p])] += wp[p] + parts[p]->squashJ;
         }
      for (int i = 0; i < nw; i++)
         nMulti += np2[i] >= 2 ? 1 : 0;
      for (int p = 0; p < np; p++)
         if (partBall[p] >= 0 && np2[find(partBall[p])] >= 2 && gw[find(partBall[p])] - wp[p] - parts[p]->squashJ > 0.0)
            nGrown++;
      nCyc++;
      nRounds += (uint64_t)rounds;
      worst = std::max(worst, rounds);
      if (nCyc % 10000 == 0)
         PLOGI << "Energy reach rounds: " << nCyc << " cycles, rounds per cycle mean " << (double)nRounds / (double)nCyc << ", worst " << worst << "; groups with two or more parts " << nMulti << ", part moves fed by another part " << nGrown << "; parts in solve " << s_solveParts << " over " << s_solveIslands << " island solves (at rest " << s_solveRest << "), PartsInSolve misses " << s_solveMiss << ", releases clear " << s_relClear << ", timeout " << s_relTimeout << ", kept within the surface.s bound " << s_relHeld;
   }

   // reads piece 4 (ReadsDesign 2): whether a kept read stands for a read now (-1), else why not (GroupStep::ReadStats::Invalid). Every input of the read unchanged since it was written
   // at the last cycle's last Accept: written in the last cycle; no settings reload since; the ball not placed and at the same centre; face: the read uses the ball's static face query,
   // the same faces found; part: a moving part's surface, the part stepped with its balls the whole cycle (not advanced alone after)
   static int KeptWhy(const KeptRead &kr, const uint64_t cycleNo, const HitBall *const pb, const V3 &c, const bool face, const bool part)
   {
      using RS = GroupStep::ReadStats;
      if (kr.h == nullptr)
         return RS::kInvNone;
      if (cycleNo == 0 || kr.cycle + 1 != cycleNo)
         return RS::kInvCycle;
      if (kr.epoch != g_keptEpoch)
         return RS::kInvReload;
      if (std::find(g_placed.begin(), g_placed.end(), pb) != g_placed.end())
         return RS::kInvPlaced;
      if (!(kr.c.x == c.x && kr.c.y == c.y && kr.c.z == c.z))
         return RS::kInvCentre;
      if (part && !kr.full)
         return RS::kInvPart;
      if (face && !ContactSurfaceHost::FinderSame(pb))
         return RS::kInvFaces;
      return -1;
   }
   // reads piece 4 (ReadsDesign 6, lead 2026-12-07): the grouping's gap from ball body i to the part of row it (m). In the ball's group the whole last cycle with every surface's kept
   // read valid: minus the largest kept depth (the geometry mp->Probe reads; a part off or not solid: infinite). Parked last cycle: its lower bound lbGap, lowered once per cycle by the
   // ball's actual move and EnergyMove at the last cycle's table energy; skipped (the bound returned) while it is beyond the ball's travel bound with the part's move at E or 0.
   // Otherwise read as before; a read sets the bound. A lone cycle (cycleNo 0: LoneReach) always reads
   static double PartGap(const Cycle &cy, const size_t i, SurfaceContact &it, ContactMovingPart *const mp, const Body &w)
   {
      using RS = GroupStep::ReadStats;
      GroupStep::ReadStats &rs = GroupStep::readStats;
      const double T = cy.dt;
      const bool main = cy.cycleNo != 0;
      it.lbSkipped = false;
      if (main && !it.lbParked)
      {
         bool ok = true;
         double d = -INFINITY;
         for (int sf = 0; ok && sf <= (int)it.gsMore.size(); sf++)
         {
            const KeptRead &kr = it.Surf(sf).kr;
            ok = KeptWhy(kr, cy.cycleNo, w.pb, w.c, false, true) < 0;
            if (ok)
               d = std::max(d, kr.h->delta);
         }
         if (ok)
         {
            rs.taken[RS::kReach]++;
            const double gap = mp->ProbeOff() ? INFINITY : -d;
            it.lbGap = gap;
            it.lbC = w.c;
            it.lbCycle = cy.cycleNo;
            it.lbOn = true;
            return gap;
         }
      }
      const bool bound = main && g_cullCy == &cy && g_cullTravel.size() == cy.bodies.size();   // (this cycle's table energy g_cullE holds)
      if (main && it.lbParked && it.lbOn && it.lbCycle != cy.cycleNo)   // lowered once per cycle (keyed on the cycle: BandQuery's second call does not lower it again)
      {
         if (it.lbCycle + 1 == cy.cycleNo && it.lbMoveCycle + 1 == cy.cycleNo)   // (by the part's move over the last cycle, stored at its start, and the ball's actual move)
         {
            it.lbGap -= (w.c - it.lbC).Length() + it.lbMove;
            it.lbC = w.c;
            it.lbCycle = cy.cycleNo;
         }
         else
            it.lbOn = false;   // (a cycle missed, or no move bound stored last cycle: no bound, read)
      }
      if (bound && it.lbMoveCycle != cy.cycleNo)   // the part's surface move bound over this cycle, from its state now at this cycle's table energy: the next cycle's lowering
      {
         it.lbMove = mp->EnergyMove(w.c, g_cullE, T, nullptr);
         it.lbMoveCycle = cy.cycleNo;
      }
      if (main && it.lbParked && it.lbOn && it.lbCycle == cy.cycleNo && g_cullCy == &cy && g_cullTravel.size() == cy.bodies.size() && g_cullTravel[i] >= 0.0)
      {
         const double move = std::max(mp->EnergyMove(w.c, g_cullE, T, nullptr), mp->EnergyMove(w.c, 0.0, T, nullptr));
         if (it.lbGap - move > g_cullTravel[i])
         {
            rs.reachSkip++;
            it.lbSkipped = true;
            return it.lbGap;
         }
      }
      const double gap = -mp->Probe(w.c).delta;
      rs.probed[RS::kReach]++;
      it.lbGap = gap;
      it.lbC = w.c;
      it.lbCycle = main ? cy.cycleNo : g_contactCycle;
      it.lbOn = true;
      return gap;
   }
   static void ReachLinks(Cycle &cy)
   {
      const int nw = (int)cy.bodies.size();
      const double T = cy.dt;
      std::vector<Edge> edges;
      std::vector<ContactMovingPart *> parts;
      for (int i = 0; i < nw; i++)
         if (cy.bodies[i].e != nullptr)
            for (SurfaceContact &it : cy.bodies[i].e->Rows())
               if (ContactMovingPart *const mp = it.r->MovingPart())
               {
                  it.partOut = false;
                  const Body &w = cy.bodies[i];
                  mp->SetBall(w.bs);
                  const double gap = PartGap(cy, (size_t)i, it, mp, w);   // (reads piece 4: a kept read, a bound, or a read)
                  if (it.partOutLast && gap < 0.0)   // left out last cycle, and the ball is inside it now: the bound missed a contact (rule 8)
                  {
                     static int warned = 0;
                     const char *const name = TestDriver::BallName(w.pb);
                     std::ostringstream o;
                     o << "Island reach: ball " << (name != nullptr ? name : "") << " is " << -gap * 1e3 << " mm inside " << it.r->Name() << ", which it was left out of last cycle (a missed contact)";
                     PLOGW << o.str();
                     if (warned++ == 0 && g_pplayer->m_liveUI != nullptr)
                        g_pplayer->m_liveUI->PushNotification(o.str(), 6000);
                  }
                  it.partOutLast = false;
                  if (it.solveOutLast && gap < 0.0)   // PartsInSolve left this part at rest out last cycle, and the ball is inside it now: a missed contact (rule 8)
                  {
                     static const void *owner = nullptr;
                     if (owner != g_pplayer)
                     {
                        owner = g_pplayer;
                        const char *const name = TestDriver::BallName(w.pb);
                        PLOGW << "PartsInSolve: ball " << (name != nullptr ? name : "") << " is " << -gap * 1e3 << " mm inside " << it.r->Name() << ", which PartsInSolve left out of its solve last cycle (a missed contact; first of this table start)";
                     }
                     s_solveMiss++;
                  }
                  it.solveOutLast = false;
                  it.reachGap = gap;
                  const int p = (int)(std::find(parts.begin(), parts.end(), mp) - parts.begin());
                  if (p == (int)parts.size())
                     parts.push_back(mp);
                  edges.push_back({ i, p, &it, gap, false });
               }
      ReachEnergy(cy, edges, parts, nw >= 2);
   }

   // The energy reach of one ball alone: ReachLinks / ReachEnergy on a cycle of this one ball (its own kinetic energy and spin, what its contacts hold, gravity + nudge + magnets
   // (ReachAcc), the drive work of every moving part in its list; no ball pairs). cy gets the ball as its one body, its travel in cy.bodies[0].reachS. Used by a new ball's early
   // query (EngageNear) and a sleeping group's wake test (SleepParts)
   static void LoneReach(Cycle &cy, BallContact &e, HitBall *const pb, const double dt)
   {
      cy.dt = dt;
      cy.cs = &ContactSettings::Get();
      Body w;
      w.o = e.host;
      w.e = &e;
      LoadBody(w, pb);
      LoadState(w);
      w.band = e.band;
      Sources::ReachAcc(w);
      cy.bodies.push_back(std::move(w));
      ReachLinks(cy);
   }

   // The cycle's island reach marks end with it (other searches between cycles see every part); a part left out is checked at the next cycle's start (ReachLinks)
   static void ReachClear()
   {
      for (BallContact &e : g_engaged)
         for (SurfaceContact &it : e.Rows())
         {
            it.partOutLast = it.partOut;
            it.partOut = false;
            it.lbParked = false;   // (reads piece 4: a row in the solve at this cycle's end was not parked; a parked row is not among Rows and keeps it)
         }
   }

   // (runs/2026-11-15-finder-P6b3/paper_P7.md 2) a band is a part of every ball's energy query. How far each span of the cord can move in the coming cycle T:
   // its balls' deepest deflection now on that span plus the largest move of what can push that span, its balls' travels that reach it (SpanPush, m) and, on the plate's span, the
   // plate's energy move (PlateMoveM); the cord is massless, its span ends fixed on their posts and its stops hard, so it is nowhere else. The ball's distance less that move
   // (QueryGap) is what the ball's own travel must reach to touch it. m
   // whether a band holds the body's ball: its first band, or one of its others
   static bool HoldsBand(const Body &w, const ContactSurfaceHost *const b)
   {
      return w.band == b || (w.e != nullptr && !w.e->bandsMore.empty() && std::find(w.e->bandsMore.begin(), w.e->bandsMore.end(), b) != w.e->bandsMore.end());
   }
   static double BandQueryGap(ContactSurfaceHost *const band, const V3 &c, const double R, const std::vector<double> &dNow, const std::vector<double> &push, const double T)
   {
      const CordFixed::Part &p = *band->Cord()->fixed;
      return p.QueryGap(c, R, dNow, push, p.PlateMoveM(T));
   }
   // per span, the cord's deflection now and the travels of its balls that reach that span this cycle (CordFixed::Part::SpanPush), from the bodies it holds (a band-held ball never
   // sleeps, so all of them are bodies)
   static void BandHeld(const Cycle &cy, ContactSurfaceHost *const band, std::vector<double> &dNow, std::vector<double> &push)
   {
      dNow.clear();
      push.clear();
      for (const Body &w : cy.bodies)
         if (HoldsBand(w, band))
            band->Cord()->fixed->SpanPush(w.c, w.bs.R, w.reachS, dNow, push);
   }
   static inline uint64_t s_bandBallCycles = 0;   // ball-cycles held by a band (FindIslands), either key: the take rule's cost (diagnostics)
   static inline uint64_t s_bandSecond = 0;   // takes of a ball by a second band while another holds it (BandQuery; diagnostics)
   static inline uint64_t s_bandPairCycles = 0;   // pair-cycles of a ball pair touching inside a band island (at the cycle's start or a step's end; CordIsland; diagnostics)
   static inline uint64_t s_bandPairEvents = 0;   // ball pair hit events delivered from band islands (CordIsland; diagnostics)
   static inline uint64_t s_bandPartEvents = 0;   // moving-part hit events delivered from band islands (CordIsland; diagnostics)
   // after the energy reach (ReachLinks), each ball's band membership is its query's: a ball whose travel (reachS) reaches the band (BandQueryGap <= reachS, the grouping's
   // own test) is taken, a held one that no longer reaches it is let go (no hit: BandHit fires at the first touch, ContactSurfaceHost::CordFinish). A take links the band's balls and feeds
   // the cord's energy to the group (ReachEnergy), so the reach is grown again until no ball joins: a fixed point (the releases on the first pass only, so it ends). Returns whether the
   // links changed
   // contact table (2.8c), BandQuery's pre-pass (members kept between calls: cleared, not freed): per band (g_cullBands index) the bodies whose query this cycle holds it, whether a
   // body held it at the call's start; the bodies with no query this cycle (or candAll), which keep the full test for every band
   static inline std::vector<std::vector<int>> s_bandBodies;
   static inline std::vector<char> s_bandHeld;
   static inline std::vector<int> s_bandOthers;
   static bool BandQuery(Cycle &cy)
   {
      bool any = false;
      const bool cull0 = g_cullCy == &cy && g_cullTravel.size() == cy.bodies.size();
      if (cull0)
      {   // (the pre-pass, once per call: no loop over every band per ball)
         const size_t nb = g_cullBands.size();
         if (s_bandBodies.size() < nb)
            s_bandBodies.resize(nb);
         for (size_t j = 0; j < nb; j++)
            s_bandBodies[j].clear();
         s_bandHeld.assign(nb, 0);
         s_bandOthers.clear();
         const auto held = [nb](const ContactSurfaceHost *const b) {   // (the band's index: a search over the bands, per band a body holds)
            for (size_t j = 0; j < nb; j++)
               if (g_cullBands[j].band == b)
                  s_bandHeld[j] = 1;
         };
         for (size_t i = 0; i < cy.bodies.size(); i++)
         {
            const Body &w = cy.bodies[i];
            if (w.band != nullptr)
               held(w.band);
            if (w.e != nullptr)
               for (const ContactSurfaceHost *const b : w.e->bandsMore)
                  held(b);
            if (w.e != nullptr && g_cullTravel[i] >= 0.0 && w.e->candCycle == g_tableCycle && !w.e->candAll)
            {
               for (const int j : w.e->candBands)
                  if (j >= 0 && (size_t)j < nb)
                     s_bandBodies[(size_t)j].push_back((int)i);
            }
            else
               s_bandOthers.push_back((int)i);
         }
      }
      for (int pass = 0; pass < 16; pass++)
      {
         bool changed = false;
         // the part cull (design 2R, bands): the table's cord bands only (CullLists, the registry's order); a band no body holds and whose outline box no body's travel bound
         // reaches (CullBandDist less R) is skipped this pass (check mode: the full test for each body, a take = a miss). A cycle with no travel bounds (a new ball's own cycle, LoneReach;
         // no bound on the table's energy, CullPrepare) tests every host in the registry. contact table: a band held at the call's start is reached; else only the bodies whose query
         // holds it are tested, and every body with no query this cycle (or candAll) by today's full test
         const bool cull = cull0;
         const size_t nHosts = cull ? g_cullBands.size() : ContactHost::Registry().size();
         for (size_t oi = 0; oi < nHosts; oi++)
         {
            ContactHost *const o = cull ? g_cullBands[oi].host : ContactHost::Registry()[oi];
            ContactSurfaceHost *const band = o->m_set.band && o->m_enabled ? o->BandHost() : nullptr;
            if (band == nullptr || !band->CordModel())
               continue;
            band->CordEnsure();   // (the cord's geometry from the band's posts and plate, made once)
            if (!band->CordOn())
               continue;
            if (cull && g_cullBands[oi].box)
            {
               const CullBand &cb = g_cullBands[oi];
               bool reached = s_bandHeld[oi] != 0;
               for (size_t k = 0; k < s_bandBodies[oi].size() && !reached; k++)
               {   // contact table (2.8c): the bodies whose query of this cycle holds the band
                  const size_t i = (size_t)s_bandBodies[oi][k];
                  const Body &w = cy.bodies[i];
                  g_cullBandTests++;
                  reached = CullBandDist(cb, w.c) - w.bs.R <= g_cullTravel[i];
               }
               for (size_t k = 0; k < s_bandOthers.size() && !reached; k++)
               {
                  const size_t i = (size_t)s_bandOthers[k];
                  const Body &w = cy.bodies[i];
                  if (w.e != nullptr && g_cullTravel[i] >= 0.0)
                  {
                     g_cullBandTests++;
                     reached = CullBandDist(cb, w.c) - w.bs.R <= g_cullTravel[i];
                  }
                  else
                     reached = true;   // (a body with no bound: the full test)
               }
               if (!reached)
               {
                  g_cullBandSkipped++;
                  if (GroupStep::FinderCheckEnv())
                  {
                     static const std::vector<double> none;
                     for (size_t i = 0; i < cy.bodies.size(); i++)
                     {
                        const Body &w = cy.bodies[i];
                        if (w.e == nullptr || KickerHold::Held(w.pb) || w.pb->m_d.m_lockedInKicker)
                           continue;
                        const double full = BandQueryGap(band, w.c, w.bs.R, none, none, cy.dt);
                        if (full <= std::max(w.reachS, 0.0))
                           CullMiss("band", o->Name(), g_cullBandTold[oi], w, full, CullBandDist(cb, w.c) - w.bs.R, g_cullTravel[i]);
                     }
                  }
                  continue;
               }
            }
            std::vector<double> dNow, push;
            BandHeld(cy, band, dNow, push);
            for (Body &w : cy.bodies)
            {
               if (w.e == nullptr || KickerHold::Held(w.pb) || w.pb->m_d.m_lockedInKicker)
                  continue;
               const bool reaches = BandQueryGap(band, w.c, w.bs.R, dNow, push, cy.dt) <= std::max(w.reachS, 0.0);
               const bool holds = HoldsBand(w, band);
               if (holds && !reaches && pass == 0)
               {
                  band->BandRelease(w.pb, "clear");   // (another band that holds it becomes its first)
                  w.band = w.e->band;
                  changed = true;
               }
               else if (!holds && reaches)
               {
                  if (w.band == nullptr)
                  {
                     if (band->BandEngage(w.pb))
                     {
                        w.band = band;
                        changed = true;
                     }
                  }
                  else   // a ball within reach of a second cord: held by both (each cord steps it, CordIsland; CordFollow gives every cord the island's balls)
                  {
                     band->CordEnsure();
                     BandBall bb;
                     bb.ball = w.pb;
                     bb.vin = w.v;
                     band->m_engaged.push_back(bb);
                     w.e->bandsMore.push_back(band);
                     if (++s_bandSecond % 100 == 1)   // (counted: how often a ball is held by two bands at once)
                        PLOGI << "Band " << band->Name() << ": a ball held by band " << w.band->Name() << " is within reach of it too, held by both, " << s_bandSecond << " so far, t=" << g_pplayer->m_time_msec;
                     changed = true;
                  }
               }
            }
         }
         if (!changed)
            break;
         any = true;
         BandLinks(cy);
         ReachLinks(cy);
      }
      return any;
   }
   // a band's balls step together (CordIsland): each one linked, for each band that holds it, to the first body that band holds
   static void BandLinks(Cycle &cy)
   {
      const int nw = (int)cy.bodies.size();
      cy.links.clear();
      for (int i = 0; i < nw; i++)
         if (cy.bodies[i].band != nullptr)
         {
            for (int j = 0; j < i; j++)
               if (HoldsBand(cy.bodies[j], cy.bodies[i].band))
               {
                  cy.links.emplace_back(j, i);
                  break;
               }
            if (cy.bodies[i].e != nullptr)
               for (ContactSurfaceHost *const b : cy.bodies[i].e->bandsMore)   // (its other bands)
                  for (int j = 0; j < i; j++)
                     if (HoldsBand(cy.bodies[j], b))
                     {
                        cy.links.emplace_back(j, i);
                        break;
                     }
         }
   }

   // Bodies whose surfaces are within reach of each other (plus what they can close in this cycle) interact: they form islands
   static void FindIslands(Cycle &cy)
   {
      CPROF(FindIslands);
      const int nw = (int)cy.bodies.size();
      cy.pairs.clear();
      cy.pairRec.clear();
      g_pairRef.clear();   // (the numbers cy.pairRec holds: made again with it)
      cy.near0.clear();
      cy.near0Gap.clear();
      // the seed pairs: the pairs in contact now (gap <= 0, or a live pair state: it may hold stored energy), so ReachEnergy reads what they hold before the reach is known;
      // the energy test (ReachEnergy) decides every other pair
      SortBallsX(cy);
      if (nw >= 2)
      {
         BallPairCandidates(cy, nullptr, cy.near0);
         for (const auto &pr : cy.near0)
         {
            const double gap = (cy.bodies[pr.first].c - cy.bodies[pr.second].c).Length() - cy.bodies[pr.first].bs.R - cy.bodies[pr.second].bs.R;
            cy.near0Gap.push_back(gap);   // (kept: ReachEnergy reads it, ReadsDesign 6)
            if (gap <= 0.0)
               cy.pairs.push_back(pr);
         }
         thread_local std::vector<std::pair<std::pair<int, int>, int>> recs;   // each live record's pair entry and its number (g_pairRef): the record found once per cycle, here
         recs.clear();
         for (BallContact &e : g_engaged)   // a live pair state (its balls may be apart): both balls bodies this cycle (the records on their holding balls' lists, contact identity P1)
            for (const ContactMem &ps : e.mem)
            {
               if (ps.surf != ContactMem::kBallPair)
                  continue;
               const int ia = BodyOf(cy, ps.pa), ib = BodyOf(cy, ps.pb);
               if (ia >= 0 && ib >= 0)
               {
                  cy.pairs.emplace_back(std::min(ia, ib), std::max(ia, ib));
                  recs.push_back({ { std::min(ia, ib), std::max(ia, ib) }, PairRefOf(&e, static_cast<const HitBall *>(ps.obj)) });
               }
            }
         std::sort(cy.pairs.begin(), cy.pairs.end());   // (the every-pair loop's order)
         cy.pairs.erase(std::unique(cy.pairs.begin(), cy.pairs.end()), cy.pairs.end());
         cy.pairRec.assign(cy.pairs.size(), -1);
         for (const auto &rc : recs)
            cy.pairRec[(size_t)(std::lower_bound(cy.pairs.begin(), cy.pairs.end(), rc.first) - cy.pairs.begin())] = rc.second;
         if (PairCheckOn())   // (diagnostic: every pair in contact among the seeds)
            for (int i = 0; i < nw; i++)
               for (int j = i + 1; j < nw; j++)
               {
                  const double gap = (cy.bodies[i].c - cy.bodies[j].c).Length() - cy.bodies[i].bs.R - cy.bodies[j].bs.R;
                  s_pairCheckTests++;
                  if ((gap <= 0.0 || FindPair(cy.bodies[i].pb, cy.bodies[j].pb) != nullptr) && !std::binary_search(cy.pairs.begin(), cy.pairs.end(), std::make_pair(i, j)))
                     PairCheckMiss(cy, i, j, "seed (in contact)", gap, 0.0);
               }
      }
      BandLinks(cy);
      ReachLinks(cy);
      BandQuery(cy);   // (a band's balls by their query; the links and the reach again when they change)
      for (const Body &w : cy.bodies)
         s_bandBallCycles += w.band != nullptr ? 1 : 0;   // (the cost of the band's take rule: ball-cycles stepped with a cord, told with the running counters)
      cy.islands.Build(nw, cy.pairs, cy.links);
   }

   // State back into the balls, the engagement bookkeeping and the release decision
   static void WriteBack(Cycle &cy, const ContactSystem::Islands::Island &isl)
   {
      CPROF(WriteBack);
      const ContactProf::Stage profStage(ContactProf::StWriteBack);   // P3a profile: the calling stage of the checks here (diagnostics only)
      const double dt = cy.dt;
      for (const int i : isl.members)
      {
         Body &w = cy.bodies[i];
         HitBall *const pb = w.pb;
         BallContact *const ep = w.e;
         if (ep != nullptr)
         {
            ep->steps += cy.steps;
            ep->dwellS += dt;
         }
         if (ContactTraceDetail() && ep != nullptr)
         {
            std::ostringstream o;
            for (SurfaceContact &it : ep->Rows())
            {
               const TubeProbe pr = it.r->Probe(w.bs, it, w.c);
               o << ' ' << it.r->Name() << ':' << (pr.overlap ? pr.delta * 1e6 : 0.0) << "um";
            }
            PLOGI << "ContactTrace t=" << g_pplayer->m_time_msec << " pos " << w.c.x / U << ' ' << w.c.y / U << ' ' << w.c.z / U << " v " << w.v.x << ' ' << w.v.y << ' ' << w.v.z << " w " << w.w.x << ' ' << w.w.y << ' ' << w.w.z
                  << " depth" << o.str() << " cluster " << isl.members.size();
         }
         WriteMoved(pb, w.c, w.v, w.w, w.a, w.al, w.posStart); /* TEMP alone2: WriteBack's tail moved into WriteMoved, shared with the kept cycle */
         // release: a band lets go of a ball when the ball's query no longer reaches it (BandQuery, next cycle)
      }
   }

   // one entry per ball, rule 8: a ball found inside a band's cord (no zero: the cord pushes): a placement fault or a contact missed earlier.
   // Shown once per surface per table start; every one is counted (g_qe.foundInside).
   static void FoundInside(const HitBall *const pb, const std::string &surface, const double depth)
   {
      static const void *owner = nullptr;
      static std::vector<std::string> seen;
      if (owner != g_pplayer)
      {
         owner = g_pplayer;
         seen.clear();
      }
      if (std::find(seen.begin(), seen.end(), surface) != seen.end())
         return;
      seen.push_back(surface);
      const char *const name = TestDriver::BallName(pb);
      const Vertex3Ds &p = pb->m_d.m_pos;
      std::ostringstream o;
      o << "Contact: ball " << (name != nullptr ? name : "") << " at (" << p.x << ", " << p.y << ", " << p.z << ") found " << depth * 1e3 << " mm inside " << surface
        << ": a ball started or was moved inside " << surface << ": a placement fault or a contact missed earlier. t=" << g_pplayer->m_time_msec;
      PLOGW << o.str();
      if (g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(o.str(), 6000);
   }

   // reads piece 5 (lead decision 2026-12-07): a row joined mid-step already inside at the step's start, with no placement: an engine fault (the search missed it). Counted, one WARN
   // and a notice per surface per table start (rule 8); the step ends at its start and the ball goes to the next cycle's push-out (g_pushFault)
   static void PushOutFault(const HitBall *const pb, const std::string &surface, const double depth)
   {
      g_pushFaults++;
      if (std::find(g_pushFault.begin(), g_pushFault.end(), pb) == g_pushFault.end())
         g_pushFault.push_back(pb);
      static const void *owner = nullptr;
      static std::vector<std::string> seen;
      if (owner != g_pplayer)
      {
         owner = g_pplayer;
         seen.clear();
      }
      const char *const name = TestDriver::BallName(pb);
      std::ostringstream o;
      o << "Contact: ENGINE FAULT: ball " << (name != nullptr ? name : "") << " joined " << surface << " mid-step already " << depth * 1e6 << " um inside with no placement (the search missed it; "
        << g_pushFaults << " so far): the step ends at its start, the push-out moves the ball next cycle. t=" << g_pplayer->m_time_msec;
      PLOGW << o.str();
      if (std::find(seen.begin(), seen.end(), surface) != seen.end())
         return;
      seen.push_back(surface);
      if (g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(o.str(), 6000);
   }

   // ---- The whole-ball energy check (ModelStandards 2b, rule 8): always on ----
   // A ball's energy: motion, spin, height, and what each of its contacts holds (normal, layer, shear stretch; a moving part's or a cord's own books are theirs). Every loss only lowers it, and height is in it, so:
   //  - between one cycle's end and the next one's start nothing may raise what the contacts hold: nothing but a step does work on them (a seat, a teleport, a face change, a law change);
   //  - across a cycle the island's energy may not rise, unless a drive is in it (a moving part, a band or cord, a magnet, the nudge).
   // A rise over 1 % of the energy present or 1 mJ (the test matrix's allowance) is a WARN naming ball, surface and depth, and on screen once per cause per table start.
   static void EnergyRaise(const char *const kind, const HitBall *const pb, const std::string &surface, const double depth0, const double depth1, const double rise)
   {
      static const void *owner = nullptr;
      static std::map<std::string, int> seen;
      if (owner != g_pplayer)
      {
         owner = g_pplayer;
         seen.clear();
      }
      int &count = seen[std::string(kind) + surface];
      if (count++ >= 20)
         return;
      const char *const name = TestDriver::BallName(pb);
      const Vertex3Ds &p = pb->m_d.m_pos;
      std::ostringstream o;
      o << "Energy check: ball " << (name != nullptr ? name : "") << " at (" << p.x << ", " << p.y << ", " << p.z << ") gained " << rise * 1e3 << " mJ " << kind << ", " << surface << " depth " << depth0 * 1e3 << " -> " << depth1 * 1e3 << " mm, t=" << g_pplayer->m_time_msec;
      PLOGW << o.str();
      if (count == 1 && g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(o.str(), 6000);
   }

   // A pair in contact at the cycle's start with no record yet (the push-out has left no new pair inside: one at depth > 0 here is touching): its record
   static void PairRecords(Cycle &cy)
   {
      for (size_t k = 0; k < cy.pairs.size(); k++)
      {
         const auto &p = cy.pairs[k];
         const Body &A = cy.bodies[p.first], &B = cy.bodies[p.second];
         if (cy.pairRec[k] < 0 && A.bs.R + B.bs.R - (A.c - B.c).Length() > 0.0)
            cy.pairRec[k] = NewPair(A.pb, B.pb);
      }
   }

   static double BodyMotion(const Body &w, const V3 &g)
   {
      return 0.5 * w.bs.m * w.v.Dot(w.v) + 0.5 * w.bs.Inertia() * w.w.Dot(w.w) - w.bs.m * g.Dot(w.c);
   }

   static V3 CheckGravity()   // the table's gravity, m/s2, without the nudge
   {
      const Vertex3Ds &gv = g_pplayer->m_physics->GetGravity();
      return V3(gv.x, gv.y, gv.z) * (VS / DEFAULT_STEPTIME_S);
   }

   // The bats that took part: finish the cycle (the pivot's nudge, then UpdateDisplacements only publishes the angle and fires the events)
   // The island's members for the test driver's cost split: its balls (the driver's names), then the surfaces, flippers and bands they touch at the end of the step
   // ---- An island with a cord: one group step for the whole island (docs/unified-physics/GroupStepDesign.txt 8, 11) ----
   // A surface of a ball's contact as a shape of the group (its own list of near faces, so one ball's)
   class SurfaceShape : public GroupStep::Shape
   {
   public:
      const ContactSurface *r = nullptr;
      const SurfaceContact *it = nullptr;
      BallSI bs;
      double heldReff = 0.0;   // > 0: the radius this touch started with (the group takes a shape's law anew each cycle; a polygon's radius jumps at a corner, the energy must not)
      double heldKb = 0.0;     // the bend this touch started with, for the same reason
      double heldKtb = 0.0;    // and its bend across the normal
      ContactMovingPart *mp = nullptr;   // a part on the group: its own surface, which moves with it
      int surface = 0;
      std::string Name() const override { return r != nullptr ? r->Name() : std::string(); }
      bool KeptFrame(const V3 &c, V3 &out) const override { return mp != nullptr && mp->GroupKeptFrame(surface, c, out); }   // (kept gap, StepListDesign 8.3)
      bool RestCentre(const V3 &c, const double *move, V3 &out) const override { return mp != nullptr && mp->GroupRestCentre(surface, c, move, out); }
      bool CycleNear(const V3 &c, const double R, const double reach, GroupStep::NearList &list, int &n) const override { return mp != nullptr && mp->GroupCycleNear(surface, c, R, reach, it != nullptr ? it->lbMove : 0.0, list, n); }   // (step 2b: the part's surface move bound this cycle)
      int CycleMisses(const V3 &c, const double R, const double dq, const std::vector<int> &list) const override { return mp != nullptr ? mp->GroupCycleMisses(surface, c, R, dq, list) : 0; }
      bool FixedSurface() const override { return mp == nullptr || mp->GroupSurfaceFixed(surface); }   // (the after-step check: a static surface, or a part's that never moves)
      // the one held path (HeldReadDesign 2, P1a): a mesh read by its features, fixed (a static host's, ContactSurface::HeldMesh) or translating (a slide's, its frame
      // RestCentre c - s a: ContactMovingPart::GroupHeldMesh); its object and edge radius rho; round: a round's read (a part that is off answers none there). Null: not one
      const CoreSurf::Object *HeldMesh(double &rho, const bool round) const { return mp != nullptr ? mp->GroupHeldMesh(surface, round, rho) : r->HeldMesh(rho); }
      // its list this cycle: a fixed mesh's finder list of its object (c0 the query's centre, reach its travel bound), a slide's cycle list l (c0 its rest-frame centre, reach its
      // margin less R: the part's own slide move in the cycle included); null: none
      const std::vector<int> *HeldMeshList(const GroupStep::NearList *const l, V3 &c0, double &reach) const
      {
         if (mp == nullptr)
            return r->HeldMeshList(*it, c0, reach);
         if (l == nullptr)
            return nullptr;
         c0 = l->c0;
         reach = l->r - bs.R;
         return &l->ids;
      }
      bool HeldSlide() const override   // (the record's translate frame: a slide mesh read by its features)
      {
         double rho = 0.0;
         return mp != nullptr && HeldMesh(rho, false) != nullptr;
      }
      bool HeldTube() const override { return mp == nullptr && r != nullptr && r->HeldTube(); }   // (compact_contact: a static tube, brief_heldB)
      bool HeldWire() const override { return mp != nullptr && mp->GroupHeldWire(surface); }   // (compact_contact: a hinge side, its turning frame, brief_wireB)
      // compact_contact: the ball's query this cycle: a feature-read mesh's its list's (HeldMeshList: a static mesh's or rubber's finder list, a slide's or hinge side's cycle
      // list l); false: none
      bool HeldQuery(V3 &c0, double &reach, const GroupStep::NearList *const l) const override
      {
         double rho = 0.0;
         return HeldMesh(rho, false) != nullptr && HeldMeshList(l, c0, reach) != nullptr;
      }
      // the item's set's roles for the cycle. The one path's chooser for a feature-read mesh (CoreSurf::HeldSetReach: every feature of its list with its role, a hump, its
      // links; c0, reach: the list's query centre and travel bound; the list's length, -1 none): a fixed mesh's links (contact identity 2b-1); a moving part's with contact identity step 2 (a slide mesh's, its rest frame's: piece ids, the
      // same in any frame; a hinge side's are written but unread, its reads write no nodes), else none (as 793d562f7)
      int HeldSet(std::vector<int> &held, V3 &c0, double &reach, const GroupStep::NearList *const l) const override
      {
         held.clear();
         double rho = 0.0;
         const CoreSurf::Object *const o = HeldMesh(rho, false);
         if (o == nullptr)
            return -1;
         const std::vector<int> *const ids = HeldMeshList(l, c0, reach);
         if (ids == nullptr || !CoreSurf::HeldSetReach(*o, ids, held, &ContactList::HeldLinks()))
            return -1;
         return (int)ids->size();
      }
      // the step start of a held record (heldplan piece B): StartEntries' entries over the held features alone (ContactSurface::HeldStepPieces), from Probe's answer h at c
      void HeldStartEntries(const V3 &c, const double R, const std::vector<int> &held, GroupStep::Hit &h) const override
      {
         EntriesOf(c, R, h, &held);
      }
      // the held read (compact_contact, piece A): ProbeSeg's body with the read over the held set (CoreSurf::HeldMeshRead) in place of ProbePatches, the same tail;
      // false: no held feature presses at c (nothing written but the caller's resets)
      // the one held path's round (HeldReadDesign 2, P1a) for a feature-read mesh: c into its frame at the trial's coordinates (RestCentre: a slide's c - s a; a fixed mesh's
      // c), the held pieces' nodes and the one tail (CoreSurf::HeldMeshRead), then the frame's columns (a fixed mesh's ProbeTail; a slide's GroupHeldColumns, column n . a, and
      // ProbeSeg's part fill); a static rubber's and a hinge side's tables the same (P1a2). False: no held piece presses at c (the caller reads in full)
      bool HeldRead(const V3 &c, const double R, const std::vector<int> &held, GroupStep::Hit &h) const override
      {
         thread_local std::vector<TubeProbe> plist;
         if (mp != nullptr)   // (ProbeSeg's part branch; a part that is off, HeldMesh null at a round, reads none below)
         {
            h.np = 0;
            h.one.s = 0.0;
         }
         double rho = 0.0;
         if (const CoreSurf::Object *const o = HeldMesh(rho, true))
         {
            V3 cr = c;
            if (mp != nullptr)
               mp->GroupRestCentre(surface, c, trial, cr);
            const GroupStep::HitSink &sk = GroupStep::FeatHitSink();   // (the read writes the hit in place: a fixed surface's, a slide mesh's, a bat's, a hinge side's)
            if (mp != nullptr)
               mp->GroupHeldFrame(surface, trial, h);   // (brief_wo2: the frame the read turns its nodes by, set before it)
            // (its peaks: a fixed surface's and a slide mesh's as the hit's own peaks, a bat's and a hinge side's as its passes)
            GroupStep::FeatHitSinkSet(&h, o, mp == nullptr || mp->GroupSlideMesh() != nullptr ? GroupStep::HitPeakAt : GroupStep::HitPassAt);
            const TubeProbe pr = CoreSurf::HeldMeshRead(*o, R, cr, rho, held, plist);
            GroupStep::FeatHitSinkEnd();
            if (!pr.overlap)
               return false;
            if (mp == nullptr)
            {
               ProbeTail(pr, plist, R, h, sk.wrote, sk.pk.wrote);
               h.seg = pr.seg;
               return true;
            }
            mp->GroupHeldColumns(surface, cr, trial, pr, plist, R, h, held);
            h.rawReff = h.reff;
            h.rawKb = h.kb;
            h.rawKtb = h.ktb;
            Held(h, R);
            h.seg = -1;
            return true;
         }
         return false;   // (not a feature-read mesh: a part that is off at a round, or no table; nothing presses)
      }
      // born_depth (brief_bornd): a ring span's or rim cell's own depth at c (its mesh's object, CoreSurf::RingOwnDepth); a mesh not read by its features: none
      bool OwnDepthAt(const V3 &c, const double R, const int piece, double &d) const override
      {
         double rho = 0.0;
         const CoreSurf::Object *const o = HeldMesh(rho, false);
         return o != nullptr && CoreSurf::RingOwnDepth(*o, piece, c, R, d);
      }
      bool OnePlane(const V3 &c, const double R, const double reach, const V3 &n) const override   // (local_hit build 2: a static surface's faces in reach one plane)
      {
         if (mp != nullptr)
            return false;
         RubberContact::BallSI b = bs;
         b.R = R;
         return r->OnePlane(b, *it, c, reach, n);
      }
      bool Floor() const override { return r != nullptr && r->IsFloor(); }
      int PartSurfaceKind() const override { return mp != nullptr ? mp->GroupSurfaceKind(surface) : 0; }   // (local_hit build 5: the counters' event kinds)
      const void *Key() const override { return mp == nullptr ? static_cast<const void *>(r) : nullptr; }   // (local_hit build 4: a static surface, the same each cycle; a part's: none)
      double PathMotion(const V3 &P, const double dLen, const double R) const override { return mp != nullptr ? mp->GroupPathMotion(surface, P, dLen, R, trial) : -1.0; }   // (group A)
      double PathSlope() const override { return mp != nullptr ? mp->GroupPathSlope(surface) : 1.0; }
      void Probe(const V3 &c, double R, GroupStep::Hit &h, const bool startPressed) const override
      {
         int seg;
         ProbeSeg(c, R, h, seg, startPressed);
         h.seg = seg;   // (reads piece 1: the step-start entries from a written result, StartEntries)
      }
      // step pieces (runs/2026-11-22-ringcap design 2.3-2.7): the step-start probe: Probe, then a static surface's other convex pieces and its ridges, each with its gap and
      // normal, as entries for the step rule (no force, no state)
      void ProbeStart(const V3 &c, const double R, GroupStep::Hit &h) const override
      {
         int seg;
         ProbeSeg(c, R, h, seg, false);
         h.seg = seg;
         StartEntries(c, R, h);
      }
      // ProbeStart's entries from Probe's answer h at c (its seg): the same entries whether the probe was made here or is a written result (reads piece 1)
      void StartEntries(const V3 &c, const double R, GroupStep::Hit &h) const override
      {
         EntriesOf(c, R, h, nullptr);
      }
      // the entries from h's patches and passes: over the ball's list (held null) or a held record's features (ContactSurface::StepPieces / HeldStepPieces); a moving part's
      // (part_contacts) by the part (ContactMovingPart::GroupStartEntries: a slide mesh's at its rest-frame centre, the trial's as its read's; a hinge side's are its read's own)
      void EntriesOf(const V3 &c, const double R, GroupStep::Hit &h, const std::vector<int> *const held) const
      {
         {   // a surface marked outward-only builds no list (no copies, no entry code); h.ne as its entry code leaves it there: a static surface's and a slide's 0, a
             // flipper's or hinge side's its read's own (0 for a marked one: TableHit)
            double rho = 0.0;
            if (const CoreSurf::Object *const om = HeldMesh(rho, true); om != nullptr && CoreSurf::OutwardSkip(*om))
            {
               if (mp == nullptr || mp->GroupSlideMesh() != nullptr)
                  h.ne = 0;
               return;
            }
         }
         const int seg = h.seg;
         thread_local RubberContact::RidgeStart rsS;   // (the probe's own patches and passes: the ridges)
         rsS.pieces.Clear();
         rsS.pieces.off.clear();
         rsS.pieces.off.push_back(0);
         for (int p = 0; p < h.npat; p++)
         {
            const GroupStep::HitPatch &P = h.pat[p];
            for (int q = 0; q < P.pn; q++)
               rsS.pieces.id.push_back(h.pc[P.p0 + q]);
            rsS.pieces.off.push_back((int)rsS.pieces.id.size());
         }
         rsS.passes.clear();
         for (int j = 0; j < h.np; j++)
            rsS.passes.push_back(h.pk[j]);
         if (mp != nullptr)
         {
            // a flipper surface's or hinge side's entries built here from its Hit (its pressed pieces, its read's passes pp and seg pseg) over the held set or this
            // cycle's list of the item (startList; none: the whole shape, counted)
            for (int j = 0; j < h.npp; j++)
               rsS.passes.push_back(h.pp[j]);
            const std::vector<int> *const ids = held != nullptr ? held : startList != nullptr ? &startList->ids : nullptr;
            const int kind = mp->GroupTableStartEntries(surface, c, trial, R, h.pseg, rsS, ids, held != nullptr, h);
            if (kind > 0 && GroupStep::FinderCheckEnv() && !RubberContact::g_entriesEndAll)   // (the counts: VPX_FINDER_CHECK only; not the touch check's end measure)
            {
               CoreSurf::g_startBuilds[kind]++;
               CoreSurf::g_startWhole[kind] += ids == nullptr ? 1 : 0;
            }
            if (kind != 0)
               return;
            // a slide mesh's (stand-up, drop target) the same: over the held set, else this cycle's list of the item (startList, its plain feature ids; none: the whole shape)
            mp->GroupStartEntries(surface, c, trial, R, seg, rsS, ids, held != nullptr, h);
            return;
         }
         thread_local std::vector<RubberContact::StepPiece> ent;
         if (held != nullptr)
            r->HeldStepPieces(bs, *it, c, seg, rsS, *held, ent);
         else
            r->StepPieces(bs, *it, c, seg, rsS, ent);
         if (!RubberContact::g_entriesEndAll)   // (entries_carried: the touch check's end measure is not a step-start list: not counted)
         {
            GroupStep::pieceStats.lookups++;
            GroupStep::pieceStats.entries += (long)ent.size();
         }
         h.ne = (int)ent.size();
         h.en.Fit(h.ne);
         for (int j = 0; j < h.ne; j++)
            h.en[j] = GroupStep::HitEntry { ent[j].d, ent[j].n, 0.0, false, ent[j].id, ent[j].keep };
      }
      // Probe's body; seg: the face or segment its answer comes from (-1 none, or a moving part's surface)
      void ProbeSeg(const V3 &c, const double R, GroupStep::Hit &h, int &seg, const bool startPressed) const   // (startPressed: the end read of a contact pressing at its step's start, StaticSurfaceDesign 11.3 rule c)
      {
         const ContactProf::Stage profStage(ContactProf::StGroupShape);   // P3a profile: the calling stage of the checks here (diagnostics only)
         seg = -1;
         if (mp != nullptr)
         {
            h.np = 0;   // (the per-peak slope: static surfaces only)
            h.one.s = 0.0;
            mp->GroupProbe(surface, c, R, trial, h, startPressed);
            h.rawReff = h.reff;
            h.rawKb = h.kb;
            h.rawKtb = h.ktb;
            Held(h, R);
            return;
         }
         RubberContact::PeakTerms().clear();   // the level form's peaks and passes (the per-peak slope; the ridge arrival's passes), written by MergeBars at 2 or more peaks
         RubberContact::OnePeak().s = 0.0;     // (push_average: the single peak, written by MergeBars at exactly 1)
         const GroupStep::HitSink &sk = GroupStep::FeatHitSink();
         GroupStep::FeatHitSinkSet(&h, nullptr, GroupStep::HitPeakAt);   // (a feature read writes the hit in place, its peaks too; the object: the one the surface's read takes)
         ContactList::PressedNodes().nodes.clear();   // (contact identity 2b-1: the lists a read not by features writes, a tube's: no pressed nodes)
         ContactList::PressedNodes().links.clear();
         thread_local std::vector<TubeProbe> plist;   // the patch list and each patch's pieces beside the merged answer (ProbePatches)
         const TubeProbe pr = r->ProbePatches(bs, *it, c, plist, startPressed);
         GroupStep::FeatHitSinkEnd();
         RubberContact::EpProbeLap(RubberContact::kEpHit);   // (VPX_EVAL_PROF: the probe's tail)
         seg = pr.seg;
         ProbeTail(pr, plist, R, h, sk.wrote, sk.pk.wrote);
      }
      // ProbeSeg's tail from a fixed surface's read pr and its patch list (the full read's and the held read's): the hit's fields; inHit: the feature read wrote the hit's nodes,
      // pieces and patches in place (FeaturePressed, brief_wo); pkIn: its peaks and one peak (h.pk, h.one; the count in the sink, brief_wo2). Neither (the lists: PressedNodes,
      // PatchPieces, plist, PeakTerms / OnePeak): a surface not read by features (a tube rubber's BarsTube), or a sink fault
      void ProbeTail(const TubeProbe &pr, const std::vector<TubeProbe> &plist, const double R, GroupStep::Hit &h, const bool inHit, const bool pkIn) const
      {
         h.delta = pr.overlap ? pr.delta : (pr.dist > 0.0 ? R + pr.rho - pr.dist : -1.0);
         h.gapFloor = pr.gapFloor;   // (a feature read's 'not there': its gap's floor, for the far tests)
         h.n = pr.normal;
         h.grad = pr.grad;
         const bool pkHere = pkIn && pr.overlap;   // (written in place: the count from the sink; beside a list no one peak)
         h.np = pkHere ? GroupStep::FeatHitSink().pk.n : 0;
         if (!pkHere || h.np > 0)
            h.one.s = 0.0;
         h.nh = 0;   // (ring contact: only OwnHessHit below writes it for a fixed surface)
         if (!(inHit && pr.overlap))   // (inHit: written in place by the read)
         {
            h.npat = 0;
            h.npc = 0;
            h.nn = h.nl = 0;   // (contact identity 2b-1: the read's pressed nodes and links, ContactList::PressedNodes)
            if (pr.overlap)
               HitNodes(h);   // (one copy: contactmovingpart.h, the translating mesh copies its nodes with it)
            if (pr.overlap)
               HitPatches(plist, h);   // (one copy: contactmovingpart.h, the translating mesh writes its patches with it)
         }
         if (pr.overlap)
         {
            if (!pkHere)
            {
               const std::vector<RubberContact::PeakTerm> &pt = RubberContact::PeakTerms();
               h.np = (int)pt.size();
               h.pk.Fit(h.np);
               for (int j = 0; j < h.np; j++)
                  h.pk[j] = pt[j];
               if (h.np == 0)
                  h.one = RubberContact::OnePeak();
            }
            GroupStep::OwnTake(h);     // (ring contact R4: its terms' own Hessians into the hit's store; every other read: none)
            GroupStep::OwnHessHit(h);   // (ring contact R4: a single summed contact's own depth Hessian, nh 3; every other read: nothing)
         }
         h.rawReff = pr.reff;
         Held(h, R);
         h.curvDist = pr.reff > 0.0 && pr.reff < 0.999 * R ? pr.dist : 0.0;
      }
      // reads piece 4: a read's reff, kb, ktb from its raw values (rawReff, rawKb, rawKtb) and this shape's held values: the one expression for a read now and for a kept read
      // taken in a later cycle (the held values are set at each cycle's shape build)
      void Held(GroupStep::Hit &h, const double R) const
      {
         if (mp != nullptr)
         {
            h.reff = h.rawReff;
            h.kb = h.rawKb;
            h.ktb = h.rawKtb;
            if (heldReff > 0.0)
            {
               h.reff = heldReff;
               h.kb = heldKb;
               h.ktb = heldKtb;
            }
            return;
         }
         h.reff = heldReff > 0.0 ? heldReff : h.rawReff > 0.0 ? h.rawReff : R;
      }
   };

   // a ball pair's state between cycles (contact identity P1, ContactIdentityDesign 5.5): an entry of its lower-numbered ball's contact list (Ball::m_id), tagged by the other ball.
   // Every ball of a pair is a body of the cycle, and every body has its entry (the gather makes bodies from the entries only)
   static const HitBall *PairHolder(const HitBall *const a, const HitBall *const b)
   {
      int ia = 0, ib = 0;   // (the balls' own numbers, as the drop target's hit takes them)
      a->m_pBall->get_ID(&ia);
      b->m_pBall->get_ID(&ib);
      return ia < ib ? a : b;
   }
   static ContactMem *FindPair(const HitBall *const a, const HitBall *const b)
   {
      const HitBall *const h = PairHolder(a, b);
      return h->m_contact != nullptr ? h->m_contact->MemFind(h == a ? b : a, ContactMem::kBallPair) : nullptr;
   }
   // the cycle's pair records by number (cy.pairRec, rec: as the index into the global pair list was): the holding entry and the other ball; made again with the seeds (FindIslands)
   static inline std::vector<std::pair<BallContact *, const HitBall *>> g_pairRef;
   static ContactMem &PairMem(const int rec)
   {
      const std::pair<BallContact *, const HitBall *> &r = g_pairRef[(size_t)rec];
      return *r.first->MemFind(r.second, ContactMem::kBallPair);
   }
   static int PairRefOf(BallContact *const e, const HitBall *const other)
   {
      g_pairRef.emplace_back(e, other);
      return (int)g_pairRef.size() - 1;
   }
   // a new record for a pair that has none (its caller holds the cycle's lookup: the pair's entry, cy.pairRec); returns its number this cycle
   static int NewPair(const HitBall *const a, const HitBall *const b)
   {
      const HitBall *const h = PairHolder(a, b), *const o = h == a ? b : a;
      ContactMem &p = h->m_contact->Mem(o, ContactMem::kBallPair);
      p.pa = std::min(a, b);
      p.pb = std::max(a, b);
      return PairRefOf(h->m_contact, o);
   }

   static bool IslandHasCord(const Cycle &cy, const ContactSystem::Islands::Island &isl)
   {
      for (const int i : isl.members)
         if (cy.bodies[i].band != nullptr)
            return true;
      return false;
   }

   // An island holding a part on the group step (a bat): always the group, whatever else is in it. Such a part has no other path: no old loop, no stock.
   static bool IslandHasGroupPart(const Cycle &cy, const ContactSystem::Islands::Island &isl)
   {
      for (const int i : isl.members)
         if (cy.bodies[i].e != nullptr)
            for (const SurfaceContact &it : cy.bodies[i].e->Rows())
               if (ContactMovingPart *const mp = it.r->MovingPart(); mp != nullptr && !it.partOut && mp->GroupPart() != nullptr)
                  return true;
      return false;
   }

   // ---- The push-out (reads piece 5; ReadsDesign 1, P6Design 3.5; paper: runs/2026-12-05-p6/C_c7_pushout.py, runs/2026-12-07-pushout-gaps) ----
   // A ball found inside something (after a placement, a new ball, the driver's respawn, editor balls at play start; or, with no placement, a new contact row or pair found inside,
   // or a mid-step join found inside: an engine fault) is moved by the shortest move that brings every contact of every ball of its set back to its allowed depth at once: a
   // contact the ball had at the last accepted state (touching then) its depth then, a new one 0. The set: the balls found inside and every ball they overlap. Position only:
   // velocity and spin unchanged (no kinetic energy added); the moved balls' contact and pair stretches cleared. Each read: every contact of the
   // set's balls within the reach (2 R) linearised at the read, the exact quadratic step min sum m |x - x0|^2 over those half-spaces (Hildreth's dual method on that QP),
   // read again; up to 200 reads. No free place within them (or a move beyond the reach): the net, the ball held where it is with zero motion (KickerHold::Freeze), WARN + notice.
   static constexpr int kPushReads = 200;
   static inline uint64_t s_pushOuts = 0, s_pushFrozen = 0, s_pushRowFaults = 0;
   struct PushRow
   {
      int a = 0, b = -1;   // the ball (its place in the set); the other ball in the set, -1 none (a surface, or a ball held where it is)
      V3 n;                // the depth's gradient direction at a: from the other body toward a's centre
      double g = 1.0, d = 0.0, al = 0.0;   // |grad d|, the depth now, the allowed depth
      const ContactSurface *r = nullptr;   // (the log: the surface, null a ball)
   };
   // the surfaces within reachM of a ball at c: its own query (FinderQueryAt; the gather queries it again at its new place), as GatherItems at that reach
   static void PushItems(const HitBall *const pb, const BallSI &bs, const V3 &c, const double reachM, std::vector<SurfaceContact> &items)
   {
      items.clear();
      thread_local std::vector<ContactHost *> hosts;
      hosts.clear();
      ContactSurfaceHost::FinderQueryAt(pb, c, bs.R, reachM);
      ContactSurfaceHost::FinderHosts(pb, hosts);
      for (ContactHost *const o : ContactHost::Registry())
         if (o->FinderObjIndex() < 0)
            hosts.push_back(o);
      std::stable_sort(hosts.begin(), hosts.end(), [](const ContactHost *a, const ContactHost *b) { return a->m_tableIdx < b->m_tableIdx; });
      hosts.erase(std::unique(hosts.begin(), hosts.end()), hosts.end());
      const double rU = (bs.R + reachM) / U, x = c.x / U, y = c.y / U, z = c.z / U;
      for (ContactHost *const o : hosts)
      {
         if (!o->m_enabled || !o->m_set.contact || o->m_set.band)
            continue;
         const FRect3D &bb = o->m_hitBBox;
         if (o->FinderObjIndex() < 0 && (x < bb.left - rU || x > bb.right + rU || y < bb.top - rU || y > bb.bottom + rU || z < bb.zlow - rU || z > bb.zhigh + rU))
            continue;
         SurfaceContact it;
         it.r = o;
         it.rp = o->m_set.ToParams();
         it.hLayer = o->LayerM();
         it.touching = false;
         items.push_back(it);
      }
      ContactSurfaceHost::FinderBind(pb, items, false);
      for (SurfaceContact &it : items)
         it.r->Refresh(it, bs.R, reachM, c);
   }
   // pushband (to-do 68; brief runs/2026-12-07-pushband): a band in the push-out, read as the found-inside check reads it (CordFixed::NowDepth, one copy): a band_path cord band
   // (the gather's own test; its cord made once here if no gather made it yet), else null
   static ContactSurfaceHost *PushBand(ContactHost *const o)
   {
      ContactSurfaceHost *const band = o->m_set.band && o->m_enabled ? o->BandHost() : nullptr;
      if (band == nullptr || !band->CordModel())
         return nullptr;
      band->CordEnsure();
      return band->CordOn() && band->Cord()->fixed->bandPath ? band : nullptr;
   }
   // the cord's balls as it is now, in its own order (CordBand::slots, its last group): each at its place now (a set ball at the push-out's x, inSet empty: none; else its body's centre;
   // a ball no body holds: its own state, if it is still on the table)
   static void PushCordBalls(const CordBand &cb, const Cycle &cy, const std::vector<int> &inSet, const std::vector<V3> &x, std::vector<GroupStep::Ball> &bb)
   {
      const int n = cb.fixed->nb;
      bb.assign((size_t)std::max(n, 0), GroupStep::Ball());
      for (int k = 0; k < n && k < (int)cb.slots.size(); k++)
      {
         const HitBall *const pb = cb.slots[(size_t)k];
         GroupStep::Ball &b = bb[(size_t)k];
         bool found = false;
         for (size_t i = 0; i < cy.bodies.size() && !found; i++)
            if (cy.bodies[i].pb == pb)
            {
               found = true;
               b.c = !inSet.empty() && inSet[i] >= 0 ? x[(size_t)inSet[i]] : cy.bodies[i].c;
               b.R = cy.bodies[i].bs.R;
            }
         for (size_t i = 0; i < g_pplayer->m_vball.size() && !found; i++)
            if (&g_pplayer->m_vball[i]->m_hitBall == pb)
            {
               found = true;
               b.c = OwnC(pb);
               b.R = (double)pb->m_d.m_radius * U;
            }
      }
   }
   // a ball's slot in the cord's order, -1 none (then it is on no span)
   static int PushCordSlot(const CordBand &cb, const HitBall *const pb)
   {
      for (size_t k = 0; k < cb.slots.size(); k++)
         if (cb.slots[k] == pb)
            return (int)k;
      return -1;
   }
   static inline uint64_t s_pushBandFaults = 0;
   // a surface contact's allowed depth for ball pb: touching at the last accepted state, its depth then (a fixed surface's end depth, a part's last written read); else 0
   static double PushAllowed(const HitBall *const pb, const ContactSurface *const r)
   {
      if (pb->m_contact == nullptr)
         return 0.0;
      for (const SurfaceContact &it : pb->m_contact->Rows())
         if (it.r == r)
         {
            double a = 0.0;
            for (int s = 0; s < 1 + (int)it.gsMore.size(); s++)
            {
               const SurfaceState &st = it.Surf(s);
               if (pb->m_contact->MemOr(r, s).touching)   // (the ball's contact list, contact identity P1)
                  a = std::max(a, r->MovingPart() == nullptr ? it.endDepth : st.kr.h != nullptr ? st.kr.h->delta : 0.0);
            }
            return a;
         }
      return 0.0;
   }
   static double PushPairAllowed(const HitBall *const a, const HitBall *const b)
   {
      const ContactMem *const ps = FindPair(a, b);
      return ps != nullptr && ps->touching ? std::max(ps->endDepth, 0.0) : 0.0;
   }
   // one log line per push-out (the first 50 per table start, then counted only)
   static void PushLog(const std::string &line)
   {
      static const void *owner = nullptr;
      static int n = 0;
      if (owner != g_pplayer)
      {
         owner = g_pplayer;
         n = 0;
      }
      if (n++ < 50)
         PLOGI << line;
   }
   // a frozen ball the script has moved since (the load noted its placement, OwnLoad) is let go: its placement goes through the push-out again
   static void PushUnfreezeMoved()
   {
      KickerHold::UnfreezePlaced(g_placed);
   }
   // the cycle's push-out, after the gather. True: a ball moved or was frozen (the caller gathers again at the new places)
   static bool PushOut(Cycle &cy)
   {
      struct Cand { int body; const char *cause; };
      thread_local std::vector<Cand> cand;
      cand.clear();
      const auto addCand = [&](const int i, const char *const why) {
         for (const Cand &c : cand)
            if (c.body == i)
               return;
         cand.push_back({ i, why });
      };
      const auto isPlaced = [](const HitBall *const pb) { return std::find(g_placed.begin(), g_placed.end(), pb) != g_placed.end(); };
      for (size_t i = 0; i < cy.bodies.size(); i++)
      {
         const Body &w = cy.bodies[i];
         if (w.held)
            continue;
         if (isPlaced(w.pb))
            addCand((int)i, std::find(g_placedNew.begin(), g_placedNew.end(), w.pb) != g_placedNew.end() ? "new ball" : "placed");
         else if (std::find(g_pushFault.begin(), g_pushFault.end(), w.pb) != g_pushFault.end())
            addCand((int)i, "mid-step join found inside, no placement: ENGINE FAULT");
         else if (w.e != nullptr)   // a new row (first sight: no cycle end yet) found inside with no placement: an engine fault
            for (const SurfaceContact &it : w.e->Rows())
            {
               if (it.endHeld >= 0.0 || it.partOut || it.NoFaces(w.c))
                  continue;
               const TubeProbe pr = it.r->Probe(w.bs, it, w.c);
               if (pr.overlap && pr.delta > 1e-9)
               {
                  s_pushRowFaults++;
                  const char *const name = TestDriver::BallName(w.pb);
                  std::ostringstream o;
                  o << "Contact: ENGINE FAULT: ball " << (name != nullptr ? name : "") << " found " << pr.delta * 1e6 << " um inside " << it.r->Name()
                    << " at the first read of a new row, with no placement (the energy reach and touch prediction missed it; " << s_pushRowFaults << " so far): pushed out. t=" << g_pplayer->m_time_msec;
                  PLOGW << o.str();
                  if (g_pplayer->m_liveUI != nullptr)
                     g_pplayer->m_liveUI->PushNotification(o.str(), 6000);
                  addCand((int)i, "new row found inside, no placement: ENGINE FAULT");
                  break;
               }
            }
      }
      for (size_t k = 0; k < cy.pairs.size(); k++)   // a new pair found inside with no placement: an engine fault
      {
         const auto &p = cy.pairs[k];
         const Body &A = cy.bodies[p.first], &B = cy.bodies[p.second];
         if (cy.pairRec[k] >= 0 || A.held || B.held || isPlaced(A.pb) || isPlaced(B.pb) || A.bs.R + B.bs.R - (A.c - B.c).Length() <= 1e-9)
            continue;
         addCand(p.first, "new pair found inside, no placement: ENGINE FAULT");
         addCand(p.second, "new pair found inside, no placement: ENGINE FAULT");
      }
      // pushband (brief rule 3): a ball inside a band's cord (rule 1's depth, past 1e-9 m) on no span of it at the last accepted state, with no placement: an engine fault (the band's
      // own contact or a push-out let it in; the cord would shove it out, energy from nothing). FirstSight's found-inside WARN stays as the net
      {
         thread_local std::vector<GroupStep::Ball> bb;
         thread_local std::vector<V3> noX;
         thread_local std::vector<int> noSet;
         for (ContactHost *const o : ContactHost::Registry())
         {
            ContactSurfaceHost *const band = PushBand(o);
            if (band == nullptr)
               continue;
            const CordBand &cb = *band->Cord();
            const CordFixed::Part &f = *cb.fixed;
            PushCordBalls(cb, cy, noSet, noX, bb);
            f.NowFresh();
            for (size_t i = 0; i < cy.bodies.size(); i++)
            {
               const Body &w = cy.bodies[i];
               if (w.held || isPlaced(w.pb) || std::any_of(cand.begin(), cand.end(), [&](const Cand &c) { return c.body == (int)i; }))
                  continue;
               const int slot = PushCordSlot(cb, w.pb);
               for (int j = 0; j < f.ns; j++)
               {
                  double d = 0.0;
                  V3 n;
                  if (f.OnSpan(slot, j) || !f.NowDepth(j, bb.data(), w.c, w.bs.R, 0.0, d, n) || d <= 1e-9)
                     continue;
                  s_pushBandFaults++;
                  const char *const name = TestDriver::BallName(w.pb);
                  std::ostringstream o2;
                  o2 << "Contact: ENGINE FAULT: ball " << (name != nullptr ? name : "") << " found " << d * 1e6 << " um inside band " << band->Name() << " (span " << j
                     << ", a cord it is not on) with no placement (" << s_pushBandFaults << " so far): pushed out. t=" << g_pplayer->m_time_msec;
                  PLOGW << o2.str();
                  if (g_pplayer->m_liveUI != nullptr)
                     g_pplayer->m_liveUI->PushNotification(o2.str(), 6000);
                  addCand((int)i, "found inside a band, no placement: ENGINE FAULT");
                  break;
               }
            }
            f.NowFresh();
         }
      }
      g_pushFault.clear();
      if (cand.empty())
         return false;
      // the set's reads: each candidate's surfaces within the reach, and every ball (the bodies; a held ball where it is)
      const int nb = (int)cy.bodies.size();
      const auto pairDepth = [&](const V3 &a, const V3 &b, const double ra, const double rb) { return ra + rb - (a - b).Length(); };
      thread_local std::vector<int> set, inSet;   // the set's bodies; each body's place in the set (-1 none)
      thread_local std::vector<char> done;        // a body already in a set this cycle
      set.clear();
      inSet.assign((size_t)nb, -1);
      done.assign((size_t)nb, 0);
      thread_local std::vector<std::vector<SurfaceContact>> items;
      thread_local std::vector<std::vector<double>> allowed;
      thread_local std::vector<V3> x0, x;
      thread_local std::vector<PushRow> rows;
      thread_local std::vector<TubeProbe> plist;
      bool moved = false;
      for (const Cand &cd : cand)
      {
         if (done[(size_t)cd.body])
            continue;
         // the set: this candidate, then every ball it overlaps past the pair's allowed depth (and theirs, in turn); a held ball stays where it is
         set.clear();
         set.push_back(cd.body);
         for (size_t q = 0; q < set.size(); q++)
         {
            const Body &A = cy.bodies[(size_t)set[q]];
            for (int j = 0; j < nb; j++)
            {
               const Body &B = cy.bodies[(size_t)j];
               if (j == set[q] || B.held || std::find(set.begin(), set.end(), j) != set.end())
                  continue;
               if (pairDepth(A.c, B.c, A.bs.R, B.bs.R) > PushPairAllowed(A.pb, B.pb) + 1e-9)
                  set.push_back(j);
            }
         }
         const int ns = (int)set.size();
         for (int q = 0; q < ns; q++)
         {
            inSet[(size_t)set[q]] = q;
            done[(size_t)set[q]] = 1;
         }
         double reach = 0.0;
         for (const int i : set)
            reach = std::max(reach, 2.0 * cy.bodies[(size_t)i].bs.R);
         items.resize((size_t)ns);
         allowed.resize((size_t)ns);
         x0.resize((size_t)ns);
         for (int q = 0; q < ns; q++)
         {
            const Body &w = cy.bodies[(size_t)set[q]];
            x0[(size_t)q] = w.c;
            PushItems(w.pb, w.bs, w.c, reach, items[(size_t)q]);
            allowed[(size_t)q].clear();
            for (const SurfaceContact &it : items[(size_t)q])
               allowed[(size_t)q].push_back(PushAllowed(w.pb, it.r));
         }
         x = x0;
         thread_local std::vector<ContactSurfaceHost *> pushBands;   // (pushband: the table's cord bands, each read against every set ball by its own gate at the reach)
         thread_local std::vector<GroupStep::Ball> bbPush;
         pushBands.clear();
         for (ContactHost *const o : ContactHost::Registry())
            if (ContactSurfaceHost *const band = PushBand(o))
               pushBands.push_back(band);
         int bandRows = 0;
         // the reads at x: every surface piece of each set ball and every pair with a set ball, within the reach (slack ones too: the paper's REACH_SLACK = 2 R, every contact
         // within reach is a constraint; dropping far ones left a 12 mm post lift 15 mm too high). Geometry only (HeldReadDesign 4, 5), a free place is every distance >= R: each
         // piece within R + reach (PushPieces: its nearest point q, distance dist; no contact-law depth) one row, R - dist (its delta less the reach) <= al along n = (c - q) / dist,
         // gradient 1. A static host's pieces are over the query list at R + reach from x0 (a face outside it is farther than R from every place within the reach: never violated);
         // a moving part's are its own geometry's true distances where it is now (ContactPartHost::PushPieces; without them the step landed the ball on the part, the row went, and
         // the next step put it back inside: 200 reads, FAILED, runs/2026-12-07-skirt-lead)
         const auto read = [&]() {
            rows.clear();
            for (int q = 0; q < ns; q++)
            {
               const Body &w = cy.bodies[(size_t)set[q]];
               BallSI bsReach = w.bs;
               bsReach.R = w.bs.R + reach;
               for (size_t k = 0; k < items[(size_t)q].size(); k++)
               {
                  const SurfaceContact &it = items[(size_t)q][k];
                  if (it.NoFaces(x[(size_t)q]))
                     continue;
                  const double al = allowed[(size_t)q][k];
                  it.r->PushPieces(bsReach, it, x[(size_t)q], plist);
                  for (const TubeProbe &p : plist)
                     if (p.delta > 0.0)
                        rows.push_back({ q, -1, p.normal, 1.0, p.delta - reach, al, it.r });
               }
               for (int j = 0; j < nb; j++)
               {
                  const Body &B = cy.bodies[(size_t)j];
                  const int qb = inSet[(size_t)j];
                  if (j == set[q] || (qb >= 0 && qb < q))   // (a pair of two set balls once)
                     continue;
                  const V3 cb = qb >= 0 ? x[(size_t)qb] : B.c;
                  double d, dist;
                  V3 n;
                  const bool has = RubberContact::SphereGap(x[(size_t)q], cb, w.bs.R + B.bs.R, d, n, dist);   // (the one ball-pair read)
                  const double al = PushPairAllowed(w.pb, B.pb);
                  if (d <= al - reach || !has)
                     continue;
                  rows.push_back({ q, qb, n, 1.0, d, al, nullptr });
               }
            }
            // pushband (brief rules 1-2): each band span within the reach whose cord a set ball is not on at the last accepted state, one row: depth R + rc less the distance from
            // the span's cord as it is now (its path through the balls on it, a set ball at x), its normal from the nearest path point, gradient 1, allowed 0; slack ones too (d > -reach)
            bandRows = 0;
            for (ContactSurfaceHost *const band : pushBands)
            {
               const CordBand &cb = *band->Cord();
               const CordFixed::Part &f = *cb.fixed;
               PushCordBalls(cb, cy, inSet, x, bbPush);
               f.NowFresh();
               for (int q = 0; q < ns; q++)
               {
                  const Body &w = cy.bodies[(size_t)set[q]];
                  const int slot = PushCordSlot(cb, w.pb);
                  for (int j = 0; j < f.ns; j++)
                  {
                     double d = 0.0;
                     V3 n;
                     if (f.OnSpan(slot, j) || !f.NowDepth(j, bbPush.data(), x[(size_t)q], w.bs.R, reach, d, n) || d <= -reach || n.Dot(n) == 0.0)
                        continue;
                     rows.push_back({ q, -1, n, 1.0, d, 0.0, band });
                     bandRows++;
                  }
               }
               f.NowFresh();
            }
         };
         read();
         const int bandRows0 = bandRows;
         double deep0 = 0.0;
         const ContactSurface *deepR = nullptr;
         for (const PushRow &r : rows)
            if (r.d - r.al > deep0)
            {
               deep0 = r.d - r.al;
               deepR = r.r;
            }
         if (deep0 <= 1e-9)   // nothing inside past its allowed depth: no push-out
         {
            for (const int i : set)
               inSet[(size_t)i] = -1;
            continue;
         }
         // the net's test: each set ball inside past its allowed depth at x0, from this first read at x0 (a failed push-out leaves every ball at x0: the last read's rows are at x,
         // where it does not stay)
         thread_local std::vector<char> inside0;
         inside0.assign((size_t)ns, 0);
         for (const PushRow &r : rows)
            if (r.d - r.al > 1e-9)
            {
               inside0[(size_t)r.a] = 1;
               if (r.b >= 0)
                  inside0[(size_t)r.b] = 1;
            }
         // the reads and quadratic steps
         thread_local std::vector<double> lam, beta;
         thread_local std::vector<V3> z;
         // the stop (brief_p1c3_fix, user 2026-12-14): every row a true distance, so a read at x meeting every row (violation <= 1e-9 m) is a free place (every distance >= R -
         // allowed): out at the first such read, the step's own convergence not asked
         int reads = 1;
         bool ok = false, outOfReach = false;
         for (;; reads++)
         {
            double viol = 0.0;
            for (const PushRow &r : rows)
               viol = std::max(viol, r.d - r.al);
            if (viol <= 1e-9)
            {
               ok = true;
               break;
            }
            if (reads >= kPushReads)
               break;
            // the QP on the total move z = x_new - x0: g n . (z_a - z_b) >= d - al + g n . ((x_a - x0_a) - (x_b - x0_b)); min sum m |z|^2 (Hildreth: coordinate ascent on the dual)
            const size_t m = rows.size();
            lam.assign(m, 0.0);
            beta.resize(m);
            z.assign((size_t)ns, V3());
            for (size_t r = 0; r < m; r++)
            {
               const PushRow &w = rows[r];
               const V3 da = x[(size_t)w.a] - x0[(size_t)w.a], db = w.b >= 0 ? x[(size_t)w.b] - x0[(size_t)w.b] : V3();
               beta[r] = w.d - w.al + w.g * w.n.Dot(da - db);
            }
            bool conv = false;
            for (int sweep = 0; sweep < 20000 && !conv; sweep++)
            {
               double change = 0.0;
               for (size_t r = 0; r < m; r++)
               {
                  const PushRow &w = rows[r];
                  const double ma = cy.bodies[(size_t)set[(size_t)w.a]].bs.m, mb = w.b >= 0 ? cy.bodies[(size_t)set[(size_t)w.b]].bs.m : 0.0;
                  const double s = w.g * w.n.Dot(z[(size_t)w.a] - (w.b >= 0 ? z[(size_t)w.b] : V3()));
                  const double den = w.g * w.g * (1.0 / ma + (w.b >= 0 ? 1.0 / mb : 0.0));
                  const double ln = std::max(0.0, lam[r] + (beta[r] - s) / den), dl = ln - lam[r];
                  if (dl == 0.0)
                     continue;
                  lam[r] = ln;
                  z[(size_t)w.a] = z[(size_t)w.a] + w.n * (dl * w.g / ma);
                  if (w.b >= 0)
                     z[(size_t)w.b] = z[(size_t)w.b] - w.n * (dl * w.g / mb);
                  change = std::max(change, std::fabs(dl * w.g / ma));
               }
               conv = change < 1e-14;
            }
            if (!conv)
               break;   // (no point meets every linearised contact: the reads cannot free it)
            for (int q = 0; q < ns; q++)
            {
               const V3 xn = x0[(size_t)q] + z[(size_t)q];
               x[(size_t)q] = xn;
               if (z[(size_t)q].Length() > reach)
                  outOfReach = true;
            }
            if (outOfReach)
               break;
            read();
         }
         const V3 g = CheckGravity();
         std::ostringstream o;
         o << std::setprecision(6) << "Push-out: t=" << g_pplayer->m_time_msec << " ms, cause " << cd.cause << ", deepest overlap before " << deep0 * 1e6 << " um past its allowed depth ("
           << (deepR != nullptr ? deepR->Name() : std::string("a ball")) << "), " << reads << " reads, " << (ok ? "out" : outOfReach ? "FAILED (the move left the reach)" : "FAILED (no free place within the reads)") << ";";
         if (bandRows0 > 0 || bandRows > 0)   // (pushband: the band rows of the first and the last read)
            o << " band rows " << bandRows0 << " at the first read, " << bandRows << " at the last;";
         if (ok)
            s_pushOuts++;
         for (int q = 0; q < ns; q++)
         {
            Body &w = cy.bodies[(size_t)set[(size_t)q]];
            const char *const name = TestDriver::BallName(w.pb);
            const double ke = 0.5 * w.bs.m * w.v.Dot(w.v) + 0.5 * w.bs.Inertia() * w.w.Dot(w.w);
            if (ok)
            {
               const V3 dx = x[(size_t)q] - x0[(size_t)q];
               WriteBall(w.pb, x[(size_t)q], w.v, w.w);   // (position only)
               const double ke1 = 0.5 * w.bs.m * w.v.Dot(w.v) + 0.5 * w.bs.Inertia() * w.w.Dot(w.w);
               o << " ball " << (name != nullptr ? name : "?") << " moved " << dx.Length() * 1e3 << " mm (" << dx.x * 1e3 << ", " << dx.y * 1e3 << ", " << dx.z * 1e3 << "), kinetic "
                 << ke << " -> " << ke1 << " J, height energy " << -w.bs.m * g.Dot(dx) << " J;";
               if (w.e != nullptr && dx.Length() > 0.0)   // the moved ball's stretches cleared
                  for (SurfaceContact &it : w.e->Rows())
                     for (int s = 0; s < 1 + (int)it.gsMore.size(); s++)
                     {
                        if (ContactMem *const m = w.e->MemFind(it.r, s))   // (the ball's contact list, contact identity P1: no entry is the defaults already)
                        {
                           m->xi = V3();
                           m->sm = RubberContact::SlipMem();
                           m->ra = RubberContact::RollAngle();
                        }
                     }
               w.c = x[(size_t)q];
               moved = moved || dx.Length() > 0.0;
            }
            else
            {
               if (inside0[(size_t)q] != 0)   // the balls inside at x0, where they stay, are held there (the net); the others stay as they were
               {
                  s_pushFrozen++;
                  KickerHold::Freeze(w.pb, "push-out net");
                  WriteBall(w.pb, x0[(size_t)q], V3(), V3());
                  ContactSystem::NoteDriveWork(w.pb, -ke, "push-out net: frozen (zero motion)");
                  moved = true;
                  std::ostringstream f;
                  f << "Contact: push-out FAILED: ball " << (name != nullptr ? name : "?") << " at (" << x0[(size_t)q].x / U << ", " << x0[(size_t)q].y / U << ", " << x0[(size_t)q].z / U
                    << ") VPU has no free place (" << cd.cause << ", " << deep0 * 1e6 << " um inside " << (deepR != nullptr ? deepR->Name() : std::string("a ball"))
                    << "): frozen where it is with zero motion until the script moves or removes it (" << s_pushFrozen << " so far). t=" << g_pplayer->m_time_msec;
                  PLOGW << f.str();
                  if (g_pplayer->m_liveUI != nullptr)
                     g_pplayer->m_liveUI->PushNotification(f.str(), 6000);
                  o << " ball " << (name != nullptr ? name : "?") << " FROZEN;";
               }
            }
         }
         if (ok)   // a moved ball's pairs: their stretch cleared
            for (BallContact &e : g_engaged)   // (the records on their holding balls' lists, contact identity P1)
               for (ContactMem &ps : e.mem)
                  if (ps.surf == ContactMem::kBallPair)
                     for (const int i : set)
                        if (ps.pa == cy.bodies[(size_t)i].pb || ps.pb == cy.bodies[(size_t)i].pb)
                        {
                           ps.xi = V3();
                           ps.sm = RubberContact::SlipMem();
                           ps.ra = RubberContact::RollAngle();
                        }
         o << " (" << s_pushOuts << " push-outs so far)";
         PushLog(o.str());
         for (const int i : set)
            inSet[(size_t)i] = -1;
      }
      return moved;
   }

   // ---- a band in the engine's snapshot (BandDesign B4, D8 step 4; ModelStandards 5b): band_path bands only (band_path 0: not saved, its steps skipped by the self-test) ----
   // What one cycle writes and a later cycle reads: the cord part's records (CordState, tch, as the net's retake copies them) and the rest it keeps (CordFixed::Part::Kept); the
   // contact system's per band (CordBand: heldJ, heldCycles, attached, slots, onCord, hits); the host's balls (its takes and releases in BandQuery: m_engaged and each ball's
   // m_bandOwner) and the script's trigger the step takes (CordBegin). Not: workspaces and caches remade each call (path workspaces, drawing, post shapes), diagnostics counters
   struct BandSnap
   {
      ContactSurfaceHost *band = nullptr;
      std::vector<unsigned char> rec;
      CordFixed::Part::Kept kept;
      double heldJ = 0.0;
      int heldCycles = 0;
      bool attached = false;
      std::vector<HitBall *> slots, onCord;
      std::vector<std::pair<HitBall *, float>> hits;
      std::vector<BandBall> engaged;
      std::vector<HitBall *> owned;   // the balls whose first band it is
      bool triggerReq = false;
   };
   // the band host of a registry entry whose state the snapshot keeps (band_path, its cord made), else null
   static ContactSurfaceHost *SnapBand(ContactHost *const o)
   {
      if (!o->ContactSettings().band || !o->ContactSettings().bandPath)
         return nullptr;
      ContactSurfaceHost *const b = o->BandHost();
      return b != nullptr && b->CordOn() ? b : nullptr;
   }
   static void BandSave(BandSnap &s, ContactSurfaceHost *const b)
   {
      const CordBand &cb = *b->Cord();
      const CordFixed::Part &p = *cb.fixed;
      s.band = b;
      s.rec.resize(p.StateBytes());
      p.SaveRecords(s.rec.data());
      p.SaveKept(s.kept);
      s.heldJ = cb.heldJ;
      s.heldCycles = cb.heldCycles;
      s.attached = cb.attached;
      s.slots = cb.slots;
      s.onCord = cb.onCord;
      s.hits = cb.hits;
      s.engaged = b->m_engaged;
      s.owned.clear();
      for (Ball *const ball : g_pplayer->m_vball)
         if (ball->m_hitBall.m_bandOwner == b)
            s.owned.push_back(&ball->m_hitBall);
      s.triggerReq = b->m_slingTriggerReq;
   }
   static void BandRestore(const BandSnap &s)
   {
      ContactSurfaceHost *const b = s.band;
      CordBand &cb = *b->Cord();
      CordFixed::Part &p = *cb.fixed;
      p.RestoreRecords(s.rec.data());
      p.RestoreKept(s.kept);
      p.AfterRestore();
      cb.heldJ = s.heldJ;
      cb.heldCycles = s.heldCycles;
      cb.attached = s.attached;
      cb.slots = s.slots;
      cb.onCord = s.onCord;
      cb.hits = s.hits;
      b->m_engaged = s.engaged;
      for (Ball *const ball : g_pplayer->m_vball)   // (a ball it took in the step undone is let go; one it let go is taken again)
         if (ball->m_hitBall.m_bandOwner == b && std::find(s.owned.begin(), s.owned.end(), &ball->m_hitBall) == s.owned.end())
            ball->m_hitBall.m_bandOwner = nullptr;
      for (HitBall *const pb : s.owned)
         pb->m_bandOwner = b;
      b->m_slingTriggerReq = s.triggerReq;
   }

   // the group's balls change between cycles: each cord's own per-ball state follows them
   inline static std::unordered_map<const HitBall *, long long> g_coilBooked;   // a coil's current change: the physics step its work was last booked for each ball (once per ball per step); cleared at play end (EndTable)

   static void CordFollow(CordBand &cb, const GroupStep::Ball *const groupBalls, HitBall *const *balls, const int n)
   {
      if (!cb.attached)
      {
         cb.fixed->AttachGroup(groupBalls, n);
         cb.attached = true;
      }
      else
      {
         bool same = (int)cb.slots.size() == n;
         for (int i = 0; same && i < n; i++)
            same = cb.slots[i] == balls[i];
         if (!same)
         {
            std::vector<int> oldOfNew(n, -1);
            for (int i = 0; i < n; i++)
               for (int k = 0; k < (int)cb.slots.size(); k++)
                  if (cb.slots[k] == balls[i])
                     oldOfNew[i] = k;
            cb.fixed->RemapBalls(oldOfNew.data(), n, groupBalls);
         }
      }
      if (n > 0)
         cb.fixed->BeginGroupCycle(groupBalls);
      cb.slots.assign(balls, balls + n);
   }

   // The group parts in this island's solve. A part not at rest, or touching a ball of the island, joins. Before its first touch a part at rest moves only by its own drives, and every ball
   // that can touch it this cycle is in this island: it joins when the ball's travel (reachS, the energy reach) can close the gap ReachLinks probed less the part's own move (EnergyMove with
   // no feed; no reach set: it joins). Out of the solve it moves alone (AdvanceAlone), so nothing about it stops; the script and a nudge can only act between cycles.
   static void PartsInSolve(Cycle &cy, const ContactSystem::Islands::Island &isl, std::vector<const ContactMovingPart *> &in)
   {
      in.clear();
      for (const int i : isl.members)
      {
         Body &w = cy.bodies[i];
         if (w.e != nullptr)
            for (SurfaceContact &it : w.e->Rows())
            {
               ContactMovingPart *const mp = it.r->MovingPart();
               if (mp == nullptr || it.partOut || mp->GroupPart() == nullptr || std::find(in.begin(), in.end(), mp) != in.end())
                  continue;
               bool joins = !mp->AtRest();
               const int surfaces = mp->GroupSurfaces();
               if ((int)it.gsMore.size() < surfaces - 1)
                  it.gsMore.resize(surfaces - 1);
               for (int sf = 0; sf < surfaces && !joins; sf++)
                  joins = w.e->MemOr(it.r, sf).touching;   // (the ball's contact list, contact identity P1)
               if (!joins)
               {
                  joins = w.reachS < 0.0 || it.reachGap - mp->EnergyMove(w.c, 0.0, cy.dt, nullptr) <= w.reachS;
                  it.solveOutLast = !joins;
               }
               if (joins && mp->AtRest())
                  s_solveRest++;
               if (joins)
                  in.push_back(mp);
            }
      }
   }

   // A cells magnet's pull on the group's balls: what the ball's place stores at the coil's current (magnetcore.h Model::Energy), the current held for the cycle. Behind the pole face's plane the tables have nothing: what the plane's points store goes on, unchanged in height.
   class PullField final : public GroupStep::BallField
   {
   public:
      Magnets::CellPull p;
      double Eval(const V3 &c, const double R, V3 *const grad, GroupStep::M3 *const hess) const override { return At(p.amps, c, R, grad, hess); }
      double At(const double amps, const V3 &c, const double R, V3 *const grad, GroupStep::M3 *const hess) const
      {
         const V3 n(p.n[0], p.n[1], p.n[2]), d = c - V3(p.o[0], p.o[1], p.o[2]);
         const double zc = d.Dot(n);
         const V3 rv = d - n * zc;
         const double x = rv.Length(), h = zc > 0.0 ? zc - R : -R;
         MagnetCore::Model::Pull e;
         p.core->Energy(x, h, amps, e);
         if (zc <= 0.0)
            e.Vh = e.Vxh = e.Vhh = 0.0;
         const V3 ur = x > 1e-12 ? rv * (1.0 / x) : V3();
         if (grad != nullptr)
            *grad = n * e.Vh + ur * e.Vx;
         if (hess != nullptr)
         {
            using M3 = GroupStep::M3;
            const M3 nn = M3::Outer(n, n), rr = M3::Outer(ur, ur), nr = M3::Outer(n, ur);
            const double across = x > 1e-9 ? e.Vx / x : e.Vxx;   // the turn of the radial direction round the axis
            for (int i = 0; i < 3; i++)
               for (int j = 0; j < 3; j++)
                  hess->a[i][j] = e.Vhh * nn.a[i][j] + e.Vxx * rr.a[i][j] + e.Vxh * (nr.a[i][j] + nr.a[j][i]) + across * ((i == j ? 1.0 : 0.0) - nn.a[i][j] - rr.a[i][j]);
         }
         return e.V;
      }
   };

   // [Features] aircore_in_step: the air-core coils' pull on the group's balls, read where the ball is in the step (Magnets::AircoreForce, the law of AddVelocityIncrement's
   // air-core branch), the coils' current held for the cycle. Per unit of Ball::forceScale (the ball's mass over the steel mass the magnets use), in the units fExt's held
   // increment is turned into (VPU/VPT per physics step -> m/s2): the same force as the held one at the same place.
   class AircorePullForce final : public GroupStep::BallForce
   {
   public:
      V3 At(const V3 &c, const double R, GroupStep::M3 *const slope) const override
      {
         static const double kUnits = (double)MS2TOVPUVPT2(1.0f) * PHYS_FACTOR * VS / PHYSICS_STEPTIME_S;   // (fExt's chain: the increment's units back to SI, 1 to float rounding)
         const double pos[3] = { c.x / U, c.y / U, c.z / U };
         double F[3], S[3][3];
         Magnets::AircoreForce(pos, R / U, F, slope != nullptr ? S : nullptr);
         if (slope != nullptr)
            for (int i = 0; i < 3; i++)
               for (int j = 0; j < 3; j++)
                  slope->a[i][j] = kUnits * S[i][j];
         return V3(F[0], F[1], F[2]) * kUnits;
      }
   };

   // reads piece 4 (ReadsDesign 2): item k's written result of the cycle's last Accept kept in kr for the next cycle's start, with the ball centres, the cycle and the settings' count;
   // none (no written result, a lone cycle): kr cleared. full: a moving part's surface stepped with its balls the whole cycle
   static void KeepRead(KeptRead &kr, const GroupStep::Group &g, const int k, const uint64_t cycleNo, const HitBall *const ballA, const bool full)
   {
      const GroupStep::Hit *const w = cycleNo != 0 ? g.WrittenPeek(k) : nullptr;
      if (w == nullptr)
      {
         kr.Clear();
         return;
      }
      kr.h.Set(*w);
      const GroupStep::Item &it = g.item[k];
      kr.c = g.ball[it.a].c;
      kr.c2 = it.b >= 0 ? g.ball[it.b].c : V3();
      kr.ballA = ballA;
      kr.cycle = cycleNo;
      kr.epoch = g_keptEpoch;
      kr.full = full;
   }

   // ring: the island has no cord (IslandOnRing). Returns false when a step of such an island could not be solved: nothing has been written, and the cycle is retaken on the old loop, the contact
   // system's own (GroupStepDesign 14.3; never stock, no hold). A cord island keeps its own rule (15.3) and returns true. So does an island with a part on the group step (a bat), which has no old
   // loop to go to: what is left of the cycle is lost, no energy can appear.
   static bool CordIsland(Cycle &cy, const ContactSystem::Islands::Island &isl, const bool ring = false)
   {
      static constexpr int kPartEnergyLines = 20;
      static GroupStep::Group g;
      static std::deque<SurfaceShape> shapes;
      shapes.clear();
      g.BeginUse();
      g.islandRing = ring;   // (VPX_PATCH_CHECK's KINDC line: the island kind)
      g.ImpClear();   // (test tooling: a use whose result was not kept leaves nothing)
      static std::map<int, std::string> impShapeNames, impPartNames;   // (test tooling: names of the shapes and parts with no Name() of their own, by index in this use)
      impShapeNames.clear();
      impPartNames.clear();
      // VPX_STEP_RULE / VPX_TOUCH_LOG (diagnostics, read once; nothing reads them for the physics): the balls, items and parts by name, so the cord's posts are named here too
      static const bool namesOn = []() { const char *const a = getenv("VPX_STEP_RULE"), *const b = getenv("VPX_TOUCH_LOG"); return (a != nullptr && *a) || (b != nullptr && *b); }();
      static std::deque<PullField> pulls;   // the magnet cell pulls, copied once per contact cycle (ReadsDesign 6); every group of the cycle points at the same copies
      static uint64_t pullsCycle = 0;
      if (cy.cycleNo == 0 || pullsCycle != cy.cycleNo)
      {
         pullsCycle = cy.cycleNo;
         pulls.clear();
         for (const Magnets::CellPull &cp : Magnets::CellPulls())
         {
            pulls.emplace_back();
            pulls.back().p = cp;
         }
      }
      for (PullField &pf : pulls)
         g.AddField(&pf);
      static const AircorePullForce aircorePull;
      if (ContactSystem::s_aircoreInStep && Magnets::Active())
         g.AddForce(&aircorePull);
      cy.cs->ToStep(g.set);   // the engine's step settings and floor, as a part alone gets them (GroupStep::EngineSettings)
      g.set.pair = cy.rpBall;   // every island, band or ring: one pair law (cy.rpBall holds the old loop's halved modulus, and the group halves it for a pair itself;
      g.set.pair.eMpa = cy.cs->ballEMpa;   // its rolling resistance is on the pair's radius, R / 2)
      g.set.pair.rollingMu = 0.5 * cy.cs->ballRollingResistance;
      const bool hasPart = IslandHasGroupPart(cy, isl);
      static std::vector<HitBall *> balls;
      balls.resize(isl.members.size());
      static std::vector<Body *> bodyOf;   // re-engage: each group ball's body (its surface items)
      bodyOf.assign(isl.members.size(), nullptr);
      g.Size((int)isl.members.size());
      std::vector<ContactSurfaceHost *> cords;
      static std::vector<ContactMovingPart *> parts;   // the moving parts on the group in this island
      parts.clear();
      static std::vector<const ContactMovingPart *> partsIn;
      PartsInSolve(cy, isl, partsIn);
      s_solveParts += partsIn.size();   // (PartsInSolve counters)
      s_solveIslands++;
      bool gSet = false;
      static std::vector<int> order;   // the island's members, held balls last (KickerDesign 1h): a pair with a held ball has it as its b, the body forces do not move (GroupStep::Ball::held)
      order.clear();
      for (const int i : isl.members)
         if (!cy.bodies[i].held)
            order.push_back(i);
      for (const int i : isl.members)
         if (cy.bodies[i].held)
            order.push_back(i);
      for (const int i : order)
      {
         Body &w = cy.bodies[i];
         if (!ring && g.nb >= CordBand::kMaxBalls)   // (the cord's own limit)
         {
            PLOGW << "Cord group: more than " << CordBand::kMaxBalls << " balls in one island: the others are left out this cycle";
            break;
         }
         if (!w.extTaken)   // the group gives every ball its gravity in its steps, wherever the ball is (a ball high on the cord has no floor in its contact)
            Sources::Begin(w, cy.dt, true);
         const int ib = g.nb++;
         balls[ib] = w.pb;
         bodyOf[ib] = &w;
         GroupStep::Ball &b = g.ball[ib];
         b.m = w.bs.m;
         b.R = w.bs.R;
         b.c = w.c;
         b.adds = ContactSurfaceHost::FinderAddsBind(w.pb, &b.adds);   // the inside check's rounding room: the additions to the ball's position since its query (0 unless stepped before in the cycle)
         b.finderQ = ContactSurfaceHost::FinderQOf(w.pb);   // each accepted position checked against the ball's energy bound (FinderAccepted: the fault test)
         b.key = w.pb;   // (local_hit build 4: a carried hit's ball, GroupStep::LhCarry)
         g.acceptedAt = &ContactSurfaceHost::FinderAccepted;
         b.v = w.v;
         b.w = w.w;   // (c, v, w: the ball's owned state, as loaded: one state, nothing to pick)
         if (cy.cs->ballGuessKept)   // (its last acceleration and spin's, the first guess: ball_guess_kept; off = BeginUse's zero, the straight-line guess)
         {
            g.GuessA(ib) = w.a;
            g.GuessAl(ib) = w.al;
         }
         b.fExt = w.dragged ? (w.extBaseVS * (1.0 / PHYSICS_STEPTIME_S)) * (-b.m) : V3();   // (a dragged ball: the hand holds it against gravity and the nudge, every ball's g.set.g)
         b.held = w.held;
         b.heldA = w.heldA;
         b.feedE = w.feedE;   // (the energy reach: -1 when not set)
         b.reachS = w.reachS;
         b.vTop = w.vTop;   // (energy skip test: -1 when not set)
         b.tbE = w.vTop >= 0.0 ? w.tbE : -1.0;   // (the far test's travel share: the cycle's travel bound inputs and the ball's lag; -1 when ReachEnergy did not set them)
         b.tbA = w.tbA;
         b.tbHv = w.tbHv;
         b.tbLag = GroupStep::Group::LhLag(w.pb);
         b.eTop = w.eTop;
         b.eGroup = w.eGroup;
         b.aOwn = w.vTop >= 0.0 ? w.gravAcc + w.magReach : -1.0;   // (energy skip test: its own bound's acceleration; -1 when ReachEnergy did not set it)
         if (w.held)
            b.w = V3();   // (spin zero)
         if (!gSet && w.extBaseVS.Length() > 0.0)
         {
            g.set.g = w.extBaseVS * (1.0 / PHYSICS_STEPTIME_S);   // gravity along the table's slope, and the nudge
            gSet = true;
         }
         Sources::EddyBrake(w);   // (the old loop's own: its rate and direction, held for the cycle as the coil's current is)
         b.brakeRate = w.eddyRate;
         b.brakeAxis = w.eddyDir;
         // a cells magnet's pull: a stored energy of the ball's place; on the body it is the same acceleration as AddVelocityIncrement's (m / the steel mass it uses)
         b.fieldScale = g.nf > 0 && w.pb->m_magnetic && !w.held && !w.dragged ? b.m / (7800.0 * 4.0 / 3.0 * M_PI * b.R * b.R * b.R * std::max(0.001f, w.pb->m_d.m_mass)) : 0.0;   // (a held ball: no fields)
         // [Features] aircore_in_step: an air-core coil's pull read at the step's midpoint (AircorePullForce), the same scale (a held ball: none; a ball whose magnets are off this cycle: none)
         b.forceScale = g.nbf > 0 && w.magnetsOn && !w.held ? b.m / (7800.0 * 4.0 / 3.0 * M_PI * b.R * b.R * b.R * std::max(0.001f, w.pb->m_d.m_mass)) : 0.0;
         if (w.magAcc > 0.0)   // what stays held for the cycle: the other balls' part, the magnets not on a field (nor, with aircore_in_step, the air-core coils): a drive
         {
            const float mp[3] = { (float)(w.c.x / U), (float)(w.c.y / U), (float)(w.c.z / U) };   // (the magnets' float interface, from the owned centre)
            // the other balls' part: a stored energy of place when the solve gave a form (pairform.h, 2026-11-03, added below), else held as before (the dipoles)
            const bool form = Magnets::HasPairForm(w.pb);
            float mdv[3] = { form ? 0.f : w.pb->m_magPair[0], form ? 0.f : w.pb->m_magPair[1], form ? 0.f : w.pb->m_magPair[2] };
            Magnets::AddVelocityIncrement(mp, w.pb->m_d.m_radius, w.pb->m_d.m_mass, mdv, true, ContactSystem::s_aircoreInStep);
            b.fExt = V3(mdv[0] * VS, mdv[1] * VS, mdv[2] * VS) * (b.m / PHYSICS_STEPTIME_S);
         }
         if (w.band != nullptr && std::find(cords.begin(), cords.end(), w.band) == cords.end())
            cords.push_back(w.band);
         if (w.e != nullptr)
            for (ContactSurfaceHost *const b : w.e->bandsMore)   // (each other band that holds it steps with this island)
               if (std::find(cords.begin(), cords.end(), b) == cords.end())
                  cords.push_back(b);
         if (w.e != nullptr)
            for (SurfaceContact &it : w.e->Rows())
            {
               if (ring && it.NoFaces(w.c))
               {
                  it.touching = false;
                  if (ContactMem *const m = w.e->MemFind(it.r, 0))   // (the ball's contact list, contact identity P1: no entry is the defaults already)
                  {
                     m->touching = false;
                     m->xi = V3();
                     m->sm = RubberContact::SlipMem();
                     m->ra = RubberContact::RollAngle();
                     m->reff = 0.0;
                  }
                  continue;
               }
               if (it.partOut)   // (island reach: a part out of this ball's reach is solved elsewhere)
                  continue;
               ContactMovingPart *const mp = it.r->MovingPart() != nullptr && it.r->MovingPart()->GroupPart() != nullptr ? it.r->MovingPart() : nullptr;
               if (mp != nullptr && std::find(partsIn.begin(), partsIn.end(), mp) == partsIn.end())
                  continue;
               const int surfaces = mp != nullptr ? mp->GroupSurfaces() : 1;
               if ((int)it.gsMore.size() < surfaces - 1)
                  it.gsMore.resize(surfaces - 1);
               for (int sf = 0; sf < surfaces; sf++)
               {
                  shapes.emplace_back();
                  SurfaceShape &sh = shapes.back();
                  sh.r = it.r;
                  sh.it = &it;
                  sh.bs = w.bs;
                  sh.rp = it.rp;
                  sh.layerM = it.hLayer;
                  sh.onlyBall = ib;
                  const ContactMem &km = w.e->MemOr(it.r, sf);   // (the ball's contact list, contact identity P1)
                  sh.heldReff = km.touching ? km.reff : 0.0;   // (every island holds a touching surface's radius from touch start: ring, part and cord islands)
                  sh.heldKb = mp != nullptr && km.touching ? km.kb : 0.0;
                  sh.heldKtb = mp != nullptr && km.touching ? km.ktb : 0.0;
                  if (hasPart && mp == nullptr && it.r->MovingPart() != nullptr)   // a part still on the old loop is a surface at its present pose in this cycle, its reaction left out, until it moves over (GroupStepDesign 3)
                  {
                     static const void *warned = nullptr;
                     if (warned != g_pplayer)
                     {
                        warned = g_pplayer;
                        const std::string msg = "Group step: a part on the group step and " + it.r->Name() + " share an island: " + it.r->Name() + " counts as a fixed surface in those cycles until it moves to the group step";
                        PLOGW << msg;
                        g_pplayer->m_liveUI->PushNotification(msg, 6000);
                     }
                  }
                  if (mp != nullptr)
                  {
                     sh.mp = mp;
                     sh.surface = sf;
                     if (const RubberParams *const law = mp->GroupLaw(sf, sh.layerM))
                        sh.rp = *law;
                     const auto at = std::find(parts.begin(), parts.end(), mp);
                     sh.part = (int)(at - parts.begin());
                     if (at == parts.end())
                     {
                        if (GroupStep::RestWatch *const rw = mp->Rest())   // the one restart of the rest rule: a ball touches the part this cycle, so its watch starts again from its pose now (GroupStep::RestWatch)
                           rw->Restart(mp->RestPose());
                        mp->CycleBegin();
                        parts.push_back(mp);
                        mp->GroupPart()->eOwnJ = mp->eOwnJ;   // (energy skip test: this cycle's only; -1 when ReachEnergy did not set it this cycle)
                        mp->eOwnJ = -1.0;
                        g.AddPart(mp->GroupPart());
                     }
                  }
                  g.AddShape(&sh);
               }
            }
      }
      // the magnets' ball-pair form: its terms on this group's balls. A pair with one ball outside the group: that ball held where it is now (its own island steps it)
      g.set.formReach = Magnets::PairFormReach();   // ([Magnets] pair_form_reach: the terms' curvature in the Jacobian)
      for (const Magnets::FormTerm &ft : Magnets::PairFormTerms())
      {
         int ia = -1, ib = -1;
         for (int k = 0; k < g.nb; k++)
         {
            if (balls[k] == ft.a) ia = k;
            if (ft.b != nullptr && balls[k] == ft.b) ib = k;
         }
         const HitBall *out = nullptr;
         if (ia < 0 && ib >= 0) { ia = ib; ib = -1; out = ft.a; }   // (a distance: either end may lead)
         else if (ia >= 0 && ib < 0 && ft.b != nullptr) out = ft.b;
         if (ia < 0)
            continue;
         PairForm::Term t = ft.t;
         t.a = ia;
         t.b = ib;
         if (out != nullptr)
         {
            V3 c = OwnC(out);   // (a partner outside the group: its owned centre)
            for (const Body &w : cy.bodies)
               if (w.pb == out) { c = w.c; break; }
            t.o[0] = c.x; t.o[1] = c.y; t.o[2] = c.z;
         }
         g.AddForm(t);
      }
      // which shapes are a ball's surface (SurfaceShape: a static surface or a part's) and which a cord's posts (rubbers on posts: GroupStepDesign 13). The surfaces come first, then each cord's
      // posts; a surface joined mid-step (re-engage) comes after them, so the kind is told by this flag, never by the shape's index
      static std::vector<char> surfShape;
      surfShape.assign((size_t)g.ns, 1);
      const auto isSurf = [&](const int s) { return s >= 0 && s < (int)surfShape.size() && surfShape[(size_t)s] != 0; };
      for (ContactSurfaceHost *const c : cords)
      {
         c->Cord()->fixed->found.clear();
         CordFollow(*c->Cord(), g.ball, balls.data(), g.nb);
         g.AddPart(c->Cord()->fixed.get());
         c->Cord()->fixed->plateRest.Reset();   // the same restart for the cord's plate (it joins the group here, not above): a ball touches it, its watch alone starts again when it is alone
         c->Cord()->fixed->plateIdle = false;
         const int impS0 = g.ns;   // (test tooling: the cord's shapes' names below)
         c->Cord()->fixed->AddPostShapes(g, c->Cord()->fixedTube);
         if (GroupStep::Group::ImpOn() || namesOn)   // test tooling (VPX_TEST_IMPULSES=1, VPX_STEP_RULE, VPX_TOUCH_LOG): the cord's posts and plate, and its own force on a ball, by its rubber's name
         {
            for (int s = impS0; s < g.ns; s++)
               impShapeNames[s] = c->Name() + (g.shape[s] == &c->Cord()->fixedTube ? std::string(".plate") : ".post" + std::to_string(s - impS0));
            impPartNames[g.np - 1] = c->Name() + ".cord";
         }
         c->CordBegin();
         c->m_cordStepped = true;
      }
      surfShape.resize((size_t)g.ns, 0);   // (the posts)
      g.Configure();
      // a coil's current changed since the last cycle: what the balls' places store changed with it, with nothing moved. That is the coil's work, a drive. Once per ball per physics step (a split cycle comes back here)
      for (const PullField &pf : pulls)
         if (pf.p.amps != pf.p.ampsBefore)
         {
            std::unordered_map<const HitBall *, long long> &booked = g_coilBooked;
            const long long stepNo = Magnets::StepNumber();
            for (int i = 0; i < g.nb; i++)
            {
               const GroupStep::Ball &b = g.ball[i];
               if (b.fieldScale == 0.0)
                  continue;
               long long &last = booked[balls[i]];
               if (last == stepNo)
                  continue;
               last = stepNo;
               for (const PullField &q : pulls)
                  g.books.coilJ += b.fieldScale * (q.At(q.p.amps, b.c, b.R, nullptr, nullptr) - q.At(q.p.ampsBefore, b.c, b.R, nullptr, nullptr));
            }
            break;
         }
      // a ball found inside a band's cord (Label: no drive stored that overlap, no zero: the cord pushes): rule 8, one WARN per band per table start, every one counted
      for (ContactSurfaceHost *const c : cords)
      {
         c->Cord()->fixed->RestorePostItems(g);
         for (const std::pair<int, double> &f : c->Cord()->fixed->found)
         {
            g_qe.foundInside++;
            FoundInside(balls[f.first], "band " + c->Name(), f.second);
         }
         c->Cord()->fixed->found.clear();
      }
      // what a touch keeps between cycles: the shear spring's stretch
      for (int k = 0; k < g.ni; k++)
      {
         GroupStep::Item &it = g.item[k];
         if (it.b >= 0 || !isSurf(it.s))
            continue;
         const SurfaceShape *const sh = static_cast<const SurfaceShape *>((const GroupStep::Shape *)g.shape[it.s]);
         const SurfaceState &kept = sh->it->Surf(sh->surface);
         const ContactMem &km = bodyOf[it.a]->e->MemOr(sh->it->r, sh->surface);   // (the touch's friction memory: the ball's contact list, contact identity P1)
         const GroupStep::V3 &cNow = g.ball[it.a].c;
         const int keptWhy = KeptWhy(kept.kr, cy.cycleNo, balls[it.a], cNow, sh->mp == nullptr, sh->mp != nullptr);   // reads piece 4 (ReadsDesign 2): the last cycle's read, if it stands
         if (keptWhy >= 0)
            GroupStep::readStats.inv[keptWhy]++;
         thread_local GroupStep::Hit keptNow;   // (the kept read with this cycle's held values, as a read now takes them)
         if (keptWhy < 0)
         {
            keptNow = *kept.kr.h;
            sh->Held(keptNow, g.ball[it.a].R);
         }
         GroupStep::CompactRec *held = nullptr;   // step 3a piece 3: the row's held record (compact_contact, a fixed surface, a slide mesh: brief_heldC, a hinge's wire shape: brief_wireB), ended by a settings reload or the ball placed
         if (g.set.compactContact && (sh->mp == nullptr || sh->HeldSlide()))
         {
            KeptHeld &kh = const_cast<SurfaceState &>(kept).held;
            if (kh.r == nullptr)
               kh.r.Reset(new GroupStep::CompactRec());
            else if (kh.epoch != g_keptEpoch || std::find(g_placed.begin(), g_placed.end(), balls[it.a]) != g_placed.end())
               kh.r->on = false;
            kh.epoch = g_keptEpoch;
            held = kh.r;
         }
         // kept gap (StepListDesign 8.3, s8b): a surface's kept g0, c0 (its own frame) and kept pieces from the last cycle's end while they stand: no settings reload since, kept
         // through the last cycle and the ball's static faces the same (a placed ball, or a part the script moved, needs no test: the move lowers each bound by |c - c0| in the
         // surface's frame); else none (every piece measured when needed). Given before SetShapeItem, whose touch test takes the bound first (OpenByBound). The pieces: the
         // surface's own record, bound to the item (no copy), cleared in place when they do not stand
         KeptGap &kg = const_cast<SurfaceState &>(kept).keptGap;
         const bool stands = kg.epoch == g_keptEpoch && cy.cycleNo != 0 && kg.cycle + 1 == cy.cycleNo && ContactSurfaceHost::FinderSame(balls[it.a]);
         if (stands && kg.on)
         {
            it.gapHas = true;
            it.gapG0 = kg.g0;
            it.gapC0 = kg.c0;
            it.gapR0 = kg.R0;
         }
         if (kg.pk == nullptr)
            kg.pk.Reset(new RubberContact::PieceKeep());
         else if (!stands)
            kg.ClearPieces();
         it.pk = kg.pk;
         // B1 (StepListDesign 15): the touch check's end entries of the last cycle's last Accept (a fixed surface): this first step's entries while the kept read stands (keptWhy:
         // the same centre bit for bit, the same faces, the last cycle)
         const KeptRead &ke = kept.endKept;
         if (ke.h != nullptr)
         {
            if (keptWhy < 0 && sh->mp == nullptr && ke.cycle == kept.kr.cycle && ke.c.x == cNow.x && ke.c.y == cNow.y && ke.c.z == cNow.z)
               it.ek = ke.h;
            else
               GroupStep::pieceStats.endKeep[3]++;
         }
         g.SetShapeItem(k, km.xi, km.ra, keptWhy < 0 ? &keptNow : nullptr, held, km.touching ? &km.sm : nullptr);
         it.lasting = it.touching && km.touching && km.lasting;   // (lasting_rule: kept with the stretch)
         if (km.touching)   // (contact identity 2b-1: the static surface's contacts, the ball's list's; none while not touching)
            it.cl = km.cl;
         else
            it.cl.clear();
      }
      // each group ball pair's record (ReadsDesign 6): an island edge's from the cycle's pairs (cy.pairRec, found once at the seeds or made in the cycle); a pair that is no edge has none
      // at the cycle start (every record of two bodies is a seed, so an edge of their island), only one this group makes (pairNew)
      const int pnb = g.nb;
      static std::vector<int> ballOfBody, pairEntry, pairNew;
      ballOfBody.assign(cy.bodies.size(), -1);
      for (int ib = 0; ib < pnb; ib++)
         ballOfBody[(size_t)(bodyOf[ib] - cy.bodies.data())] = ib;
      pairEntry.assign((size_t)pnb * pnb, -1);
      pairNew.assign((size_t)pnb * pnb, -1);
      const auto pairKey = [pnb](const int a, const int b) { return (size_t)std::min(a, b) * (size_t)pnb + (size_t)std::max(a, b); };
      for (size_t k = 0; k < isl.edges.size(); k++)
      {
         const int a = ballOfBody[(size_t)isl.edges[k].first], b = ballOfBody[(size_t)isl.edges[k].second];
         if (a >= 0 && b >= 0)
            pairEntry[pairKey(a, b)] = isl.edgeIdx[k];
      }
      const auto pairRecOf = [&](const int a, const int b) -> int {
         const size_t key = pairKey(a, b);
         return pairEntry[key] >= 0 ? cy.pairRec[(size_t)pairEntry[key]] : pairNew[key]; };
      for (int k = 0; k < g.ni; k++)   // ... and a ball pair's kept read
         if (g.item[k].b >= 0)
            if (const int rec = pairRecOf(g.item[k].a, g.item[k].b); rec >= 0)
            {
               // reads piece 4 (ReadsDesign 2): the pair's kept read, if it stands (both balls, same order), is the step's start read (Configure read it already)
               const GroupStep::Item &pi = g.item[k];
               const KeptRead &kr = PairMem(rec).kr;
               int why = KeptWhy(kr, cy.cycleNo, balls[pi.a], g.ball[pi.a].c, false, false);
               if (why < 0 && kr.ballA != balls[pi.a])
                  why = GroupStep::ReadStats::kInvBall;
               if (why < 0 && (std::find(g_placed.begin(), g_placed.end(), balls[pi.b]) != g_placed.end()))
                  why = GroupStep::ReadStats::kInvPlaced;
               if (why < 0 && !(kr.c2.x == g.ball[pi.b].c.x && kr.c2.y == g.ball[pi.b].c.y && kr.c2.z == g.ball[pi.b].c.z))
                  why = GroupStep::ReadStats::kInvCentre;
               if (why >= 0)
                  GroupStep::readStats.inv[why]++;
               else
                  g.SeedStart(k, *kr.h);
            }
      static std::vector<V3> v0, vStep;
      v0.resize(g.nb);
      vStep.resize(g.nb);
      for (int i = 0; i < g.nb; i++)
         v0[i] = g.ball[i].v;
      // ring_model: a touch's hit event at the step it starts in, by the old loop's rule (a hit shorter than a cycle fires too); a ball pair keeps its stretch and fires its hit (14.8). The events wait for
      // the cycle's end (a failed step: those of the part of the cycle that was stepped).
      static std::vector<char> hitOn;
      hitOn.resize(g.ni);
      static std::vector<PartHit> ringParts;
      static std::vector<BallHit> ringPairs;
      ringParts.clear();
      ringPairs.clear();
      static std::vector<char> pairTouched;   // (the band-island pair counter: a ball pair touching at the cycle's start or at any step's end)
      pairTouched.assign(g.ni, 0);
      vStep = v0;   // every island, band or ring: a ball pair's kept stretch and its hit event; a part's hit event
      for (int k = 0; k < g.ni; k++)
      {
         GroupStep::Item &it = g.item[k];
         if (it.b < 0)
            hitOn[k] = isSurf(it.s) && (static_cast<const SurfaceShape *>(g.shape[it.s])->mp != nullptr ? it.touching : static_cast<const SurfaceShape *>(g.shape[it.s])->it->touching);
         else
         {
            const int rec = pairRecOf(it.a, it.b);
            const ContactMem *const ps = rec >= 0 ? &PairMem(rec) : nullptr;
            hitOn[k] = ps != nullptr && ps->touching;
            pairTouched[k] = it.touching ? 1 : 0;
            if (hitOn[k] && it.touching)
            {
               it.xi = ps->xi;
               it.sm = ps->sm;
               it.ra = ps->ra;
               it.lasting = ps->lasting;   // (lasting_rule: kept with the stretch)
            }
         }
      }
      const auto ringStep = [&]() {
         for (int k = 0; k < g.ni; k++)
         {
            const GroupStep::Item &gi = g.item[k];
            if (gi.b >= 0 && gi.touching)
               pairTouched[k] = 1;
            if (!ring && gi.b < 0 && (!isSurf(gi.s) || static_cast<const SurfaceShape *>(g.shape[gi.s])->mp == nullptr))   // (a cord island: its static touches' events at the cycle's end, below)
               continue;
            if (gi.touching && gi.b < 0 && isSurf(gi.s))
               const_cast<SurfaceContact *>(static_cast<const SurfaceShape *>(g.shape[gi.s])->it)->cycleTouched = true;   // (one entry per ball counters)
            if (gi.touching == hitOn[k])
               continue;
            hitOn[k] = gi.touching;
            if (!gi.touching)
               continue;
            if (gi.b >= 0)
            {
               const V3 d = g.ball[gi.a].c - g.ball[gi.b].c;
               const double dist = d.Length();
               const double closing = dist > 1e-12 ? -(vStep[gi.a] - vStep[gi.b]).Dot(d / dist) : 0.0;
               if (closing / VS > 0.25)   // as the stock collision: only impacts, not resting contact, reach the script
                  ringPairs.push_back({ balls[gi.a], balls[gi.b], (float)(closing / VS) });
            }
            else if (isSurf(gi.s))
            {
               const SurfaceShape *const sh = static_cast<const SurfaceShape *>(g.shape[gi.s]);
               GroupStep::Hit hq;
               const GroupStep::Hit *hw = g.Written(k, GroupStep::ReadStats::kRing);   // reads piece 1 (ReadsDesign 4): the last Accept's written result, probed only with none
               if (hw == nullptr)
               {
                  sh->Probe(g.ball[gi.a].c, g.ball[gi.a].R, hq, false);
                  hw = &hq;
               }
               const GroupStep::Hit &hp = *hw;
               if (sh->mp != nullptr)   // what its Hit is, the part decides; a touch that starts again within the release gap is the same touch
               {
                  SurfaceContact &sc = *const_cast<SurfaceContact *>(sh->it);
                  if (!sc.partTouching)
                  {
                     sc.partTouching = true;
                     int ballId = -1;   // (the ball's own id, Ball::m_id)
                     if (balls[gi.a]->m_pBall != nullptr)
                        balls[gi.a]->m_pBall->get_ID(&ballId);
                     sh->mp->TouchBegan(sh->surface, gi.a, ballId, -(vStep[gi.a] - g.SurfaceSpeed(*sh, hp)).Dot(hp.n), hp.n);
                  }
                  continue;
               }
               const float vn = (float)(-vStep[gi.a].Dot(hp.n) / VS);
               const HitObject *const ho = sh->r->HitEventObject();
               if ((vn >= cy.hitFloor || (ho != nullptr && ho->m_fe && vn >= ho->m_threshold)) && sh->r->HitEventWanted(hp.n))
                  ringParts.push_back({ sh->r, balls[gi.a], vn, Vertex3Ds((float)hp.n.x, (float)hp.n.y, (float)hp.n.z) });
            }
         }
         for (int i = 0; i < g.nb; i++)
            vStep[i] = g.ball[i].v;
      };
      // The energy check (ReadsDesign 5): what the contacts hold by the group's own law (Item: Energy + ShearE + RollE, as Group::Energy sums them), per touching item: at the
      // start from its start read (the kept read SetShapeItem took, probed with none), at the end from the last Accept's written result (probed with none). A ball's rows: the
      // static rows only (a part's items are in its squashJ, a cord's posts and plate in its heldJ: nothing counts twice); a ball pair's item half to each ball
      static std::vector<double> itemJ, itemD;   // per item: what it holds (J) and its depth (m); 0 when not touching or not counted here
      const auto checkItems = [&](const bool start) {
         itemJ.assign((size_t)g.ni, 0.0);
         itemD.assign((size_t)g.ni, 0.0);
         for (int k = 0; k < g.ni; k++)
         {
            const GroupStep::Item &gi = g.item[k];
            if (!gi.touching || (gi.b < 0 && (!isSurf(gi.s) || static_cast<const SurfaceShape *>(g.shape[gi.s])->mp != nullptr)))
               continue;
            itemJ[(size_t)k] = start ? g.ItemStartJ(k, GroupStep::ReadStats::kHolds, &itemD[(size_t)k]) : g.ItemHeldJ(k, &itemD[(size_t)k]);
         }
      };
      // what a ball's row holds: the sum over its items (a static row is one shape, so one item), its depth the largest of theirs; 0 for a row that is no item (no faces, part out)
      const auto rowHolds = [&](const SurfaceContact &it, double &depth) {
         double v = 0.0;
         depth = 0.0;
         for (int k = 0; k < g.ni; k++)
            if (g.item[k].b < 0 && isSurf(g.item[k].s) && static_cast<const SurfaceShape *>(g.shape[g.item[k].s])->it == &it)
            {
               v += itemJ[(size_t)k];
               depth = std::max(depth, itemD[(size_t)k]);
            }
         return v;
      };
      // the check's start, every ball of the group: what its contacts hold now against what they held at the last cycle's end
      {
         const V3 grav = CheckGravity();
         checkItems(true);
         for (int ib = 0; ib < g.nb; ib++)
         {
            Body &w = *bodyOf[ib];
            if (TraceBallOn())   // VPX_TRACE_BALL (off by default)
            {
               int island = -1;
               for (size_t k = 0; k < cy.islands.count && island < 0; k++)
                  if (&cy.islands.list[k] == &isl)
                     island = (int)k;
               ContactTraceBall("EnergyCheckStart", w.pb, true, island);
            }
            double held = 0.0, worst = 0.0, depth0 = 0.0, depth1 = 0.0, heldEnd = 0.0;
            const SurfaceContact *where = nullptr;
            if (w.e != nullptr)
               for (const SurfaceContact &it : w.e->Rows())
               {
                  double d = 0.0;
                  held += rowHolds(it, d);
                  heldEnd += std::max(it.endHeld, 0.0);
                  const double was = it.endHeld >= 0.0 ? it.endDepth : 0.0;
                  if (d - was > worst)
                  {
                     worst = d - was;
                     where = &it;
                     depth0 = was;
                     depth1 = d;
                  }
               }
            w.eStart = (w.held ? 0.0 : BodyMotion(w, grav)) + held;   // (a held ball's motion and height are the kicker's: KickerDesign 1h)
            w.eScale = (w.held ? 0.0 : 0.5 * w.bs.m * w.v.Dot(w.v) + 0.5 * w.bs.Inertia() * w.w.Dot(w.w)) + held;
            if (w.e != nullptr)
            {
               const double rise = held - heldEnd;
               const bool first = where != nullptr && where->endHeld < 0.0;
               if (rise > std::max(1e-3, 0.01 * w.eScale))
                  EnergyRaise(!first ? "between cycles" : "at first sight", w.pb, where != nullptr ? where->r->Name() : std::string("?"), depth0, depth1, rise);
            }
         }
         for (int k = 0; k < g.ni; k++)   // what the ball pairs hold, half to each ball
            if (g.item[k].b >= 0 && g.item[k].touching)
            {
               Body &A = *bodyOf[g.item[k].a], &B = *bodyOf[g.item[k].b];
               const double held = itemJ[(size_t)k];
               A.eStart += 0.5 * held;
               B.eStart += 0.5 * held;
               A.eScale += 0.5 * held;
               B.eScale += 0.5 * held;
               const int rec = pairRecOf(g.item[k].a, g.item[k].b);
               const double rise = held - (rec >= 0 ? PairMem(rec).endHeld : 0.0);
               if (rise > std::max(1e-3, 0.01 * (A.eScale + B.eScale)))
                  EnergyRaise("between cycles", A.pb, "ball pair", rec >= 0 ? std::max(PairMem(rec).endDepth, 0.0) : 0.0, itemD[(size_t)k], rise);
            }
      }
      // VPX_CORD_TRACE=<file>: per cycle the group's energy at its start and end, and what happened to the ball on the cord
      static FILE *const cordTrace = []() -> FILE * {
         const char *const e = getenv("VPX_CORD_TRACE");
         FILE *const f = e != nullptr ? fopen(e, "w") : nullptr;
         if (f != nullptr)
            fprintf(f, "t_ms,dt_us,nb,np,E_start_mJ,E_end_mJ,loss_uJ,drive_uJ,book_uJ,x_U,y_U,z_U,vx,vy,vz,wx,wy,wz,on_cord,gap_mm,L_normal,items\n");
         return f;
      }();
      const double traceE0 = cordTrace != nullptr ? g.Energy() : 0.0;
      GroupStep::CycleBook book(g);
      double done = 0.0;
      // for a test run (VPX_CORD_ENERGY): the group's own books over the cycle, stored energy included, told at each new largest rise
      static const bool cordEnergy = std::getenv("VPX_CORD_ENERGY") != nullptr;
      const bool cordEnergyOn = cordEnergy && !cords.empty();
      const double cordE0 = cordEnergyOn ? g.Energy() : 0.0;
      // a part's books (always on, rule 8): the group's energy across the cycle against what its drives did and its losses took
      const double partE0 = hasPart ? [&]() {
         double e = g.Energy(true, GroupStep::ReadStats::kPartEnergy);   // (reads piece 4: each touching item's kept read SetShapeItem took, probed with none)
         for (int p = 0; p < g.np; p++)
            e -= g.part[p]->PendingNetJ();   // an impact taken at CycleBegin (a driven stop's touch) is in Energy() and in this cycle's books: start before it (as GroupStep::CycleBook)
         return e;
      }() : 0.0;
      const double hFix = GroupStep::GroupFixedStepS();
      // the group's moving parts and cords by name
      const auto groupParts = [&]() {
         std::vector<std::string> names;
         for (const ContactMovingPart *const mp : parts)
            for (int s = 0; s < g.ns; s++)
               if (isSurf(s) && static_cast<const SurfaceShape *>(g.shape[s])->mp == mp)
               {
                  names.push_back(static_cast<const SurfaceShape *>(g.shape[s])->r->Name());
                  break;
               }
         for (ContactSurfaceHost *const c : cords)
            names.push_back(c->Name());
         return names;
      };
      // the energy-step and halved lines' shared pieces: the group's parts by name and its balls (position U, speed m/s); the contacts touching (surface/piece, depth)
      const auto groupNote = [&](std::string &msg, const std::vector<std::string> &names) {
         char s[160];
         msg += ", parts [";
         for (size_t a = 0; a < names.size(); a++)
            msg += (a > 0 ? ", " : "") + names[a];
         msg += "], balls " + std::to_string(g.nb);
         for (int i = 0; i < g.nb; i++)
         {
            snprintf(s, sizeof s, " (%.2f, %.2f, %.2f U, %.3f m/s)", g.ball[i].c.x / U, g.ball[i].c.y / U, g.ball[i].c.z / U, g.ball[i].v.Length());
            msg += s;
         }
      };
      const auto touchNote = [&](std::string &msg) {
         char s[260];
         msg += ", touching";
         for (int k = 0; k < g.ni; k++)
            if (g.item[k].touching)
            {
               GroupStep::Hit hp;
               if (g.item[k].b >= 0)
                  snprintf(s, sizeof s, " [c%d ball %d on ball %d]", k, g.item[k].a, g.item[k].b);
               else
               {
                  g.ProbeItem(k, hp);
                  const SurfaceShape *const sh = isSurf(g.item[k].s) ? static_cast<const SurfaceShape *>(g.shape[g.item[k].s]) : nullptr;
                  snprintf(s, sizeof s, " [c%d s%d ball %d %s/%d depth %.1f um]", k, g.item[k].s, g.item[k].a, sh != nullptr ? sh->r->Name().c_str() : "post", sh != nullptr ? sh->surface : 0, hp.delta * 1e6);
               }
               msg += s;
            }
      };
      // Rule 8: each energy step with a moving part in the group: which parts, where, when, how long and why (why: GroupStep::Group's letters, each attempt of the step). The lines are capped per table start; the totals go at the table's end (ReleaseHost)
      long esSeen = g.books.energySteps, esBounces = g.books.energyBounces, esFree = g.books.energyFree;
      double esDone = 0.0;
      // Rule 8 diagnostic (always on, log only, capped: GroupStep::Group::LogHalved): each step with a halved attempt, the group's parts, balls and contacts at the step's end and each
      // failed attempt's why and per-round moves. Called before partEnergy moves esDone (the step's start)
      const auto halvedNote = [&]() {
         g.LogHalved([&](std::string &msg) {
            char s[160];
            snprintf(s, sizeof s, " t=%u ms + %.1f us, step %.3f us", g_pplayer->m_time_msec, esDone * 1e6, (done - esDone) * 1e6);
            msg += s;
            groupNote(msg, groupParts());
            touchNote(msg);
         });
      };
      const auto partEnergy = [&]() {
         const double hTaken = done - esDone;
         esDone = done;
         if (!hasPart || g.books.energySteps == esSeen)
            return;
         const char *const how = g.books.energyFree > esFree ? "moved with no path" : g.books.energyBounces > esBounces ? "speeds turned back" : "move closed on energy";
         esSeen = g.books.energySteps;
         esBounces = g.books.energyBounces;
         esFree = g.books.energyFree;
         const std::vector<std::string> names = groupParts();
         for (const std::string &n : names)
            g_partEnergy[n]++;
         // rule 8: a tripped net shows on the playfield; every energy step, not once per table start (user, 2026-11-11: a break, to be seen each time it happens, for now)
         if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
         {
            std::string note = "Energy step (a fault): parts [";
            for (size_t a = 0; a < names.size(); a++)
               note += (a > 0 ? ", " : "") + names[a];
            note += "] at " + std::to_string(g_pplayer->m_time_msec) + " ms: " + how + " (see vpinball.log, 'Group step: energy step')";
            g_pplayer->m_liveUI->PushNotification(note, 6000);
         }
         if (g_partEnergyLines >= kPartEnergyLines)
            return;
         g_partEnergyLines++;
         char s[260];
         std::string msg = "Group step: energy step";
         groupNote(msg, names);
         snprintf(s, sizeof s, ", t=%u ms + %.1f us, step %.3f us, %s, why", g_pplayer->m_time_msec, (done - hTaken) * 1e6, hTaken * 1e6, how);
         msg += s;
         g.AppendHalveNotes(msg, false);
         snprintf(s, sizeof s, " last %c", g.failWhy);
         msg += s;
         touchNote(msg);
         for (ContactMovingPart *const mp : parts)
         {
            msg += "; " + mp->StateNote();
            // each failed attempt's last round, as the part kept it (the halvings above, in order)
            if (GroupStep::Part *const gp = mp->GroupPart())
               for (int a = 0; a < g.nHalveDiag; a++)
               {
                  const std::string note = gp->FailNote(a);
                  if (!note.empty())
                  {
                     snprintf(s, sizeof s, " [%.3g us: ", g.halveDiag[a].h * 1e6);
                     msg += s + note + "]";
                  }
               }
         }
         msg += ". A net, not expected to fire: keep vpinball.log and report it";
         if (g_partEnergyLines == kPartEnergyLines)
            msg += " (no more of these lines this table start: the totals come at its end)";
         PLOGW << msg;
         // VPX_GROUP_HISTORY_TRACE=1: the accepted steps before the run's first energy step (the last ones marked ENERGY-STEP are its own tries, maybe undone)
         static bool historyDumped = false;
         if (GroupStep::Group::HistoryTraceOn() && !historyDumped)
         {
            historyDumped = true;
            PLOGW << "Group step: history, the last " << std::min<long>(g.historyN, GroupStep::Group::kHistory) << " accepted steps before the run's first energy step (energies uJ):\n" << g.HistoryDump();
         }
         // the state the energy step saved at the step's start, full precision, for an exact replay (balls in m, m/s, rad/s; contacts: their springs; parts: their own)
         snprintf(s, sizeof s, "Group step: energy step start state, t=%u ms + %.17g s, h %.17g s", g_pplayer->m_time_msec, done - hTaken, hTaken);
         msg = s + g.StartNote();
         for (size_t p = 0; p < parts.size(); p++)   // in the order of the names above
            if (GroupStep::Part *const gp = parts[p]->GroupPart())
               msg += " [part " + (p < names.size() ? names[p] : std::to_string(p)) + " " + gp->StartNote() + "]";
         PLOGW << msg;
         if (!g.failRoundBuf.empty())   // VPX_GROUP_ROUND_TRACE=1: the rounds of the step's first failed attempt
            PLOGW << "Group step: energy step, first failed attempt's rounds:\n" << g.failRoundBuf;
         // VPX_GROUP_CONTACT_TRACE=1: the first failed attempt's rounds, contact by contact and part by part, for the first kContactTraceSteps energy steps of the run; the contacts named first
         if (!g.failContactBuf.empty() && GroupStep::Group::ContactTraceLeft() > 0)
         {
            const int left = --GroupStep::Group::ContactTraceLeft();
            msg = "Group step: contact trace, t=" + std::to_string(g_pplayer->m_time_msec) + " ms, first failed attempt's rounds (" + std::to_string(left) + " more steps to print). Contacts:";
            for (int k = 0; k < g.ni; k++)
            {
               const GroupStep::Item &it = g.item[k];
               if (it.b >= 0)
                  snprintf(s, sizeof s, " [c%d ball %d on ball %d]", k, it.a, it.b);
               else
               {
                  const SurfaceShape *const sh = isSurf(it.s) ? static_cast<const SurfaceShape *>(g.shape[it.s]) : nullptr;
                  snprintf(s, sizeof s, " [c%d ball %d on s%d %s/%d part p%d]", k, it.a, it.s, sh != nullptr ? sh->r->Name().c_str() : "post", sh != nullptr ? sh->surface : 0, g.shape[it.s]->part);
               }
               msg += s;
            }
            PLOGW << msg << "\n" << g.failContactBuf;
            g.failContactBuf.clear();
         }
      };
      // VPX_GROUP_STATS=<file> (a diagnostic, read once): the group step's totals over the run, rewritten every 200 ms of table time: cycles, time per cycle, steps, solve rounds, halvings,
      // energy steps, failed cycles (the behaviour check's step statistics)
      static const char *const statsPath = []() -> const char * { const char *const e = getenv("VPX_GROUP_STATS"); return e != nullptr && *e ? e : nullptr; }();
      const uint64_t statsT0 = statsPath != nullptr ? usec() : 0;
      if (!g.jacWinBuf.empty())   // VPX_GROUP_JAC_WINDOW: the last cycle's converged solves' rounds
      {
         PLOGI << "Group step: Jacobian window:\n" << g.jacWinBuf;
         g.jacWinBuf.clear();
      }
      g.pfMs = g_pplayer->m_time_msec;   // (patch_friction's counter log)
      if (GroupStep::Group::HistoryTraceOn())   // (diagnostics: the history's step times)
      {
         static long cycles = 0;
         g.histMs = g_pplayer->m_time_msec;
         g.histClock = done;
         g.histCycle = ++cycles;
      }
      // VPX_STEP_RULE=<file> (a diagnostic, read once; off: nothing changes): one row per step: what ChooseStep's rule was (StepDiag), its h and the h after ringCap, the solve rounds and the wall time of the step before
      static FILE *const ruleF = []() -> FILE * {
         const char *const e = getenv("VPX_STEP_RULE");
         FILE *const o = e != nullptr && *e ? fopen(e, "w") : nullptr;
         if (o != nullptr)
            fprintf(o, "t_ms,done_us,h_us,hcap_us,rule,partRule,item,itemPart,touching,b,delta_um,dDot,omN,prevRounds,prevUs,envSolves,envIters,capsules,envHits,envMisses,envUs,unsteady,unsteadyVal,unsteadyLim,missProbe,missEnd,missMid,missStart,missRate,missAngle,missEnergy,lasting,eVib_J,eUnload_J,oldItem,oldH_us,ballName,itemName,partName\n");
         return o;
      }();
      // (VPX_STEP_RULE, VPX_TOUCH_LOG) names: a ball by the driver's name ("g<i>" for one the driver did not make); an item by its surface's name and surface number
      // (a cord's post or plate by its rubber's name), a ball pair by the partner ball's; a part by its first surface's name (a cord: "<rubber>.cord"); "-" for none
      const auto ballNm = [&](const int ib) -> std::string {
         if (ib < 0 || ib >= g.nb)
            return "-";
         const char *const n = TestDriver::BallName(balls[ib]);
         return n != nullptr ? std::string(n) : "g" + std::to_string(ib);
      };
      const auto partNm = [&](const int p) -> std::string {
         if (p < 0)
            return "-";
         for (int s = 0; s < g.ns; s++)
            if (g.shape[s]->part == p && isSurf(s))
               return static_cast<const SurfaceShape *>(g.shape[s])->r->Name();
         const auto f = impPartNames.find(p);
         return f != impPartNames.end() ? f->second : "part" + std::to_string(p);
      };
      const auto itemNm = [&](const int k) -> std::string {
         const GroupStep::Item &it = g.item[k];
         if (it.b >= 0)
            return ballNm(it.b);
         if (isSurf(it.s))
         {
            const SurfaceShape *const sh = static_cast<const SurfaceShape *>(g.shape[it.s]);
            return sh->r->Name() + "/" + std::to_string(sh->surface);
         }
         const auto f = impShapeNames.find(it.s);
         return f != impShapeNames.end() ? f->second : "shape" + std::to_string(it.s);
      };
      // VPX_TOUCH_LOG=<csv> (a diagnostic, read once; off: nothing changes, nothing reads it for the physics): one row per accepted group step per closed contact (depth > 0 from a
      // probe at the step's end): the step's index in the group-cycle, the ball, item and part by name, the kind (static / part / ball), depth, closing speed (the normal rate,
      // + closing: -(v_ball - v_other) . n, v_other the partner ball's or the surface point's own speed from the part's rates), the touching and lasting flags, and the law's elastic F(depth)
      static FILE *const touchF = []() -> FILE * {
         const char *const e = getenv("VPX_TOUCH_LOG");
         FILE *const o = e != nullptr && *e ? fopen(e, "w") : nullptr;
         if (o != nullptr)
            fprintf(o, "t_ms,done_us,step,ballName,itemName,partName,kind,depth_um,closing_ms,touching,lasting,force_N\n");
         return o;
      }();
      int touchStep = 0;
      const auto touchLog = [&]() {
         touchStep++;
         for (int k = 0; k < g.ni; k++)
         {
            const GroupStep::Item &it = g.item[k];
            GroupStep::Hit hp;
            g.ProbeItem(k, hp);
            if (!(hp.delta > 0.0))
               continue;
            V3 vo;
            int part = -1;
            if (it.b >= 0)
               vo = g.ball[it.b].v;
            else
            {
               part = g.shape[it.s]->part;
               for (int j = 0; j < hp.nc; j++)
                  vo = vo + hp.c[j].V() * g.part[part]->Coord(hp.c[j].coord).rate;
            }
            const double closing = -(g.ball[it.a].v - vo).Dot(hp.n);
            fprintf(touchF, "%u,%.3f,%d,%s,%s,%s,%s,%.4f,%.5f,%d,%d,%.6g\n", g_pplayer->m_time_msec, done * 1e6, touchStep, ballNm(it.a).c_str(), itemNm(k).c_str(), partNm(part).c_str(),
                    it.b >= 0 ? "ball" : part >= 0 ? "part" : "static", hp.delta * 1e6, closing, (int)it.touching, (int)it.lasting, it.touching ? it.F(hp.delta) : 0.0);
         }
      };
      long ruleRounds = g.books.rounds;
      auto ruleT = std::chrono::steady_clock::now();
      const auto ruleCap = [&](const double h) {
         const double hc = hFix > 0.0 ? std::min(hFix, cy.dt - done) : h;
         if (ruleF != nullptr)
         {
            const auto now = std::chrono::steady_clock::now();
            const GroupStep::Group::StepDiag &dg = g.diag;
            const bool hasItem = dg.rule != 8 && dg.item >= 0 && dg.item < g.ni;
            const GroupStep::EnvStats es = GroupStep::envStats;   // (the massless parts' solves since the last row: the step before and this choice)
            GroupStep::envStats = GroupStep::EnvStats();
            fprintf(ruleF, "%u,%.3f,%.4f,%.4f,%d,%d,%d,%d,%d,%d,%.4f,%.5f,%.1f,%ld,%.1f,%ld,%ld,%ld,%ld,%ld,%.1f,%d,%.6g,%.6g,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%d,%.6g,%.6g,%d,%.4f,%s,%s,%s\n", g_pplayer->m_time_msec, done * 1e6, h * 1e6, hc * 1e6, dg.rule, dg.partRule, dg.item,
                    hasItem && g.item[dg.item].b < 0 ? g.shape[g.item[dg.item].s]->part : -9, hasItem ? (int)g.item[dg.item].touching : -1, hasItem ? g.item[dg.item].b : -9, dg.delta * 1e6, dg.dDot, dg.omN,
                    g.books.rounds - ruleRounds, std::chrono::duration<double, std::micro>(now - ruleT).count(), es.solves, es.iters, es.capsules, es.hits, es.misses, es.us, dg.unsteady, dg.unsteadyVal, dg.unsteadyLim,
                    es.missBy[0], es.missBy[1], es.missBy[2], es.missBy[3], es.missBy[4], es.missBy[5], es.missBy[6],
                    dg.oldLasting, dg.oldEVib, dg.oldEUnload, dg.oldItem, dg.oldH * 1e6, hasItem ? ballNm(g.item[dg.item].a).c_str() : "-", hasItem ? itemNm(dg.item).c_str() : "-",
                    hasItem && g.item[dg.item].b < 0 ? partNm(g.shape[g.item[dg.item].s]->part).c_str() : "-");
            ruleRounds = g.books.rounds;
            ruleT = now;
         }
         return hc;
      };
      g.phaseMs = g_pplayer->m_time_msec;   // (VPX_GROUP_PHASE_TIMING rows)
      // re-engage (runs/2026-11-13-finder-reengage/design.md). Law: non-penetration, a surface acts on a ball from its first touch. An object the ball's inside check
      // found beyond its predicted reach, inside an attempt, joins the ball's surfaces (as the cycle's gather makes them) and the group (its shape after the others), with nothing kept
      // from the step's start (SetShapeItem, as the cycle's start sets a new touch), when this step's path can reach its box (FinderTakeReachable; the rest stays pending for the
      // cycle's later steps). It joins as a skipped contact: the check after the solve (GroupStep::Group::Solve, FarStillFar) runs the attempt again only if it is reached.
      // Not joined here (a fault, counted and logged: FinderJoinNotHandled): a ball with no surface items of its own. In an island with a cord the joined shape comes after the posts (isSurf tells them apart).
      static std::vector<ContactHost *> joinHosts;
      static std::vector<int> joinedK;   // the items joined this cycle; joinedTouch: touching at the end of some step of the cycle (counted: FinderJoinTouched)
      static std::vector<char> joinedTouch;
      joinedK.clear();
      joinedTouch.clear();
      double joinSetupNs = 0.0;   // VPX_CHECK_PROFILE: this cycle's join setup time (the lambda below), ns
      g.timeJoins = ContactProf::CheckOn();
      g.joinRerunNs = 0.0;
      g.joinReruns = 0;
      g.midJoin = [&](const bool allow, const bool solved) -> int {
            // the ball's inside check: every ball of the group is checked against its own cycle query at a converged attempt's end (solved; a failed attempt's x is a
            // leftover trial, thrown away by the halving: not checked), whatever its items (design.md section 4: the inside check first). The attempt moves the ball's
            // centre on the straight segment c -> c + MoveOf, whose farthest point from the query's centre is one of its ends; the start passed the last check, so the end
            // covers the move. A ball with no BallContact entry has no cycle query (FinderQuery runs per entry): nothing to check.
            for (int ib = 0; solved && ib < g.nb; ib++)
               if (bodyOf[ib] != nullptr && bodyOf[ib]->e != nullptr && ContactSurfaceHost::FinderInsideBall(balls[ib], g.ball[ib].c, g.MoveOf(ib)))
                  g.FixedSetsRemade(ib);   // (its query made again: its fixed surfaces' lists are new, their items' sets emptied with them)
            if (!ContactSurfaceHost::FinderPendAny())
               return 0;
            if (!allow)
               return -1;
            const bool timed = ContactProf::CheckOn();
            const auto t0 = timed ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point();
            int added = 0;
            bool inside = false;
            const int nbNow = g.nb;
            for (int ib = 0; ib < nbNow; ib++)
            {
               ContactSurfaceHost::FinderTakeReachable(balls[ib], g.ball[ib].c, g.ball[ib].c + g.MoveOf(ib), g.ball[ib].R, joinHosts);   // (build 3: only what this step's path can reach; the rest stays pending)
               if (joinHosts.empty())
                  continue;
               Body &w = *bodyOf[ib];
               HitBall *const pb = balls[ib];
               for (ContactHost *const o : joinHosts)
               {
                  if (w.e == nullptr)
                  {
                     ContactSurfaceHost::FinderJoinNotHandled(pb, o->m_name, "the ball has no surface items");
                     continue;
                  }
                  std::vector<SurfaceContact> &items = w.e->items;
                  if (!o->m_set.contact || o->m_set.band || BallHasRow(*w.e, o))
                     continue;   // (as the table rules leave them out)
                  SurfaceContact nit;
                  nit.r = o;
                  nit.rp = o->m_set.ToParams();
                  nit.hLayer = o->LayerM();
                  const uintptr_t old0 = (uintptr_t)items.data(), old1 = (uintptr_t)(items.data() + items.size());
                  const size_t slot = (size_t)TableTake(*w.e, std::move(nit));   // the contact table (2.8e): a free slot, else appended
                  if ((uintptr_t)items.data() != old0)   // the shapes point at the ball's items: moved with them
                     for (SurfaceShape &s : shapes)
                        if ((uintptr_t)s.it >= old0 && (uintptr_t)s.it < old1)
                           s.it = items.data() + ((uintptr_t)s.it - old0) / sizeof(SurfaceContact);
                  SurfaceContact &it = items[slot];
                  ContactSurfaceHost::FinderBindOne(pb, it);   // (a static mesh: its faces come from the ball's query; no Refresh)
                  shapes.emplace_back();
                  SurfaceShape &sh = shapes.back();
                  sh.r = it.r;
                  sh.it = &it;
                  sh.bs = w.bs;
                  sh.rp = it.rp;
                  sh.layerM = it.hLayer;
                  sh.onlyBall = ib;
                  const int k0 = g.AddShapeMidStep(&sh);
                  surfShape.resize((size_t)g.ns, 1);   // (the joined surface: after any cord's posts)
                  hitOn.resize(g.ni, 0);
                  for (int k = k0; k < g.ni; k++)
                  {
                     g.SetShapeItem(k, V3());
                     hitOn[k] = 0;
                     joinedK.push_back(k);
                     joinedTouch.push_back(0);
                     if (g.item[k].touching)   // reads piece 5 (lead decision 2026-12-07): found inside at its first read with no placement, an engine fault (the search missed
                     {                         // it): never a raw-depth push. The step ends at its start (the last accepted state), the push-out takes the ball at the next cycle
                        GroupStep::Item &ji = g.item[k];
                        GroupStep::Hit hj;
                        g.ProbeItem(k, hj);
                        ji.touching = false;
                        inside = true;
                        g.stopInside = true;
                        PushOutFault(pb, o->m_name, hj.delta);
                     }
                  }
                  if (ContactTraceOn())
                     PLOGI << "ContactJoin " << o->m_name << " t=" << g_pplayer->m_time_msec << " mid-step (found by the inside check beyond the ball's predicted reach), ball " << (const void *)pb << (cords.empty() ? "" : " (island with a cord)");
                  if (timed)   // the per-join bookkeeping (a label and a map entry): profile only
                     ContactSurfaceHost::FinderJoinNote((cords.empty() ? std::string() : std::string("cord island:")) + (o->m_surfaceKind.empty() ? std::string("?") : o->m_surfaceKind), false, false, 0.0);
                  added++;
               }
            }
            if (added > 0)
            {
               const double ns = timed ? std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() : 0.0;
               joinSetupNs += ns;
               ContactSurfaceHost::FinderJoinNote(std::string(), true, inside, ns);
            }
            return added;
         };
      // VPX_EVAL_COST=<csv> (a diagnostic, read once; off: no clock is read, nothing changes, nothing reads it for the physics): one row per accepted group step: the balls,
      // the near list (g.ni), the touching items at the step's end, the last Eval's touching / probed-off / out-of-reach items, Eval calls, Newton rounds, the step's wall time
      // (from the end of the step before, or the cycle's steps' start, to its accept), Eval's time split, the linear solves, and the timed small solve (GroupStep::Group::EvalCost);
      // point: a hit event's point (from 1; 0 an ordinary step; its time includes the previous point's judging and this point's freeze), probes: its geometry reads.
      // us columns are raw clock times; item and solve regions have the empty region's time taken out; <csv>.ovh.txt: one clock read and one empty region, us
      static FILE *const ecF = []() -> FILE * {
         const char *const e = getenv("VPX_EVAL_COST");
         FILE *const o = e != nullptr && *e ? fopen(e, "w") : nullptr;
         if (o == nullptr)
            return o;
         fprintf(o, "t_ms,done_us,step,nb,balls,ni,touching_end,last_touch,last_off,last_far,evals,rounds,lin,lin_size_mean,lin_size_max,step_us,eval_us,pre_us,n_touch,touch_us,n_touchJ,touchJ_us,n_off,off_us,n_far,far_us,parts_us,post_us,lin_us,small_n,smallSolve_us,diag_us,reads,point,probes\n");
         GroupStep::Group::EvalCost &c = GroupStep::Group::ECost();
         constexpr int N = 200000;
         const auto t0 = std::chrono::steady_clock::now();
         for (int i = 0; i < N; i++)
            (void)std::chrono::steady_clock::now();
         c.ovRead = GroupStep::Group::EcUs(t0, std::chrono::steady_clock::now()) / N;
         double s = 0.0;
         for (int i = 0; i < N; i++)
         {
            const auto a = std::chrono::steady_clock::now();
            s += GroupStep::Group::EcUs(a, std::chrono::steady_clock::now());
         }
         c.ovRegion = s / N;
         if (FILE *const f = fopen((std::string(e) + ".ovh.txt").c_str(), "w"))
         {
            fprintf(f, "clock_read_us,%.6f\nempty_region_us,%.6f\n", c.ovRead, c.ovRegion);
            fclose(f);
         }
         return o;
      }();
      int ecStep = 0;
      long ecRounds = g.books.rounds;
      auto ecT = std::chrono::steady_clock::now();
      if (ecF != nullptr)
         GroupStep::Group::ECost().ResetStep();
      const auto ecRow = [&]() {
         const auto now = std::chrono::steady_clock::now();
         GroupStep::Group::EvalCost &c = GroupStep::Group::ECost();
         std::string bn;
         for (int ib = 0; ib < g.nb; ib++)
            bn += (ib > 0 ? "|" : "") + ballNm(ib);
         int touchingEnd = 0;
         for (int k = 0; k < g.ni; k++)
            touchingEnd += g.item[k].touching ? 1 : 0;
         fprintf(ecF, "%u,%.3f,%d,%d,%s,%d,%d,%ld,%ld,%ld,%ld,%ld,%ld,%.2f,%ld,%.3f,%.3f,%.3f,%ld,%.3f,%ld,%.3f,%ld,%.3f,%ld,%.3f,%.3f,%.3f,%.3f,%d,%.4f,%.3f,%ld,%d,%ld\n", g_pplayer->m_time_msec, done * 1e6,
                 ++ecStep, g.nb, bn.c_str(), g.ni, touchingEnd, c.lastTouch, c.lastOff, c.lastFar, c.evals, g.books.rounds - ecRounds, c.lin, c.lin > 0 ? (double)c.linSize / c.lin : 0.0, c.linSizeMax,
                 std::chrono::duration<double, std::micro>(now - ecT).count(), c.evalUs, c.preUs, c.nTouch, c.touchUs, c.nTouchJ, c.touchJUs, c.nOff, c.offUs, c.nFar, c.farUs, c.partsUs, c.postUs,
                 c.linUs, c.smallN, c.smallUs, c.diagUs, c.reads, g.evPoint, c.probes);
      };
      const auto tSteps0 = g.timeJoins ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point();
      const bool ok = g.StepsOver(cy.dt, done, ruleCap, [&]() {
         if (ecF != nullptr)   // VPX_EVAL_COST (diagnostic): this step's row
            ecRow();
         ringStep();
         if (touchF != nullptr)   // VPX_TOUCH_LOG (diagnostic): the closed contacts at the step's end
            touchLog();
         book.AfterStep();
         halvedNote();
         partEnergy();
         for (size_t j = 0; j < joinedK.size(); j++)   // re-engage: a joined contact touching at a step's end
            joinedTouch[j] = joinedTouch[j] || g.item[joinedK[j]].touching ? 1 : 0;
         if (ecF != nullptr)   // VPX_EVAL_COST: the next step's clock and book start here (the rows' and the logs' own work not in it)
         {
            GroupStep::Group::ECost().ResetStep();
            ecRounds = g.books.rounds;
            ecT = std::chrono::steady_clock::now();
         }
      });
      g.midJoin = nullptr;
      if (g.timeJoins && (joinSetupNs > 0.0 || g.joinReruns > 0))   // VPX_CHECK_PROFILE: a cycle with a join, its setup and re-run attempts against the cycle's whole step time
         ContactSurfaceHost::FinderJoinTiming(joinSetupNs, g.joinRerunNs, g.joinReruns, std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - tSteps0).count());
      if (g.leanCand) /* TEMP lean: the cycle met the lean condition at its start (taken or only marked) */
      { /* TEMP */
         TempLeanCand().push_back(g_pplayer->m_time_msec); /* TEMP */
         if (!g.leanTook) /* TEMP */
         { /* TEMP */
            GroupStep::touchStats.candSteps += g.books.steps; /* TEMP */
            GroupStep::touchStats.candRounds += g.books.rounds; /* TEMP */
         } /* TEMP */
      } /* TEMP */
      if (!joinedK.empty())
         ContactSurfaceHost::FinderJoinTouched((int)joinedK.size(), (int)std::count(joinedTouch.begin(), joinedTouch.end(), (char)1));
      if (g.joinCapHit > 0)
      {
         ContactSurfaceHost::FinderJoinCapHit(g.joinCapHit);
         g.joinCapHit = 0;
      }
      if (GroupStep::TouchStats::Sum(GroupStep::touchStats.net) > ContactSystem::s_touchNetTold)   // touch_predict: a net taken (rule 8: one WARN and one notice per table start)
      {
         ContactSystem::s_touchNetTold = GroupStep::TouchStats::Sum(GroupStep::touchStats.net);
         ContactSystem::NoticeRetired("touch_predict: a step ended past a predicted touch with no go-back root short of the end; the net (today's limit) took it (counts: VPX_GROUP_STATS, rows: VPX_TOUCH_TRACE)");
      }
      if (GroupStep::touchStats.gsMade > ContactSystem::s_heldSlipTold)   // friction_edge (KinkDesign 4e; rule 8: one WARN and one notice per table start)
      {
         ContactSystem::s_heldSlipTold = GroupStep::touchStats.gsMade;
         ContactSystem::NoticeRetired("friction_edge: a contact on slip had a negative slip loss: energy was made (counts and uJ: VPX_GROUP_STATS 'edge')");
      }
      if (GroupStep::touchStats.touchBackMany > ContactSystem::s_touchBackTold)   // touch_predict design 2.3 AMENDED: more than 4 touch go-backs in one step (rule 8: one WARN and one notice per table start)
      {
         ContactSystem::s_touchBackTold = GroupStep::touchStats.touchBackMany;
         ContactSystem::NoticeRetired("touch_predict: a step went back more than 4 times at a predicted ball touch (counts: VPX_GROUP_STATS 'touch', rows: VPX_TOUCH_TRACE)");
      }
      if (GroupStep::touchStats.stop[GroupStep::TouchStats::kNet] > ContactSystem::s_stopNetTold)   // touch_predict piece 3: a stop search taken as the net (rule 8: one WARN and one notice per table start)
      {
         ContactSystem::s_stopNetTold = GroupStep::touchStats.stop[GroupStep::TouchStats::kNet];
         ContactSystem::NoticeRetired("touch_predict: a part's step passed a hard stop its go-back did not cover; today's stop search (the net) took it (counts: VPX_GROUP_STATS, rows: VPX_TOUCH_TRACE)");
      }
      if (GroupStep::touchStats.stopBackMany > ContactSystem::s_stopBackTold)   // touch_predict design 3.8: more than 4 go-backs in one step (rule 8: one WARN and one notice per table start)
      {
         ContactSystem::s_stopBackTold = GroupStep::touchStats.stopBackMany;
         ContactSystem::NoticeRetired("touch_predict: a part's step went back more than 4 times at a hard stop (counts: VPX_GROUP_STATS 'touch stop', rows: VPX_TOUCH_TRACE)");
      }
      if (statsPath != nullptr)
      {
         static long n = 0, steps = 0, rounds = 0, eSteps = 0, fails = 0, halv = 0, evals = 0;
         static double us = 0.0, usMax = 0.0;
         static uint32_t lastDump = 0;
         const double t = (double)(usec() - statsT0);
         n++;
         us += t;
         usMax = std::max(usMax, t);
         steps += g.books.steps;
         rounds += g.books.rounds;
         evals += g.books.evals;
         eSteps += g.books.energySteps;
         halv += g.books.halvings;
         fails += ok ? 0 : 1;
         if (g_pplayer->m_time_msec - lastDump > 200)
         {
            lastDump = g_pplayer->m_time_msec;
            if (FILE *const f = fopen(statsPath, "w"))
            {
               fprintf(f, "cycles %ld us/cycle %.2f max %.0f steps %ld rounds %ld halvings %ld energysteps %ld failed %ld balls %d\n", n, us / n, usMax, steps, rounds, halv, eSteps, fails, g.nb);
               fprintf(f, "pieces lookups %ld entries %ld stepsset %ld cid_touch %ld\n", GroupStep::pieceStats.lookups, GroupStep::pieceStats.entries, GroupStep::pieceStats.set,
                       GroupStep::pieceStats.cidTouch);   // (shared_step_only counters; contact_identity piece 2a: steps set by a touching item's entry)
               {
                  const GroupStep::PieceStats &ps = GroupStep::pieceStats;
                  fprintf(f, "entries_carried touch_check: measures %ld matched %ld not_own %ld past %ld", ps.endMeasures, ps.endMatched, ps.endNotOwn, ps.endPast);   // (piece S3 counters: GroupStep::PieceStats)
                  fprintf(f, "; end_gaps (s8d): forms %ld touch_check_taken %ld entries %ld kept_read %ld kept_skip %ld full_read %ld; step_start: carried %ld measured no_carry %ld stale %ld joined %ld"
                             "; not_taken: local_hit %ld energy %ld next_end %ld event %ld new_cycle %ld other %ld; beyond_travel: entries %ld kept_read %ld kept_skip %ld",
                          ps.endForms, ps.endTaken, ps.endEntries, ps.endKeptRead, ps.endKeptSkip, ps.endFullRead, ps.startCarried, ps.startMeasured[0], ps.startMeasured[1], ps.startMeasured[2],
                          ps.notTaken[0], ps.notTaken[1], ps.notTaken[2], ps.notTaken[3], ps.notTaken[4], ps.notTaken[5], ps.beyond[0], ps.beyond[1], ps.beyond[2]);
                  fprintf(f, "; item_sets: built %ld remade_ball_out %ld remade_part_range %ld pressed_reads %ld pieces_walked %ld trial_out_read %ld",
                          ps.setBuilt, ps.setRemade[0], ps.setRemade[1], ps.setReads, ps.setPieces, ps.trialOut);   // (StepListDesign 9: one set per item per cycle)
                  fprintf(f, "; cycle_first (untouched): bound_skip %ld per_piece %ld full_read %ld; setup_read_kept %ld then bound_skip %ld per_piece %ld"
                             "; end_entries_kept %ld taken %ld part %ld not_taken %ld",
                          ps.firstRoute[0], ps.firstRoute[1], ps.firstRoute[2], ps.setupKept[0], ps.setupKept[1], ps.setupKept[2], ps.endKeep[0], ps.endKeep[1], ps.endKeep[2],
                          ps.endKeep[3]);   // (B1, StepListDesign 15: a cycle's first step's routes; the setup read kept as the kept gap; the touch check's end entries carried)
                  fprintf(f, "; cord_path_reads: step_start %ld attempt_start %ld round %ld step_end %ld memo_hit %ld; tube_kept_skip %ld", ps.cordPath[0], ps.cordPath[1], ps.cordPath[2],
                          ps.cordPath[3], ps.cordPath[4], ps.cordTubeSkip);   // (B3, StepListDesign 8.1: a cord span's path reads by site; the plate tube's kept frame)
                  fprintf(f, "; entries_per_piece: carry_check %ld mismatches %ld", ps.chkCarries, ps.chkMismatch);   // (StepListDesign 8, s8b: VPX_CARRY_CHECK, written results' entries)
                  fprintf(f, "; kept_gap (fixed / part): untouched %ld / %ld full_no_gap_kept %ld / %ld full_bound_in_reach %ld / %ld thrown_by_step_rule %ld / %ld late_at_attempt %ld / %ld kept_check %ld bound_above_gap %ld",
                          ps.keptSkipped[0], ps.keptSkipped[1], ps.keptNone[0], ps.keptNone[1], ps.keptMade[0], ps.keptMade[1], ps.keptThrown[0], ps.keptThrown[1], ps.keptLate[0], ps.keptLate[1],
                          ps.keptChk, ps.keptBad);   // (StepListDesign 8: the item's kept gap, fixed and moving surfaces)
                  fprintf(f, "; pieces: measured %ld carried_by_bound %ld lean_reads (start / other_start / other) %ld / %ld / %ld full_reads %ld / %ld / %ld piece_check %ld different %ld",
                          ps.pkMeasured, ps.pkCarried, ps.pkLean[0], ps.pkLean[1], ps.pkLean[2], ps.pkFull[0], ps.pkFull[1], ps.pkFull[2], ps.pkChecked, ps.pkBad);   // (StepListDesign 8, s8b: per piece)
                  fprintf(f, "; eval_reads: read %ld reused %ld reuse_check %ld different %ld; held_pieces_skipped %ld skip_check %ld pressing %ld; layer_cache_other_move %ld",
                          ps.evRead, ps.evReuse, ps.reuseChk, ps.reuseBad, ps.heldSkip, ps.heldSkipChk, ps.heldSkipBad, ps.staleCache);   // (StepListDesign 8.1, pr)
                  fprintf(f, "; fin_checks: cord_k1 %ld same %ld different %ld; fresh_read_check %ld different %ld; quick_j_check %ld different %ld", ps.cordK1[0], ps.cordK1[1],
                          ps.cordK1[2], ps.evFreshChk, ps.evFreshBad, ps.quickJChk, ps.quickJBad);   // (fin A1, B3, W1: VPX_CARRY_CHECK)
                  for (int w = 0; w < GroupStep::ReadStats::kWhys && w < 16; w++)
                     if (ps.notRead[w] != 0)
                        fprintf(f, "; start_read_no_entry why%d %ld", w, ps.notRead[w]);   // (a start not written that read and built no entry)
                  fprintf(f, "\n");
               }
               if (GroupStep::FinderCheckEnv())   // (piece S2, VPX_FINDER_CHECK only: step-start entry builds per kind and those over the whole shape, no cycle list; a rubber's list is always built)
               {
                  static const char *const kindName[4] = { "fixed_mesh", "slide_mesh", "hinge_side", "flipper_surface" };
                  for (int x = 0; x < 4; x++)
                     fprintf(f, "start_list %s builds %ld whole_shape %ld\n", kindName[x], CoreSurf::g_startBuilds[x], CoreSurf::g_startWhole[x]);
               }
               {   // (contact identity 2b-3: contact groups per accepted step with any, mean and most; patches in two contacts,
                   // pressed in none and the deepest; the events' springs: events, rises, the largest rise at any match and the losses booked)
                  const GroupStep::PieceStats &ps = GroupStep::pieceStats;
                  fprintf(f, "cid group_steps %ld groups_mean %.3f groups_max %ld two %ld none %ld none_deep_um %.4f match_events %ld match_rises %ld match_rise_max_uJ %.6g match_loss_uJ %.6g\n",
                          ps.cidSteps, ps.cidSteps > 0 ? (double)ps.cidGroups / (double)ps.cidSteps : 0.0, ps.cidGroupsMax, ps.cidTwo, ps.cidNone, ps.cidNoneD * 1e6,
                          ps.cidEvents, ps.cidRises, ps.cidRiseMax > -1e299 ? ps.cidRiseMax * 1e6 : 0.0, ps.cidLossJ * 1e6);
                  fprintf(f, "soft_cut reads_cut %lld cut_dents %lld beyond %lld\n", CoreSurf::g_softCutReads.load(), CoreSurf::g_softCutDents.load(), CoreSurf::g_softCutBeyond.load());   // (soft_cut, P3a: reads with a cut dent, cut dents, regions beyond their crease)
                  if (CoreSurf::SoftCutProfOn())   // (VPX_EVAL_PROF: soft_cut's own time, cycle counter cycles / calls: SoftCutBeyond in the full and the held read, SoftCutNodes, its Cut3)
                     fprintf(f, "soft_cut_prof beyond_full %lld/%lld beyond_held %lld/%lld nodes %lld/%lld cut3 %lld/%lld\n", CoreSurf::g_softCutCyc[0].load(), CoreSurf::g_softCutCalls[0].load(),
                             CoreSurf::g_softCutCyc[1].load(), CoreSurf::g_softCutCalls[1].load(), CoreSurf::g_softCutCyc[2].load(), CoreSurf::g_softCutCalls[2].load(),
                             CoreSurf::g_softCutCyc[3].load(), CoreSurf::g_softCutCalls[3].load());
                  // (soft_sink, brief_sink1, brief_sink2: object solves, their surfaces and the most in one, Newton steps and the most, failed solves (each failed its evaluation),
                  // the smallest margin, storage growths between cycles (grow) and inside the step (grow_step: the sink's store; cut_grow_step: soft cut's own scratch, this thread's);
                  // VPX_EVAL_PROF: the solve's own cycles / calls, the whole object read's sink path (its cut dents included; not in the nodes / cut3 counts))
                  fprintf(f, "soft_sink solves %lld dents %lld dents_max %lld newton %lld newton_max %lld failed %lld margin_min %.6f grow %lld grow_step %lld cut_grow_step %lld\n",
                          CoreSurf::g_softSinkSolves.load(), CoreSurf::g_softSinkDents.load(), CoreSurf::g_softSinkDentsMax.load(), CoreSurf::g_softSinkNewton.load(),
                          CoreSurf::g_softSinkNewtonMax.load(), CoreSurf::g_softSinkFailed.load(), -1e-9 * (double)CoreSurf::g_softSinkMarginMin.load(), CoreSurf::g_softSinkGrow.load(),
                          CoreSurf::g_softSinkGrowStep.load(), SoftCut::Store().grows);
                  if (CoreSurf::SoftCutProfOn())
                     fprintf(f, "soft_sink_prof solve %lld/%lld\n", CoreSurf::g_softSinkCyc.load(), CoreSurf::g_softSinkCalls.load());
                  // (2b-3b: born groups per accepted step with contact groups, mean and most, and the steps with any; first-touch steps on the contact path; pressed start / end
                  // patches in no group (target 0) and middle ones; born pieces with no node)
                  fprintf(f, "cid3b born_mean %.3f born_max %ld born_steps %ld first_touch_steps %ld nogroup %ld nogroup_mid %ld born_miss %ld born_contact_shares %ld\n",
                          ps.cidSteps > 0 ? (double)ps.cidBorn / (double)ps.cidSteps : 0.0, ps.cidBornMax, ps.cidBornSteps, ps.cidFirst, ps.cidNoGroup, ps.cidNoGroupMid, ps.cidBornMiss,
                          ps.cidBornShare);
               }
               {   // (friction_edge, KinkDesign 4: accepted steps' edge stops (moves cut at a bend) and the most in one step, switches grip -> slip and slip -> grip, back-crossings held on grip,
                  // grip groups trimmed at mu N and their excess impulse (N s), negative slip losses (energy made: count, uJ, most in one step), the largest force change at a switch / mu N,
                  // groups past the item's slots)
                  const GroupStep::TouchStats &ts = GroupStep::touchStats;
                  fprintf(f, "edge stops %ld max_per_step %ld switches_g2s %ld switches_s2g %ld held %ld trims %ld excess_Ns %.6g made %ld gain_uJ %.3f max_uJ %.3f jump_max %.4g over %ld guess_switches %ld\n", ts.edgeStops,
                          ts.edgeMaxStep, ts.edgeG2S, ts.edgeS2G, ts.edgeHeld, ts.edgeTrims, ts.edgeExcessNs, ts.gsMade, ts.gsGainJ * 1e6, ts.gsGainMaxJ * 1e6, ts.edgeJump, ts.edgeOver, ts.edgeGuess);
               }
               {   // (touch_predict counters: the totals, then by kind (fixed surface, moving part's surface, ball pair), then the parts' start accelerations formed)
                  const GroupStep::TouchStats &ts = GroupStep::touchStats;
                  using TS = GroupStep::TouchStats;
                  fprintf(f, "touch predicted %ld taken %ld short %ld hermite %ld net %ld dip %ld goback1 %ld goback2 %ld goback3 %ld goback4plus %ld over4 %ld\n", TS::Sum(ts.predicted), TS::Sum(ts.taken), TS::Sum(ts.shortL), TS::Sum(ts.hermite), TS::Sum(ts.net), TS::Sum(ts.dip),
                          ts.touchBack[0], ts.touchBack[1], ts.touchBack[2], ts.touchBack[3], ts.touchBackMany);   // (hermite: the touches' go-backs, dip of them the dips'; goback n: steps by their touch go-backs, design 2.3 AMENDED)
                  static const char *const kKind[3] = { "fixed", "part", "pair" };
                  for (int c = 0; c < 3; c++)
                     fprintf(f, "touch %s predicted %ld taken %ld short %ld hermite %ld net %ld dip %ld\n", kKind[c], ts.predicted[c], ts.taken[c], ts.shortL[c], ts.hermite[c], ts.net[c], ts.dip[c]);
                  fprintf(f, "touch partaccel %ld\n", ts.partEvals);
                  fprintf(f, "touch stop taken %ld ordinary %ld dip %ld goback1 %ld goback2 %ld goback3 %ld goback4plus %ld over4 %ld net %ld\n", ts.stop[TS::kTaken], ts.stop[TS::kShort], ts.stopDip, ts.stopBack[0], ts.stopBack[1], ts.stopBack[2], ts.stopBack[3], ts.stopBackMany, ts.stop[TS::kNet]);   // (design 3.8)
                  fprintf(f, "touch spring engaged %ld out %ld resolve %ld noroot %ld dip %ld goback1 %ld goback2 %ld goback3 %ld goback4plus %ld cordpred %ld\n", ts.springEngaged, ts.springOut, ts.springReSolve, ts.springNoRoot, ts.springDip, ts.springBack[0], ts.springBack[1], ts.springBack[2], ts.springBack[3], ts.cordPred);   // (design 3.8f)
               }
               {   // (hit_event counters, design 3.11)
                  const GroupStep::TouchStats &ts = GroupStep::touchStats;
                  fprintf(f, "hit events %ld carried %ld points %ld landed %ld joined %ld members_max %ld points_max %ld balls_max %ld parts_max %ld freeze_checks %ld live_frozen_max_um %.6g fd_rel_max %.3g\n", ts.hitEvents, ts.hitCarried, ts.hitPoints,
                          ts.hitLanded, ts.hitJoined, ts.hitMembersMax, ts.hitPointsMax, ts.hitBallsMax, ts.hitPartsMax, ts.hitFreezeChecks, ts.hitLiveMax * 1e6, ts.hitFdMax);
                  fprintf(f, "hit cost evals %ld rounds %ld evals_per_point %.3f rounds_per_point %.3f law_ends %ld squash_balls %ld squash_normal_evals %ld normal_evals_per_point %.3f squash_fail %ld\n", ts.hitEvals, ts.hitRounds,
                          ts.hitPoints > 0 ? (double)ts.hitEvals / ts.hitPoints : 0.0, ts.hitPoints > 0 ? (double)ts.hitRounds / ts.hitPoints : 0.0, ts.hitLawEnds, ts.hitSqBalls, ts.hitSqEvals,
                          ts.hitPoints > 0 ? (double)ts.hitSqEvals / ts.hitPoints : 0.0, ts.hitSqFail);   // (HitCostDesign: per event point)
                  fprintf(f, "solve evals %ld evals_per_step %.4f retakes %ld retake_kept %ld stickzone_tried %ld stickzone_kept %ld | evals round %ld quick %ld quick_ok %ld end %ld energy %ld fd %ld", ts.solveEvals,
                          steps > 0 ? (double)ts.solveEvals / steps : 0.0, ts.lsRetakes, ts.lsRetakeOk, ts.szTried, ts.szOk,
                          ts.evRound, ts.evQuick, ts.evQuickOk, ts.evEnd, ts.evEnergy, ts.evFd);   // (the solve's cost counters)
                  {   // (the attempts by why they ran: attempts/thrown Evals/accepted/accepted Evals; on the same line)
                     static const char *const kCause[GroupStep::TouchStats::kCauses] = { "first", "halved", "freed", "link", "springin", "touch", "spring", "stop", "net", "pinned", "search", "below", "land", "landre", "far", "near", "join", "other" };
                     long th = 0, ac = 0;
                     for (int c = 0; c < GroupStep::TouchStats::kCauses; c++)
                     {
                        fprintf(f, " | at %s %ld %ld %ld %ld", kCause[c], ts.atN[c], ts.atThrown[c], ts.atAccN[c], ts.atAccEv[c]);
                        th += ts.atThrown[c];
                        ac += ts.atAccEv[c];
                     }
                     fprintf(f, " | at failed %ld %ld thrown %ld accepted %ld outside %ld\n", ts.atFailN, ts.atFailEv, th, ac, ts.solveEvals - th - ac);
                  }
                  {   // (the solve's work split: ball groups (the islands summed above) and parts alone (AdvanceAlone) by kind, as 'alone calls'; ball + alone Evals against 'solve evals')
                     const long *const w = GroupStep::RestWatch::Work();
                     long aS = 0, aR = 0, aE = 0;
                     for (int k = 0; k < 5; k++)
                     {
                        aS += w[3 * k];
                        aR += w[3 * k + 1];
                        aE += w[3 * k + 2];
                     }
                     fprintf(f, "solve ball steps %ld rounds %ld evals %ld evals_per_step %.4f rounds_per_step %.4f | alone steps %ld rounds %ld evals %ld", steps, rounds, evals,
                             steps > 0 ? (double)evals / steps : 0.0, steps > 0 ? (double)rounds / steps : 0.0, aS, aR, aE);
                     static const char *const kKind[5] = { "bumper", "hinge", "disc", "flipper", "sling" };
                     for (int k = 0; k < 5; k++)
                        fprintf(f, " | alone %s %ld %ld %ld", kKind[k], w[3 * k], w[3 * k + 1], w[3 * k + 2]);
                     fprintf(f, " | ball+alone evals %ld solve evals %ld\n", evals + aE, ts.solveEvals);
                  }
                  fprintf(f, "local hit taken %ld left %ld (group %ld shape %ld law %ld near %ld many %ld handed %ld fail %ld) steps %ld rounds %ld rounds_per_step %.3f steps_per_hit %.2f ends sep %ld hold %ld cycle %ld reports %ld fail_late %ld rise_redo %ld us_per_hit %.3f us_max %.1f step_rise_max_uJ %.4g book_abs_max_uJ %.4g book_gain_max_uJ %.4g book_over_1uJ %ld left_plane %ld | event-point events %ld us_per_event %.3f us_max %.1f\n",
                          ts.lhTaken, ts.lhLeft, ts.lhLeftGroup, ts.lhLeftShape, ts.lhLeftLaw, ts.lhLeftNear, ts.lhLeftMany, ts.lhLeftHanded, ts.lhLeftFail, ts.lhSteps, ts.lhRounds,
                          ts.lhSteps > 0 ? (double)ts.lhRounds / ts.lhSteps : 0.0, ts.lhTaken > 0 ? (double)ts.lhSteps / ts.lhTaken : 0.0, ts.lhSep, ts.lhHand, ts.lhCut, ts.lhReports, ts.lhFailLate, ts.lhRiseRedo,
                          ts.lhTaken > 0 ? ts.lhUs / ts.lhTaken : 0.0, ts.lhUsMax, ts.lhRiseMax * 1e6, ts.lhBookAbs * 1e6, ts.lhBookGain * 1e6, ts.lhBookOver, ts.lhLeftPlane, ts.evTimed, ts.evTimed > 0 ? ts.evUs / ts.evTimed : 0.0, ts.evUsMax);   // (local_hit, HitDesign)
                  fprintf(f, "TEMP anyhit hits_ended %lld (sep %lld hold_or_late_fail %lld) over_1uJ_left %lld over_1uJ_late %lld | carried %lld | letgo_overlapped_steps %lld touch_cuts %lld entry_halved %lld exit_halved %lld short_steps %lld join_h_cuts %lld | reads %lld cache_hits %lld no_normal %lld | layer DOfE %lld its %lld\n", /* TEMP anyhit */
                          GroupStep::TempAnyC()[0], GroupStep::TempAnyC()[9], GroupStep::TempAnyC()[10], GroupStep::TempAnyC()[1], GroupStep::TempAnyC()[2], GroupStep::TempAnyC()[4], GroupStep::TempAnyC()[3], GroupStep::TempAnyC()[5], /* TEMP anyhit */
                          GroupStep::TempAnyC()[6], GroupStep::TempAnyC()[7], GroupStep::TempAnyC()[8], GroupStep::TempAnyC()[11], GroupStep::LhSolve::rdReads, GroupStep::LhSolve::rdHits, GroupStep::LhSolve::rdNoN, GroupStep::LhSolve::dofeCalls, GroupStep::LhSolve::dofeIts); /* TEMP anyhit */
                  for (int kd = 0; kd < 3; kd++) /* TEMP pad: the sliding steps' losses */
                     fprintf(f, "TEMP pad ratio %.3g kind %d sliding_steps %lld loss_below_-1e-6uJ %lld worst_uJ %.4g slides_no_damper %lld\n", GroupStep::LhSolve::PadRatio(), kd, GroupStep::LhSolve::padN[kd][0], GroupStep::LhSolve::padN[kd][1], GroupStep::LhSolve::padWorst[kd] * 1e6, GroupStep::LhSolve::padN[kd][2]); /* TEMP pad */
                  if (GroupStep::LhSolve::SepOn()) /* TEMP sepc: the contacts' counters and the per-contact check */
                  { /* TEMP sepc */
                     const long long *const c = GroupStep::LhSolve::sepN; /* TEMP sepc */
                     const double *const x = GroupStep::LhSolve::sepX; /* TEMP sepc */
                     fprintf(f, "TEMP sepc steps %lld several %lld events %lld join %lld split %lld born %lld ended %lld continued %lld | born_over_1e-3uJ %lld deepest_um %.4g sum_uJ %.4g max_uJ %.4g | over_kC start %lld inside %lld | npat_no_nodes %lld patch_no_entry %lld entry_no_patch %lld one_answer_2_entries %lld no_slot %lld\n", /* TEMP sepc */
                             c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[22], c[7], x[0] * 1e6, x[1] * 1e6, x[2] * 1e6, c[8], c[9], c[10], c[11], c[12], c[21], c[18]); /* TEMP sepc */
                     fprintf(f, "TEMP sepc event_spring_rises %lld max_uJ %.4g | event_loss_below_0 %lld worst_uJ %.4g sum_uJ %.4g | other_piece_touch_cuts %lld entry_halved %lld | sliding %lld grad_off_2pct %lld | hand_backs %lld\n", /* TEMP sepc */
                             c[13], x[3] * 1e6, c[19], x[4] * 1e6, x[5] * 1e6, c[14], c[15], c[16], c[17], c[20]); /* TEMP sepc */
                     for (int sv = 0; sv < 3; sv++) /* TEMP sepc */
                        for (int kd = 0; kd < 3; kd++) /* TEMP sepc */
                        { /* TEMP sepc */
                           const GroupStep::Group::SepChk &k = GroupStep::Group::SepChkOf(sv, kd); /* TEMP sepc */
                           fprintf(f, "TEMP sepc check %s kinds %s: steps %lld contacts %lld left_out %lld rounding %lld level_sum_worst %.3g | slope worst %.3g over_1e-5 %lld [%s] | push worst %.3g over_1e-5 %lld [%s] | rate worst %.3g over_1e-5 %lld [%s]\n", sv == 2 ? "one_item_several_or_grad_off" : sv ? "several" : "one", /* TEMP sepc */
                                   kd == 0 ? "plane_edge_corner_crease" : kd == 1 ? "groove_curve_ring" : "no_nodes", GroupStep::Group::SepChkOf(sv, 0).steps, k.n, k.skip, k.rnd, k.lev, k.w[0], k.over[0], k.at[0].c_str(), k.w[1], k.over[1], k.at[1].c_str(), k.w[2], k.over[2], k.at[2].c_str()); /* TEMP sepc */
                        } /* TEMP sepc */
                     const GroupStep::Group::RingChk &rk = GroupStep::Group::RingChkOf(); /* TEMP ring1 */
                     fprintf(f, "TEMP ring1 check ring items: compared %lld with_layer %lld | sum_V_vs_merged worst %.3g over_1e-5 %lld [%s] | sum_d^2.5 worst %.3g\n", rk.n, rk.layer, rk.w, rk.over, rk.at.c_str(), rk.wd); /* TEMP ring1 */
                  } /* TEMP sepc */
                  fprintf(f, "TEMP lean cand %ld taken %ld steps %ld rounds %ld redo %ld fail %ld left_reach %ld step_rise_max_uJ %.4g book_abs_max_uJ %.4g book_gain_max_uJ %.4g book_over_1uJ %ld | cand_not_taken today steps %ld rounds %ld\n", /* TEMP */
                          ts.leanCand, ts.leanCyc, ts.leanSteps, ts.leanRounds, ts.leanRedo, ts.leanFail, ts.leanLeftReach, ts.leanRiseMax * 1e6, ts.leanBookAbs * 1e6, ts.leanBookGain * 1e6, ts.leanBookOver, ts.candSteps, ts.candRounds); /* TEMP */
                  fprintf(f, "TEMP lean why nb %ld np %ld nform %ld settings %ld ball_force %ld touch2 %ld touch0 %ld pair_or_part %ld not_floor %ld depth %ld cols %ld grad %ld curv %ld bend %ld reff %ld patches2 %ld not_one_face %ld plane %ld law %ld\n", /* TEMP */
                          ts.leanWhy[0], ts.leanWhy[1], ts.leanWhy[2], ts.leanWhy[3], ts.leanWhy[4], ts.leanWhy[5], ts.leanWhy[6], ts.leanWhy[7], ts.leanWhy[8], ts.leanWhy[9], ts.leanWhy[10], /* TEMP */
                          ts.leanWhy[11], ts.leanWhy[12], ts.leanWhy[13], ts.leanWhy[14], ts.leanWhy[15], ts.leanWhy[16], ts.leanWhy[17], ts.leanWhy[18]); /* TEMP */
                  fprintf(f, "TEMP lean2 flat npat %ld npc %ld pc %ld kind %ld pn %ld normal %ld | oneplane no_feat %ld room %ld no_list %ld two_regions %ld curve %ld groove %ld edge_corner %ld none %ld normal %ld unset %ld\n", /* TEMP lean2 */
                          ts.leanWhy[19], ts.leanWhy[20], ts.leanWhy[21], ts.leanWhy[22], ts.leanWhy[23], ts.leanWhy[24], ts.leanOP[0], ts.leanOP[1], ts.leanOP[2], ts.leanOP[3], ts.leanOP[4], /* TEMP lean2 */
                          ts.leanOP[5], ts.leanOP[6], ts.leanOP[7], ts.leanOP[8], ts.leanOP[9]); /* TEMP lean2 */
                  fprintf(f, "TEMP alone entries %ld no_entry %ld kept %ld | leaves ballset %ld script %ld held %ld magnet %ld nudge %ld part %ld clear %ld fail %ld opened %ld | search_q %ld (refused: other_obj %ld oneplane %ld) search_us %.1f | C_mean_mm %.2f C_min_mm %.2f | rise_max_uJ %.4g book_abs_max_uJ %.4g | loss_uJ N %.4g S %.4g D %.4g R %.4g T %.4g\n", /* TEMP alone */
                          g_kept.entries, g_kept.noEntry, g_kept.cycles, g_kept.why[0], g_kept.why[1], g_kept.why[2], g_kept.why[3], g_kept.why[4], g_kept.why[5], g_kept.why[6], g_kept.why[7], g_kept.why[8], /* TEMP */
                          g_kept.searchQ, g_kept.passWhy[0], g_kept.passWhy[1], g_kept.searchUs, g_kept.entries > 0 ? g_kept.cSum / g_kept.entries * 1e3 : 0.0, g_kept.cMin * 1e3, g_kept.riseMax * 1e6, g_kept.bookAbs * 1e6, /* TEMP */
                          g_kept.lN * 1e6, g_kept.lS * 1e6, g_kept.lD * 1e6, g_kept.lR * 1e6, g_kept.lT * 1e6); /* TEMP */
                  fprintf(f, "TEMP keptHit offers: other items held %ld not_flat %ld law %ld many %ld | entries with held planes %ld, held planes %ld | search refused by a held plane's OnePlane %ld | hits landing %ld wall %ld ramp_other %ld | hit cycles %ld steps %ld sep %ld hold %ld carried %ld events %ld | us: hit cycles mean %.2f max %.1f, all kept mean %.2f\n", /* TEMP keptHit */
                          GroupStep::TempHeldWhy()[0], GroupStep::TempHeldWhy()[1], GroupStep::TempHeldWhy()[2], GroupStep::TempHeldWhy()[3], g_kept.heldEntries, g_kept.heldCont, g_kept.passHeldOP, /* TEMP keptHit */
                          g_kept.hits[0], g_kept.hits[1], g_kept.hits[2], g_kept.hitCycles, g_kept.hitSteps, g_kept.hitSep, g_kept.hitHold, g_kept.hitCarry, g_kept.hitEvents, /* TEMP keptHit */
                          g_kept.hitCycles > 0 ? g_kept.hitUs / g_kept.hitCycles : 0.0, g_kept.hitCycUsMax, g_kept.cycles > 0 ? g_kept.keptUs / g_kept.cycles : 0.0); /* TEMP keptHit */
                  fprintf(f, "TEMP short steps/cycle rest %.2f (%ld cyc, %.2f us) rolling %.2f (%ld, %.2f us) hit %.2f (%ld, %.2f us) | w_max %.4g /s | cycle book rise max %.4g uJ over_1uJ %ld | hit balance n %ld max %.4g uJ over_1uJ %ld\n", /* TEMP short */
                          g_kept.shCyc[0] > 0 ? (double)g_kept.shSteps[0] / g_kept.shCyc[0] : 0.0, g_kept.shCyc[0], g_kept.shCyc[0] > 0 ? g_kept.shUs[0] / g_kept.shCyc[0] : 0.0, /* TEMP */
                          g_kept.shCyc[1] > 0 ? (double)g_kept.shSteps[1] / g_kept.shCyc[1] : 0.0, g_kept.shCyc[1], g_kept.shCyc[1] > 0 ? g_kept.shUs[1] / g_kept.shCyc[1] : 0.0, /* TEMP */
                          g_kept.shCyc[2] > 0 ? (double)g_kept.shSteps[2] / g_kept.shCyc[2] : 0.0, g_kept.shCyc[2], g_kept.shCyc[2] > 0 ? g_kept.shUs[2] / g_kept.shCyc[2] : 0.0, /* TEMP */
                          g_kept.wMaxMax, g_kept.bookRiseMax * 1e6, g_kept.bookOver, g_kept.hitBalN, g_kept.hitBalMax * 1e6, g_kept.hitBalOver); /* TEMP short */
                  fprintf(f, "TEMP sub short squash steps/cycle rest %.2f rolling %.2f hit %.2f | long steps that held them %lld, short steps %lld\n", /* TEMP sub */
                          g_kept.shCyc[0] > 0 ? (double)g_kept.sbSteps[0] / g_kept.shCyc[0] : 0.0, g_kept.shCyc[1] > 0 ? (double)g_kept.sbSteps[1] / g_kept.shCyc[1] : 0.0, /* TEMP sub */
                          g_kept.shCyc[2] > 0 ? (double)g_kept.sbSteps[2] / g_kept.shCyc[2] : 0.0, GroupStep::LhSolve::longSteps, GroupStep::LhSolve::subSteps); /* TEMP sub */
                  fprintf(f, "TEMP sub2 long steps split at a touch inside %lld, open-start pressed-end steps not split %lld\n", GroupStep::LhSolve::entrySteps, GroupStep::LhSolve::entryMiss); /* TEMP sub2 */
                  fprintf(f, "TEMP sub3 steps starting at depth 0 leaving %lld (0<|d|<=1e-12 leaving %lld); of the exact-0: pressed at the end, no touch predicted %lld; cut at the predicted return touch %lld\n", /* TEMP sub3 */
                          GroupStep::LhSolve::zLeave, GroupStep::LhSolve::zNear, GroupStep::LhSolve::zBack, GroupStep::LhSolve::zCut); /* TEMP sub3 */
                  fprintf(f, "TEMP keptHit build 2 clearance stop by host:"); /* TEMP keptHit build 2 */
                  for (const auto &sb : g_kept.stopBy) /* TEMP keptHit build 2 */
                     fprintf(f, " [%s] %ld;", sb.first.c_str(), sb.second); /* TEMP keptHit build 2 */
                  fprintf(f, "\n"); /* TEMP keptHit build 2 */
                  fprintf(f, "local carry saved %ld resumed %ld back %ld (group %ld near %ld plane %ld missing %ld) back_fail %ld stale %ld cut %ld\n", ts.lhSaved, ts.lhResumed, ts.lhBack, ts.lhBackGroup,
                          ts.lhBackNear, ts.lhBackPlane, ts.lhBackMissing, ts.lhBackFail, ts.lhStale, ts.lhCut);   // (local_hit build 4, HitDesign 5)
                  for (int pth = 0; pth < 2; pth++)   // (local_hit build 2: per path and hit kind: playfield only, wall or switch face, other)
                     for (int kd = 0; kd < 3; kd++)
                        fprintf(f, "hit kind %s path %s hits %ld us_per_hit %.3f us_max %.1f %s %ld per_hit %.2f\n", kd == 0 ? "playfield" : kd == 1 ? "wall" : "other", pth == 0 ? "local" : "event",
                                ts.kHits[pth][kd], ts.kHits[pth][kd] > 0 ? ts.kUs[pth][kd] / ts.kHits[pth][kd] : 0.0, ts.kUsMax[pth][kd], pth == 0 ? "steps" : "points", ts.kSteps[pth][kd],
                                ts.kHits[pth][kd] > 0 ? (double)ts.kSteps[pth][kd] / ts.kHits[pth][kd] : 0.0);
                  for (int pth = 0; pth < 2; pth++)   // (local_hit build 5: events per path and kind by what they hold, TouchStats x*; p99 by the nearest rank)
                     for (int kx = 0; kx < GroupStep::TouchStats::xN; kx++)
                     {
                        static const char *const kxName[GroupStep::TouchStats::xN] = { "playfield", "wall", "ring", "ballball", "flipper", "otherpart", "multipart", "partstatic", "skirt" };
                        std::vector<float> v = ts.xList[pth][kx];
                        float p99 = 0.0f;
                        if (!v.empty())
                        {
                           const size_t r = std::min(v.size() - 1, (size_t)std::ceil(0.99 * (double)v.size()) - 1);
                           std::nth_element(v.begin(), v.begin() + (std::ptrdiff_t)r, v.end());
                           p99 = v[r];
                        }
                        const long n = ts.xHits[pth][kx];
                        fprintf(f, "xkind %s path %s events %ld carried %ld us_mean %.3f us_p99 %.1f us_max %.1f %s %ld per_event %.2f\n", kxName[kx], pth == 0 ? "local" : "event", n, ts.xCarried[pth][kx],
                                n > 0 ? ts.xUs[pth][kx] / n : 0.0, p99, ts.xUsMax[pth][kx], pth == 0 ? "steps" : "points", ts.xPts[pth][kx], n > 0 ? (double)ts.xPts[pth][kx] / n : 0.0);
                     }
                  fprintf(f, "local pair taken %ld left %ld (group %ld shape %ld law %ld near %ld many %ld handed %ld fail %ld plane %ld) saved %ld split %ld book_abs_max_uJ %.4g step_rise_max_uJ %.4g | carries purged %ld\n",
                          ts.lhPTaken, ts.lhPLeft, ts.lhPWhy[0], ts.lhPWhy[1], ts.lhPWhy[2], ts.lhPWhy[3], ts.lhPWhy[4], ts.lhPWhy[5], ts.lhPWhy[6], ts.lhPWhy[7], ts.lhPSaved, ts.lhPSplit,
                          ts.lhPBookAbs * 1e6, ts.lhPRiseMax * 1e6, ts.lhPurged);
                  if (ts.lhTsc0 != 0)   // (local_hit build 3: each local hit's phases, us per hit by kind; the step's parts also us per round; rdtsc scaled by the run's steady_clock)
                  {
                     using TS = GroupStep::TouchStats;
                     const double clkUs = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - ts.lhClk0).count(), usT = clkUs / std::max(1.0, (double)(__rdtsc() - ts.lhTsc0));
                     static const char *const kPh[TS::lpN] = { "kind", "check0", "probe", "near", "plane", "copy", "step", "solveR", "depth", "finish", "energy", "loop", "report", "write", "judge", "after", "check1", "total" };
                     fprintf(f, "local phase clock rdtsc %.1f MHz\n", 1.0 / usT);
                     for (int kd = 0; kd < 4; kd++)   // (build 5: 3 the ball-ball local hits)
                     {
                        const double n = (double)std::max(1L, ts.lhPhHits[kd]), nr = (double)std::max(1L, ts.lhPhRounds[kd]);
                        fprintf(f, "local phase %s hits %ld steps_per_hit %.2f rounds_per_step %.3f newton_its_per_round %.3f us_per_hit:", kd == 0 ? "playfield" : kd == 1 ? "wall" : kd == 2 ? "other" : "ballball", ts.lhPhHits[kd],
                                ts.lhPhSteps[kd] / n, (double)ts.lhPhRounds[kd] / std::max(1L, ts.lhPhSteps[kd]), ts.lhPhIts[kd] / nr);
                        for (int p = 0; p < TS::lpN; p++)
                           fprintf(f, " %s %.3f", kPh[p], ts.lhPh[kd][p] * usT / n);
                        fprintf(f, " | us_per_round: step %.4f solveR %.4f depth %.4f finish %.4f energy %.4f\n", ts.lhPh[kd][TS::lpStep] * usT / nr, ts.lhPh[kd][TS::lpSolveR] * usT / nr,
                                ts.lhPh[kd][TS::lpDepth] * usT / nr, ts.lhPh[kd][TS::lpFinish] * usT / nr, ts.lhPh[kd][TS::lpEnergy] * usT / nr);
                     }
                  }
               }
               const long *const rc = GroupStep::RestWatch::Counts();   // (parts alone: bumper, hinge part, disc, flipper, sling plate)
               fprintf(f, "alone calls %ld %ld %ld %ld %ld asleep after %ld %ld %ld %ld %ld\n", rc[0], rc[1], rc[2], rc[3], rc[4], rc[5], rc[6], rc[7], rc[8], rc[9]);
               fclose(f);
            }
         }
      }
      if (cordEnergyOn)
      {
         static double worstRise = 1e-9;
         const double riseE = g.Energy() - cordE0 + g.books.Losses() - g.books.driveJ;
         if (riseE > worstRise)
         {
            worstRise = riseE;
            PLOGI << "Cord energy: largest rise over a cycle so far " << riseE * 1e6 << " uJ, t=" << g_pplayer->m_time_msec;
         }
      }
      // each cord's energy above its no-ball state and its plate's motion, for the next cycle's feed (CordBand::heldJ)
         for (ContactSurfaceHost *const c : cords)
         {
            CordBand &cb = *c->Cord();
            const int s0 = cb.fixed->postFirst, s1 = s0 + (int)cb.fixed->postShape.size() + (cb.fixed->pl.on ? 1 : 0);   // (its posts, then its plate: AddPostShapes)
            cb.heldJ = std::max(cb.fixed->Energy(&g.ball[0], g.nb) - cb.fixed->Energy(&g.ball[0], 0) + cb.fixed->KineticJ() + g.ShapesContactJ(s0, s1), 0.0);   // (and each ball's squash on its posts and plate)
         }
      // what each moving part's contacts hold (its ball contacts' and compliant stops' stored energy), for the next cycle's feed
         for (size_t p = 0; p < parts.size(); p++)   // (parts[p] is the group's part p: the cords are added after them)
            parts[p]->squashJ = g.PartContactJ((int)p);
      book.End((int)g_pplayer->m_time_msec, false, cy.dt, !ok);
      for (ContactMovingPart *const mp : parts)
      {
         mp->steppedS += done;
         mp->steppedThisCycle = true;
      }
      if (cordTrace != nullptr)
      {
         const double E1 = g.Energy(), loss = g.books.Losses(), drive = g.books.driveJ;
         const CordBand *const pc = cords.empty() ? nullptr : cords[0]->Cord();
         fprintf(cordTrace, "%d,%.2f,%d,%d,%.6f,%.6f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.4f,%.4f,%.4f,%.2f,%.2f,%.2f,%d,%.3f,%.2f,%s\n", (int)g_pplayer->m_time_msec, cy.dt * 1e6, g.nb, g.np,
                 traceE0 * 1e3, E1 * 1e3, loss * 1e6, drive * 1e6, (E1 - traceE0 + loss - drive) * 1e6, g.ball[0].c.x / U, g.ball[0].c.y / U, g.ball[0].c.z / U, g.ball[0].v.x, g.ball[0].v.y, g.ball[0].v.z,
                 g.ball[0].w.x, g.ball[0].w.y, g.ball[0].w.z, pc != nullptr && pc->OnCord(0) ? 1 : 0, pc != nullptr ? pc->Gap(0) * 1e3 : 0.0, g.books.normalLossJ * 1e6, [&]() {
                    static std::string names;
                    names.clear();
                    for (int k = 0; k < g.ni; k++)
                       if (g.item[k].touching && g.item[k].b < 0)
                          names += isSurf(g.item[k].s) ? static_cast<const SurfaceShape *>(g.shape[g.item[k].s])->r->Name() + "|" : std::string("post|");
                    return names.c_str();
                 }());
         fflush(cordTrace);
      }
      if (ring && !ok && !hasPart)   // a net, not the fix: on screen once (rule 8). As an island with a moving part (below): the balls keep the state reached and the rest of the
      {                              // cycle is lost, so no energy can appear; nothing retakes it (the old island loop is no longer reached)
         static uint32_t lastMs = 0;
         static long failed = 0;
         static const void *warned = nullptr;
         failed++;
         if (g_pplayer->m_time_msec - lastMs > 500)
         {
            lastMs = g_pplayer->m_time_msec;
            PLOGW << "Ring group failed (" << failed << " in all): why " << g.failWhy << " at " << done * 1e6 << " us of " << cy.dt * 1e6 << " us, balls " << g.nb << ", ball 0 at (" << g.ball[0].c.x / U << ", " << g.ball[0].c.y / U << ", " << g.ball[0].c.z / U << ") v " << g.ball[0].v.Length() << " m/s: the rest of the cycle is lost";
         }
         if (warned != g_pplayer)
         {
            warned = g_pplayer;
            const std::string msg = "Group step: a ball's step could not be solved: the rest of that cycle was lost (see vpinball.log)";
            PLOGW << msg;
            g_pplayer->m_liveUI->PushNotification(msg, 6000);
         }
      }
      int ib = 0;
      for (const int i : order)   // (the group's order: held balls last)
      {
         if (ib >= g.nb)
            break;
         Body &w = cy.bodies[i];
         w.c = g.ball[ib].c;
         ContactSurfaceHost::FinderAddsBind(w.pb, nullptr);   // (the count kept for the cycle's rest; the group's slot is the next island's)
         w.v = g.ball[ib].v;
         w.w = g.ball[ib].w;   // (a step that could not be solved: what is left of the cycle is not stepped, so nothing is gained: below)
         if (cy.cs->ballGuessKept)
         {
            w.a = g.GuessA(ib);
            w.al = g.GuessAl(ib);
         }
         ib++;
      }
      if (GroupStep::Group::ImpOn())   // test tooling (VPX_TEST_IMPULSES=1): the cycle's impulses by ball and source to the test driver, now that its result is kept
      {
         for (const auto &e : g.imp)
         {
            const int i = e.first.first;
            if (i < 0 || i >= g.nb)
               continue;
            std::string src = e.first.second;
            if (src.size() > 1 && src[0] == '#')   // a ball pair: "ball" and the other ball's driver name
            {
               const int j = std::atoi(src.c_str() + 1);
               const char *const nj = j >= 0 && j < g.nb ? TestDriver::BallName(balls[j]) : nullptr;
               src = std::string("ball") + (nj != nullptr ? nj : src.c_str() + 1);
            }
            else if ((src.compare(0, 5, "shape") == 0 || src.compare(0, 4, "part") == 0) && src.find_first_not_of("0123456789", src[0] == 's' ? 5 : 4) == std::string::npos
                     && src.size() > (src[0] == 's' ? 5u : 4u))   // the group's own "shape<s>" / "part<p>" (a cord's post, plate or own force): its rubber's name
            {
               const bool isShape = src[0] == 's';
               const std::map<int, std::string> &nm = isShape ? impShapeNames : impPartNames;
               const auto f = nm.find(std::atoi(src.c_str() + (isShape ? 5 : 4)));
               if (f != nm.end())
                  src = f->second;
            }
            const double J[3] = { e.second.J.x, e.second.J.y, e.second.J.z }, L[3] = { e.second.L.x, e.second.L.y, e.second.L.z };
            TestDriver::AddImpulse(balls[i], src, J, L);
         }
         g.ImpClear();
      }
      // the part's hit events, and what the touches keep
      for (int k = 0; k < g.ni; k++)
      {
         const GroupStep::Item &gi = g.item[k];
         if (gi.b >= 0 && gi.touching)
         {
            int rec = pairRecOf(gi.a, gi.b);
            if (rec < 0)   // (a new record: its index kept with its pair entry, or with this group's pair when it is no edge)
            {
               rec = NewPair(balls[gi.a], balls[gi.b]);
               const size_t key = pairKey(gi.a, gi.b);
               if (pairEntry[key] >= 0)
                  cy.pairRec[(size_t)pairEntry[key]] = rec;
               else
                  pairNew[key] = rec;
            }
            ContactMem &ps = PairMem(rec);   // (the record on its holding ball's list, contact identity P1)
            ps.xi = gi.xi;   // every island, band or ring
            ps.sm = gi.sm;
            ps.ra = gi.ra;
            ps.lasting = gi.touching && gi.lasting;
            ps.touching = gi.touching;
            ps.used = true;
            KeepRead(ps.kr, g, k, cy.cycleNo, balls[gi.a], true);   // (reads piece 4: for the next cycle's start)
         }
         if (gi.b >= 0 || !isSurf(gi.s))
            continue;
         const SurfaceShape *const sh = static_cast<const SurfaceShape *>(g.shape[gi.s]);
         SurfaceContact &it = *const_cast<SurfaceContact *>(sh->it);
         SurfaceState &kept = it.Surf(sh->surface);
         ContactMem &km = bodyOf[gi.a]->e->Mem(it.r, sh->surface);   // (the touch's friction memory: the ball's contact list, contact identity P1)
         if (GroupStep::TempAloneOn() && GroupStep::TempAlone().on && g.nb == 1) /* TEMP keptHit: each held plane's row */
            for (int j = 1; j < GroupStep::TempAlone().S.nc; j++) /* TEMP keptHit */
               if (k == GroupStep::TempAlone().kItem[j]) /* TEMP keptHit */
               { /* TEMP keptHit */
                  g_kept.pendHosts[j] = it.r; /* TEMP keptHit */
                  g_kept.pendSurfs[j] = sh->surface; /* TEMP keptHit */
               } /* TEMP keptHit */
         if (GroupStep::TempAloneOn() && GroupStep::TempAlone().on && k == GroupStep::TempAlone().kf && g.nb == 1) /* TEMP alone: the offer's row */
         { /* TEMP */
            g_kept.pendHost = it.r; /* TEMP */
            g_kept.pendSurf = sh->surface; /* TEMP */
            g_kept.pendPb = balls[gi.a]; /* TEMP */
            g_kept.pendE = bodyOf[gi.a]->e; /* TEMP */
         } /* TEMP */
         KeepRead(kept.kr, g, k, cy.cycleNo, balls[gi.a], sh->mp == nullptr || ContactSystem::CycleS() - sh->mp->steppedS <= 1e-9);   // (reads piece 4: for the next cycle's start;
                                                                                                                                       // a part: not advanced alone after, PartAdvance's test)
         kept.keptGap.on = gi.gapHas;   // kept gap (StepListDesign 8.3, s8b): the surface's kept g0, c0 (its own frame) and pieces for the next cycle's start (none: cleared)
         kept.keptGap.g0 = kept.keptGap.on ? gi.gapG0 : 0.0;
         kept.keptGap.R0 = kept.keptGap.on ? gi.gapR0 : 0.0;
         kept.keptGap.c0 = kept.keptGap.on ? gi.gapC0 : V3();
         if (g.PK(gi) == nullptr)   // (its pieces renewed in place through the cycle; an item not bound to them (a mid-step join) or an event-mode cycle: none kept)
            kept.keptGap.ClearPieces();
         // B1 (StepListDesign 15): the touch check's end entries of the cycle's last Accept, kept for the next cycle's first step (a fixed surface; a part's surface: measured
         // there as at any first step, counted); none: null
         if (const GroupStep::Hit *const e = g.EndKept(k); e != nullptr && sh->mp == nullptr)
         {
            kept.endKept.h.Set(*e);
            kept.endKept.c = g.ball[gi.a].c;
            kept.endKept.cycle = cy.cycleNo;
            GroupStep::pieceStats.endKeep[0]++;
         }
         else
         {
            if (e != nullptr)
               GroupStep::pieceStats.endKeep[2]++;
            if (kept.endKept.h != nullptr)
               kept.endKept.Clear();
         }
         kept.keptGap.cycle = cy.cycleNo;
         kept.keptGap.epoch = g_keptEpoch;
         if (sh->mp != nullptr)
         {
            it.touching = sh->surface == 0 ? gi.touching : it.touching || gi.touching;
            km.reff = gi.touching ? gi.reff : 0.0;
            km.kb = gi.touching ? gi.kb : 0.0;
            km.ktb = gi.touching ? gi.ktb : 0.0;
         }
         else if (ring)
         {
            km.reff = gi.touching ? gi.reff : 0.0;   // (a ring's surface: 0, its only one)
            it.touching = hitOn[k];
         }
         else if (gi.touching && !it.touching)
         {
            GroupStep::Hit hp;
            sh->Probe(g.ball[gi.a].c, g.ball[gi.a].R, hp, false);
            const float vn = (float)(-v0[gi.a].Dot(hp.n) / VS);
            const HitObject *const ho = it.r->HitEventObject();
            if ((vn >= cy.hitFloor || (ho != nullptr && ho->m_fe && vn >= ho->m_threshold)) && it.r->HitEventWanted(hp.n))
               cy.partHits.push_back({ it.r, balls[gi.a], vn, Vertex3Ds((float)hp.n.x, (float)hp.n.y, (float)hp.n.z) });
         }
         if (!ring && sh->mp == nullptr)
            it.touching = gi.touching;
         if (!ring && sh->mp == nullptr)   // a cord island: the radius held for the next cycle, as a ring island's (the ring's above)
            km.reff = gi.touching ? gi.reff : 0.0;
         km.touching = gi.touching;
         km.xi = gi.xi;
         km.sm = gi.sm;
         km.ra = gi.ra;
         km.lasting = gi.touching && gi.lasting;
         km.cl = gi.cl;   // (contact identity 2b-1: its contacts at the last accepted step's end; a compact contact's too, compact_contact)
      }
      for (ContactSurfaceHost *const c : cords)
      {
         CordBand &cb = *c->Cord();
         std::vector<HitBall *> &on = cb.onCord;
         for (int i = 0; i < g.nb; i++)
            if (cb.OnCord(i) && std::find(on.begin(), on.end(), balls[i]) == on.end())
               cb.hits.emplace_back(balls[i], (float)(cb.Closing(i, v0[i]) / VS));
         on.clear();
         for (int i = 0; i < g.nb; i++)
            if (cb.OnCord(i))
               on.push_back(balls[i]);
         if (cb.fixed->pathFail > cb.fixed->pathFailTold)   // band_path: no path found (plan question 2: a fault, the step was retaken shorter; rule 8)
         {
            PLOGW << "Rubber " << c->Name() << ": band path found no path, " << cb.fixed->pathFail << " evaluations so far, t=" << g_pplayer->m_time_msec;
            if (cb.fixed->pathFailTold == 0 && g_pplayer->m_liveUI != nullptr)
               g_pplayer->m_liveUI->PushNotification("Rubber " + c->Name() + ": band path found no path", 6000);
            cb.fixed->pathFailTold = cb.fixed->pathFail;
         }
         if (g.books.energySteps > 0)   // none expected: told each time (rule 8)
         {
            cb.fixed->energySteps += g.books.energySteps;
            PLOGW << "Rubber " << c->Name() << ": energy step on the fixed-height cord, " << cb.fixed->energySteps << " so far, t=" << g_pplayer->m_time_msec;
            if (g_pplayer->m_liveUI != nullptr)
               g_pplayer->m_liveUI->PushNotification("Rubber " + c->Name() + ": energy step on the fixed-height cord", 6000);
         }
      }
      cy.steps = (int)g.books.steps;   // this island's own steps, a band's island too (WriteBack adds them to each contact's count; a band island added the last ring island's)
      cy.partHits.insert(cy.partHits.end(), ringParts.begin(), ringParts.end());   // every island, band or ring (a cord island's static touches' events are above, not in ringParts)
      cy.hitEvents.insert(cy.hitEvents.end(), ringPairs.begin(), ringPairs.end());
      if (!ring)   // (the band-island counters, told in the 'Bands:' running line)
      {
         for (int k = 0; k < g.ni; k++)
            s_bandPairCycles += g.item[k].b >= 0 && pairTouched[k] ? 1 : 0;
         s_bandPairEvents += ringPairs.size();
         s_bandPartEvents += ringParts.size();
      }
      if (ring)
      {
         g_last.substeps += cy.steps;
         g_last.maxSteps = std::max(g_last.maxSteps, cy.steps);
      }
      if (!ok)
      {
         PLOGW << "Cord group failed: why " << g.failWhy << " at " << done * 1e6 << " us of " << cy.dt * 1e6 << " us, balls " << g.nb << ", ball 0 at (" << g.ball[0].c.x / U << ", " << g.ball[0].c.y / U << ", " << g.ball[0].c.z / U << ") v " << g.ball[0].v.Length() << " m/s, halvings " << g.books.halvings << ", plate " << (cords.empty() ? 0.0 : cords[0]->Cord()->fixed->phi * 57.29578) << " deg";
         {
            std::string how;
            char s[220];
            g.AppendHalveNotes(how, false);
            for (int k = 0; k < g.ni; k++)
               if (g.item[k].touching)
               {
                  snprintf(s, sizeof s, " item a%d b%d s%d%s", g.item[k].a, g.item[k].b, g.item[k].s, g.item[k].b < 0 && !isSurf(g.item[k].s) ? " post" : "");
                  how += s;
               }
            for (int i = 0; i < g.nb; i++)
            {
               snprintf(s, sizeof s, " ball%d v (%.4f %.4f %.4f) w (%.2f %.2f %.2f)", i, g.ball[i].v.x, g.ball[i].v.y, g.ball[i].v.z, g.ball[i].w.x, g.ball[i].w.y, g.ball[i].w.z);
               how += s;
            }
            for (ContactSurfaceHost *const c : cords)
            {
               const CordFixed::Part &p = *c->Cord()->fixed;
               snprintf(s, sizeof s, " cord %s plate %.3f omega %.3f on0 %d", c->Name().c_str(), p.phi * 57.29578, p.omega, p.OnCord(0) ? 1 : 0);
               how += s;
            }
            PLOGW << "Cord group how:" << how << " (cycle lost: " << g.overWhy << ")";
            if (!g.stopBuf.empty())   // VPX_GROUP_STOP_TRACE=1
               PLOGW << "Cord group stop checks this cycle:\n" << g.stopBuf;
         }
         // A hard step (GroupStepDesign 15): the balls stay as they are for the rest of the cycle and the next cycle tries again from the same state: time is lost, no energy can appear,
         // and nothing goes to stock. If it will not solve for kHeldCycles in a row the cord lets the balls go, which only takes energy away.
         constexpr int kHeldCycles = 20;
         for (ContactSurfaceHost *const c : cords)
         {
            CordBand &cb = *c->Cord();
            if (!cb.warnedHeld)
            {
               cb.warnedHeld = true;
               const std::string msg = "Rubber " + c->Name() + ": a step could not be solved: the ball was held for the rest of the cycle";
               PLOGW << msg;
               g_pplayer->m_liveUI->PushNotification(msg, 6000);
            }
            if (++cb.heldCycles >= kHeldCycles)
            {
               cb.heldCycles = 0;
               c->CordSolveFailed("the group step could not solve a step for 20 cycles: the ball was let go");
            }
         }
      }
      else
         for (ContactSurfaceHost *const c : cords)
         {
            c->Cord()->heldCycles = 0;
         }
      WriteBack(cy, isl);
      // the check's end, every ball of the group: the rise across the cycle, and what the contacts hold now for the next cycle's start and the energy bound
      {
         const V3 grav = CheckGravity();
         checkItems(false);
         bool driven = false;
         double e0 = 0.0, e1 = 0.0, scale = 0.0, top = -1e300;
         const Body *rose = nullptr;
         for (int ib = 0; ib < g.nb; ib++)
            bodyOf[ib]->endPair = 0.0;
         for (int k = 0; k < g.ni; k++)   // what the ball pairs hold now (0 when not touching), half to each ball
            if (g.item[k].b >= 0)
               if (const int rec = pairRecOf(g.item[k].a, g.item[k].b); rec >= 0)
               {
                  Body &A = *bodyOf[g.item[k].a], &B = *bodyOf[g.item[k].b];
                  ContactMem &ps = PairMem(rec);
                  ps.endDepth = A.bs.R + B.bs.R - (A.c - B.c).Length();
                  ps.endHeld = itemJ[(size_t)k];
                  A.endPair += 0.5 * ps.endHeld;
                  B.endPair += 0.5 * ps.endHeld;
               }
         for (int ib = 0; ib < g.nb; ib++)
         {
            Body &w = *bodyOf[ib];
            driven = driven || w.band != nullptr || w.magAcc > 0.0 || (w.held && w.v.Length() > 0.0)   // (a carried ball: the arm, a drive)
               || (w.extBaseVS.Length() > 0.0 && (w.extBaseVS * (1.0 / PHYSICS_STEPTIME_S) - grav).Length() > 0.02 * grav.Length());   // (the nudge)
            double held = 0.0;
            if (w.e != nullptr)
            {
               for (SurfaceContact &it : w.e->Rows())
               {
                  driven = driven || (!it.partOut && it.r->MovingPart() != nullptr);
                  const double v = rowHolds(it, it.endDepth);
                  held += v;
                  it.endHeld = v;
                  // tightness counters: a pair kept in the ball's solve, and whether it touched in this cycle (per kind; diagnostics only)
                  if (!it.partOut)
                  {
                     const ContactMovingPart *const mp = it.r->MovingPart();
                     auto &kc = g_qe.kept[mp != nullptr ? std::string("part ") + typeid(*it.r).name() : it.r->FinderObjIndex() >= 0 ? std::string("static mesh") : std::string("static other")];
                     kc.first++;
                     if (it.cycleTouched || it.touching)
                        kc.second++;
                  }
                  it.cycleTouched = false;
               }
               w.e->endStored = held;
            }
            const double e = (w.held ? 0.0 : BodyMotion(w, grav)) + held + w.endPair;
            e0 += w.eStart;
            e1 += e;
            scale += w.eScale;
            if (e - w.eStart > top)
            {
               top = e - w.eStart;
               rose = &w;
            }
         }
         if (!driven && rose != nullptr && e1 - e0 > std::max(1e-3, 0.01 * scale))
         {
            // the surface it went deepest into, the floor last: the likely cause, for the message
            const SurfaceContact *where = nullptr;
            if (rose->e != nullptr)
               for (const SurfaceContact &it : rose->e->Rows())
                  if (it.endDepth > 0.0 && (where == nullptr || where->r->IsFloor() || (!it.r->IsFloor() && it.endDepth > where->endDepth)))
                     where = &it;
            EnergyRaise("across a cycle", rose->pb, where != nullptr ? where->r->Name() : std::string("no surface"), 0.0, where != nullptr ? where->endDepth : 0.0, e1 - e0);
         }
      }
      if (hasPart)   // rule 8
      {
         static const void *warnedFail = nullptr, *warnedBook = nullptr, *warnedGain = nullptr;
         const double gain = g.Energy(true) - partE0 + g.books.Losses() - g.books.driveJ;   // (reads piece 1: the end's touching items from the last Accept's written results)
         if (!ok && warnedFail != g_pplayer)
         {
            warnedFail = g_pplayer;
            const std::string msg = "Group step: a step with a moving part could not be solved: the rest of that cycle was lost (see vpinball.log)";
            PLOGW << msg;
            g_pplayer->m_liveUI->PushNotification(msg, 6000);
         }
         if (g.books.energySteps > 0 && cords.empty() && warnedBook != g_pplayer)
         {
            warnedBook = g_pplayer;
            std::string msg = "Group step: a step with";
            for (const std::string &n : groupParts())
               msg += " " + n;
            msg += " was taken on energy alone: a net, not expected to fire. Keep vpinball.log and report it";
            g_pplayer->m_liveUI->PushNotification(msg, 6000);
         }
         if (gain > 1e-4 && warnedGain != g_pplayer)
         {
            warnedGain = g_pplayer;
            const std::string msg = "Group step: a moving part's group gained " + std::to_string(gain * 1e3) + " mJ beyond its drives in one cycle, t=" + std::to_string(g_pplayer->m_time_msec);
            PLOGW << msg;
            g_pplayer->m_liveUI->PushNotification(msg, 6000);
         }
      }
      return true;
   }

   // a cord with no ball this cycle: a plate moving by itself, or the path letting go of a ball just gone (GroupStepDesign 8 point 5); dt: seconds
   static void CordAlone(ContactSurfaceHost *const band, const double dt)
   {
      CordBand &cb = *band->Cord();
      if (dt <= 0.0)
         return;
      if (cb.attached && cb.slots.empty() && cb.PlateQuiet() && !band->SlingTriggerPending())
      {
         band->CordBegin();   // (the switches, the driver: nothing to step unless they start something)
         if (cb.PlateQuiet())
            return;
      }
      CordFollow(cb, nullptr, nullptr, 0);
      if (!(cb.attached && cb.slots.empty() && !cb.PlateQuiet()))
         band->CordBegin();
      const bool was = cb.PlateQuiet();
      if (!GroupStep::AdvanceAlone(*cb.fixed, dt, (int)g_pplayer->m_time_msec, 4))
         band->CordSolveFailed("the plate's step could not be solved");
      cb.fixed->PlateRestStep(dt);
      GroupStep::RestWatch::Book(4, was, cb.PlateQuiet());
   }

   // Releases and the pair clean-up of the step, after the free balls have moved and the overlap check has passed
   static void ApplyReleases(Cycle &cy)
   {
      for (const auto &r : cy.releases)
         Release(r.first, r.second);
      cy.releases.clear();
      for (BallContact &e : g_engaged)   // (the records on their holding balls' lists, contact identity P1)
         e.mem.erase(std::remove_if(e.mem.begin(), e.mem.end(), [](const ContactMem &m) { return m.surf == ContactMem::kBallPair && !m.used; }), e.mem.end());
   }

   // The events of the step, then those the parts queued, in the order they happened (a script may move or delete balls: the queue is taken first)
   static void DispatchEvents(Cycle &cy)
   {
      CPROF(Finish);
      for (const BallHit &hv : cy.hitEvents)
      {
         g_pplayer->m_ptable->InvokeBallBallCollisionCallback(hv.a, hv.b, hv.speed);
         g_pplayer->m_pininput.PlayBallBallRumble(hv.speed);
      }
      for (const PartHit &ph : cy.partHits)
      {
         const auto &vb = g_pplayer->m_vball;
         if (std::none_of(vb.begin(), vb.end(), [&](const Ball *b) { return &b->m_hitBall == ph.pb; }))
            continue;   // an earlier event deleted the ball
         g_pplayer->m_pactiveball = ph.pb->m_pBall;
         g_pplayer->m_physics->OnBallWallHit(*ph.pb, ph.normal, ph.speed);
         if (const PhysicsEngine &pe = *g_pplayer->m_physics; pe.HitSpeedEvents())
         {
            ph.pb->m_hitSpeed = ph.speed;   // every surface's first touch (shared_finder P9: a converted part's stock copy no longer sets it), before the part's Hit event below
            if (ph.s->IsPlayfield() && ph.speed >= pe.HitSpeedMin())
               g_pplayer->m_ptable->FireVoidEvent(DISPID_HitEvents_Hit);   // the playfield has no Hit event of its own: the table's
         }
         if (ContactTraceOn())
            PLOGI << "PartHit " << ph.s->Name() << " t=" << g_pplayer->m_time_msec << " speed_ms " << ph.speed * VS << " event " << (ph.s->HitEventObject() != nullptr && ph.s->HitEventObject()->m_fe ? 1 : 0)
                  << " thr " << (ph.s->HitEventObject() != nullptr ? ph.s->HitEventObject()->m_threshold : 0.f);
         if (HitObject *const ho = ph.s->HitEventObject(); ho != nullptr && ho->m_obj != nullptr && ho->m_fe && ph.speed >= ho->m_threshold)
         {
            ho->m_obj->m_currentHitThreshold = ph.speed;
            ho->FireHitEvent(ph.pb);
         }
      }
      cy.hitEvents.clear();
      cy.partHits.clear();
      DrainDeferred();
   }
   static void DrainDeferred()
   {
      if (!g_deferred.empty())
      {
         std::vector<std::function<void()>> q;
         q.swap(g_deferred);
         for (auto &f : q)
            f();
      }
   }
   static Cycle *s_pendingCy;   // the step whose events have not been dispatched yet
   static std::vector<ContactHost *> &Hosts() { return ContactHost::Registry(); }   // (for the snapshot, outside the struct)
   // ---- Pile sleep ([Contact] sleep = 1; runs/2026-11-03-pile-sleep/design.md) ----
   // A group (an island) whose balls have all stayed under sleep_speed_mm_s, in travel and in the surface speed of their spin, for sleep_hold_ms, touching only parts at rest, with every
   // coil current steady and no contact deeper than 0.05 mm, sleeps: its balls keep their place and every contact state (surface shear, ball pairs), their speed and spin go to 0 (a loss
   // of at most the kinetic energy under the line; nothing stored changes), and nothing steps them until a wake. The line is requirement 4.1's 'still' (under 0.1 mm/s).
   struct SleepGroup
   {
      int id = 0;
      std::vector<HitBall *> balls;
      std::vector<ContactMovingPart *> parts;   // the moving parts its balls touch
      std::vector<char> partIdle;              // the part has been seen asleep since: a drive that wakes it then wakes the group
   };
   inline static std::vector<SleepGroup> g_sleep;
   inline static int g_sleepNextId = 1;
   inline static Vertex3Ds g_sleepBase;          // gravity and nudge over one physics step at the last cycle start (U/VPT)
   inline static bool g_sleepBaseKnown = false;
   inline static double g_sleepCycleDt = 0.0;    // the share of this physics cycle the contact steps have covered (s): holds count at the cycle's end only
   inline static int g_sleepLog = 0;             // sleep and wake lines this table start
   inline static bool g_sleepCreepWarned = false, g_sleepDepthWarned = false;
   inline static const void *g_sleepOwner = nullptr;
   static constexpr double kSleepDepthM = 0.05e-3;   // requirement 4.2: a contact deeper than this is a fault to see, not a pile to put to sleep
   static constexpr double kSleepCreepMS = 1e-3;     // the slow-creep notice: a group between the sleep line and 1 mm/s ...
   static constexpr double kSleepCreepS = 5.0;       // ... for this long

   static void SleepTable()
   {
      if (g_sleepOwner == g_pplayer)
         return;
      g_sleepOwner = g_pplayer;
      g_sleep.clear();
      g_sleepNextId = 1;
      g_sleepBaseKnown = false;
      g_sleepCycleDt = 0.0;
      g_sleepLog = 0;
      g_sleepCreepWarned = g_sleepDepthWarned = false;
   }
   static bool SleepLogOk()
   {
      if (g_sleepLog < 1000)
      {
         g_sleepLog++;
         return true;
      }
      if (g_sleepLog++ == 1000)
         PLOGI << "Pile sleep: further sleep and wake lines this table start are not logged";
      return false;
   }
   static void SleepNotice(const std::string &msg)
   {
      PLOGW << msg;
      if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(msg, 8000);
   }
   static bool SameV(const Vertex3Ds &a, const Vertex3Ds &b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
   static bool PartQuiet(const ContactMovingPart *mp) { return mp->Sleeping() || mp->AtRest(); }

   static void SleepWakeGroup(const size_t gi, const char *cause)
   {
      SleepGroup &g = g_sleep[gi];
      for (ContactMovingPart *const mp : g.parts)
         mp->restTouched = false;
      if (SleepLogOk())
         PLOGI << "Pile sleep: wake group " << g.id << " (" << g.balls.size() << " balls) at t=" << g_pplayer->m_time_msec << " ms: " << cause;
      for (HitBall *const pb : g.balls)
      {
         pb->m_sleepGroup = 0;
         pb->m_sleepHoldS = 0.0;
         pb->m_sleepCreepS = 0.0;
      }
      g_sleep.erase(g_sleep.begin() + (long)gi);
   }
   static void SleepWakeBall(const HitBall *pb, const char *cause)
   {
      if (pb == nullptr || pb->m_sleepGroup == 0)
         return;
      for (size_t gi = 0; gi < g_sleep.size(); gi++)
         if (g_sleep[gi].id == pb->m_sleepGroup)
         {
            SleepWakeGroup(gi, cause);
            return;
         }
   }
   // Something no step did: a ball moved, given a speed or spin, captured, or put somewhere (a script, the driver, a kicker, a stock collision)
   static const char *SleepMoved(const SleepGroup &g)
   {
      for (const HitBall *const pb : g.balls)
      {
         if (KickerHold::Held(pb))
            return "ball held by a kicker";
         if (!SameV(pb->m_d.m_pos, pb->m_sleepPos))
            return "ball moved outside the step";
         if (!SameV(pb->m_d.m_vel, Vertex3Ds(0.f, 0.f, 0.f)) || !SameV(pb->m_angularmomentum, Vertex3Ds(0.f, 0.f, 0.f)))
            return "ball given a speed or spin outside the step";
         if (std::find(g_placed.begin(), g_placed.end(), pb) != g_placed.end())
            return "ball placed";
      }
      return nullptr;
   }
   // A part the balls touch that a drive woke or that moved; a part not at rest that can reach a ball of the group within the cycle by the energy reach (the rule of PartsInSolve):
   // its gap to the ball less its own move (EnergyMove with no feed: its kinetic energy and drives) within the ball's own travel (LoneReach) (<=)
   static const char *SleepParts(SleepGroup &g, const double dt)
   {
      for (size_t k = 0; k < g.parts.size(); k++)
      {
         ContactMovingPart *const mp = g.parts[k];
         mp->restTouched = true;   // (a ball asleep on it: the part does not sleep, and the pile stays asleep while the part does not move)
         if (mp->Sleeping())
            g.partIdle[k] = 1;
         else if (g.partIdle[k])
            return "a part it touches was driven";
         else if (!mp->AtRest())
            return "a part it touches moved";
      }
      std::vector<double> travel(g.balls.size(), -1.0);   // each ball's travel over the cycle (LoneReach), found when a part needs it
      for (ContactHost *const o : ContactHost::Registry())
      {
         ContactMovingPart *const mp = o->MovingPart();
         if (mp == nullptr || PartQuiet(mp))
            continue;
         for (size_t b = 0; b < g.balls.size(); b++)
         {
            HitBall *const pb = g.balls[b];
            if (travel[b] < 0.0)
            {
               Cycle cy;
               LoneReach(cy, EnsureOne(pb), pb, dt);
               travel[b] = std::max(cy.bodies[0].reachS, 0.0);
            }
            Body s;
            LoadBody(s, pb);
            LoadState(s);
            mp->SetBall(s.bs);
            if (-mp->Probe(s.c).delta - mp->EnergyMove(s.c, 0.0, dt, nullptr) <= travel[b])
               return "a moving part can reach it";
         }
      }
      // a cord that can move this cycle (its plate can, or balls hold it) wakes a sleeping ball it can reach, by the take's own test (BandQueryGap <= the ball's travel); the
      // held balls' travels are their last cycle's (BallContact::reachS)
      for (ContactHost *const o : ContactHost::Registry())
      {
         ContactSurfaceHost *const band = o->m_set.band && o->m_enabled ? o->BandHost() : nullptr;
         if (band == nullptr || !band->CordModel() || !band->CordOn())
            continue;
         std::vector<double> dNow, push;
         bool held = false;
         for (auto *const ball : g_pplayer->m_vball)
            if (ball->m_hitBall.m_bandOwner == band || (ball->m_hitBall.m_contact != nullptr && std::find(ball->m_hitBall.m_contact->bandsMore.begin(), ball->m_hitBall.m_contact->bandsMore.end(), band) != ball->m_hitBall.m_contact->bandsMore.end()))
            {
               const HitBall &h = ball->m_hitBall;
               held = true;
               band->Cord()->fixed->SpanPush(OwnC(&h), (double)h.m_d.m_radius * U, h.m_contact != nullptr ? h.m_contact->reachS : 0.0, dNow, push);
            }
         if (!held && band->Cord()->fixed->PlateMoveM(dt) <= 0.0)
            continue;   // a cord at rest with nothing to move it: the sleeping balls are where they were when they slept
         for (size_t b = 0; b < g.balls.size(); b++)
         {
            HitBall *const pb = g.balls[b];
            if (travel[b] < 0.0)
            {
               Cycle cy;
               LoneReach(cy, EnsureOne(pb), pb, dt);
               travel[b] = std::max(cy.bodies[0].reachS, 0.0);
            }
            Body s;
            LoadBody(s, pb);
            LoadState(s);
            if (BandQueryGap(band, s.c, s.bs.R, dNow, push, dt) <= travel[b])
               return "a band can reach it";
         }
      }
      return nullptr;
   }
   // Once per cycle, before the magnets and the balls' velocity update: gravity and nudge, coil currents, moves outside the step, parts
   static void SleepStart()
   {
      if (!ContactSettings::Get().sleep || g_pplayer == nullptr)
         return;
      SleepTable();
      g_sleepCycleDt = 0.0;
      if (g_pplayer->m_vball.empty())
         return;
      const Vertex3Ds base = g_pplayer->m_vball[0]->m_hitBall.ExternalVelocityIncrement(false);
      const bool baseChanged = g_sleepBaseKnown && !SameV(base, g_sleepBase);
      g_sleepBase = base;
      g_sleepBaseKnown = true;
      const bool steady = Magnets::CurrentSteady();
      if (baseChanged || !steady)   // a hold counts only under the same gravity, nudge and currents
         for (auto *const ball : g_pplayer->m_vball)
            if (baseChanged || ball->m_hitBall.m_magnetic)
               ball->m_hitBall.m_sleepHoldS = 0.0;
      for (size_t gi = 0; gi < g_sleep.size();)
      {
         SleepGroup &g = g_sleep[gi];
         const char *cause = baseChanged ? "gravity or nudge changed" : nullptr;
         if (cause == nullptr && !steady)
            for (const HitBall *const pb : g.balls)
               if (pb->m_magnetic)
                  cause = "a coil current changes";
         if (cause == nullptr)
            cause = SleepMoved(g);
         if (cause == nullptr)
            cause = SleepParts(g, PHYSICS_STEPTIME_S);
         if (cause != nullptr)
            SleepWakeGroup(gi, cause);
         else
            gi++;
      }
   }
   // At each contact step, before the gather: moves outside the step since the last one, an awake ball within reach (the islands' own test); the pairs of sleeping
   // balls are kept
   static void SleepInStep(Cycle &cy)
   {
      SleepTable();
      g_sleepCycleDt += cy.dt;
      for (size_t gi = 0; gi < g_sleep.size();)
         if (const char *const cause = SleepMoved(g_sleep[gi]))
            SleepWakeGroup(gi, cause);
         else
            gi++;
      for (bool woke = !g_sleep.empty(); woke;)
      {
         woke = false;
         // ball pair reach: the islands' reach (ReachLinks, EnergyReach) with the groups not built yet, all awake balls as one group: the energy of every awake ball can reach an
         // awake ball, J (spin included), and their forces, m/s2 (gravity, nudge and a magnet's pull, as Sources::ReachAcc); a sleeping ball's travel is 0
         double eAwake = 0.0, aAwake = 0.0;
         for (auto *const a : g_pplayer->m_vball)
         {
            const HitBall &h = a->m_hitBall;
            if (h.m_sleepGroup == 0 && !KickerHold::Held(&h))
            {
               const V3 v = OwnV(&h), am = OwnW(&h) * ((double)h.Inertia() * DEFAULT_STEPTIME_S);   // (the owned state; am: the spin as angular momentum, VPX units)
               eAwake += 0.5 * (h.m_d.m_mass * ContactSystem::kMassUnitKg * v.Dot(v) + am.Dot(am) / h.Inertia() * ContactSystem::kMassUnitKg * VS * VS);
               const Vertex3Ds g = h.ExternalVelocityIncrement(false);
               aAwake += V3(g.x * VS, g.y * VS, g.z * VS).Length() / PHYSICS_STEPTIME_S;
               if (h.m_magnetic && Magnets::Active())
               {
                  const Vertex3Ds am = h.ExternalVelocityIncrement(true);
                  aAwake += V3((am.x - g.x) * VS, (am.y - g.y) * VS, (am.z - g.z) * VS).Length() / PHYSICS_STEPTIME_S;
               }
            }
         }
         for (auto *const a : g_pplayer->m_vball)
         {
            const HitBall *const pa = &a->m_hitBall;
            if (pa->m_sleepGroup != 0 || KickerHold::Held(pa))
               continue;
            const double ra = (double)pa->m_d.m_radius * U;
            const double reach = EnergyReach(0.0, eAwake, pa->m_d.m_mass * ContactSystem::kMassUnitKg, aAwake, cy.dt);
            for (auto *const b : g_pplayer->m_vball)
            {
               const HitBall *const pb = &b->m_hitBall;
               if (pb->m_sleepGroup == 0)
                  continue;
               const double gap = (OwnC(pa) - OwnC(pb)).Length() - ra - (double)pb->m_d.m_radius * U;
               if (gap <= reach)   // the islands' energy pairing (a gap equal to the reach can meet)
               {
                  SleepWakeBall(pb, "an awake ball within reach");
                  woke = true;
               }
            }
         }
      }
      for (BallContact &e : g_engaged)   // (the records on their holding balls' lists, contact identity P1)
         for (ContactMem &p : e.mem)
            if (p.surf == ContactMem::kBallPair && p.pa != nullptr && p.pb != nullptr && p.pa->m_sleepGroup != 0 && p.pb->m_sleepGroup != 0)
               p.used = true;
   }
   // After an island's step: its balls' holds at the cycle's end, the slow-creep notice, and the sleep itself
   static void SleepConsider(Cycle &cy, const ContactSystem::Islands::Island &isl)
   {
      const ContactSettings &cs = *cy.cs;
      if (!cs.sleep || g_sleepCycleDt < PHYSICS_STEPTIME_S * (1.0 - 1e-6))   // (a step shorter than a whole cycle: a ball still carries the rest of the cycle's gravity)
         return;
      const double vs = cs.sleepSpeedMmS * 1e-3, hold = cs.sleepHoldMs * 1e-3;
      bool ok = true, bandKick = false, partBlock = false;
      double vmax = 0.0, spinMax = 0.0, minHold = 1e9;
      for (const int i : isl.members)
      {
         const Body &b = cy.bodies[i];
         HitBall *const pb = b.pb;
         Body s;
         LoadBody(s, pb);
         LoadState(s);
         const double v = s.v.Length(), spin = s.w.Length() * s.bs.R;
         vmax = std::max(vmax, v);
         spinMax = std::max(spinMax, spin);
         pb->m_sleepHoldS = std::max(v, spin) < vs ? pb->m_sleepHoldS + PHYSICS_STEPTIME_S : 0.0;
         minHold = std::min(minHold, pb->m_sleepHoldS);
         if (b.band != nullptr || pb->m_bandOwner != nullptr || KickerHold::Held(pb))
            bandKick = true;
         if (pb->m_contact != nullptr)
            for (const SurfaceContact &it : pb->m_contact->Rows())
               if (const ContactMovingPart *const mp = it.r->MovingPart(); mp != nullptr && !PartQuiet(mp))
                  partBlock = true;
      }
      ok = minHold >= hold - 1e-9 && !bandKick && !partBlock;
      const double vtop = std::max(vmax, spinMax);
      for (const int i : isl.members)
      {
         HitBall *const pb = cy.bodies[i].pb;
         pb->m_sleepCreepS = vtop >= vs && vtop < kSleepCreepMS ? pb->m_sleepCreepS + PHYSICS_STEPTIME_S : 0.0;
         if (pb->m_sleepCreepS > kSleepCreepS && !g_sleepCreepWarned)
         {
            g_sleepCreepWarned = true;
            std::ostringstream os;
            os << "Pile sleep: a group of " << isl.members.size() << " balls has crept at " << vtop * 1e3 << " mm/s (between " << cs.sleepSpeedMmS << " and 1 mm/s) for over 5 s at t=" << g_pplayer->m_time_msec
               << " ms: it never comes to rest (requirement 4.1)";
            SleepNotice(os.str());
         }
      }
      const auto whyNot = [&](const char *stage, const double deepM)
      {
         if (vtop >= vs)
            return;
         static std::vector<std::pair<const HitBall *, uint32_t>> last;   // per group (its first ball), when it was last logged
         const HitBall *const key = cy.bodies[isl.members[0]].pb;
         const uint32_t now = g_pplayer->m_time_msec;
         auto at = std::find_if(last.begin(), last.end(), [key](const std::pair<const HitBall *, uint32_t> &p) { return p.first == key; });
         if (at != last.end() && now - at->second < 1000)
            return;
         if (at != last.end())
            at->second = now;
         else if (last.size() < 64)
            last.emplace_back(key, now);
         std::ostringstream os;
         os << "Pile sleep: a group of " << isl.members.size() << " balls under the speed line is not asleep at t=" << now << " ms, held by: " << stage << ". Worst speed " << vmax * 1e3
            << " mm/s, worst spin surface speed " << spinMax * 1e3 << " mm/s (line " << cs.sleepSpeedMmS << "), shortest hold " << minHold * 1e3 << " ms (need " << cs.sleepHoldMs << "), band or kicker "
            << (int)bandKick << ", coil currents steady " << (int)Magnets::CurrentSteady() << ", deepest contact " << deepM * 1e6 << " um (-1 = not checked)";
         std::vector<const ContactMovingPart *> seen;
         for (const int i : isl.members)
            if (const BallContact *const e = cy.bodies[i].pb->m_contact)
               for (const SurfaceContact &it : e->Rows())
                  if (const ContactMovingPart *const mp = it.r->MovingPart(); mp != nullptr && !PartQuiet(mp) && std::find(seen.begin(), seen.end(), mp) == seen.end())
                  {
                     seen.push_back(mp);
                     double mv = 0.0, sp = 0.0;
                     os << "; part not at rest at (" << mp->Origin().x << ", " << mp->Origin().y << ") m: ";
                     if (mp->RestNumbers(mv, sp))
                        os << "moved " << mv * 1e9 << " nm over its last cycle (AtRest limit 1 nm), surface speed " << sp * 1e6 << " um/s (limit 1 um/s), ";
                     os << mp->StateNote();
                  }
         PLOGI << os.str();
      };
      const bool steady = Magnets::CurrentSteady();
      if (!ok || !steady)
      {
         whyNot(minHold < hold - 1e-9 ? "the hold" : bandKick ? "a band or kicker" : partBlock ? "a moving part not at rest" : "a coil current not steady", -1.0);
         return;
      }
      // no contact deeper than requirement 4.2 allows: a pile held that deep is a fault to see, not to hide
      double deep = 0.0;
      for (size_t a = 0; a < isl.members.size(); a++)
      {
         Body s;
         LoadBody(s, cy.bodies[isl.members[a]].pb);
         LoadState(s);
         for (size_t b = a + 1; b < isl.members.size(); b++)
         {
            Body t;
            LoadBody(t, cy.bodies[isl.members[b]].pb);
            LoadState(t);
            deep = std::max(deep, s.bs.R + t.bs.R - (s.c - t.c).Length());
         }
         if (s.pb->m_contact != nullptr)
            for (const SurfaceContact &it : s.pb->m_contact->Rows())
            {
               const ContactProf::Stage profStage(ContactProf::StLoadState);   // P3a profile: the calling stage of the checks here (diagnostics only)
               const TubeProbe pr = it.r->Probe(s.bs, it, s.c);
               if (pr.overlap)
                  deep = std::max(deep, pr.delta);
            }
      }
      if (deep > kSleepDepthM)
      {
         whyNot("the depth guard", deep);
         if (!g_sleepDepthWarned)
         {
            g_sleepDepthWarned = true;
            std::ostringstream os;
            os << "Pile sleep: a group of " << isl.members.size() << " balls at rest holds a contact " << deep * 1e3 << " mm deep (limit 0.05 mm) at t=" << g_pplayer->m_time_msec << " ms: it is not put to sleep";
            SleepNotice(os.str());
         }
         return;
      }
      SleepGroup g;
      g.id = g_sleepNextId++;
      for (const int i : isl.members)
      {
         HitBall *const pb = cy.bodies[i].pb;
         g.balls.push_back(pb);
         if (pb->m_contact != nullptr)
            for (const SurfaceContact &it : pb->m_contact->Rows())
               if (ContactMovingPart *const mp = it.r->MovingPart(); mp != nullptr && std::find(g.parts.begin(), g.parts.end(), mp) == g.parts.end())
                  g.parts.push_back(mp);
         WriteBall(pb, OwnC(pb), V3(), V3());   // (the engine's write: the owned state stops with its floats)
         pb->m_sleepPos = pb->m_d.m_pos;
         pb->m_sleepGroup = g.id;
         pb->m_sleepCreepS = 0.0;
      }
      g.partIdle.assign(g.parts.size(), 0);
      if (SleepLogOk())
         PLOGI << "Pile sleep: group " << g.id << " (" << g.balls.size() << " balls, " << g.parts.size() << " moving parts) sleeps at t=" << g_pplayer->m_time_msec << " ms, max speed " << vmax * 1e3
               << " mm/s, max spin surface speed " << spinMax * 1e3 << " mm/s, deepest contact " << deep * 1e6 << " um";
      g_sleep.push_back(std::move(g));
   }

   static bool PreventOn()   // point 1 of the overlap standard; VPX_PREVENT=0 switches it off (test only)
   {
      static const bool on = []() { const char *const e = getenv("VPX_PREVENT"); return !(e != nullptr && atoi(e) == 0); }();
      return on;
   }
   static void CheckOverlaps(float hittime);   // hittime: engine time units
   static void SeatKeepsOthers(const std::vector<SurfaceContact> &items, const ContactSurface *self, const BallSI &bs, const V3 &c0, V3 &c);
   // The surfaces a ball at its position may touch, as an engagement (EngageImpl) or the start-up pass takes them; none of them touching yet. c: the ball's centre (m), for the finder's query.
   static void GatherItems(const HitBall *pb, const BallSI &bs, const V3 &c, std::vector<SurfaceContact> &items);
   static void DispatchPending()
   {
      if (s_pendingCy != nullptr)
      {
         Cycle &cy = *s_pendingCy;
         s_pendingCy = nullptr;
         ApplyReleases(cy);
         DispatchEvents(cy);
      }
      else
         DrainDeferred();
   }
};
ContactSystemImpl::Cycle *ContactSystemImpl::s_pendingCy = nullptr;

void ContactProfCensus(const ContactSurface *s, bool empty, size_t cand);

// dt: the time to step, seconds
void ContactSystemImpl::StepBalls(const double dt)
{
   GroupStep::TempAnyMs() = g_pplayer->m_time_msec; /* TEMP anyhit: the A rows' time */
   DispatchPending();   // (the engine dispatches after every step; this keeps a step that was not followed by one from losing its events)
   g_last = ContactSystem::CycleStats();
   if (g_engaged.empty() && g_pplayer->m_vball.empty())   // (every ball is stepped here, held or free)
      return;
   if (dt <= 0.0)
      return;
   if (GroupStep::TempAloneOn()) /* TEMP alone: a kept ball's cycle, before the gather and the grouping */
   { /* TEMP */
      GroupStep::TempAlone().on = false; /* TEMP */
      g_kept.pendPb = nullptr; /* TEMP */
      for (auto &ph : g_kept.pendHosts) /* TEMP keptHit */
         ph = nullptr; /* TEMP keptHit */
      if (TempAloneCycle(dt)) /* TEMP */
         return; /* TEMP */
   } /* TEMP */
   static Cycle cy;   // buffers are reused between cycles
   cy.cycleNo = g_contactCycle;   // (what is computed once this cycle is kept with this number, ReadsDesign 6)
   cy.dt = dt;
   cy.cs = &ContactSettings::Get();
   cy.bodies.clear();
   cy.releases.clear();
   cy.hitEvents.clear();
   cy.partHits.clear();
   cy.hitFloor = std::min(0.5f, g_pplayer->m_physics->HitSpeedMin());
   for (BallContact &e : g_engaged)   // (the ball pairs' records on their holding balls' lists, contact identity P1)
      for (ContactMem &p : e.mem)
         if (p.surf == ContactMem::kBallPair)
            p.used = false;
   cy.rpBall = RubberParams();
   cy.rpBall.eMpa = cy.cs->ballEMpa * 0.5;
   cy.rpBall.nu = cy.cs->ballNu;
   cy.rpBall.alphaSPerM = cy.cs->ballAlpha;
   cy.rpBall.mu = cy.cs->ballMu;
   cy.rpBall.tanDelta = cy.cs->ballTanDelta;
   cy.rpBall.rollingMu = 0.0;
   cy.rpBall.normalLoss = cy.cs->ballTanDelta > 0.0;

   CPROF(StepBalls);
   if (cy.cs->sleep)
      SleepInStep(cy);
   static const bool timed = getenv("VPX_CONTACT_TIMING") != nullptr && *getenv("VPX_CONTACT_TIMING") != 0;
   uint64_t tp = timed ? usec() : 0;
   auto lap = [&](int &acc) { if (timed) { const uint64_t t = usec(); acc += (int)(t - tp); tp = t; } };
   EnsureEntries();   // one entry per ball: every ball in play has its entry before the gather
   g_qe.cycles++;
   static uint32_t nextLogMs = 10000;
   if (g_pplayer->m_time_msec < nextLogMs - 10000)   // (a new table)
      nextLogMs = 10000;
   if (g_pplayer->m_time_msec >= nextLogMs)   // the counters' running totals every 10 s of table time (the bench stops before the table's end)
   {
      nextLogMs = g_pplayer->m_time_msec - g_pplayer->m_time_msec % 10000 + 10000;
      QueryEngageLog("running");
      PLOGI << "Bands: " << s_bandBallCycles << " ball-cycles held by a band, " << s_bandSecond << " second-band takes, " << s_bandPairCycles << " band-island pair cycles, " << s_bandPairEvents << " band-island pair events, "
              << s_bandPartEvents << " band-island part events";
      if (PairCheckOn())
         PLOGI << "Pair check (VPX_PAIR_CHECK): " << s_pairCheckTests << " every-pair tests, " << s_pairCheckMissed << " pairs the sorted list missed";
   }
   PushUnfreezeMoved();   // (reads piece 5: a ball the push-out's net holds, moved by the script since: let go, its placement pushed out below)
   GatherBalls(cy);
   FindIslands(cy);
   CullCheck(cy);   // (the part cull, check mode only: the parts it left out against the full test)
   GatherStatic(cy);   // (the energy reach: each ball's static mesh query at its travel from the grouping)
   if (PushOut(cy))   // reads piece 5 (ReadsDesign 1): a ball found inside moved out (or held by the net): the gather again at the new places
   {
      cy.bodies.clear();
      GatherBalls(cy);
      cy.regather = true;
      FindIslands(cy);
      cy.regather = false;
      CullCheck(cy);
      GatherStatic(cy);
   }
   PairRecords(cy);
   lap(g_last.gatherUs);
   g_last.bodies = (int)cy.bodies.size();
   g_last.islands = (int)cy.islands.count;
   for (size_t ii = 0; ii < cy.islands.count; ii++)
   {
      const ContactSystem::Islands::Island &isl = cy.islands.list[ii];
      if (IslandHasCord(cy, isl))
      {
         CordIsland(cy, isl);   // (the energy check's start and end inside, ReadsDesign 5)
         lap(g_last.substepUs);
         continue;
      }
      // Every other island goes to the group step (a moving part, a rubber in reach, a held ball with nothing in reach, free balls near each other): one contact path for
      // every ball. A step it cannot solve loses the rest of that cycle (CordIsland), as with a moving part; there is no other path to retake it on.
      CordIsland(cy, isl, true);
      lap(g_last.substepUs);
      SleepConsider(cy, isl);
   }
   if (GroupStep::TempAloneOn()) /* TEMP alone */
      TempAloneEnter(dt); /* TEMP */
   ReachClear();
   s_pendingCy = &cy;   // its events are dispatched by ContactSystem::Dispatch, after the free balls have moved
   lap(g_last.writeUs);
   if (ContactProf::On())
   {
      static int calls = 0;
      static const int period = []() { const char *const e = getenv("VPX_CONTACT_PROFILE"); const int n = e != nullptr ? atoi(e) : 0; return n > 1 ? n : 5000; }();   // VPX_CONTACT_PROFILE=<n>: a dump every n step calls
      if (++calls % period == 0)
         ContactProf::Dump("periodic");
   }
}


// ---- Proximity engagement ---------------------------------------------------------------------------------------------------------------------------------------------
// A free ball that can touch a surface this cycle is taken into the contact before the cycle's Step: the surface is engaged when the ball is within its release gap, or
// closing on it faster than it can cross the gap in two cycles (reach 2 vn dt + the release gap; a ball released at the gap, receding, is not taken back). The first touch is
// then found by the substeps, and the part's hit event is queued from there (PartHit).
// A band takes its balls by their energy query (BandQuery). dt: the cycle in seconds.
void ContactSystemImpl::EngageNear(const double dt)
{
   CPROF(EngageNear);
   const ContactProf::Stage profStage(ContactProf::StEngageNear);   // P3a profile: the calling stage of the checks here (diagnostics only)
   ContactProf::Cycle();
   {
      // one entry per ball: a ball that entered play since the last step (made or moved in by the driver, the script or a kicker) has its entry and its first query here, before
      // the Step of its first cycle: one contact path for every surface that touches a ball, from its first instant. Its reach is the cycle's own energy reach
      // (ReachLinks / ReachEnergy on a cycle of this one ball: its own kinetic energy and spin, gravity + nudge + magnets (ReachAcc), the drive work of every moving part in reach
      // (the part-1 rules: each one a candidate); a new ball holds no stored energy and is in no ball pair yet), then the cycle's own query and gather (GatherStatic).
      // Only this ball's entry is written; the cycle's Step groups it with the others and regathers it as every ball.
      for (auto *const ball : g_pplayer->m_vball)
      {
         HitBall *const pb = &ball->m_hitBall;
         if (pb->m_contact != nullptr || !PairEligible(pb) || KickerHold::Held(pb))
            continue;
         BallContact &e = EnsureOne(pb);
         TableQueryBall(e, pb, V3(), pb->m_d.m_pos, (double)pb->m_d.m_radius * U, -1.0);   // no bound (a new ball's first query): every enabled object a candidate,
         TablePart1(e, pb->m_d.m_pos, pb->m_d.m_radius, -1.0);                              // the part-1 rules on the table
         Cycle cy;
         LoneReach(cy, e, pb, dt);
         GatherStatic(cy);
      }
   }
}

// ---- Engagement: which balls the contact system holds ----------------------------------------------------------------------------------------------------------------
// A seat is a position move: it does no work, so it may store nothing (no stored energy without the work that stored it). It may not press the ball deeper into any other surface of its contact than
// it was at c0: that depth is taken back along that surface's normal, and the next pass of the seat goes on along the surface.
void ContactSystemImpl::SeatKeepsOthers(const std::vector<SurfaceContact> &items, const ContactSurface *const self, const BallSI &bs, const V3 &c0, V3 &c)
{
   for (const SurfaceContact &it : items)
   {
      if (it.r == self || it.r == nullptr || it.outRow)   // (contact table: a free slot or a row out of the solve)
         continue;
      const TubeProbe p1 = it.r->Probe(bs, it, c);
      if (!p1.overlap)
         continue;
      const TubeProbe p0 = it.r->Probe(bs, it, c0);
      const double more = p1.delta - (p0.overlap ? p0.delta : 0.0);
      if (more > 1e-6)
         c = c + p1.normal * more;
   }
}

void ContactSystem::ShoveKeepsOthers(const HitBall *const pb, Vertex3Ds &delta)
{
   if (pb->m_contact == nullptr)
      return;
   BallSI bs;
   bs.R = (double)pb->m_d.m_radius * U;
   const Vertex3Ds &p = pb->m_d.m_pos;
   const V3 c0((double)p.x * U, (double)p.y * U, (double)p.z * U);
   V3 c = c0 + V3((double)delta.x * U, (double)delta.y * U, (double)delta.z * U);
   for (int pass = 0; pass < 3; pass++)
      ContactSystemImpl::SeatKeepsOthers(pb->m_contact->items, nullptr, bs, c0, c);
   delta = Vertex3Ds((float)((c.x - c0.x) / U), (float)((c.y - c0.y) / U), (float)((c.z - c0.z) / U));
}

void ContactSystem::SeatKeepsOthers(const HitBall *const pb, const ContactSurface *const self, const RubberContact::BallSI &bs, const RubberContact::V3 &c0, RubberContact::V3 &c)
{
   if (pb->m_contact != nullptr)
      ContactSystemImpl::SeatKeepsOthers(pb->m_contact->items, self, bs, c0, c);
}

void ContactSystemImpl::GatherItems(const HitBall *const pb, const BallSI &bs, const V3 &c, std::vector<SurfaceContact> &items)
{
   using namespace RubberContact;
   const Vertex3Ds posStart = pb->m_d.m_pos;
   const float reach = pb->m_d.m_radius + 20.0f;   // VPX units: the ball radius plus what it can travel during a hit
   // shared finder: the static mesh hosts come from a query at the engagement, radius R + 20 U (the reach above, to a face instead of the host's box); kept in the registry's order
   thread_local std::vector<ContactHost *> hosts;
   hosts.clear();
   // the path test: the query's size is the one reach rule (ContactReachM; the acceleration unknown at engagement: 0, the inside check re-queries past it); 0 = 20 U as before
   ContactSurfaceHost::FinderQueryAt(pb, c, bs.R, ContactReachM(V3((double)pb->m_d.m_vel.x * VS, (double)pb->m_d.m_vel.y * VS, (double)pb->m_d.m_vel.z * VS).Length(), 0.0, PHYSICS_STEPTIME_S));
   ContactSurfaceHost::FinderHosts(pb, hosts);
   for (ContactHost *const o : ContactHost::Registry())
      if (o->FinderObjIndex() < 0)
         hosts.push_back(o);
   std::stable_sort(hosts.begin(), hosts.end(), [](const ContactHost *a, const ContactHost *b) { return a->m_tableIdx < b->m_tableIdx; });
   hosts.erase(std::unique(hosts.begin(), hosts.end()), hosts.end());
   for (ContactHost *const o : hosts)
   {
      const bool mesh = o->FinderObjIndex() >= 0;
      if (!o->m_enabled || !o->m_set.contact)
         continue;
      if (o->m_set.band)
         continue;   // the band rubbers are the band model's: as a rigid surface contact they would stop the ball before the band could deflect (as the table rules)
      const FRect3D &bb = o->m_hitBBox;
      if (!mesh && (posStart.x < bb.left - reach || posStart.x > bb.right + reach || posStart.y < bb.top - reach || posStart.y > bb.bottom + reach
          || posStart.z < bb.zlow - reach || posStart.z > bb.zhigh + reach))
         continue;
      SurfaceContact it;
      it.r = o;
      it.rp = o->m_set.ToParams();
      it.hLayer = o->LayerM();
      it.touching = false;   // a surface found by proximity gets its hit event from the first touch
      items.push_back(it);
   }
   ContactSurfaceHost::FinderBind(pb, items, false);   // the mesh items read the engagement query's faces (their Refresh below does nothing; the inside check re-queries as the seat moves the ball)
}

// A ball a band takes with no entry of its own yet (EngageBand, the one caller): an entry with the surfaces near it, no seat. It leaves when it is clear of every surface and receding.
bool ContactSystemImpl::EngageImpl(HitBall *const pb)
{
   CPROF(EngageImpl);
   const ContactProf::Stage profStage(ContactProf::StEngageImpl);   // P3a profile: the calling stage of the checks here (diagnostics only)
   using namespace RubberContact;
   if (pb->m_bandOwner != nullptr || pb->m_contact != nullptr || KickerHold::Held(pb))
      return false;   // (a ball held in a kicker, parked or carried, belongs to the kicker: KickerDesign 1h)
   BallContact rb;
   rb.ball = pb;
   BallSI bs;
   bs.R = (double)pb->m_d.m_radius * U;
   const Vertex3Ds posStart = pb->m_d.m_pos;
   OwnLoad(pb);   // (the owned state: its floats only for a ball with no state yet)
   V3 c = OwnC(pb);
   const V3 v = OwnV(pb);
   GatherItems(pb, bs, c, rb.items);   // (no seat: the band holds the ball where it is)
   WriteBall(pb, c, v, OwnW(pb));   // (the engine's write)
   rb.vin = v;
   rb.win = OwnW(pb);
   rb.posStart = posStart;
   if (ContactTraceOn())
      PLOGI << "ContactEngage band t=" << g_pplayer->m_time_msec << " how band speed " << v.Length() << " vn_in " << rb.vin.Length() << " pos " << posStart.x << ' ' << posStart.y << ' ' << posStart.z << " delta0_um " << rb.delta0 * 1e6
            << " rewind_us " << rb.rewound * 1e6 << [&]() { std::string s; for (const SurfaceContact &it : rb.items) if (ContactMovingPart *const mp = it.r->MovingPart()) s += " [" + it.r->Name() + " " + mp->StateNote() + "]"; return s; }() << " flip_clear " << g_pplayer->m_physics->FlipperClearance(pb->m_d, kFlipperHorizonVpt) << g_pplayer->m_physics->FlipperDebug(pb->m_d, kFlipperHorizonVpt) << " rubbers " << rb.items.size() << " pos " << pb->m_d.m_pos.x << ' ' << pb->m_d.m_pos.y << ' ' << pb->m_d.m_pos.z;
   g_engaged.push_back(rb);
   pb->m_contact = &g_engaged.back();
   return true;
}

void ContactSystemImpl::Release(HitBall *const ball, const char *why, const bool remove)
{
   if (ball->m_contact == nullptr)
      return;
   const auto itE = std::find_if(g_engaged.begin(), g_engaged.end(), [ball](const BallContact &r) { return &r == ball->m_contact; });
   if (itE == g_engaged.end())
      return;
   while (itE->band != nullptr && ball->m_bandOwner == itE->band)   // (each band that holds it, the next one becoming the first)
   {
      ContactSurfaceHost *const first = itE->band;
      first->BandRelease(ball, why);   // clears itE->band and the ball's band owner
      if (itE->band == first)
         break;
   }
   itE->band = nullptr;
   itE->bandsMore.clear();
   const BallContact e = *itE;
   ContactHost *const host = e.host;
   if (getenv("VPX_RUBBERS_LOG"))
   {
      using namespace RubberContact;
      const double inertiaU = (double)ball->Inertia();
      const double wScale = 1.0 / (inertiaU * DEFAULT_STEPTIME_S);
      const V3 v((double)ball->m_d.m_vel.x * VS, (double)ball->m_d.m_vel.y * VS, (double)ball->m_d.m_vel.z * VS);
      const V3 w((double)ball->m_angularmomentum.x * wScale, (double)ball->m_angularmomentum.y * wScale, (double)ball->m_angularmomentum.z * wScale);
      PLOGI << "RubberSolve " << (host != nullptr ? host->m_name : std::string("band")) << " t=" << g_pplayer->m_time_msec << " steps " << e.steps << " ms " << e.dwellS * 1e3 << " peakFn " << e.peakFn << " why " << why
            << " vin " << e.vin.x << ' ' << e.vin.y << ' ' << e.vin.z << " vout " << v.x << ' ' << v.y << ' ' << v.z
            << " win " << e.win.x << ' ' << e.win.y << ' ' << e.win.z << " wout " << w.x << ' ' << w.y << ' ' << w.z
            << " delta0 " << e.delta0 * 1e3 << " rewind_ms " << e.rewound * 1e3 << " rubbers " << e.RowCount()
            << " pos " << e.posStart.x << ' ' << e.posStart.y << ' ' << e.posStart.z << " (m/s, rad/s, VPX units)";
   }
   if (ContactTraceOn())
      PLOGI << "ContactRelease " << (host != nullptr ? host->m_name : std::string("band")) << " t=" << g_pplayer->m_time_msec << " why " << why << " dwell_ms " << e.dwellS * 1e3 << " peakFn " << e.peakFn
            << " speed " << std::sqrt((double)ball->m_d.m_vel.Dot(ball->m_d.m_vel)) * 0.53975e-3 / DEFAULT_STEPTIME_S << " pos " << ball->m_d.m_pos.x << ' ' << ball->m_d.m_pos.y << ' ' << ball->m_d.m_pos.z;
   if (ContactProf::On())
      ContactProf::Note(std::string("release ") + why);
   if (ContactSystem::s_unified && !remove)   // one entry per ball: the entry stays for the ball's life; what it held of the old position is gone (a script move, a kicker)
   {
      if (itE->RowCount() > 0)
         g_qe.cleared++;
      BallContact fresh;
      fresh.ball = ball;
      fresh.posStart = ball->m_d.m_pos;
      *itE = std::move(fresh);
      return;
   }
   ball->m_contact = nullptr;
   g_engaged.erase(itE);
}

void ContactSystem::StepCordAlone(ContactSurfaceHost *const band)
{
   ContactSystemImpl::CordAlone(band, g_cycleS);
}

bool ContactSystem::EngageBand(ContactSurfaceHost *const band, HitBall *const pb)
{
   BallContact *e = pb->m_contact;
   if (e != nullptr && e->band != nullptr && e->band != band)
      return false;   // another band has the ball
   if (e == nullptr && ContactSystem::s_unified && PairEligible(pb) && !KickerHold::Held(pb))
      e = &ContactSystemImpl::EnsureOne(pb);   // one entry per ball: the ball's own entry (not yet made this cycle), the band joins it
   if (e == nullptr)
   {
      if (!ContactSystemImpl::EngageImpl(pb))
         return false;
      e = pb->m_contact;
   }
   e->band = band;
   return true;
}

void ContactSystem::EngageNear(const double cycleS)
{
   ContactSystemImpl::EngageNear(cycleS);
}

void ContactSystem::Release(HitBall *const ball, const char *why)
{
   ContactSystemImpl::Release(ball, why);
}

void ContactSystem::Remove(HitBall *const ball)
{
   KickerHold::Unfreeze(ball);   // (reads piece 5: a ball the push-out's net held is gone)
   ContactSystemImpl::Release(ball, "ball deleted", true);
}

void ContactSystem::ReleaseHost(ContactHost *const host)
{
   // the first host to go is the table's end: the energy steps with a moving part, per part
   if (!g_partEnergyTold)
   {
      g_partEnergyTold = true;
      std::string totals;
      for (const auto &p : g_partEnergy)
         totals += " " + p.first + " " + std::to_string(p.second);
      if (totals.empty())
         PLOGI << "Group step: energy steps with a ball, table end: none";
      else
         PLOGW << "Group step: energy steps with a ball, table end, per part in the group:" << totals;
      if (GroupStep::Group::HalvedNotPrinted() > 0)   // the halved lines over their cap (GroupStep::Group::LogHalved)
         PLOGI << "Group step: halved, table end: " << GroupStep::Group::HalvedNotPrinted() << " more steps with a halved attempt not printed (cap " << GroupStep::Group::kHalvedLines << " lines)";
   }
   if (ContactSystem::s_unified && g_qe.cycles > 0)   // one entry per ball counters at the table's end (diagnostics only)
   {
      QueryEngageLog("table end");
      g_qe = QueryEngageCounts();
   }
   // the host is going away: its engagements end without a log line (a ball can outlive the physics engine: it must not keep a pointer to the entry)
   for (BallContact &e : g_engaged)
   {
      e.bandsMore.erase(std::remove(e.bandsMore.begin(), e.bandsMore.end(), host), e.bandsMore.end());   // (a second band that holds it)
      if (e.band == host)
      {
         e.band = e.bandsMore.empty() ? nullptr : e.bandsMore.front();   // (another band that holds it becomes its first)
         if (!e.bandsMore.empty())
            e.bandsMore.erase(e.bandsMore.begin());
      }
   }
   if (ContactSystem::s_unified)   // one entry per ball: the host's items go, every entry stays (its ball's life)
   {
      for (BallContact &e : g_engaged)
      {
         if (e.host == host)
            e.host = nullptr;
         for (size_t i = 0; i < e.items.size(); i++)   // the contact table: the host's row freed (2.8d)
            if (e.items[i].r == static_cast<const ContactSurface *>(host))
               ContactSystemImpl::TableFree(e, i);
         e.lastHosts.erase(std::remove(e.lastHosts.begin(), e.lastHosts.end(), (const void *)static_cast<const ContactSurface *>(host)), e.lastHosts.end());
      }
      return;
   }
   for (auto it = g_engaged.begin(); it != g_engaged.end();)
      if (it->host == host)
      {
         if (it->ball != nullptr && it->ball->m_contact == &*it)
            it->ball->m_contact = nullptr;
         it = g_engaged.erase(it);
      }
      else
         ++it;
}

bool ContactSystem::Holds(const HitBall *ball)
{
   return ball->m_contact != nullptr;
}

bool ContactSystem::Owns(const BallS &ball, const ContactSurface *surface)
{
   if (ball.m_owner != nullptr)   // the ball knows its contact: only its own surfaces are looked at
   {
      if (const BallContact *const e = ball.m_owner->m_contact)
         return BallHasRow(*e, surface);
      return false;
   }
   for (const BallContact &e : g_engaged)
      if (&e.ball->m_d == &ball && BallHasRow(e, surface))
         return true;
   return false;
}

// the contact table (2.8f): a row on r in the ball's solve, by the lookup (the lookup not current, or r not a host: a search over the rows); r need not be a host (a caller's surface of any kind)
bool BallHasRow(const BallContact &e, const ContactSurface *const r)
{
   if (r == nullptr)
      return false;
   if (const ContactHost *const o = dynamic_cast<const ContactHost *>(r))
   {
      const int k = o->m_tableIdx;
      if (e.slotOfEpoch == ContactHost::s_tableEpoch && e.slotOfN == ContactHost::Registry().size() && e.slotUse.size() == e.items.size() && k >= 0 && (size_t)k < e.slotOf.size())
      {
         const int s = e.slotOf[(size_t)k];
         return s >= 0 && !e.items[(size_t)s].outRow;
      }
   }
   for (const SurfaceContact &it : e.Rows())
      if (it.r == r)
         return true;
   return false;
}

// the contact table (2.8f): a row on host o in the ball's solve, by the lookup (the lookup not current: a search over the rows), with no cast (ModelStandards 4d)
bool BallHasRow(const BallContact &e, const ContactHost *const o)
{
   if (o == nullptr)
      return false;
   const int k = o->m_tableIdx;
   if (e.slotOfEpoch == ContactHost::s_tableEpoch && e.slotOfN == ContactHost::Registry().size() && e.slotUse.size() == e.items.size() && k >= 0 && (size_t)k < e.slotOf.size())
   {
      const int s = e.slotOf[(size_t)k];
      return s >= 0 && !e.items[(size_t)s].outRow;
   }
   const ContactSurface *const r = o;
   for (const SurfaceContact &it : e.Rows())
      if (it.r == r)
         return true;
   return false;
}

size_t ContactSystem::Count()
{
   return g_engaged.size();
}
// ---- Profile output (VPX_CONTACT_PROFILE) ----
namespace
{
   struct Census
   {
      uint64_t itemCycles = 0, emptyCycles = 0, candSum = 0;
      size_t faces = 0;
      std::string name;   // taken when first seen: the surface can be gone by the time the profile is written
   };
   std::unordered_map<const ContactSurface *, Census> g_census;
   std::map<std::string, uint64_t> g_notes;
   uint64_t g_cyclesSeen = 0, g_stepCalls = 0, g_bodyCycles = 0;
   uint64_t g_t0Us = 0, g_tsc0 = 0;
}

void ContactProfCensus(const ContactSurface *s, bool empty, size_t cand)
{
   Census &c = g_census[s];
   if (c.itemCycles == 0)
      c.name = s->Name();
   c.candSum += cand;
   c.itemCycles++;
   c.emptyCycles += empty ? 1 : 0;
   g_bodyCycles++;
}

void ContactProf::Note(const std::string &what)
{
   g_notes[what]++;
}

void ContactProf::Cycle()
{
   if (g_t0Us == 0)
   {
      g_t0Us = usec();
      g_tsc0 = __rdtsc();
   }
   g_cyclesSeen++;
}

namespace
{
   struct ProbeCost { std::string name; uint64_t ticks = 0, calls = 0; };
   std::unordered_map<const void *, ProbeCost> &ProbeCosts()
   {
      static std::unordered_map<const void *, ProbeCost> m;
      return m;
   }
}
bool ContactProf::ProbeTime(const void *surface, uint64_t ticks)
{
   auto it = ProbeCosts().find(surface);
   const bool fresh = it == ProbeCosts().end();
   ProbeCost &pc = fresh ? ProbeCosts()[surface] : it->second;
   pc.ticks += ticks;
   pc.calls++;
   return fresh;
}
void ContactProf::ProbeName(const void *surface, const std::string &name) { ProbeCosts()[surface].name = name; }

void ContactProf::Dump(const char *why)
{
   const double us = (double)(usec() - g_t0Us), cyc = (double)(__rdtsc() - g_tsc0);
   const double usPerTick = cyc > 0 ? us / cyc : 0.0;
   const Data &d = D();
   PLOGI << "PROF begin (" << why << ") cycles " << g_cyclesSeen << " wall_us " << (uint64_t)us;
   for (int i = 0; i < Count; i++)
      if (d.n[i] > 0)
         PLOGI << "PROF " << Name(i) << " total_us " << (uint64_t)(d.t[i] * usPerTick) << " calls " << d.n[i] << " us_per_call " << (d.t[i] * usPerTick) / (double)d.n[i] << " us_per_cycle " << (d.t[i] * usPerTick) / std::max<uint64_t>(1, g_cyclesSeen);
   for (const auto &kv : g_notes)
      PLOGI << "PROF note " << kv.first << " " << kv.second;
   {
      std::vector<const ProbeCost *> v;
      for (const auto &kv : ProbeCosts())
         v.push_back(&kv.second);
      std::sort(v.begin(), v.end(), [](const ProbeCost *a, const ProbeCost *b) { return a->ticks > b->ticks; });
      for (size_t q = 0; q < v.size() && q < 8; q++)
         PLOGI << "PROF probe " << v[q]->name << " total_us " << (uint64_t)(v[q]->ticks * usPerTick) << " calls " << v[q]->calls << " us_per_call " << (v[q]->ticks * usPerTick) / (double)std::max<uint64_t>(1, v[q]->calls);
   }
   std::vector<std::pair<uint64_t, std::string>> top;
   for (const auto &kv : g_census)
      top.emplace_back(kv.second.itemCycles, kv.second.name + " (no face in reach " + std::to_string((int)(100.0 * kv.second.emptyCycles / std::max<uint64_t>(1, kv.second.itemCycles))) + "%, avg faces on list " + std::to_string((double)kv.second.candSum / std::max<uint64_t>(1, kv.second.itemCycles)) + ")");
   std::sort(top.rbegin(), top.rend());
   for (size_t i = 0; i < top.size() && i < 14; i++)
      PLOGI << "PROF surface " << top[i].second << " body-cycles " << top[i].first;
}

void ContactSystem::Dispatch()
{
   ContactSystemImpl::DispatchPending();
}

void ContactSystem::NoteDriveWork(const HitBall *const ball, const double joules, const char *const what)
{
   static const void *owner = nullptr;
   static double total = 0.0;   // the run's drive work between cycles, J (from this table start)
   if (owner != g_pplayer)
   {
      owner = g_pplayer;
      total = 0.0;
   }
   total += joules;
   const char *const name = TestDriver::BallName(ball);
   const Vertex3Ds &p = ball->m_d.m_pos;
   PLOGI << "Drive between cycles: " << what << ", ball " << (name != nullptr ? name : "") << " at (" << p.x << ", " << p.y << ", " << p.z << "): work " << joules * 1e6 << " uJ (drive total "
         << total * 1e6 << " uJ), t=" << (g_pplayer != nullptr ? g_pplayer->m_time_msec : 0);
}

void ContactSystem::LoadBalls()
{
   if (g_pplayer == nullptr)
      return;
   for (Ball *const b : g_pplayer->m_vball)
      ContactSystemImpl::OwnLoad(&b->m_hitBall);
}

void ContactSystem::BallCentreU(const HitBall *const ball, double p[3])
{
   using namespace RubberContact;
   for (int i = 0; i < 3; i++)
      p[i] = ball->m_own.set ? ball->m_own.c[i] / U : (double)(&ball->m_d.m_pos.x)[i];
}

void ContactSystem::SleepCycleStart()
{
   ContactSystemImpl::SleepStart();
}

void ContactSystem::SleepWake(const HitBall *const ball, const char *const cause)
{
   ContactSystemImpl::SleepWakeBall(ball, cause);
}

// reads piece 1 (ReadsDesign 3, 4): the reads per contact cycle by caller, probed or taken from a written result, and why none was taken (running totals)
static void LogReadStats(const char *const when)
{
   const GroupStep::ReadStats &r = GroupStep::readStats;
   const double n = r.cycles > 0 ? (double)r.cycles : 1.0;
   std::ostringstream o;
   o << "Reads piece 1" << when << ": " << r.cycles << " cycles; per cycle probed / taken:";
   for (int c = 0; c < GroupStep::ReadStats::kCallers; c++)
      o << " " << GroupStep::ReadStats::CallerName(c) << " " << r.probed[c] / n << " / " << r.taken[c] / n << ";";
   o << " no written result (counts):";
   for (int w = 1; w < GroupStep::ReadStats::kWhys; w++)
      o << " " << GroupStep::ReadStats::WhyName(w) << " " << r.why[w] << ";";
   o << " solve exits read again at x (counts):";   // (reads piece 2)
   for (int e = 0; e < GroupStep::ReadStats::kExits; e++)
      o << " " << GroupStep::ReadStats::ExitName(e) << " " << r.exits[e] << ";";
   o << " kept read not valid (counts):";   // (reads piece 4)
   for (int w = 0; w < GroupStep::ReadStats::kInvN; w++)
      o << " " << GroupStep::ReadStats::InvName(w) << " " << r.inv[w] << ";";
   o << " grouping part rows skipped by the bound " << (double)r.reachSkip / n << " per cycle (check mode skip misses " << r.skipMiss << "); Configure surface probes gone " << (double)r.configDropped / n << " per cycle";
   PLOGI << o.str();
}

void ContactSystem::Step(const double cycleS)
{
   ++g_contactCycle;   // (the contact cycle's number, ReadsDesign 6)
   g_cycleS = cycleS;
   GroupStep::Group::LhCycle()++;   // (local_hit build 4: a carried hit holds into the next cycle only)
   GroupStep::touchStats.lhPurged += GroupStep::Group::LhPurge();   // (build 5: carries never resumable dropped: a ball removed mid-hit)
   ContactSystemImpl::StepBalls(cycleS);
   if (cycleS > 0.0)
   {
      g_placed.clear();
      g_placedNew.clear();
   }
   if (cycleS > 0.0 && ++GroupStep::readStats.cycles % 1000 == 0)   // reads piece 1 counters (diagnostics: the running totals)
      LogReadStats("");
}

double ContactSystem::CycleS()
{
   return g_cycleS;
}

uint64_t ContactSystem::CycleNumber()
{
   return g_contactCycle;
}

const ContactSystem::CycleStats &ContactSystem::LastCycle()
{
   return g_last;
}


// ---- The snapshot of the start of a cycle (docs/unified-physics/archive/UnifiedContactDesign.txt section 11, point 2) ---------------------------------------------------------------------------------
// Taken only for the snapshot self-test (VPX_SNAPSHOT_TEST, ModelStandards 5b; the overlap replay that also used it was deleted, to-do 38). Everything a step taken again has to put back: every ball's position, velocity and spin, the engaged balls' contacts (the whole entry, copy-assigned in place so the list and the
// pointers to its entries stay as they are; the vectors inside keep their capacity), the ball pairs, the saved state of every moving part, the size of the event queue. The engaged list and the pair
// list only change in ApplyReleases, after the step, so a snapshot of their contents is enough. A band_path band is saved with the rest (BandSave); bats and band_path 0 bands are
// not saved yet: the self-test skips steps with them.
namespace
{
   struct PartSnap
   {
      ContactMovingPart *p = nullptr;
      ContactMovingPart::State st;
   };
   struct BallSnap
   {
      HitBall *pb = nullptr;
      Vertex3Ds pos, vel, angm;
      float lastEventSqrDist = 0.f;
      bool advanced = false;
      HitBall::OwnState own;   // the engine's owned state, with the floats it wrote (to-do 1.51): the pair goes back together
      int sleepGroup = 0;   // pile sleep
      double sleepHoldS = 0.0, sleepCreepS = 0.0;
      Vertex3Ds sleepPos;
   };
   struct StartSnap
   {
      std::vector<BallSnap> balls;
      std::vector<BallContact> contacts;   // (each with its contact list, the ball pairs' records included: contact identity P1)
      std::vector<PartSnap> parts;
      std::vector<ContactSystemImpl::BandSnap> bands;     // band_path bands (ContactSystemImpl::BandSave)
      std::vector<ContactSystemImpl::SleepGroup> sleep;   // pile sleep
      int sleepNextId = 1;                                 // (the next pile's number: a pile formed in the step taken again gets the same one)
      std::vector<const HitBall *> placed;                 // g_placed: the balls a script or the driver put since the last cycle (the step reads it; Step clears it after)
      std::vector<GroupStep::LhCarry> lh;                  // local_hit build 4: the hits carried into this cycle (a step taken again resumes them again)
      std::vector<GroupStep::LhPairCarry> lhp;             // local_hit build 5: and the ball-ball hits
      double sleepCycleDt = 0.0;
      // the cycle numbers Step counts at its start (g_contactCycle, LhCycle): the step taken again must see the same ones, or every kept read (KeptWhy: written in the last cycle)
      // and carried hit is refused there and its full or held read taken instead (brief_held5.md item 1: a held read is within 1e-12 of the full read, not bit-equal)
      uint64_t contactCycle = 0;
      long lhCycle = 0;
      size_t deferred = 0;
      bool valid = false;
      unsigned us = 0;
   };
   StartSnap g_snap;
   bool g_snapSkipParts = false;   // test control (VPX_SNAPSHOT_TEST=2): the parts are not put back; the test must then see a difference wherever a part moved
   bool g_snapKeepMemory = false;  // test control (VPX_SNAPSHOT_TEST=3): the step taken again starts from the friction memory the step left (SurfMem: the ball's contact list's sm and contacts), not the snapshot's; the test must then see a memory difference wherever a step changed it
   // the self-test's counts (SnapshotTest), for the whole process: logged every 500 compared steps, at a difference, and at each play's end (EndTable)
   long g_stCompared = 0, g_stMismatches = 0, g_stSkipped = 0, g_stWarned = 0, g_stMemMismatch = 0;
   long g_stBalls = 0, g_stContacts = 0, g_stPairs = 0, g_stParts = 0, g_stMemory = 0;   // compared steps different in each
   long g_stBand = 0, g_stBandMismatches = 0;   // compared steps with a ball held by a band, and of them different
   void LogSnapStats()
   {
      PLOGI << "SnapshotTest: " << g_stCompared << " steps compared, " << g_stMismatches << " different (balls " << g_stBalls << ", contacts " << g_stContacts << ", pairs " << g_stPairs << ", parts " << g_stParts
            << ", memory " << g_stMemory << "), band steps " << g_stBand << " (" << g_stBandMismatches << " different), " << g_stSkipped << " skipped (band)"
            << (g_snapKeepMemory ? ", memory write-back count mismatches " : "") << (g_snapKeepMemory ? std::to_string(g_stMemMismatch) : std::string());
   }
}

void ContactSystem::SaveStart()
{
   const uint64_t t0 = usec();
   StartSnap &s = g_snap;
   const auto &vb = g_pplayer->m_vball;
   s.balls.resize(vb.size());
   for (size_t i = 0; i < vb.size(); i++)
   {
      HitBall &hb = vb[i]->m_hitBall;
      s.balls[i] = { &hb, hb.m_d.m_pos, hb.m_d.m_vel, hb.m_angularmomentum, hb.m_lastEventSqrDist, hb.m_rubberAdvanced };
      s.balls[i].own = hb.m_own;
      s.balls[i].sleepGroup = hb.m_sleepGroup;
      s.balls[i].sleepHoldS = hb.m_sleepHoldS;
      s.balls[i].sleepCreepS = hb.m_sleepCreepS;
      s.balls[i].sleepPos = hb.m_sleepPos;
   }
   s.sleep = ContactSystemImpl::g_sleep;
   s.sleepNextId = ContactSystemImpl::g_sleepNextId;
   s.placed = g_placed;
   s.lh = GroupStep::Group::LhStore();   // (local_hit build 4: the carried hits, as the cycle starts)
   s.lhp = GroupStep::Group::LhPStore();
   s.sleepCycleDt = ContactSystemImpl::g_sleepCycleDt;
   s.contactCycle = g_contactCycle;
   s.lhCycle = GroupStep::Group::LhCycle();
   ContactSurfaceHost::FinderSnapSave();   // every ball's finder record (its last query: FinderSame, vPrev) and the finder's cycle count
   s.contacts.resize(g_engaged.size());
   size_t k = 0;
   for (const BallContact &e : g_engaged)
      s.contacts[k++] = e;
   size_t np = 0;
   for (ContactHost *const o : ContactSystemImpl::Hosts())
      if (ContactMovingPart *const mp = o->MovingPart())
      {
         if (np >= s.parts.size())
            s.parts.emplace_back();
         s.parts[np].p = mp;
         mp->SaveState(s.parts[np].st);
         np++;
      }
   s.parts.resize(np);
   size_t nb = 0;
   for (ContactHost *const o : ContactHost::Registry())
      if (ContactSurfaceHost *const b = ContactSystemImpl::SnapBand(o))
      {
         if (nb >= s.bands.size())
            s.bands.emplace_back();
         ContactSystemImpl::BandSave(s.bands[nb++], b);
      }
   s.bands.resize(nb);
   s.deferred = g_deferred.size();
   s.valid = true;
   s.us = (unsigned)(usec() - t0);
}

unsigned ContactSystem::LastSaveUs()
{
   return g_snap.us;
}

// Puts the snapshot back, every ball
static void RestoreSnap()
{
   StartSnap &s = g_snap;
   if (!s.valid)
      return;
   ContactSystemImpl::g_sleep = s.sleep;   // pile sleep: every ball's, whatever the restore puts back of the rest
   ContactSystemImpl::g_sleepNextId = s.sleepNextId;
   g_placed = s.placed;
   GroupStep::Group::LhStore() = s.lh;
   GroupStep::Group::LhPStore() = s.lhp;
   ContactSystemImpl::g_sleepCycleDt = s.sleepCycleDt;
   g_contactCycle = s.contactCycle;
   GroupStep::Group::LhCycle() = s.lhCycle;
   ContactSurfaceHost::FinderSnapRestore();
   for (const BallSnap &b : s.balls)
   {
      b.pb->m_sleepGroup = b.sleepGroup;
      b.pb->m_sleepHoldS = b.sleepHoldS;
      b.pb->m_sleepCreepS = b.sleepCreepS;
      b.pb->m_sleepPos = b.sleepPos;
      b.pb->m_d.m_pos = b.pos;
      b.pb->m_d.m_vel = b.vel;
      b.pb->m_angularmomentum = b.angm;
      b.pb->m_lastEventSqrDist = b.lastEventSqrDist;
      b.pb->m_rubberAdvanced = b.advanced;
      b.pb->m_own = b.own;   // (with the floats above: as the engine left them, or as changed outside since; the next load tells which)
   }
   if (g_engaged.size() == s.contacts.size())
   {
      size_t k = 0;
      for (BallContact &e : g_engaged)
         e = s.contacts[k++];
   }
   else
   {
      if (ContactSystem::s_unified)
         g_qe.snap++;   // one entry per ball net (0 expected): the list is one entry per ball, it changes only with a ball added or removed
      PLOGW << "Snapshot: the engaged list changed since it was taken (" << s.contacts.size() << " -> " << g_engaged.size() << "): contacts not restored";
   }
   if (!g_snapSkipParts)
   {
      for (const PartSnap &p : s.parts)
         p.p->RestoreState(p.st);
      for (const ContactSystemImpl::BandSnap &b : s.bands)   // (VPX_SNAPSHOT_TEST=2 leaves the bands out too)
         ContactSystemImpl::BandRestore(b);
   }
   if (g_deferred.size() > s.deferred)
      g_deferred.erase(g_deferred.begin() + (long)s.deferred, g_deferred.end());
   if (ContactSystemImpl::s_pendingCy != nullptr)   // the events of the step being undone
   {
      ContactSystemImpl::s_pendingCy->hitEvents.clear();
      ContactSystemImpl::s_pendingCy->partHits.clear();
      ContactSystemImpl::s_pendingCy->releases.clear();
      ContactSystemImpl::s_pendingCy = nullptr;
   }
}

// The overlap check's counters (CheckOverlaps, below)
namespace
{
   unsigned g_overlapCount = 0;   // overlaps found since the cost log last asked
   uint64_t g_overlapTotal = 0;   // overlaps found in the play (the summary line at its end)
}

// The play ends: one entry per ball keeps a ball's entry for its life and the player frees its balls without Remove, so without this a later play in the same process steps freed balls
// (runs/2026-11-16-crash: NaN, energy steps, a crash). Called once per play, at the end of PhysicsEngine's destructor: its hosts have gone (ReleaseHost has run for each), the player's balls are
// still alive. Only bookkeeping goes; no ball's place, velocity or spin is touched.
void ContactSystem::EndTable()
{
   LogReadStats(" (play end)");   // (reads piece 1 counters: the totals; then cleared for the next play)
   GroupStep::readStats = GroupStep::ReadStats();
   size_t notInPlay = 0;   // entries whose ball is not in the player's list (should be 0: a ball leaving play is removed); compared by address only, never read
   for (const BallContact &e : g_engaged)
      if (g_pplayer == nullptr || std::none_of(g_pplayer->m_vball.begin(), g_pplayer->m_vball.end(), [&e](const Ball *b) { return &b->m_hitBall == e.ball; }))
         notInPlay++;
   size_t pairs = 0;   // (the ball pairs' records on their holding balls' lists, contact identity P1)
   for (const BallContact &e : g_engaged)
      pairs += (size_t)std::count_if(e.mem.begin(), e.mem.end(), [](const ContactMem &m) { return m.surf == ContactMem::kBallPair; });
   PLOGI << "Contact system: play end: " << g_engaged.size() << " ball entries (" << notInPlay << " of balls not in play), " << pairs << " ball pairs, "
         << ContactSystemImpl::g_sleep.size() << " sleep groups: cleared";
   PLOGI << "Overlap check: play end: " << g_overlapTotal << " free balls found inside a moving part (0 expected; the first 200 are the 'Overlap t=' warnings)";
   g_overlapTotal = 0;
   g_overlapCount = 0;
   if (g_pplayer != nullptr)
      for (Ball *const b : g_pplayer->m_vball)   // a ball that outlives the play (an editor ball): no pointer into the stores, no sleep group
      {
         b->m_hitBall.m_contact = nullptr;
         b->m_hitBall.m_sleepGroup = 0;
         b->m_hitBall.m_own.set = false;   // (an editor ball: the next play loads it from its floats)
      }
   g_engaged.clear();
   g_placed.clear();
   g_deferred.clear();   // (events of the last step: their parts are gone)
   ContactSystemImpl::g_coilBooked.clear();
   g_pushFault.clear();   // (reads piece 5: the balls a new row found inside; a per-ball store, not kept past the play)
   KickerHold::EndTable();   // (reads piece 5: the push-out net's frozen balls)
   ContactSystemImpl::s_ballOrderLast.clear();
   ContactSystemImpl::s_ballGroupLast.clear();
   ContactSystemImpl::s_pairReachLast.clear();
   ContactSystemImpl::s_pairReachNow.clear();
   ContactSystemImpl::g_sleep.clear();
   ContactSystemImpl::g_sleepOwner = nullptr;   // (SleepTable resets the rest at the next play, even if the new player has the old one's address)
   ContactSystemImpl::s_pendingCy = nullptr;
   ContactSystemImpl::s_nonFiniteTold = false;
   if (g_stCompared + g_stSkipped > 0)   // the self-test's totals at the play's end
      LogSnapStats();
   g_snap = StartSnap();   // (ball, part and band pointers)
}

void ContactSystem::RestoreStart()
{
   RestoreSnap();
}

bool ContactSystem::SnapshotTestOn()
{
   static const int level = []() { const char *const e = getenv("VPX_SNAPSHOT_TEST"); return e != nullptr ? atoi(e) : 0; }();
   g_snapSkipParts = level == 2;
   g_snapKeepMemory = level == 3;
   return level != 0;
}

namespace
{
   struct Fp
   {
      uint64_t balls = 14695981039346656037ull, contacts = 14695981039346656037ull, pairs = 14695981039346656037ull, parts = 14695981039346656037ull;
      uint64_t memory = 14695981039346656037ull;   // per item: endDepth, endHeld, and each surface's per-patch memory (gs, then gsMore in order)
   };
   uint64_t Fnv(uint64_t h, const void *p, const size_t n)
   {
      const unsigned char *b = static_cast<const unsigned char *>(p);
      for (size_t i = 0; i < n; i++)
      {
         h ^= b[i];
         h *= 1099511628211ull;
      }
      return h;
   }
   template <class T> uint64_t FnvV(uint64_t h, const T &v) { return Fnv(h, &v, sizeof(T)); }
   // a surface's per-cycle memory, field by field (never a whole struct: padding)
   uint64_t FnvPairs(uint64_t h, const std::vector<std::pair<int, double>> &v)
   {
      h = FnvV(h, v.size());
      for (const auto &p : v)
      {
         h = FnvV(h, p.first);
         h = FnvV(h, p.second);
      }
      return h;
   }
   uint64_t FnvSlipMem(uint64_t h, const RubberContact::SlipMem &m)   // (friction_edge's record)
   {
      h = FnvV(h, m.set);
      return FnvV(h, m.slip);
   }
   // reads piece 4: a kept read, field by field (its read's depth, normal and face only, as FnvHeld takes a read; the rest of the read is a copy of what was read at c)
   uint64_t FnvKept(uint64_t h, const KeptRead &k)
   {
      h = FnvV(h, k.h != nullptr);
      if (k.h != nullptr)
      {
         h = FnvV(h, k.h->delta);
         h = FnvV(h, k.h->n);
         h = FnvV(h, k.h->seg);
      }
      h = FnvV(h, k.c);
      h = FnvV(h, k.c2);
      h = FnvV(h, k.ballA);
      h = FnvV(h, k.cycle);
      h = FnvV(h, k.epoch);
      return FnvV(h, k.full);
   }
   uint64_t FnvSurfMemory(uint64_t h, const SurfaceState &s)
   {
      // (the friction memory, sm and the contacts' entries: the ball's contact list, hashed with it; contact identity P1)
      h = FnvKept(h, s.kr);  // (the kept read, new to the hash: the o8 check, C14)
      h = FnvV(h, s.keptGap.on);   // (kept gap, StepListDesign 8.3: the kept gap, centre in the surface's frame and radius, its pieces, its cycle and reload count)
      h = FnvV(h, s.keptGap.g0);
      h = FnvV(h, s.keptGap.R0);
      h = FnvV(h, s.keptGap.c0);
      static const RubberContact::PieceKeep none;   // (no record made yet: as one cleared)
      const RubberContact::PieceKeep &pk = s.keptGap.pk != nullptr ? *s.keptGap.pk : none;
      h = FnvV(h, pk.o != nullptr);
      h = FnvV(h, pk.p.size());
      for (const RubberContact::PieceRec &r : pk.p)
      {
         h = FnvV(h, r.id);
         h = FnvV(h, r.lb);
         h = FnvV(h, r.c);
      }
      h = FnvV(h, pk.gMin);
      h = FnvV(h, pk.gC);
      h = FnvKept(h, s.endKept);   // (B1: the touch check's end entries kept for the next cycle's first step)
      h = FnvV(h, s.keptGap.cycle);
      return FnvV(h, s.keptGap.epoch);
   }
   // step 3a piece 3: a kept held record, field by field (its read's depth, normal and piece only: the rest of it is a copy of a read taken at c0)
   uint64_t FnvHeld(uint64_t h, const KeptHeld &k)
   {
      const GroupStep::CompactRec *const r = k.r;
      h = FnvV(h, r != nullptr && r->on);
      if (r == nullptr || !r->on)
         return h;
      h = FnvV(h, r->open);
      h = FnvV(h, r->openEnd);
      h = FnvV(h, r->touch);
      h = FnvV(h, r->c0);
      h = FnvV(h, r->gap2);
      h = FnvV(h, r->R);
      h = FnvV(h, (int)r->held.size());   // (the held set: its features and roles, heldplan risk 3)
      for (const int x : r->held)
         h = FnvV(h, x);
      if (r->open)   // (an open record's answer: its start read)
      {
         h = FnvV(h, r->H.delta);
         h = FnvV(h, r->H.n);
         h = FnvV(h, r->H.seg);
         h = FnvV(h, r->H.npc > 0 ? r->H.pc[0] : -1);
      }
      h = FnvV(h, k.epoch);
      return h;
   }
   Fp Fingerprint()
   {
      Fp f;
      for (const Ball *const b : g_pplayer->m_vball)
      {
         const HitBall &hb = b->m_hitBall;
         f.balls = FnvV(f.balls, hb.m_d.m_pos);
         f.balls = FnvV(f.balls, hb.m_d.m_vel);
         f.balls = FnvV(f.balls, hb.m_angularmomentum);
         f.balls = FnvV(f.balls, hb.m_lastEventSqrDist);
         f.balls = FnvV(f.balls, hb.m_own.c);   // the owned state (to-do 1.51): what the next cycle steps from
         f.balls = FnvV(f.balls, hb.m_own.v);
         f.balls = FnvV(f.balls, hb.m_own.w);
      }
      for (const BallContact &e : g_engaged)
      {
         f.contacts = FnvV(f.contacts, e.dwellS);
         f.contacts = FnvV(f.contacts, e.peakFn);
         f.contacts = FnvV(f.contacts, e.steps);
         for (const SurfaceContact &it : e.Rows())
         {
            f.contacts = FnvV(f.contacts, it.touching);
            f.contacts = FnvV(f.contacts, it.partTouching);
            f.contacts = FnvV(f.contacts, it.fnLast);
            f.memory = FnvV(f.memory, it.endDepth);
            f.memory = FnvV(f.memory, it.endHeld);
            f.memory = FnvSurfMemory(f.memory, it.gs);
            for (const SurfaceState &s : it.gsMore)
               f.memory = FnvSurfMemory(f.memory, s);
            f.memory = FnvHeld(f.memory, it.gs.held);   // (step 3a piece 3: the held record; a fixed surface's or a slide mesh's (one surface): gs only)
            for (const SurfaceState &s : it.gsMore)    // (brief_wireB: a hinge's other sides' records)
               f.memory = FnvHeld(f.memory, s.held);
         }
         // contact identity P1 (ContactIdentityDesign 5.5; the o8 check, C14): the ball's contact list, its length and every entry in order, every field (lasting and a ball pair's
         // end depth, stored energy and kept read new to the hash); a surface's entry with the contacts, a ball pair's with the pairs, as before
         f.contacts = FnvV(f.contacts, e.mem.size());
         for (const ContactMem &m : e.mem)
         {
            uint64_t &h = m.surf == ContactMem::kBallPair ? f.pairs : f.contacts;
            h = FnvV(h, m.obj);
            h = FnvV(h, m.surf);
            h = FnvV(h, m.touching);
            h = FnvV(h, m.xi);
            if (m.ra.th.Dot(m.ra.th) + m.ra.tw * m.ra.tw > 0.0)   // (as before: the roll angles when not zero)
            {
               h = FnvV(h, m.ra.th);
               h = FnvV(h, m.ra.tw);
            }
            h = FnvV(h, m.lasting);
            h = FnvSlipMem(h, m.sm);
            h = FnvV(h, m.reff);
            h = FnvV(h, m.kb);
            h = FnvV(h, m.ktb);
            h = FnvV(h, m.pa);
            h = FnvV(h, m.pb);
            h = FnvV(h, m.used);
            h = FnvV(h, m.endDepth);
            h = FnvV(h, m.endHeld);
            h = FnvKept(h, m.kr);
            h = FnvV(h, m.cl.size());   // (contact identity 2b-1: the static surface's contacts, every field)
            for (const ContactList::Entry &q : m.cl)
            {
               h = FnvV(h, q.serial);
               h = FnvV(h, q.surfs.size());
               for (const ContactList::Surf &u : q.surfs)
               {
                  h = FnvV(h, u.id);
                  h = FnvV(h, u.kind);
               }
               h = FnvV(h, q.p);
               h = FnvV(h, q.n);
               h = FnvV(h, q.nr);
               h = FnvV(h, q.c);
               h = FnvV(h, q.d);
               h = FnvV(h, q.xi);
               h = FnvV(h, q.ra.th);
               h = FnvV(h, q.ra.tw);
               h = FnvV(h, q.kt);
               h = FnvV(h, q.kr);
               h = FnvV(h, q.kw);
               h = FnvV(h, q.sm.set);   // (2b-3: its friction_edge record)
               h = FnvV(h, q.sm.slip);
               h = FnvV(h, q.how);
            }
         }
      }
      ContactMovingPart::State st;
      for (ContactHost *const o : ContactSystemImpl::Hosts())
         if (ContactMovingPart *const mp = o->MovingPart())
         {
            mp->SaveState(st);
            f.parts = Fnv(f.parts, st.bytes, st.used);
         }
      static ContactSystemImpl::BandSnap bs;   // each band_path band's saved state (BandSave; capacity reused): its records whole, the rest field by field
      for (ContactHost *const o : ContactHost::Registry())
         if (ContactSurfaceHost *const band = ContactSystemImpl::SnapBand(o))
         {
            ContactSystemImpl::BandSave(bs, band);
            f.parts = Fnv(f.parts, bs.rec.data(), bs.rec.size());
            const CordFixed::Part::Kept &k = bs.kept;
            f.parts = FnvV(f.parts, k.nb);
            for (const CordFixed::Part::Keep &kp : k.keep)
            {
               f.parts = FnvV(f.parts, kp.touching);
               f.parts = FnvV(f.parts, kp.xi);
               f.parts = FnvV(f.parts, kp.ra.th);
               f.parts = FnvV(f.parts, kp.ra.tw);
               f.parts = FnvV(f.parts, kp.lasting);
               f.parts = FnvSlipMem(f.parts, kp.sm);
            }
            for (const RubberContact::V3 &c : k.lastC)
               f.parts = FnvV(f.parts, c);
            for (const double r : k.lastR)
               f.parts = FnvV(f.parts, r);
            for (const char c : k.swClosed)
               f.parts = FnvV(f.parts, c);
            for (const char c : k.farS)
               f.parts = FnvV(f.parts, c);
            f.parts = FnvV(f.parts, k.driver.remaining);
            f.parts = FnvV(f.parts, k.driver.pending);
            f.parts = FnvV(f.parts, k.driver.fired);
            f.parts = FnvV(f.parts, k.driver.armed);
            f.parts = FnvV(f.parts, k.tNow);
            f.parts = FnvV(f.parts, k.fireAtS);
            f.parts = FnvV(f.parts, k.gAlpha);
            for (const bandpd::Kept &kq : k.kp)   // each span's kept path (its circles in order)
            {
               f.parts = FnvV(f.parts, kq.n);
               for (int i = 0; i < kq.n; i++)
                  f.parts = FnvV(f.parts, kq.seq[i]);
            }
            f.parts = FnvV(f.parts, bs.heldJ);
            f.parts = FnvV(f.parts, bs.heldCycles);
            f.parts = FnvV(f.parts, bs.attached);
            for (const HitBall *const pb : bs.slots)
               f.parts = FnvV(f.parts, pb);
            for (const HitBall *const pb : bs.onCord)
               f.parts = FnvV(f.parts, pb);
            for (const auto &h : bs.hits)
            {
               f.parts = FnvV(f.parts, h.first);
               f.parts = FnvV(f.parts, h.second);
            }
            for (const BandBall &e : bs.engaged)
            {
               f.parts = FnvV(f.parts, e.ball);
               f.parts = FnvV(f.parts, e.vin);
               f.parts = FnvV(f.parts, e.touched);
            }
            for (const HitBall *const pb : bs.owned)
               f.parts = FnvV(f.parts, pb);
            f.parts = FnvV(f.parts, bs.triggerReq);
         }
      return f;
   }
   // VPX_SNAPSHOT_TEST=3: a surface's memory fields as the step left them (the Fp memory fields on the ball's contact list), per (entry, item, surface) in order
   struct SurfMem
   {
      RubberContact::SlipMem sm;   // (friction_edge's record)
      bool had = false;            // contact identity P1: sm and cl are the ball's contact list's (BallContact::mem): its entry was there (else they are the defaults),
      const void *obj = nullptr;   // and its tag (the row's object then; a free slot: none)
      std::vector<ContactList::Entry> cl;   // (contact identity 2b-1: the entry's contacts, as sm)
   };
   void MemTake(SurfMem &m, const BallContact &e, const void *const obj, const int surf)
   {
      const ContactMem *const km = e.MemFind(obj, surf);
      const ContactMem &k = km != nullptr ? *km : e.MemOr(obj, surf);
      m.had = km != nullptr;
      m.obj = obj;
      m.sm = k.sm;
      m.cl = k.cl;
   }
   void MemPut(BallContact &e, const int surf, const SurfMem &m)
   {
      ContactMem *const k = m.obj == nullptr ? nullptr : m.had ? &e.Mem(m.obj, surf) : e.MemFind(m.obj, surf);   // (no entry then and none now: the defaults stand)
      if (k != nullptr)
      {
         k->sm = m.sm;
         k->cl = m.cl;
      }
   }
   struct MemScratch
   {
      std::vector<SurfMem> surf;     // every surface's, flat in (entry, item, surface) order
      std::vector<size_t> items;     // items per entry
      std::vector<size_t> surfs;     // surfaces per item (1 + gsMore), flat in (entry, item) order
      std::vector<uint32_t> use;     // contact table: every slot's reuse counter, flat in (entry, slot) order (free slots saved and restored as the others)
   };
   void MemSave(MemScratch &sc)
   {
      sc.items.clear();
      sc.surfs.clear();
      sc.use.clear();
      size_t n = 0;
      for (const BallContact &e : g_engaged)
      {
         sc.items.push_back(e.items.size());
         for (size_t i = 0; i < e.items.size(); i++)
            sc.use.push_back(i < e.slotUse.size() ? e.slotUse[i] : 0u);
         for (const SurfaceContact &it : e.items)
         {
            sc.surfs.push_back(1 + it.gsMore.size());
            for (size_t s = 0; s <= it.gsMore.size(); s++)
            {
               if (n >= sc.surf.size())
                  sc.surf.emplace_back();
               MemTake(sc.surf[n++], e, it.r, (int)s);
            }
         }
      }
   }
   // writes the saved memory back where the entry, item and gsMore counts match; returns the mismatches (the entry list: 1; an entry's items: 1 each; an item's surfaces: 1 each)
   long MemRestore(const MemScratch &sc)
   {
      if (g_engaged.size() != sc.items.size())
         return 1;
      long bad = 0;
      size_t ei = 0, ii = 0, n = 0, ui = 0;
      for (BallContact &e : g_engaged)
      {
         const size_t ni = sc.items[ei++];
         const size_t u0 = ui;
         ui += ni;
         if (e.slotUse.size() == ni && e.items.size() == ni)   // (contact table: the reuse counters with the slots)
            for (size_t k = 0; k < ni; k++)
               e.slotUse[k] = sc.use[u0 + k];
         if (e.items.size() != ni)
         {
            bad++;
            for (size_t k = 0; k < ni; k++)
               n += sc.surfs[ii++];
            continue;
         }
         for (SurfaceContact &it : e.items)
         {
            const size_t ns = sc.surfs[ii++];
            if (1 + it.gsMore.size() != ns)
               bad++;
            else
               for (size_t s = 0; s < ns; s++)
                  MemPut(e, (int)s, sc.surf[n + s]);
            n += ns;
         }
      }
      return bad;
   }
}

void ContactSystem::SnapshotTest(const double hS)
{
   static MemScratch scratch;   // VPX_SNAPSHOT_TEST=3 (capacity reused)
   if (!g_snap.valid)
      return;
   bool band = false;   // a ball held by a band this step: a band_path band is in the snapshot (BandSave), a band_path 0 band is not (its step skipped)
   for (const BallContact &e : g_engaged)
   {
      if (e.band == nullptr && e.bandsMore.empty())
         continue;
      band = true;
      bool saved = e.band == nullptr || e.band->ContactSettings().bandPath;
      for (const ContactSurfaceHost *const b : e.bandsMore)
         saved = saved && b->ContactSettings().bandPath;
      if (!saved)
      {
         g_stSkipped++;
         return;
      }
   }
   if (g_engaged.empty())
      return;   // nothing the step touched
   const Fp a = Fingerprint();
   if (g_snapKeepMemory)
      MemSave(scratch);
   RestoreStart();
   if (g_snapKeepMemory)
      g_stMemMismatch += MemRestore(scratch);
   Step(hS);
   const Fp b = Fingerprint();
   g_stCompared++;
   const bool dBalls = a.balls != b.balls, dContacts = a.contacts != b.contacts, dPairs = a.pairs != b.pairs, dParts = a.parts != b.parts, dMemory = a.memory != b.memory;
   g_stBalls += dBalls; g_stContacts += dContacts; g_stPairs += dPairs; g_stParts += dParts; g_stMemory += dMemory;
   g_stBand += band;
   g_stBandMismatches += band && (dBalls || dContacts || dPairs || dParts || dMemory);
   bool warnNow = false;
   if (dBalls || dContacts || dPairs || dParts || dMemory)
   {
      g_stMismatches++;
      if (g_stWarned < 200)   // (the counts go on)
      {
         g_stWarned++;
         warnNow = true;
         PLOGW << "SnapshotTest t=" << g_pplayer->m_time_msec << ": the step taken again from the snapshot gave a different result in:" << (dBalls ? " balls" : "") << (dContacts ? " contacts" : "")
               << (dPairs ? " pairs" : "") << (dParts ? " parts" : "") << (dMemory ? " memory" : "") << " (" << g_engaged.size() << " engaged balls" << (band ? ", a band" : "") << ")";
      }
   }
   if (g_stCompared % 500 == 1 || warnNow)
      LogSnapStats();
}


// ---- The overlap check (docs/unified-physics/archive/UnifiedContactDesign.txt section 11, point 2) ----------------------------------------------------------------------------------------------------
// Run after UpdateDisplacements, before the events are dispatched. A free ball found inside a moving part at the end of the cycle was born inside this cycle: a fault (to-do 38: the replay that
// rewound such a cycle never fired in ~2.6 million logged cycles and was deleted). Nothing is changed here: each overlap is a warning (engine time, ball, part, depth; the first 200 printed, all
// counted) so its cause can be found and fixed; the count goes to the cost log and a summary line to the log at the table's end (EndTable; the counters are declared above it).
unsigned ContactSystem::TakeOverlapCount()
{
   const unsigned n = g_overlapCount;
   g_overlapCount = 0;
   return n;
}

void ContactSystem::CheckOverlaps(const float hittime)
{
   ContactSystemImpl::CheckOverlaps(hittime);
}

// hittime: the cycle in the engine's time units (only to skip an empty one)
void ContactSystemImpl::CheckOverlaps(const float hittime)
{
   using namespace RubberContact;
   if (hittime <= 0.f)
      return;
   const double tol = ContactSettings::Get().arrivalDepthUm * 1e-6;
   for (Ball *const b : g_pplayer->m_vball)
   {
      HitBall *const pb = &b->m_hitBall;
      if (pb->m_contact != nullptr || pb->m_bandOwner != nullptr || KickerHold::Held(pb))
         continue;   // only a free ball: an engaged one is the contact system's, a held one the kicker's
      BallSI bs;
      bs.R = (double)pb->m_d.m_radius * U;
      const V3 c = ContactSystemImpl::OwnC(pb);
      for (ContactHost *const o : Hosts())
      {
         ContactMovingPart *const mp = o->MovingPart();
         if (!o->m_enabled || mp == nullptr)
            continue;   // only the part hosts that can be overlapped (collidable)
         // the part finder: only a part whose region where it is now is within the ball's radius (plus the tolerance) can overlap it
         const bool skip = mp->RegionDist(c) > bs.R + tol;
         GroupStep::PartFinderCount *const pc = GroupStep::partFinderProf ? &GroupStep::partFinderCount[typeid(*mp).name()] : nullptr;
         if (pc != nullptr)
         {
            pc->ovCalls++;
            pc->ovProbes += skip ? 0 : 1;
            pc->ovSkips += skip ? 1 : 0;
         }
         if (skip && !GroupStep::FinderCheckEnv())
            continue;
         mp->SetBall(bs);
         const TubeProbe pr = mp->Probe(c);
         if (skip)   // check mode: a skipped part must not overlap
         {
            if (pr.overlap && pr.delta > tol && pc != nullptr)
               pc->ovMismatch++;
            continue;
         }
         if (pr.overlap && pr.delta > tol)
         {
            g_overlapCount++;
            if (++g_overlapTotal <= 200)   // (the count goes on)
            {
               const char *const name = TestDriver::BallName(pb);
               PLOGW << "Overlap t=" << g_pplayer->m_time_msec << " ms: free ball " << (name != nullptr ? name : "?") << " inside moving part " << o->m_name << ", " << pr.delta * 1e6
                     << " um deep at the cycle's end (a fault: find its cause)";
            }
         }
      }
   }
}

// VPX_TRACE_BALL=<driver ball name> (a diagnostic, off by default): that ball's position (U) and velocity at a named stage of the cycle, and, when asked, its contact's items and its
// island, one log line each. Nothing is printed or changed without the variable.
void ContactTraceBall(const char *const stage, const HitBall *const pb, const bool items, const int island)
{
   static const std::string want = []() { const char *const e = getenv("VPX_TRACE_BALL"); return std::string(e != nullptr ? e : ""); }();
   if (want.empty() || pb == nullptr || g_pplayer == nullptr)
      return;
   const char *const name = TestDriver::BallName(pb);
   if (name == nullptr || want != name)
      return;
   std::ostringstream o;
   o << std::fixed << std::setprecision(4) << "TraceBall " << name << " t=" << g_pplayer->m_time_msec << ' ' << stage << " pos " << pb->m_d.m_pos.x << ' ' << pb->m_d.m_pos.y << ' ' << pb->m_d.m_pos.z
     << " vel " << pb->m_d.m_vel.x << ' ' << pb->m_d.m_vel.y << ' ' << pb->m_d.m_vel.z;
   if (items)
   {
      o << " held " << (pb->m_contact != nullptr ? 1 : 0) << " band " << (pb->m_bandOwner != nullptr ? 1 : 0) << " island " << island << " items";
      if (pb->m_contact != nullptr)
         for (const SurfaceContact &it : pb->m_contact->Rows())
            o << ' ' << it.r->Name();
   }
   PLOGI << o.str();
}
// contactsurface.h Owned: the one owned record of KeptRead, KeptHeld and KeptGap (a copy deep-copies into the record already there, its address kept; none copied: freed)
template <class T> Owned<T>::Owned(const Owned &o) : p(o.p != nullptr ? new T(*o.p) : nullptr) {}
template <class T> Owned<T>::Owned(Owned &&o) noexcept : p(o.p) { o.p = nullptr; }
template <class T> Owned<T> &Owned<T>::operator=(const Owned &o)
{
   if (o.p == nullptr)
      Reset();
   else
      Set(*o.p);
   return *this;
}
template <class T> Owned<T> &Owned<T>::operator=(Owned &&o) noexcept
{
   if (this != &o)
   {
      Reset(o.p);
      o.p = nullptr;
   }
   return *this;
}
template <class T> Owned<T>::~Owned() { delete p; }
template <class T> void Owned<T>::Set(const T &x)
{
   if (p == nullptr)
      p = new T(x);
   else if (p != &x)
      *p = x;
}
template <class T> void Owned<T>::Reset(T *const n)
{
   delete p;
   p = n;
}
template struct Owned<GroupStep::Hit>;
template struct Owned<GroupStep::CompactRec>;
template struct Owned<RubberContact::PieceKeep>;
void KeptGap::ClearPieces() const
{
   if (pk == nullptr)
      return;
   pk->p.clear();
   pk->o = nullptr;
   pk->gMin = -INFINITY;
   pk->gC = RubberContact::V3();
}
void KeptRead::Clear()
{
   h.Reset();
   cycle = 0;
}
