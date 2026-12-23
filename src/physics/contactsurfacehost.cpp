// license:GPLv3+

#include "core/stdafx.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <sstream>
#include <array>
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <unordered_map>
#include <intrin.h>

#include "imgui/imgui.h"
#include "parts/ball.h"
#include "physics/contactsurfacehost.h"
#include "physics/cordband.h"
#include "physics/meshholes.h"
#include "physics/coresurfaces.h"
#include "physics/contactmovingpart.h"   // (brief_wo2: the one per-patch writer and node turn, WritePatch / TurnNode)
#include "physics/contactsystem.h"
#include "physics/hitball.h"
#include "physics/magnet.h"
#include "physics/hitflipper.h"
#include "physics/physicsini.h"
#include "ui/live/LiveUI.h"
#include "physics/cabinet/NudgeHandler.h"
#include "physics/PhysicsEngine.h"
#include "parts/rubber.h"
#include "parts/primitive.h"

bool RelookTraceOn();   // VPX_RELOOK_TRACE=1 (contactsystem.cpp): the energy-reach re-look's full log
std::unordered_map<const HitBall *, std::string> &RelookTerms();   // its per-ball bound terms (ContactSystem ReachEnergy)
class ContactSurfaceHost;
static const ContactSurfaceHost *g_relookHost = nullptr;   // VPX_RELOOK_TRACE: the surface whose path test made the inside check (null: the group step's attempt end)

bool ContactTraceDetail()   // VPX_CONTACT_TRACE=2: also the per-cycle lines (ContactTrace, ContactPair): huge logs, the log file rotates; 1 = engage / release / part hit lines only
{
   static const bool on = []() { const char *const e = ContactSystem::EnvVar("VPX_CONTACT_TRACE", "VPX_RING_TRACE"); return e != nullptr && atoi(e) >= 2; }();
   return on;
}

bool ContactTraceOn()   // read once: getenv in a per-cycle path costs microseconds
{
   static const bool on = ContactSystem::EnvVar("VPX_CONTACT_TRACE", "VPX_RING_TRACE") != nullptr;
   return on;
}

namespace
{
   constexpr double U = ContactSystem::kMetresPerUnit;
   constexpr double VS = ContactSystem::kVelocityScale;
   constexpr double kMassUnitKg = ContactSystem::kMassUnitKg;
   using PhysicsIni::Trim;

   // Earliest time t >= 0 at which a point at p0 moving with velocity v is at distance r from the point q (-1 = none)
   double SphereTime(const RubberContact::V3 &p0, const RubberContact::V3 &v, const RubberContact::V3 &q, double r)
   {
      const RubberContact::V3 w = p0 - q;
      const double a = v.Dot(v);
      if (a < 1e-18)
         return -1.0;
      const double b = w.Dot(v);
      const double c = w.Dot(w) - r * r;
      const double disc = b * b - a * c;
      if (disc < 0.0)
         return -1.0;
      const double t = (-b - std::sqrt(disc)) / a;
      return t >= 0.0 ? t : -1.0;
   }
}

bool ContactSurfaceHost::SurfaceHeightAt(const double xU, const double yU, double &zU) const
{
   if (m_surface == nullptr)
      return false;
   const double x = xU * U, y = yU * U;
   bool found = false;
   double best = -1e30;
   for (const RubberContact::SurfaceTri &t : m_surface->tris)
   {
      if (std::abs(t.n.z) < 0.5 || x < t.lo.x || x > t.hi.x || y < t.lo.y || y > t.hi.y)
         continue;
      // point in triangle (xy), then the height of its plane there
      const double d = (t.b.y - t.c.y) * (t.a.x - t.c.x) + (t.c.x - t.b.x) * (t.a.y - t.c.y);
      if (std::abs(d) < 1e-18)
         continue;
      const double l1 = ((t.b.y - t.c.y) * (x - t.c.x) + (t.c.x - t.b.x) * (y - t.c.y)) / d;
      const double l2 = ((t.c.y - t.a.y) * (x - t.c.x) + (t.a.x - t.c.x) * (y - t.c.y)) / d;
      const double l3 = 1.0 - l1 - l2;
      if (l1 < -1e-9 || l2 < -1e-9 || l3 < -1e-9)
         continue;
      const double z = l1 * t.a.z + l2 * t.b.z + l3 * t.c.z;
      if (z > best)
      {
         best = z;
         found = true;
      }
   }
   zU = best / U;
   return found;
}


// ---- The shared finder, piece P1 (to-do 1.34; runs/2026-11-11-finder/design.md sections 1, 2 and 5) ----
//
// The index is built once, before the first cycle, over every static mesh host (a wall, ramp, primitive or the playfield with faces): per object a box tree over its faces'
// tight boxes and the faces' mesh pieces (joined through shared edges), and one box tree over the objects' boxes. In P1 nothing in the engine reads it: only check mode
// (VPX_FINDER_CHECK=1) queries it and compares it, and today's face lists, with a full scan. Collidable is the host's own m_enabled, read at the query (a flag on the leaf).

namespace
{
   using FinderNode = RubberSurface::FinderNode;

   struct FinderObj
   {
      const ContactSurfaceHost *host;
      RubberContact::V3 lo, hi;   // the object's box: its face tree's root, m
   };

   // P5: one static tube's segments found by a ball's query (pieces of the tube host), in index order. cov: every segment whose centreline lies within cov of c0 is in segs (cov < 0: none yet)
   struct TubeSegQ
   {
      const ContactSurfaceHost *tube = nullptr;
      uint64_t ver = ~0ull;      // the ball query's version it was made for (a new query or re-query of the ball makes it anew)
      RubberContact::V3 c0;
      double cov = -1.0;
      std::vector<int> segs;
      uint64_t segGen = 0, featGen = ~0ull;   // build 2: segs' generation (each SegQuery) and the one feats was mapped from
      std::vector<int> feats;                 // build 2: segs as the rubber's shape-table features (segment i -> edge i, its two joints -> corners), sorted (RubberFeatsFor)
   };

   // P5 counters (VPX_CHECK_PROFILE=1 or VPX_FINDER_CHECK=1; diagnostics only): segment queries, re-queries (the static rubbers' lists; their readers are the shape table's)
   struct SegStats
   {
      uint64_t queries = 0, requery = 0;
   };
   SegStats g_segStats;

   // piece 4e counters (always on, in the Finder query totals line; the engine steps on one thread): the old read's per-cycle work (triangle-tree queries: the finder's face query and
   // a gather's candidate scan; face lists built; triangle probes: every face-list reader's call; near passes; face tables begun) and the feature read's (feature-tree queries,
   // feature lists built, feature reads: each read of a ball's feature list)
   struct ReadCounts
   {
      uint64_t triQ = 0, faceLists = 0, triProbes = 0, nearPasses = 0, faceTables = 0, featQ = 0, featLists = 0, featReads = 0;
   };
   ReadCounts g_reads;

   // P2a: one engaged ball's per-cycle query (design.md section 3), kept for the cycle; only the ball's own evaluations (one thread) write it after the gather
   // (RubberContact::ListReach: c0, the query's centre: the ball's centre at the cycle start, m; r, brief_radius: the query's radius (FinderRun's r), m: the feature lists hold
   // every feature whose box lies within r of c0, complete by ListReach's rule)
   struct FinderBallQ : RubberContact::ListReach
   {
      double R = 0.0, reach = 0.0, ext = 0.0;   // ball radius; reach (ContactReachM); ext: how far the ball may stray from c0 inside the volume (reach, 2 x stray after a re-query)
      std::vector<int> objs;     // the objects found (index into the finder's objs), in load order
      std::vector<int> first;    // per found object k: its faces are faces[first[k] .. first[k + 1])
      std::vector<int> faces;    // the faces found, per object in load order
      std::vector<std::vector<int>> per;   // P2b: per finder object (index into the finder's objs), its faces found (empty: not found); items read it in place (SurfaceContact::qFaces)
      std::vector<std::vector<int>> featPer;   // static features piece 3: beside per, per finder object its features within the same volume (sorted ids; filled for an object with a
                                               // feature build, compare mode); the feature read takes it in place of the object's feature tree
   std::vector<int> feats, featFirst;   // piece 4e (static_features = 1): the features found, per found object in load order (featFirst: as first); the kept read's key
      const std::vector<SurfaceContact> *items = nullptr;   // P2b: the ball's surfaces this cycle (FinderBind): a re-query counts the objects it finds that are not among them
      RubberContact::V3 vPrev;   // the ball's velocity at the last query (m/s): the acceleration is its change over one cycle
      uint64_t vPrevCycle = 0;
      bool queried = false;
      int reqThis = 0;           // re-queries in the current cycle
      bool energy = false;       // the energy reach: this cycle's query reached the ball's energy travel (a re-look is then a fault, logged)
      double reqNs = 0.0;        // time spent in re-queries, ns (summed at the totals)
      uint64_t reqNew = 0;       // P2b: objects a re-query found that were not among the ball's surfaces (summed at the totals); re-engage: each counted once per cycle, as recorded below
      std::vector<int> candObjs;  // contact table: this cycle's candidate mesh objects from the ball's TableQuery (sorted), valid when candCycle is the finder's cycle and not candAll
      uint64_t candCycle = ~0ull;
      bool candAll = true;
      std::vector<int> pend;     // re-engage: those objects, recorded for engagement in the cycle (the group step takes them: FinderTakeNew)
      std::vector<std::pair<int, uint32_t>> pendAt;   // beside pend (diagnostics): the calling stage (ContactProf::StageCur) and the table time (ms) of the re-query that recorded it
      std::vector<char> pendTested;   // beside pend: box-tested by a group step this cycle (one never tested at the next query: the ball was not stepped, a fault)
      uint64_t ver = 0;          // P3a: the query's version: each query, re-query and bind starts every table of the ball anew
      std::vector<RubberContact::FaceTable> tab;   // P3a: per finder object, the ball's measurement table of its faces in per[k] (one per ball position)
      const HitBall *ball = nullptr;   // P3a: the ball (check mode's log)
      std::vector<TubeSegQ> tq;     // P5: per static tube the ball reads, its segments found by the query (made at the tube's first read after each query, around c0 within the volume)
      std::string terms;            // VPX_RELOOK_TRACE: the bound's terms at this query (ReachEnergy); relooked: a re-look this cycle (its actual move is logged at the next query)
      bool relooked = false;
      // the additions to the ball's kept position since c0 (FinderInsideQ's rounding room): 0 at each query; addsLive: the group step's own count while it steps the ball
      // (GroupStep::Ball::adds, saved and put back with the position: FinderAddsBind), else adds
      int adds = 0;
      const int *addsLive = nullptr;
      // reads piece 4 (ReadsDesign 2): this cycle's query found the same objects and faces as the ball's last query or re-query (by content), valid while runs is sameRuns
      // (no query run since: ver is no count of runs, a bind raises it too)
      bool same = false;
      uint64_t runs = 0, sameRuns = 0;   // runs: the ball's query runs (FinderRun)
   };

   // the timing counters' histogram: 10 ns bins up to 200 us
   struct FinderHist
   {
      std::vector<uint32_t> b = std::vector<uint32_t>(20001, 0);
      uint64_t n = 0;
      double sum = 0.0, worst = 0.0;
      void Add(const double ns)
      {
         b[std::min((size_t)std::max(ns / 10.0, 0.0), b.size() - 1)]++;
         n++;
         sum += ns;
         worst = std::max(worst, ns);
      }
      double P(const double q) const
      {
         uint64_t acc = 0;
         const uint64_t need = (uint64_t)std::ceil(q * (double)n);
         for (size_t i = 0; i < b.size(); i++)
            if ((acc += b[i]) >= need)
               return (double)(i + 1) * 10.0;
         return worst;
      }
   };

   struct FinderIndex
   {
      bool built = false, on = false;
      std::vector<FinderObj> objs;     // in the host registry's order (load order)
      std::vector<ContactSurfaceHost::TableBox> others;   // contact table: the non-mesh hosts and the cord bands in the object tree (tree item objs.size() + j)
      std::vector<FinderNode> nodes;   // the box tree over the objects
      std::vector<int> order;
      // P2a: the per-cycle queries and their counters
      std::unordered_map<const HitBall *, FinderBallQ> balls;   // node-based: an item's pointer to its ball's query stays valid as balls are added
      uint64_t cycle = 0, queries = 0, noPrev = 0, objsFound = 0, facesFound = 0, qCycles = 0, reqCycles = 0, reqTotal = 0;
      uint64_t queriesAt = 0, reqNewObj = 0;   // P2b: queries with no cycle bookkeeping (FinderQueryAt); objects a re-query found that were not among the ball's surfaces
      // energy queries: solver trial points outside the bound (FinderInsideQ: counted only, read with the cycle's list, never re-queried); converged attempt ends outside it
      // (FinderInsideQ, faults: re-queried as the safety net when beyond the query's extent too); accepted positions outside the bound (FinderAccepted, faults)
      uint64_t trialOut = 0, endOut = 0, acceptedOut = 0;
      int reqWorst = 0;
      FinderHist qNs, qObjNs;          // query time per ball-cycle; per ball-cycle and object found
      uint32_t nextTotalsMs = 0;
      // check mode
      std::mutex mtx;
      uint64_t evals = 0, facesNear = 0, missA = 0, missB = 0, gathers = 0, gMissA = 0, gMissB = 0, missQ = 0, gMissQ = 0, gWider = 0, noQ = 0;
      std::map<std::string, std::array<uint64_t, 5>> byObj;   // object -> misses: list, index, gather, object tree, per-cycle query
      int logged = 0;
      bool notifiedA = false, notifiedB = false, notifiedG = false, notifiedQ = false;
      uint32_t nextReportMs = 0;   // check mode: the totals are also written once a second of table time (a run may end without closing the table)
      void Reset()   // the table closes (its first mesh host is deleted): the next table builds its own
      {
         built = on = false;
         objs.clear();
         others.clear();
         nodes.clear();
         order.clear();
         balls.clear();
         cycle = queries = noPrev = objsFound = facesFound = qCycles = reqCycles = reqTotal = 0;
         queriesAt = reqNewObj = 0;
         trialOut = endOut = acceptedOut = 0;
         reqWorst = 0;
         qNs = FinderHist();
         qObjNs = FinderHist();
         nextTotalsMs = 0;
         evals = facesNear = missA = missB = gathers = gMissA = gMissB = missQ = gMissQ = gWider = noQ = 0;
         byObj.clear();
         logged = 0;
         notifiedA = notifiedB = notifiedG = notifiedQ = false;
         nextReportMs = 0;
      }
   };
   FinderIndex g_finder;
   // the object tree's item i: a mesh object (i < objs.size()) or a contact table item (others)
   inline void ObjBox(const FinderIndex &g, const int i, RubberContact::V3 &lo, RubberContact::V3 &hi)
   {
      if (i < (int)g.objs.size())
      {
         lo = g.objs[i].lo;
         hi = g.objs[i].hi;
      }
      else
      {
         lo = g.others[(size_t)i - g.objs.size()].lo;
         hi = g.others[(size_t)i - g.objs.size()].hi;
      }
   }
   // re-engage (design runs/2026-11-13-finder-reengage): some ball has an object recorded for engagement; the joins' counters (reset with the finder at table close)
   bool g_joinPendAny = false;
   struct JoinStats
   {
      uint64_t joins = 0, again = 0, insideAtStart = 0, notHandled = 0, capHit = 0, timed = 0, items = 0, touched = 0;
      double ns = 0.0;
      std::map<std::string, uint64_t> byKind;
      uint64_t pendNever = 0;   // objects found, box-tested and never reached by a step in their cycle (left out correctly)
      double rerunNs = 0.0, worstSteps = 0.0, worstSetup = 0.0, worstRerun = 0.0;   // VPX_CHECK_PROFILE: re-run attempts' time; the worst cycle with a join (its whole group step time, its setup and re-runs)
      uint64_t reruns = 0, cyclesTimed = 0, worstMs = 0;
      long worstReruns = 0;
      bool notified = false;
      int logged = 0;
   };
   JoinStats g_join;
   // the calling stage of a re-query, one word (ContactProf::StageId; "other": a stage that sets none)
   const char *StageWord(const int s)
   {
      static const char *const w[ContactProf::StCount] = { "other", "groupshape", "loadstate", "engagenear", "engage", "writeback", "release" };
      return s >= 0 && s < ContactProf::StCount ? w[s] : "?";
   }
   // an object recorded for the ball and not taken before its next query: not handled mid-cycle (a ball not on the group step this cycle)
   void JoinLeftover(FinderBallQ &q)
   {
      if (q.pend.empty())
         return;
      for (size_t i = 0; i < q.pend.size(); i++)
      {
         const int k = q.pend[i];
         const std::pair<int, uint32_t> at = i < q.pendAt.size() ? q.pendAt[i] : std::make_pair(-1, 0u);
         if (i < q.pendTested.size() && q.pendTested[i])
         {
            g_join.pendNever++;   // found, its box out of every step's path this cycle: never joined, correctly
            continue;
         }
         const std::string why = "the ball was not stepped by the group step after it was found (re-query by " + std::string(StageWord(at.first)) + " at t=" + std::to_string(at.second) + ")";
         ContactSurfaceHost::FinderJoinNotHandled(q.ball, k >= 0 && k < (int)g_finder.objs.size() && g_finder.objs[k].host != nullptr ? g_finder.objs[k].host->Name() : std::string("?"), why.c_str());
      }
      q.pend.clear();
      q.pendAt.clear();
      q.pendTested.clear();
   }

   // shared_finder P3a counters: one contact check = one outermost Probe or ProbePatch of a static mesh host with a measurement table
   struct FinderTabStats
   {
      uint64_t checks = 0, fills = 0, reads = 0, mism = 0;          // the whole run
      uint64_t rowChecks = 0, rowFills = 0, rowReads = 0;           // since the cost log's last row (FinderTabTake)
      std::vector<uint64_t> perCyc = std::vector<uint64_t>(4097, 0);   // contact checks per ball, object and cycle (last bin: 4096 and more)
      uint64_t perCycWorst = 0;
      std::vector<uint64_t> ticks = std::vector<uint64_t>(65537, 0);   // time per contact check, 16-tick bins (TSC)
      uint64_t tickSum = 0, tickWorst = 0;
      uint64_t tsc0 = 0;
      std::chrono::steady_clock::time_point t0;
      int logged = 0;
      uint64_t passes = 0, nearVisit = 0, nearFills = 0, nearIn = 0, nearList = 0;   // P3b counters (check or profile mode): near passes made, faces box-tested and measured by them, faces handed over, query-list length
      uint64_t efills = 0, ereads = 0, emism = 0;   // P3c (check or profile mode): edges measured, edge reads, check-mode edge mismatches
      uint64_t cbMism = 0;   // cut B check mode: skippable calls whose full law ended with more than one peak
      uint64_t nearMiss = 0, probeDiff = 0, nearBox = 0;   // P3b check mode: faces within R the near pass did not hand over; probe answers that differ from the whole list's; box tests (counters)
      int loggedNear = 0;
      std::vector<uint64_t> cornerTicks = std::vector<uint64_t>(65537, 0);   // P3b: time per contact check on the rubber corners (design.md section 7), 16-tick bins
      uint64_t cornerSum = 0, cornerN = 0;
      struct ObjNear   // P3b2 (check or profile mode): per object, near passes made, query-list faces, faces past the box, the pass's ticks
      {
         uint64_t passes = 0, list = 0, visit = 0, ticks = 0;
         ContactProf::ObjBars bars;   // mc-cost profile (diagnostics only)
      };
      std::map<std::string, ObjNear> perObj;
   };
   FinderTabStats g_tab;
   thread_local int g_tabDepth = 0;

   uint64_t HistP(const std::vector<uint64_t> &h, const double q)   // the bin holding quantile q
   {
      uint64_t n = 0;
      for (const uint64_t b : h)
         n += b;
      const uint64_t need = std::max<uint64_t>((uint64_t)std::ceil(q * (double)n), 1);
      uint64_t acc = 0;
      for (size_t i = 0; i < h.size(); i++)
         if ((acc += h[i]) >= need)
            return i;
      return h.size() - 1;
   }

   thread_local int g_finderDepth = 0;   // check mode: one check per evaluation (ProbePatch calls Probe)
   struct FinderGuard
   {
      const bool on;
      explicit FinderGuard(const bool o) : on(o) { if (on) g_finderDepth++; }
      ~FinderGuard() { if (on) g_finderDepth--; }
   };

   bool FinderCheckOn()
   {
      static const bool on = [] { const char *e = std::getenv("VPX_FINDER_CHECK"); return e != nullptr && e[0] == '1'; }();
      return on;
   }

   // patch check mode (VPX_PATCH_CHECK=1, diagnostics only; runs/2026-11-22-per-peak P1): at every ProbePatch of a static host, the patch list's summed (s25, g) against
   // today's merged answer, both read back from the probes (s25 = delta^2.5, g = normal grad delta^1.5); relative difference (s25 by s25, g by d^1.5) > 1e-12 is a mismatch
   bool PatchCheckOn()
   {
      static const bool on = [] { const char *e = std::getenv("VPX_PATCH_CHECK"); return e != nullptr && e[0] == '1'; }();
      return on;
   }
   struct PatchCheckStats
   {
      uint64_t probes = 0, one = 0, two = 0, more = 0, mism = 0;
      double worst = 0.0;
   };
   PatchCheckStats g_patchCheck;
   std::mutex g_patchCheckMu;

   void PatchCompare(const std::string &name, const RubberContact::TubeProbe &pr, const std::vector<RubberContact::TubeProbe> &list)
   {
      const auto terms = [](const RubberContact::TubeProbe &p, double &s25, RubberContact::V3 &g) {
         const double d = p.delta;
         if (d <= 0.0)
            return;
         const double d15 = d * std::sqrt(d);
         s25 += d * d15;
         g = g + p.normal * (p.grad * d15);
      };
      double s0 = 0.0, s1 = 0.0;
      RubberContact::V3 g0, g1;
      terms(pr, s0, g0);
      for (const RubberContact::TubeProbe &p : list)
         terms(p, s1, g1);
      double rel = 0.0;
      if (s0 > 0.0 || s1 > 0.0)
      {
         const double s = std::max(s0, s1);
         rel = std::max(std::abs(s1 - s0) / s, (g1 - g0).Length() / std::pow(s, 0.6));
      }
      const std::lock_guard<std::mutex> lock(g_patchCheckMu);
      PatchCheckStats &st = g_patchCheck;
      st.probes++;
      (list.size() <= 1 ? st.one : list.size() == 2 ? st.two : st.more)++;
      st.worst = std::max(st.worst, rel);
      if (rel > 1e-12 && st.mism++ < 20)
      {
         std::ostringstream o;
         o << "Patch check mismatch: object " << name << ", merged depth " << pr.delta << " m, patches " << list.size() << ", depths";
         for (const RubberContact::TubeProbe &p : list)
            o << " " << p.delta;
         o << ", rel diff " << rel;
         PLOGW << o.str();
      }
   }
   // ---- static features piece 4 (StaticSurfaceDesign 7.3 piece 4; runs/2026-12-07-surface-p4/brief_4a.md): with [Contact] static_features = 1 the engine reads a static mesh by its
   // features (coresurfaces.h FeatureRead, FeatureNearest): the contact read, its patches and pieces, the step-start entries, the link windows and the push-out's nearest read.
   // Piece ids: CoreSurf::kFeatPiece + the feature id. Piece 4e (runs/2026-12-07-surface-p4/brief_4e.md): the query, Probe, PathReach, OnePlane and NoFaces read the features too; no
// face list is built or read per cycle outside the check and compare modes ----
   bool FeatOn(const int coreObj) { return coreObj >= 0 && coreObj < (int)CoreSurf::TheWorld().objs.size() && CoreSurf::TheWorld().objs[coreObj].feat.links.built; }
   int FeatPc(const int f) { return f < 0 ? RubberContact::PatchPieceList::kNoPiece : CoreSurf::kFeatPiece + f; }
   int FeatOfPc(const int id) { return id >= CoreSurf::kFeatPiece && id != RubberContact::PatchPieceList::kNoPiece ? id - CoreSurf::kFeatPiece : -1; }
   // the ball's feature list of the object (piece 3: filled by the query that gave the item its faces), else null (the read then takes the feature tree or every feature, counted)
   std::atomic<long long> g_featNoList { 0 }, g_featGap { 0 };   // reads with no list; reads with no feature pressed whose nearest point lies within R (a gap between the features' cones)
   std::atomic<long long> g_nearTree { 0 };   // brief_radius: nearest reads given a list that was not complete for their radius (read by the object's tree; logged with the finder totals)
   std::atomic<long long> g_room2[5] = { { 0 }, { 0 }, { 0 }, { 0 }, { 0 } };   // room2 (brief_room2.md): FeatureProbe's unpressed reads: (b) exact in the room, (c) searched again, (c) dL kept, none listed (the tree: searched), room3: none listed, not there (logged with the finder totals)
   // (brief_radius: c0, r: the ball's query the list came from, its centre and radius, set with a list)
   const std::vector<int> *FeatListOf(const SurfaceContact &it, const int k, RubberContact::V3 *const c0 = nullptr, double *const r = nullptr)
   {
      const FinderBallQ *const q = static_cast<const FinderBallQ *>(it.finderQ);
      const std::vector<int> *const l = q != nullptr && g_finder.on && k >= 0 && k < (int)q->featPer.size() && it.qObj == k ? &q->featPer[k] : nullptr;   // (piece 4e: keyed by the object index)
      g_reads.featReads++;
      if (l == nullptr && g_featNoList.fetch_add(1) == 0)
         PLOGW << "static_features: a read with no feature list (read by the feature tree or every feature; counted)";
      if (l != nullptr && c0 != nullptr)
      {
         *c0 = q->c0;
         *r = q->r;
      }
      return l;
   }
   // a feature's own geometry as a piece (PieceData: a region its plane and outline, kind 4; an edge its segment, kind 1; a corner its point, kind 2) and as a patch's reference
   // (HitPatch gk: a region its plane through the patch's normal, kind 0)
   RubberContact::PieceGeo FeatPieceGeo(const CoreSurf::Object &o, const int f, const bool patch)
   {
      const CoreSurf::Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
      RubberContact::PieceGeo g;
      if (f < 0)
         return g;
      if (f < NR)
      {
         g.kind = patch ? 0 : 4;
         g.reg = patch ? nullptr : &ft.shapes[f];
      }
      else if (f < NR + NE)
      {
         g.kind = 1;
         g.a = o.vtx[ft.edges[f - NR].v0];
         g.b = o.vtx[ft.edges[f - NR].v1];
      }
      else if (f >= ft.CurveBase())   // surface bundle B: a curved feature, kind 6 (piece and patch): its shape (RubberContact::CurveShape, CurveNearest)
      {
         g.kind = 6;
         g.cur = &ft.curves[f - ft.CurveBase()];
         g.a = g.cur->c;
      }
      else if (f >= ft.GrooveBase())   // piece 5a: a groove, kind 5 (piece and patch): a its axis's start, b its unit axis times Rg (rubbercontact.h PieceGeo)
      {
         const CoreSurf::GrooveFeat &gr = ft.grooves[f - ft.GrooveBase()];
         g.kind = 5;
         g.a = gr.a0;
         g.b = gr.u * gr.Rg;
      }
      else
      {
         g.kind = 2;
         g.a = o.vtx[ft.corners[f - NR - NE]];
      }
      return g;
   }
   // ---- the nearest-point check (VPX_FEATURE_NEAREST_CHECK=1, read once; diagnostics only, no answer changes; runs/2026-12-08-surface-split/brief_near.md, strict form
   // brief_radius.md): FeatureNearest's answer at c within its radius rho (FeatureProbe's unpressed branch) beside the reference: the nearest face
   // within the same rho by brute force over every face of the object (CoreSurf::TodayDist: no tree, no list), or none. Per object and per kind of the feature found (FeatKind; '-':
   // none found): reads, both none, feature none / face found (a miss), feature found / face none, both found with |d diff| over the feature's float band (FeatLinks::fBand); the
   // largest |d diff| (a miss: rho - d face; feature found / face none: rho - d feature, each the least the difference can be) and angle between the two normals (both found); the
   // 3 worst reads by |d diff|. Expected by design, counted apart by kind: a curved feature (K, G) against its polygon faces up to the sagitta. Totals once a second of table time
   // (FinderTotals) and at the table's close (FinderClose) ----
   bool NearCheckOn()
   {
      static const bool on = [] { const char *e = std::getenv("VPX_FEATURE_NEAREST_CHECK"); return e != nullptr && e[0] == '1'; }();
      return on;
   }
   constexpr int kNcKinds = 6;
   const char kNcKind[kNcKinds] = { '-', 'R', 'E', 'C', 'G', 'K' };   // none found; FeatKind: region, edge, corner, groove, curve
   struct NearCheckObj
   {
      long long reads[kNcKinds] = {}, faceNone[kNcKinds] = {}, overBand[kNcKinds] = {}, bothNone = 0, miss = 0;
      double maxD[kNcKinds] = {}, maxAng[kNcKinds] = {};
      struct Worst
      {
         double dd = -1.0, rho = 0.0, df = -1.0, dr = -1.0;   // (df, dr -1: none within rho)
         RubberContact::V3 c;
         int feat = -1, face = -1;
         char kind = '-';
      } worst[3];
   };
   std::mutex g_nearMu;
   std::map<std::string, NearCheckObj> g_near;   // (a node per object at its first read; none per read)
   void NearCheck(const CoreSurf::Object &o, const RubberContact::V3 &c, const double rho, const bool found, const double dist, const RubberContact::V3 &n, const int id)
   {
      if (!NearCheckOn())
         return;
      int face;
      RubberContact::V3 qr;
      const double dAll = CoreSurf::TodayDist(o, c, face, nullptr, &qr);
      const bool faceIn = face >= 0 && dAll < rho;   // the reference within the same rho
      const std::lock_guard<std::mutex> lock(g_nearMu);
      NearCheckObj &s = g_near[o.name];
      const char fk = found ? CoreSurf::FeatKind(o, id) : '-';
      int k = 0;
      while (k < kNcKinds - 1 && kNcKind[k] != fk)
         k++;
      s.reads[k]++;
      double dd = 0.0, ang = 0.0;
      if (!found && !faceIn)
      {
         s.bothNone++;
         return;
      }
      if (!found)
      {
         s.miss++;
         dd = rho - dAll;
         if (s.miss <= 5)   // (plan step 2: each miss printed, at most 5 per object)
            PLOGI << "Feature nearest check miss (feature none, face found): " << o.name << ": c (" << c.x << ", " << c.y << ", " << c.z << ") m, rho " << rho << " m, face " << face << " at " << dAll << " m";
      }
      else if (!faceIn)
      {
         s.faceNone[k]++;
         dd = rho - dist;
      }
      else
      {
         dd = std::abs(dist - dAll);
         if (dAll > 1e-12)
            ang = std::acos(std::clamp(n.Dot((c - qr) / dAll), -1.0, 1.0));
         const std::vector<double> &band = o.feat.links.fBand;
         if (dd > (id < (int)band.size() ? band[id] : 0.0))
            s.overBand[k]++;
      }
      s.maxD[k] = std::max(s.maxD[k], dd);
      s.maxAng[k] = std::max(s.maxAng[k], ang);
      for (int w = 0; w < 3; w++)
         if (dd > s.worst[w].dd)
         {
            for (int x = 2; x > w; x--)
               s.worst[x] = s.worst[x - 1];
            NearCheckObj::Worst &v = s.worst[w];
            v.dd = dd;
            v.rho = rho;
            v.df = found ? dist : -1.0;
            v.dr = faceIn ? dAll : -1.0;
            v.c = c;
            v.feat = found ? id : -1;
            v.face = faceIn ? face : -1;
            v.kind = fk;
            break;
         }
   }
   void NearCheckLog(const bool close)
   {
      if (!NearCheckOn())
         return;
      const std::lock_guard<std::mutex> lock(g_nearMu);
      for (const auto &[name, s] : g_near)
      {
         std::ostringstream m;
         m << "Feature nearest check" << (close ? " totals" : "") << ": " << name << ": both none " << s.bothNone << ", misses (feature none, face found) " << s.miss << ";";
         for (int k = 0; k < kNcKinds; k++)
            if (s.reads[k] > 0)
               m << " " << kNcKind[k] << " reads " << s.reads[k] << ", face none " << s.faceNone[k] << ", over band " << s.overBand[k] << ", largest |d diff| " << s.maxD[k]
                 << " m, largest angle " << s.maxAng[k] << " rad;";
         m << " worst:";
         for (const NearCheckObj::Worst &v : s.worst)
            if (v.dd >= 0.0)
               m << " [c (" << v.c.x << ", " << v.c.y << ", " << v.c.z << ") rho " << v.rho << " |d diff| " << v.dd << " d feat " << v.df << " (" << v.kind << v.feat << ") d faces " << v.dr
                 << " (face " << v.face << ")]";
         PLOGI << m.str();
      }
   }
   // the read: the merged answer (deepest feature's point, distance and seg), the patch list, each patch's pieces (ids, PieceData with the edge's two regions as neighbours) and its
   // reference geometry; the level form's peaks and passes as MergeBars writes them (a single node: its one peak, as MergeBars gives it). Nothing pressed: the nearest feature's
   // distance and normal (approach, arrival, the touch prediction read it). brief_radius: that nearest read is exact within rho_n: with a list, rho_n = r - |c - c0| (the ball's query
   // c0, r: the list is complete there), none found: clear by at least rho_n (dist rho_n, delta R - rho_n, seg -1); no list (or c outside the query's volume): the tree within bs.R
   // soft_sink (brief_sink2 item 1; DevelopmentRules 8): a read's failed set solve shown once per object, status and table start (one WARN and one on-screen notice)
   inline void SinkFailNotice(const CoreSurf::Object &o)
   {
      if (CoreSurf::g_softSinkFailNew.load(std::memory_order_relaxed) < 0)
         return;
      const int st = CoreSurf::g_softSinkFailNew.exchange(-1);
      if (st >= 0)
         ContactSystem::NoticeRetired("soft_sink: object " + o.name + ": a set solve failed (" + (st == DentSet::kNoRoot ? "Newton found no root" : "the inner matrix not positive definite")
                                      + "): its evaluation failed and the step halved (counted: the group stats' soft_sink failed)");
   }
   RubberContact::TubeProbe FeaturePressed(const CoreSurf::Object &o, const double R, const RubberContact::V3 &c, const CoreSurf::FeatAnswer &fa,
                                           std::vector<RubberContact::TubeProbe> *const out);
   // StepListDesign 8 (s8b): FeatureNearest's listed search (room2's (a)) from the item's kept pieces pk, each piece measured only when needed and only once here (PieceAt).
   // Each listed piece's bound: its kept lb less the ball's move since (a distance changes no faster than the centre moves, in the read's frame where the surface stands
   // still); a piece new to the set: pk.gMin less the move. Measured: a piece whose bound is within R + rho + pk.reach (it could press, or the step rule could take it or its
   // entry), then, in rising bound order, every piece whose bound is <= the least measured distance (ties included: it could be the nearest). The pick: the first in list
   // order with the least measured answer, by '<' (FeatureNearest's loop: any piece not measured is beyond it). Kept: each measured piece's lb and c, the others as they were,
   // gMin = the least lower bound over the list and its room lr (an unlisted piece lies at least lr away). False: a measured piece within R + rho (FeatureRead could take a
   // node there: the full read, as before)
   static bool PiecesNearest(const CoreSurf::Object &o, const RubberContact::V3 &c, const double R, const double rho, const std::vector<int> &list, const double lr,
                             RubberContact::PieceKeep &pk, bool &any, double &dL, RubberContact::V3 &q, RubberContact::V3 &n, int &id)
   {
      using RubberContact::V3;
      using RubberContact::PieceRec;
      if (pk.o != &o)   // (another object: none kept; a read-only read then reads in full)
      {
         if (!pk.renew)
            return false;
         pk.p.clear();
         pk.o = &o;
         pk.gMin = -INFINITY;
         pk.gC = V3();   // (with gMin: no centre kept from another object's pieces)
      }
      struct Val
      {
         double b, dist, lb;
         V3 q, n;
         int id;
         bool got, ans;
      };
      thread_local std::vector<Val> v;
      thread_local std::vector<int> ord;
      thread_local std::vector<PieceRec> np;
      const size_t N = list.size();
      v.resize(N);
      ord.clear();
      const double gNew = pk.gMin - (c - pk.gC).Length();
      for (size_t j = 0; j < N; j++)
      {
         const auto f = std::lower_bound(pk.p.begin(), pk.p.end(), list[j], [](const PieceRec &r, const int i) { return r.id < i; });
         v[j].b = f != pk.p.end() && f->id == list[j] ? f->lb - (c - f->c).Length() : gNew;
         v[j].got = false;
      }
      double best = INFINITY;
      const auto measure = [&](const size_t j) {
         Val &x = v[j];
         x.got = true;
         x.ans = CoreSurf::PieceAt(o, list[j], c, x.dist, x.q, x.n, x.id, x.lb);
         if (x.ans && x.dist < best)
            best = x.dist;
         GroupStep::pieceStats.pkMeasured++;
      };
      const double need = R + rho + pk.reach;
      for (size_t j = 0; j < N; j++)
         if (v[j].b <= need)
            measure(j);
         else
            ord.push_back((int)j);
      std::sort(ord.begin(), ord.end(), [](const int a, const int b) { return v[(size_t)a].b < v[(size_t)b].b; });
      for (const int j : ord)
      {
         if (v[(size_t)j].b > best)
            break;
         measure((size_t)j);
      }
      bool press = false;
      const int nR = (int)o.feat.regions.size();
      double gMin = lr;
      double pick = INFINITY;
      id = -1;
      np.clear();
      for (size_t j = 0; j < N; j++)
      {
         const Val &x = v[j];
         if (!x.got)
         {
            GroupStep::pieceStats.pkCarried++;
            gMin = std::min(gMin, x.b);
            np.push_back({ list[j], x.b, c });   // (its bound kept as a measure at c: the same bound later, b - |c' - c|)
            continue;
         }
         press = press || (!(x.lb > R + rho) && (list[j] >= nR || CoreSurf::RegionHolds(o, list[j], c)));   // (a region presses only where it holds c: FeatTakeAt's test)
         gMin = std::min(gMin, x.lb);
         np.push_back({ list[j], x.lb, c });
         if (x.ans && x.dist < pick)
         {
            pick = x.dist;
            q = x.q;
            n = x.n;
            id = x.id;
         }
      }
      if (pk.renew)   // (only the step start's own read renews the kept pieces; a trial's or the touch check's reads them only)
      {
         std::sort(np.begin(), np.end(), [](const PieceRec &a, const PieceRec &b) { return a.id < b.id; });
         pk.p.swap(np);
         pk.gMin = gMin;
         pk.gC = c;
      }
      dL = pick;
      any = id >= 0;
      return !press;
   }
   RubberContact::TubeProbe FeatureProbe(const CoreSurf::Object &o, const RubberContact::BallSI &bs, const RubberContact::V3 &c, const double rho, const std::vector<int> *const list,
                                         const RubberContact::V3 &c0, const double qr, std::vector<RubberContact::TubeProbe> *const out,
                                         const bool startPressed)   // (StaticSurfaceDesign 11.3 rule c: the end read of a contact pressing at its step's start, d0 > 0; every other read false)
   {
      using RubberContact::V3;
      using RubberContact::TubeProbe;
      using RubberContact::PatchPieceList;
      thread_local CoreSurf::FeatAnswer fa;
      const double lr = list != nullptr ? RubberContact::ListReach { c0, qr }.Room(c) : 0.0;   // (the list's room at c: ListReach, FeatureNearest's rule; no list: room 0)
      // StepListDesign 8 (s8b): a step-start read with the item's kept pieces (g_pieceKeep) and a list: its listed search from its pieces (PiecesNearest); no piece within
      // R + rho: FeatureRead would take no node (FeatNodeAt: a node only nearer than R + its rounding), so no FeatureRead and the !overlap branch below runs on that search
      RubberContact::PieceKeep *const pk = list != nullptr && !startPressed ? RubberContact::g_pieceKeep : nullptr;
      bool kAny = false;
      double kL = INFINITY;
      V3 kq, kn;
      int kId = -1;
      const bool lean = pk != nullptr && PiecesNearest(o, c, bs.R, rho, *list, lr, *pk, kAny, kL, kq, kn, kId);
      if (pk != nullptr)
      {
         pk->lean = lean;
         (lean ? GroupStep::pieceStats.pkLean : GroupStep::pieceStats.pkFull)[pk->caller]++;
      }
      if (!lean || pk->check)
         CoreSurf::FeatureRead(o, c, bs.R, rho, fa, list);
      if (CoreSurf::g_coneFailNew.load(std::memory_order_relaxed) && CoreSurf::g_coneFailNew.exchange(false))   // (brief_ring2 K: shown once, rule 8)
         ContactSystem::NoticeRetired("static_curves: object " + o.name + ": a cone's span end did not converge (counted, logged; the bracket's middle taken)");
      SinkFailNotice(o);
      TubeProbe pr;
      if (lean || !fa.overlap)
      {
         double dist;
         V3 q, n;
         int id;
         bool fellBack;
         const double rhoN = lr > 0.0 ? lr : bs.R;
         // room2 (runs/2026-12-09-author-curves/brief_room2.md; StaticSurfaceDesign 11.3): (a) every listed feature at its true distance, however far: dL, the nearest listed;
         // (b) dL <= room: exact (an unlisted feature lies at least the room away). (c) else an unlisted one could be nearer, at >= room: the tree within dL (strictly nearer)
         // only when that could change the push: the end read of a contact pressing at its step's start (startPressed: its chord force takes d1) or room < R (an unlisted feature
         // could press); otherwise dL stands (the true gap >= room - R >= 0 and <= dL - R: no push either way). (d) the room's bound is never written as a depth
         double dL;
         bool any;
         if (lean)
         {
            any = kAny;
            dL = kL;
            id = kId;
            if (any)
            {
               q = kq;
               n = kn;
            }
            if (pk->check)   // (VPX_CARRY_CHECK: the full read's own search beside it, bit for bit: no overlap, the same pick)
            {
               double dC;
               V3 qC, nC;
               int idC;
               const bool anyC = CoreSurf::FeatureNearest(o, c, INFINITY, list, c0, qr, dC, qC, nC, idC, fellBack, true);
               GroupStep::pieceStats.pkChecked++;
               if (fa.overlap || anyC != any || dC != dL || idC != id || (any && (qC.x != q.x || qC.y != q.y || qC.z != q.z || nC.x != n.x || nC.y != n.y || nC.z != n.z)))
                  if (++GroupStep::pieceStats.pkBad <= 3)
                     PLOGW << std::setprecision(17) << "VPX_CARRY_CHECK pieces: object " << o.name << " overlap " << fa.overlap << ": kept pick " << id << " " << dL << " m, full read's " << idC << " " << dC << " m";
            }
         }
         else
            any = CoreSurf::FeatureNearest(o, c, INFINITY, list, c0, qr, dL, q, n, id, fellBack, true);   // (a): the listed features, however far
         dist = dL;
         bool notThere = false;
         if (any && dL <= lr)
            g_room2[0].fetch_add(1, std::memory_order_relaxed);
         else if (!any && list != nullptr && !startPressed && lr >= bs.R)   // room3 (brief_room3.md): none listed = the nearest listed infinitely far, so (c) as written:
         {                                                                             // no piece can press (an unlisted one is >= room >= R away); 'not there' (dist 0, delta -1, seg -1:
            g_room2[4].fetch_add(1, std::memory_order_relaxed);                        // ProbeSeg / NearestOf write h.delta -1, as a far contact's end), never the room's bound
            notThere = true;
         }
         else if (!any || startPressed || lr < bs.R)   // (none listed: searched only for an end-pressing read or room < R, (c); no list: room 0, the tree)
         {
            g_room2[any ? 1 : 3].fetch_add(1, std::memory_order_relaxed);
            double dT;
            V3 qT, nT;
            int idT;
            if (CoreSurf::FeatureNearest(o, c, dL, list, c0, qr, dT, qT, nT, idT, fellBack))   // (the old tube list read's rule, brief_dedup3 row 15: the list is not complete out to dL here, so FeatureNearest looks again in the tree within dL; none listed: every feature)
            {
               any = true;
               dist = dT;
               q = qT;
               n = nT;
               id = idT;
            }
         }
         else
         {
            g_room2[2].fetch_add(1, std::memory_order_relaxed);
            pr.gapFloor = lr - bs.R;   // (brief_aftercheck rule 7a: an unlisted feature lies at least the room away; the nearest listed beyond it is kept as the read, the far test takes the min)
         }
         if (notThere)
         {
            pr.delta = -1.0;   // (room3: not there; the one return below)
            pr.gapFloor = lr - bs.R;   // (brief_dedup3 item 2: the gap is at least the room less R; the far test reads it, every other reader the 'not there')
         }
         else if (!any)   // (an object with no live feature)
         {
            NearCheck(o, c, rhoN, false, 0.0, V3(), -1);
   // (VPX_FEATURE_NEAREST_CHECK=1 only)
            pr.dist = rhoN;   // clear by at least rho_n
            pr.delta = bs.R - rhoN;
         }
         else
         {
            NearCheck(o, c, rhoN, true, dist, n, id);
            pr.point = q;
            pr.normal = n;
            pr.dist = dist;
            pr.delta = bs.R - dist;
            pr.seg = FeatPc(id);
            double rf;
            pr.reff = dist > 1e-12 ? CoreSurf::FeatReff(o, id, c, q, n, bs.R, rho, rf) : bs.R;
            if (pr.delta > 0.0 && g_featGap.fetch_add(1) < 3)
               PLOGW << "static_features: nothing pressed but the nearest point lies within R: c (" << c.x << ", " << c.y << ", " << c.z << ") m, feature " << CoreSurf::FeatKind(o, id) << id << ", depth " << pr.delta << " m";
         }
         if (out != nullptr)
         {
            out->clear();
            out->push_back(pr);
            RubberContact::PatchPieces().One(PatchPieceList::kNoPiece, pr.delta, pr.normal);
         }
         return pr;
      }
      return FeaturePressed(o, bs.R, c, fa, out);
   }
   // FeatureProbe's pressed tail from the feature read fa (the full read's and the held read's, CoreSurf::HeldMeshRead): the merged answer, the single peak, the patch list and each
   // patch's pieces (R: the ball's radius)
   RubberContact::TubeProbe FeaturePressed(const CoreSurf::Object &o, const double R, const RubberContact::V3 &c, const CoreSurf::FeatAnswer &fa,
                                           std::vector<RubberContact::TubeProbe> *const out)
   {
      using RubberContact::V3;
      using RubberContact::TubeProbe;
      using RubberContact::PatchPieceList;
      TubeProbe pr;
      const RubberContact::BarNode &tn = fa.nodes[fa.top];
      pr.overlap = true;
      pr.delta = fa.delta;
      pr.normal = fa.normal;
      pr.grad = fa.grad;
      pr.reff = fa.reff;
      pr.dist = R - tn.d;
      pr.point = c - tn.n * pr.dist;
      pr.seg = FeatPc(fa.deep);
      if (fa.nodes.size() < 2)   // (two or more: FeatureRead's MergeBars wrote them)
      {
         RubberContact::PeakTerms().clear();
         RubberContact::PeakSink *const ps = RubberContact::PeakSinkNow();   // (brief_wo2: the caller's peak sink, if set: its one peak)
         if (ps != nullptr)
         {
            ps->n = 0;
            ps->wrote = true;
         }
         RubberContact::PeakTerm &one = ps != nullptr ? *ps->at(ps->obj, -1) : RubberContact::OnePeak();
         one = RubberContact::PeakTerm { 1.0, tn.d, tn.r, tn.n, tn.t, tn.k2 };
         one.own = tn.own;   // (ring contact R4: its own M, OwnTerms(); GroupStep::OwnTake / OwnHessHit)
      }
      // brief_wo: the caller's hit (GroupStep::FeatHitSink, every feature read with a hit): the pressed nodes and links, the pieces and the patches written straight into it
      // (Hit::nd, lk, pc, pd, pat; nn, nl, npc, npat), each node's normal kept as read (nr) and turned by the hit's frame (n, HitNodes' rule); none (a depth-only probe, a
      // sink fault): the thread's lists (PressedNodes, PatchPieces, out)
      GroupStep::HitSink &sk = GroupStep::FeatHitSink();
      GroupStep::Hit *hw = out != nullptr ? sk.h : nullptr;   // (a read with no patch list, a depth-only probe: the lists)
      if (hw != nullptr && sk.o != nullptr && sk.o != &o)
      {
         GroupStep::FeatHitSinkFault(GroupStep::kSinkOtherObject);
         hw = nullptr;
      }
      else if (hw != nullptr && sk.wrote)
      {
         GroupStep::FeatHitSinkFault(GroupStep::kSinkSecondWrite);
         hw = nullptr;
      }
      if (hw != nullptr)
         sk.wrote = true;
      {   // contact identity 2b-1 (ContactList, brief_cidp2b1): the read's pressed nodes and pressed links before MergeBars (each node's piece id, kind, own depth, normal, gradient
          // length and point), for the contacts formed at events (GroupStep::Hit::nd, lk)
         const CoreSurf::Features &ft = o.feat;
         const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size(), GB = ft.GrooveBase(), CB = ft.CurveBase();
         ContactList::Pressed &pn = ContactList::PressedNodes();
         const auto N = [&](const size_t x) -> ContactList::Node & { return hw != nullptr ? hw->nd[(int)x] : pn.nodes[x]; };
         const auto L = [&](const size_t j) -> ContactList::Link & { return hw != nullptr ? hw->lk[(int)j] : pn.links[j]; };
         size_t nN = fa.nodes.size(), nL = fa.adj.size();
         if (hw != nullptr)
         {
            hw->nd.Fit((int)(nN + fa.cells.size()));
            hw->lk.Fit((int)nL);
         }
         else
         {
            pn.nodes.resize(nN);
            pn.links.resize(nL);
         }
         for (size_t x = 0; x < fa.nodes.size(); x++)
         {
            const RubberContact::BarNode &b = fa.nodes[x];
            const int f = fa.nodeFeat[x];
            ContactList::Node &q = N(x);
            q.id = FeatPc(f);
            q.kind = f < NR ? ContactList::kRegion : f < NR + NE ? ContactList::kEdge : f < GB ? ContactList::kCorner : f < CB ? ContactList::kGroove : ContactList::kCurve;
            q.d = b.d;
            q.n = b.n;
            q.g = b.own >= 0 ? RubberContact::OwnTerms()[(size_t)b.own].g : 1.0;
            q.p = c - b.n * (R - b.d);
            q.ring = 0; /* TEMP ring1: (nodes are reused) */
         }
         for (size_t j = 0; j < fa.adj.size(); j++)   // (a link's first node is the hump: a crease edge pressed between its two pressed regions)
         {
            L(j) = ContactList::Link { fa.adj[j].first, fa.adj[j].second };
            N((size_t)fa.adj[j].first).kind = ContactList::kHump;
         }
         for (const CoreSurf::FeatAnswer::Ring &r : fa.rings)   // (a ring span: its node, its span's id as its friction patch's)
            if (r.node >= 0)
            {
               N((size_t)r.node).id = CoreSurf::RingPieceId(ft, r.feat, r.span);
               N((size_t)r.node).kind = ContactList::kRing;
            }
         int nSp = 0; /* TEMP ring1: the celled spans' own nodes (energy depth, normal, gradient length), kept before their cells replace them */
         if (hw == nullptr) /* TEMP ring1 */
            pn.spans.clear(); /* TEMP ring1 */
         for (const CoreSurf::FeatAnswer::Ring &r : fa.rings) /* TEMP ring1 */
            if (r.node >= 0 && r.celled && !fa.cells.empty()) /* TEMP ring1 */
            { /* TEMP ring1 */
               ContactList::Node q = N((size_t)r.node); /* TEMP ring1 */
               q.id += ContactList::kSpanPush; /* TEMP ring1 */
               q.ring = r.feat + 1; /* TEMP ring1 */
               if (hw == nullptr) /* TEMP ring1 */
               { /* TEMP ring1 */
                  pn.spans.push_back(q); /* TEMP ring1 */
                  continue; /* TEMP ring1 */
               } /* TEMP ring1 */
               q.nr = q.n; /* TEMP ring1: (TurnNode's rule) */
               q.n = hw->ToWorld(q.n); /* TEMP ring1 */
               hw->sp.Fit(nSp + 1); /* TEMP ring1 */
               hw->sp[nSp++] = q; /* TEMP ring1 */
            } /* TEMP ring1 */
         if (hw != nullptr) /* TEMP ring1 */
            hw->nsp = nSp; /* TEMP ring1 */
         if (!fa.cells.empty())   // rim_cells: a celled feature's spans press no node of their own; each touched cell is one (its own contact: no pressed link), its id RingPieceId(feature, cell)
         {
            thread_local std::vector<int> keep;
            keep.assign(nN, 0);
            for (const CoreSurf::FeatAnswer::Ring &r : fa.rings)
               if (r.node >= 0 && r.celled)
                  keep[(size_t)r.node] = -1;
            int nk = 0;
            for (size_t x = 0; x < nN; x++)
               if (keep[x] == 0)
               {
                  keep[x] = nk;
                  N((size_t)nk++) = N(x);
               }
            nN = (size_t)nk;
            size_t nl = 0;
            for (size_t j = 0; j < nL; j++)   // (a ring joins nothing: no link holds a span's node)
               if (keep[(size_t)L(j).a] >= 0 && keep[(size_t)L(j).b] >= 0)
                  L(nl++) = ContactList::Link { keep[(size_t)L(j).a], keep[(size_t)L(j).b] };
            nL = nl;
            if (hw == nullptr)
            {
               pn.nodes.resize(nN);   // (the cells' nodes new: as push_back of a fresh node)
               pn.nodes.resize(nN + fa.cells.size());
            }
            for (const CoreSurf::FeatAnswer::Cell &C : fa.cells)
            {
               ContactList::Node &q = N(nN++);
               q.id = CoreSurf::RingPieceId(ft, C.feat, C.cell);
               q.kind = ContactList::kRing;
               q.d = C.dk;
               q.n = C.n;
               q.g = 1.0;
               q.p = c - C.n * (R - C.dk);
               q.ring = C.feat + 1; /* TEMP ring1 */
            }
         }
         if (hw != nullptr)
         {
            hw->nn = (int)nN;
            hw->nl = (int)nL;
            for (int j = 0; j < hw->nn; j++)   // (HitNodes' rule: the read's normal kept, turned to world by the hit's frame)
               TurnNode(*hw, j);
         }
         else
         {
            pn.nodes.resize(nN);
            pn.links.resize(nL);
         }
      }
      if (out == nullptr && hw == nullptr)
         return pr;
      const CoreSurf::Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
      PatchPieceList &pl = RubberContact::PatchPieces();
      const int np = (int)fa.patches.size();
      int nPat = 0, nPc = 0;   // (brief_wo: the hit's patches and pieces written so far)
      if (hw != nullptr)
      {
         hw->pat.Fit(np);
         hw->npat = hw->npc = 0;
      }
      else
      {
         pl.off.assign(1, 0);
         pl.id.clear();
         pl.pd.clear();
         pl.geo.clear();
         out->clear();
      }
      // a patch's piece (its id and data), then the patch itself (its geometry and its answer q): into the hit (HitPatches' fields), else the lists
      const auto addPiece = [&](const int id, const RubberContact::PieceData &d) {
         if (hw == nullptr)
         {
            pl.id.push_back(id);
            pl.pd.push_back(d);
            return;
         }
         hw->pc.Fit(nPc + 1);
         hw->pd.Fit(nPc + 1);
         hw->pc[nPc] = id;
         hw->pd[nPc] = d;
         nPc++;
      };
      int p0 = 0;
      const auto endPatch = [&](const RubberContact::PieceGeo &g, const TubeProbe &q) {
         if (hw == nullptr)
         {
            pl.off.push_back((int)pl.id.size());
            pl.geo.push_back(g);
            out->push_back(q);
            return;
         }
         WritePatch(hw->pat[nPat++], q, &g, p0, nPc - p0);
         p0 = nPc;
         hw->npat = nPat;
         hw->npc = nPc;
      };
      RubberContact::KtGrads().clear();   // (brief_ring2 S3)
      for (int p = 0; p < np; p++)
      {
         const CoreSurf::FeatAnswer::Ring *rg = nullptr;   // ring contact (StaticSurfaceDesign 10.3): a span's patch (its node alone: a ring joins nothing) is ONE friction patch
         for (const CoreSurf::FeatAnswer::Ring &r : fa.rings)
            if (r.node >= 0 && fa.nodePatch[r.node] == p)
            {
               rg = &r;
               break;
            }
         if (rg != nullptr && rg->celled)   // rim_cells: the feature's cells, each one friction patch (on its first span's patch; its other spans none)
         {
            double ktS = 0.0;   // (the feature's total grip, the cells' shared damper ShearC(Gs ktS) by share ktW / ktS, as the span's (lead F-a))
            V3 ktSg;
            for (int x = rg->c0; x < rg->c0 + rg->cn; x++)
            {
               ktS += fa.cells[(size_t)x].ktW;
               ktSg = ktSg + fa.cells[(size_t)x].ktWg;
            }
            for (int x = rg->c0; x < rg->c0 + rg->cn; x++)
            {
               const CoreSurf::FeatAnswer::Cell &C = fa.cells[(size_t)x];
               const V3 sq = c - C.n * (R - C.dk);   // (its point: on its normal at its depth, the span's rule)
               RubberContact::PieceGeo g;
               g.kind = 2;
               g.a = sq;
               RubberContact::PieceData d;
               d.d = C.dk;
               d.n = C.n;
               d.g = g;
               d.nbA = d.nbB = PatchPieceList::kNoPiece;
               addPiece(CoreSurf::RingPieceId(ft, C.feat, C.cell), d);   // (grip memory per cell)
               TubeProbe q;
               q.overlap = true;
               q.delta = C.dk;
               q.normal = C.n;
               q.grad = 1.0;
               q.reff = rg->reffRef;
               q.dist = R - C.dk;
               q.point = sq;
               q.seg = FeatPc(C.feat);
               q.ktW = C.ktW;
               q.ktS = ktS;
               q.ktG = (int)RubberContact::KtGrads().size();
               RubberContact::KtGrads().push_back({ C.ktWg.x, C.ktWg.y, C.ktWg.z, ktSg.x, ktSg.y, ktSg.z, C.dkg.x, C.dkg.y, C.dkg.z });
               RubberContact::KtGrads().push_back(C.dn);
               endPatch(g, q);
            }
            continue;
         }
         if (rg != nullptr)
         {
            // brief_span: the span's load F_s = sum_k F_k (the capacity mu sum_k F_k, 10.2), its depth d_s = (F_s / kH)^(2/3) (F_k = d_k^1.5) with the exact slope
            // d d_s / dc = (2/3) (d_s / F_s) sum_k dF_k / dc, dF_k / dc = 1.5 d_k^0.5 d d_k / dc; its grip the span total ktS (and its damper) with its slope
            double ktS = 0.0, Fs = 0.0;
            V3 ktSg, dFs;
            for (int k = rg->n0; k < rg->n0 + rg->nn; k++)
               if (const double dk = fa.ringDk[(size_t)k]; dk > 0.0)
               {
                  const double sk = std::sqrt(dk);
                  ktS += fa.ringKtW[(size_t)k];
                  ktSg = ktSg + fa.ringKtWg[(size_t)k];
                  Fs += dk * sk;
                  dFs = dFs + fa.ringDkg[(size_t)k] * (1.5 * sk);
               }
            if (!(Fs > 0.0))
               continue;
            const double ds = std::cbrt(Fs * Fs);
            const V3 dg = dFs * ((2.0 / 3.0) * ds / Fs);
            const RubberContact::BarNode &sn = fa.nodes[rg->node];   // (the span's contact: its normal -grad D / |grad D|, its point at R - D along it)
            const V3 sq = c - sn.n * (R - sn.d);
            RubberContact::PieceGeo g;   // (its own point: the depth at another centre by the point's distance, plan 2.5 C1)
            g.kind = 2;
            g.a = sq;
            RubberContact::PieceData d;
            d.d = ds;
            d.n = sn.n;
            d.g = g;
            d.nbA = d.nbB = PatchPieceList::kNoPiece;
            addPiece(CoreSurf::RingPieceId(ft, rg->feat, rg->span), d);   // (grip memory per span)
            TubeProbe q;
            q.overlap = true;
            q.delta = ds;
            q.normal = sn.n;
            q.grad = 1.0;
            q.reff = rg->reffRef;
            q.dist = R - sn.d;
            q.point = sq;
            q.seg = FeatPc(rg->feat);
            q.ktW = ktS;
            q.ktS = ktS;
            q.ktG = (int)RubberContact::KtGrads().size();   // (brief_ring2 S3: its grip slopes; its depth's exact slope)
            RubberContact::KtGrads().push_back({ ktSg.x, ktSg.y, ktSg.z, ktSg.x, ktSg.y, ktSg.z, dg.x, dg.y, dg.z });
            RubberContact::KtGrads().push_back(rg->dn);   // (its normal's slope from the span's own Hessian, the next entry)
            endPatch(g, q);
            continue;
         }
         for (int x = 0; x < (int)fa.nodes.size(); x++)
            if (fa.nodePatch[x] == p)
            {
               const int f = fa.nodeFeat[x];
               RubberContact::PieceData d;
               d.d = fa.nodes[x].d;
               d.n = fa.nodes[x].n;
               d.g = FeatPieceGeo(o, f, false);
               d.nbA = d.nbB = PatchPieceList::kNoPiece;
               if (!ft.nbOf.empty())   // build 3: a hinge side's table: its load-time neighbours (a wire its end joints, a joint its first two wires; the old bars read's rule)
               {
                  d.nbA = FeatPc(ft.nbOf[(size_t)f][0]);
                  d.nbB = FeatPc(ft.nbOf[(size_t)f][1]);
               }
               else if (f >= NR && f < NR + NE)   // an edge: its two regions
               {
                  d.nbA = FeatPc(ft.edges[f - NR].ra);
                  d.nbB = FeatPc(ft.links.gEdge[f - NR] >= 0 ? ft.GrooveBase() + ft.links.gEdge[f - NR] : ft.edges[f - NR].rb);   // (piece 5a: an open edge on a groove: the groove)
               }
               else if (ft.freeEdges > 0 && f >= NR + NE && f < ft.GrooveBase())   // build 2: a free line's corner (a rubber's joint k), the tube's rule (RubberContact BarsTube):
               {                                                                    // nbA, nbB its edges before and after, nbC, nbD the corners before and after (a ring wraps)
                  const int k = f - NR - NE, nv = (int)ft.corners.size();
                  const bool ring = NE == nv;
                  d.nbA = k > 0 ? FeatPc(NR + k - 1) : ring ? FeatPc(NR + NE - 1) : PatchPieceList::kNoPiece;
                  d.nbB = k < NE ? FeatPc(NR + k) : PatchPieceList::kNoPiece;
                  d.nbC = k > 0 ? FeatPc(NR + NE + k - 1) : ring ? FeatPc(NR + NE + nv - 1) : PatchPieceList::kNoPiece;
                  d.nbD = k < NE ? FeatPc(NR + NE + (k + 1 >= nv ? 0 : k + 1)) : PatchPieceList::kNoPiece;
               }
               addPiece(FeatPc(f), d);
            }
         const CoreSurf::FeatPatch &fp = fa.patches[p];
         const RubberContact::PieceGeo pg = FeatPieceGeo(o, fa.nodeFeat[fp.deepNode], true);
         if (np == 1)
            endPatch(pg, pr);
         else
         {
            TubeProbe q;
            const RubberContact::BarNode &dn = fa.nodes[fp.deepNode];
            q.overlap = true;
            q.delta = fp.delta;
            q.normal = fp.normal;
            q.grad = fp.grad;
            q.reff = fp.reff;
            q.dist = R - dn.d;
            q.point = c - dn.n * q.dist;
            q.seg = FeatPc(fp.deep);
            endPatch(pg, q);
         }
         // soft_cut (brief_cutturn): a patch of cut dents (SoftCutNodes' own-term nodes; a ring's patch took the branch above) has the normal n = G / |G|, G = sum_k D_k^1.5 g_k n_k
         // = -sum_k grad U_k (MergeBars' sum over its dents, U_k at kH 1; a link adds nothing), which turns with the ball's centre: dn/dc = (I - n n^T) (dG/dc) / |G|
         // = -(I - n n^T) sum_k Hess U_k / |G| (Hess U_k = OwnTerm::m; any kH scale cancels in the ratio; one dent: -(I - n n^T) Hess U / |grad U|). Its depth slope stays -n grad
         // (FoldSum::Finish: D^2.5 = sum_k D_k^2.5). Into KtGrads at the patch's dnG (OwnTake moves it into the hit's own store; GroupStep::PatchDnH reads it). G = 0 (every dent
         // of the patch at zero depth): no normal to turn, no slope stored
         {
            V3 G;
            double H[9] = {};
            bool cut = false;
            for (int x = 0; x < (int)fa.nodes.size(); x++)
               if (fa.nodePatch[x] == p && fa.nodes[x].own >= 0 && !fa.nodes[x].link)
               {
                  const RubberContact::BarNode &b = fa.nodes[x];
                  const RubberContact::OwnTerm &ot = RubberContact::OwnTerms()[(size_t)b.own];
                  G = G + b.n * (b.d * std::sqrt(b.d) * ot.g);
                  for (int e = 0; e < 9; e++)
                     H[e] += ot.m[e];
                  cut = true;
               }
            const double gl = G.Length();
            if (cut && gl > 0.0)
            {
               const double nv[3] = { G.x / gl, G.y / gl, G.z / gl };
               std::array<double, 9> dn;
               for (int i = 0; i < 3; i++)
                  for (int j = 0; j < 3; j++)
                  {
                     double a = 0.0;
                     for (int k = 0; k < 3; k++)
                        a += ((i == k ? 1.0 : 0.0) - nv[i] * nv[k]) * H[3 * k + j];
                     dn[(size_t)(3 * i + j)] = -a / gl;
                  }
               (hw != nullptr ? hw->pat[nPat - 1].dnG : out->back().dnG) = (int)RubberContact::KtGrads().size();
               RubberContact::KtGrads().push_back(dn);
            }
         }
      }
      return pr;
   }
   // brief_radius: the read over the ball's feature list of object k with its query's centre and radius (FeatListOf)
   RubberContact::TubeProbe FeatureProbeOf(const CoreSurf::Object &o, const RubberContact::BallSI &bs, const RubberContact::V3 &c, const double rho, const SurfaceContact &it, const int k,
                                           std::vector<RubberContact::TubeProbe> *const out, const bool startPressed)   // (StaticSurfaceDesign 11.3 rule c: FeatureProbe's)
   {
      RubberContact::V3 c0;
      double r = 0.0;
      const std::vector<int> *const list = FeatListOf(it, k, &c0, &r);
      return FeatureProbe(o, bs, c, rho, list, c0, r, out, startPressed);
   }
   // the step-start entries: each listed feature not pressed (not in the probe's patches, not its seg) with its nearest point's gap and normal where that point is its own (a region
   // holds c's foot; an edge's foot on its segment and c in its normal cone; a corner with c in its cone, no incident region holding the foot: piece 2b's test); a pressed feature
   // left out (raw depth > 0: the answer covers it). The ridges: an unpressed edge between two regions pressed in two patches (its gap from R) and each pass about to let go.
   // q (the ball's query that gave the list; null: none): a region whose plane lies farther than R + q->ext from the query's centre q->c0 is not tested (no point of the query's
   // volume, where the ball stays this cycle, reaches its plane, so none reaches the region)
   // StepListDesign 8 (s8b): at a step start's own read (the item's kept pieces, g_pieceKeep, renewing) a piece whose kept bound is beyond R + the step rule's reach is
   // carried, not measured (its entry's gap is at least its bound less R: the step rule would drop it); every other piece measured here, its kept bound renewed (PieceAt;
   // a piece the read itself measured at this centre is not measured again)
   void FeatureStepPiecesAll(const CoreSurf::Object &o, const double R, const RubberContact::V3 &c, const int seg, const RubberContact::RidgeStart &rs, const std::vector<int> *const list,
                             const FinderBallQ *const q, std::vector<RubberContact::StepPiece> &out)
   {
      using RubberContact::V3;
      const CoreSurf::Features &ft = o.feat;
      const CoreSurf::FeatLinks &L = ft.links;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
      const auto inReach = [&](const int i) { return !(i < NR && q != nullptr && std::abs(ft.regions[i].n.Dot(q->c0) - ft.regions[i].d) - R > q->ext); };   // (a region's plane within the query's reach)
      thread_local std::vector<std::pair<int, int>> pressed;   // (feature, its patch), sorted
      pressed.clear();
      const RubberContact::PatchPieceList &pp = rs.pieces;
      for (int p = 0; p + 1 < (int)pp.off.size(); p++)
         for (int q = pp.off[p]; q < pp.off[p + 1]; q++)
            if (const int f = FeatOfPc(pp.id[q]); f >= 0)
               pressed.emplace_back(f, p);
      std::sort(pressed.begin(), pressed.end());
      const int segF = FeatOfPc(seg);
      const auto patchOf = [&](const int f) {
         const auto it = std::lower_bound(pressed.begin(), pressed.end(), std::make_pair(f, -1));
         return it != pressed.end() && it->first == f ? it->second : -1;
      };
      const auto regionHolds = [&](const int r) { return r >= 0 && CoreSurf::RegionHolds(o, r, c); };
      // entries_carried (piece S3): the touch check's end measure (g_entriesEndAll) keeps every piece whose nearest point is its own, pressed (depth > 0) or in the answer
      // (keep false), each with its signed depth by the same formula; the step-start list (all false) only the unpressed ones not in the answer
      const bool all = RubberContact::g_entriesEndAll;
      const auto one = [&](const int i) {
         if (ft.Dead(i))
            return;   // (surface bundle B: a dead polygon edge or corner: a curved feature takes it)
         const bool inAns = i == segF || patchOf(i) >= 0;
         if (inAns && !all)
            return;
         const auto put = [&](const double d, const V3 &n) { out.push_back({ d, n, i, !inAns && !(d > 0.0) }); };
         if (i < NR)
         {
            const CoreSurf::Region &rg = ft.regions[i];
            const double h = rg.n.Dot(c) - rg.d, d = std::abs(h);
            const double S = R + ft.Round(i);   // (build 3: a rounded region's reach, a hinge plate's; S == R bit for bit at rounding 0)
            if ((S - d > 0.0 && !all) || d <= 1e-12 || !inReach(i) || !CoreSurf::RegionHolds(o, i, c))
               return;   // (pressed: in the answer; the centre on its plane: no normal; out of the query's reach; its foot outside it: an edge or a corner holds the nearest point)
            put(S - d, h < 0.0 ? rg.n * -1.0 : rg.n);
         }
         else if (i < NR + NE)
         {
            if (ft.IsLine(i - NR))
               return;   // (build 3: a hinge's shared line: no entry of its own, as today's)
            const CoreSurf::EdgeFeat &ef = ft.edges[i - NR];
            const V3 &a = o.vtx[ef.v0], &b = o.vtx[ef.v1];
            const V3 q = RubberContact::SegNearest(a, b, c), dv = c - q;
            const double dist = dv.Length();
            const double S = R + ft.Round(i);   // (build 1: a rounded edge's reach; S == R bit for bit at rounding 0)
            const int pa = patchOf(ef.ra), pb = ef.rb >= 0 ? patchOf(ef.rb) : -1;
            if (pa >= 0 && pb >= 0 && pa != pb)   // a ridge: unpressed between two pressed patches, its gap from R
            {
               if (dist > 1e-12 && (dist > S || all))
                  put(S - dist, dv / dist);
               return;
            }
            const bool ends = CoreSurf::PastCorner(a, b, c) && CoreSurf::PastCorner(b, a, c);   // (P2a border 1: the edge's ends by its corners' own test, as FeatTakeAt)
            if (!ends || (S - dist > 0.0 && !all) || dist <= 1e-12
                || (ef.ra >= 0 && (dv.Dot(L.tA[i - NR]) > 0.0 || (ef.rb >= 0 && dv.Dot(L.tB[i - NR]) > 0.0) || CoreSurf::EdgeOffGroove(o, i - NR, c))))
               return;   // (its foot off its segment, pressed, or c outside its normal cone; piece 5a: or on a groove's side (P2a border 2: the groove's own test); build 1: a free line (no region) has no cone)
            put(S - dist, dv / dist);
         }
         else if (i >= ft.CurveBase())   // surface bundle B: a curved feature where c's foot is on it and c in its normal cone, not pressed: its gap and normal
         {
            RubberContact::CurveFoot cf;
            const double S = R + ft.Round(i);   // (P2c: a rounded curve's reach, the foot moved out by its rounding; S == R bit for bit at rounding 0)
            if (!RubberContact::CurveFootOf(ft.curves[i - ft.CurveBase()], c, cf) || !cf.cone || (S - cf.f > 0.0 && !all) || cf.f <= 1e-12)
               return;
            put(S - cf.f, cf.n);
         }
         else if (i >= ft.GrooveBase())   // piece 5a: a groove where it holds c and does not press: its gap and normal (toward the axis)
         {
            const CoreSurf::GrooveFeat &g = ft.grooves[i - ft.GrooveBase()];
            double s, rho;
            V3 m;
            if (!g.Foot(c, s, rho, m) || !g.HoldsAt(s, m) || (rho + R - g.Rg > 0.0 && !all))
               return;
            put(rho + R - g.Rg, m * -1.0);
         }
         else
         {
            const int k = i - NR - NE;
            const V3 &p = o.vtx[ft.corners[k]];
            double delta, dist;
            V3 n;
            if (!RubberContact::SphereGap(c, p, R + ft.Round(i), delta, n, dist) || (delta > 0.0 && !all))   // (S = R + Round, build 1: as an edge's)
               return;
            for (int x = L.cOff[k]; x < L.cOff[k + 1]; x++)
            {
               const CoreSurf::EdgeFeat &ef = ft.edges[L.cEdge[x] - NR];
               const bool at0 = ef.v0 == ft.corners[k];
               if (CoreSurf::PastCorner(o.vtx[at0 ? ef.v0 : ef.v1], o.vtx[at0 ? ef.v1 : ef.v0], c) || regionHolds(ef.ra) || regionHolds(ef.rb))   // (P2a border 1: the edge's end test)
                  return;   // (c outside its cone, or a region holds the foot)
            }
            if (L.gCorner[k] >= 0 && ft.grooves[L.gCorner[k]].Holds(c))
               return;   // (piece 5a: a groove holds c)
            put(delta, n);
         }
      };
      RubberContact::PieceKeep *const pkE = RubberContact::g_pieceKeep != nullptr && RubberContact::g_pieceKeep->renew && !all ? RubberContact::g_pieceKeep : nullptr;
      if (pkE != nullptr && pkE->o != &o)   // (another object: none kept)
      {
         pkE->p.clear();
         pkE->o = &o;
         pkE->gMin = -INFINITY;
         pkE->gC = RubberContact::V3();   // (with gMin: no centre kept from another object's pieces)
      }
      const auto take = [&](const int i) {
         if (pkE != nullptr)   // (s8b: carried by its bound, or measured here and its bound renewed)
         {
            const auto f = std::lower_bound(pkE->p.begin(), pkE->p.end(), i, [](const RubberContact::PieceRec &r, const int j) { return r.id < j; });
            const bool has = f != pkE->p.end() && f->id == i;
            if (has && f->lb - (c - f->c).Length() > R + pkE->reach)
            {
               GroupStep::pieceStats.pkCarried++;
               return;
            }
            if (!has || f->c.x != c.x || f->c.y != c.y || f->c.z != c.z)
            {
               double d, lb;
               V3 qq, nn;
               int id;
               CoreSurf::PieceAt(o, i, c, d, qq, nn, id, lb);
               GroupStep::pieceStats.pkMeasured++;
               if (has)
               {
                  f->lb = lb;
                  f->c = c;
               }
               else
                  pkE->p.insert(f, RubberContact::PieceRec { i, lb, c });
            }
         }
         one(i);
      };
      if (list != nullptr)
      {
         for (const int i : *list)
            take(i);
      }
      else
         for (int i = 0; i < ft.Count(); i++)
            take(i);
      for (const RubberContact::PeakTerm &t : rs.passes)   // a pass about to let go: its depth falls at v . n
         if (t.s < 0.0 && t.d > 0.0)
            out.push_back({ -t.d, t.n * -1.0, -1, true });
   }
   // outward_only (StepListDesign 3 b, piece S1): a surface marked outward-only builds no list (nothing added; its set empty); every other surface FeatureStepPiecesAll, today's code
   void FeatureStepPieces(const CoreSurf::Object &o, const double R, const RubberContact::V3 &c, const int seg, const RubberContact::RidgeStart &rs, const std::vector<int> *const list,
                          const FinderBallQ *const q, std::vector<RubberContact::StepPiece> &out)
   {
      if (CoreSurf::OutwardSkip(o))
         return;
      FeatureStepPiecesAll(o, R, c, seg, rs, list, q, out);
   }

   // the totals line: running totals once a second of table time (FinderTotals; the bench ends without closing the table), and at the table's close, which clears them
   void PatchCheckLog(const bool close)
   {
      if (!PatchCheckOn())
         return;
      const std::lock_guard<std::mutex> lock(g_patchCheckMu);
      const PatchCheckStats &st = g_patchCheck;
      PLOGI << "Patch check: probes " << st.probes << ", one-patch " << st.one << ", two " << st.two << ", more " << st.more << ", mismatches " << st.mism << ", worst rel diff " << st.worst
            << ", cut B pressed faces compared " << RubberContact::CutBCheck()[0].load() << ", mismatches " << RubberContact::CutBCheck()[1].load()
            << ", more than one peak (full law used) " << RubberContact::CutBCheck()[2].load() << "; held vs book: attempts " << RubberContact::HeldCheck()[0].load()
            << ", mismatches " << RubberContact::HeldCheck()[1].load() << ", book step rises > 1e-9 J " << RubberContact::HeldCheck()[2].load() << ", kind C (k0 vs stored ks) " << RubberContact::HeldCheck()[3].load() << "; B-lin lev1 checked " << RubberContact::HeldCheck()[4].load()
            << ", vs the end probe's level form > 1e-12 rel " << RubberContact::HeldCheck()[5].load();
      if (close)
         g_patchCheck = PatchCheckStats();
   }

   struct CheckProfScope   // P3a profile (diagnostics only, VPX_CHECK_PROFILE=1): one contact check's time, split in contactprof.h CheckData
   {
      const bool on;
      const int kind;
      bool outer = false;
      uint64_t t0 = 0, l0 = 0, f0 = 0, r0 = 0;
      const RubberContact::FaceTable *ft = nullptr;
      explicit CheckProfScope(const int k) : on(ContactProf::CheckOn()), kind(k)
      {
         if (!on)
            return;
         ContactProf::CheckData &d = ContactProf::CD();
         outer = d.depth++ == 0;
         if (outer)
         {
            l0 = d.loop;
            t0 = __rdtsc();
         }
      }
      void Tab(const RubberContact::FaceTable *t)
      {
         if (on && outer && t != nullptr)
         {
            ft = t;
            f0 = t->fills;
            r0 = t->reads;
         }
      }
      ~CheckProfScope()
      {
         if (!on)
            return;
         ContactProf::CheckData &d = ContactProf::CD();
         d.depth--;
         if (!outer)
            return;
         const uint64_t dt = __rdtsc() - t0;
         const int st = ContactProf::StageCur();
         d.st[st][kind]++;
         d.stT[st][kind] += dt;
         if (ft == nullptr)
         {
            d.nNoTab++;
            d.wholeNoTab += dt;
            return;
         }
         const double T = (double)dt, L = (double)(d.loop - l0), F = (double)(ft->fills - f0), R = (double)(ft->reads - r0);
         d.n++;
         d.whole += dt;
         d.fills += ft->fills - f0;
         d.reads += ft->reads - r0;
         d.sT += T; d.sL += L; d.sF += F; d.sR += R; d.sFF += F * F; d.sRR += R * R; d.sFR += F * R; d.sTF += T * F; d.sTR += T * R; d.sLF += L * F; d.sLR += L * R;
      }
   };

   using RubberContact::BoxD2;   // the box tree (moved to rubbercontact.h for static features piece 1: one builder for the finder and coresurfaces.h)
   using RubberContact::BuildTree;
   using RubberContact::QueryTree;

   void FinderReport()
   {
      FinderIndex &g = g_finder;
      if (!g.on || !FinderCheckOn())
         return;
      std::ostringstream o;
      o << "Finder check totals: " << g.evals << " mesh evaluations (" << g.facesNear << " faces within the ball's radius), misses of today's face lists " << g.missA << ", of the index "
        << g.missB << ", of the per-cycle query " << g.missQ << " (evaluations with no query " << g.noQ << "); " << g.gathers << " ball gathers, objects with a face within the radius missing from the gather "
        << g.gMissA << ", from the index's object tree " << g.gMissB << "; gathered objects missing from the query " << g.gMissQ << " with a face within R + reach, " << g.gWider << " with none (the gather is wider)";
      PLOGI << o.str();
      for (const auto &e : g.byObj)
         PLOGI << "Finder check totals: " << e.first << ": misses list " << e.second[0] << ", index " << e.second[1] << ", gather " << e.second[2] << ", object tree " << e.second[3] << ", query " << e.second[4];
   }

   void FinderPeriodic()   // (the caller holds g_finder.mtx)
   {
      FinderIndex &g = g_finder;
      const uint32_t now = g_pplayer != nullptr ? g_pplayer->m_time_msec : 0;
      if (now < g.nextReportMs)
         return;
      if (g.nextReportMs != 0)
         FinderReport();
      g.nextReportMs = now + 1000;
   }

   void FinderMiss(const int what, const std::string &obj, const int face, const int piece, const double dM, const RubberContact::V3 &c, const char *where)
   {
      FinderIndex &g = g_finder;
      static const char *const names[5] = { "today's face list", "the shared finder's index", "the ball's gathered objects", "the index's object tree", "the per-cycle query" };
      g.byObj[obj][what]++;
      if (g.logged < 200)
      {
         g.logged++;
         PLOGW << "Finder check: " << names[what] << " missed " << obj << " face " << face << " (piece " << piece << ") at " << dM * 1e3 << " mm from the ball centre (" << c.x << ", " << c.y << ", " << c.z
               << ") m, t=" << (g_pplayer != nullptr ? g_pplayer->m_time_msec : 0) << " ms, " << where;
      }
      bool &said = what == 0 ? g.notifiedA : what == 1 ? g.notifiedB : what == 4 ? g.notifiedQ : g.notifiedG;
      if (!said)
      {
         said = true;
         const std::string msg = "Finder check: " + std::string(names[what]) + " missed a face of " + obj + " within the ball's radius (VPX_FINDER_CHECK; see vpinball.log 'Finder check')";
         PLOGW << msg;
         if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
            g_pplayer->m_liveUI->PushNotification(msg, 5000);
      }
   }

   void FinderClose(const bool meshHost)
   {
      if (meshHost && g_finder.built)
      {
         PatchCheckLog(true);   // patch check mode totals (VPX_PATCH_CHECK=1)
         NearCheckLog(true);   // the nearest-point check's totals (VPX_FEATURE_NEAREST_CHECK=1)
         ContactSurfaceHost::FinderTotals(true);
         FinderReport();
         g_finder.Reset();
         g_join = JoinStats();
         g_joinPendAny = false;
      }
   }
}

// surface bundle E (piece 6): the feature read's adapter for a translating mesh's own object (coresurfaces.h; SlideMesh): the static path's one copy, read by the object's own tree
RubberContact::TubeProbe CoreSurf::FeatureProbeShared(const CoreSurf::Object &o, const RubberContact::BallSI &bs, const RubberContact::V3 &c, const double rho, std::vector<RubberContact::TubeProbe> *const out, const bool startPressed,
                                                      const std::vector<int> *const list, const RubberContact::V3 &c0, const double r)
{
   return FeatureProbe(o, bs, c, rho, list, c0, r, out, startPressed);
}
// the one held path's round read (HeldReadDesign 2, P1a): a feature-read mesh's held pieces at c, the ball's centre in the mesh's frame (a fixed mesh's c, a slide's rest-frame
// c - s a): each held piece by its kind's node code (FeatureReadHeld: FeatTakeAt), then the one tail (FeatureReadTail; FeaturePressed: the merged answer, the single peak, the
// patch list, the pressed nodes and links). The thread's read state cleared first (as ProbePatches); overlap false: no held piece presses at c (the caller reads in full)
RubberContact::TubeProbe CoreSurf::HeldMeshRead(const CoreSurf::Object &o, const double R, const RubberContact::V3 &c, const double rho, const std::vector<int> &held,
                                                std::vector<RubberContact::TubeProbe> &out)
{
   RubberContact::PeakTerms().clear();
   RubberContact::OnePeak().s = 0.0;
   if (GroupStep::FeatHitSink().h == nullptr)   // (brief_wo: a read into the caller's hit writes no list; the parts' reads the lists)
   {
      ContactList::PressedNodes().nodes.clear();   // (contact identity 2b-1: the feature read writes its pressed nodes)
      ContactList::PressedNodes().links.clear();
      RubberContact::PatchPieces().Clear();
   }
   if (held.empty())
      return RubberContact::TubeProbe();
   thread_local CoreSurf::FeatAnswer fa;
   long nSkip[3] = {};   // (pr: the held pieces skipped by the item's kept bounds, g_pieceKeep: set by the group around a fixed surface's held read; null: none)
   CoreSurf::FeatureReadHeld(o, c, R, rho, fa, held, RubberContact::g_pieceKeep, nSkip);
   GroupStep::pieceStats.heldSkip += nSkip[0];
   GroupStep::pieceStats.heldSkipChk += nSkip[1];
   GroupStep::pieceStats.heldSkipBad += nSkip[2];
   SinkFailNotice(o);
   if (!fa.overlap)
      return RubberContact::TubeProbe();
   return FeaturePressed(o, R, c, fa, &out);
}
// the push-out's rows of a table object (coresurfaces.h): exact within bs.R (the push-out's R + reach as passed): the list where complete for bs.R at c (c0, r: the ball's query),
// else the object's tree (a moving part's table: list nullptr, always its tree)
void CoreSurf::FeaturePieces(const CoreSurf::Object &o, const RubberContact::BallSI &bs, const RubberContact::V3 &c, const std::vector<int> *const list, const RubberContact::V3 &c0,
                             const double r, std::vector<RubberContact::TubeProbe> &out)
{
   out.clear();
   const CoreSurf::Features &ft = o.feat;
   const int CB = ft.CurveBase();
   bool fellBack;
   const std::vector<int> &cand = CoreSurf::FeatureCandidates(o, c, bs.R, list, c0, r, fellBack);
   if (fellBack)
      g_nearTree.fetch_add(1, std::memory_order_relaxed);
   for (const int i : cand)
   {
      const bool closed = i >= CB && RubberContact::CurveClosedEdge(ft.curves[(size_t)(i - CB)]);
      for (int k = 0; k < (closed ? RubberContact::kClosedArcs : 1); k++)   // (a closed edge: each arc its own nearest point)
      {
         RubberContact::CurveArc arc;
         if (closed)
            arc = RubberContact::CurveArcOf(ft.curves[(size_t)(i - CB)], k);
         double best = bs.R;   // (the feature's own distance where it is below bs.R)
         RubberContact::V3 q, n;
         int id = -1;
         CoreSurf::NearestOne(o, i, c, best, q, n, id, closed ? &arc : nullptr);
         if (id < 0)
            continue;
         RubberContact::TubeProbe pr;
         pr.point = q;
         pr.normal = n;
         pr.dist = best;
         pr.delta = bs.R - best;
         pr.overlap = pr.delta > 0.0;
         pr.seg = FeatPc(id);
         out.push_back(pr);
      }
   }
}
// build 3 (runs/2026-12-13-lead29/brief_b3.md): the step-start entries' one code for a hinge side's table at its body-frame centre c over ids (its held pieces or its list)
void CoreSurf::FeatureStepPiecesShared(const CoreSurf::Object &o, const double R, const RubberContact::V3 &c, const int seg, const RubberContact::RidgeStart &rs, const std::vector<int> *const ids,
                                       std::vector<RubberContact::StepPiece> &out)
{
   out.clear();
   FeatureStepPieces(o, R, c, seg, rs, ids, nullptr, out);
}
// outward_only (StepListDesign 4-5, piece S1): a surface's mark as one load line. Under VPX_FINDER_CHECK=1 (diagnostics only, once per load; nothing in play reads it) the
// one-time check of a marked surface: ball centres drawn in its pieces' box grown by R + 2 mm (one fixed sequence: the same every load), kept where the nearest piece is within
// R + 2 mm, the centre is outside the body (a mesh: an upward ray from it crosses its faces an even number of times, an open bottom on the playfield lying below; a part's table:
// every vertex behind the plane through the nearest point square to c - q) and, floorZ, the centre at least R above the playfield; at each, today's entry code
// (FeatureStepPiecesAll, as if unmarked) over every piece, seg the nearest piece, nothing pressed. A miss: a centre with any entry whose gap is under 2 mm
std::string CoreSurf::OutwardReport(const CoreSurf::Object &o, const std::string &name, const std::string &kind, const bool floorZ)
{
   using RubberContact::V3;
   std::string s = "Outward-only: " + name + " (" + kind + "): " + (o.outward > 0 ? std::string("yes") : "no: " + (o.outward < 0 ? std::string("not tested") : o.outwardWhy));
   if (o.outward <= 0 || !FinderCheckOn())
      return s;
   const double R = RubberContact::BallSI().R, reach = R + 2e-3;
   const int N = o.feat.Count();
   if (N == 0)
      return s + "; check: no pieces";
   V3 lo(INFINITY, INFINITY, INFINITY), hi(-INFINITY, -INFINITY, -INFINITY);
   for (int i = 0; i < N; i++)
   {
      V3 a, b;
      CoreSurf::FeatureBox(o, i, a, b);
      lo = V3(std::min(lo.x, a.x), std::min(lo.y, a.y), std::min(lo.z, a.z));
      hi = V3(std::max(hi.x, b.x), std::max(hi.y, b.y), std::max(hi.z, b.z));
   }
   lo = lo - V3(reach, reach, reach);
   hi = hi + V3(reach, reach, reach);
   const auto inside = [&o](const V3 &c, const V3 &q) {
      if (o.mesh)   // (the upward ray's crossings: c's xy inside a face's xy outline, the face above c there)
      {
         int n = 0;
         for (const RubberContact::SurfaceTri &t : o.faces)
         {
            const double d = (t.b.x - t.a.x) * (t.c.y - t.a.y) - (t.c.x - t.a.x) * (t.b.y - t.a.y);
            if (!(std::abs(d) > 0.0))
               continue;
            const double l1 = ((c.x - t.a.x) * (t.c.y - t.a.y) - (t.c.x - t.a.x) * (c.y - t.a.y)) / d, l2 = ((t.b.x - t.a.x) * (c.y - t.a.y) - (c.x - t.a.x) * (t.b.y - t.a.y)) / d;
            if (l1 < 0.0 || l2 < 0.0 || l1 + l2 > 1.0)
               continue;
            n += t.a.z + l1 * (t.b.z - t.a.z) + l2 * (t.c.z - t.a.z) > c.z ? 1 : 0;
         }
         return (n & 1) != 0;
      }
      const V3 u = c - q;
      const double L = u.Length();
      if (!(L > 0.0))
         return true;
      for (const V3 &v : o.vtx)
         if ((v - q).Dot(u) / L > 1e-7)
            return true;
      return false;
   };
   uint64_t st = 0x9E3779B97F4A7C15ull;
   const auto rnd = [&st]() {
      st = st * 6364136223846793005ull + 1442695040888963407ull;
      return (double)(st >> 11) * (1.0 / 9007199254740992.0);
   };
   long samples = 0, misses = 0, draws = 0, nearSamples = 0, nearMisses = 0;
   double smallest = INFINITY, nearGap = INFINITY, nearDepth = 0.0, nearCos = 0.0;
   std::vector<RubberContact::StepPiece> ent;
   RubberContact::RidgeStart rs;
   while (samples < 3000 && draws < 400000)
   {
      draws++;
      const double x = lo.x + (hi.x - lo.x) * rnd(), y = lo.y + (hi.y - lo.y) * rnd(), z = lo.z + (hi.z - lo.z) * rnd();
      const V3 c(x, y, z);
      if (floorZ && c.z < R)
         continue;
      double d;
      V3 q, n;
      int id;
      bool fellBack;
      if (!CoreSurf::FeatureNearest(o, c, reach, nullptr, V3(), 0.0, d, q, n, id, fellBack) || !(d <= reach) || inside(c, q))
         continue;
      samples++;
      ent.clear();
      FeatureStepPiecesAll(o, R, c, CoreSurf::kFeatPiece + id, rs, nullptr, nullptr, ent);
      bool miss = false;
      const bool reachable = d >= R - 1e-3;   // (a ball pressed at most 1 mm: a place play can reach; deeper centres are drawn but counted apart)
      for (const RubberContact::StepPiece &e : ent)
         if (-e.d < 2e-3)
         {
            miss = true;
            smallest = std::min(smallest, -e.d);
            if (reachable && -e.d < nearGap)   // (the reachable miss with the smallest gap: its centre's distance less R, and its entry's normal against the nearest piece's)
            {
               nearGap = -e.d;
               nearDepth = d - R;
               nearCos = e.n.Dot(n);
            }
         }
      misses += miss ? 1 : 0;
      nearMisses += miss && reachable ? 1 : 0;
      nearSamples += reachable ? 1 : 0;
   }
   char buf[512];
   std::snprintf(buf, sizeof(buf), "; check (VPX_FINDER_CHECK): %ld samples (%ld draws), misses %ld, smallest missed gap %.3g mm; centres pressed at most 1 mm: %ld samples, misses %ld%s",
                 samples, draws, misses, misses > 0 ? smallest * 1e3 : 0.0, nearSamples, nearMisses, nearMisses > 0 ? "" : " (the rest drawn deeper, no ball reaches them)");
   std::string out = s + buf;
   if (nearMisses > 0)
   {
      std::snprintf(buf, sizeof(buf), ", smallest: gap %.3g mm at a centre %.3g mm from the surface past R, the entry's normal . the nearest piece's %.3f", nearGap * 1e3, nearDepth * 1e3, nearCos);
      out += buf;
   }
   return out;
}

// shared_finder P5: segment i's box, its end points grown by the tube radius r (the tube's surface lies inside it)
static void TubeSegBox(const std::vector<RubberContact::V3> &p, const double r, const int i, RubberContact::V3 &lo, RubberContact::V3 &hi)
{
   const RubberContact::V3 &a = p[i], &b = p[i + 1];
   lo = RubberContact::V3(std::min(a.x, b.x) - r, std::min(a.y, b.y) - r, std::min(a.z, b.z) - r);
   hi = RubberContact::V3(std::max(a.x, b.x) + r, std::max(a.y, b.y) + r, std::max(a.z, b.z) + r);
}

ContactSurfaceHost::ContactSurfaceHost(IEditable *editable, const std::vector<Vertex3Ds> &pts, const float radius, const RubberObjectSettings &settings, const std::filesystem::path &iniPath, const std::string &name)
   : ContactHost(editable, settings, iniPath, name, ""), m_pts(pts), m_radius(radius)
{
   if (!m_pts.empty())
      m_pts.push_back(m_pts.front()); // close the loop
   for (const Vertex3Ds &p : m_pts)
      m_ptsSI.emplace_back((double)p.x * U, (double)p.y * U, (double)p.z * U);
   m_radiusSI = (double)m_radius * U;
   RubberContact::BuildTubePre(m_tubePre, m_ptsSI.data(), (int)m_ptsSI.size());
   {   // shared_finder P5: the segments' box tree (each box: the segment's end points grown by the tube radius), once at load
      const int ns = std::max(0, (int)m_ptsSI.size() - 1);
      m_segOrder.resize(ns);
      for (int i = 0; i < ns; i++)
         m_segOrder[i] = i;
      if (ns > 0)
         BuildTree(m_segNodes, m_segOrder, [this](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { TubeSegBox(m_ptsSI, m_radiusSI, i, lo, hi); }, 0, ns, 4);
   }
   // A straight span makes it a band. A rubber without one wraps its post all the way round: it is a ring, and a ball on it takes the ring's law (ModelStandards 2d), never stock.
   // Collidable off at load: a ring too. A decorative rubber or a script's animation pose: no ball touches it, so it pays for no cord or mover. Turned on later by a script, it has the ring's law.
   if (static_cast<Rubber *>(editable)->m_d.m_collidable)
      DetectBand();
   m_set.band = !m_bandSpans.empty();
   if (!m_set.band && !m_set.slingPlate.empty())
   {
      const std::string msg = "Rubber " + m_name + ": the physics ini gives it a sling plate, but it has no straight span or its Collidable is off. Running it as a ring: check the [Sling:] section";
      PLOGW << msg;
      if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(msg, 5000);
      m_set.slingPlate.clear();
   }
}

float ContactSurfaceHost::BandSectionU() const
{
   return m_set.band && m_set.bandSectionMm > 0.0 ? (float)(m_set.bandSectionMm * 1e-3 / U) : 0.f;
}

void RubberSurface::Add(const Vertex3Ds &a, const Vertex3Ds &b, const Vertex3Ds &c)
{
   using RubberContact::V3;
   const Vertex3Ds *p[3] = { &a, &b, &c };
   if (tris.empty())
      for (int k = 0; k < 3; k++)
         lo[k] = hi[k] = (&a.x)[k];
   for (const Vertex3Ds *v : p)
      for (int k = 0; k < 3; k++)
      {
         lo[k] = std::min(lo[k], (&v->x)[k]);
         hi[k] = std::max(hi[k], (&v->x)[k]);
      }
   tris.push_back(RubberContact::MakeSurfaceTri(V3((double)a.x * U, (double)a.y * U, (double)a.z * U), V3((double)b.x * U, (double)b.y * U, (double)b.z * U),
                                                V3((double)c.x * U, (double)c.y * U, (double)c.z * U)));
   std::array<int, 3> ids;
   for (int k = 0; k < 3; k++)
   {
      std::array<uint32_t, 3> key;
      std::memcpy(key.data(), &p[k]->x, sizeof(float));
      std::memcpy(key.data() + 1, &p[k]->y, sizeof(float));
      std::memcpy(key.data() + 2, &p[k]->z, sizeof(float));
      ids[k] = weld.emplace(key, (int)weld.size()).first->second;
   }
   vid.push_back(ids);
   nb.clear();
}

int RubberSurface::Link()
{
   return RubberContact::LinkFaces(tris, vid, nb, fold);   // (shared with the translating meshes: SlideMesh, contactmovingpart.h)
}

ContactSurfaceHost::ContactSurfaceHost(IEditable *editable, std::shared_ptr<RubberSurface> surface, const RubberObjectSettings &settings, const std::filesystem::path &iniPath, const std::string &name,
                     const char *kind)
   : ContactHost(editable, settings, iniPath, name, kind), m_surface(std::move(surface)), m_radius(0.f)
{
   // the faces' shared edges, built here at load (every face is added before the host is made), not at the first ball near the surface, where a large mesh cost a cycle
   // of milliseconds
   if (m_surface != nullptr && m_surface->nb.size() != m_surface->tris.size())
   {
      m_linkOver = m_surface->Link();
   }
}

ContactSurfaceHost::~ContactSurfaceHost()
{
   FinderClose(m_surface != nullptr);   // the shared finder's index belongs to the table being closed
   // A ball can outlive its physics engine (a script still references it when the table closes): it must not keep a pointer to a band that is gone (the contact system lets
   // go of the host's balls in ~ContactHost)
   for (const BandBall &e : m_engaged)
      if (e.ball != nullptr && e.ball->m_bandOwner == this)
         e.ball->m_bandOwner = nullptr;
}

// Band detection, for every rubber: find the posts and the free spans. With at least one free span the rubber is a band (the constructor), otherwise a ring, which is normal and says nothing.
// A VPX rubber stores only a closed centreline, so the posts are recovered from it: a vertex whose local bend radius is below
// band_curve_radius_mm is on a post wrap, a run of such vertices is one post (a circle is fitted to it), and the straight runs between
// consecutive posts are the spans. band_posts = "x,y,r | ..." replaces the fit with given circles (vertices within 15% of r of a circle are on it).
void ContactSurfaceHost::DetectBand()
{
   m_bandPosts.clear();
   m_bandSpans.clear();
   const int n = (int)m_pts.size() - 1;   // the loop closed by repeating the first vertex
   if (n < 4)
      return;
   const double mmPerU = U * 1000.0;
   auto at = [&](int i) -> const Vertex3Ds & { return m_pts[((i % n) + n) % n]; };

   // posts given by the user, if any
   struct Circle { double x, y, r; };
   std::vector<Circle> given;
   {
      const std::string rest = m_set.bandPosts;
      size_t pos = 0;
      while (pos < rest.size())
      {
         size_t bar = rest.find('|', pos);
         if (bar == std::string::npos)
            bar = rest.size();
         const std::string item = rest.substr(pos, bar - pos);
         double a = 0, b = 0, c = 0;
         if (sscanf(item.c_str(), " %lf , %lf , %lf", &a, &b, &c) == 3 && c > 0.0)
            given.push_back({ a, b, c });
         else if (!Trim(item).empty())
            PLOGW << "Band " << m_name << ": ignored band_posts entry '" << Trim(item) << "' (want x,y,r)";
         pos = bar + 1;
      }
   }

   // which vertices are on a post wrap; owner = index into `given` (override mode), or -1
   std::vector<char> onPost(n, 0);
   std::vector<int> owner(n, -1);
   const double rCurve = m_set.bandCurveRadiusMm / mmPerU;   // VPX units
   for (int i = 0; i < n; i++)
   {
      if (!given.empty())
      {
         for (size_t k = 0; k < given.size(); k++)
         {
            const double d = std::hypot((double)at(i).x - given[k].x, (double)at(i).y - given[k].y);
            if (std::fabs(d - given[k].r) <= std::max(0.15 * given[k].r, 1.0))
            {
               onPost[i] = 1;
               owner[i] = (int)k;
               break;
            }
         }
      }
      else
      {
         const double ax = at(i).x - at(i - 1).x, ay = at(i).y - at(i - 1).y;
         const double bx = at(i + 1).x - at(i).x, by = at(i + 1).y - at(i).y;
         const double la = std::hypot(ax, ay), lb = std::hypot(bx, by);
         if (la < 1e-6 || lb < 1e-6)
            continue;
         const double turn = std::atan2(ax * by - ay * bx, ax * bx + ay * by);   // signed turning angle at the vertex
         const double k = std::fabs(turn) / (0.5 * (la + lb));                    // curvature, 1/U
         onPost[i] = (k > 1.0 / rCurve) ? 1 : 0;
      }
   }

   std::vector<std::string> fitNote;   // (the load print: how each post was fitted)
   // runs of post vertices around the loop, starting just after a free vertex
   int start = -1;
   for (int i = 0; i < n; i++)
      if (!onPost[i])
      {
         start = i;
         break;
      }
   if (start < 0)
      return;   // every centreline vertex bends tighter than band_curve_radius_mm: no straight span
   for (int k = 1; k < n;)
   {
      const int i = start + k;
      if (!onPost[i % n])
      {
         k++;
         continue;
      }
      BandPost bp;
      bp.first = i;
      int j = i;
      while (j - i < n && onPost[(j + 1) % n] && (given.empty() || owner[(j + 1) % n] == owner[i % n]))
         j++;
      bp.last = j;
      const int cnt = j - i + 1;
      if (!given.empty())
      {
         bp.x = given[owner[i % n]].x;
         bp.y = given[owner[i % n]].y;
         bp.r = given[owner[i % n]].r;
         fitNote.push_back("given");
      }
      else
      {
         // algebraic circle fit (Kasa) to the wrap: the run of post vertices, all at one radius from the post's centre. A vertex on either side joins only if it lies on that
         // circle (within the given-post tolerance): a drawn polyline's side vertex is the far end of a straight segment, on the tangent point only by chance, and an equal
         // weight for it pulls the radius. With fewer than 3 run vertices there is no circle to test against: the run and both sides, their mean centre
         auto fit = [&](const std::vector<std::pair<double, double>> &q, const bool kasa, double &x, double &y, double &r) -> bool
         {
            double mx = 0, my = 0;
            for (const auto &p : q) { mx += p.first; my += p.second; }
            mx /= (double)q.size();
            my /= (double)q.size();
            double suu = 0, suv = 0, svv = 0, suuu = 0, svvv = 0, suvv = 0, svuu = 0;
            for (const auto &p : q)
            {
               const double u = p.first - mx, v = p.second - my;
               suu += u * u; suv += u * v; svv += v * v; suuu += u * u * u; svvv += v * v * v; suvv += u * v * v; svuu += v * u * u;
            }
            const double det = suu * svv - suv * suv;
            if (kasa && q.size() >= 3 && std::fabs(det) > 1e-9 * (suu + svv) * (suu + svv))
            {
               const double b1 = 0.5 * (suuu + suvv), b2 = 0.5 * (svvv + svuu);
               const double uc = (b1 * svv - b2 * suv) / det, vc = (b2 * suu - b1 * suv) / det;
               x = mx + uc;
               y = my + vc;
               r = std::sqrt(uc * uc + vc * vc + (suu + svv) / (double)q.size());
               return true;
            }
            x = mx;
            y = my;
            double rr = 0;
            for (const auto &p : q)
               rr += std::hypot(p.first - mx, p.second - my);
            r = rr / (double)q.size();
            return false;
         };
         std::vector<std::pair<double, double>> run, all;
         for (int m = i; m <= j; m++)
            run.emplace_back(at(m).x, at(m).y);
         for (int m = i - 1; m <= j + 1; m++)
            all.emplace_back(at(m).x, at(m).y);
         double ox, oy, orr;   // (diagnostics only: the run and both sides, as before, for the load print)
         fit(all, cnt >= 3, ox, oy, orr);
         int sides = 0;
         bp.fitted = cnt >= 3 && fit(run, true, bp.x, bp.y, bp.r);
         if (bp.fitted)
         {
            std::vector<std::pair<double, double>> q = run;
            for (const int m : { i - 1, j + 1 })
               if (std::fabs(std::hypot((double)at(m).x - bp.x, (double)at(m).y - bp.y) - bp.r) <= std::max(0.15 * bp.r, 1.0))
               {
                  q.emplace_back(at(m).x, at(m).y);
                  sides++;
               }
            if (sides > 0)
               bp.fitted = fit(q, true, bp.x, bp.y, bp.r);
         }
         else
            // band_path: the circle through the run and both sides (a short wrap: the span ends and the curve point lie on the post, so 3 points give it
            // exactly); the mean distance from their mean centre is a fraction of the radius on a 30-45 deg wrap (Rubber16 on Gorgar: 1.70 mm, less than the
            // cord). band_path 0: as before, the run and both sides' mean
            bp.fitted = fit(all, m_set.bandPath || cnt >= 3, bp.x, bp.y, bp.r);
         std::ostringstream fo;
         fo << (bp.fitted ? "fit" : "mean") << " from " << (bp.fitted ? cnt + sides : (int)all.size()) << " points (" << cnt << " wrap + " << (bp.fitted ? sides : (int)all.size() - cnt)
            << " side), radius " << bp.r * mmPerU << " mm; the run and both sides " << all.size() << " points: " << orr * mmPerU << " mm";
         fitNote.push_back(fo.str());
      }
      m_bandPosts.push_back(bp);
      k = j - start + 1;
   }
   if (m_bandPosts.size() < 2)   // a band needs at least 2
   {
      m_bandPosts.clear();
      return;
   }

   // spans: the vertices between one post run and the next
   const size_t np = m_bandPosts.size();
   for (size_t a = 0; a < np; a++)
   {
      const BandPost &pa = m_bandPosts[a];
      const BandPost &pb = m_bandPosts[(a + 1) % np];
      BandSpan sp;
      sp.postA = (int)a;
      sp.postB = (int)((a + 1) % np);
      sp.first = pa.last;                                         // the last post vertex is where the straight run leaves the wrap
      sp.last = pb.first + (pb.first <= pa.last ? n : 0);         // and the first post vertex of the next post is where it arrives
      double len = 0.0;
      for (int m = sp.first; m < sp.last; m++)
         len += std::hypot((double)at(m + 1).x - at(m).x, (double)at(m + 1).y - at(m).y);
      sp.lengthMm = len * mmPerU;
      sp.free = sp.lengthMm >= m_set.bandMinSpanMm;
      m_bandSpans.push_back(sp);
   }
   if (std::none_of(m_bandSpans.begin(), m_bandSpans.end(), [](const BandSpan &sp) { return sp.free; }))   // only short runs between tight bends: not a band
   {
      m_bandPosts.clear();
      m_bandSpans.clear();
      return;
   }

   PLOGI << "Band " << m_name << ": " << (given.empty() ? "fitted" : "given") << ' ' << np << " posts, " << m_bandSpans.size() << " spans, tube radius "
         << m_radius * mmPerU << " mm, " << n << " centreline points";
   for (size_t a = 0; a < np; a++)
      PLOGI << "  post " << a << ": centre (" << m_bandPosts[a].x << ", " << m_bandPosts[a].y << ") VPX units, centreline radius " << m_bandPosts[a].r << " U = "
            << m_bandPosts[a].r * mmPerU << " mm, post radius ~" << (m_bandPosts[a].r - m_radius) * mmPerU << " mm, vertices " << m_bandPosts[a].first << ".." << m_bandPosts[a].last
            << (m_bandPosts[a].fitted ? "" : " (too few vertices to fit a circle: centre is the mean)") << "; " << fitNote[a];
   for (size_t a = 0; a < m_bandSpans.size(); a++)
   {
      // how far the drawn run strays from its chord: a span the table draws curved shows here
      const BandSpan &sp = m_bandSpans[a];
      const double ax = at(sp.first).x, ay = at(sp.first).y, bx = at(sp.last).x - ax, by = at(sp.last).y - ay, chord = std::max(std::hypot(bx, by), 1e-6);
      double stray = 0.0;
      for (int m = sp.first; m <= sp.last; m++)
         stray = std::max(stray, std::fabs(((double)at(m).x - ax) * by - ((double)at(m).y - ay) * bx) / chord);
      PLOGI << "  span " << a << ": post " << sp.postA << " -> post " << sp.postB << ", vertices " << sp.first << ".." << sp.last << ", length " << sp.lengthMm << " mm, " << (sp.free ? "free" : "short") << ", off its chord by " << stray * mmPerU << " mm";
   }
}

// ---------------------------------------------------------------------------
// Sling: the plate and the switch blades are the table's own primitives. Nothing is written to the table file; the plate's pose is changed in memory.
void ContactSurfaceHost::SlingAttach(Primitive *const plate, const std::vector<Primitive *> &switches)
{
   if (m_bandSpans.empty())
      return;   // a ring (see the constructor): nothing to put a plate behind
   m_slingPlate = plate;
   m_slingSwitches = switches;
   if (plate == nullptr)
      return;
   m_slingBase = plate->m_d.m_vPosition;
   m_slingShownRotX = plate->m_d.m_aRotAndTra[0];
   // the ball must pass through these: only the band touches it
   plate->put_Collidable(VARIANT_FALSE);
   m_switches.clear();
   for (Primitive *const sw : switches)
   {
      sw->put_Collidable(VARIANT_FALSE);
      BandSwitch ss;
      ss.prim = sw;
      ss.baseTransX = sw->m_d.m_aRotAndTra[3];   // the table's value is the blade's resting place; the engine slides it with the band
      ss.shownTransX = ss.baseTransX;
      ss.coil = true;
      ss.legacySign = true;
      m_switches.push_back(ss);
   }
   m_plate.Configure(m_set.sling, true);
   m_plateConfigured = true;
   m_driver.SetPulse(m_set.sling.pulseMs * 1e-3);
   m_driver.SetDelay(m_set.sling.coilDelayMs * 1e-3);
   PLOGI << "Sling " << m_name << ": plate " << plate->GetName() << " (pivot " << m_slingBase.x << ", " << m_slingBase.y << ", " << m_slingBase.z << "), " << switches.size()
         << " switch blades, collision off on all of them";
   SlingPlace();
}

void ContactSurfaceHost::SlingPlace() const
{
   Primitive *const pl = m_slingPlate;
   if (pl == nullptr || m_bandSpans.empty())
      return;
   const int n = (int)m_pts.size() - 1;
   if (n < 4)
      return;
   // measure from the table's own pose, with the plate at rest (the engine may have it swung)
   const float shownRotX = pl->m_d.m_aRotAndTra[0];
   pl->m_d.m_aRotAndTra[0] = 0.f;
   pl->m_d.m_vPosition = m_slingBase;
   const Matrix3D &M = pl->RecalculateMatrices();
   std::vector<Vertex3Ds> w(pl->m_mesh.NumVertices());
   double cx = 0.0, cy = 0.0;
   for (size_t i = 0; i < w.size(); i++)
   {
      w[i] = M * pl->m_mesh.m_vertices[i];
      cx += w[i].x;
      cy += w[i].y;
   }
   if (w.empty())
      return;
   cx /= (double)w.size();
   cy /= (double)w.size();

   // the span the face looks at: for every free span, the face is the plate's surface at the band's height that lies along the span; its distance from the back of the tube is the gap. The span with the smallest gap wins.
   double bestGap = 1e30, nfx = 0.0, nfy = 0.0;
   int bestSpan = -1;
   std::vector<std::pair<double, double>> facePts, bestPts;   // (place along the chord, distance from the rest centreline) of the plate's surface at band height
   for (size_t k = 0; k < m_bandSpans.size(); k++)
   {
      const BandSpan &sp = m_bandSpans[k];
      if (!sp.free)
         continue;
      const Vertex3Ds &A = m_pts[((sp.first % n) + n) % n];
      const Vertex3Ds &B = m_pts[((sp.last % n) + n) % n];
      double tx = (double)B.x - A.x, ty = (double)B.y - A.y;
      const double len = std::sqrt(tx * tx + ty * ty);
      if (len < 1e-6)
         continue;
      tx /= len;
      ty /= len;
      double fx = ty, fy = -tx;                                   // a normal of the span
      if (((cx - A.x) * fx + (cy - A.y) * fy) > 0.0)              // make it point from the plate toward the band
      {
         fx = -fx;
         fy = -fy;
      }
      const double bandZ = 0.5 * ((double)A.z + B.z);
      double face = -1e30;
      // the plate's surface at the band's height: where the mesh edges cross the plane z = bandZ (the mesh may have vertices only at the ends of the face,
      // and the hood, above the band, never reaches this plane)
      facePts.clear();
      auto consider = [&](const Vertex3Ds &v) {
         const double u = ((double)v.x - A.x) * tx + ((double)v.y - A.y) * ty;
         if (u < 0.0 || u > len)
            return;
         const double dn = ((double)v.x - A.x) * fx + ((double)v.y - A.y) * fy;
         facePts.emplace_back(u, dn);
         face = std::max(face, dn);
      };
      const size_t ni = pl->m_mesh.NumIndices();
      for (size_t i = 0; i + 2 < ni; i += 3)
         for (int e = 0; e < 3; e++)
         {
            const Vertex3Ds &p0 = w[pl->m_mesh.m_indices[i + e]];
            const Vertex3Ds &p1 = w[pl->m_mesh.m_indices[i + (e + 1) % 3]];
            const double d0 = (double)p0.z - bandZ, d1 = (double)p1.z - bandZ;
            if (d0 * d1 > 0.0)
               continue;
            if (d0 == d1)
            {
               consider(p0);
               consider(p1);
               continue;
            }
            const double t = d0 / (d0 - d1);
            consider(Vertex3Ds(p0.x + (float)(t * (p1.x - p0.x)), p0.y + (float)(t * (p1.y - p0.y)), (float)bandZ));
         }
      if (face < -1e29 || face > 0.0)
         continue;
      const double gap = -face - m_radius;
      if (gap < bestGap)
      {
         bestGap = gap;
         bestSpan = (int)k;
         nfx = fx;
         nfy = fy;
         bestPts = facePts;
      }
   }
   if (bestSpan < 0)
   {
      PLOGW << "Sling " << m_name << ": plate " << pl->GetName() << " has no face behind a free span of the band at the band's height; the plate is left where the table has it";
      pl->m_d.m_aRotAndTra[0] = shownRotX;
      pl->RecalculateMatrices();
      return;
   }
   constexpr double mmPerU = U * 1000.0;
   m_slingGapTableMm = bestGap * mmPerU;
   const double shiftU = bestGap;   // the plate goes where its face touches the band at RotX = 0; the gap at rest is made by turning the plate back (below)
   pl->m_d.m_vPosition.x = m_slingBase.x + (float)(nfx * shiftU);
   pl->m_d.m_vPosition.y = m_slingBase.y + (float)(nfy * shiftU);
   pl->m_d.m_aRotAndTra[0] = 0.f;
   pl->RecalculateMatrices();
   // the switches sense the band where their blades are: the place along the span's chord
   {
      const BandSpan &sp = m_bandSpans[bestSpan];
      const Vertex3Ds &A = m_pts[((sp.first % n) + n) % n];
      const Vertex3Ds &B = m_pts[((sp.last % n) + n) % n];
      const double abx = (double)B.x - A.x, aby = (double)B.y - A.y, l2 = abx * abx + aby * aby;
      m_slingSpan = bestSpan;
      m_slingNx = nfx;
      m_slingNy = nfy;
      // the plate's geometry for the contact: the face (its surface within half a unit of the front) and the pivot axis, which runs through the plate's position
      const double faceRest = -m_radius;   // VPX units, from the rest centreline: after the move the face touches the back of the band at RotX = 0
      double uLo = 1e30, uHi = -1e30;
      for (const auto &pt : bestPts)
         if (pt.second + shiftU >= faceRest - 0.6)
         {
            uLo = std::min(uLo, pt.first);
            uHi = std::max(uHi, pt.first);
         }
      if (uHi > uLo && std::sqrt(abx * abx + aby * aby) > 1e-6)
      {
         const double len = std::sqrt(abx * abx + aby * aby);
         const double originN = (((double)pl->m_d.m_vPosition.x - A.x) * nfx + ((double)pl->m_d.m_vPosition.y - A.y) * nfy);
         m_plateOriginN = originN * U;
         m_plateA = (faceRest - originN) * U;
         m_plateH = (0.5 * ((double)A.z + B.z) - (double)pl->m_d.m_vPosition.z) * U;
         m_plateF0 = uLo / len;
         m_plateF1 = uHi / len;
         m_plateGeomValid = m_plateA > 0.0 && m_plateH > 0.0;
         // the gap at rest: the plate stands turned back from the touching pose by the angle at which the face is slingGapMm from the band
         //   a (1 / cos t - 1) + h tan t = -gap   for t < 0   (monotonic in t as h > a)
         m_plateRest = 0.0;
         if (m_plateGeomValid && m_set.slingGapMm > 0.0)
         {
            const double gapM = m_set.slingGapMm * 1e-3;
            double lo = -1.2, hi = 0.0;
            for (int it = 0; it < 60; it++)
            {
               const double mid = 0.5 * (lo + hi);
               const double g = m_plateA * (1.0 / std::cos(mid) - 1.0) + m_plateH * std::tan(mid);
               if (g > -gapM)
                  hi = mid;
               else
                  lo = mid;
            }
            m_plateRest = 0.5 * (lo + hi);
         }
         const float rx = (float)((m_plate.PhiDeg() + m_plateRest * 180.0 / M_PI));
         pl->m_d.m_aRotAndTra[0] = rx;
         m_slingShownRotX = rx;
         pl->RecalculateMatrices();
      }
      for (BandSwitch &sw : m_switches)
      {
         if (!sw.coil)
            continue;
         sw.span = bestSpan;
         sw.bx = -nfx;   // behind the band is toward the plate
         sw.by = -nfy;
         // the blade's place in the table: its position moved by the table's TransX along its own X axis (turned by its RotZ)
         const double rz = (double)sw.prim->m_d.m_aRotAndTra[2] * M_PI / 180.0;
         const double px = (double)sw.prim->m_d.m_vPosition.x + std::cos(rz) * sw.baseTransX, py = (double)sw.prim->m_d.m_vPosition.y + std::sin(rz) * sw.baseTransX;
         sw.f = std::min(std::max(((px - A.x) * abx + (py - A.y) * aby) / std::max(l2, 1e-12), 0.0), 1.0);
      }
   }
   if (std::fabs(m_slingPlacedGapMm - m_set.slingGapMm) > 1e-9)
   {
      m_slingPlacedGapMm = m_set.slingGapMm;
      PLOGI << "Sling " << m_name << ": plate " << pl->GetName() << " faces span " << bestSpan << ", face-to-band gap in the table " << m_slingGapTableMm << " mm, set to " << m_set.slingGapMm
            << " mm: the plate is moved " << std::fabs(shiftU) * mmPerU << (shiftU >= 0.0 ? " mm toward" : " mm away from") << " the band (" << nfx << ", " << nfy << ") so that its face touches the band at RotX = 0, pivot now ("
            << pl->m_d.m_vPosition.x << ", " << pl->m_d.m_vPosition.y << "), and it rests turned back to RotX = " << m_plateRest * 180.0 / M_PI << " deg for the gap";
   }
}

// Switch blades behind the band that only the script reads: collision off, the span they sense and the side they are on found from where they stand.
void ContactSurfaceHost::BandSwitchesAttach(const std::vector<Primitive *> &blades)
{
   if (m_bandSpans.empty())
      return;
   for (Primitive *const prim : blades)
   {
      prim->put_Collidable(VARIANT_FALSE);
      BandSwitch ss;
      ss.prim = prim;
      ss.baseTransX = prim->m_d.m_aRotAndTra[3];
      ss.shownTransX = ss.baseTransX;
      SwitchPlace(ss);
      m_switches.push_back(ss);
   }
   PLOGI << "Band " << m_name << ": " << blades.size() << " switch blades for the script, " << m_switches.size() << " in all, collision off on them";
}

void ContactSurfaceHost::SwitchPlace(BandSwitch &sw) const
{
   const int n = (int)m_pts.size() - 1;
   if (n < 4 || m_bandSpans.empty())
      return;
   // the blade's place in the table: its position moved by the table's TransX along its own X axis (turned by its RotZ)
   const double rz = (double)sw.prim->m_d.m_aRotAndTra[2] * M_PI / 180.0;
   const double px = (double)sw.prim->m_d.m_vPosition.x + std::cos(rz) * sw.baseTransX, py = (double)sw.prim->m_d.m_vPosition.y + std::sin(rz) * sw.baseTransX;
   int best = -1;
   double bestD = 1e30, bestT = 0.0, bnx = 0.0, bny = 0.0, bestS = 0.0;
   for (size_t k = 0; k < m_bandSpans.size(); k++)
   {
      const BandSpan &sp = m_bandSpans[k];
      if (!sp.free)
         continue;
      const Vertex3Ds &A = m_pts[((sp.first % n) + n) % n];
      const Vertex3Ds &B = m_pts[((sp.last % n) + n) % n];
      const double abx = (double)B.x - A.x, aby = (double)B.y - A.y, l2 = abx * abx + aby * aby;
      if (l2 < 1e-9)
         continue;
      const double t = std::min(std::max(((px - A.x) * abx + (py - A.y) * aby) / l2, 0.0), 1.0);
      const double dx = px - (A.x + abx * t), dy = py - (A.y + aby * t);
      const double d = std::sqrt(dx * dx + dy * dy);
      if (d < bestD)
      {
         const double len = std::sqrt(l2);
         best = (int)k;
         bestD = d;
         bestT = t;
         bnx = aby / len;
         bny = -abx / len;
         bestS = (px - A.x) * bnx + (py - A.y) * bny;
      }
   }
   if (best < 0)
   {
      PLOGW << "Band " << m_name << ": switch blade " << sw.prim->GetName() << " has no free span to sense";
      return;
   }
   const double side = bestS >= 0.0 ? 1.0 : -1.0;
   if (std::fabs(bestS) < 1.0)
      PLOGW << "Band " << m_name << ": switch blade " << sw.prim->GetName() << " stands on the band's chord (" << bestS * U * 1e3 << " mm off it): which side is behind is a guess";
   sw.span = best;
   sw.f = bestT;
   sw.bx = bnx * side;
   sw.by = bny * side;
   sw.axisProj = std::cos(rz) * sw.bx + std::sin(rz) * sw.by;
   PLOGI << "Band " << m_name << ": switch blade " << sw.prim->GetName() << " senses span " << best << " at " << bestT << " of its chord, " << std::fabs(bestS) * U * 1e3
         << " mm behind it, back direction (" << sw.bx << ", " << sw.by << "), blade X axis along it " << sw.axisProj;
}

// The blades follow the band: pushed back toward a blade, the blade slides with it; when the band stretches toward the ball the blade stays at its resting place.
void ContactSurfaceHost::SwitchesFinish()
{
   for (BandSwitch &sw : m_switches)
   {
      const double push = std::max(sw.dispM, 0.0) / U;   // VPX units
      const float tx = (!sw.legacySign && std::fabs(sw.axisProj) >= 0.2) ? sw.baseTransX + (float)(push / sw.axisProj) : sw.baseTransX - (float)push;
      if (std::fabs(tx - sw.shownTransX) > 1e-3f)
      {
         sw.shownTransX = tx;
         sw.prim->m_d.m_aRotAndTra[3] = tx;
         sw.prim->RecalculateMatrices();
      }
   }
}

// the table's primitives follow the plate and the switches
void ContactSurfaceHost::SlingFinish()
{
   m_slingInfo.enabled = m_slingEnabled;
   m_slingInfo.plateAngleDeg = (float)m_plate.PhiDeg();
   m_slingInfo.switchClosed = m_slingAnyClosed;
   m_slingInfo.coilOn = m_driver.Coil();
   m_slingInfo.coilCurrentA = (float)m_plate.CurrentA();
   m_slingInfo.pulses = m_driver.fired;
   const float rotX = (float)(m_plate.PhiDeg() + m_plateRest * 180.0 / M_PI);   // RotX = 0 is the pose in which the face touches the band
   if (std::fabs(rotX - m_slingShownRotX) > 1e-4f)
   {
      m_slingShownRotX = rotX;
      m_slingPlate->m_d.m_aRotAndTra[0] = rotX;
      m_slingPlate->RecalculateMatrices();
   }
   SwitchesFinish();
}

void ContactSurfaceHost::CalcHitBBox()
{
   if (m_surface != nullptr)
   {
      const float m = 1.0f;
      m_hitBBox = FRect3D(m_surface->lo[0] - m, m_surface->hi[0] + m, m_surface->lo[1] - m, m_surface->hi[1] + m, m_surface->lo[2] - m, m_surface->hi[2] + m);
      if (const char *nearArg = ContactSystem::EnvVar("VPX_CONTACT_NEAR", "VPX_RING_NEAR"); nearArg != nullptr && m_set.contact)   // "x,y,r" (VPX units): the faces within r, as a 4 U grid of cells (count, z range)
      {
         double cx = 0, cy = 0, cr = 0;
         if (sscanf(nearArg, "%lf,%lf,%lf", &cx, &cy, &cr) == 3)
         {
            std::map<std::pair<int, int>, std::array<double, 3>> cells;   // count, zmin, zmax
            constexpr double U = 0.53975e-3;
            for (const RubberContact::SurfaceTri &t : m_surface->tris)
            {
               const double x = (t.a.x + t.b.x + t.c.x) / (3.0 * U), y = (t.a.y + t.b.y + t.c.y) / (3.0 * U);
               if (std::hypot(x - cx, y - cy) > cr)
                  continue;
               auto &c = cells.try_emplace({ (int)std::floor(x / 4.0), (int)std::floor(y / 4.0) }, std::array<double, 3>{ 0.0, 1e9, -1e9 }).first->second;
               c[0] += 1.0;
               c[1] = std::min(c[1], std::min({ t.a.z, t.b.z, t.c.z }) / U);
               c[2] = std::max(c[2], std::max({ t.a.z, t.b.z, t.c.z }) / U);
            }
            for (const RubberContact::SurfaceTri &t : m_surface->tris)   // DIAG: the vertices (VPX units) of every face whose bounding box reaches the circle
               if (t.lo.x / U <= cx + cr && t.hi.x / U >= cx - cr && t.lo.y / U <= cy + cr && t.hi.y / U >= cy - cr)
                  PLOGI << "RubberNearTri " << m_name << " a " << t.a.x / U << ' ' << t.a.y / U << ' ' << t.a.z / U << " b " << t.b.x / U << ' ' << t.b.y / U << ' ' << t.b.z / U << " c " << t.c.x / U << ' ' << t.c.y / U << ' ' << t.c.z / U;
            for (const auto &kv : cells)
               PLOGI << "RubberNear " << m_name << " cell " << kv.first.first * 4 << ' ' << kv.first.second * 4 << " faces " << kv.second[0] << " z " << kv.second[1] << ' ' << kv.second[2];
         }
      }
      if (ContactTraceOn() && m_set.contact)
         PLOGI << "RubberGeom " << m_name << " " << m_surfaceKind << " x " << m_surface->lo[0] << " " << m_surface->hi[0] << " y " << m_surface->lo[1] << " " << m_surface->hi[1] << " z " << m_surface->lo[2] << " " << m_surface->hi[2];
      return;
   }
   if (m_pts.empty())
      return;
   float x0 = FLT_MAX, x1 = -FLT_MAX, y0 = FLT_MAX, y1 = -FLT_MAX, z0 = FLT_MAX, z1 = -FLT_MAX;
   for (const Vertex3Ds &p : m_pts)
   {
      x0 = std::min(x0, p.x); x1 = std::max(x1, p.x);
      y0 = std::min(y0, p.y); y1 = std::max(y1, p.y);
      z0 = std::min(z0, p.z); z1 = std::max(z1, p.z);
   }
   m_hitBBox = FRect3D(x0 - m_radius, x1 + m_radius, y0 - m_radius, y1 + m_radius, z0 - m_radius, z1 + m_radius);
   if (ContactTraceOn() && m_set.contact)
      PLOGI << "RubberGeom " << m_name << " ring x " << x0 << " " << x1 << " y " << y0 << " " << y1 << " z " << z0 << " " << z1 << " radius " << m_radius << " points " << m_pts.size();
}

// What the cord reads from the rubber's settings that can change while it plays, at load and at a reload. Its geometry (section, ring, stops, e_mpa, the sling) waits for the next play
static void FixedCordValues(CordFixed::Part &p, const RubberObjectSettings &s)
{
   p.mu = s.mu;
   p.tanD = s.tanDelta;
   p.refHz = s.bandRefHz;
   p.stretchLaw.alpha = s.bandStretchAlpha;
   p.twistLoss = s.bandTwistLoss;
   p.bandPath = s.bandPath;
   p.cornerMargin = s.bandCornerMargin;
   p.twistScale = s.bandTwistScale;
   p.ringRp = s.ToParams();
   p.SetPatchLaw(p.ringRp);
}

void ContactSurfaceHost::Reload() const
{
   if (m_ini.empty())
      return;   // (no physics ini at table load: the host keeps the settings it was built with)
   RubberObjectSettings s;
   if (m_surface != nullptr && m_surfaceKind == "playfield")
   {
      if (!LoadPlayfieldSettings(s, m_ini, m_tableMu))
         s.contact = false;
      m_set = s;
      PLOGI << "Playfield settings reloaded from " << m_ini.string() << ": contact " << (s.contact ? 1 : 0) << ", e_mpa " << s.eMpa << ", alpha " << s.alphaSPerM << ", tan_delta " << s.tanDelta << ", mu " << s.mu;
      return;
   }
   if (m_surface != nullptr)
   {
      if (m_hardSurface)
         LoadHardSurfaceSettings(s, m_ini, m_surfaceKind.c_str(), m_name, m_partRow, m_partSection);
      else
         LoadSurfaceSettings(s, m_ini, m_surfaceKind.c_str(), m_name);   // contact follows the object's  rubber  flag, so it can be switched off while running
      m_set = s;
      PLOGI << "Rubber surface settings for " << m_name << " reloaded from " << m_ini.string() << ": rubber " << (s.contact ? 1 : 0) << ", alpha " << s.alphaSPerM << ", mu " << s.mu;
      return;
   }
   LoadSettings(s, m_ini, m_name);
   s.band = m_set.band;   // from the shape, at load
   if (!s.band)   // a rubber with no straight span stays a ring whatever a reloaded section says
      s.slingPlate.clear();
   m_set = s;   // contact on/off is decided when the table is loaded; the values apply immediately
   m_set.contact = true;
   SlingPlace();
   if (m_plateConfigured)
      const_cast<ContactSurfaceHost *>(this)->m_plate.Configure(m_set.sling, false);
   PLOGI << "Rubber settings for " << m_name << " reloaded from " << m_ini.string() << ": alpha " << s.alphaSPerM << ", mu " << s.mu << ", tan delta " << s.tanDelta;
   if (m_cord != nullptr)
   {
      FixedCordValues(*m_cord->fixed, m_set);
      PLOGI << "Band " << m_name << ": values now: stretch alpha " << m_set.bandStretchAlpha << " s/m, twist scale " << m_set.bandTwistScale << ", twist loss " << (m_set.bandTwistLoss ? 1 : 0) << ", mu " << m_set.mu << ", tan delta " << m_set.tanDelta << " (geometry takes the next play)";
   }
}

static constexpr float kFlipperHorizonVpt = 1.0f;   // trace only: VPX time units (1 VPT = 10 ms) a bat is looked ahead for in the flip_clear numbers

HitObject *ContactSurfaceHost::HitEventObject() const
{
   if (m_surface != nullptr)
      return m_eventCarrier;
   return m_set.band ? nullptr : const_cast<ContactSurfaceHost *>(this);   // a rubber post / ring fires its own hit event (ContactSystem::Dispatch)
}

double ContactSurfaceHost::LayerM() const
{
   if (m_set.layerMm > 0.0 || m_surface != nullptr)
      return ContactHost::LayerM();
   return 2.0 * m_radiusSI;
}

void ContactSurfaceHost::Refresh(SurfaceContact &it, const double ballR, const double reachM, const RubberContact::V3 &c) const
{
   if (m_surface == nullptr)
      return;
   if (m_linkOver > 0 && !m_linkNoticed)   // the load's count of faces left unlinked on edges of three or more faces, logged once
   {   // (log only: an edge of three faces is a real junction, a flat surface running past a wall's foot; Link joins the flattest pair, user 2026-11-16)
      m_linkNoticed = true;
      PLOGI << "Rubber surface " << m_name << ": " << m_linkOver << " faces left unlinked on edges of three or more faces; on each such edge the two faces that continue most nearly flat are joined";
   }
   if (it.qObj >= 0)
      return;   // shared finder P2b: the ball's query holds this object's faces (FinderBind)
   g_reads.triQ++;   // (piece 4e: a gather's face lists, the old read; none with the finder on)
   // A list built with some margin stays good until the ball has moved farther than the margin allows: scanning every face of a playfield mesh for every ball on every
   // call was the main cost of a table with several balls on it.
   const double need = ballR + reachM;
   if (!(it.candR >= 0.0 && (c - it.candC).Length() + need <= it.candR))
   {
      constexpr double kMargin = 0.008;   // m
      RubberContact::SurfaceCandidates(m_surface->tris, c, need + kMargin, it.candV);
      it.candC = c;
      it.candR = need + kMargin;
   }
   // The faces the ball can touch in this cycle: those whose box is within `need` of the ball (a face farther than the ball's radius plus its reach cannot touch it, and the nearest-face
   // query only has to find faces that can). The probes of the cycle's substeps test this short list, not the whole Verlet list.
   it.cand.clear();
   it.tightC = c;
   const double need2 = (need + SurfaceContact::kTightSkin) * (need + SurfaceContact::kTightSkin);
   for (const int i : it.candV)
   {
      const RubberContact::SurfaceTri &t = m_surface->tris[i];
      const double dx = std::max(std::max(t.lo.x - c.x, c.x - t.hi.x), 0.0), dy = std::max(std::max(t.lo.y - c.y, c.y - t.hi.y), 0.0), dz = std::max(std::max(t.lo.z - c.z, c.z - t.hi.z), 0.0);
      if (dx * dx + dy * dy + dz * dz <= need2)
         it.cand.push_back(i);
   }
}

// ---- shared_finder P5: a static tube's segments found by the ball's query (runs/2026-11-11-finder/design.md sections 1-4) ----

static bool SegProfOn() { return ContactProf::CheckOn() || FinderCheckOn(); }   // P5 counters (diagnostics only)

bool ContactSurfaceHost::SegsOn() const
{
   return g_finder.on && !CordModel();   // a cord band's centreline is not its surface (the cord moves): the whole tube, until P7
}
// build 2 (runs/2026-12-13-lead29/brief_b2.md): a static rubber (not a cord band; its segment lists on) reads its shape table (BuildRubberFeatures,
// build 1) in play by the meshes' code: the full read FeatureProbe over its segment list as features (RubberFeatsFor), the held path's chooser and round (HeldSetReach, HeldMeshRead),
// FeatureStepPieces, FeaturePieces; the read's rho (the meshes' edge blend) 0: the rounding is the table's own (Round). Null: a cord band (its own whole-tube read), a mesh, no table
const CoreSurf::Object *ContactSurfaceHost::RubberTable() const
{
   if (m_surface != nullptr || m_tubeObj < 0 || !SegsOn())
      return nullptr;
   const CoreSurf::Object &o = CoreSurf::TheWorld().objs[(size_t)m_tubeObj];
   return o.feat.links.built && !o.feat.edges.empty() ? &o : nullptr;
}

void ContactSurfaceHost::SegQuery(void *const tv, const RubberContact::V3 &c0, const double cov) const
{
   TubeSegQ &t = *static_cast<TubeSegQ *>(tv);
   t.c0 = c0;
   t.cov = cov;
   t.segs.clear();
   t.segGen++;
   // a segment whose centreline lies within cov of c0 has its box (the end points grown by the radius) within max(cov - radius, 0) of c0; 1 nm covers the rounding
   const double r = std::max(cov - m_radiusSI, 0.0) + 1e-9;
   QueryTree(m_segNodes, m_segOrder, [this](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { TubeSegBox(m_ptsSI, m_radiusSI, i, lo, hi); }, c0, r * r, t.segs);
   std::sort(t.segs.begin(), t.segs.end());   // index order (R9)
   if (SegProfOn())
      g_segStats.queries++;
}

// The ball's segments of this tube: made from its query (every segment within R + ext + reach of the surface from c0, as the cuts) at the first read after each query; a reader that needs
// more than the list holds around c re-queries around c0 with need + 2 |c - c0| (design.md section 4's inside check; the factor 2 bounds repeats). No query: queried around c within need.
// covAt: how far from c the list holds every segment (centreline distance).
const std::vector<int> &ContactSurfaceHost::SegsFor(const SurfaceContact &it, const RubberContact::V3 &c, const double need, double *const covAt) const
{
   const TubeSegQ *const t = static_cast<const TubeSegQ *>(SegQFor(it, c, need));
   if (covAt != nullptr)
      *covAt = t->cov - (c - t->c0).Length();
   return t->segs;
}
// build 2: the ball's segment list (SegsFor's, the one search) as the rubber's shape-table features: segment i -> edge i, its joints -> corners ns + j (a ring's
// point n - 1 is joint 0), sorted, mapped once per list; c0 and room: the list holds every feature whose surface (centreline less the tube radius) lies within room of c0
const std::vector<int> &ContactSurfaceHost::RubberFeatsFor(const CoreSurf::Object &o, const SurfaceContact &it, const RubberContact::V3 &c, const double need, RubberContact::V3 &c0,
                                                           double &room) const
{
   TubeSegQ *const t = static_cast<TubeSegQ *>(SegQFor(it, c, need));
   if (t->featGen != t->segGen)
   {
      const int ns = (int)o.feat.edges.size(), nv = (int)o.feat.corners.size();
      std::vector<int> &f = t->feats;
      f.clear();
      for (const int i : t->segs)
         f.push_back(i);
      const size_t e = f.size();
      for (const int i : t->segs)
      {
         f.push_back(ns + i);
         f.push_back(ns + (i + 1 >= nv ? 0 : i + 1));
      }
      std::sort(f.begin() + (std::ptrdiff_t)e, f.end());
      f.erase(std::unique(f.begin() + (std::ptrdiff_t)e, f.end()), f.end());
      t->featGen = t->segGen;
   }
   c0 = t->c0;
   room = t->cov - m_radiusSI;
   return t->feats;
}
// the ball's segment query of this tube (a TubeSegQ: SegsFor's body), every segment within need of c among it (re-queried if not)
void *ContactSurfaceHost::SegQFor(const SurfaceContact &it, const RubberContact::V3 &c, const double need) const
{
   FinderBallQ *const q = static_cast<FinderBallQ *>(it.finderQ);
   TubeSegQ *t = nullptr;
   if (q != nullptr && q->R > 0.0)
   {
      for (TubeSegQ &x : q->tq)
         if (x.tube == this)
         {
            t = &x;
            break;
         }
      if (t == nullptr)
      {
         q->tq.emplace_back();
         t = &q->tq.back();
         t->tube = this;
      }
      if (t->ver != q->ver)
      {
         SegQuery(t, q->c0, q->R + q->ext + q->reach + m_radiusSI);
         t->ver = q->ver;
      }
   }
   else
   {
      thread_local TubeSegQ none;   // no query for this item: queried around the ball at each read (counted as a re-query)
      none.tube = this;
      none.cov = -1.0;
      t = &none;
   }
   const double stray = t->cov >= 0.0 ? (c - t->c0).Length() : 0.0;
   if (t->cov < 0.0 || stray + need > t->cov)
   {
      if (t->cov >= 0.0)
         SegQuery(t, t->c0, need + 2.0 * stray);
      else
         SegQuery(t, c, need);
      if (SegProfOn())
         g_segStats.requery++;
   }
   return t;
}

RubberContact::TubeProbe ContactSurfaceHost::Probe(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const
{
   CheckProfScope checkProf(0);   // P3a profile (diagnostics only)
   const bool finderCheck = m_surface != nullptr && g_finderDepth == 0 && FinderCheckOn();   // check mode (VPX_FINDER_CHECK=1): diagnostics only
   if (m_surface != nullptr)
      FinderInside(it, c);   // shared_finder P2a: the inside check of the ball's query volume (re-query counted; nothing reads the query yet)
   if (finderCheck)
      FinderCheck(it, c, bs.R, 0);
   const FinderGuard finderGuard(finderCheck);
   if (m_surface != nullptr && FeatOn(m_coreObj))   // piece 4e: the step's own read (FeatureProbe, one copy) over the ball's feature list; the level form's thread-local outputs
   {                                                // are kept as the caller left them (this probe answers depth, point and normal only, as ProbeTriangles did)
      thread_local std::vector<RubberContact::PeakTerm> keepPT;
      thread_local RubberContact::PeakTerm keepOP;
      thread_local std::vector<RubberContact::OwnTerm> keepOT;   // (ring contact: the terms' own Hessians they index; lead X1: kept only when there are any, no cost on non-rim reads)
      keepPT = RubberContact::PeakTerms();
      keepOP = RubberContact::OnePeak();
      const bool otKept = !RubberContact::OwnTerms().empty();
      if (otKept)
         keepOT = RubberContact::OwnTerms();
      RubberContact::PeakSink *const keepPS = RubberContact::PeakSinkNow();   // (brief_wo2: a caller's peak sink kept as its lists are: this probe writes the thread's)
      RubberContact::PeakSinkNow() = nullptr;
      const RubberContact::TubeProbe r = FeatureProbeOf(CoreSurf::TheWorld().objs[m_coreObj], bs, c, m_set.edgeRadiusMm * 1e-3, it, FinderObjIndex(), nullptr, false);
      RubberContact::PeakSinkNow() = keepPS;
      RubberContact::PeakTerms() = keepPT;
      RubberContact::OnePeak() = keepOP;
      if (otKept)
         RubberContact::OwnTerms() = keepOT;
      else
         RubberContact::OwnTerms().clear();   // (none kept: the probe's own, if any, dropped; a size reset)
      return r;
   }
   if (m_surface != nullptr)   // a mesh host with no feature object: a load fault (FinderBuild), not read
      return RubberContact::TubeProbe();
   if (const CoreSurf::Object *const o = RubberTable())   // build 2: its shape table's read over its list (as a mesh's above: the level form's outputs kept)
   {
      thread_local std::vector<RubberContact::PeakTerm> keepPT;
      thread_local RubberContact::PeakTerm keepOP;
      thread_local std::vector<RubberContact::OwnTerm> keepOT;
      keepPT = RubberContact::PeakTerms();
      keepOP = RubberContact::OnePeak();
      const bool otKept = !RubberContact::OwnTerms().empty();
      if (otKept)
         keepOT = RubberContact::OwnTerms();
      RubberContact::V3 c0;
      double room = 0.0;
      const std::vector<int> &list = RubberFeatsFor(*o, it, c, bs.R + m_radiusSI, c0, room);
      RubberContact::PeakSink *const keepPS = RubberContact::PeakSinkNow();   // (brief_wo2: as above)
      RubberContact::PeakSinkNow() = nullptr;
      const RubberContact::TubeProbe r = FeatureProbe(*o, bs, c, 0.0, &list, c0, room, nullptr, false);
      RubberContact::PeakSinkNow() = keepPS;
      RubberContact::PeakTerms() = keepPT;
      RubberContact::OnePeak() = keepOP;
      if (otKept)
         RubberContact::OwnTerms() = keepOT;
      else
         RubberContact::OwnTerms().clear();
      return r;
   }
   if (!CordModel())   // a static rubber with no shape table (fewer than two distinct points, or the finder off): no surface read
      return RubberContact::TubeProbe();
   return RubberContact::ProbeTube(bs, m_ptsSI.data(), (int)m_ptsSI.size(), m_radiusSI, c, &m_tubePre);   // a cord band: the whole tube (its own model, P7)
}

void ContactSurfaceHost::PushPieces(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, std::vector<RubberContact::TubeProbe> &out) const
{
   if (m_surface != nullptr && FeatOn(m_coreObj))   // a static mesh: each feature's distance over the ball's list (complete for bs.R at c, else the object's tree)
   {
      RubberContact::V3 c0;
      double r = 0.0;
      const std::vector<int> *const list = FeatListOf(it, FinderObjIndex(), &c0, &r);
      CoreSurf::FeaturePieces(CoreSurf::TheWorld().objs[m_coreObj], bs, c, list, c0, r, out);
      return;
   }
   if (m_surface != nullptr)   // a mesh host with no feature object: a load fault (FinderBuild), not read
   {
      out.clear();
      return;
   }
   if (const CoreSurf::Object *const o = RubberTable())   // a rubber's or wire's shape table: each feature's distance over its list
   {
      RubberContact::V3 c0;
      double room = 0.0;
      const std::vector<int> &list = RubberFeatsFor(*o, it, c, bs.R + m_radiusSI, c0, room);
      CoreSurf::FeaturePieces(*o, bs, c, &list, c0, room, out);
      return;
   }
   out.assign(1, Probe(bs, it, c));   // (no table: Probe, a cord band's whole tube, else no read)
}

RubberContact::TubeProbe ContactSurfaceHost::ProbePatch(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const
{
   if (!PatchCheckOn())
      return ProbeList(bs, it, c, nullptr, false);
   thread_local std::vector<RubberContact::TubeProbe> list;   // check mode (VPX_PATCH_CHECK=1): the patch list beside today's answer, which is returned unchanged
   const RubberContact::TubeProbe pr = ProbeList(bs, it, c, &list, false);
   PatchCompare(Name(), pr, list);
   return pr;
}

RubberContact::TubeProbe ContactSurfaceHost::ProbePatches(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, std::vector<RubberContact::TubeProbe> &out, const bool startPressed) const
{
   RubberContact::PatchPieces().Clear();   // (patch_friction: a path that writes no pieces leaves the list short of out; the caller checks)
   return ProbeList(bs, it, c, &out, startPressed);
}

RubberContact::TubeProbe ContactSurfaceHost::ProbeList(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, std::vector<RubberContact::TubeProbe> *out, const bool startPressed) const
{
   RubberContact::EpProbeLap(RubberContact::kEpNear);   // (VPX_EVAL_PROF: the near lookup)
   CheckProfScope checkProf(1);   // P3a profile (diagnostics only)
   const bool finderCheck = m_surface != nullptr && g_finderDepth == 0 && FinderCheckOn();   // check mode (as Probe; the Probe inside is not checked again)
   if (m_surface != nullptr)
      FinderInside(it, c);   // shared_finder P2a: the inside check of the ball's query volume (re-query counted; nothing reads the query yet)
   if (finderCheck)
      FinderCheck(it, c, bs.R, 1);
   const FinderGuard finderGuard(finderCheck);
   if (m_surface != nullptr && FeatOn(m_coreObj))   // static features piece 4: the read by features
      return FeatureProbeOf(CoreSurf::TheWorld().objs[m_coreObj], bs, c, m_set.edgeRadiusMm * 1e-3, it, FinderObjIndex(), out, startPressed);
   if (m_surface != nullptr)   // a mesh host with no feature object: a load fault (FinderBuild), not read
   {
      if (out != nullptr)
         out->clear();
      return RubberContact::TubeProbe();
   }
   RubberContact::EpProbeLap(RubberContact::kEpTube);   // (VPX_EVAL_PROF: a tube's probe)
   if (RubberContact::EpHook().in)
      RubberContact::EpHook().tube++;
   if (const CoreSurf::Object *const o = RubberTable())   // build 2: its shape table's full read over its list (FeatureProbe, the meshes' read)
   {
      RubberContact::V3 c0;
      double room = 0.0;
      const std::vector<int> &list = RubberFeatsFor(*o, it, c, bs.R + m_radiusSI, c0, room);
      return FeatureProbe(*o, bs, c, 0.0, &list, c0, room, out, startPressed);
   }
   if (!CordModel())   // a static rubber with no shape table (as Probe): none
   {
      if (out != nullptr)
         out->clear();
      return RubberContact::TubeProbe();
   }
   return RubberContact::BarsTube(bs, m_ptsSI.data(), (int)m_ptsSI.size(), m_radiusSI, c, m_tubePre, out);   // a cord band: the whole tube (its own model, P7)
}

// step pieces (runs/2026-11-22-ringcap design 2.3-2.7): the step-start lookup's entries for the shared step rule (GroupStep ChooseStep takes each as an object).
// Pieces: the faces of the ball's list (it.Faces(c), the finder's cull) joined through shared edges (nb) unless the edge is an inside corner toward c (cut B's test, BarsTriangles,
// on the fold sides built at load; fold 2, unknown, counts as inside: more pieces, never a miss); a tube's segments of its list joined at a joint unless c is on the side the line
// bends toward ((c - joint) . dn > 0, TubePre; a bend with no horizontal direction, dnOk false, counts as inside; a straight joint joins, as a flat edge). Each piece's nearest point
// by the probe's own measurement (the ball's table), a face skipped when its box cannot beat the piece's best so far. Not entries: the piece the probe's answer comes from (seg)
// and a pressed piece (in the answer's patches). Then the ridges as entries (a static mesh: rs): a pass about to let go (its depth, its
// normal turned: the depth falls at v . n) and an unpressed shared edge between two pressed patches (its gap from R). A cord band moves with its cord: none.
// touchable_faces (a static mesh, runs/2026-11-23-touch-pieces/design_D.md, rule D2 runs/2026-11-23-touch-d2/brief.md): the list's faces in flat groups (joined through flat
// shared edges only, fold 0: a chain never leaves the plane, so never goes round a corner); each group one entry at its nearest point as a piece above, except the group of a
// pressed face (the probe's patches), of a face sharing an uncut edge with a pressed face (cut B's test as above) and of the probe's own
// face (seg: its answer covers it). Tubes and ridges as above.
void ContactSurfaceHost::StepPieces(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, const int seg, const RubberContact::RidgeStart &rs,
                                    std::vector<RubberContact::StepPiece> &out) const
{
   using RubberContact::V3;
   out.clear();
   if (CordModel())
      return;
   if (m_surface != nullptr && FeatOn(m_coreObj))   // static features piece 4: the entries from the features (no flood over faces)
   {
      const std::vector<int> *const list = FeatListOf(it, FinderObjIndex());
      FeatureStepPieces(CoreSurf::TheWorld().objs[m_coreObj], bs.R, c, seg, rs, list, list != nullptr ? static_cast<const FinderBallQ *>(it.finderQ) : nullptr, out);   // (a list: from that query)
      if (FinderCheckOn() && !RubberContact::g_entriesEndAll)   // (piece S2 counts, diagnostics: a fixed mesh's step-start builds and those over the whole shape, no list)
      {
         CoreSurf::g_startBuilds[0]++;
         CoreSurf::g_startWhole[0] += list == nullptr ? 1 : 0;
      }
      return;
   }
   if (m_surface != nullptr)   // a mesh host with no feature object: a load fault (FinderBuild), not read
      return;
   if (const CoreSurf::Object *const o = RubberTable())   // build 2: the entries from its shape table's features over its list (FeatureStepPieces; no region test)
   {
      RubberContact::V3 c0;
      double room = 0.0;
      FeatureStepPieces(*o, bs.R, c, seg, rs, &RubberFeatsFor(*o, it, c, bs.R + m_radiusSI, c0, room), nullptr, out);
   }
}


// ---- Engine-stepped contact ----
//
// A ball hitting a static rubber (a post ring, a wall rubber) used to be solved to the end inside the one Collide() call: 900 - 1500 substeps of 5 us
// (400 - 600 us, half a physics cycle, for every hit; two balls in the same cycle would not fit). Now the ball is engaged: every physics cycle RingAdvance()
// advances the same force model by that cycle's substeps (about 80 us), and the ball is handed back to the engine when it is clear of every rubber and moving away.
// Only the rubber's own contact force and torque act in the substeps; gravity, the playfield and every other object are left to the engine (as for a band).
// Every force-model rubber within reach of the ball is part of the contact, each with its own parameters and shear state, so a ball between two rubbers feels both.

bool HitRubberContactHolds(const HitBall *ball);

// A ball the pair model can take part in: every ball except one held by a kicker (a state of its own, until the kicker is redesigned); the bat and the band are stepped
// with the island, so their balls are members like any other.
bool PairEligible(const HitBall *x)
{
   return !x->m_d.m_lockedInKicker;
}

bool ContactSurfaceHost::ContactPairModel(const HitBall *a, const BallS &b)
{
   if (!ContactSystem::Unified() || !PairEligible(a))   // (on the unified engine a ball pair is the contact system's, never the stock collision's)
      return false;
   const HitBall *hb = nullptr;
   for (const auto *const ball : g_pplayer->m_vball)
      if (&ball->m_hitBall.m_d == &b)
         hb = &ball->m_hitBall;
   // the contact system owns every pair (two free balls too)
   return hb != nullptr && PairEligible(hb);
}

bool HitRubberContactPairModel(const HitBall *a, const BallS &b)
{
   return ContactSurfaceHost::ContactPairModel(a, b);
}

// ---- A band's mover: the contact system steps the cord with its balls; once per cycle the cord steps alone if no ball did, and finishes up ----

bool BandMover::AddToList() const
{
   return m_owner->m_set.band;
}

void BandMover::PreUpdateDisplacements(const float dtime)
{
   m_owner->BandAdvance(dtime);
}

bool HitRubberContactHolds(const HitBall *ball)
{
   return ContactSystem::Holds(ball);
}

void HitRubberContactRelease(HitBall *ball, const char *why)
{
   ContactSystem::Release(ball, why);
}

void HitRubberBandBallDeleted(HitBall *ball)
{
   while (ball->m_bandOwner != nullptr)   // (each band that holds it; the next one becomes the owner)
   {
      ContactSurfaceHost *const owner = ball->m_bandOwner;
      owner->BandRelease(ball, "ball deleted");
      if (ball->m_bandOwner == owner)
         break;   // (not in its list: nothing more to let go)
   }
   ContactSystem::Remove(ball);
}

bool ContactSurfaceHost::BandWants(const HitBall *ball) const
{
   return m_set.band && ball->m_bandOwner == nullptr;   // a contact (the playfield's, above all) is handed over to the band. No cooling down and no giving way to a flipper: there is no stock collision to leave the ball to
}

bool ContactSurfaceHost::BandEngage(HitBall *const pb)
{
   if (!BandWants(pb))
      return false;
   CordEnsure();
   // the group step takes it from here: the cord finds the ball itself
   if (!ContactSystem::EngageBand(this, pb))
      return false;
   BandBall e;
   e.ball = pb;
   e.vin = pb->m_own.set ? RubberContact::V3(pb->m_own.v[0], pb->m_own.v[1], pb->m_own.v[2]) : RubberContact::V3((double)pb->m_d.m_vel.x * VS, (double)pb->m_d.m_vel.y * VS, (double)pb->m_d.m_vel.z * VS);   // (the owned velocity: to-do 1.51)
   m_engaged.push_back(e);
   pb->m_bandOwner = this;
   return true;
}

void ContactSurfaceHost::BandRelease(HitBall *const ball, const char *why)
{
   size_t i = 0;
   while (i < m_engaged.size() && m_engaged[i].ball != ball)
      i++;
   if (i == m_engaged.size())
      return;
   const BandBall e = m_engaged[i];
   const Vertex3Ds &vel = ball->m_d.m_vel;
   const double speedOut = std::hypot(std::hypot(vel.x, vel.y), vel.z) * VS;
   PLOGI << "Band " << m_name << ": released ball (" << why << ") at t=" << g_pplayer->m_time_msec << " ms, speed in " << e.vin.Length() << " m/s, out " << speedOut << " m/s, vel out ("
         << vel.x * VS << ", " << vel.y * VS << ", " << vel.z * VS << ") m/s, balls left on the band " << m_engaged.size() - 1;
   if (ball->m_contact != nullptr)   // a ball can be held by several bands; another one that holds it becomes its first (band, the owner)
   {
      BallContact &bc = *ball->m_contact;
      bc.bandsMore.erase(std::remove(bc.bandsMore.begin(), bc.bandsMore.end(), this), bc.bandsMore.end());
      if (bc.band == this)
      {
         bc.band = bc.bandsMore.empty() ? nullptr : bc.bandsMore.front();
         if (!bc.bandsMore.empty())
            bc.bandsMore.erase(bc.bandsMore.begin());
      }
      ball->m_bandOwner = bc.band;
   }
   else
      ball->m_bandOwner = nullptr;
   m_engaged.erase(m_engaged.begin() + (long)i);
   m_info.hitTimeMs = (int)g_pplayer->m_time_msec;
   m_info.speedIn = (float)e.vin.Length();
   m_info.speedOut = (float)speedOut;
}

void ContactSurfaceHost::BandReleaseAll(const char *why)
{
   while (!m_engaged.empty())
      BandRelease(m_engaged.back().ball, why);
}

void ContactSurfaceHost::BandAdvance(const float dtime)
{
   CordEnsure();
   if (!CordOn())
      return;
   if (!m_cordStepped)
      ContactSystem::StepCordAlone(this);   // (for the seconds the contact system's Step stored)
   m_cordStepped = false;
   CordFinish(dtime);
}

// ---- The cord in the group step (docs/unified-physics/GroupStepDesign.txt 8, 11) ----
void ContactSurfaceHost::CordEnsure()
{
   if (m_cord != nullptr || !m_set.band || m_bandPosts.size() < 2)
      return;
   // the fixed-height cord (cordfixed.h): no copy of the rubber's values
   {
      using V3 = GroupStep::V3;
      auto cf = std::make_shared<CordBand>();
      cf->fixed = std::make_unique<CordFixed::Part>();
      CordFixed::Part &p = *cf->fixed;
      const double rc = m_set.bandSectionMm > 0.0 ? 0.5e-3 * m_set.bandSectionMm : m_radiusSI, rcDelta = rc - m_radiusSI;
      p.rc = rc;
      p.EA = m_set.eMpa * 1e6 * M_PI * rc * rc;
      p.rc = rc;
      FixedCordValues(p, m_set);
      double zc = 0.0;
      for (const Vertex3Ds &v : m_pts)
         zc += v.z;
      zc = m_pts.empty() ? 0.0 : zc / (double)m_pts.size() * U;
      p.zc = zc;
      // the posts, in the loop's order, anticlockwise: a span each, end points in the notches at the cord's height
      const int np = (int)m_bandPosts.size();
      double area = 0.0;
      for (int i = 0; i < np; i++)
         area += m_bandPosts[i].x * m_bandPosts[(i + 1) % np].y - m_bandPosts[(i + 1) % np].x * m_bandPosts[i].y;
      p.circles.clear();
      for (int i = 0; i < np; i++)
      {
         const BandPost &bp = m_bandPosts[area < 0.0 ? np - 1 - i : i];
         CordFixed::Part::Circle q;
         q.x = bp.x * U;
         q.y = bp.y * U;
         q.r = bp.r * U + rcDelta;
         for (const auto &e : p.circles)
            q.twin = q.twin || (std::fabs(e.x - q.x) < 1e-6 && std::fabs(e.y - q.y) < 1e-6);   // a post the loop passes twice is one post
         p.circles.push_back(q);
      }
      // the stretch at rest: the ring on the loop (tangents and arcs), or the percentage
      struct Tan { V3 a, b; };
      std::vector<Tan> tans(np);
      double loop = 0.0, prevAng = 0.0, firstAng = 0.0;
      std::vector<double> ang(np);
      for (int i = 0; i < np; i++)
      {
         const auto &a = p.circles[i], &b = p.circles[(i + 1) % np];
         const double dx = b.x - a.x, dy = b.y - a.y, L = std::hypot(dx, dy), sn = (a.r - b.r) / L, cs = std::sqrt(std::max(1.0 - sn * sn, 0.0)), tx = dx / L, ty = dy / L;
         const double nx = ty * cs + tx * sn, ny = -tx * cs + ty * sn;   // the outside is on the right of the travel
         tans[i].a = V3(a.x + nx * a.r, a.y + ny * a.r, zc);
         tans[i].b = V3(b.x + nx * b.r, b.y + ny * b.r, zc);
         loop += (tans[i].b - tans[i].a).Length();
         ang[i] = std::atan2(tans[i].b.y - tans[i].a.y, tans[i].b.x - tans[i].a.x);
      }
      (void)prevAng;
      (void)firstAng;
      for (int i = 0; i < np; i++)
      {
         double turn = ang[i] - ang[(i + np - 1) % np];
         while (turn < 0.0)
            turn += 2.0 * M_PI;
         while (turn >= 2.0 * M_PI)
            turn -= 2.0 * M_PI;
         loop += p.circles[i].r * turn;
      }
      const double ringIn = CordRing(loop, rc, p.EA);
      double stretch = loop / (M_PI * (ringIn * 25.4e-3 + 2.0 * rc)) - 1.0;
      if (stretch <= 0.0)
      {
         PLOGW << "Band " << m_name << ": a " << ringIn << " in ring is longer than the loop on its posts (" << loop * 1e3 << " mm): no stretch";
         stretch = 0.001;
      }
      p.T0 = p.EA * stretch;
      for (int i = 0; i < np; i++)
      {
         CordFixed::Span sp;
         sp.Set(tans[i].a, tans[i].b, stretch, p.EA);
         p.span.push_back(sp);
      }
      const auto LawOf = [&](GroupStep::Item &it, const double reff) {
         const RubberContact::RubberParams rp = p.ringRp;
         const double Estar = rp.eMpa * 1e6 / (1.0 - rp.nu * rp.nu);
         it.reff = reff;
         it.kH = 4.0 / 3.0 * Estar * std::sqrt(reff);
         it.hL = 2.0 * rc;
         it.cL = it.hL > 0.0 ? it.kH * rp.betaLayer * reff * std::sqrt(reff) : 0.0;
      };
      // the posts behind the band (band_stops, as below): each goes on the span it stands behind, by its nearest line; an Item for the ball
      std::vector<std::shared_ptr<CordFixed::StopBody>> stopBodies;
      {
         const std::string &rest = m_set.bandStops;
         size_t pos = 0;
         while (pos < rest.size())
         {
            size_t bar = rest.find('|', pos);
            if (bar == std::string::npos)
               bar = rest.size();
            const std::string item = rest.substr(pos, bar - pos);
            double a = 0, b = 0, cc = 0, x = 0, y = 0, r = 0;
            bool have = false;
            if (sscanf(item.c_str(), " %lf , %lf , %lf", &a, &b, &cc) == 3 && cc > 0.0)
            {
               x = a;
               y = b;
               r = cc;
               have = true;
            }
            else if (!Trim(item).empty() && m_stopResolver)
            {
               std::string nm = Trim(item);
               bool hasR = false;
               double rIn = 0.0;
               const size_t comma = nm.find(',');
               if (comma != std::string::npos)
               {
                  hasR = sscanf(nm.c_str() + comma + 1, " %lf", &rIn) == 1;
                  nm = Trim(nm.substr(0, comma));
               }
               have = m_stopResolver(nm, hasR, rIn, x, y, r) && r > 0.0;   // (false for a part with Collidable off: it stops nothing)
            }
            if (have)
            {
               CordFixed::Part::Circle q;
               q.x = x * U;
               q.y = y * U;
               q.r = r * U + rc;
               p.circles.push_back(q);
               auto body = std::make_shared<CordFixed::StopBody>();
               body->c0 = V3(q.x, q.y, zc);
               body->rCore = r * U;
               stopBodies.push_back(body);
               int best = -1;
               double bestD = 0.03, bestX = 0.0;
               for (int j = 0; j < np; j++)
               {
                  const CordFixed::Span &sp = p.span[j];
                  const V3 w0 = body->c0 - sp.A;
                  const double st = w0.Dot(sp.t), dl = std::fabs(w0.Dot(sp.yh)) - q.r;
                  if (st > 0.0 && st < sp.len && dl < bestD)
                  {
                     bestD = dl;
                     best = j;
                     bestX = st;
                  }
               }
               if (best >= 0)
               {
                  CordFixed::Obstacle ob;
                  ob.body = body.get();
                  ob.x = bestX;
                  LawOf(ob.law, rc / std::sqrt(2.0));
                  {
                     CordFixed::Span &sb = p.span[best];
                     double g0;
                     V3 mv0;
                     body->Gap(sb.A + sb.t * bestX, rc, g0, mv0);
                     if (g0 < 0.0)   // the post is in the cord's straight line: the cord lies bent round it at rest
                     {
                        ob.bend = (mv0.Dot(sb.yh) >= 0.0 ? -g0 : g0);
                        sb.bent = true;
                        sb.bendMost = std::max(sb.bendMost, -g0);
                     }
                  }
                  p.span[best].ob.push_back(ob);
               }
            }
            pos = bar + 1;
         }
      }
      p.stopBodies = stopBodies;
      // the plate, as the sling's own setup measured it (SlingPlace); seated on a hard stop (the part's rule, no soft stop)
      const int n = (int)m_pts.size() - 1;
      if (m_slingPlate != nullptr && m_plateGeomValid && m_slingSpan >= 0 && n >= 4)
      {
         const BandSpan &bs = m_bandSpans[m_slingSpan];
         const Vertex3Ds &A = m_pts[((bs.first % n) + n) % n], &B = m_pts[((bs.last % n) + n) % n];
         const V3 aw(A.x * U, A.y * U, zc), bw(B.x * U, B.y * U, zc);
         int best = 0;
         double bestE = 1e30;
         for (int j = 0; j < np; j++)
         {
            const double e1 = (p.span[j].A - aw).Length() + (p.span[j].B - bw).Length(), e2 = (p.span[j].A - bw).Length() + (p.span[j].B - aw).Length(), e = std::min(e1, e2);
            if (e < bestE)
            {
               bestE = e;
               best = j;
            }
         }
         CordFixed::Span &hs = p.span[best];
         const V3 e0 = aw + (bw - aw) * m_plateF0, e1 = aw + (bw - aw) * m_plateF1, nv(m_slingNx, m_slingNy, 0.0);
         p.pl.on = true;
         p.pl.span = best;
         p.pl.x0 = std::min((e0 - hs.A).Dot(hs.t), (e1 - hs.A).Dot(hs.t));
         p.pl.x1 = std::max((e0 - hs.A).Dot(hs.t), (e1 - hs.A).Dot(hs.t));
         p.pl.sgn = hs.yh.Dot(nv) >= 0.0 ? 1.0 : -1.0;
         p.pl.originN = m_plateOriginN - rcDelta;   // measured from the table's own centreline; the span is the cord's, moved out by the real section with the plate where it is
         p.pl.a = m_plateA;
         p.pl.h = m_plateH;
         p.pl.rest = m_plateRest;
         LawOf(p.pl.law, rc / std::sqrt(2.0));
         for (const double xs : { p.pl.x0, p.pl.x1 })
         {
            CordFixed::Obstacle ob;
            ob.body = nullptr;
            ob.x = xs;
            LawOf(ob.law, rc / std::sqrt(2.0));
            hs.ob.push_back(ob);
         }
         p.sl = m_set.sling;
         p.SetupPlate();
         p.driver.SetDelay(m_set.sling.coilDelayMs * 1e-3);
         p.swGapM = m_set.sling.switchGapMm * 1e-3;
         p.geo.hasPlate = true;
      }
      p.switchGapM = m_set.sling.switchGapMm * 1e-3;
      for (const BandSwitch &sw : m_switches)
         if (sw.span >= 0 && sw.span < (int)m_bandSpans.size() && p.geo.nSwitches < CordFixed::Part::kMaxSwitches && n >= 4)
         {
            const BandSpan &sp = m_bandSpans[sw.span];
            const Vertex3Ds &A = m_pts[((sp.first % n) + n) % n], &B = m_pts[((sp.last % n) + n) % n];
            CordFixed::Part::SwitchSpec &ss = p.geo.sw[p.geo.nSwitches++];
            ss.x = (A.x + (B.x - A.x) * sw.f) * U;
            ss.y = (A.y + (B.y - A.y) * sw.f) * U;
            ss.bx = sw.bx;
            ss.by = sw.by;
            ss.coil = sw.coil;
         }
      p.SetNShapes();
      p.Setup(0);
      p.SetupRest();
      PLOGI << "Band " << m_name << ": values at load: stretch alpha " << p.stretchLaw.alpha << " s/m, twist scale " << p.twistScale << ", twist loss " << (p.twistLoss ? 1 : 0) << ", mu " << p.mu << ", tan delta " << p.tanD << ", roll smooth " << ContactSettings::Get().rollSmoothRadS << " rad/s, section " << 2e3 * rc << " mm" << (m_set.bandSectionMm > 0.0 ? " (band_section_mm)" : " (the rubber's thickness)") << ", ring " << ringIn << " in" << (m_set.bandRingIn > 0.0 ? " (band_ring_in)" : " (automatic)") << ", tension " << p.T0 << " N";
      for (int j = 0; j < np; j++)
         if (p.span[j].bent)
            PLOGI << "Band " << m_name << ": a stop holds span " << j << " " << p.span[j].bendMost * 1e3 << " mm off its straight line at rest: the cord's centre lifts " << p.span[j].restLift * 1e3 << " mm, the rest is squash; tension " << p.span[j].restT << " N, " << p.T0 << " N straight";
      if (p.bandPath)
      {
         for (int j = 0; j < np && j < (int)p.spP.size(); j++)
            PLOGI << "Band " << m_name << ": band_path span " << j << ": frame y = " << p.spP[j].sj << " yh, " << p.spP[j].s.nsol << " other solids" << (p.spP[j].s.plate ? ", the plate" : "") << ", corner margin " << (p.spP[j].s.cm ? 1 : 0) << ", rest length " << (p.span[j].k > 0.0 ? (p.span[j].l0 + p.span[j].restT / p.span[j].k) * 1e3 : 0.0) << " mm, tension " << p.span[j].restT << " N";
         if (p.pathSolFull > 0 || p.pathPlateFlip)
            PLOGW << "Band " << m_name << ": band_path set-up fault: " << p.pathSolFull << " solids left out (more than " << bandpd::MAXSOL << " in a span's range)" << (p.pathPlateFlip ? ", the plate pushes toward the posts' side" : "");
      }
      m_cord = cf;
      m_cordFired = 0;
      for (int j = 0; j < np; j++)
         PLOGI << "Band " << m_name << ": span " << j << " from (" << p.span[j].A.x / U << ", " << p.span[j].A.y / U << ") to (" << p.span[j].B.x / U << ", " << p.span[j].B.y / U << ") U";
      PLOGI << "Band " << m_name << ": fixed-height cord, " << np << " posts, " << stopBodies.size() << " stops, " << (p.pl.on ? "plate, " : "") << p.geo.nSwitches << " switches, cord " << 2e3 * rc << " mm at " << zc * 1e3
            << " mm, E " << m_set.eMpa << " MPa, EA " << p.EA << " N, tan delta " << p.tanD << ", loop " << loop * 1e3 << " mm, stretch " << stretch * 100.0 << " %, tension " << p.T0 << " N"
            << (p.pl.on ? ", plate edges " : "") << (p.pl.on ? std::to_string(p.pl.x0 * 1e3) + " - " + std::to_string(p.pl.x1 * 1e3) + " mm of " + std::to_string(p.span[p.pl.span].len * 1e3) + " mm, originN " + std::to_string(p.pl.originN * 1e3) + " a " + std::to_string(p.pl.a * 1e3) + " h " + std::to_string(p.pl.h * 1e3) + " rest " + std::to_string(p.pl.rest * 57.29578) + " deg, " + std::to_string(p.sl.mech.vSupply) + " V" : "");
   }
}

// The ring on this loop: band_ring_in, or the standard size (3/4 in, then 1 in and up in 1/4 in steps) whose tension on the loop is nearest the middle of 35 - 60 N, among the sizes within that range.
// None within it: the size whose tension is nearest to the range, and the log says so. Tension = EA (loop / ring's centreline - 1), the cord's own law; the ring's centreline is pi (inner diameter + section).
double ContactSurfaceHost::CordRing(const double loopM, const double rcM, const double EA) const
{
   if (m_set.bandRingIn > 0.0)
      return m_set.bandRingIn;
   constexpr double kLow = 35.0, kHigh = 60.0, kMid = 0.5 * (kLow + kHigh), kLargest = 20.0;   // N, N, N, in (the largest band_ring_in takes)
   const auto TensionOf = [&](const double in) { return EA * (loopM / (M_PI * (in * 25.4e-3 + 2.0 * rcM)) - 1.0); };
   double best = 0.0, bestOff = 1e30, nearest = 0.0, nearestOff = 1e30;
   for (double in = 0.75; in <= kLargest; in = in < 1.0 ? 1.0 : in + 0.25)
   {
      const double T = TensionOf(in), off = T < kLow ? kLow - T : T > kHigh ? T - kHigh : 0.0;
      if (off == 0.0 && std::fabs(T - kMid) < bestOff)
      {
         best = in;
         bestOff = std::fabs(T - kMid);
      }
      if (off < nearestOff)
      {
         nearest = in;
         nearestOff = off;
      }
   }
   if (best > 0.0)
      return best;
   PLOGW << "Band " << m_name << ": no standard ring gives a tension within " << kLow << " - " << kHigh << " N on this loop (" << loopM * 1e3 << " mm, section " << 2e3 * rcM << " mm): taking the nearest, " << nearest << " in, " << TensionOf(nearest) << " N";
   return nearest;
}

void ContactSurfaceHost::CordBegin()
{
   CordFixed::Part &p = *m_cord->fixed;
   if (!m_slingEnabled)
      p.driver.Cancel();
   if (p.geo.hasPlate)
   {
      if (m_slingEnabled && m_slingTriggerReq)
         p.driver.Trigger();
      m_slingTriggerReq = false;
   }
   if (m_slingEnabled)
      p.CycleBegin();
}

void ContactSurfaceHost::CordFinish(const float /*dtime*/)
{
   for (const auto &h : m_cord->hits)   // the script's Hit event, as Collide fires it for a stock hit
      if (m_obj && m_fe && h.second >= m_threshold)
      {
         m_obj->m_currentHitThreshold = h.second;
         FireHitEvent(h.first);
      }
   for (const auto &h : m_cord->hits)   // BandHit at the ball's first touch of the cord since the band took it (the physical hit; a ball taken by its query that never touches fires none)
      for (BandBall &e : m_engaged)
         if (e.ball == h.first && !e.touched)
         {
            e.touched = true;
            m_info.hitTimeMs = (int)g_pplayer->m_time_msec;
            m_info.speedIn = (float)e.vin.Length();
            PLOGI << "Band " << m_name << ": BandHit at first touch, t=" << g_pplayer->m_time_msec << " ms, speed in " << m_info.speedIn << " m/s";   // (one line per hit, as the release line)
            if (const BallContact *const bc = h.first->m_contact; bc != nullptr && !bc->bandsMore.empty())   // held by two cords at once: has the other touched it too (diagnostics: second-band takes that are real)
            {
               bool both = false;
               for (ContactSurfaceHost *const o : bc->bandsMore)
                  for (const ContactSurfaceHost *const b : { (const ContactSurfaceHost *)bc->band, (const ContactSurfaceHost *)o })
                     if (b != nullptr && b != this)
                        for (const BandBall &x : b->m_engaged)
                           both = both || (x.ball == h.first && x.touched);
               PLOGI << "Band " << m_name << ": touch while held by " << 1 + bc->bandsMore.size() << " cords, the other touched too: " << (both ? "yes" : "no");
            }
            if (m_editable != nullptr)
               static_cast<Rubber *>(m_editable)->FireVoidEventParm(DISPID_RubberEvents_BandHit, m_info.peakMm);   // after the step, as the Hit event above
         }
   m_cord->hits.clear();
   CordFixed::Part &p = *m_cord->fixed;
   std::vector<std::pair<int, bool>> changes;
   const int ns = std::min((int)m_switches.size(), p.geo.nSwitches);
   bool anyClosed = false;
   for (int i = 0; i < ns; i++)
   {
      BandSwitch &sw = m_switches[i];
      sw.dispM = m_cord->attached ? p.SwitchPush(i) : 0.0;
      const bool closed = p.SwitchIsClosed(i);
      if (closed != sw.closed)
         changes.emplace_back(i, closed);
      sw.closed = closed;
      anyClosed = anyClosed || (closed && sw.coil);
   }
   if (m_editable != nullptr)
      for (const auto &c : changes)
         static_cast<Rubber *>(m_editable)->FireVoidEventParm(c.second ? DISPID_RubberEvents_SwitchClosed : DISPID_RubberEvents_SwitchOpened, c.first);
   if (m_slingPlate != nullptr && p.geo.hasPlate)
   {
      m_plate.st.phi = p.phi;
      m_plate.st.omega = p.omega;
      m_slingAnyClosed = anyClosed;
      if (p.driver.fired != m_cordFired)
      {
         m_cordFired = p.driver.fired;
         m_slingInfo.fireTimeMs = (int)g_pplayer->m_time_msec;
         static_cast<Rubber *>(m_editable)->FireGroupEvent(DISPID_RubberEvents_SlingFire);
      }
      SlingFinish();
   }
   else if (!m_switches.empty())
      SwitchesFinish();
}

void ContactSurfaceHost::CordSolveFailed(const char *why)
{
   PLOGW << "Band " << m_name << ": " << why;
   if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
      g_pplayer->m_liveUI->PushNotification("Band " + m_name + ": " + why, 5000);
   m_cord->attached = false;
   m_cord->slots.clear();
   BandReleaseAll("solve failed");
}

// The mesh animation: where the rendered tube goes when the band is deflected: the cord's own path, at its own height (the ring of the mesh centred at c shifts and turns).
bool ContactSurfaceHost::BandFixedActive() const { return m_cord != nullptr && m_cord->fixed->DrawActive(); }
void ContactSurfaceHost::BandFixedDrawPrepare() const
{
   if (m_cord != nullptr)
      m_cord->fixed->DrawPrepare();
}
bool ContactSurfaceHost::BandDeformAt(const Vertex3Ds &c, Vertex3Ds &shift, float rot[9]) const
{
   double sx, sy, ca, sa;
   if (m_cord == nullptr || !m_cord->fixed->DrawAt((double)c.x * U, (double)c.y * U, sx, sy, ca, sa))
      return false;
   shift = Vertex3Ds((float)(sx / U), (float)(sy / U), 0.f);
   rot[0] = (float)ca; rot[1] = (float)-sa; rot[2] = 0.f;
   rot[3] = (float)sa; rot[4] = (float)ca; rot[5] = 0.f;
   rot[6] = 0.f; rot[7] = 0.f; rot[8] = 1.f;
   return true;
}

void ContactSurfaceHost::DrawUI(std::function<Vertex2D(Vertex3Ds)> project, ImDrawList *drawList, bool fill) const
{
   if (!m_enabled)
      return;
   const ImU32 lCol = ImGui::GetColorU32(ImGuiCol_PlotLines);
   for (size_t i = 0; i + 1 < m_pts.size(); i++)
   {
      const Vertex2D p0 = project(m_pts[i]);
      const Vertex2D p1 = project(m_pts[i + 1]);
      if (p0.x != FLT_MAX && p1.x != FLT_MAX)
         drawList->AddLine(ImVec2(p0.x, p0.y), ImVec2(p1.x, p1.y), lCol);
   }
}
void ContactSurfaceHost::FinderBuild(const bool atLoad)
{
   FinderIndex &g = g_finder;
   if (atLoad)   // the features are the one static mesh read: built whatever core_surfaces says
   {
      CoreSurf::g_meshCurves = ContactSettings::Get().meshCurves;   // (author shapes P1a: built and logged only, read by nothing)
      if (CoreSurf::g_on <= 0)
      {
         CoreSurf::g_on = 1;
         PLOGI << "core_surfaces = 0: the features are built (the one static mesh read)";
      }
   }
   if (atLoad && CoreSurf::g_on > 0)   // core piece 2 (runs/2026-12-05-core-p2): every static object's held surfaces, from today's faces and tubes as loaded (nothing in today's engine reads them)
   {
      std::vector<CoreSurf::Input> in;
      std::vector<ContactSurfaceHost *> inHost;   // static features piece 2: per input its host (the object index stored on it below)
      for (ContactHost *const o : ContactHost::Registry())
      {
         ContactSurfaceHost *const h = dynamic_cast<ContactSurfaceHost *>(o);
         if (h == nullptr)
            continue;
         h->m_coreObj = -1;
         h->m_tubeObj = -1;
         CoreSurf::Input x;
         x.name = h->Name();
         x.kind = h->MeshKind();
         if (h->m_surface != nullptr && !h->m_surface->tris.empty())
         {
            x.tris = &h->m_surface->tris;
            x.vid = &h->m_surface->vid;
            x.decl = h->m_decl;   // (P2c: a part's declared pieces: the Sys7 cup)
            for (const MeshHoles::DrawnHole &d : MeshHoles::Drawn())   // piece 2e: the round holes cut in this mesh, from the cutting part's declared size (meshholes.h DrawnHole::round)
               if (d.round && d.onTop && d.hostKind == x.kind && d.hostName == x.name)
               {
                  CoreSurf::Hole H;
                  H.name = d.name;
                  H.c = CoreSurf::V3(d.roundX * d.unit, d.roundY * d.unit, d.topZ * d.unit);
                  H.r = d.roundR * d.unit;
                  H.N = d.roundN;
                  H.R = H.r / std::cos(M_PI / H.N);
                  H.depth = d.thick * d.unit;
                  H.walls = d.walls;
                  x.holes.push_back(H);
               }
            for (const MeshHoles::DrawnHole &d : MeshHoles::Drawn())   // piece 5a: the grooves cut in this mesh, their true cylinder (meshholes.h DrawnHole::groove), SI
               if (d.groove && d.onTop && d.hostKind == x.kind && d.hostName == x.name)
               {
                  CoreSurf::GrooveFeat G;
                  G.name = d.name;
                  G.Rg = d.grooveR * d.unit;
                  G.top = d.topZ * d.unit;
                  G.a0 = CoreSurf::V3(d.grooveX * d.unit, d.grooveY * d.unit, (d.topZ + d.grooveZc) * d.unit);
                  const double L = d.grooveLen * d.unit, rise = d.grooveRise * d.unit, l = std::sqrt(L * L + rise * rise);
                  G.u = CoreSurf::V3(d.grooveDx * L / l, d.grooveDy * L / l, rise / l);
                  G.len = l;
                  G.up = CoreSurf::V3(d.grooveDx, d.grooveDy, 0.0);   // (the held range in plan, brief_5a2 decision 5)
                  G.Lg = L;
                  x.grooves.push_back(G);
               }
            // surface bundle B: each one-outline hole's round parts as declared (meshholes.h DrawnHole::curves; SI already), its top, wall bottom and walls
               for (const MeshHoles::DrawnHole &d : MeshHoles::Drawn())
                  if (d.onTop && d.hostKind == x.kind && d.hostName == x.name)
                  {
                     if (!d.loop.empty())   // brief_ring2 L1: a declared rim loop: the loop, its arcs' walls (RimIn inLoop: no top rim of their own)
                     {
                        CoreSurf::LoopIn li;
                        li.hole = d.name;
                        li.top = d.topZ * d.unit;
                        li.bottom = (d.topZ - d.thick) * d.unit;
                        li.walls = d.walls;
                        bool floored = false;
                        for (const MeshHoles::DrawnHole::LoopSeg &g : d.loop)
                        {
                           CoreSurf::LoopIn::Seg sg;
                           sg.kind = g.kind;
                           sg.x0 = g.x0;
                           sg.y0 = g.y0;
                           sg.x1 = g.x1;
                           sg.y1 = g.y1;
                           sg.cx = g.cx;
                           sg.cy = g.cy;
                           sg.r = g.r;
                           sg.a0 = g.a0;
                           sg.da = g.da;
                           sg.rPoly = g.rPoly;
                           sg.lx = g.lx;
                           sg.ly = g.ly;
                           sg.px = g.px;
                           sg.py = g.py;
                           sg.U1 = g.U1;
                           sg.L = g.L;
                           sg.w0 = g.w0;
                           sg.w1 = g.w1;
                           sg.dF = g.dF;
                           sg.ua = g.ua;
                           sg.floored = g.floored;
                           li.seg.push_back(sg);
                           floored = floored || (g.kind == 2 && g.floored);
                        }
                        if (!d.rim.empty())
                           for (const double v : d.rim[0])
                              li.poly.push_back(v * d.unit);
                        for (const MeshHoles::DrawnHole::LoopSeg &g : d.loop)
                           if (g.kind == 1)
                           {
                              CoreSurf::RimIn ri;
                              ri.hole = d.name;
                              ri.c = CoreSurf::V3(g.cx, g.cy, d.topZ * d.unit);
                              ri.r = g.r;
                              ri.rPoly = g.rPoly;
                              ri.a0 = g.da >= 0.0 ? g.a0 : g.a0 + g.da;   // (counter-clockwise)
                              ri.da = std::abs(g.da);
                              ri.bottom = li.bottom;
                              ri.walls = d.walls;
                              ri.inLoop = true;
                              ri.loopBottom = d.walls && !floored;
                              x.rims.push_back(ri);
                           }
                        x.loops.push_back(li);
                        continue;
                     }
                     for (const MeshHoles::DrawnHole::RimCurve &rc : d.curves)
                     {
                        CoreSurf::RimIn ri;
                        ri.hole = d.name;
                        ri.c = CoreSurf::V3(rc.cx, rc.cy, d.topZ * d.unit);
                        ri.r = rc.r;
                        ri.rPoly = rc.rPoly;
                        ri.a0 = rc.a0;
                        ri.da = rc.da;
                        ri.bottom = (d.topZ - d.thick) * d.unit;
                        ri.walls = d.walls;
                        ri.kind = rc.kind;   // (brief_ring2 K: 2 a chamfer's cone)
                        ri.ri = rc.ri;
                        ri.depth = rc.depth;
                        x.rims.push_back(ri);
                     }
                  }
         }
         else if (!h->m_ptsSI.empty())
         {
            x.pts = &h->m_ptsSI;
            x.tubeR = h->m_radiusSI;
            x.band = h->CordModel();
         }
         else
            continue;
         in.push_back(x);
         inHost.push_back(h);
      }
      for (const std::string &line : CoreSurf::BuildAll(in))
         PLOGI << line;
      // brief_ring2 L1 (known limit, lead 12-08): cuts into another's floor (a slot in the groove) keep their polygon rim: counted, one line per table
      {
         int below = 0;
         for (const MeshHoles::DrawnHole &d : MeshHoles::Drawn())
            below += !d.onTop && (!d.loop.empty() || !d.curves.empty()) ? 1 : 0;
         PLOGI << "Feature build: cuts into another's floor (a slot in the groove) whose declared rim is not read (their polygon kept): " << below;
      }
      {   // each mesh host's object (BuildAll keeps every mesh input and every tube that is not a cord band, in order) and its links
         int k = 0, unoriented = 0, tjDropped = 0, tjMixed = 0, runSplits = 0, merges = 0;
         long rgN = 0, rgV = 0, rgE = 0, rgC = 0, rgR = 0, rgShortE = 0, rgShortC = 0, cnN = 0, cnV = 0, cnE = 0, cnC = 0, cnR = 0;   // (P1c: cnX the cones' ends of them)
         long arN = 0, arV = 0, arE = 0, arC = 0, arR = 0, arShortE = 0, arShortC = 0, smN = 0, smV = 0, smE = 0, smC = 0, jnN[3] = {}, jnV = 0, jnE = 0, jnC = 0, jnShortE = 0, opN = 0, opShortE = 0, aoN = 0, aoShortE = 0;   // (P1k: open ends and joined rings apart from 'fewer') (P1e: shared rings by type) (P1d: arc ends apart (an open polyline: n - 1 edges); the middle lines)   // author shapes P1b: end rings, their ring vertices, what they took, rings short of their polygon
         for (size_t i = 0; i < in.size(); i++)
         {
            if (in[i].tris == nullptr && (in[i].pts == nullptr || in[i].band))
               continue;
            if (in[i].tris == nullptr && k < (int)CoreSurf::TheWorld().objs.size() && CoreSurf::TheWorld().objs[k].name == in[i].name)
               inHost[i]->m_tubeObj = k;   // (build 1: a rubber's shape table)
            if (in[i].tris != nullptr && k < (int)CoreSurf::TheWorld().objs.size() && CoreSurf::TheWorld().objs[k].name == in[i].name)
            {
               inHost[i]->m_coreObj = k;
               CoreSurf::TheWorld().objs[k].softCut = ContactSettings::Get().softCut && (inHost[i]->m_set.betaLayer == 0.0 || inHost[i]->LayerM() == 0.0);
               CoreSurf::TheWorld().objs[k].softSink = CoreSurf::TheWorld().objs[k].softCut && ContactSettings::Get().softSink;   // (soft_sink: where soft cut acts)
               // (soft_cut: meshes with no layer term, cL = kH beta_layer reff^1.5 = 0 when hL > 0 (a hard surface's beta_layer is 0); a layered rubber mesh keeps the level form)
               CoreSurf::BuildFeatLinks(CoreSurf::TheWorld().objs[k]);
               unoriented += CoreSurf::TheWorld().objs[k].feat.links.unoriented;
               for (const CoreSurf::RimIn &m : CoreSurf::TheWorld().objs[k].feat.rims)   // surface bundle B
                  PLOGI << "Feature build: object " << in[i].name << ": cut " << m.hole << " rim r " << m.r * 1e3 << " mm" << (m.kind == 2 ? " (chamfer cone)" : m.inLoop ? " (an arc of a rim loop: its wall)" : "") << ": polygon edges taken " << m.edges << ", corners taken " << m.corners << ", top regions whose outline the curve decides " << m.regions << ", faces replaced " << m.faces;
               for (const CoreSurf::LoopIn &m : CoreSurf::TheWorld().objs[k].feat.loops)   // brief_ring2 L1
                  PLOGI << "Feature build: object " << in[i].name << ": cut " << m.hole << " rim loop: " << m.lines << " lines, " << m.arcs << " arcs, " << m.chained << " ramp chain arcs (" << m.chainFail
                        << " ramp pieces as 64 chords: no arc chain within 2 um), band " << m.band * 1e3 << " mm, bottom loop " << (m.botCurve >= 0 ? 1 : 0) << ": polygon edges taken " << m.edges
                        << ", corners taken " << m.corners << ", top regions whose outline the loop decides " << m.regions;
               {
                  // author shapes P1b: each read shape end's ring, counted here after BuildFeatLinks marked it (a closed ring of n welded vertices: n polygon edges, n corners)
                  const bool ringLog = CoreSurf::MeshShapeLog();

                  const CoreSurf::Features &fr = CoreSurf::TheWorld().objs[k].feat;
                  for (const CoreSurf::Features::MeshSeam &m : fr.meshSeams)   // P1d: the arcs' middle lines
                  {
                     smN++;
                     smV += (long)m.v.size();
                     smE += m.edges;
                     smC += m.corners;
                  }
                  for (const CoreSurf::Features::MeshRing &m : fr.meshRings)
                  {
                     const int n = (int)m.v.size();
                     if (m.arc)   // P1d: an arc's end ring, counted apart: n vertices, n - 1 polygon edges, n corners
                     {
                        arN++;
                        arV += n;
                        arE += m.edges;
                        arC += m.corners;
                        arR += m.regions;
                        // P1k (brief_pivot.md 2): 'fewer' only for an end with a neighbour face to take (cap / plane); an open end on its own
                        const bool openA = fr.curves[m.circle].regionOut == 0;
                        aoN += openA ? 1 : 0;
                        aoShortE += openA && m.edges < n - 1 ? 1 : 0;
                        arShortE += !openA && m.edges < n - 1 ? 1 : 0;
                        arShortC += !openA && m.corners < n ? 1 : 0;
                        if (ringLog)
                        {
                           const RubberContact::CurveShape &c = fr.curves[m.circle];
                           PLOGI << "Feature build: object " << in[i].name << ": shape arc end (" << (m.cone ? "cone" : "cylinder") << ") r " << c.a * 1e3 << " mm, arc " << c.da * 180.0 / M_PI << " deg from " << c.a0 * 180.0 / M_PI << " deg, "
                                 << (c.regionOut < 0 ? "cap inside" : c.regionOut > 0 ? "plane outside" : "open") << ", " << n << " ring vertices: polygon edges taken " << m.edges << ", corners taken " << m.corners << ", region outlines decided " << m.regions;
                        }
                        continue;
                     }
                     rgN++;
                     rgV += n;
                     rgE += m.edges;
                     rgC += m.corners;
                     rgR += m.regions;
                     // P1k (brief_pivot.md 2): 'fewer' only for a ring with a neighbour face to take (cap / plane); open ends and joined rings (counted in their end rings by
                     // design) on their own
                     const bool openR = m.join == 0 && fr.curves[m.circle].regionOut == 0;
                     opN += openR ? 1 : 0;
                     opShortE += openR && m.edges < n ? 1 : 0;
                     jnShortE += m.join > 0 && m.edges < n ? 1 : 0;
                     rgShortE += m.join == 0 && !openR && m.edges < n ? 1 : 0;
                     rgShortC += m.join == 0 && !openR && m.corners < n ? 1 : 0;
                     if (m.join > 0)   // P1e: a ring two read shapes share, by type
                     {
                        jnN[m.join - 1]++;
                        jnV += n;
                        jnE += m.edges;
                        jnC += m.corners;
                     }
                     if (m.cone)
                     {
                        cnN++;
                        cnV += n;
                        cnE += m.edges;
                        cnC += m.corners;
                        cnR += m.regions;
                     }
                     if (ringLog)
                     {
                        const RubberContact::CurveShape &c = fr.curves[m.circle];
                        PLOGI << "Feature build: object " << in[i].name << ": shape end ring (" << (m.cone ? "cone" : "cylinder") << ") r " << c.a * 1e3 << " mm, " << (m.join == 1 ? "joined to a cylinder (cylinder-cylinder)" : m.join == 2 ? "joined (cone-cylinder)" : m.join == 3 ? "joined to a cone (cone-cone)" : c.regionOut < 0 ? "cap inside" : c.regionOut > 0 ? "plane outside" : "open")
                              << ", " << n << " ring vertices: polygon edges taken " << m.edges << ", corners taken " << m.corners << ", region outlines decided " << m.regions;
                     }
                  }
               }
               for (const CoreSurf::GrooveFeat &g : CoreSurf::TheWorld().objs[k].feat.grooves)   // piece 5a
                  PLOGI << "Feature build: object " << in[i].name << ": groove " << g.name << ": floor faces replaced " << g.faces << ", rim / end edges bounding it " << g.rimEdges << ", corners " << g.rimCorners;
               {
                  // piece 3 (lead decisions 3a, 3b): open runs dropped as T-junction remnants, runs with only some pieces so, chains cut at the chord test, per object
                  const CoreSurf::Features &f3 = CoreSurf::TheWorld().objs[k].feat;
                  tjDropped += f3.tjDropped;
                  tjMixed += f3.tjMixed;
                  runSplits += f3.runSplits;
                  merges += f3.merges;
                  if (f3.tjDropped > 0 || f3.tjMixed > 0)
                     PLOGI << "Feature build: object " << in[i].name << ": T-junction edges dropped " << f3.tjDropped << ", runs with only some pieces across in the region (kept) " << f3.tjMixed;
               }
               // piece 2c: each side the link build could not orient: the object, the edge feature, its regions, and the faces with a mesh edge on its segment (within FitBand,
               // as BuildFeatLinks) and their regions
               const CoreSurf::Object &ob = CoreSurf::TheWorld().objs[k];
               const CoreSurf::Features &ft = ob.feat;
               const int NR = (int)ft.regions.size();
               double M = 0.0;
               for (const CoreSurf::V3 &v : ob.vtx)
                  M = std::max({ M, std::abs(v.x), std::abs(v.y), std::abs(v.z) });
               const double tol = CoreSurf::FitBand(M);
               for (int e = 0; e < (int)ft.edges.size(); e++)
               {
                  const CoreSurf::EdgeFeat &ef = ft.edges[e];
                  const bool noA = ft.links.tA[e].Dot(ft.links.tA[e]) == 0.0, noB = ef.rb >= 0 && ft.links.tB[e].Dot(ft.links.tB[e]) == 0.0;
                  if (!noA && !noB)
                     continue;
                  std::ostringstream m;
                  m << "Feature compare: edge side not oriented: object " << ob.name << ", edge feature E" << (NR + e) << " (parts " << ef.parts << (ef.from3 ? ", from a 3+ face edge" : "") << "), side"
                    << (noA ? " ra" : "") << (noB ? " rb" : "") << "; regions ra R" << ef.ra << " rb R" << ef.rb << "; faces on its segment:";
                  const CoreSurf::V3 &a = ob.vtx[ef.v0], &b = ob.vtx[ef.v1];
                  for (int f = 0; f < (int)ob.faces.size(); f++)
                     for (int s = 0; s < 3; s++)
                        if (CoreSurf::SegDist(ob.vtx[ob.tri[f][s]], a, b) <= tol && CoreSurf::SegDist(ob.vtx[ob.tri[f][(s + 1) % 3]], a, b) <= tol)
                           m << " " << f << " (region R" << ft.regionOf[f] << (ob.ok[f] ? "" : ", not ok") << ", edge " << s << ")";
                  PLOGI << m.str();
               }
            }
            k++;
         }
         {   // RoundCostDesign 6.5 P1: the neighbour lists' load check, every feature object built by now (bats, hinge sides, slides, rubbers, the meshes above); a mismatch is a fault
            std::vector<std::string> nl;
            const long nm = CoreSurf::FeatNbrsReport(nl);
            for (const std::string &s : nl)
               PLOGI << s;
            if (nm > 0)
            {
               const std::string msg = "Feature neighbours: " + std::to_string(nm) + " mismatches against the links (see vpinball.log 'Feature neighbours')";
               PLOGW << msg;
               if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
                  g_pplayer->m_liveUI->PushNotification(msg, 5000);
            }
         }
         PLOGI << "Feature compare: edge feature sides without an in-plane direction (piece 2b's pressing test passes them): " << unoriented << "; piece 3: T-junction edges dropped " << tjDropped
               << ", runs only partly across in the region (kept) " << tjMixed << ", collinear merges " << merges << ", chains cut at the chord test " << runSplits;
         if (CoreSurf::g_meshCurves)
            PLOGI << "Mesh shapes read in play (P1b): end rings " << rgN << " (ring vertices " << rgV << "): polygon edges taken " << rgE << ", corners taken " << rgC << ", region outlines decided " << rgR
                  << "; rings with a cap / plane taking fewer edges than their polygon " << rgShortE << ", fewer corners " << rgShortC << "; open ends " << opN << " (taking fewer edges " << opShortE
                  << "), joined rings taking fewer edges " << jnShortE << "; of them cone ends " << cnN << " (ring vertices " << cnV << "): edges " << cnE << ", corners " << cnC << ", regions " << cnR;
         if (CoreSurf::g_meshCurves)
            PLOGI << "Mesh shapes read in play (P1e): rings two read shapes share " << jnN[0] + jnN[1] + jnN[2] << " (cylinder-cylinder " << jnN[0] << ", cone-cylinder " << jnN[1] << ", cone-cone " << jnN[2]
                  << "; ring vertices " << jnV << "): polygon edges taken " << jnE << ", corners taken " << jnC << " (counted in the end rings above; convex or concave is the ball's side, each read)";
         if (CoreSurf::g_meshCurves)
            PLOGI << "Mesh shapes read in play (P1d): arc end rings " << arN << " (ring vertices " << arV << "): polygon edges taken " << arE << ", corners taken " << arC << ", region outlines decided " << arR
                  << "; arc ends with a cap / plane taking fewer edges than their polygon (n - 1) " << arShortE << ", fewer corners " << arShortC << "; open arc ends " << aoN << " (taking fewer edges " << aoShortE << "); middle lines " << smN << " (vertices " << smV << "): edges taken " << smE << ", corners taken " << smC
                  << " (a middle line's end corners: taken by its end ring first)";
      }
   }
   if (atLoad && g.built)
   {
      FinderReport();
      g.Reset();
   }
   if (g.built)
      return;
   g.built = true;
   {
      int i = 0;   // contact table: every host's place in the registry (the ball's host -> slot lookup), with or without mesh hosts
      for (ContactHost *const o : ContactHost::Registry())
         o->m_tableIdx = i++;
      ContactHost::s_tableEpoch++;
   }
   std::vector<ContactSurfaceHost *> hosts;
   int faulted = 0;
   for (ContactHost *const o : ContactHost::Registry())
   {
      ContactSurfaceHost *const h = dynamic_cast<ContactSurfaceHost *>(o);
      if (h == nullptr || h->m_surface == nullptr || h->m_surface->tris.empty())
         continue;
      // every mesh host is a finder object with a per-ball list (the jet's drawn base and cap among them); one with no feature object, or whose links were not built,
      // is a load fault: logged here, never engaged (FinderRun), no triangle read behind it
      if (!FeatOn(h->m_coreObj))
      {
         faulted++;
         PLOGE << "Feature build: load FAULT: mesh host " << h->m_name << " (" << h->m_surfaceKind << "): " << (h->m_coreObj < 0 ? "no feature object" : "its feature links not built")
               << ": not read (no triangle read)";
      }
      hosts.push_back(h);
   }
   PLOGI << "Feature build: mesh hosts with no feature object or links (load faults, not read): " << faulted;
   {   // outward_only (StepListDesign 4, piece S1): each static surface's mark (BuildAll), one line each, and the count (the parts log their own: flipper, hinge, target adapters)
      int yes = 0, all = 0;
      std::map<std::string, std::array<int, 2>> byKind;
      for (const CoreSurf::Object &o : CoreSurf::TheWorld().objs)
      {
         PLOGI << CoreSurf::OutwardReport(o, o.name, o.kind.empty() ? std::string("rubber") : o.kind, true);
         all++;
         yes += o.outward > 0 ? 1 : 0;
         std::array<int, 2> &k = byKind[o.kind.empty() ? std::string("rubber") : o.kind];
         k[0] += o.outward > 0 ? 1 : 0;
         k[1]++;
      }
      std::string by;
      for (const auto &[k, v] : byKind)
         by += (by.empty() ? "" : ", ") + k + " " + std::to_string(v[0]) + "/" + std::to_string(v[1]);
      PLOGI << "Outward-only: static surfaces marked " << yes << " of " << all << " (" << by << ") (marked surfaces build no step-start list)";
   }
   if (hosts.empty() || !ContactSystem::Unified())   // (the stock engine: no finder)
      return;
   g.on = true;
   const auto t0 = std::chrono::steady_clock::now();
   double slowestMs = 0.0, l2Ms = 0.0;
   std::string slowest;
   size_t faces = 0, l2Nodes = 0, bytes = 0, slowestFaces = 0;
   int pieces = 0, disabled = 0;
   for (ContactSurfaceHost *const h : hosts)
   {
      const auto a = std::chrono::steady_clock::now();
      RubberSurface &s = *h->m_surface;
      const int n = (int)s.tris.size();
      // mesh pieces: faces joined through shared edges (nb, built by Link at load), numbered in load order of each piece's first face
      s.piece.assign(n, -1);
      s.nPieces = 0;
      std::vector<int> stack;
      for (int i = 0; i < n; i++)
      {
         if (s.piece[i] >= 0)
            continue;
         s.piece[i] = s.nPieces;
         stack.push_back(i);
         while (!stack.empty())
         {
            const int f = stack.back();
            stack.pop_back();
            if (s.nb.size() != s.tris.size())
               continue;
            for (int e = 0; e < 3; e++)
            {
               const int m = s.nb[f][e];
               if (m >= 0 && s.piece[m] < 0)
               {
                  s.piece[m] = s.nPieces;
                  stack.push_back(m);
               }
            }
         }
         s.nPieces++;
      }
      s.fnodes.clear();
      s.forder.resize(n);
      for (int i = 0; i < n; i++)
         s.forder[i] = i;
      BuildTree(s.fnodes, s.forder, [&s](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { lo = s.tris[i].lo; hi = s.tris[i].hi; }, 0, n, 4);
      g.objs.push_back({ h, s.fnodes[0].lo, s.fnodes[0].hi });
      s.fobj = (int)g.objs.size() - 1;
      const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count();
      l2Ms += ms;
      if (ms > slowestMs)
      {
         slowestMs = ms;
         slowest = h->m_name;
         slowestFaces = n;
      }
      faces += n;
      pieces += s.nPieces;
      l2Nodes += s.fnodes.size();
      bytes += s.fnodes.size() * sizeof(FinderNode) + s.forder.size() * sizeof(int) + s.piece.size() * sizeof(int);
      if (!h->m_enabled)
         disabled++;
   }
   const auto b = std::chrono::steady_clock::now();
   g.order.resize(g.objs.size());
   for (size_t i = 0; i < g.objs.size(); i++)
      g.order[i] = (int)i;
   BuildTree(g.nodes, g.order, [&g](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { ObjBox(g, i, lo, hi); }, 0, (int)g.objs.size(), 4);
   bytes += g.nodes.size() * sizeof(FinderNode) + g.order.size() * sizeof(int) + g.objs.size() * sizeof(FinderObj);
   const auto t1 = std::chrono::steady_clock::now();
   const double l1Ms = std::chrono::duration<double, std::milli>(t1 - b).count(), totalMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
   PLOGI << "Shared finder: index built for " << g.objs.size() << " static mesh objects (" << disabled << " not collidable at load; " << faulted << " with no feature object: load faults, never engaged), " << faces << " faces in "
         << pieces << " mesh pieces; nodes: " << l2Nodes << " in the objects' face trees, " << g.nodes.size() << " in the object tree; memory " << bytes << " bytes (" << sizeof(FinderNode)
         << " per node); build " << totalMs << " ms (face trees and pieces " << l2Ms << " ms, slowest " << slowest << " " << slowestMs << " ms for " << slowestFaces << " faces; object tree " << l1Ms << " ms)"
         << (atLoad ? "; at load" : "; at the first cycle (the load call did not run)") << (FinderCheckOn() ? "; check mode on (VPX_FINDER_CHECK)" : "");
}

void ContactSurfaceHost::FinderCheck(const SurfaceContact &it, const RubberContact::V3 &c, const double ballR, const int evalKind) const
{
   if (!g_finder.built)
      FinderBuild();   // (an evaluation before the first cycle's gather)
   FinderIndex &g = g_finder;
   if (!g.on || m_surface == nullptr)
      return;
   static const char *const kinds[3] = { "probe", "probe patch", "arrival" };
   const std::vector<RubberContact::SurfaceTri> &tris = m_surface->tris;
   const double r2 = ballR * ballR;
   thread_local std::vector<int> full, listA, listB, objHit;
   thread_local std::vector<double> dist;
   full.clear();
   dist.clear();
   for (int i = 0; i < (int)tris.size(); i++)   // the slow way: every face, an exact box reject then the exact distance
   {
      if (BoxD2(tris[i].lo, tris[i].hi, c) > r2)
         continue;
      int kind = 0;
      const RubberContact::V3 p = RubberContact::ClosestOnTriangle(tris[i], c, kind);
      const RubberContact::V3 dv = c - p;
      const double d2 = dv.Dot(dv);
      if (d2 <= r2)
      {
         full.push_back(i);
         dist.push_back(std::sqrt(d2));
      }
   }
   std::lock_guard<std::mutex> lk(g.mtx);
   FinderPeriodic();
   g.evals++;
   if (full.empty())
      return;
   g.facesNear += full.size();
   listA = it.Faces(c);
   std::sort(listA.begin(), listA.end());
   objHit.clear();
   QueryTree(g.nodes, g.order, [&g](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { ObjBox(g, i, lo, hi); }, c, r2, objHit);
   const bool found = std::any_of(objHit.begin(), objHit.end(), [&](const int k) { return k < (int)g.objs.size() && g.objs[k].host == this; });
   listB.clear();
   if (found)
   {
      const RubberSurface &s = *m_surface;
      QueryTree(s.fnodes, s.forder, [&s](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { lo = s.tris[i].lo; hi = s.tris[i].hi; }, c, r2, listB);
      std::sort(listB.begin(), listB.end());
   }
   // P2a: the ball's per-cycle query (after the inside check) must hold every face within the ball's radius
   const FinderBallQ *const q = static_cast<const FinderBallQ *>(it.finderQ);
   int qa = 0, qb = 0;
   if (q == nullptr)
      g.noQ++;
   else
   {
      const auto o = std::lower_bound(q->objs.begin(), q->objs.end(), m_surface->fobj);
      if (o != q->objs.end() && *o == m_surface->fobj)
      {
         qa = q->first[o - q->objs.begin()];
         qb = q->first[o - q->objs.begin() + 1];
      }
   }
   for (size_t k = 0; k < full.size(); k++)
   {
      const int f = full[k];
      const int pc = (int)m_surface->piece.size() > f ? m_surface->piece[f] : -1;
      if (q != nullptr && !std::binary_search(q->faces.begin() + qa, q->faces.begin() + qb, f))
      {
         g.missQ++;
         FinderMiss(4, m_name, f, pc, dist[k], c, kinds[evalKind]);
      }
      if (!std::binary_search(listA.begin(), listA.end(), f))
      {
         g.missA++;
         FinderMiss(0, m_name, f, pc, dist[k], c, kinds[evalKind]);
      }
      if (!std::binary_search(listB.begin(), listB.end(), f))
      {
         g.missB++;
         FinderMiss(1, m_name, f, pc, dist[k], c, kinds[evalKind]);
      }
   }
}

void ContactSurfaceHost::FinderCheckGather(const HitBall *ball, const std::vector<SurfaceContact> &items, const RubberContact::V3 &c, const double ballR)
{
   if (!g_finder.built)
      FinderBuild();   // (an evaluation before the first cycle's gather)
   FinderIndex &g = g_finder;
   if (!g.on || !FinderCheckOn())
      return;
   const double r2 = ballR * ballR;
   thread_local std::vector<int> objHit;
   objHit.clear();
   QueryTree(g.nodes, g.order, [&g](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { ObjBox(g, i, lo, hi); }, c, r2, objHit);
   std::lock_guard<std::mutex> lk(g.mtx);
   FinderPeriodic();
   g.gathers++;
   for (int k = 0; k < (int)g.objs.size(); k++)
   {
      const FinderObj &ob = g.objs[k];
      const ContactSurfaceHost *const h = ob.host;
      if (!h->m_enabled || !h->m_set.contact || h->m_set.band)
         continue;   // (as the gather: a disabled object and one off the contact model are left out there on purpose)
      if (BoxD2(ob.lo, ob.hi, c) > r2)
         continue;
      const std::vector<RubberContact::SurfaceTri> &tris = h->m_surface->tris;
      int nearest = -1;
      double nearestD2 = r2;
      for (int i = 0; i < (int)tris.size(); i++)
      {
         if (BoxD2(tris[i].lo, tris[i].hi, c) > nearestD2)
            continue;
         int kind = 0;
         const RubberContact::V3 p = RubberContact::ClosestOnTriangle(tris[i], c, kind);
         const RubberContact::V3 dv = c - p;
         const double d2 = dv.Dot(dv);
         if (d2 <= nearestD2)
         {
            nearestD2 = d2;
            nearest = i;
         }
      }
      if (nearest < 0)
         continue;
      const int pc = (int)h->m_surface->piece.size() > nearest ? h->m_surface->piece[nearest] : -1;
      if (std::none_of(items.begin(), items.end(), [h](const SurfaceContact &it) { return it.r == static_cast<const ContactSurface *>(h); }))
      {
         g.gMissA++;
         FinderMiss(2, h->m_name, nearest, pc, std::sqrt(nearestD2), c, "gather");
      }
      if (std::find(objHit.begin(), objHit.end(), k) == objHit.end())
      {
         g.gMissB++;
         FinderMiss(3, h->m_name, nearest, pc, std::sqrt(nearestD2), c, "gather");
      }
   }
   // P2a: every mesh object today's gather engages must be among the per-cycle query's objects (one with no face within R + reach of the query's centre: the gather is wider)
   const auto qf = g.balls.find(ball);   // (the ball's own query; contact table: items[0] may be a free slot)
   const FinderBallQ *const q = qf == g.balls.end() || std::none_of(items.begin(), items.end(), [](const SurfaceContact &it) { return it.r != nullptr && !it.outRow; }) ? nullptr : &qf->second;
   if (q != nullptr)
      for (int k = 0; k < (int)g.objs.size(); k++)
      {
         const ContactSurfaceHost *const h = g.objs[k].host;
         if (std::none_of(items.begin(), items.end(), [h](const SurfaceContact &it) { return it.r == static_cast<const ContactSurface *>(h); }) || std::binary_search(q->objs.begin(), q->objs.end(), k))
            continue;
         const std::vector<RubberContact::SurfaceTri> &tris = h->m_surface->tris;
         const double rq = q->R + q->ext;
         int nearest = -1;
         double nearestD2 = rq * rq;
         for (int i = 0; i < (int)tris.size(); i++)
         {
            if (BoxD2(tris[i].lo, tris[i].hi, q->c0) > nearestD2)
               continue;
            int kind = 0;
            const RubberContact::V3 dv = q->c0 - RubberContact::ClosestOnTriangle(tris[i], q->c0, kind);
            if (dv.Dot(dv) <= nearestD2)
            {
               nearestD2 = dv.Dot(dv);
               nearest = i;
            }
         }
         if (nearest < 0)
            g.gWider++;
         else
         {
            g.gMissQ++;
            FinderMiss(4, h->m_name, nearest, (int)h->m_surface->piece.size() > nearest ? h->m_surface->piece[nearest] : -1, std::sqrt(nearestD2), q->c0, "gather");
         }
      }
   (void)ball;
}

// ---- The shared finder, piece P2a: the per-cycle query (design.md sections 3 and 4), run beside today's gathers; nothing in the engine reads it yet ----

// reads piece 4: the ball's query this cycle found the same faces as its last (and no re-query since); false with no query
bool ContactSurfaceHost::FinderSame(const HitBall *const ball)
{
   const FinderIndex &g = g_finder;
   if (!g.on)
      return false;
   const auto f = g.balls.find(ball);
   return f != g.balls.end() && f->second.same && f->second.runs == f->second.sameRuns;
}

// The snapshot self-test only (VPX_SNAPSHOT_TEST): every ball's finder record as the cycle starts, and the finder's cycle count. The step taken again queries again; its query compares
// its lists with the ball's last ones (same: FinderSame, a kept read's key, KeptWhy) and takes the acceleration from vPrev when vPrevCycle is the last cycle (g.cycle, counted by
// FinderTotals in the step). Without this both would read the first run of this cycle, not the last cycle. Put back by copy-assignment in place (an item's pointer to its ball's
// record stays valid); a record the snapshot does not have (a ball new in the step) is dropped
namespace
{
   std::vector<std::pair<const HitBall *, FinderBallQ>> g_finderSnap;
   uint64_t g_finderSnapCycle = 0;
}

void ContactSurfaceHost::FinderSnapSave()
{
   g_finderSnap.clear();
   for (const auto &b : g_finder.balls)
      g_finderSnap.emplace_back(b.first, b.second);
   g_finderSnapCycle = g_finder.cycle;
}

void ContactSurfaceHost::FinderSnapRestore()
{
   FinderIndex &g = g_finder;
   for (auto it = g.balls.begin(); it != g.balls.end();)
      if (std::none_of(g_finderSnap.begin(), g_finderSnap.end(), [&it](const auto &s) { return s.first == it->first; }))
         it = g.balls.erase(it);
      else
         ++it;
   for (const auto &s : g_finderSnap)
      g.balls[s.first] = s.second;
   g.cycle = g_finderSnapCycle;
}

void ContactSurfaceHost::FinderRun(void *const qv, const double r, const bool cand)
{
   FinderIndex &g = g_finder;
   FinderBallQ &q = *static_cast<FinderBallQ *>(qv);
   const double r2 = r * r;
   q.r = r;   // (brief_radius: the radius the lists are complete for, read by FeatureNearest)
   if (q.per.size() != g.objs.size())
      q.per.assign(g.objs.size(), std::vector<int>());
   if (q.featPer.size() != g.objs.size())
      q.featPer.assign(g.objs.size(), std::vector<int>());
   for (const int k : q.objs)
   {
      q.per[k].clear();   // the last result's
      if (k < (int)q.featPer.size())
         q.featPer[k].clear();
   }
   q.ver++;   // P3a: the lists change: every table of the ball starts anew
   q.runs++;   // (reads piece 4)
   q.objs.clear();
   q.first.clear();
   q.faces.clear();
   q.feats.clear();
   q.featFirst.clear();
   const bool diag = FinderCheckOn();   // the check mode reads the face lists beside the features
   thread_local std::vector<int> hit;
   hit.clear();
   if (cand)   // contact table: the ball's candidate mesh objects (its TableQuery at the table bound holds every object within R + reach of c0), each by the tree's own box test
   {
      for (const int k : q.candObjs)
         if (BoxD2(g.objs[k].lo, g.objs[k].hi, q.c0) <= r2)
            hit.push_back(k);
   }
   else
      QueryTree(g.nodes, g.order, [&g](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { ObjBox(g, i, lo, hi); }, q.c0, r2, hit);
   std::sort(hit.begin(), hit.end());   // load order (R9)
   for (const int k : hit)
   {
      if (k >= (int)g.objs.size())
         continue;   // (a contact table item: not a mesh object)
      const ContactSurfaceHost *const h = g.objs[k].host;
      if (!h->m_enabled)
         continue;   // not collidable now: skipped by its flag
      const RubberSurface &s = *h->m_surface;
      const size_t b = q.faces.size();
      if (!FeatOn(h->m_coreObj))
         continue;   // a mesh host with no feature object (or no links): a load fault (FinderBuild), never engaged: no triangle read
      {
         const CoreSurf::Object &o = CoreSurf::TheWorld().objs[h->m_coreObj];
         std::vector<int> &fl = q.featPer[k];
         g_reads.featQ++;
         CoreSurf::FeatureList(o, q.c0, r, fl);   // (plan step 2: the one list query; id order, R9)
         if (fl.empty())
            continue;
         g_reads.featLists++;
         q.objs.push_back(k);
         q.first.push_back((int)b);
         q.featFirst.push_back((int)q.feats.size());
         q.feats.insert(q.feats.end(), fl.begin(), fl.end());
         if (diag)
         {
            g_reads.triQ++;
            QueryTree(s.fnodes, s.forder, [&s](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { lo = s.tris[i].lo; hi = s.tris[i].hi; }, q.c0, r2, q.faces);
            std::sort(q.faces.begin() + b, q.faces.end());   // load order (R9)
            g_reads.faceLists++;
            q.per[k].assign(q.faces.begin() + b, q.faces.end());
         }
      }
   }
   q.first.push_back((int)q.faces.size());
}

// P5 counters (VPX_CHECK_PROFILE=1 or VPX_FINDER_CHECK=1; diagnostics only): once a second of table time
static void FinderP5Log(const uint64_t cycles)
{
   static uint32_t next = 0;
   const uint32_t now = g_pplayer != nullptr ? g_pplayer->m_time_msec : 0;
   if (!(ContactProf::CheckOn() || FinderCheckOn()) || now < next || cycles == 0)
      return;
   next = now + 1000;
   // P5: the static rubbers' segment queries and re-queries
   const SegStats &t = g_segStats;
   std::ostringstream o;
   o << "Finder P5 totals: " << cycles << " cycles";
   o << "; segment queries " << t.queries << ", re-queries " << t.requery;
   PLOGI << o.str();
}

void ContactSurfaceHost::FinderQuery(const HitBall *const ball, const RubberContact::V3 &c, const RubberContact::V3 &v, const double ballR, const double dt, const double travelM)
{
   FinderIndex &g = g_finder;
   if (!g.on)
      return;
   const auto t0 = std::chrono::steady_clock::now();
   FinderBallQ &q = g.balls[ball];
   JoinLeftover(q);   // re-engage: an object recorded last cycle and never joined
   if (q.queried)   // the last query's re-queries, per ball-cycle
   {
      g.qCycles++;
      g.reqCycles += q.reqThis > 0 ? 1 : 0;
      g.reqTotal += q.reqThis;
      g.reqWorst = std::max(g.reqWorst, q.reqThis);
   }
   // a: the ball's acceleration from its net force in the previous cycle, taken as its velocity change over that cycle (the engine keeps no net force per ball);
   // none known (the ball was not engaged last cycle): 0, and the inside check covers it
   if (q.relooked)   // VPX_RELOOK_TRACE: where the re-looked ball ended the cycle
   {
      q.relooked = false;
      const RubberContact::V3 d = c - q.c0;
      PLOGW << "Energy reach re-look (trace): the cycle's actual move " << d.Length() * 1e3 << " mm (" << d.x * 1e3 << ", " << d.y * 1e3 << ", " << d.z * 1e3 << ") mm, bound " << q.reach * 1e3
            << " mm; velocity at its end (" << v.x << ", " << v.y << ", " << v.z << ") m/s, |v| " << v.Length() << ", at its start (" << q.vPrev.x << ", " << q.vPrev.y << ", " << q.vPrev.z << ")";
   }
   double accel = 0.0;
   if (q.queried && q.vPrevCycle + 1 == g.cycle)
      accel = (v - q.vPrev).Length() / dt;
   else
      g.noPrev++;
   q.vPrev = v;
   q.vPrevCycle = g.cycle;
   q.queried = true;
   q.c0 = c;
   q.adds = 0;
   q.addsLive = nullptr;
   q.R = ballR;
   q.reach = travelM >= 0.0 ? travelM : ContactReachM(v.Length(), accel, dt);   // the energy reach: the ball's travel from its energy (ContactSystem ReachEnergy)
   q.ext = q.reach;
   q.energy = travelM >= 0.0;
   if (RelookTraceOn())
   {
      const auto f = RelookTerms().find(ball);
      q.terms = f != RelookTerms().end() ? f->second : std::string("(no ReachEnergy terms for this ball)");
   }
   q.reqThis = 0;
   q.items = nullptr;
   thread_local std::vector<int> prevObjs, prevFirst, prevFaces, prevFeats, prevFeatFirst;   // reads piece 4: the last result, to compare by content (piece 4e: the feature lists too)
   const bool hadPrev = q.runs > 0;
   prevObjs = q.objs;
   prevFirst = q.first;
   prevFaces = q.faces;
   prevFeats = q.feats;
   prevFeatFirst = q.featFirst;
   FinderRun(&q, ballR + q.reach, q.candCycle == g.cycle && !q.candAll);   // (contact table: the candidates of the ball's query this cycle)
   q.same = hadPrev && prevObjs == q.objs && prevFirst == q.first && prevFaces == q.faces && prevFeats == q.feats && prevFeatFirst == q.featFirst;
   q.sameRuns = q.runs;
   const double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
   g.queries++;
   g.objsFound += q.objs.size();
   g.facesFound += q.faces.size();
   g.qNs.Add(ns);
   if (!q.objs.empty())
      g.qObjNs.Add(ns / (double)q.objs.size());
}

void ContactSurfaceHost::FinderInside(const SurfaceContact &it, const RubberContact::V3 &c, const RubberContact::V3 &move) const
{
   const ContactProf::Ticks profInside(ContactProf::CD().inside);   // P3a profile (diagnostics only)
   g_relookHost = this;
   FinderInsideQ(it.finderQ, c, move, false);
}

bool ContactSurfaceHost::FinderInsideBall(const HitBall *const ball, const RubberContact::V3 &c, const RubberContact::V3 &move)
{
   if (!g_finder.on)
      return false;
   g_relookHost = nullptr;
   const auto f = g_finder.balls.find(ball);   // (a lookup: no allocation in the step loop)
   return f != g_finder.balls.end() && FinderInsideQ(&f->second, c, move, true);
}

int ContactSurfaceHost::FinderAddsBind(const HitBall *const ball, const int *const live)
{
   if (!g_finder.on)
      return 0;
   const auto f = g_finder.balls.find(ball);   // (a lookup: no allocation)
   if (f == g_finder.balls.end())
      return 0;
   FinderBallQ &q = f->second;
   if (q.addsLive != nullptr)   // (the count the group step reached, kept)
      q.adds = *q.addsLive;
   q.addsLive = live;
   return q.adds;
}

// the inside check's rounding room after k additions to the ball's position since c0 (FinderInsideQ's derivation): sqrt(3) k ulp(P) / 2, P = max |c0_i| + ext
static double FinderRoom(const FinderBallQ &q, const int k)
{
   int e = 0;
   (void)std::frexp(std::max({ std::fabs(q.c0.x), std::fabs(q.c0.y), std::fabs(q.c0.z) }) + q.ext, &e);
   return 0.8660254037844388 * (double)k * std::ldexp(1.0, e - 53);   // (sqrt(3) / 2 rounded up)
}

// local_hit (OnePlane; first written for compact_contact, runs/2026-12-03-compact): the query holds every face within R + ext of its centre c0 (FinderRun), so a ball centre within ext of c0 has every face within R
// listed. Its room at c: ext - |c - c0| less the rounding room of one more addition (FinderInsideQ's); -1 = no query (not a static mesh, the finder off)
double ContactSurfaceHost::QueryRoom(const SurfaceContact &it, const RubberContact::V3 &c) const
{
   if (m_surface == nullptr || it.qObj < 0 || it.finderQ == nullptr || !g_finder.on)
      return -1.0;
   const FinderBallQ &q = *static_cast<const FinderBallQ *>(it.finderQ);
   if (!q.queried)
      return -1.0;
   const int k = (q.addsLive != nullptr ? *q.addsLive : q.adds) + 1;
   return q.ext - (c - q.c0).Length() - FinderRoom(q, k);
}

// compact_contact, the held set once per cycle (brief_heldA2): the ball's query this cycle (FinderBallQ: its centre c0 and its travel bound reach, the list margin's TravelBound,
// ContactSystem ReachEnergy) and its feature list of this object (taken as FeatListOf does, not counted as a read); false / null: none (not a feature read, no query)
static const std::vector<int> *HeldListOf(const SurfaceContact &it, const int k, const bool on, RubberContact::V3 &c0, double &reach)
{
   const FinderBallQ *const q = static_cast<const FinderBallQ *>(it.finderQ);
   if (!on || q == nullptr || !g_finder.on || !q->queried || k < 0 || k >= (int)q->featPer.size() || it.qObj != k)
      return nullptr;
   c0 = q->c0;
   reach = q->reach;
   return &q->featPer[(size_t)k];
}
// brief_heldB: a static tube's (not a cord band's) ball query this cycle: its centre c0 and travel bound reach, the query its segment list is made from (SegsFor); false: none
bool ContactSurfaceHost::TubeHeldQuery(const SurfaceContact &it, RubberContact::V3 &c0, double &reach) const
{
   const FinderBallQ *const q = static_cast<const FinderBallQ *>(it.finderQ);
   if (m_surface != nullptr || !SegsOn() || m_ptsSI.size() < 2 || q == nullptr || !q->queried || !(q->R > 0.0))
      return false;
   c0 = q->c0;
   reach = q->reach;
   return true;
}
// the one held path (HeldReadDesign 2, P1a): a static mesh read by its features (its feature read on): its object and edge radius; null: not one
const CoreSurf::Object *ContactSurfaceHost::HeldMesh(double &rho) const
{
   if (const CoreSurf::Object *const o = RubberTable())   // build 2: a static rubber's shape table (its rounding its own: the read's rho 0)
   {
      rho = 0.0;
      return o;
   }
   if (m_surface == nullptr || !FeatOn(m_coreObj))
      return nullptr;
   rho = m_set.edgeRadiusMm * 1e-3;
   return &CoreSurf::TheWorld().objs[m_coreObj];
}
// and the ball's feature list of it this cycle (HeldListOf: the query's centre c0 and travel bound reach); null: none
const std::vector<int> *ContactSurfaceHost::HeldMeshList(const SurfaceContact &it, RubberContact::V3 &c0, double &reach) const
{
   if (const CoreSurf::Object *const o = RubberTable())   // build 2: its segment list at the query's centre (the one search; every feature within R + radius + reach of c0) as features
   {
      if (!TubeHeldQuery(it, c0, reach) || !(reach >= 0.0))
         return nullptr;
      RubberContact::V3 cq;
      double room = 0.0;
      return &RubberFeatsFor(*o, it, c0, static_cast<const FinderBallQ *>(it.finderQ)->R + m_radiusSI + reach, cq, room);
   }
   return HeldListOf(it, FinderObjIndex(), FeatOn(m_coreObj), c0, reach);
}
// the step-start entries of a held record (heldplan piece B): FeatureStepPieces over its held features (a hump is its edge's, listed once) with the ball's query (its region test)
void ContactSurfaceHost::HeldStepPieces(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, const int seg, const RubberContact::RidgeStart &rs,
                                        const std::vector<int> &held, std::vector<RubberContact::StepPiece> &out) const
{
   out.clear();
   thread_local std::vector<int> ids;
   ids.clear();
   if (const CoreSurf::Object *const o = RubberTable())   // build 2: FeatureStepPieces over its held features (a corner hump is its corner's, listed once; no region test)
   {
      for (const int h : held)
         if ((h & 3) != CoreSurf::kHeldHump)
            ids.push_back(h >> 2);
      FeatureStepPieces(*o, bs.R, c, seg, rs, &ids, nullptr, out);
      return;
   }
   if (!FeatOn(m_coreObj))
      return;
   for (const int h : held)
      if ((h & 3) != CoreSurf::kHeldHump)
         ids.push_back(h >> 2);
   const FinderBallQ *const q = static_cast<const FinderBallQ *>(it.finderQ);
   FeatureStepPieces(CoreSurf::TheWorld().objs[m_coreObj], bs.R, c, seg, rs, &ids, q != nullptr && g_finder.on ? q : nullptr, out);
   if (FinderCheckOn() && !RubberContact::g_entriesEndAll)   // (piece S2 counts: a fixed mesh's step-start build over its held set)
      CoreSurf::g_startBuilds[0]++;
}

// local_hit build 2 (runs/2026-12-04-localhit/build2/brief.md): the faces the ball can press while its centre moves up to reach from c are ONE plane, of normal n. The ball's
// face query (it.Faces, the list the step-start entries are built from, StepPieces) holds every face within R + room of c (QueryRoom), so
// with reach inside the room every face within R + reach is listed. Unlike the step-start entries (a pressed face's neighbours past an uncut edge are none), every listed face
// is seen. The plane: the listed face nearest c, its normal n's (within 1e-9). One plane: each listed face within R + reach of c has its three vertices on
// that plane within the float32 storage band (FlatHeight: the load's own fold-0 test, LinkFaces), so a playfield's triangles pass and a faceted post or crease fails
thread_local int g_leanOPWhy = -1; /* TEMP lean2: OnePlane's last false reason, read by LeanTry (groupstep.h): 0 no feature object, 1 room, 2 no list, 3 two regions, 4 curve, 5 groove, 6 edge/corner, 7 none, 8 normal */
bool ContactSurfaceHost::OnePlane(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, const double reach, const RubberContact::V3 &n) const
{
   using RubberContact::V3;
   if (m_surface != nullptr && FeatOn(m_coreObj))   // piece 4e: every listed feature within R + reach of c is one region, of normal n (within 1e-9), and no edge or corner is within it.
   {                                                // A region's nearest point off its outline lies on an edge feature (FeatureNearest), so a region in reach whose foot it does not
      if (!(QueryRoom(it, c) > reach))              // hold has an edge in reach: the region test needs its foot only
         return g_leanOPWhy = 1, false; /* TEMP lean2 reason */
      const std::vector<int> *const list = FeatListOf(it, FinderObjIndex());
      if (list == nullptr)
         return g_leanOPWhy = 2, false; /* TEMP lean2 reason */
      const CoreSurf::Object &o = CoreSurf::TheWorld().objs[m_coreObj];
      const CoreSurf::Features &ft = o.feat;
      const int NR = (int)ft.regions.size(), NE = (int)ft.edges.size();
      const double r = bs.R + reach;
      int one = -1;
      for (const int i : *list)
      {
         double dist;
         if (i < NR)
         {
            const CoreSurf::Region &rg = ft.regions[i];
            dist = std::fabs(rg.n.Dot(c) - rg.d);
            if (dist > r || !CoreSurf::RegionHolds(o, i, c))
               continue;
            if (one >= 0)
               return g_leanOPWhy = 3, false;   // (two regions in reach) /* TEMP lean2 reason */
            one = i;
            continue;
         }
         if (ft.Dead(i))
            continue;   // (surface bundle B: a curved feature takes it)
         if (i >= ft.CurveBase())   // surface bundle B: a curved feature within reach of c (its nearest point): not one plane
         {
            if (RubberContact::CurveFoot cf; !RubberContact::CurveFootOf(ft.curves[i - ft.CurveBase()], c, cf, true) || std::abs(cf.f - ft.Round(i)) <= r)   // (P2c: a rounded one's distance f - rounding)
               return g_leanOPWhy = 4, false; /* TEMP lean2 reason */
            continue;
         }
         if (i >= ft.GrooveBase())   // piece 5a: a groove whose depth is within reach (rho + R - Rg > -reach), held at c or not: not one plane
         {
            const CoreSurf::GrooveFeat &g = ft.grooves[i - ft.GrooveBase()];
            double s, rho;
            V3 m;
            if (!g.Foot(c, s, rho, m) || rho + r - g.Rg > 0.0)
               return g_leanOPWhy = 5, false; /* TEMP lean2 reason */
            continue;
         }
         dist = i < NR + NE ? (c - RubberContact::SegNearest(o.vtx[ft.edges[i - NR].v0], o.vtx[ft.edges[i - NR].v1], c)).Length() : (c - o.vtx[ft.corners[i - NR - NE]]).Length();
         if (dist <= r)
            return g_leanOPWhy = 6, false;   // (an edge or a corner in reach) /* TEMP lean2 reason */
      }
      g_leanOPWhy = one < 0 ? 7 : 8; /* TEMP lean2 reason (read only on false) */
      return one >= 0 && std::fabs(ft.regions[one].n.Dot(n)) >= 1.0 - 1e-9;
   }
   return g_leanOPWhy = 0, false;   // (a mesh host with no feature object: a load fault, FinderBuild; not read) /* TEMP lean2 reason */
}

void *ContactSurfaceHost::FinderQOf(const HitBall *const ball)
{
   if (!g_finder.on)
      return nullptr;
   const auto f = g_finder.balls.find(ball);   // (a lookup: no allocation)
   return f != g_finder.balls.end() && f->second.queried ? &f->second : nullptr;
}

void ContactSurfaceHost::FinderAccepted(void *const qv, const RubberContact::V3 &c)
{
   FinderBallQ *const q = static_cast<FinderBallQ *>(qv);
   if (q == nullptr || !g_finder.on || !q->energy)
      return;
   // the ball's kept centre against its energy bound (q->reach, not the query's extent: a trial's re-query widens that), with the rounding room of the additions that made it
   // (k = the adds count, the accepted step's own included: no trial addition on top)
   const double stray = (c - q->c0).Length();
   const int k = q->addsLive != nullptr ? *q->addsLive : q->adds;
   const double room = FinderRoom(*q, k);
   if (stray - q->reach <= room)
      return;
   g_finder.acceptedOut++;   // a fault (rule 8): the ball itself went beyond the travel its energy allows; told once per table start (WARN and on-screen), its numbers traced
   ContactSystem::NoticeRetired("reach bound fault: an accepted ball position beyond its energy reach (counted: the finder's accepted positions outside it)");
   if (RelookTraceOn())
      PLOGW << "Energy reach re-look: ball query at (" << q->c0.x * 1e3 << ", " << q->c0.y * 1e3 << ", " << q->c0.z * 1e3 << ") mm, t " << (g_pplayer != nullptr ? g_pplayer->m_time_msec : 0u)
            << " ms, stage " << ContactProf::StageCur() << ": the ball (an accepted position) is " << stray * 1e3 << " mm from where it started, its travel bound " << q->reach * 1e3
            << " mm (query " << q->ext * 1e3 << " mm), rounding room " << room * 1e3 << " mm (k " << k << ")";
   if (RelookTraceOn())
      q->relooked = true;   // (its actual move at the cycle's end: the next query's trace line)
}

bool ContactSurfaceHost::FinderInsideQ(void *const qv, const RubberContact::V3 &c, const RubberContact::V3 &move, const bool solved)
{
   FinderBallQ *const q = static_cast<FinderBallQ *>(qv);
   if (q == nullptr || !g_finder.on)
      return false;
   // the stray of the point c + move from the query's centre, formed as (c - c0) + move: c - c0 is exact for nearby doubles (Sterbenz), so the point's own rounding to a
   // position-sized double (c + move) does not enter; + 0 (a point) is exact
   const double stray = ((c - q->c0) + move).Length();
   // the rounding room (runs/2026-11-21-rounding/design.md): contacts are computed from the STORED position, and each addition that made it (c_k+1 = fl(c_k + dq_k), the group step's
   // accepted steps) rounds each component by up to half an ulp of the position, so after k additions since c0 the stored point is up to k half-ulps per component from the exact
   // path: |error| <= sqrt(3) k ulp(P) / 2 (IEEE round to nearest), P = max |c0_i| + ext, the largest a component can be while inside. k: the ball's additions since the query
   // (GroupStep::Ball::adds, put back with the position when a step is taken again; 0 at a query) + 1 for the checked point's own (a trial c + dc). ulp(P) = 2^(e - 53), P = m 2^e,
   // m in [0.5, 1): an ulp of every |x| <= P or larger. Derived, not tuned: about 4e-15 m at k = 20, 1 m, against bounds of 10-500 um. stray - ext is exact here (Sterbenz)
   const int k = (q->addsLive != nullptr ? *q->addsLive : q->adds) + 1;
   const double room = FinderRoom(*q, k);
   // the energy reach (StepListDesign 9d), compared with the reach itself (q->reach, not the query's extent, which a re-query widens): a solver trial (a Newton round's
   // end or mid, a path test; !solved) beyond it is a step of the method, not a ball position: counted only (g_trialOut) and read with the cycle's list as it is (no
   // re-query, no rejection). A converged attempt's end beyond it (solved): a fault of the bound, counted and told once per table start; the query is made again
   // (below) only as the safety net, where the end is beyond the query's extent too (inside it, the lists already hold the end)
   if (q->energy)
   {
      const bool beyond = stray - q->reach > room;
      if (!solved)
      {
         if (beyond)
         {
            g_finder.trialOut++;
            RubberContact::g_trialOut++;
         }
         return false;
      }
      if (beyond)
      {
         g_finder.endOut++;
         ContactSystem::NoticeRetired("reach bound fault: a solved step ended with a ball beyond its energy reach (counted: the finder's solved ends out)");
         if (RelookTraceOn())   // VPX_RELOOK_TRACE: every term, the stray's split (the checked point c + move: c the attempt's start, move its path), the ball's surfaces; no line limit
         {
            const RubberContact::V3 d = c - q->c0;
            std::ostringstream o;
            o << "Energy reach re-look (trace, solved end): t " << (g_pplayer != nullptr ? g_pplayer->m_time_msec : 0u) << " ms, stage " << ContactProf::StageCur() << ", checked by "
              << (g_relookHost != nullptr ? "the path test of " + g_relookHost->Name() : std::string("the group step's attempt end (c + MoveOf)")) << "; stray " << stray * 1e3 << " mm = |(c - c0) + move|, c - c0 ("
              << d.x * 1e3 << ", " << d.y * 1e3 << ", " << d.z * 1e3 << ") mm |" << d.Length() * 1e3 << "|, move (" << move.x * 1e3 << ", " << move.y * 1e3 << ", " << move.z * 1e3 << ") mm |" << move.Length() * 1e3
              << "|; bound " << q->reach * 1e3 << " mm, query " << q->ext * 1e3 << " mm, over the bound by " << (stray - q->reach) * 1e3 << " mm, rounding room " << room * 1e3 << " mm (k " << k << ")"
              << "; v at query ("<< q->vPrev.x << ", " << q->vPrev.y << ", " << q->vPrev.z << ") m/s; surfaces:";
            if (q->items != nullptr)
               for (const SurfaceContact &s : *q->items)
                  if (!s.outRow && s.r != nullptr)   // (contact table: free slots and rows out of the solve skipped)
                     o << " " << s.r->Name();
            o << "; terms: " << q->terms;
            PLOGW << o.str();
            q->relooked = true;
         }
      }
   }
   if (stray - q->ext <= room)   // inside the query's extent: its lists hold the point, nothing made again
      return false;
   const auto t0 = std::chrono::steady_clock::now();
   q->ext = 2.0 * stray;   // the factor 2 bounds the repeats; completeness comes from this check (design.md section 4)
   FinderRun(q, q->R + q->ext);   // (P2b: every item of the ball reads its object's faces in place, so the lists are refreshed before this evaluation measures)
   q->reqThis++;
   if (q->items != nullptr)   // an object the re-query found that is not among the ball's surfaces: recorded for engagement (re-engage: the group step joins it mid-step), counted once
      for (const int k : q->objs)
         if (std::none_of(q->items->begin(), q->items->end(), [k](const SurfaceContact &o) { return o.r != nullptr && !o.outRow && o.r->FinderObjIndex() == k; })
             && std::find(q->pend.begin(), q->pend.end(), k) == q->pend.end())
         {
            q->reqNew++;
            q->pend.push_back(k);
            q->pendAt.emplace_back(ContactProf::StageCur(), g_pplayer != nullptr ? (uint32_t)g_pplayer->m_time_msec : 0u);
            q->pendTested.push_back(0);
            g_joinPendAny = true;
         }
   q->reqNs += std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
   return true;
}

void ContactSurfaceHost::FinderTabTake(uint64_t &checks, uint64_t &fills, uint64_t &reads)
{
   checks = g_tab.rowChecks;
   fills = g_tab.rowFills;
   reads = g_tab.rowReads;
   g_tab.rowChecks = g_tab.rowFills = g_tab.rowReads = 0;
}

void ContactSurfaceHost::FinderTotals(const bool force)
{
   FinderIndex &g = g_finder;
   if (!force)
      g.cycle++;
   FinderP5Log(g.cycle);   // P5 counters (profile or check mode)
   if (NearCheckOn() && !force)   // the nearest-point check's running totals once a second of table time (VPX_FEATURE_NEAREST_CHECK=1)
   {
      static uint32_t nextNc = 0;
      const uint32_t nowNc = g_pplayer != nullptr ? g_pplayer->m_time_msec : 0;
      if (nowNc >= nextNc)
      {
         nextNc = nowNc + 1000;
         NearCheckLog(false);
      }
   }
   if (!g.on)
      return;
   const uint32_t now = g_pplayer != nullptr ? g_pplayer->m_time_msec : 0;
   if (!force && now < g.nextTotalsMs)
      return;
   g.nextTotalsMs = now + 1000;
   PatchCheckLog(false);   // patch check mode (VPX_PATCH_CHECK=1): running totals
   if (GroupStep::partFinderProf)   // the part finder's counters, running totals once a second of table time (VPX_CHECK_PROFILE or VPX_FINDER_CHECK)
      PLOGI << GroupStep::PartFinderReport();
   if (g.queries == 0)
      return;
   double reqNs = 0.0;
   g.reqNewObj = 0;
   for (const auto &e : g.balls)
   {
      reqNs += e.second.reqNs;
      g.reqNewObj += e.second.reqNew;
   }
   PLOGI << "Finder query totals: " << g.queries << " ball-cycle queries (" << g.noPrev << " with no previous velocity), objects found " << (double)g.objsFound / (double)g.queries << " and faces "
         << (double)g.facesFound / (double)g.queries << " per query; time per query mean " << g.qNs.sum / (double)g.qNs.n << " ns, p99 " << g.qNs.P(0.99) << ", worst " << g.qNs.worst
         << "; per query and object found mean " << (g.qObjNs.n > 0 ? g.qObjNs.sum / (double)g.qObjNs.n : 0.0) << " ns, p99 " << g.qObjNs.P(0.99) << ", worst " << g.qObjNs.worst << "; re-queries "
         << g.reqTotal << " in " << g.reqCycles << " of " << g.qCycles << " ball-cycles (" << (g.qCycles > 0 ? 100.0 * (double)g.reqCycles / (double)g.qCycles : 0.0) << " %), worst " << g.reqWorst
         << " in one ball-cycle, time " << reqNs << " ns in all; energy reach: trial points outside it " << g.trialOut << " (a solver trial, read with the cycle's list, no re-query), solved attempt ends outside it " << g.endOut
         << " (faults, re-queried), accepted positions outside it "
         << g.acceptedOut << " (faults); P2b: queries at engagement " << g.queriesAt << ", objects a re-query found that were not among the ball's surfaces " << g.reqNewObj
         << [&]() {   // re-engage: the mid-step joins
               std::ostringstream o;
               o << "; re-engage: mid-step joins " << g_join.joins << " (";
               for (const auto &e : g_join.byKind)
                  o << e.first << " " << e.second << " ";
               o << "), contacts joined " << g_join.items << " of which touching at a step's end in that cycle " << g_join.touched << ", attempts run again " << g_join.again << ", found inside at the step's start " << g_join.insideAtStart << ", pending never reached " << g_join.pendNever << ", not handled " << g_join.notHandled << ", over 8 joins in a step " << g_join.capHit;
               if (g_join.timed > 0)
                  o << ", join time " << g_join.ns * 1e-3 << " us in all over " << g.cycle << " cycles (" << g_join.ns * 1e-3 / (double)std::max<uint64_t>(g.cycle, 1) << " us per cycle)";
               if (g_join.cyclesTimed > 0)
                  o << "; join timing: setup " << g_join.ns * 1e-3 / (double)std::max<uint64_t>(g_join.joins, 1) << " us per join, re-run attempts " << g_join.reruns << " taking " << g_join.rerunNs * 1e-3 << " us in all ("
                    << g_join.rerunNs * 1e-3 / (double)std::max<uint64_t>(g_join.joins, 1) << " us per join), cycles with a join " << g_join.cyclesTimed << ", worst such cycle t=" << g_join.worstMs << ": group step " << g_join.worstSteps * 1e-3
                    << " us of which setup " << g_join.worstSetup * 1e-3 << " us, re-run " << g_join.worstRerun * 1e-3 << " us (" << g_join.worstReruns << " attempts)";
               return o.str();
            }()
         << [&]() {   // piece 4e: each read's per-cycle work (the old read's 0 with static_features = 1 outside the check and compare modes; the feature read's 0 with it 0)
               const ReadCounts &r = g_reads;
               const double cyc = (double)std::max<uint64_t>(g.cycle, 1);
               std::ostringstream o;
               o << "; reads per cycle (" << g.cycle << " cycles): old read: triangle-tree queries " << (double)r.triQ / cyc << ", face lists " << (double)r.faceLists / cyc << ", triangle probes "
                 << (double)r.triProbes / cyc << ", near passes " << (double)r.nearPasses / cyc << ", face tables " << (double)r.faceTables / cyc << " (totals " << r.triQ << " " << r.faceLists << " "
                 << r.triProbes << " " << r.nearPasses << " " << r.faceTables << "); feature read: feature queries " << (double)r.featQ / cyc << ", feature lists " << (double)r.featLists / cyc
                 << ", feature reads " << (double)r.featReads / cyc << " (totals " << r.featQ << " " << r.featLists << " " << r.featReads << ")"
                 << "; nearest reads by the tree (list not complete for the radius) " << g_nearTree.load() << "; room2 unpressed reads: exact in room " << g_room2[0].load()
                 << ", searched again " << g_room2[1].load() << ", dL kept " << g_room2[2].load() << ", none listed: searched (tree) " << g_room2[3].load() << ", not there " << g_room2[4].load()
                 << "; translating-mesh reads with no list (by the tree): stand-up " << CoreSurf::g_slideNoList[0].load() << ", drop target " << CoreSurf::g_slideNoList[1].load()
                 << "; sink faults " << GroupStep::FeatHitSinkFaults().load();   // (the hit sink's net, GroupStep::FeatHitSinkFault; target 0)
               // surface bundle A: each object's reads whose curvature sum took the guard (CurvReff), the total and the objects with any
               {
                  long long tot = 0;
                  std::ostringstream per;
                  for (const CoreSurf::Object &ob : CoreSurf::TheWorld().objs)
                     if (const long long n = ob.curvGuard.v.load(); n > 0)
                     {
                        tot += n;
                        per << " " << ob.name << " " << n;
                     }
                  o << "; static_curves: curvature-sum guard taken " << tot << " (objects:" << (tot > 0 ? per.str() : std::string(" none")) << ")";
                  long long cf = 0;   // brief_ring2 K: cone span ends not converged
                  for (const CoreSurf::Object &ob : CoreSurf::TheWorld().objs)
                     cf += ob.coneFail.v.load();
                  o << "; cone span ends not converged " << cf;
               }
               return o.str();
            }();
   if (ContactProf::CheckOn())   // FarStillFar's time (VPX_CHECK_PROFILE; diagnostics only)
   {
      const RubberContact::PathStats &p = RubberContact::pathStats;
      PLOGI << "Path test totals: FarStillFar calls with a skipped contact " << p.calls << ", time " << p.ns * 1e-3 << " us in all (" << (p.calls > 0 ? (double)p.ns / (double)p.calls : 0.0) << " ns per call, worst "
            << p.nsWorst << " ns)";
   }
   if (g_tab.checks > 0)   // P3a: the measurement tables
   {
      const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - g_tab.t0).count();
      const double nsPerTick = s > 0.0 ? s * 1e9 / (double)(__rdtsc() - g_tab.tsc0) : 0.0;
      PLOGI << "Finder table totals: " << g_tab.checks << " contact checks; faces measured " << (double)g_tab.fills / (double)g_tab.checks << " and table reads " << (double)g_tab.reads / (double)g_tab.checks
            << " per check (" << g_tab.fills << ", " << g_tab.reads << "); checks per ball, object and cycle median " << HistP(g_tab.perCyc, 0.5) << ", p90 " << HistP(g_tab.perCyc, 0.9) << ", worst "
            << g_tab.perCycWorst << "; time per check mean " << nsPerTick * (double)g_tab.tickSum / (double)g_tab.checks << " ns, p99 " << nsPerTick * 16.0 * (double)(HistP(g_tab.ticks, 0.99) + 1)
            << ", worst " << nsPerTick * (double)g_tab.tickWorst << " (" << nsPerTick << " ns per tick); check-mode table mismatches " << g_tab.mism << "; P3b near pass misses " << g_tab.nearMiss
            << ", probe answers differing " << g_tab.probeDiff << ", box tests " << g_tab.nearBox << "; near passes " << g_tab.passes << ", per pass: faces past the box "
            << (g_tab.passes > 0 ? (double)g_tab.nearVisit / (double)g_tab.passes : 0.0) << ", measured " << (g_tab.passes > 0 ? (double)g_tab.nearFills / (double)g_tab.passes : 0.0) << ", box tests "
            << (g_tab.passes > 0 ? (double)g_tab.nearBox / (double)g_tab.passes : 0.0) << ", handed over " << (g_tab.passes > 0 ? (double)g_tab.nearIn / (double)g_tab.passes : 0.0) << ", query list "
            << (g_tab.passes > 0 ? (double)g_tab.nearList / (double)g_tab.passes : 0.0) << "; rubber corners " << g_tab.cornerN << " checks, mean "
            << (g_tab.cornerN > 0 ? nsPerTick * (double)g_tab.cornerSum / (double)g_tab.cornerN : 0.0) << " ns, p99 " << nsPerTick * 16.0 * (double)(HistP(g_tab.cornerTicks, 0.99) + 1)
            << ", time " << nsPerTick * (double)g_tab.cornerSum * 1e-3 << " us in all; P3c edge slots: measured " << g_tab.efills << ", reads " << g_tab.ereads << ", check-mode edge mismatches " << g_tab.emism << "; cut B check-mode mismatches " << g_tab.cbMism;
      if (ContactProf::CheckOn())   // P3a profile (diagnostics only)
         ContactProf::CheckDump(g.cycle - ContactProf::CD().cyc0, nsPerTick);
      if (!g_tab.perObj.empty())   // P3b2: the 5 objects with the longest query list per pass (check or profile mode)
      {
         std::vector<std::pair<double, std::string>> v;
         for (const auto &e : g_tab.perObj)
            v.emplace_back(-(double)e.second.list / (double)e.second.passes, e.first);
         std::sort(v.begin(), v.end());
         std::ostringstream os;
         for (size_t i = 0; i < v.size() && i < 5; i++)
         {
            const FinderTabStats::ObjNear &o = g_tab.perObj[v[i].second];
            os << "; " << v[i].second << " passes " << o.passes << ", list " << (double)o.list / (double)o.passes << ", past the box " << (double)o.visit / (double)o.passes << ", ns per pass "
               << nsPerTick * (double)o.ticks / (double)o.passes;
         }
         PLOGI << "Finder near pass densest (" << g_tab.perObj.size() << " objects)" << os.str();
      }
   }
}

// ---- The shared finder, piece P2b: the query finds every static mesh contact ----

void ContactSurfaceHost::FinderQueryAt(const HitBall *const ball, const RubberContact::V3 &c, const double ballR, const double extM)
{
   FinderIndex &g = g_finder;
   if (!g.on)
      return;
   FinderBallQ &q = g.balls[ball];
   JoinLeftover(q);   // re-engage: an object recorded and never joined
   q.c0 = c;
   q.adds = 0;   // (re-centred: the seat's moves of a local c are not counted, the room is the check's end point's own rounding)
   q.addsLive = nullptr;
   q.R = ballR;
   q.reach = q.ext = extM;
   q.items = nullptr;
   FinderRun(&q, ballR + extM);
   g.queriesAt++;
}

void ContactSurfaceHost::FinderBindOne(const HitBall *const ball, SurfaceContact &it)
{
   FinderIndex &g = g_finder;
   if (!g.on)
      return;
   FinderBallQ &q = g.balls[ball];
   it.finderQ = &q;
   q.ball = ball;
   q.ver++;   // P3a: a rebind starts the ball's tables anew
   const int k = it.r->FinderObjIndex();
   if (k < 0)
      return;
   if (q.per.size() != g.objs.size())
      q.per.assign(g.objs.size(), std::vector<int>());
   it.qFaces = &q.per[k];
   it.qObj = k;
   if (k < (int)g.objs.size() && FeatOn(g.objs[k].host->m_coreObj))   // piece 4e: NoFaces reads the ball's feature list of the object
   {
      if (q.featPer.size() != g.objs.size())
         q.featPer.assign(g.objs.size(), std::vector<int>());
      it.qFeats = &q.featPer[k];
   }
   it.candR = q.R + q.reach;   // how far the list reaches from the query's centre (>= 0: a list is held; the cuts read it as their reach)
}

void ContactSurfaceHost::FinderBind(const HitBall *const ball, std::vector<SurfaceContact> &items, const bool cycleItems)
{
   if (!g_finder.on)
      return;
   for (SurfaceContact &it : items)
      if (it.r != nullptr && !it.outRow)   // (contact table: free slots and rows out of the solve skipped)
         FinderBindOne(ball, it);
   g_finder.balls[ball].items = cycleItems ? &items : nullptr;
}

bool ContactSurfaceHost::FinderPendAny()
{
   return g_joinPendAny;
}

void ContactSurfaceHost::FinderTakeReachable(const HitBall *const ball, const RubberContact::V3 &s0, const RubberContact::V3 &s1, const double R, std::vector<ContactHost *> &out)
{
   out.clear();
   FinderIndex &g = g_finder;
   if (!g.on)
      return;
   const auto f = g.balls.find(ball);
   if (f == g.balls.end() || f->second.pend.empty())
      return;
   FinderBallQ &q = f->second;
   // the step's path (the segment s0 -> s1 of the ball's centre) grown by the ball's radius, as a box: one that misses the object's box (its face tree's root) cannot touch it in this step
   const RubberContact::V3 lo(std::min(s0.x, s1.x) - R, std::min(s0.y, s1.y) - R, std::min(s0.z, s1.z) - R), hi(std::max(s0.x, s1.x) + R, std::max(s0.y, s1.y) + R, std::max(s0.z, s1.z) + R);
   size_t w = 0;
   for (size_t i = 0; i < q.pend.size(); i++)
   {
      const FinderObj &o = g.objs[q.pend[i]];
      if (lo.x <= o.hi.x && hi.x >= o.lo.x && lo.y <= o.hi.y && hi.y >= o.lo.y && lo.z <= o.hi.z && hi.z >= o.lo.z)
      {
         out.push_back(const_cast<ContactSurfaceHost *>(o.host));
         continue;
      }
      q.pend[w] = q.pend[i];   // pending: tested again at each later step of the cycle
      q.pendAt[w] = i < q.pendAt.size() ? q.pendAt[i] : std::make_pair(-1, 0u);
      q.pendTested[w] = 1;
      w++;
   }
   q.pend.resize(w);
   q.pendAt.resize(w);
   q.pendTested.resize(w);
   if (!out.empty() || w == 0)
      g_joinPendAny = std::any_of(g.balls.begin(), g.balls.end(), [](const auto &e) { return !e.second.pend.empty(); });
}

void ContactSurfaceHost::FinderJoinNote(const std::string &kind, const bool againAttempt, const bool insideAtStart, const double ns)
{
   if (!kind.empty())
   {
      g_join.joins++;
      g_join.byKind[kind]++;
   }
   g_join.again += againAttempt ? 1 : 0;
   g_join.insideAtStart += insideAtStart ? 1 : 0;
   if (ns > 0.0)
   {
      g_join.ns += ns;
      g_join.timed++;
   }
}

void ContactSurfaceHost::FinderJoinNotHandled(const HitBall *const ball, const std::string &host, const char *const why)
{
   g_join.notHandled++;
   if (g_join.logged < 20)
   {
      g_join.logged++;
      PLOGW << "Contact finder: ball " << (const void *)ball << " reached " << host << " beyond its predicted reach and it could not join the ball's step: " << why
            << " (not handled mid-cycle, a fault: the next cycle's query engages it), cycle " << g_finder.cycle;
   }
   if (!g_join.notified && g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
   {
      g_join.notified = true;
      g_pplayer->m_liveUI->PushNotification("Contact finder: a ball reached " + host + " beyond its predicted reach and it could not join the step (see vpinball.log)", 8000);
   }
}

void ContactSurfaceHost::FinderJoinTiming(const double setupNs, const double rerunNs, const long reruns, const double stepsNs)
{
   g_join.rerunNs += rerunNs;
   g_join.reruns += (uint64_t)reruns;
   g_join.cyclesTimed++;
   if (stepsNs > g_join.worstSteps)
   {
      g_join.worstSteps = stepsNs;
      g_join.worstSetup = setupNs;
      g_join.worstRerun = rerunNs;
      g_join.worstReruns = reruns;
      g_join.worstMs = g_pplayer != nullptr ? (uint64_t)g_pplayer->m_time_msec : 0;
   }
}

void ContactSurfaceHost::FinderJoinTouched(const int items, const int touched)
{
   g_join.items += (uint64_t)items;
   g_join.touched += (uint64_t)touched;
}

void ContactSurfaceHost::FinderJoinCapHit(const long n)
{
   g_join.capHit += (uint64_t)n;
   if (n > 0 && g_join.logged < 20)
   {
      g_join.logged++;
      PLOGW << "Contact finder: more than 8 mid-step joins in one group step (a fault): the step went on without the next, cycle " << g_finder.cycle;
   }
}

void ContactSurfaceHost::FinderHosts(const HitBall *const ball, std::vector<ContactHost *> &out)
{
   out.clear();
   FinderIndex &g = g_finder;
   if (!g.on)
      return;
   const FinderBallQ &q = g.balls[ball];
   for (const int k : q.objs)
      out.push_back(const_cast<ContactSurfaceHost *>(g.objs[k].host));
}

// contact table (KeepDesign 2.8b): the object tree over the mesh objects and the non-mesh items, built whole (between cycles: at the first cycle and when the lists change)
void ContactSurfaceHost::TableTree(const std::vector<TableBox> &items)
{
   FinderIndex &g = g_finder;
   g.others = items;
   const int n = (int)(g.objs.size() + g.others.size());
   g.nodes.clear();
   g.order.resize((size_t)n);
   for (int i = 0; i < n; i++)
      g.order[(size_t)i] = i;
   BuildTree(g.nodes, g.order, [&g](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { ObjBox(g, i, lo, hi); }, 0, n, 4);
   PLOGI << "Contact table: object tree built over " << g.objs.size() << " mesh objects and " << g.others.size() << " other items (non-mesh hosts and cord bands), " << g.nodes.size() << " nodes";
}

// contact table (KeepDesign 2.8c): a ball's one query of the cycle
size_t ContactSurfaceHost::TableQuery(const HitBall *const ball, const RubberContact::V3 &c, const double r, std::vector<ContactHost *> &hosts, std::vector<int> &bands)
{
   FinderIndex &g = g_finder;
   hosts.clear();
   bands.clear();
   thread_local std::vector<int> hit;
   hit.clear();
   QueryTree(g.nodes, g.order, [&g](const int i, RubberContact::V3 &lo, RubberContact::V3 &hi) { ObjBox(g, i, lo, hi); }, c, r * r, hit);
   std::sort(hit.begin(), hit.end());
   FinderBallQ *const q = g.on ? &g.balls[ball] : nullptr;
   if (q != nullptr)
   {
      q->candObjs.clear();
      q->candCycle = g.cycle;
      q->candAll = false;
   }
   const int nObj = (int)g.objs.size();
   for (const int k : hit)
   {
      if (k < nObj)
      {
         if (q != nullptr && g.objs[(size_t)k].host->m_enabled)
            q->candObjs.push_back(k);
         continue;
      }
      const TableBox &t = g.others[(size_t)(k - nObj)];
      if (!t.host->m_enabled)
         continue;
      if (t.band >= 0)
         bands.push_back(t.band);
      else
         hosts.push_back(t.host);   // (m_set.contact: the caller's filter, ContactSystem TablePart1 / GatherNonMesh)
   }
   return hit.size();
}

void ContactSurfaceHost::TableCandAll(const HitBall *const ball)
{
   FinderIndex &g = g_finder;
   if (!g.on)
      return;
   FinderBallQ &q = g.balls[ball];
   q.candCycle = g.cycle;
   q.candAll = true;
}

// P3a profile (diagnostics only, VPX_CHECK_PROFILE=1): one log line "Check profile" with the split of a contact check's time and the fit time = a + b fills + c reads
void ContactProf::CheckDump(const uint64_t cycles, const double nsPerTick)
{
   const CheckData &d = CD();
   if (d.n == 0 || cycles == 0)
      return;
   const double cyc = (double)cycles, k = nsPerTick;
   const auto fit = [&](const double sY, const double sYF, const double sYR, double &a, double &b, double &c) {   // least squares y = a + b F + c R (normal equations, Cramer)
      const double n = (double)d.n;
      const double m[3][3] = { { n, d.sF, d.sR }, { d.sF, d.sFF, d.sFR }, { d.sR, d.sFR, d.sRR } }, y[3] = { sY, sYF, sYR };
      const auto det = [](const double q[3][3]) { return q[0][0] * (q[1][1] * q[2][2] - q[1][2] * q[2][1]) - q[0][1] * (q[1][0] * q[2][2] - q[1][2] * q[2][0]) + q[0][2] * (q[1][0] * q[2][1] - q[1][1] * q[2][0]); };
      const double D = det(m);
      double r[3];
      for (int col = 0; col < 3; col++)
      {
         double q[3][3];
         for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
               q[i][j] = j == col ? y[i] : m[i][j];
         r[col] = D != 0.0 ? det(q) / D : 0.0;
      }
      a = r[0] * k; b = r[1] * k; c = r[2] * k;
   };
   double ta, tb, tc, la, lb, lc;
   fit(d.sT, d.sTF, d.sTR, ta, tb, tc);
   fit(d.sL, d.sLF, d.sLR, la, lb, lc);
   std::ostringstream o;
   o << "Check profile: " << cycles << " cycles; table checks " << (double)d.n / cyc << " per cycle, whole " << (double)d.whole * k / cyc * 1e-3 << " us/cycle (" << (double)d.whole * k / (double)d.n
     << " ns/check); no-table checks " << (double)d.nNoTab / cyc << " per cycle, " << (double)d.wholeNoTab * k / cyc * 1e-3 << " us/cycle; split us/cycle: inside " << (double)d.inside * k / cyc * 1e-3
     << ", table begin " << (double)d.begin * k / cyc * 1e-3 << ", face loops in checks " << (double)d.loop * k / cyc * 1e-3 << " (" << (double)d.loops / cyc << " loops, " << (double)d.loopFaces / cyc
     << " faces looped per cycle), loops outside checks " << (double)d.loopOut * k / cyc * 1e-3 << " (" << (double)d.loopFacesOut / cyc << " faces); fills " << (double)d.fills / cyc << ", reads "
     << (double)d.reads / cyc << " per cycle; fit whole ns = " << ta << " + " << tb << " fills + " << tc << " reads; fit loops ns = " << la << " + " << lb << " fills + " << lc << " reads; by stage (probe/patch/arrival checks per cycle, us/cycle):";
   static const char *const nm[StCount] = { "other", "GroupShape", "LoadState", "EngageNear", "EngageImpl", "WriteBack", "ReleaseTest" };
   for (int st = 0; st < StCount; st++)
      if (d.st[st][0] + d.st[st][1] + d.st[st][2] > 0)
         o << " " << nm[st] << " " << (double)d.st[st][0] / cyc << "/" << (double)d.st[st][1] / cyc << "/" << (double)d.st[st][2] / cyc << " "
           << (double)(d.stT[st][0] + d.stT[st][1] + d.stT[st][2]) * k / cyc * 1e-3;
   o << "; P3c BarsTriangles " << (double)d.barsN / cyc << " calls, " << (double)(d.bars + d.barsCorner) * k / cyc * 1e-3 << " us/cycle (rubber corners " << (double)d.barsCorner * k / cyc * 1e-3
     << "), edges measured " << (double)d.eFills / cyc << " of " << (double)d.eReads / cyc << " requested per cycle";
   PLOGI << o.str();
   // mc-cost profile (diagnostics only): BarsTriangles split and per object
   const auto us = [&](const uint64_t t) { return (double)t * k / cyc * 1e-3; };
   std::ostringstream b;
   b << "Bars split us/cycle: probe " << us(d.bProbe) << ", face pass " << us(d.bFace) << ", edge pass " << us(d.bEdge) << ", MergeBars " << us(d.bMerge) << ", Finish " << us(d.bFinish)
     << ", whole " << us(d.bars + d.barsCorner) << "; calls per cycle " << (double)d.barsN / cyc << ": end after probe " << (double)d.bRetProbe / cyc << ", fewer than 2 nodes " << (double)d.bRetNodes / cyc
     << ", one peak " << (double)d.bOnePeak / cyc << ", more peaks " << (double)d.bMulti / cyc << "; per call past the probe: candidates "
     << (double)d.bCand / (double)std::max<uint64_t>(1, d.barsN - d.bRetProbe) << ", face nodes " << (double)d.bFaceNodes / (double)std::max<uint64_t>(1, d.barsN - d.bRetProbe)
     << ", nodes at merge " << (double)d.bNodes / (double)std::max<uint64_t>(1, d.bOnePeak + d.bMulti) << "; cut B per cycle: skipped " << (double)d.cbSkip / cyc << ", full law " << (double)d.cbFull / cyc;
   std::vector<std::pair<uint64_t, std::string>> v;
   uint64_t tObj = 0;
   for (const auto &e : g_tab.perObj)
   {
      v.emplace_back(e.second.bars.t, e.first);
      tObj += e.second.bars.t;
   }
   std::sort(v.rbegin(), v.rend());
   b << "; objects named " << us(tObj) << " us/cycle of it; top:";
   for (size_t i = 0; i < v.size() && i < 10; i++)
   {
      const ObjBars &ob = g_tab.perObj[v[i].second].bars;
      b << " " << v[i].second << " " << us(ob.t) << " us/cycle, " << (double)ob.n / cyc << " calls, " << (double)ob.cand / (double)std::max<uint64_t>(1, ob.n) << " cand/call, "
        << (double)ob.nodes / (double)std::max<uint64_t>(1, ob.n) << " face nodes/call, " << (double)ob.full / cyc << " full-law calls;";
   }
   PLOGI << b.str();
}

ContactProf::ObjBars *ContactProf::ObjBarsOf(void *objStats)   // mc-cost profile (diagnostics only)
{
   return objStats != nullptr ? &static_cast<FinderTabStats::ObjNear *>(objStats)->bars : nullptr;
}
