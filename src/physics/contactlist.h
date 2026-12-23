#pragma once
// contact identity piece 2b-1 (docs/unified-physics/ContactIdentityDesign.md 5.2, 5.5, section 8 P0 RESULTS (a) and P2; P6Design.md 3.2-3.3; brief runs/2026-12-09-lead28/
// brief_cidp2b1.md): a static surface's contacts, formed and matched at events into the ball's list. A contact is where the ball presses the surface: the pressed held surfaces
// of one read chained through its pressed links (a crease edge pressed between two pressed regions joins them; a ring span is one contact, it joins nothing). Matched to the
// last accepted step's contacts by continuity (P6Design 3.2), a join or a split by the parallel rule on the memory (3.3). Piece 2b-1 forms, matches and traces only: nothing
// reads the list for a force yet (2b-2 the push, 2b-3 the friction from it)
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include "physics/rubbercontact.h"

namespace ContactList
{
   using V3 = RubberContact::V3;
   // the kind of one pressed held surface: a flat region's face, a convex edge's round, a convex corner's cap, a crease edge between two pressed regions (the read's hump: the
   // pressed link), a groove's cylinder, a curved feature (an author's cone), a ring span (a circle edge's touching span, summed over its nodes)
   enum NodeKind { kRegion = 0, kEdge = 1, kCorner = 2, kHump = 3, kGroove = 4, kCurve = 5, kRing = 6 };
   // one pressed held surface of a read (the held read's or the full read's node, before MergeBars): its id (the read's piece id: CoreSurf::kFeatPiece + feature, a ring span its
   // RingPieceId), kind, own depth d (m, > 0), normal n (surface -> ball centre), gradient length g (1; a ring span its sum's |grad D|) and point p (its nearest point, c - n (R - d))
   struct Node
   {
      int id = 0, kind = 0;
      double d = 0.0, g = 1.0;
      V3 n, p;
      V3 nr;   // part_contacts (brief_hinges2): its normal in the frame of p (a hinge side's body frame; every other read: n itself, HitNodes)
      int ring = 0;   /* TEMP ring1: a rim cell's node, or a celled ring span's own (Pressed::spans, Hit::sp): its curved feature + 1; 0 every other node */
   };
   // a pressed link of the read: nodes a and b (indices into its node list) touch on the surface (a hump and each of its two regions)
   struct Link
   {
      int a = 0, b = 0;
   };
   // the read's pressed nodes and links, written by the static feature read's tail (contactsurfacehost.cpp FeaturePressed), copied into the hit (GroupStep::Hit::nd, lk) by the
   // static surface's probe (contactsystem.cpp ProbeTail), which empties it before each read; thread-local, capacity reused
   struct Pressed
   {
      std::vector<Node> nodes;
      std::vector<Link> links;
      std::vector<Node> spans;   /* TEMP ring1: Hit::sp for a read not writing the hit in place */
   };
   constexpr int kSpanPush = 1 << 30; /* TEMP ring1: added to a celled span's piece id for its pushing contact: a span and a cell of one feature share RingPieceId's range, and no held link or patch piece names this one */
   inline Pressed &PressedNodes()
   {
      thread_local Pressed v;
      return v;
   }
   // contact identity 2b-1 matching by adjacency (brief_cidp2b1m, user 2026-12-12): the held set's links, the pairs of held surfaces that touch on the surface (an edge and each
   // of its regions, a corner and each of its edges; both held), as read piece ids (smaller first, sorted, once): written by the held set's build (CoreSurf::HeldSetReach, at
   // an event), copied into the item's record (GroupStep::CompactRec::links) by CompactBegin, which empties it before; thread-local, capacity reused
   inline std::vector<std::pair<int, int>> &HeldLinks()
   {
      thread_local std::vector<std::pair<int, int>> v;
      return v;
   }
   // one held surface of a contact (id and kind: a crease edge's hump and the same edge's convex round are two surfaces)
   struct Surf
   {
      int id = 0, kind = 0;
      bool operator==(const Surf &o) const { return id == o.id && kind == o.kind; }
      bool operator<(const Surf &o) const { return id != o.id ? id < o.id : kind < o.kind; }
   };
   // one contact of the ball's list (ContactIdentityDesign 5.5; P6Design 3.1's state, the part piece 2b-1 carries): a number that follows it while it lives (traced), its surfaces
   // (sorted), its deepest surface's point, normal and depth and the ball's centre at the last accepted step's end; its friction memory (the stretch xi, the rolling and twist
   // angles ra, the stiffnesses kt, kr, kw they were stored at, 0 none; its friction_edge grip / slip record sm): carried by the matching, written at each accepted step's end
   // from its friction group's end (2b-3, GroupStep::ContactListAccept). how: how it came at its last event (trace):
   // '=' the same surfaces, 'a' the only one before and now, sharing or linked (P6Design 3.2 a), 'c' its surfaces shared with one contact before, 'J' a join, 'S' a split,
   // 'p' by its point among the linked ones (3.2 b), 'B' born
   struct Entry
   {
      int serial = 0;
      std::vector<Surf> surfs;
      V3 p, n, c;
      V3 nr;   // (brief_hinges2: its normal in the frame of p and c, the node's nr; n world)
      double d = 0.0;
      V3 xi;
      RubberContact::RollAngle ra;
      double kt = 0.0, kr = 0.0, kw = 0.0;
      RubberContact::SlipMem sm;
      char how = 'B';
   };
   // the contact holds a surface of read piece id (a read's patch piece: its id, whatever its kind; surfaces sorted by id)
   inline bool HasId(const Entry &e, const int id)
   {
      const auto it = std::lower_bound(e.surfs.begin(), e.surfs.end(), id, [](const Surf &s, const int v) { return s.id < v; });
      return it != e.surfs.end() && it->id == id;
   }
   // the springs' stored energy of a list (each at the stiffness its memory was stored at, J): shear sum 1/2 kt |xi|^2; roll: rolling 1/2 kr |th|^2 + twist 1/2 kw tw^2
   inline double StoredE(const std::vector<Entry> &l, const bool roll)
   {
      double s = 0.0;
      for (const Entry &e : l)
         s += roll ? 0.5 * e.kr * e.ra.th.Dot(e.ra.th) + 0.5 * e.kw * e.ra.tw * e.ra.tw : 0.5 * e.kt * e.xi.Dot(e.xi);
      return s;
   }
   // a contact's memory released (its springs let go: their energy lost)
   inline void Release(Entry &e)
   {
      e.xi = V3();
      e.ra = RubberContact::RollAngle();
      e.kt = e.kr = e.kw = 0.0;
      e.sm = RubberContact::SlipMem();
   }
   // the contacts of one read: its nodes chained through its links (union-find: one contact per connected set, MergeBars' patches as they are grouped), each contact's surfaces
   // sorted, its deepest node's point, normal and depth (the first on equal depths), c the ball's centre; the contacts in the order of their first surface (the held read and the
   // full read list the same nodes in other orders: the same contacts)
   // (nd, lk: any lists indexed by [], the hit's InList or a vector)
   template <class NL, class LL> inline void Form(const NL &nd, const int nn, const LL &lk, const int nl, const V3 &c, std::vector<Entry> &out)
   {
      thread_local std::vector<int> parent, slot;
      out.clear();
      parent.resize((size_t)nn);
      for (int i = 0; i < nn; i++)
         parent[(size_t)i] = i;
      const auto find = [&](int x) { while (parent[(size_t)x] != x) x = parent[(size_t)x] = parent[(size_t)parent[(size_t)x]]; return x; };
      for (int j = 0; j < nl; j++)
      {
         const int a = find(lk[j].a), b = find(lk[j].b);
         if (a != b)
            parent[(size_t)std::max(a, b)] = std::min(a, b);
      }
      slot.assign((size_t)nn, -1);
      for (int i = 0; i < nn; i++)
      {
         const int r = find(i);
         if (slot[(size_t)r] < 0)
         {
            slot[(size_t)r] = (int)out.size();
            out.emplace_back();
            out.back().d = -1.0;
         }
         Entry &e = out[(size_t)slot[(size_t)r]];
         e.surfs.push_back({ nd[i].id, nd[i].kind });
         if (nd[i].d > e.d)
         {
            e.d = nd[i].d;
            e.n = nd[i].n;
            e.nr = nd[i].nr;
            e.p = nd[i].p;
         }
      }
      for (Entry &e : out)
      {
         std::sort(e.surfs.begin(), e.surfs.end());
         e.c = c;
      }
      std::sort(out.begin(), out.end(), [](const Entry &a, const Entry &b) { return a.surfs.front() < b.surfs.front(); });
   }
   // v turned into the plane of normal n, its length kept (the memory's turn); none where v lies along n
   inline V3 Turn(const V3 &v, const V3 &n)
   {
      const double l0 = v.Length();
      const V3 p = v - n * v.Dot(n);
      const double lp = p.Length();
      return lp > 1e-300 ? p * (l0 / lp) : V3();
   }
   inline bool Shares(const Entry &a, const Entry &b)   // (sorted surfaces: any in common)
   {
      size_t i = 0, j = 0;
      while (i < a.surfs.size() && j < b.surfs.size())
      {
         if (a.surfs[i] == b.surfs[j])
            return true;
         if (a.surfs[i] < b.surfs[j])
            i++;
         else
            j++;
      }
      return false;
   }
   // a surface of a is linked to one of b's in the held set (links: HeldLinks' pairs, sorted)
   inline bool Linked(const Entry &a, const Entry &b, const std::vector<std::pair<int, int>> &links)
   {
      for (const Surf &u : a.surfs)
         for (const Surf &v : b.surfs)
            if (std::binary_search(links.begin(), links.end(), std::make_pair(std::min(u.id, v.id), std::max(u.id, v.id))))
               return true;
      return false;
   }
   // a surface of e is linked to read piece id in the held set (links: HeldLinks' pairs, sorted)
   inline bool LinkedId(const Entry &e, const int id, const std::vector<std::pair<int, int>> &links)
   {
      for (const Surf &u : e.surfs)
         if (std::binary_search(links.begin(), links.end(), std::make_pair(std::min(u.id, id), std::max(u.id, id))))
            return true;
      return false;
   }
   inline double Angle(const V3 &a, const V3 &b) { return std::acos(std::max(-1.0, std::min(1.0, a.Dot(b)))); }
   // what an event did (the trace's counts)
   struct Counts
   {
      int same = 0, kept = 0, join = 0, split = 0, point = 0, born = 0, ended = 0;
   };
   // matches the read's contacts cur (Form) to the list's contacts before, at the last accepted step's end (P6Design 3.2, 3.3), and writes each one's number and memory.
   // The same surfaces as before, contact by contact: no event ('=', numbers updated in place). Else an event. A contact continues one before only onto the same surface or one
   // linked to it in the held set (links: the item's record's HeldLinks; brief_cidp2b1m, user 2026-12-12): one before and one now that share a surface or are linked: the same
   // contact (3.2 a). Otherwise a contact that shares surfaces with contacts before (the dent's surfaces, ContactIdentityDesign 2) continues the one it shares with ('c'), joins
   // several ('J': the parallel rule (k1 x1 + k2 x2) / (k1 + k2) per spring, each turned into its plane with its length kept, the stiffnesses added) or is one of a contact's parts
   // ('S'). A contact before whose surfaces go to several now (a split, finding F1 of runs/2026-12-13-lead/log.md) shares its stored stiffness among them in proportion to
   // their own start stiffness (k0: per contact now its shear, rolling and twist stiffness at its start depth, as its next step takes it; null or all 0: equal shares), each
   // part taking its stretch turned into its plane, length kept, at its share: the parts' springs hold at most what it held (by spring, 1/2 k |x|^2 summed over the shares; a
   // join of shares by the parallel rule only loses). The patch rule onto each contact's own stiffness is its step's (GroupStep's memory rule); one that shares none
   // takes, among the contacts before that no other took and that are linked to it, the one whose point, moved by the ball's tangential move since, lies nearest its own, if its
   // normal is nearer than half the angle to the next nearest such one's (3.2 b, 'p'), else it is born ('B': no memory). A contact before that nothing took has ended (its memory
   // released by the parallel rule: energy only lost). Returns the counts
   inline Counts Match(const std::vector<Entry> &before, std::vector<Entry> &cur, const V3 &cNow, const std::vector<std::pair<int, int>> &links,
                       const std::vector<std::array<double, 3>> *const k0 = nullptr)
   {
      Counts n;
      const size_t nb = before.size(), nc = cur.size();
      int next = 1;
      for (const Entry &b : before)
         next = std::max(next, b.serial + 1);
      const auto take = [](Entry &e, const Entry &b) {
         e.serial = b.serial;
         e.xi = Turn(b.xi, e.n);
         e.ra.th = Turn(b.ra.th, e.n);
         e.ra.tw = b.ra.tw;
         e.kt = b.kt;
         e.kr = b.kr;
         e.kw = b.kw;
         e.sm = b.sm;
      };
      bool same = nb == nc;
      for (size_t i = 0; same && i < nc; i++)
         same = before[i].surfs == cur[i].surfs;
      if (same)
      {
         for (size_t i = 0; i < nc; i++)
         {
            take(cur[i], before[i]);
            cur[i].how = '=';
            n.same++;
         }
         return n;
      }
      if (nb == 1 && nc == 1 && (Shares(cur[0], before[0]) || Linked(cur[0], before[0], links)))
      {
         take(cur[0], before[0]);
         cur[0].how = 'a';
         n.kept++;
         return n;
      }
      thread_local std::vector<int> kids, given;   // per contact before: the contacts now that share its surfaces; whether its number is given
      kids.assign(nb, 0);
      given.assign(nb, 0);
      thread_local std::vector<std::array<double, 3>> ks;   // per contact before: its parts' start stiffnesses summed (the shares' denominators)
      ks.assign(nb, std::array<double, 3> { 0.0, 0.0, 0.0 });
      for (size_t i = 0; i < nc; i++)
         for (size_t j = 0; j < nb; j++)
            if (Shares(cur[i], before[j]))
            {
               kids[j]++;
               for (int s = 0; s < 3 && k0 != nullptr; s++)
                  ks[j][(size_t)s] += (*k0)[i][(size_t)s];
            }
      static const bool oneGrip = []() { const char *const e = getenv("VPX_TEMP_ONEGRIP"); return e != nullptr && atoi(e) == 1; }(); /* TEMP onegrip (SimplicityCheck 3): one memory goes on in one contact, nothing is shared out */
      if (oneGrip) /* TEMP onegrip: deepest contact first: it goes on with the stiffest one before that no other took, sharing a surface with it or, none, linked to it; else no stretch */
      { /* TEMP onegrip */
         std::vector<char> done(nc, 0); /* TEMP onegrip */
         for (size_t r = 0; r < nc; r++) /* TEMP onegrip */
         { /* TEMP onegrip */
            size_t i = nc; /* TEMP onegrip */
            for (size_t q = 0; q < nc; q++) /* TEMP onegrip */
               if (!done[q] && (i == nc || cur[q].d > cur[i].d)) /* TEMP onegrip */
                  i = q; /* TEMP onegrip */
            done[i] = 1; /* TEMP onegrip */
            Entry &e = cur[i]; /* TEMP onegrip */
            int parents = 0, split = 0, best = -1; /* TEMP onegrip */
            for (size_t j = 0; j < nb; j++) /* TEMP onegrip */
            { /* TEMP onegrip */
               const bool sh = Shares(e, before[j]); /* TEMP onegrip */
               parents += sh ? 1 : 0; /* TEMP onegrip */
               split = split || (sh && kids[j] > 1) ? 1 : 0; /* TEMP onegrip */
               if (!given[j] && (sh || (kids[j] == 0 && Linked(e, before[j], links))) && (best < 0 || (sh && !Shares(e, before[(size_t)best])) || (sh == Shares(e, before[(size_t)best]) && before[j].kt > before[(size_t)best].kt))) /* TEMP onegrip */
                  best = (int)j; /* TEMP onegrip */
            } /* TEMP onegrip */
            if (best >= 0) /* TEMP onegrip */
            { /* TEMP onegrip */
               take(e, before[(size_t)best]); /* TEMP onegrip */
               given[(size_t)best] = 1; /* TEMP onegrip */
            } /* TEMP onegrip */
            else /* TEMP onegrip */
               e.serial = next++; /* TEMP onegrip: (Form's: no stretch, no stiffness) */
            e.how = parents > 1 ? 'J' : split ? 'S' : parents == 1 ? 'c' : best >= 0 ? 'p' : 'B'; /* TEMP onegrip: (the names the counts and the caller know) */
            (parents > 1 ? n.join : split ? n.split : parents == 1 ? n.kept : best >= 0 ? n.point : n.born)++; /* TEMP onegrip */
         } /* TEMP onegrip */
         for (size_t j = 0; j < nb; j++) /* TEMP onegrip */
            n.ended += kids[j] == 0 && !given[j] ? 1 : 0; /* TEMP onegrip */
         return n; /* TEMP onegrip */
      } /* TEMP onegrip */
      const auto share = [&](const size_t j, const size_t i, const int s) {   // contact i's share of contact j's stiffness s (0 shear, 1 rolling, 2 twist)
         return ks[j][(size_t)s] > 0.0 ? (*k0)[i][(size_t)s] / ks[j][(size_t)s] : 1.0 / kids[j];
      };
      for (size_t i = 0; i < nc; i++)
      {
         Entry &e = cur[i];
         int parents = 0, first = -1;
         double wt = 0.0, wr = 0.0, ww = 0.0, stw = 0.0;
         V3 sx, sth;
         for (size_t j = 0; j < nb; j++)
            if (Shares(e, before[j]))
            {
               const Entry &b = before[j];
               parents++;
               if (first < 0)
                  first = (int)j;
               const double kt = b.kt * share(j, i, 0), kr = b.kr * share(j, i, 1), kw = b.kw * share(j, i, 2);   // (its share of each stored stiffness)
               sx = sx + Turn(b.xi, e.n) * kt;
               sth = sth + Turn(b.ra.th, e.n) * kr;
               stw += b.ra.tw * kw;
               wt += kt;
               wr += kr;
               ww += kw;
            }
         if (parents == 0)
            continue;
         if (parents == 1 && kids[(size_t)first] == 1)
            take(e, before[(size_t)first]);
         else
         {
            e.sm = before[(size_t)first].sm;   // (friction_edge: the first's record)
            e.xi = wt > 0.0 ? sx * (1.0 / wt) : V3();
            e.ra.th = wr > 0.0 ? sth * (1.0 / wr) : V3();
            e.ra.tw = ww > 0.0 ? stw / ww : 0.0;
            e.kt = wt;
            e.kr = wr;
            e.kw = ww;
         }
         e.how = parents > 1 ? 'J' : kids[(size_t)first] > 1 ? 'S' : 'c';
         (parents > 1 ? n.join : kids[(size_t)first] > 1 ? n.split : n.kept)++;
         e.serial = 0;   // (the first parent's number, if no part before took it)
         for (size_t j = 0; j < nb && e.serial == 0; j++)
            if (Shares(e, before[j]) && !given[j])
            {
               given[j] = 1;
               e.serial = before[j].serial;
            }
         if (e.serial == 0)
            e.serial = next++;
      }
      for (size_t i = 0; i < nc; i++)   // (3.2 b: a contact that shares no surface, among those before linked to it)
      {
         Entry &e = cur[i];
         bool shares = false;
         for (size_t j = 0; j < nb && !shares; j++)
            shares = Shares(e, before[j]);
         if (shares)
            continue;
         int j1 = -1, j2 = -1;
         double r1 = 0.0, r2 = 0.0;
         for (size_t j = 0; j < nb; j++)
         {
            if (kids[j] > 0 || given[j] || !Linked(e, before[j], links))
               continue;
            const Entry &b = before[j];
            const V3 mv = cNow - b.c, pm = b.p + mv - b.nr * mv.Dot(b.nr);   // (points, centres and nr in one frame: a part's rest or body frame)
            const double r = (pm - e.p).Length();
            if (j1 < 0 || r < r1)
            {
               j2 = j1;
               r2 = r1;
               j1 = (int)j;
               r1 = r;
            }
            else if (j2 < 0 || r < r2)
            {
               j2 = (int)j;
               r2 = r;
            }
         }
         if (j1 >= 0 && (j2 < 0 || Angle(e.n, before[(size_t)j1].n) <= 0.5 * Angle(e.n, before[(size_t)j2].n)))
         {
            take(e, before[(size_t)j1]);
            given[(size_t)j1] = 1;
            e.how = 'p';
            n.point++;
         }
         else
         {
            e.serial = next++;
            e.how = 'B';
            n.born++;
         }
      }
      for (size_t j = 0; j < nb; j++)
         n.ended += kids[j] == 0 && !given[j] ? 1 : 0;
      return n;
   }
}
