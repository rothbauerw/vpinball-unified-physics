# Step-start list: one shared rule for every object (lead 37, 2026-12-15; DRAFT, for review with the user section by section)
Where it came from: HeldReadDesign 5 P3 ENTRIES and 6 Q3; the user's rules of 2026-12-15 (lead 37 log, runs/2026-12-15-lead37-flip/log.md).
Tags: [code] read at 967fe05cb; [meas] measured, with its run; [inf] reasoned only; [prop] proposed.

## 1. What the list is for [physics] (AGREED by the user 2026-12-16)
- The agreed step rule (ContactIdentityDesign 8, P0 (f)): a step ends when any surface near the ball starts to press it, so the ball never goes through one.
- Contacts are tracked one per pressed place, not per object (ContactIdentityDesign 5.5; user 2026-12-16).
- So every surface near the ball is watched the same way: its gap and closing speed at the step's start (groupstep.h 7104-7105 [code]).
- Surfaces near the ball are chosen once per cycle; inside the cycle only their gaps are measured (user 2026-12-16).
- The 'list' is only the pieces of an object the ball is already pressing. On an outward-only (convex) object it is always empty: the ball has one nearest
  point on it, so a second press can never start there; sliding from a flat side onto a round tip is the same press moving.
- A second press on one object can start only at an inside corner (two faces meeting inward) or between two separate bodies in one object (two posts in one mesh).
- A piece's gap counts only where its nearest point to the ball is its own; else a piece beside the pressed one reads as pressed where they share an edge.

## 2. Today [code] (AGREED by the user 2026-12-16)
- The list is read in one place: the step rule, at each step's start (groupstep.h 7103-7105).
- Each piece's gap is already a direct formula measured to the real piece: a face only where the ball is over it, an edge only between its ends, a corner,
  a curve (FeatureStepPieces, contactsurfacehost.cpp 1015-1120).
- Two more entries exist only when one object is pressed in two places: the unpressed edge between the two, and the low point between them
  (ridges and passes; passes are written only at 2 or more pressed places, rubbercontact.h 1076-1077).
- Every kind that builds a list uses that one formula; a moving part first puts the ball's centre in its own frame (PartStepEntries). Only the timing differs:
  - once per step, at its start: fixed meshes, stand-up and drop targets (EntriesOf, contactsystem.cpp 2602; SlideMesh::StartEntries, contactmovingpart.h 275);
  - on every read, only the step start's copy used: gates, spinners, wire switches, flipper (hingegroup.h 440; contactbatpart.h 559);
  - never: jet bumpers, plunger, disc, bands, ball pairs.
- Cost on the flipper [meas, runs/2026-12-15-lead34/batprof2.md]: about a quarter of each read (136 of 519 ns), about 18 reads per ms while a ball touches it.
- At a step's end the touch check updates each entry's gap: its start gap plus the ball's move along the start normal, less the part's move (groupstep.h 7284).
  Exact for a flat face; for an edge, corner or curve it is the gap to a flat plane through the start's nearest point, which can read 0 or less with nothing
  there (the fault the user named 2026-12-15). The next step's start then works every gap out again by the formula, at the same ball position.
- Outward-only objects build it too, though it is always empty there [inf: one nearest point; code: one pressed place gives no edge or low-point entry].
- Load marks of in / out exist but nothing in play reads them: leftovers of the old triangle read (fold sides, turned-part turns, ring sides).

## 3. The rule [prop] (AGREED by the user 2026-12-16)
a. At load, every object is marked outward-only or not, by one shared test (section 4). A moving part's surfaces are each tested in the part's own frame.
b. Outward-only: no list, ever. Nothing is built or measured for it.
c. Not outward-only: the list's pieces are chosen once per cycle: the object's pieces within reach of the ball this cycle (the held set, which exists
   already). A fine mesh is covered: reach decides, not which faces are neighbours.
d. Gaps are measured by one shared function, as the true distance to the real piece (today's formula), at two points only (user 2026-12-16, changed: 'the goal is to
   not recalculate anything we've already calculated'; shared code measures in one place, never at the end one time and the start the next):
   - each solve's end: the touch check judges every solve, kept or retried, so it measures what it needs there; when the solve is kept, the rest is measured at that same
     end; a retried solve's gaps are dropped, the kept solve's carry to the next step;
   - a cycle's start: only what changed since the last cycle (the table script runs only between cycles: a ball placed, a part moved; pieces new to this cycle's list);
     every other gap carries over from the previous cycle's last kept solve, pieces that left the list are dropped.
   No other step start measures anything. The touch check reads the measured gaps; it does not decide whether they are measured.
e. The edge and low point between two pressed places come from the step's last accepted read, which the next step already reuses (no new read).
f. No read builds a list: not the end read, the middle read or any solver round (no round reads it [code, lead 36]).
g. Every part kind takes this one path. A part with no list today that fails the test gets a notice on screen and a to-do line (rule 8).

## 4. Which surfaces are outward-only [prop] (AGREED by the user 2026-12-16; changed the same day: our own parts declared by kind, author shapes by a cheap test)
- 'Object' here is one surface (one shape table): the flipper's rubber and its plastic top are two, each watched on its own (section 1).
- The law: a surface is outward-only when, at every point of it, the whole surface lies behind the tangent plane there, seen from the side the ball can be on.
- Our own parts, declared by kind (built by our code from a few settings; any valid settings give an outward-only shape) (user 2026-12-16): flipper rubber
  (outside; its inside is the plastic body) and plastic top; spinner and gate plates when one flat quad (both sides; a plate with a bend, e.g. 15 deg, is
  several quads and keeps its list: on the bend's inner side a ball presses both flats at once, each 13.5 x tan 7.5 deg = 1.8 mm from the fold; user 2026-12-16); plunger and auto plunger tips; each auto plunger
  fork side as its own surface; jet bumper ring (outside; the body fills its middle) and skirt; button caps; rollover stars (built round, without points).
  [code: plunger tip and button from our settings, plungerrod.h 150-157, buttoncap.h 160-181] [meas: today's turned-shape check logs 'convex' for skirt,
  ring, plunger tip, star and button on every recent load: 93, 93, 31, 18, 18 loads, runs/2026-12-1[45]-*/vpinball.log].
- Author shapes, one pass at load:
  - a wall: outward-only if its drawn outline turns the same way at every corner. Every wall is taken as closed, its bottom included (user 2026-12-16;
    the code builds a bottom face only when the author ticks 'bottom solid', parts/surface.cpp 251-255; this changes the test only, not the faces);
  - a mesh: outward-only if closed, in one piece, wound one way, and every fold turns outward (the fold sides LinkFaces already builds at load, unused today);
    an open edge lying on the playfield counts as closed (the ball cannot get under the playfield; user 2026-12-16); otherwise an open mesh only if it is
    one flat sheet. [meas, Gorgar load 12-16: 47 of 53 walls and 19 of 95 primitives have open edges.]
- Everything else is not outward-only and keeps its list (safe): rubbers round posts, ramps, cut rims, grooves, cups, any shape not covered above.
- Logged per surface: outward-only or not, and why not.

## 5. What breaks (DevelopmentRules 7) [inf] (AGREED by the user 2026-12-16)
- A surface wrongly marked outward-only: a second press found late, a step into a face. Checked once, in the first build's test (not on every load: it tests
  our code, it fixes nothing; user 2026-12-16): sample ball centres round every marked surface on the test tables, at most one piece nearest (VPX_FINDER_CHECK).
- A mesh that passes through itself could pass the fold test and not be outward-only. Rare; not checked whether any table has one [inf].
- A flipper with no plastic top (today a notice: 'no top fits'): the ball can get over its middle, so its rubber is not declared outward-only and keeps a list.
- A gap carried from a step that was not kept (a halving, a go-back): only the accepted end's gaps carry on; they are kept state, so they go in the step's
  snapshot (ModelStandards trap: state outside the snapshot) [prop].
- A ball faster than the cycle's reach: the same limit as today's held set (EngineDesign 8.2), not new.
- Moving parts: each surface tested in its own part's frame; two surfaces that move against each other stay two surfaces, each watched on its own.
- Table restart, a second play: the mark is shape-only, built again with the shape. A table without the part: nothing built.

## 6. Pieces, each gated, one build each [prop] (AGREED by the user 2026-12-16)
Every gate also: vpinball.log grep 'beyond its drives' 0; snapshot test 0; Gorgar load read for failed steps, depth warnings, stuck balls.
- S1 the marks (section 4) and no list for a marked surface, every kind. Expected: ball paths byte-equal (a marked surface's list is empty today [inf, 2]).
  Gates: Gorgar and stress drives byte-equal; the sampling check once (section 5); the log's per-surface marks read against section 4's list;
  cost: flipper read time (today 519 ns, of it ~136 the list [meas, lead 34]).
  DONE (lead 37, 2026-12-16, user OK; key [Contact] outward_only default 1; runs/2026-12-15-lead37-flip: s1b.md, s1t.md, s1c.md, s1h.md): Gorgar flipper and stress
  drives byte-equal (also on the head 967fe05cb); Gorgar 109 of 177 static surfaces marked (walls 45/53, primitives 64/95), both flippers, the spinner plate; check:
  no second press from the ball's side (every miss a thin body's far face, through the body); snapshot 0 of 135501 steps; flipper rubber held read 562 -> 438 ns.
  Review fixes in the build: the mesh test turns faces to agree before the folds (a wall's top is drawn against its sides); a post fitted as a cylinder is judged by its folds.
- S2 one place, once per cycle (user 2026-12-16): the list's pieces are chosen once per cycle, in one shared place for every kind, from the cycle's held set
  (no scan of a whole shape: FeatureStepPieces with no held set scans every piece today). No read builds a list (gates, spinners, wire switches and the
  flipper stop building it inside every read). Until S3, each listed piece's gap is still measured at each step's start, as today. Expected byte-equal
  [inf; CHECK the same inputs, HeldReadDesign 5 ENTRIES; where no held set exists today, the whole-shape scan's extra pieces are out of reach]. Gates as S1.
  DONE (lead 37, 2026-12-16, user OK; key [Contact] entries_one_place default 1; runs/2026-12-15-lead37-flip: s2c.md, s2d.md, s2e.md, s2t.md): the flipper's and hinge
  sides' reads build no entries (they keep their passes and seg in the Hit); the one step-start code builds every part surface's entries over the held set, else this cycle's
  list (built before the cycle's first step start); slide meshes the same. Judged on physics (user 2026-12-16: a read kept from the last cycle no longer brings that cycle's
  list): Gorgar flipper, stress, stress gates and stand-up drives byte-equal and clean; whole-shape scans 0 for every kind (hinge sides had been 37-40 % of step starts);
  flipper path with marks off: 34926 builds, balls = old path; snapshot 0 (Gorgar marks off, stand-up). Read cost on gates not measured. A whole-shape fallback stays for an
  item with no cycle list at all; it never ran.
- S3 gaps carried from the step's end: the touch check measures each listed piece's true distance at the kept end; the next step starts from it; kept in
  the snapshot. Not byte-equal: today's flat-plane gap at edges, corners and curves goes. Gates: 750-hit bench against today, stress and Gorgar drives
  (failed steps, halvings, steps per cycle), snapshot 0.
  SUPERSEDED by section 8 (user 2026-12-17: 'one shared path'; S3 patched route by route). What S3 rounds 1-3 found (runs/2026-12-15-lead37-flip: s3.md, s3b.md, s3c.md,
  s3x.md, s3y.md, s3e.md; last tree s3c.patch 18a2c7a5 in wt-bench-2, not committed): the true end gap works (drives clean; the stand-up drive's path moves by it, its one
  energy step is to-do 15.1, s3e.md; no hidden side effect, s3x.md); the step start is reached by five separate routes (a reused result, a held record, an open held
  record, a far item, a read kept from the last cycle) and a held set and a cycle list are two sets for one job: carrying route by route doubled the work at cycle starts.
- S4 parts not covered (from S1's log), each decided with the user. Auto plunger fork (user 2026-12-16): each fork side its own surface; NOT CHECKED how
  the fork is built today.

## 7. Open for the user
1. ANSWERED (user 2026-12-16): S1-S4 in order. S1 briefed: runs/2026-12-15-lead37-flip/brief_s1.md.

## 8. One shared path for every gap (lead 37, 2026-12-17; every section AGREED by the user 2026-12-17; replaces S3)
8.1 Goal (user 2026-12-16/17). One shared path for every item and every piece. A gap is measured only when it is needed, and only once at any one position: never when
    it is not needed, never again where it is already known. No route per item kind or per read kind.
8.1 AGREED by the user 2026-12-17.
8.2 One set per item per cycle (AGREED by the user 2026-12-17). At the cycle's start each item (a ball against one surface) gets one set: its pieces within reach this
    cycle (the ball's travel bound plus the part's move bound: today's reach rule, not changed). It replaces both the held set and the cycle list [code comments: two sets
    from two pieces of work, the near search, then the held read]. They differ in four ways, all kept in the one set: the reach (the cycle list's includes the part's move);
    the links and roles (creases between pieces, a piece's role) stored with the pieces; every item has one (today only a held contact has a held set); taken once per
    cycle (today the held set is taken again after a touch or release: which pieces are in reach does not change then; NOT CHECKED whether that retake serves anything
    else in the held read: check before building). A set from the last cycle carries over: pieces in both keep what is known about them; pieces new to the set start
    with no measurement; pieces that left are dropped.
8.3 What is known about a piece: its last measured gap g0, normal and the ball centre and part pose it was measured at; or nothing yet. Between measurements a lower
    bound costs only a subtraction: gap >= g0 - (the ball's move + the part surface's move since), because a distance changes no faster than the two move toward each
    other. A piece with nothing measured takes the item's last measured gap (the object's nearest distance, never more than any of its pieces') less the moves since;
    with no item gap either, its bound is 0: it is measured when a step needs it.
8.3, 8.4 AGREED by the user 2026-12-17.
8.4 When a gap is needed: only when the piece could be touched in the coming step: its bound is within the step's reach (the ball's and the part's possible move over
    the longest step the rule may take). Then it is measured once, by the one shared function (the true distance to the real piece, nearest point its own), and carried.
    A bound out of reach needs nothing: no read, no list entry. A far item is simply an item whose every piece is out of reach (no special route).
8.5 Where it is measured: at a solve's end, for the pieces whose bound is within the next step's reach (the touch check reads those values; a retried solve's are
    dropped, the kept solve's carry); and at a cycle's start only for pieces with nothing known yet or made stale by a change since the last cycle (a ball placed, a part
    moved by the script; the table script runs only between cycles), and only if within reach. A step start measures nothing.
8.5, 8.6 AGREED by the user 2026-12-17.
8.6 The item's own gap is the same thing: an open item's gap is its nearest piece's, from the same state and bounds; a pressed item's contact read is the contact
    system's (unchanged; a pressed read kept from the last cycle while nothing changed is reuse, not a second measure, and stays). So the far-item read, the
    open-held-record full read, the kept read's separate entry handling and the step-start entry build all go: one path.
8.7, 8.8 AGREED by the user 2026-12-17 (8.8 with S3's tree as the base).
8.7 What breaks (rule 7) [inf]: a move bound too small (a part driven faster than its bound) misses a touch: the bounds use today's reach rule (EnergyMove, the
    cycle's travel bound), the same rule the sets already rest on; anything the script moves between cycles makes its pieces stale (8.5); a bound too loose costs extra
    measures, not safety. Kept state (g0, normal, poses) goes in the snapshot and in every copy of a contact's state. A retried solve never carries.
8.8 Build in pieces, each gated (ball paths judged on physics; drives clean; snapshot 0; counts: measures per step, measures repeated at one position = 0, step starts
    that measure = 0): P1 one set per item per cycle (held set and cycle list merged); P2 the piece state, bounds and measure-when-needed for listed pieces; P3 items' own
    open gaps on the same path (the far, open-held and kept-read routes deleted); P4 the old routes and keys deleted. Each piece is designed with its code read first.
    Base (lead's proposal 2026-12-17, the user asked why not S3's code): S3's uncommitted tree (s3c.patch 18a2c7a5 on 3b3e23406, wt-bench-2; tested clean, ball paths = 3b3e23406's but for the true end gap). It
    holds what P2 needs (entries with their piece id, the true end gap EndEntryGap / EndMeasure, carried state through every Hit copy and the snapshot, always-on route
    counters). Delete first what section 8 replaces: the per-route carry (held set vs list kinds Hit::liKind / li, CycleStartCarry by set kind, the route-specific cases).

## 9. P1 design: one set per item per cycle (lead 38, 2026-12-17; AGREED with the user point by point 2026-12-17; DONE: committed with S3's end gap, user OK 2026-12-17;
##    runs/2026-12-17-lead38: p1.md, p1b.md, p1c.md, p1ct.md, p1diag.md, commit_p1.txt)
Facts: runs/2026-12-17-lead38/p1read.md (code read of wt-bench-2 = 3b3e23406 + s3c.patch); lines marked [code] in a and b checked by the lead.
9a Today [code]. Three sets, not two: a fixed mesh's finder list (per ball, from the cycle's query: its centre and travel bound; contactsurfacehost.cpp 3927-3935), a part's
   cycle list (groupstep.h 8939-8983), and the held set. The held set is no search of its own: it filters one of those two lists to the pieces within R + reach of the query's
   centre, leaves out dead edges and corners, and adds roles, humps (a crease between two held faces) and links (contactsystem.cpp 2476-2513, coresurfaces.h 5364).
   It exists only for a touching, pressed item (groupstep.h 6073-6078). It is taken again at an attempt's start after a touch change, a radius change or a new query
   (HeldKeep, 5960-5977). Within one query its inputs (centre, reach, list, radius) are the same, so a retake after a touch or release gives the same pieces [code; inf: the
   filter reads only those inputs and the shape]. What the retake also sets (on, open, read centre, touch and radius keys) is the item's state, not the set's.
   Corrects 8.2: the held set's reach already includes a part's move (it takes the cycle list's); the fixed meshes' list is the finder's.
9b The one set [prop; agreed with the user point by point 2026-12-17]. Per item (a ball against one surface), built once per cycle, at its start: the search's own list
   (the finder's for a fixed surface, the cycle list for a part, in the part's own frame; the reach unchanged, a part's own move included). Not cut again: the search
   already takes the pieces within R + reach and every read already skips dead edges and corners, so the held filter's second pass is deleted (measured: it kept about
   what it was given, MV 131077 listed -> 131074 held, logged at powers of 2 only). NOT CHECKED: how loose the finder's list is against R + reach; if loose, the search
   is tightened in its one place. The item's state (touching, open, read centre) stays in its record; a touch or release changes the record, never the set.
9c Roles, humps, links [prop]. Only a pressed item's read uses them, so by 8.1 they are built once, the first time the item presses in the cycle, kept to its end.
9d Inside a cycle the set is never remade [prop]. The ball's size never changes inside a cycle (user); a script's change between cycles is a change at the cycle's start (8.5).
   - A solver trial (a Newton round's end or middle, a path test) beyond the ball's reach: re-queried today (contactsurfacehost.cpp 4104-4107, 'not a fault'; 1-3 per drive
     in lead 37's four last drives). A trial is a step of the method, not a ball position: it is read with the cycle's list as it is (no re-query, no rejection; counted).
     The answer is read inside the reach, where the list is complete, so it is exact; a trial read beyond may miss far pieces, which steers only the next trial.
     (Changed 2026-12-17 with the user: rejecting such trials and trying them shorter stalled Newton on bench shot Hgo1_67, sw14 face, 3 failed attempts and 2 halvings
     where the old re-query converged at once; runs/2026-12-17-lead38/p1diag.md.)
   - A solved step whose ball or part ends beyond the reach (today CycleStillInside after a solve with a part's list: the ball, groupstep.h 9014-9037, the part's range,
     9040-9063; the attempt again with lists rebuilt; counted only in check mode; and FinderAccepted for a fixed surface's ball, 0 in lead 37's drives): the bound's fault,
     counted and warned; the set may be remade then only as a safety net that cures it until the fault is fixed (user 2026-12-17; DevelopmentRules 2).
   - A converged solve inside or on the reach is a real answer (the edge alone is no fault). Only a converged solve's end is checked against the reach (never a failed
     attempt's leftover trial), and against the reach itself, not the query's extent.
9e Deleted in P1 [prop]: the held filter's pass (HeldSetReach keeps only its roles, humps and links, 9c); the retake on touch or release; the held-or-list fork (HeldStandsAt,
   endHd, Hit::enHeld, the held branches in EndMeasure and Accept); the trial re-query; S3's per-route carry (Hit::liKind / nLi / li, CarriedIds, CarriedSet, CycleStartCarry,
   Accept's cycle-last set, the cyc* counters; P2 replaces it). The cycle-start read reads over the new set (today the last cycle's held set).
9f Expected [inf]: ball paths equal to 3b3e23406 + s3c except (1) where a solver trial went beyond the reach (1-3 per drive), (2) last digits where a pressed read walks
   its pieces in another order. Each difference is a finding, explained before going on.
9g What breaks [inf]: a pressed read walks the search's list, not the held set (the same pieces within reach, measured above); parts with no cycle list and ball pairs
   unchanged in P1 (joined in P3). Not checked: the parts' own GroupCycleNear users, the tube path (TubeHeldQuery).
9h Gate: Gorgar flipper, stress, stress gates and stand-up drives equal but for 9f (each difference explained); 'beyond its drives' 0; snapshot 0. Counts: sets built per item
   per cycle 1; remade inside a cycle 0 (or each one the bound's fault, logged); trial re-queries 0. Cost by work counts (not wall time) against 3b3e23406 and s3c [inf]:
   no new work; crease and link builds fall; s3c's carried gaps go until P2, so step-start measures rise to 3b3e23406's. Measured: pieces per read, crease and link builds,
   step-start measures, line-search retakes.

## 10. P2 design: each piece's gap measured only when needed (lead 38, 2026-12-17; AGREED by the user 2026-12-17)
Facts: runs/2026-12-17-lead38/p2read.md (code read of a1f9ffe0b); groupstep.h 6862-6882 and 1067 checked by the lead.
10a Today [code; meas MV / S drives, p1c]. A kept step's end measures every piece of every item (Accept: 321114 / 4080936 measures for 238899 / 933398 steps); every
    cycle start measures every piece again (255341 / 4470731), though nothing moved between cycles. The touch check's own measures are few (157 / 582). The step rule
    (ChooseStep) then drops every piece whose gap is beyond what the ball can close in the longest step (1 ms): closing speed (at least 0.01 m/s) x 1 ms plus the
    closing acceleration's share; a dropped piece's measure was wasted.
10b What a piece keeps [prop]: its gap and normal as measured (today's entry) and, to bound it later, two running totals read at the measure: the ball's distance
    travelled and its part's surface travel (the most any point of the part moves, from its coordinate changes: today's PathMotion form). Lower bound now = gap
    - (ball's total now - then) - (part's total now - then): two subtractions. A distance travelled is never less than the displacement, so the bound holds.
    The totals are kept state: in the snapshot and every copy.
10c When a piece is measured [prop]: at a kept solve's end, only where its bound is within what the step rule could still use: the ball's speed plus the part's point
    speed (at least 0.01 m/s) over 1 ms, plus the acceleration's share. That is never less than the step rule's own test along the piece's normal, so every piece the
    step rule would use is measured, exactly where it is measured today; every other piece is carried with its bound [inf: ball paths unchanged].
10d A piece never measured (new in the set) [prop]: its bound is its item's own gap at that read (the nearest distance to the object is never more than any piece's),
    less the moves since. A cycle's start measures only pieces new to the set or stale (the ball placed, faces changed, or a part moved by the script: its pose at the
    cycle's start against its pose at the last kept end; no key covers that today: new). A step start measures nothing.
10e Kept: the touch check measures what it checks, as today. Not in P2: the items' own reads (P3), the old switches (P4).
10f Gate: drives MV, S, SG, SU equal to a1f9ffe0b; snapshot 0; 'beyond its drives' 0; counts: measures per step, pieces carried by their bound, step starts that measure 0,
    measures repeated at one position 0; the 750-hit bench against a1f9ffe0b.
10g Built in two pieces (user 2026-12-17, after the first P2 build: runs/2026-12-17-lead38/p2.md; running totals had no single place to be kept, my design error).
    P2a DONE (committed, user OK 2026-12-17; [Contact] cycle_start_carry; runs/2026-12-17-lead38: p2a3.md, p2abench.md, commit_p2a.txt). Known limit: a part whose saved
    state changed between cycles (a bumper's coil fired) is measured in full (stress 507 of 3.7 M carries): extra measures, never a missed one. P2b next.
    P2b DROPPED (user 2026-12-17, after the count runs/2026-12-17-lead38/p2bcount.md): the pieces a bound could skip are those that own their nearest point and lie beyond
    the next step's reach: Gorgar flipper drive 3220 of the 3424 entries the step rule received (204 used); at most 0.4-1.0 % of the pieces measured per drive.
    Open from P2a: VPX_CARRY_CHECK has no TestingPlaybook section 8 line (the doc is over its 16000-byte limit; making room means shortening other lines: ask the user).
    Already known for P2b (p2read.md, p2.md): a piece's bound needs the ball centre and part pose at its measure; parts expose only moves (CoordInfo, groupstep.h 1275),
    no pose and no largest-lever form (PathMotion is R-limited): both are per-kind work to design first.

## 15. Build plan to finish section 8 (lead 38, 2026-12-18; for the next lead; each build: the goal of 8.1 is the test)
Every build: a managed coder (M1: every place that measures or reads, each marked 'already known? needed?', before any code; M2 after the first MV, S, Schk runs; the
coder stops and asks where the design cannot be built; the lead reads the diff during the run). Gate: carry / kept / piece checks 0 (VPX_CARRY_CHECK), snapshot 0 (MV, SU),
750-hit bench, a timing pair against the last commit (alternating, idle machine), the code's net line count; a TEMP test switch (DevelopmentRules 6 as changed 2026-12-18)
for on / off in the same exe, removed before the commit; a 1-float-step drift is known (trap 112, no proof build);
any other path difference traced to its cause before the commit.
B1 DONE: committed 8c5761b44 (user OK 2026-12-18; runs/2026-12-18-lead39: b1.md, b1c.md, own.md, timing3.md, benchown.md, commit_b1.txt). Byte-equal; stress contact -4 %.
   Built as below, plus: the setup read decides touching by the bound first and a setup read made becomes the kept gap; the touch check's end measures kept only for a fixed
   surface (SurfaceState::endKept); per-piece records used in place (Item::pk); one owner type Owned<T> for the kept records.
B1 Cycle start (8.5), changed with the user 2026-12-18 (lead 39, code read of 116b851e8):
   - One rule at every step: a cycle's first step takes the same bound / exact distance / full read path as every other step. Today an untouched item with its kept gap
     standing gets a full read there only because no step was accepted yet (KeptElig takes kNotRead / kCompact, not kNoAccept): 'none kept (new row, not written)' MV 69296,
     S 731181, SG 333362, SU 17999 (s8f logs) [inf: ~0.7-0.8 % of contact time]. A ball or part moved between cycles (the script) needs no case: the bound subtracts the
     actual move in the surface's frame; a reload or a changed face set drops the kept values (as today).
   - Nothing measured at a cycle's last step's end (EndGaps stays off there): the next cycle's reach is set at its start and the script runs between; each piece is
     measured once, at the next cycle's first step, only if needed. The touch check's end measures at that last step are carried in the kept read (not measured again).
   - Section 14 item 4 DROPPED: a local hit's group is the one ball or pair it moves (no parts, gs 4573 / 4799), an energy step moves every ball: the whole carry is
     what moved. Item 5 kept: the event-mode cycle end clears keptGap's gMin and gC.
   - One function measures a written item's entries: StartEntries (every kind, at a step's end and at a cycle's first step). HeldEntries / HeldStartEntries (a pressed
     fixed surface or slide mesh at a cycle's first step only, cycFresh) deleted: same pieces (the cycle's one list, 9b), second code. A path change is a finding, traced.
B2 DROPPED (user 2026-12-18, lead 39): the accepted Eval's reads already carry; 'other exit' 0 in MV, S, SG, SU (s8f logs); the two exits that put x back read again at x
   (line search, noise stop: 0 in all four). The end's remaining full reads (S 1880) can only be a skirt, a cord band (B3) or a ball pair (not in the plan, 11e).
93 DONE: committed a933ec080 (user OK 2026-12-18): every fault was a gate or wire switch solved through its stop before the stop search cut the step; the range check
   now skips a move past a stop (runs/2026-12-18-lead39: t93.md, f93.md). Was: after B1 (user 2026-12-18): to-do 93, a part ending a step beyond its cycle range (the reach bound B1 and B3 rest on): MV 6, S 8 per run (remade_part_range, s8f);
   in the user's Gorgar play 12-18 ('reach bound fault' notice). Traced to the part and the bound's missing term, then fixed.
B3 skirt DONE: committed 162254146 (user OK 2026-12-18): skirt and ring give their frames (GroupKeptFrame); byte-equal; 138 cycle-first full reads per bumper drive -> per piece
   (runs/2026-12-18-lead39/b3s.md). Cord bands next.
B3 Jet bumper skirt and cord bands (no frame today; for the one shared path, not for time): design first with the user (the skirt's size moves; a cord's spans change
   shape), then the build. The stage profile (VPX_CONTACT_PROFILE / EVAL_PROF, no build) runs while B3 is designed; it chooses the work after B3 (12 item 4).
Open for the user (not in any build until decided): one rule for a pressed item's entries (always its list; today the held set at a cycle's start, s8b.md finding B).

## 14. Section 8 status (lead 38, 2026-12-18; committed with the user's OK, runs/2026-12-17-lead38: s8d.md, snapfix.md, timing2.md, pathdiff.md, commit_s8.txt)
Built: per-piece kept gaps (fixed surfaces; bat, hinge sides, drop target, stand-up in their frames; button, plunger, autoplunger, disc as one piece); gaps measured at a
solve's end and carried, a step's start inside a cycle measures nothing; untouched items skipped by the bound; lean read in the solver's reads; one read per step for parts.
NOT DONE (section 8 is not finished): (1) a cycle's first step reads every item in full (8.5: only new or changed pieces) - stress ~5 M reads, Gorgar flipper 255 k;
(2) the solver's accepted reads are not kept (kOtherExit); (3) jet bumper skirt and cord bands read as before (no frame); (4) a local hit or energy step drops the whole
carry, not per item; (5) event-mode cycle end leaves keptGap gMin / gC stale (contactsystem.cpp ~4911, hashed, harmless). Contact time 1-3 % lower (within spread);
source +250 lines net. Section 13 below is superseded.

## 13. P3 redo design (lead 38, 2026-12-18; DRAFT for the user; facts runs/2026-12-17-lead38/p3rread.md, FeatureProbe csh 622-700 and ProbeTail cs 2703 checked by the lead)
13a The decisive test is the solver's far test, not the step rule's: a far item is never read by the solve (Eval's far branch); a not-far one is read every round, so its
    start read (law, record) is needed. ONE function FarAtStart(g) at the step's start: g > TravShare(a, hMax) + sp hMax (OutOfReach at the longest step; TravelSpeed rises
    with t, rubbercontact.h 76-85, so it holds for every attempt h <= hMax) plus its preconditions (skNb == nb, !farOff, not touching). Used by every route below.
13b Fixed untouched surface, in order, each stop exact:
    1. the kept bound g0 - |c - c0| (P3a): if it passes FarAtStart and the step rule's reach in any direction (P3a's AnyReach): nothing read (as P3a).
    2. else the lean read: FeatureProbe's !overlap branch alone (FeatureNearest, the room / 'not there' logic; no FeatureRead, FeatReff, patches, entries). Its delta, n,
       gapFloor, off are the full read's bit for bit wherever no node can press (dist > R + rho, every node's rounding included); else go to 3. If FarAtStart passes and the
       step rule's own along-n test (with the lean n) drops it: these fields go to hNow, no full read; g0, c0 renewed from it.
    3. else the full read, as today; g0, c0 renewed.
    P3a's late read at the attempt's start and FarKeptFar go: every decision is made at the step's start.
13c Moving parts: the second read per step goes: the step start's read takes this step's list (the cycle lists current before SlowForces, as CycleListsNow already is) and
    StartListed / hL use hNow. Their lean read waits for a part-move bound (not now).
13d Ball pairs: unchanged.
13e Expected: ball paths byte-equal to 2bd7531ec [inf: every stop gives the readers the same fields the full read would]. Gate: four drives, snapshots, carry check, 750-hit bench;
    counts per route (nothing read / lean / full) and per drive; time against 2bd7531ec in alternating runs.

## 12. The plan after the timing (user 2026-12-18; runs/2026-12-17-lead38: readcost.md, timing.md)
Measured: start of this work (3b3e23406) and 58d575cca equal in contact time within the ~2 % run spread (Gorgar flipper 18.7 / 19.1 us per cycle, stress 155 / 157);
the step-start reads were only ~1-2 % of contact time (a full read of an untouched fixed surface 0.33-0.47 us, the plain distance to its nearest piece 0.025 us, exact).
The pieces were chosen by work counts, not by a time profile (lead error). The plan, agreed: keep 'only once' and 'only when needed'; make it simpler and faster.
1. P4a: delete the old paths and keys of outward_only, entries_one_place, entries_carried, cycle_start_carry (P2a kept).
2. P3 redone: the bound skip stays; when it fails, a lean exact read (the nearest piece and its distance, no contact or entry work) instead of a full read; the full read
   only when that distance is within the next step's reach; one reach test (P3a's two tests and its late read go); moving parts take the lean read (no skip until a part
   move bound exists) and lose their second read per step. Designed with the code read first.
3. P4b: delete far_kept's old path and the leftovers.
4. Profile where the contact time goes, stage by stage; the next work is chosen by that.

## 11. P3 design: an untouched surface keeps its distance (lead 38, 2026-12-17; P3a AGREED by the user 2026-12-17; P3a DONE: committed, user OK 2026-12-18,
##     [Contact] far_kept, runs/2026-12-17-lead38/p3a.md, commit_p3a.txt; reads removed 28 / 52 / 11 / 44 % on Gorgar flipper / stress / stress gates / stand-up)
Facts: runs/2026-12-17-lead38/p3count.md (counts), p3read.md (routes, readers, bounds).
11a Today [code; meas]. A surface the ball is not touching (far, or just left: an open held record) is read in full at every step's start (SlowForces); the step rule
    then throws away 96-99 % of those reads (fixed: Gorgar flipper 82845, stress 463630, stress gates 61134, stand-up 65802). Nothing is kept: the next step reads again.
11b Kept [prop]: per untouched item, the gap g0 of its last full read and the ball centre c0 at it. Bound now = g0 - |c - c0|: exact for a fixed surface (a distance falls
    no faster than the ball moves), valid across cycles; a placed ball needs no key (its move makes the bound small); faces changed or settings reloaded: stale (KeptWhy).
11c The read is skipped [prop] while the bound, used as the item's gap, passes both far tests that use it today: the step rule's reach in any direction over 1 ms
    (max(|v|, vFloor) hMax + |a| hMax^2/2, as 10c) and the attempt's far test (OutOfReach with FarGap = the bound; FarStillFarRun checks it after the solve, as today).
    Then no reader needs the read: the step rule skips it, the solve treats it as far. Otherwise it is read in full, as today, and its g0 and c0 renewed.
11d Open held records (just left) take the same path: their record already holds this rule (|c - c0| < gap0: nothing pressed), so its kept gap is the item's g0.
11e Not in P3a [prop]: moving parts (no bound on a part's move between two times exists for every kind: p3read 4), their second per-step list read (StartListed); ball pairs
    (their exact gap is as cheap as a bound). Those are P3b, designed after P3a's numbers. Outward-only surfaces counted apart, to judge a direction bound later.
11f Expected [inf]: ball paths equal (a skipped read is one the step rule and the far test would have discarded); a difference is traced (Eval writes a far item's d0: its
    readers are not checked). Gate: four drives equal to 0fc2eb2f4, carry check and snapshot 0, 750-hit bench; counts: reads skipped, reads made then thrown away, by kind.
    P2a the cycle's start (10d): an item whose kept read stands (KeptWhy: nothing changed) keeps its last kept end's measures; only pieces new to its set are measured (the
    set's ids from the last cycle kept with the item), pieces that left are dropped; a stale item (KeptWhy's causes, plus a part moved by the script: its pose at the cycle's
    start against its last kept end's) is measured in full. Measured today: MV 147963 / S 2871693 measures repeated at the last kept end's position; target 0.
    P2b the bounds (10b-10c) with each piece's ball centre and part pose at its measure (8.3's own words; no running totals): bound = gap - |ball centre now - then|
    - the part's largest point move for its pose change (a per-kind largest lever).
