# Keep, don't redo: contact work kept across cycles (P1) and across steps and attempts (P2) (DRAFT 2026-12-03, lead 20 sub-session; paper only, no code, no build, no run)

DECISION this document serves: whether keeping contact work alive instead of redoing it, at two time scales, can be built to meet every requirement:
(a) across 1 ms cycles (EngineDesign 6.5 P1): groups, each ball's candidate surfaces and parts, and the contacts with their state are kept, and only their differences are
    found; (b) inside a cycle, across steps and attempts (P2): what does not change between steps or attempts is not redone. Per-round depth reads that a moving ball
    needs stay. Both the AVERAGE cycle and the SPIKES (a pinch cycle has 35 steps) must come down. Review with the user section by section before any code.

Marks: M = measured (source named); I = INFERRED (my reasoning or arithmetic, shown); OPEN = a question for the user or a check. Nothing here is measured on a build of
this design (none exists).
Code references are the tested tree wt-bench\src\physics (committed tree plus the uncommitted lasting_rule, compact_contact and diagnostics patches; EngineDesign's
line numbers are the committed tree and differ). CS = contactsystem.cpp, GS = groupstep.h, CSH = contactsurfacehost.cpp, PR = partrecords.h, CSu = contactsurface.h.
Sources: EngineDesign.md (2.1-2.24, 3, 5, 6, 7), P6Design.md, runs/2026-12-03-macro/cycle.md (C1 multiball 12 balls "MB", C2 moving parts 1 ball "FG"), record.md, state.md,
runs/2026-12-03-evalprof/table.md (T1), Requirements.txt A-K, ModelStandards.txt 1-3 and 6 (traps by line).

## 0. The idea in one paragraph

Today every 1 ms cycle starts from nothing: each ball's surfaces and parts are looked up again, the groups are found again from the energy on the table, every group is
built again and the contact state is copied into it and back out of it; inside a cycle every step reads every contact again to choose its length and every attempt copies
every contact again. Almost none of that changes from one cycle or step to the next. This design keeps it and finds only what changed, by one physical bound: a body cannot
move farther than its energy lets it (the energy reach, already in the code). Each ball keeps a REGION (a centre and a radius chosen for cost) and everything it could touch
anywhere inside it; while the ball's actual move since the region was made plus the farthest its energy can carry it in this cycle stays inside the radius, nothing can be
missed and nothing needs to be looked up. Groups are kept and change only when bodies start or stop acting on each other (P5). Inside a cycle, the read a step ends on is the
read the next step starts from, and a contact the energy proves out of reach for the rest of the cycle is not read at all.

## 1. What is rebuilt or redone today, with its measured cost

1.1 Per cycle (all M from cycle.md, us per 1 ms cycle, C1 multiball 12 balls / C2 moving parts 1 ball; the contact system costs 218.0 / 21.8 in all):
| Work (file:line) | What is redone every cycle | Cost |
|---|---|---|
| Gather lap, whole (CS:4479-4485) | everything below up to the island loop | 42.0 / 4.08 (19 % of C1) |
| GatherBalls (CS:869-926) | per ball: a new Body (LoadBody CS:488, LoadState CS:556); the old host list copied for counters (CS:895-898); Sources::Begin (CS:904); Refresh of each non-mesh item's faces at 2 v dt + 5 mm (CS:920-924; the 5 mm has no record, EngineDesign 2.5) | 7.27 / 1.41 (scoped) |
| CullPrepare (CS:677-860) | the table-wide energy bound: every body's travel from all the energy on the table (balls, pair states, bands, parts' caps; OnePassE) | 2.59 / 0.86 |
| Regather (CS:4863-4995; called CS:917 part 1, CS:1026 part 2, CS:4540 new ball) | each ball's moving-part candidates (part 1: cull loop over the table's parts CS:4912-4938) and static mesh hosts from the query (part 2), into a NEW list (CS:4870) | 14.6 / 1.29 (also outside its parent) |
| FindIslands (CS:1695-1739) | sort by x, seed pairs, every live pair state matched against every body (CS:1712-1720), band links, ReachLinks (CS:1460: a probe of every candidate part per ball), ReachEnergy fixed point (CS:1187, no round cap), BandQuery, union-find of islands (CS:217) | 14.15 / 1.07 |
| GatherStatic (CS:1012-1044), GatherNonMesh (CS:934-1010), PairFirstSight (CS:1948), EnergyCheckStart (CS:1986), CullCheck | per ball: one static mesh query out to its energy reach (FinderQuery CSH:3187; mean 1.09 us, p99 2.9 us, M finder-P2a), a loop over EVERY host in the registry (CS:944) with a new list (CS:942) and a diagnostic map keyed by a string built per mismatch (CS:978-982), bind, Refresh of mesh items (CS:1031-1034) | ~20 / ~1.6 (not split; I: the remainder of the lap) |
| Island lap: group build (CS:2571-2830), state carried in (CS:2830-2965), island end (CS:3560-3880 incl. state carried out CS:3676-3794, WriteBack CS:1742 at CS:3875, EnergyCheckEnd CS:2088, SleepConsider CS:4256) | one static Group reused for every island (CS:2574): BeginUse wipes every buffer the last use grew (GS:1645, PR:157; Buf::Wipe GS:73 fills each used entry with a default Hit or Item, and a Hit holds 12 terms, 8 peaks, 4 patches, 16 pieces and 8 entries in place, GS:308-335); shapes, items, parts, offsets, Configure (GS:2007); each contact's state copied in from SurfaceState / BallPairState and out again | 34.0 / 1.2 (16 / 5 %), not split by stage |
| SaveStart (CS:5318) | a deep copy of every ball's contact list (CS:5341) and pair states each cycle | 2.0 / 0.63 |
| Parts stepped alone (PartAdvance CS:5834 -> AdvanceAlone GS:10784) | a fresh Group per part per call (EngineDesign 2.23) | 9.1 / 3.2 (part of it is the parts' own steps) |
Per ball-cycle outside the steps at 12 balls: (42.0 + 34.0) / 12 = 6.3 us (M sum, EngineDesign 7.0 U9); stock's whole per-ball cycle is 2.5 us (TODO 55).
Dead code found on the way: Regather's part 0 branch with its fixed Verlet margin (10 U box, 5 U move, 10 ms rescan, CS:4866-4869, 4963-4989) has no caller (the only calls
pass part 1 or 2: CS:917, 1026, 4540; I from a search of CS). Delete regardless of this design (DevelopmentRules 6).

1.2 Per step and per attempt (M, T1: us per group step MB / FG; a step is 8.55 / 7.04 us):
- ChooseStep (GS:3376-3767): 0.88 / 0.65 us, once per step. It reads EVERY item at the step start, in reach or not (SlowForces GS:3349-3353: one start read with the
  step-start entries of a static surface, its other convex pieces and ridges), sums the net forces, then the step rules per item and per entry (GS:3397-3730; an item
  beyond the longest step's reach returns early at GS:3436, but only after its read), then each part's StepFacts (GS:3739). T1 did not split its reads from its rules (T1 item 12).
- BeginAttempt (GS:9668-9800): 0.33 / 0.30 us per step, 1.00 / 1.10 attempts per step. Per item: a local Hit made and copied from the step-start read (GS:9688-9691) or read
  again when the positions changed (stamp, GS:4891-4892), copied again into the attempt's start record (whole when it has terms, else its patches, pieces and entries,
  GS:9697-9721), the out-of-reach test (GS:9722), and the whole Item copied into the attempt's law (GS:9743, 9758), which holds two lists on the heap (patch memory pm and
  term zeros tZero, GS:1144, 1156); an untouched item's law taken again from its read every attempt (TakeLaw GS:9745).
- Counts (T1): items per Eval out of reach 0.36 / 0.38, probed not touching 0.20 / 0.24, touching 0.89 / 0.58: about 1.45 items per group on MB (I: their sum).
  12-ball cycles take 20.3 group steps (M, NS); the worst 12-ball cycle 63 steps, one ball 35 of them (M, NS).
- So per cycle at 12 balls ChooseStep + BeginAttempt = 20.3 x 1.21 = 24.6 us (I from M); in a 35-step pinch cycle on the bumper shot's unit (0.73 + 0.31) 35 x 1.04 = 36 us (I).
- Per round (kept, not in scope): the end and mid reads per in-reach item (ProbeMove, 2.20 / 1.60 us per step), the law and rows. P6 (P6Design) cuts those.

## Review with the user, 2026-12-05/06 (decisions; they override the text below where it differs)
- 2.1 REVISED: the bound from the energy that can actually reach a group, once per cycle, no iteration; method by paper check. 2.2: regions only if the plain
  per-cycle search is too slow. 2.3: direct links from pair states to balls now; the kept pair list follows 2.2. 2.4: as written (state lives in the group,
  copied out when a contact leaves it). 2.5: groups EDITED, never rebuilt (add/remove an item with the last moved into the gap; merge appends blocks; split
  moves them; built from scratch only when a group first forms or settings reload). 2.6: replay deleted (to-do 38); snapshot for the self-test only.
  2.7: every net warns and counts only; the re-look is deleted; the search margin covers solver-trial wander (0.24 mm, EngineDesign 2.15).
- 3.1-3.5 as written, Level 1 only (Level 2 deleted): relies on HitDesign's local hits so a hit's small steps stay off the rest of a group. 3.6: nothing
  material given up (a joint solve of groups that do not touch costs about the same as solving them apart).
- 4: agreed as goals (never compute the same thing twice inside a cycle); method in the code briefs. 5: built into today's engine (5.2 revised).
- K5 decisions (user 2026-12-06, after the K5 coder stopped on three open choices, runs/2026-12-06-keep-k5/report.md; they replace 2.4's "state lives in
  the group"): (1) contact state stays with the contact (the ball's contact list; a ball pair's record), because a contact outlives the groups it passes
  through; (2) a group is a VIEW: it holds stable handles (slot + reuse counter) into those lists, checked on use; a mismatch is a fault: warn and rebuild
  that group for the cycle; (3) the group copies nothing: every copy in the build and carry in / out becomes a reference to the data where it lives; a copy
  that cannot go is listed with its reason for the lead. First-sight overlap handling belongs to adding a contact (an edit).

## 2. What is kept instead, for each: lifetime, what changes it, how the difference is found

General rule (P1, P2): a kept thing lives until one of its inputs changes. The inputs are of two kinds: the bodies' motion (continuous: covered by one energy bound,
below) and events outside physics (discrete: each named here, each with the place in the code that already sees it). Never a timer, never a fixed margin.
COST RULE (user 2026-12-04, moved here from P6Design 1 on 2026-12-05): time spent finding contacts is minimised: the surfaces within a ball's reach are
carried from one cycle to the next and only their differences found; no probe or query each cycle or step. KeepDesign supplies P6 its candidate pieces
(P6Design 5). The carried region covers the ball's largest move before its next refresh (R2). Piece 2's first test times a carried region against a
per-cycle box query (P1's cost reference) per ball on real table data.

2.1 REVISED with the user 2026-12-06 (replaces the table-wide bound below, too loose in multiball): GOAL: each group's reach over the cycle is bounded by the
energy that can actually reach it in that cycle (its own group's energy, gravity, the drives it touches, and what other groups can bring it), found once per
cycle at its start, with no iteration and no search inside the cycle. Method: decided by the paper check after this review. Below: the earlier text, history.
2.1 (earlier) The bound. Each cycle the engine already computes, before any step, an upper bound on every body's travel over the cycle from ALL the energy on the table
(CullPrepare CS:677-860: balls' kinetic and spin energy, what pair states, bands and parts' contacts hold, each moving part's energy cap, the squash closure; per body
g_cullTravel). It needs no grouping and costs 2.59 us per cycle at 12 balls (M). This design uses it as THE bound: s_i = ball i's travel bound over this cycle.
Today's tighter group closure (ReachEnergy CS:1187, inside FindIslands, 14.15 us M) is dropped (section 3), unless the counts after the build show the looser bound costs more
than it saves (OPEN K-O2). Its risk is trap 144 (a bound built term by term misses terms nobody listed): the same bound already culls parts today, and every net stays
(2.7).

2.2 A ball's REGION and its candidate list (replaces Regather parts 1 and 2, GatherNonMesh, both Refresh calls and the per-cycle query).
- What: a centre p (the ball's centre when the region was made) and a radius Q; the list of every static mesh face, fixed non-mesh host and moving part that any point
  within R of any point within Q of p can touch: the static query out to Q (FinderQuery's reach and ext, CSH:3223-3224), each fixed host by its box less R (as GatherNonMesh CS:971-975),
  each moving part by the region it can sweep over its WHOLE range of motion (independent of energy; OPEN K-O3: each part's interface must give it; ModelStandards 2a
  lists Reach).
- Valid while: |c0 - p| + s_i <= Q, with c0 the ball's centre at the cycle start (its actual move since the region was made) and s_i its travel bound this cycle (2.1).
  Why nothing is missed: during the cycle the ball's centre stays within |c0 - p| + s_i <= Q of p, so anything it touches is within R + Q of p, and the list holds all of that.
  The test is exact; Q is a size chosen for cost (how often a region is remade), not a safety margin.
- Changed by: the test failing (a new region at c0, a new query; the difference against the old list decides which items are kept with their state, which are new with a
  zero state, which are gone after writing their state back: today's rule in Regather and GatherNonMesh); a ball placed by the script, a kicker or the editor (the load sees
  the position changed outside the engine: OwnLoad CS:511-519 -> NotePlaced CS:287, g_placed); a ball new to the contact system (EngageNear CS:4523-4546); a ball held or
  freed by a kicker (CS:888-893); a host switched on or off, made collidable or not by the script (m_enabled, m_set.contact, read in Regather and GatherNonMesh: a per-host
  change counter, OPEN K-O4 where the script's write lands); a static mesh moved by the script or animation (the finder index is built once, CS:872: no such move is
  supported today, unchanged here).
- The per-read inside check stays (FinderInside CSH:3243; NearStillNear GS:5196): a solver trial strays up to 0.24 mm past the physical path (EngineDesign 2.15), and a miss
  is a fault. With Q larger than today's one-cycle reach, trials leave the queried volume less often (I).
- Q: one setting (OPEN K-O1: proposal 10 mm, I: a ball at the median 0.35 m/s, modes.md, moves 0.35 mm per cycle; s_i is not measured: I, if the table holds about one ball's
  worth at 3 m/s plus the parts' caps, s_i is about 3-5 mm; a region of 10 mm then lasts about (10 - 5) / 0.35 = 15 cycles for a median ball, 2-3 cycles at 3 m/s). Its cost side: more faces per query and per face table; the near pass per read (0.110 us of 0.252, T2) may grow
  with them (not measured: K-C3).

2.3 Ball-pair candidates (replaces the per-cycle sort and candidate search for regions, CS:1703-1711). Kept: the pairs whose regions can meet (|p_a - p_b| <= Q_a + Q_b +
R_a + R_b). Changed only when a region is remade or a ball enters or leaves (2.2). Each cycle the kept candidates are tested with the actual gap and s_a + s_b (2.1), which
is what groups need (section 3). Live pair states (g_ballPairs) are kept as today; their per-cycle match against every body (CS:1712-1720, nb per pair) becomes a kept index.

2.4 Contact state. Today it already lives across cycles in each ball's SurfaceContact (SurfaceState CSu:20, gs and gsMore CSu:64-65) and in BallPairState, but is
copied into the group every cycle (CS:2830-2965: SetShapeItem GS:2682, SetPairItem GS:2740, the zero raise) and back out (CS:3676-3794). Kept: inside the kept group's
items (section 3) while the group lives; copied back to SurfaceContact / BallPairState only when the item leaves the group (the ball's region drops the host, the group
splits, the ball leaves play) and for the snapshot (2.6). Under P6 the state is the per-contact list (P6Design 3.1) and the zero paths of the carry-in are gone
(P6Design 3.5), so the carry-in that stays is a plain copy.

2.5 The group (section 3) with its built structure: shapes, items, parts, column offsets, sizes (Configure GS:2007), each item's held law (taken at touch start, kept while
touching: GS:1187-1195). Changed by: a member joining or leaving (section 3), an item added or removed by a region change (2.2), a part's surface set changing (a part's
GroupSurfaces), a settings reload (ContactSettings ToStep, CS:2596). Per cycle only the cycle's inputs are loaded: balls' owned state (LoadState), each part's CycleBegin,
the magnets' cell pulls and pair-form terms (CS:2587-2592, 2769-2795: they change with coil current every cycle), stamp moved on (every kept read stale unless 4.1 says
otherwise).
The wipe stays, narrowed: BeginUse's wipe of every buffer (GS:1645) is the guard of traps 118 and 126 (a kept read or field reused by another shape: a crash; a launch at
165 m/s). Under P1 the group's STATE records (items' contact state, held law) are kept, and its WORK records (reads, rows, books, prediction lists) are still wiped at each
cycle's first step by the PartRecords lifetimes that already exist (state / step / attempt / use, PR:168). What is no longer wiped is anything the group is built from.
Its cost share is not known (the 34 us is not split, cycle.md 4: K-C1).

2.6 Snapshot. AGREED with the user 2026-12-06: the overlap replay is deleted (to-do 38: 0 replays in ~2.6M logged cycles; runs/2026-12-06-noreplay), so no
snapshot is taken in play. SaveStart stays only for the snapshot self-test (VPX_SNAPSHOT_TEST, ModelStandards 5b), which must cover kept groups (2.5), contact state
(2.4) and regions (2.2) when they exist (trap 114: state kept outside what the snapshot copies).

2.7 Nets that stay (a miss is a fault; none of them is the guarantee, the bound is): the per-read inside check and re-look (2.2), the part-left-out warning (CS:1478-1486)
and the PartsInSolve miss count (CS:1488-1499), FarStillFar for items far by the step bound (GS:5456), the energy check per cycle (EnergyCheckStart / End). Each reports
by count; the judging runs keep check modes off (trap 136).

2.8 THE CONTACT TABLE (ACCEPTED by the user 2026-12-06, BUILT and tested 2026-12-06, runs/2026-12-06-contact-table; designed with the user sections 1-6; code facts read at 61150e83e, lead log runs/2026-12-05-lead21).
Replaces the per-cycle rebuild of each ball's contact list. Goal: the same rows as today every cycle, found without scanning and without sorting. Row order
is creation order (user 2026-12-06: order changes only rounding; no ordered list kept to replay today's sort).
Today (read): every cycle, per ball, Regather part 1 loops over every moving part (g_cullParts) by the table bound (CS:4941-4965, before grouping); GatherStatic
queries the finder for meshes (CS:1020) and Regather part 2 adds/drops mesh rows and sorts (CS:5019); GatherNonMesh loops over EVERY non-mesh host in the
registry (fixed hosts added/dropped by box distance <= reachS, CS:972-974; moving parts dropped when partOut, CS:956-961) and sorts again (CS:996-1000).
BandQuery loops over all bands for every ball, up to 16 passes (CS:1565-1667). Each list is rebuilt into a new vector with a linear search per host.
Cost (K0b, clean, C1 12 balls): Regathers + GatherNonMesh ~18.8 us per cycle; BandQuery's share of FindIslands' 19.5 us not measured.
a. Rows: per ball, one row per object, in fixed slots with a reuse counter (K5a's handles then never shift), plus a lookup from object to row. Readers walk
   the occupied slots in slot order. Rows keep their state while kept (st/gs, gsMore, endHeld, partOut, reachGap).
b. Finding: every object goes in the finder's box tree (moving parts by their sweep box, contactparthost.h:31; bands by their box). The tree is built at load and
   rebuilt whole when the registry changes (today's FinderClose/FinderBuild path; editor Update; table close). Switched-off objects (m_enabled, contact) are
   filtered at the query, as FinderRun does today (CSH:3290); nothing moves a host's box during play (read; script-moved primitives are to-do 13, not supported).
c. ONE tree query per ball per cycle (user 2026-12-06), at the cycle start before grouping, with the table bound g_cullTravel (no bound known: every enabled
   object, as today CS:4967-4986); it returns every candidate object. Today's exact tests then pick the rows from those candidates only, so the row set equals
   today's: before grouping, moving parts by CullDist - R <= cullTravel (replaces Regather part 1's loop) and bands for BandQuery by its CullBandDist test
   (CS:1574-1619, replaces its loop over all bands); after grouping, a filter: fixed non-mesh hosts by box distance from posStart <= reachS, meshes within
   reachS with their faces collected only for those (replaces GatherNonMesh's registry loop, Regather part 2's rebuild and the second sort). The mesh face
   lists and the query extent the inside check uses (FinderInsideQ's ext) stay at reachS, as today: at the table bound they would grow the face lists and change
   when a mid-step join fires. Moving parts with partOut set stay as rows, flagged out of the solve, and their state is reset, as today's drop and re-add does
   (a re-added row starts fresh, st.Reset, endHeld first sight): otherwise kept state would change how the part is met when it comes back in.
d. Today's special rules, unchanged: a pile-sleeping ball is not queried, its rows kept (CS:878); a kicker-held ball's rows are deleted (CS:887-892; KickerDesign
   1h: no surface contacts while held) and come back from the query after the kick; its ball-ball pair records are untouched; release in unified mode empties
   its rows (CS:4855-4863); a band gets no surface row (bands keep their own take/release list and per-span state; BandQuery uses the tree for candidates only);
   host removal deletes its rows (CS:5071-5080).
e. The mid-step join (a re-query inside a step that adds mesh rows, CS:3417-3514) stays as today in this piece, appending to the index; deleting it is KeepDesign
   2.7's piece (K4).
f. Every reader of a ball's rows walks the occupied slots: ReachLinks edges (CS:1465), group part order (CS:2576), held sum (CS:2118), shape build (CS:2782),
   MemSave/MemRestore (CS:5753-5802); linear searches (Owns CS:5098, trigger.cpp:233) become lookups.
g. Setting [Contact] contact_table, default 1 while tested; 0 = today's path, bit-identical. Check mode (VPX_FINDER_CHECK): each cycle, the rows compared with
   today's scan; any difference is a fault (WARN + notice, DevelopmentRules 8).
h. Tests: check-mode mismatches 0 (the same rows as today's scan every cycle, any order) on C1 drive_multi, Gorgar MB, stress MB; ball paths judged as a rounding
   change: the 750-hit accuracy bench against the 1 us reference, and on Gorgar and the stress table no failed steps, depth warnings or stuck balls; with
   contact_table 0, balls.csv identical to the baseline; then the Sonnet test: cost with 1, 2, 6 balls and C1
   (focused, worst cycles, ModelStandards 4b-4c), snapshot self-test unchanged (the 6 known, to-do 59).
i. What could break (DevelopmentRules 7): table restart / close (finder Reset, rows cleared), second table (same), editor Update (tree rebuilt), settings reload
   (contact filter at the query), an object switched on/off mid-game (query filter), a host removed (rows deleted), balls made or removed by the script (empty
   entry, first query; entry erased), pile sleep, kicker hold and release (d). Each covered by today's path being kept; checked by the check mode.

## 3. Groups under P5 on kept state: joining, splitting

3.1 What a group is (P5, AGREED): bodies computed together only while they act on each other: two balls touching or holding a live pair state (it may hold stored
stretch), a ball touching a part, a band holding a ball (BandQuery CS:1566), a magnets' pair form between two balls (CS:2768). Everything else on its own: a ball alone, a
part alone (today a fresh group per call: AdvanceAlone GS:10784; kept here too).
3.2 The cycle's links (replaces FindIslands' reach links and islands): at each cycle start, for every kept candidate pair between two groups (2.3, and each ball's
moving-part candidates), the pair is LINKED for this cycle when its gap now is at most what both sides can close in the cycle: gap <= s_a + s_b (ball pair), gap <= s_a +
the part's sweep (ball and part; the gap by one probe of each candidate part per ball per cycle, as today's ReachLinks CS:1474). Not linked: they cannot touch in this cycle by the energy law, so each steps on its own.
3.3 Joining. Level 1 (proposed for the first build): linked groups are stepped as one group for this cycle, i.e. joined at the cycle start; this is today's island rule,
on kept groups and the cheap bound. Inside the joined group the step rule already resolves the touch (arrival, touch prediction J1-J3). A join copies nothing: the two
groups' items are put together; the new ball-pair items between them start from their pair states.
Level 2 (later, only if counts justify it; OPEN K-O5): linked groups step on their own clocks and join at the first step where a touch can happen: each pair's safe
horizon from a common time t is gap / (vTop_a + vTop_b) (the energy speed bound OutOfReach already uses, GS:5283-5308); each group steps freely inside the earliest
horizon of its linked pairs; the two join when the step either would take next is longer than their horizon. This needs a resumable StepsOver (step to a time, return,
resume: GS:2568 loops to the cycle end today) and groups at a common time, which kept groups (P1) make possible and today's one-shot islands do not. It gains only where
two close bodies that do not touch would otherwise share small steps for a whole cycle; Level 1's count of such joins decides (K-C4).
3.4 Splitting: at a cycle end, a group whose members fall into separate sets by the acting test of 3.1 is split, each set its own group, if no pair across the sets is
linked for the next cycle (3.2); otherwise it stays one group (it would be joined again at the next start). The items between the sets (untouched ball pairs, a part not
touched) leave with their state written back (2.4). Grip state is per item and stays with it; no item is cut, so no energy can appear (R1).
3.5 Event order: groups are independent inside a cycle (no link between them), so their order does not change any result; each group's hit events keep their times and
Dispatch runs after all groups (CS:3943 path), as today. Level 2 would interleave groups in time; events still dispatch once after the cycle (R5).
3.6 What this gives up against today (stated, P5): Level 1 keeps today's coupling of close bodies for a whole cycle; it gains only the rebuild. The grouping bound is the
table bound, looser than today's closure in multiball: more pairs linked, larger groups (I; K-C4 counts it against today's islands on the same drives).

## 4. Inside a step: what ChooseStep and BeginAttempt keep instead of re-reading / re-copying

4.1 The start read is the last end read. Accept moves each ball by its solved move (GS:10452: centre + dc) and the final Eval at the solution (GS:10356; I: it is the Eval
the accepted move was read at) read every in-reach item at centre + dc too (Eval GS:7263, positions GS:7319): the same positions, the same arithmetic (I: same doubles). A
carried surface's coordinates likewise (qEnd, SetTrials GS:5310). So the next step's start read of an item that was in reach is that end read. Today that read is not kept
(only the layered contacts' reads are cached, h1c / hmc, GS:6174). Kept: the final Eval's end read of each item is stored with the item, and becomes the next step's start read; ChooseStep reads only
(a) an item that was out of reach (farNow) in the accepted step, (b) the step-start entries of a static surface (its other convex pieces and ridges, Hit::en GS:335), which
only the start read makes. Under P6 the entries come from the same minima pass (P6Design 5.2); proposal: the final end read of an accepted step also returns its entries,
so no start read remains for any item that was in reach (OPEN K-O6: whether today's start flag changes anything else in the read; code check K-C2 before any brief).
Across a cycle boundary inside a kept group the same holds when nothing outside moved the ball or part (2.2's events; parts stepped alone move their own state).
4.2 Items far for the rest of the cycle. At the cycle's first step, an untouched item whose start gap exceeds what both sides can close in the whole cycle (the gap test of
OutOfReach GS:5283-5308 with h = the cycle: the balls' vTop, a part's sweep skPOwn / skPAll, SkipCycleStart GS:5209) is marked far for the cycle: no start read in
ChooseStep, out of reach in every attempt with no read, no after-solve far test (the energy law proves it; FarStillFar stays for items far only by the step). The gap used
is the item's smallest over its whole object: the read's depth, every term's and every entry's (today an item can be out of reach while a term or an entry is not:
GS:3433-3435, 3726). Lifetime: the cycle (vTop is the cycle's; today ReachEnergy sets it, CS:1388, carried into the group CS:2654; under keep_world the bound of 2.1). Path change: today such an item still sets arrival limits on later steps of the cycle (rule 3, GS:3649-3653,
whenever its gap is within one longest step at the current speed and acceleration, GS:3432-3436), although the energy law says it cannot arrive in this cycle; those limits go.
Step lengths only; judged by R3 (bench).
4.3 No copies of reads in BeginAttempt. The attempt's start record of an item points at its kept start read when the positions are unchanged (today: a local Hit made, then
copied twice, GS:9688-9721); only an item read again writes its own.
4.4 The law is not copied per attempt. The Item splits into its held law (constant while touching: TakeLaw at touch start, kept, GS:1187-1195) and its step state
(touching, stretch, roll angles, lasting, memory). An attempt copies the step state only; an untouched item's law is taken once per step from its start read, not once per
attempt (its read does not change between attempts of one step). Under P6 the memory lists go (P6Design 6.3), so the step state is a small record with no heap list
(ModelStandards 4d: no allocation in step code; today the copy at GS:9743 can allocate after the use's wipe freed the lists, I).
4.5 When they must be redone: positions changed by anything but an accepted step (the stamp, GS:4891-4892: Configure, a restore of the step's start GS:9505-9509,
the energy step GS:9604, 9663, balls moved GS:9626); a group change (items renumbered); an item joined mid-step (Joined, GS:9833-9858); a placement or
any 2.2 event. A halving or go-back restarts from the same start state, so its reads stay (today already, GS:9689). Per-round end and mid reads stay.
4.6 Unchanged: the step rules themselves, the parts' StepFacts, the first guess, parts' BeginStep (each part's own state per attempt, its rows per Eval).

## 5. Where the code goes

5.1 Settings: [Contact] keep_world (P1: regions, kept candidates, kept groups; section 2-3) and keep_step (P2: section 4), each default 1 while tested, 0 = today's path
bit-identical; beside compact_contact (contactsettings.cpp:153-154, 221, 256; contactsettings.h:56; GS Settings beside compactContact), written to the log, reloaded like
its neighbours (ModelStandards 2g). Two keys so each piece is measured against the baseline on its own. Region radius: keep_region_mm (OPEN K-O1). When accepted, the 0 paths
are deleted (DevelopmentRules 6).
5.2 Pieces (REVISED with the user 2026-12-06: built into today's engine so the gain is measured on whole tables now; what works becomes a requirement of the
new core, EngineDesign 8; a deliberate exception to 'no machinery that is replaced'). Each piece working and measured against the baseline before the next:
- K0 (measurement only, no physics change): stage timers inside the gather lap and the island lap (cycle.md); counts per cycle: searches and probes per step,
  group sizes and linked pairs under today's closure, items far for the whole cycle, start reads equal to the last end read, inside-check trips. It decides
  which pieces below pay and their order (largest measured gain first).
- K1 (keep_step, exact): 4.3, 4.4 no copies per attempt: bytes identical (trap 115; trap 112 known).
- K2 (keep_step): 4.1 the start read is the last end read.
- K3 (keep_step): 4.2 far for the cycle: no reads and no step limits from items the bound says cannot be reached; bench.
- K4 (keep_world): 2.3 direct links from pair states to their balls; 2.7 nets warn and count only, the re-look deleted; 2.1's bound once its paper check sets
  the method (goal: energy that can actually reach a group, once per cycle, no iteration).
- K5 (keep_world): 2.4, 2.5, 3.2-3.4: groups kept and edited (never rebuilt), contact state kept in the group, Level 1 joins and splits; bench + snapshot
  self-test (2.6).
- Regions (2.2) only if the counts show the plain per-cycle search too slow.
5.3 Replaced or removed (on 1 not run; deleted after acceptance; SaveStart's copy already gone, 593957c7a; Regather and the region items only if regions
are built; ReachLinks / ReachEnergy replaced by 2.1's revised bound):
- CS: Regather (4863-4995) by the region test and a list difference; its dead part 0 branch now (1.1); GatherNonMesh's registry loop and diagnostic map (934-1010); the
  Refresh calls (920-924, 1031-1034); the per-cycle query in GatherStatic (1012-1044) except at a region change; SortBallsX / BallPairCandidates per cycle and the
  pair-state match (1703-1720); ReachLinks / ReachEnergy (1187-1508) for grouping (LoneReach CS:1510 for a new ball's first reach: replaced by its region at entry);
  Islands::Build per cycle (217); the per-island group build and carry in / out (2571-2965, 3676-3794) except at a group change; SaveStart's contact-list copy (5341).
- GS: ChooseStep's read of every item (SlowForces 3349-3353) for kept and far items; BeginAttempt's local Hit and its two copies (9688-9721), the per-attempt Item copy
  (9743, 9758) and per-attempt TakeLaw of an untouched item (9745); the per-use wipe of built records (BeginUse 1645) for a kept group.
5.4 Kept: the finder (query, face table, near pass, inside check: CSH:2842-3700), CullPrepare's bound (CS:677), EngageNear's first entry (CS:4523), the group step
(StepsOver, Step, Solve, Eval, Accept), WriteBack / WriteBall per ball (CS:1742), EnergyCheckStart / End, events and Dispatch, every part model.
5.5 New: per ball its region (centre, radius, list); per group a persistent Group object (instead of one static reused, CS:2574) with its item states; a kept index of
candidate pairs; per item a far-for-the-cycle mark; per item a flag "start read kept" (the stamp already says when it is stale).

## 6. Requirement by requirement

6.1 Engine requirements (EngineDesign 6.1):
- R1 energy only through drives: no law, step or book changes; kept contact state is the same state today carries, kept in one place instead of copied twice; joins
  and splits cut no item (3.3, 3.4). The energy bound decides only who is read and grouped. OK on paper.
- R2 no pass-through, no stuck ball: the region test (2.2) and the cycle's far test (4.2) are exact under the energy bound; the nets of 2.7 stay. Risk: the table bound is
  built term by term (trap 144): a term it lacks would show as a re-look or a missed-contact warning, never silently (the inside check runs on every read). OK on paper,
  counted after the build (K-C5).
- R3 today's outcomes: K1, K2 identical; K3 changes step lengths only where the energy law says the contact cannot arrive in the cycle; K4 changes item lists (supersets);
  K5 changes grouping (looser bound: larger groups, I). Judged on the 750-hit bench against keep_* = 0 (under 1 mm at the next contact).
- R4 settles, smooth: law unchanged; P2 for a still ball (sleep when inputs do not change) is NOT in this design (OPEN K-O7: a separate piece; the pile-sleep path exists,
  off by default, contactsettings.h:29).
- R5 events: unchanged order and latency (3.5).
- R6 cost: section 7.
6.2 Requirements.txt:
- A cord: a band's balls by its query (BandQuery CS:1566) become a kept band group; a ball enters it when its region's list holds the band and the band takes it (today's
  rule), leaves when the band lets go. A8 (no stock, shared path) unchanged. A9 cost: no rebuild per cycle for a band island.
- B piles: a resting pile is one kept group: no per-cycle rebuild of its 6-18 balls' lists and items (B1, B2: 18 balls 786 us per cycle today, M B2.4, of which the rebuild
  share is not measured). B3 a hit into a pile: the striking ball's group joins the pile's when linked (3.3). B4 unchanged law. B5 soft contacts unchanged.
- C switches, E gates and spinners, G stand-ups, I drop targets, H plungers: parts as region candidates by their whole swept range (2.2; OPEN K-O3 per part); a part alone is
  a kept group of one (AdvanceAlone without a fresh group per call). I8 rising target: a drive, part of the part's own state; no event needed.
- D jet bumper: D11 (state changes between steps as events) and group changes both happen at step or cycle ends only; D14 (a skirt at rest adds no unknowns): the
  skirt joins a group only when a ball touches or is linked to it (3.2).
- F kickers: held / freed ball (CS:888-893) is a 2.2 event; F4 kick offset = placement (NotePlaced); F10 virtual kicker parks and restores: placement.
- J touch prediction: J1 one rule: 4.2 and 3.2-3.3 use the same energy bound OutOfReach uses; J3 the step still ends at the touch inside a group; J4, J5 (no zero-length
  steps): Level 1 adds no step ends; Level 2's horizons must not cut steps short (a join instead, 3.3). J6 moving surfaces: a part's sweep.
- K long steps: K2 (cost grows with balls that touch, not those that could reach them): Level 1 still couples linked bodies for a cycle; Level 2 is the piece that meets K2
  fully (K-O5). K5, K6, K10 unchanged.
6.3 ModelStandards traps (section 6, by line):
- 86 bound left out a part's drive, 144 bound built term by term: the table bound carries both risks; nets 2.7; K-C5 counts re-looks with the bound's terms printed.
- 87, 89 per-ball stores past play / destroyed parts: regions, kept groups and candidate indexes keyed by ball or part are cleared at a ball's removal, at play end and at
  EndTable (the 'ball entries at table start' log line must stay 0).
- 98, 114 state outside the snapshot / first guess kept between steps: kept groups, regions and far marks go into SaveStart and the self-test (2.6, K-C6); the first guess
  is the ball's: its last acceleration is kept in its owned state across cycles (user 2026-12-08, GapTurnDesign 7; was 'aLast in the group, as today').
- 118, 119, 126 a kept read or field used by another shape or kind: built records are kept only with their own group; work records are still wiped per cycle (2.5); a kept
  start read (4.1) is used only by its own item at the positions it was taken (stamp).
- 123, 135 limits: no cap on region lists, groups or items (storage grown between cycles).
- 133 a touch watched only for positive gap: far-for-the-cycle uses the smallest gap over the object, terms and entries (4.2); a touching or overlapping item is never far.
- 136 check mode changes the path: no check mode is part of the judged path; counts only.
- 142 worst cycle from an unfocused run: judge by deterministic work counts (queries, reads, group builds, steps), not wall time.
- 146 a cost principle lost in the build: each piece states its expected count change (queries per ball-cycle, reads per step) before it is built and is measured after.
- 116 one shot depends on the shots before it: kept state makes this stronger (a group's history); compare a shot alone and in its drive when a difference appears.
- The others (85, 88, 92-97, 99-113, 115, 117, 120-122, 124, 125, 127-132, 134, 137-141, 143, 145, 147-153): law, step rule, part models, test practice: not touched.

## 7. Cost: average and spike (all I from the M tables; nothing measured on this design)

7.1 12-ball multiball cycle (C1, 218 us M):
- Gather lap 42.0 (M) -> about 6-10 (I): CullPrepare stays 2.6; region tests 12 x ~0.1; queries only for balls leaving their region, about 12 / 15 per cycle at Q 10 mm
  (I, 2.2) x (1.09 query + a list difference ~1) = ~2; candidate pair tests and links ~1-2; EnergyCheckStart and PairFirstSight as today (in the ~20 unassigned, share
  not known).
- Island lap 34.0 (M, not split) -> not known until K0 splits it. If most of it is build, wipe and carry in / out (I, from 2.5's inventory: a wipe of four Hit buffers per
  item per island, Configure, two state copies), a kept group leaves the per-cycle inputs only: I guess 5-15.
- ChooseStep + BeginAttempt 24.6 (I from M, 1.2) -> about 12-17 (I: per step about 0.4-0.6 us of 1.21 saved: the start reads, ~1.45 items x ~0.25 us per static read
  (T2) = ~0.36 us of ChooseStep's 0.88, far items unread, and part of BeginAttempt's 0.33 in copies; T1 splits neither).
- Total: 218 -> about 140-160 us per cycle (I: savings 32-36 gather + 19-29 island lap + 8-12 step start), i.e. 18 -> 12-13 us per ball-cycle. Not the 3-4x EngineDesign 7.0 needs: P1 / P2 remove the bookkeeping (76 us, 35 %);
  the steps (129.6 us, 59 %) come down only with P3 (fewer steps) and P6 (cheaper rounds).
- One ball with moving parts (C2, 21.8 us M): gather 4.08 -> ~1, island lap 1.2 -> ~0.5, step start (12.2 / 7.04 = 1.7 steps per cycle x 0.95 us = 1.6) -> ~0.8, parts
  alone 3.2 (a kept group per part saves its build; share not known): about 21.8 -> 17-18 us (I).
7.2 Spikes:
- Pinch cycle, 35 steps (bumper shot unit 7.10 us per step, M): ChooseStep + BeginAttempt 36 us (I) -> about 15-20 (I); the steps' Eval and solve unchanged. About 6-8 % of
  the pinch cycle's ~250 us (I). Its cut comes from P3 (the ring's driven contact setting no step, EngineDesign 7.1 row 7).
- Region and group changes are the new spikes: a ball at 3 m/s remakes its region every 2-3 cycles (one query 1.09 us mean, 2.9 p99, M); a join or split rebuilds one group
  (a share of today's 34 / 6-12 islands = ~3-6 us, I). Worst: every ball and group changing in one cycle = today's full rebuild (no worse than today).
- A table-bound jump (a flipper fired: its energy cap enters every ball's s_i) can fail many region tests in one cycle (I; K-C3 counts it). OPEN K-O2: if it does, a
  per-ball bound (today's closure, or the ball's own energy plus parts in its list) for the region test only.
7.3 Checks before code (CLAUDE.md 4; none is a law or solver term, so no finite-difference paper model is needed; each is a code or count check):
- K-C1 the 34 us island lap and the ~20 us gather remainder split by stage (K0 build, one load + the three drives).
- K-C2 the start read with the start flag against an end read at the same positions: field by field in the code (Probe's start branch), then a count in K0 of how often
  they differ.
- K-C3 region exits per ball-cycle and faces per read at Q = 5, 10, 20 mm (K0 counts on Gorgar and the stress table).
- K-C4 islands under today's closure vs the table bound on the same drives (sizes, linked pairs per cycle).
- K-C5 re-looks and missed-contact warnings 0 on Gorgar, stress v2 and the three drives with keep_world 1.
- K-C6 snapshot self-test 0 differences with kept groups.
After each piece: one Gorgar load (failed steps, depth warnings, stuck balls, cost), the 750-hit bench against keep_* = 0, the three drives MB / FG / BC with VPX_EVAL_PROF
and the cycle timers, the stress table, balls.csv md5 at keep_* = 0 against today's (bit-identical), deterministic counts (trap 142). Caps set by the lead per brief.
7.4 Reading and recommendation: on paper the design meets every requirement (section 6) with the energy bound the code already computes, and adds no law, cutoff or
timer. It removes most of the 35 % bookkeeping of a multiball cycle and a few percent of each step; it does not by itself reach the 3-4x EngineDesign 7.0 needs, and it barely
touches the pinch spike. Recommendation: build K0 (measurement only) first, since the 34 us island lap and ~20 us of the gather are not split and the region size, the
bound's looseness and the start-read equality decide which pieces pay; then K1 and K2 (exact, small), then K3, K4 and K5.

## 8. Open questions (for the user, one at a time)
K-O1 Region radius Q: one setting, proposal 10 mm, set from K0's counts (region exits against faces per read).
K-O2 The bound: the table bound alone (cheap, loose in multiball) or today's group closure kept for grouping (14 us at 12 balls, tight). Proposal: table bound, closure
     only if K0 shows the loose bound costs more than it saves.
K-O3 Each moving part's whole-range swept region: does every part's interface give it (Reach)? A part with a huge range (a flipper's arc, a spinner) is then a candidate
     for every ball whose region meets that arc (cheap: a part probe only when linked).
K-O4 Script writes that change contact (Collidable, IsDropped, enabled): where each lands, so it can mark the hosts changed (an event) rather than every ball checking every
     host every cycle as today.
K-O5 Level 2 (groups on their own clocks inside a cycle, joining at a horizon): only if K0 / K5 show close-but-not-touching bodies sharing steps cost a material share.
K-O6 Whether the end read of an accepted step should also return the step-start entries (no start read at all), or the entries stay a start read of their own.
K-O7 A still ball or pile whose inputs do not change (P2 "nothing recomputed when its inputs have not changed") not stepped at all: a separate design (pile sleep exists,
     off by default; the user left it open in to-do 10: a ball on a flipper never sleeps).
