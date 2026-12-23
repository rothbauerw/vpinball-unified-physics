# Per-round contact cost (rewritten by lead 41, 2026-12-20, on the user's word)
The full earlier text (leads 39-41: lenses' detail, stage reads, tracking 6.1-6.11, test margins 7.1-7.12, hand-over notes) is in
runs/2026-12-20-lead41/RoundCostDesign_before_rewrite.md (this file was never committed). Tags: [code] read in the code; [meas] measured, with its run; [inf] reasoned only.

## 1. Goal and requirements (the user's) (AGREED by the user 2026-12-20)
- 12-18: "Shared, simple, and as fast as possible." "No stone unturned. This entire process. Not one piece. We can break it into smaller pieces, but when we're
  done we have to be able to say there's nowhere to squeeze any more time out of this." Scope: the whole chain of a solver round (each pressed surface's read, the
  friction grouping, the slope rows) and the step's and attempt's start. Done when every stage is gone or at a cost named as its floor.
- 12-20 priority: "Right now the whole engine is an order of magnitude too slow, so until that's addressed it's pointless": speed first; design changes that
  do not cut cost (e.g. one object behaving like three) wait until it is proven the engine can be made fast enough.
- 12-20 speed bar for a change: significantly faster, preferably 10x, at least more than 2x, measured with timers off (bench.ps1 -Timing pairs).
- 12-19: byte-equal ball paths desired, not required: a better way that stays correct is taken; its path difference is explained.
- 12-20: "An object is an object is an object. A contact is a contact is a contact. I don't care if it crosses faces or seams or whatever." A contact's identity
  never depends on faces, edges, corners or seams; crossing them inside one object is not an event. "We need to build for all shapes." A part drawn as one mesh
  or as several gives the same contacts (today each ball-object pair is its own item: open).
- Lenses (12-18/19) for every stage: (a) not needed; (b) already known; (c) known in a shared source; (d) a faster exact calculation; (e) bounded out by a cheap
  bound; (f) kept across rounds while its inputs are unchanged; (g) no copies; (h) a simpler model with the same physics.

## 2. Measured
2.1 Gorgar step shares [meas, runs/2026-12-18-lead39/eprof_sz_MV.csv by parent, timers on, 9d4e8af78 (before W1 and read part 1), rawStep 3495 ms]: all surface
    reads 19.6 % (472 ms inside solver rounds, 214 outside); BeginAttempt 6.7 %; ChooseStep 5.1 %; friction slope rows: turning half 4.7 %, per group 3.1 %, push 0.9 %;
    Accept 4.5 %; parts' own Eval 3.9 %; contact grouping (CidGroups with FillGroup) 4.1 %. Stress: not yet split by parent (rough, sz.md: slope rows ~13 %).
2.2 One held read of a fixed surface, Gorgar [meas, same file, end + mid kinds]: ~195 ns. Finding the pressed pieces (walk 17 + tests 28) ~45 ns; after it ~150 ns:
    setup 46, tail (soft cut, deepest, merge) 32, FeaturePressed head 9 + node copy 15 + patch list 27, probe tail into the result 21. Most Gorgar reads press one
    piece; then the merge never runs (FeatureReadTail returns at fewer than 2 nodes, coresurfaces.h ~5418): those ~150 ns are copying and list building.
2.3 Counts [meas, sz.md, hc2.md]: pressed piece ids unchanged from the last round in 94 % of Gorgar rounds, 63 % stress; one patch in 99.95 % of reads with
    patches; held pieces tested per read 1.62 Gorgar, 6.85 stress (~1 pressing); 2.0-2.1 rounds per step.
2.4 Since 2.1: W1 -4.2 % stress contact time; read part 1 -7.5 % stress, -5.8 % Gorgar; borders equal (section 3).

## 3. Done (committed, user OK) (AGREED by the user 2026-12-20)
- W1 4ef74ad1a: one Eval with the Jacobian at the quick test. Read part 1 8606d0735: result resets, one reach test, no always-on counters, no ball copy.
- Borders 090d83b50 (one calculation per border, seams out of face outlines; neighbour lists at load, unused until tracking).
- Step 1 a28e251d6 (user OK 2026-12-20): every read's answer written once into the result; byte-equal, bench unchanged; contact time no measurable change
  (Gorgar 18.38 -> 17.89 us, stress 129.33 -> 131.09, inside the spread): the copies were ~35-40 ns of a ~195 ns read; setup, merge and patch building remain.
- Not pushed: 090d83b50, a28e251d6.

## 4. The path (AGREED by the user 2026-12-20; step 1's timing pair is also the first measure of today's build)
1. The answer written once (section 5): DONE a28e251d6, no measurable gain (the copies were ~35-40 ns of the read; the lead's '3x' misread the profile).
2. Measure again (timer pair + a stage profile). The piece tests are then most of the read: cut them by the option the numbers favour (section 6).
3. The other blocks, largest first by the measure in 2 (detail per stage in the backup's old section 4): friction slope rows (J2 duplicate products, per-contact
   terms worked out once, one 6x6 block per body pair; J3 part load slope; J4 keeping J across rounds, a convergence design call for the user); step and attempt
   start (A1 one law per item per step, A2 no attempt-start copies, A3 retried attempts not redoing per-step work); contact grouping (G1 contact map kept while
   ids are unchanged, G2 a one-patch contact takes the surface's own values, G3 the step-start side once per step; R2 the read's structure kept across rounds); Accept.

## 5. Step 1: the answer written once (AGREED by the user 2026-12-20)
5.1 The read writes its answer once, straight into the round's result (Hit) in place: each pressing piece's node goes to the Hit's node, patch and peak fields as
    it is found. Deleted: the thread-local node / feature / link lists and the FeatAnswer copy (coresurfaces.h FeatureReadHeld, FeatureReadTail), the PressedNodes
    and PatchPieces copies (contactsurfacehost.cpp FeaturePressed), ProbeTail's copies (contactsystem.cpp), outputs no held read reads (ids, first / count, reffFar,
    peaks, within), repeated clears in the setup.
5.2 One pressing piece = one node = one patch = one contact: written directly. Two or more (creases, cups, ring spans): today's merge, unchanged.
5.3 Physics unchanged: the same pieces, tests and arithmetic; a contact moves over faces, edges and corners with no event, as today. Target byte-equal.
5.4 Gate: held = full read (VPX_COMPACT_CHECK 0 misses), snapshots 0, 750-hit bench, timing pair against 090d83b50 (bar: 2x on the read).
5.5 Expected [inf]: one-piece held read ~195 -> ~60 ns. The same tail serves the full read and the reads outside the rounds (step start, touch check).
5.6 Every read in this piece (user 2026-12-20: no work left undone): fixed surfaces, slide meshes, hinge sides and the flipper bat (all share the held read up to
    its tail; a part's columns are written by its GroupHeldColumns in place of ProbeTail [code: contactbatpart.h:918, 931 for the bat]), and reads with 2 or more
    pressed pieces (their copies go; only the merge's own arithmetic stays).

## 6. Options for step 2: cutting the piece tests (open, none dropped) (AGREED by the user 2026-12-20)
6.1 Tracking (lead 40; agreed with the user section by section 12-20): each contact keeps the face, edge or corner it touches and tests it alone, stepping to the
    neighbour across a failed border. Built to runs/2026-12-19-lead40/t2f.patch (TEMP in, not committed): tests stress 85 -> 19 M, Gorgar 2.55 -> 1.38 M, energy
    gains 0, revisits 0; 22 wrong reads left in four traced classes (t2f.md). Never timed; Gorgar's playfield reads test one piece already (no gain there).
6.2 Test margins (lead 40): each piece keeps how far the ball can move before its own test could flip; a read re-tests only pieces whose margin is used up.
    Independent review runs/2026-12-19-lead40/rev.md: 18 holes in the written form (a sign, the tube test, records per role, rim bands, the bat).
6.3 Facts any option must meet: the pieces next to a pressed one are as close as it is, so distance alone cannot skip them (R1, stopped 12-19: +8 % skips); trials
    are bounded only by the cycle's reach (tr4.md); the end and mid reads of one round can press different sets.

## 7. 12-21 (lead 42): measured in play, and the lean-engine route (NOT reviewed section by section; facts from runs/2026-12-21-lead42/log.md)
7.1 Play vs bench [meas]: a resting ball costs 2.8x the bench in play for byte-identical work: sleep between cycles ~11 us, the cycles after each frame
    (frame work on the physics thread; drawing a small part) ~13 us, quiet cycles ~10 us (cold starts, inf). A physics-only core: a VPX restructure
    (handoff.md, prepframe.md: the script runs inside the 1 ms loop; drawing reads everything the script sets). The bench understates play cost.
7.2 Budget (derived with the user 12-21): 60 Hz frame 16.7 ms / 1.6 (i5-10400 class) = 10.4 ms of this machine; minus frame preparation ~1.0 ms (p99,
    Gorgar) and script >= 2 ms (user, Gorgar, a light-script table) -> physics <= ~7.4 ms per frame, ~440 us per cycle averaged over the worst frame.
7.3 Stock measured (stock.md, focused play, Gorgar, a ball rolling alone): stock physics ~4 us per cycle; today ~43-47 (10x); lean step (lean2) 31.
7.4 Kept-ball prototype (alone.md, alone2.md, alone2.patch, THROWAWAY): a lone ball on the playfield keeps its contact, plane, state and a clearance across
    cycles; no gather / islands / group build / energy check; LhSolve one step per cycle; leaves on anything within the clearance. Path = today's within
    0.04 mm; kept on ~80 % of lone rolling cycles; physics 7.5 us per cycle (ball 2.9, parts stepped at rest 4.25 vs stock 0.37). User: promising, but the
    list / grouping / steps / books come back as other things come near ("that's what's killing us"); parts at rest are not the problem.
7.5 User's question (open): can the engine work without grouping and / or without Newton solves? Outline agreed: hard contacts (playfield, walls, metal
    posts, ball-ball) as bounces from the law + resting contacts (ModelStandards 3a); soft contacts (rubbers, bands) by short simple steps (user: ball moves,
    spring pushes back, no complex solve); piles by per-contact passes. Proof, each piece alone against accuracy, energy and the budget in play:
    1 hard hits, 2 rubber hits, 3 piles (turn table test 4), 4 each timed in play.
7.6 Earlier hit work found: one-shot paper 11-22 (runs/2026-11-22-impact-paper: playfield 74/74 with each hit's own e; wall 197/210, ramp 112/125;
    misses: no tangential rebound, playfield pressing during wall hits); local hit 12-04 (HitDesign, M88, M102; runs/2026-12-21-lead42/localhit.md):
    80 of 750 bench hits took it (playfield 74, wall 4, ramp 2, rubber 0); in play 66 % of refusals = today's energy-reach group, 27 % shape (planes only);
    the user: accuracy yes, cost is the issue; it was narrowed by the machinery. Next: the user's choice of route for hits (local hit inside the kept-ball
    frame vs one-shot vs short simple steps), then the kept list with walls and posts near.
7.7 Local hit inside the kept frame (keptHit.md, keptHit.patch 796f8733, THROWAWAY; user chose it 12-21): hard hits on held planes stepped by LhSolve at
    tc / local_hit_steps until the law's separation, touch by GroupStep::TouchRoot. Kept cycles' physics 8.3 us (stock 4.35, today 47.3); ~35 us per hit in
    play [derived]; energy clean. But walls and ramps almost never enter: play landings 157 / walls 3 / ramps 0, bench walls 0 / ramps 0. The kept list's
    clearance stops at anything that is not a flat plane: switch parts' reach, rubber boxes, flipper reach, a held wall's or ramp's own edges. Not run: the
    750 bench against the 1 us reference (k5 / k25 sets); vs today 54 of 750 differ over 5 % or 2 deg (30 walls, mostly under 0.3 m/s).
    Next (for the user): how the kept list holds what is near (rubbers, posts, switch parts, flippers, edges) without falling back to the full rebuild.
7.8 Short simple steps in the same kept frame (short.md, short.patch 1e3e52a9, THROWAWAY; semi-implicit Euler, h = 0.2 / w_max): 36-38 steps per cycle at
    rest and rolling (the grip spring sets w ~7e3/s), ~22 per hit cycle. Kept cycles' contact 7.1 us vs the local hit's ~5.3 on the same cycles; per hit
    ~9 us vs ~35 [derived, in-engine clock]. Energy gains (rule 10c faults): hits up to +51 uJ on the bench (244 of 1722 over 1 uJ), cycles up to +252 uJ;
    bounce trains return more than the law (0.913-0.920 vs 0.893-0.898). Outcomes vs the local hit: 0 of 750 bench hits differ over 5 % / 2 deg.
    Reading [inf]: short steps suit hits, the local hit suits lasting contacts; short steps break the energy rule unless their steps shrink further.
7.9 Where short steps gain (verlet.md): the normal (Hertz) push only (pressed steps, the step after the touch where Euler's start force is 0, the exit step
    acting past d = 0); grip / roll / twist < 0.3 uJ. Velocity Verlet at the same step rule and ~same cost: hits max +0.7 uJ play / +0.38 uJ bench, 0 over
    1 uJ (Euler 25 / 244); bounce returns 0.894-0.901 (local hit 0.893-0.899, Euler 0.914-0.920); 0 of 750 bench hits differ from the local hit. Open: 5 play
    cycles over 1 uJ (max 18.9, untraced); the exit step could end at d = 0 (TouchRoot on the opening side); 36 steps per resting / rolling cycle remain.
7.10 Longer steps at rest (rest.md, rest.patch 38e6b86a): a rest share 1.0 outside hits: steps per cycle 38 -> 8, kept contact 8.9 -> 3.8 us, paths within
    0.001 mm, hits under 1 uJ; but 14 cycles over 1 uJ (max 258 uJ), nearly all the exit step (push past d = 0) taken at the long step. Next [lead]: end the
    step at the contact's opening (d = 0) so no push acts past separation at any step length; then recheck one 57 uJ pressed-spring cycle.
7.11 Exit cut (exit.md, exit.patch 78a3f752): steps end at d = 0 to rounding, but gains remain (12 cycles over 1 uJ at share 1.0, max 128 uJ): the averaged
    push over a long step on the stiffening Hertz curve while the squash changes a lot within the step (opening or closing) [inf]. Options: long steps only
    while the squash is steady; or each step's normal push from the spring's exact energy change (closed form, no iteration) [inf, untested].
7.12 The energy-matched push (epush.md, epush.patch ecb137c1): FAILED. The spring's error goes to ~0, but the move was already made from the half-step speed,
    so the error moves into the damper and grip (worst hits +42 uJ, 5 over 1 uJ where Verlet had 0) and ~1/3 of contact steps have no answer. Left: long
    steps only while the squash is steady (option a, untested).
7.13 Squash-only short steps inside each long step (the user's idea; sub.md, sub.patch 404ac528): cycles over 1 uJ at long-step share 1.0 / 1.5 / 3.0:
    4 / 6 / 2 (max 105 / 102 / 19 uJ; before 12, max 128); hits under 1 uJ; long steps per rest cycle 8 / 5 / 3, cost unchanged. The remaining gains are
    mostly entry steps (a contact closing inside a long step), not yet split; next: the touch joins the short steps.
7.14 The missed return landing (sub2.md, sub3.md, sub3.patch 5fee7b48): after a micro-bounce the exit cut leaves the ball at gap exactly 0, leaving; the touch
    rule ignored gap <= 0, so its return was never predicted (proved: 209 such steps, 15 landing unseen). Fixed in TouchRoot (2|v|/a). Then at long-step share
    1.0 / 3.0 / 5.0: 1 / 2 / 3 cycles over 1 uJ, max ~11 uJ; hits all under 1 uJ; rolling 2-7 long steps plus ~24 squash-only steps per cycle. Open: exit
    rises in the cycle after a wall hit (2-11 uJ), one wall-hit cycle with a grip part; the landing split inside the step never runs (landings cut by the
    caller at the hit share).
7.15 The rises left (trace.md, per-step trace): A, 5 of 6: the last step into d = 0 takes the push's mean (F0 + 0)/2, half of F0, against the Hertz store
    0.4 F0 d: +25 % of the store at that step's start depth; the step there is long because the spring is soft near d = 0 [inf from the law]. B, 1 of 6: a hit
    split by the cycle's end: damper and sliding-grip work over the mean speed vs the actual move; the hit as a whole loses 19.8 uJ. Next (lead's proposal,
    not agreed): size the short squash steps by the depth change, the last piece into d = 0 small enough that its 25 % error stays under the 1 uJ rule.
7.16 Squash steps sized by the push's error (sub4.md, sub4.patch 0b09e42d; error budget 0.5 uJ per exit, steps halved until met): exit rises gone; cycles over
    1 uJ at share 1.0 / 3.0 / 5.0: 1 (1.3 uJ, damper) / 0 / 2 (cause B 11.0; one hit-share cycle 1.95); hits clean; cost unchanged. Open: cause B (a hit split by
    the cycle end); hit-share steps not sized; whether to keep the long-step layer at all (saves ~3-4 us per rolling ball, lead 12-21).
7.17 Cause B (hitsplit.md, hitsplit.patch 460520c6): a booking split, not a gain: Verlet's energy rises inside a hit and comes back by its end; the hit as a
    whole loses ~20 uJ. Booking a hit still open at the cycle end into the cycle where it ends: 0 cycles over 1 uJ at long-step share 3.0 and 5.0, hits clean.
    Left: one 2.6 uJ cycle at the normal step length (pressed at both ends, no hit, untraced). Open for the user: judging a hit by its whole, not per cycle.
7.18 Constant step through each hit (consth.md, consth.patch 1b394b5b; the user doubted 7.17 was more than luck; it was: without it 4 hit bodies made up to
    +3.9 uJ, hidden by entry-step losses): one step per hit from the peak stiffness, kept to the law's separation across cycle ends; entry and exit pieces sized
    by sub4's bound. Every hit's body, entry and exit each under 1 uJ (body max 0.007 uJ), whole hits never gain; cycles over 1 uJ 0 at 3.0 / 5.0. Steps per
    hit unchanged (~38). Open: the ball written up to one hit step past the cycle end (events, hand-back untested); one 2.6 uJ no-hit cycle at 0.2.
7.19 Measured cost of the current prototype (hitcost.md, focused play, timers off, 2 runs): cycles with a hit: physics 13-16 us (contact 9-11) vs today 53,
    stock 4.9; resting / rolling: physics 8-9 us (contact ~4) vs today 47, stock 4. A hit: ~40 steps over ~1.8 cycles, ~17-20 us of contact in its cycles
    vs today ~89. Parts stepped at rest ~4-5 us of every cycle (stock 0.4).
7.20 The local hit timed the same way (lhcost.md; keptHit + the hit list; local_hit_steps 8 by an ini copy): cycles with a hit: physics 16.8-17.3 us (contact
    9.6-9.7), ~12 steps per hit; resting: 7.2-7.9 (contact 2.7-3.1); energy exact (no step or cycle near 1 uJ), no failed step. So, same basis: the local hit at
    8 steps costs about what short steps cost on hits and a little less at rest, with energy exact by construction and none of short steps' added rules.
    Not compared: accuracy against the 1 us reference (needs curved shapes and moving parts in the kept list first: user 12-21).
7.21 A rubber ring in the kept list (postA.md, postA.patch 683a1750): never entered: the kept state is entered only when nothing else is within the cycle's
    reach (LeanTry's offer), so a ring can never be in it. The user's point (12-21): both methods must work outside a kept state. Next: a near-list of every
    kind (flat, curved, rubber, parts) built from the ball's query whenever things are near and refreshed on travel; then the ring (Rubber9, away from bands)
    in both methods (brief_post.md; pieces built: TorusRead, RowsOf, RingDepth / RingNow, DOfE with the layer, drive_ring.txt). User expects short steps to win
    once slopes come in (12-21).
7.22 Entry at any one-ball cycle end (entry.md, entry.patch 493be121, user: 'get rid of the kept requirement'): 1 of 4 Rubber9 hits kept; that hit GAINED
    +972 uJ (out 0.308 vs in 0.303 m/s): the constant hit step taken from the peak stiffness came out 474 us, ~36x the step rule, w h ~7.6 > 2 (unstable) with
    the ring's layer law [inf, not traced]. The other 3: the kept ball leaves at the ring's clearance a cycle before the touch, and the ring cannot join a kept
    ball (no near-list refresh while kept). Kept ring cycle cost (one timing run): physics 12.1 us vs today 77.9, stock 9.0. Next: a near-list refreshed while
    kept (supported items join instead of ending the kept state); the hit step for the layer law (DOfE / peak stiffness with cL > 0) before any ring timing.
7.23 Any static hit by short steps from today's hit start, no kept ball (anyhit.md, anyhit.patch 5c85dbc0; user: 'a hit is a hit'): runs on every class with
    no stuck ball, 634 of 750 bench hits taken. But against a fresh 1 us reference it is less accurate than today (over 1 mm: 36 vs 10; ramps 8.8 mm, rubbers
    7.1, walls 2.4 worst) and its energy is clean only on the playfield (walls / ramps / switch lanes up to +29 mJ or large losses; steps cut to 0.015 us by
    repeated entry halvings). Cause not traced [inf: the read jumping between faces / edges between steps, or grip stretch carried across a turning normal].
    Cost per hit (engine clock): 61-98 us vs 73-187 for today's event points.
7.24 The large energy errors traced (anytrace.md): the normal damper's term on the hit's long steps (10-13 us) at 120-320 um depth: its work taken over the
    mean speed, its loss over the read's depth change, which Verlet's move does not match [inf, code]. Not read jumps, not grip across a turning normal; the
    tiny steps carry ~0. Not settled: real gain or only the book (map the traced hits to the judge's exit errors); whether the hit step should also follow
    the damper's rate. Next (lead's proposal): book the damper's loss over the move the step actually makes, then see what is left.

## 8. Plan of attack (AGREED by the user 2026-12-21: short steps; one scoreboard; a phase failing its gate twice goes back to the user)
0. Scoreboard, used by every later step and nothing else: energy per hit booked over the move the step actually makes (a gain is a real gain); the 750
   bench against the 1 us reference (hits over 1 mm by class); cost timed in play on the same cycles as today and stock.
1. Static hits by short steps from today's hit start. Gate: bench no worse than today (10 over 1 mm on 12-21), no real gain over 1 uJ per hit, cost per hit
   below today's. Fixes taken largest first by the scoreboard; a fix that does not move it is dropped.
2. Resting and rolling on the same stepper, no kept ball. Gate: cost per resting ball near stock's, paths unchanged.
3. Moving parts: flipper first, then the jet bumper and gates. Gate: the scoreboard on their hits.
4. Balls together: ball-ball, piles, turn table test 4.
5. Worst frames in play (Gorgar, turn table test 4) against the ~440 us budget; then remove the old machinery.
The local hit (a solve) stays the fallback only if phase 1 fails its gate twice.
8.1 Baseline board (score.md, runs\2026-12-21-lead42\scoreboard\, 12-21): short steps from today's hit start (anyhit) vs today. Energy: 151 bench hits over
    +1 uJ real gain (max +2.7 mJ; the old +29 mJ was the book). Accuracy: 36 vs 10 over 1 mm. Cost in play, same cycles: hit cycles ~40 % MORE than today
    (contact 70 vs 51 us): the old machinery still runs round each hit. In the kept ball the same hits cost 13-17 us per cycle. So phase 1's cost gate cannot
    be met while the old machinery runs: open for the user.
8.3 Phase 1 on the new core (AGREED by the user 2026-12-23), in this order, each step's check passed before the next; a check failed twice goes back to the user:
    (1) short steps right, in the prototype (score.patch in wt-bench-2, never committed): the too-strong grip on ramps and walls, then the rubbers, then the hits
    that gain energy. Check: the bench no worse than today, no hit gains energy. Then, once those pass (user 2026-12-23): each contact at its own pace: long steps
    for the rubber, short ones inside them only for the stiff playfield's squash (as 7.13-7.16 did for a ball on the playfield alone; not tried with a rubber). Why
    [meas, bench]: a rubber alone steps up to ~430 us, a rubber with the ball on the playfield ~20-30 us, the playfield's own. Same check, and fewer steps per hit.
    (2) the light shape read: only what (1) shows a step needs, creases and corners
    included. Check: same ball as the full read, much faster per read. (3) the list of what is near the ball, every fixed shape, refreshed as it moves. Check: no
    touched surface ever missed. (4) all in the new core, written clean in the unified engine behind its own switch: flight, hits, rolling, resting. Check: the
    bench, then cost in play against today and stock on the same computer. Facts: runs\2026-12-23-lead43\log.md.
    SIMPLICITY CHECK (user 2026-12-23), after step (1) and before step (2) is designed: go through what the engine carries today and what the prototype added,
    piece by piece: what physical behaviour each serves, how often it is needed [meas], whether it is needed at all, and the simplest form that keeps it. Nothing
    goes into the core that has not passed it. Known so far [meas, full bench, l43r2]: under 1 % of pushes involve more than one place on an object or a round
    edge. In the core a rubber ring is one true ring, never straight pieces (user 2026-12-23; RingTorusDesign, built 12-16, never merged).
8.4 The grip and slide law for short steps (AGREED by the user 2026-12-23; replaces KinkDesign 4e's slip for them): a spring (with its damper) from the ball to a
    rubbing pad on the surface. Trial force T = k x + c u (stretch x, contact point speed u). Gripping: the pad holds while |T| <= mu_grip N. Sliding (|T| over it):
    the pad slips along T at s = (|T| - mu_slide N) / c, friction mu_slide N against it, the stretch moves by u - s (it stays loaded while sliding); grips again
    when |T| <= mu_slide N. Losses: mu_slide N |s| (never below 0) and the damper's c |u - s|^2. mu_slide = ratio x mu_grip, one ratio per material, all 0.8 to
    start: NOT MEASURED (rubber's real sliding friction also changes with speed). Today's mu values are labelled grip values; to be checked one by one.
8.5 STATE 2026-12-23 (lead 43; log runs\2026-12-23-lead43\log.md). Prototype = frame.patch there (on a28e251d6, in wt-bench-2; VPXBench_frame.exe); run it with keys_core.txt and env
    VPX_TEMP_ANYHIT=1, VPX_TEMP_PAD=1, VPX_TEMP_SEPC=1, VPX_TEMP_RING1TWO=1 (onegrip.patch adds VPX_TEMP_ONEGRIP=1). Judge with fastjudge.py against l43rfe0 (1 us, friction_edge 0).
    Fixed: the slide law (8.4), the hand-over in slow rubber hits (local_hit_hold 60), one contact per pressed place, a round edge as one push, the grip's axes. Full bench, exit direction
    over 2 deg of 748: short steps 5 (3 of them from the hit's start, not the steps), today 3; mean 0.12 / 0.15 deg. Step (1) NOT passed: 45 of ~8300 hits still gain over 1 uJ (largest
    0.17 mJ; suspect: contacts born already pressed at a step's end), some lose up to 3 mJ unexplained; 0.8 slide ratio runs but has no reference; the prototype crashes with a ball seated
    on a hole's edge. Then the split pace (8.3). The SIMPLICITY CHECK is SimplicityCheck.md: pieces 1-6 decided, 7-10 open (next: 8, twist, needs its own switch).
    The laptop is ~4x slower than the desktop: no timing here compares with the older ones.
8.2 Answered 2026-12-23: the new core (8.3). As it stood 12-21: the user asked 'or build this on the new core?' (EngineDesign 8: kept groups and contacts, its own switch, no hand-over
    to today's engine, bench and play shots it covers only). Lead's answer: yes (the measured cost is the machinery; the kept ball is a small core). If agreed,
    phase 1 = the core for one ball on fixed surfaces: a near-list of every kind with no kept requirement, short steps for every contact (anyhit's per-step
    shape reads), write back only inside the core. Still to fix whichever way: 151 real energy gains (ramps 61, rubbers 40, playfield 32, walls 18; max 2.7 mJ,
    the step not located) and 36 hits over 1 mm (today 10). Starting points: runs\2026-12-21-lead42\score.patch (= anyhit + scoreboard on a28e251d6),
    scoreboard\README.md, the baselines it names; lead 42's log end.
