# Engine design: one physics cycle, box by box (for the cost review with the user; started 2026-12-03, lead 20)

Source of record: src/physics in this repo (branch unified-physics, committed). All file:line below are that tree unless marked "wt-bench only".
Paths: PE = PhysicsEngine.cpp, CS = contactsystem.cpp, GS = groupstep.h, CSH = contactsurfacehost.cpp.
Why / Value / Alternatives lines (added 2026-12-03 from records only; "no record found" where none; a reason from general knowledge is added by the lead, marked as such).
Their sources: GSD = docs/unified-physics/GroupStepDesign.txt, GSDm = docs/unified-physics/archive/GroupStepDesign_moved.txt, BCD = archive/BandCordDesign.txt,
PA = archive/ProjectAssessment-2026-10-27.txt, UCD = archive/UnifiedContactDesign.txt, MS = ModelStandards.txt, DR = DevelopmentRules.txt, R = runs/, commits by hash + subject.

Where the numbers come from: every measured number is in Measurements.txt and cited here by its ID (Mn); anything else says "not measured" or INFERRED.
- M1-M6 (the evalprof tables, "T1/T2" in older notes) were measured on wt-bench (hit-F build 2 state) with hit_event 0 (today's path) and lasting_rule on
  (lasting1e.ini), not on the committed tree. wt-bench differs from committed in: lasting_rule (a lasting contact sets no step by its own clock, in ChooseStep),
  hit_event / hit_points (off in M1-M6), diagnostics (VPX_EVAL_COST, VPX_EVAL_PROF, VPX_HIT_TRACE, VPX_HIT_FROZEN_CHECK, names in VPX_STEP_RULE). So the
  committed ChooseStep takes somewhat more steps than M1-M6 measured (lasting rule: M10).
- Three drives, us per step with the profile timers taken out (M1): multiball "MB" (drive_multi), moving parts "FG" (drive_FG), bumper cut shot "BC".
  Written below as MB / FG / BC. A "step" = one group step (one accepted solve of one island over h).
- Counts per step (M2): Newton rounds, Evals (contact + part evaluations of the whole group), linear solves, attempts (BeginAttempt), items per Eval by state.
- Per cycle: a ball's cost against stock's (M9). Many balls (M7, "NS"): group steps per cycle across the islands (about one island per ball); the worst cycles at
  12 and 6 balls.
- What M1-M6 do not cover: everything outside the group step (gather, islands, energy checks, write-back, events, overlap check, parts alone): section 0b (M8).

## 0b. Where a cycle's time goes (M8; diagnostics change no ball path)
us per 1 ms cycle, multiball 12 balls (MB) / moving parts 1 ball (FG): the contact system's whole cost and per ball-cycle (M8; stock: M9).
- Group steps; gather lap (GatherBalls, Regather, FindIslands, CullPrepare, static query, energy check), part of it not split; island lap beyond the steps (group
  build + island end), not split; parts stepped alone; SaveStart: each in M8, with its share of the contact system.
- Not measured: overlap check (no replays in these runs, M8), UpdateDisplacements, events dispatch, the player's own loop. Bumper shot: too short for the periodic dump.

## 1. One physics cycle (1 ms)

```mermaid
flowchart TD
  P0["Player physics loop, per 1 ms cycle<br/>PE:917-944<br/>LoadBalls, SleepCycleStart, Magnets::Step, UpdateVelocities<br/>cost: not measured"] --> U0
  U0["UnifiedCycle PE:1043"] --> EN["EngageNear CS:4384<br/>new balls: entry + first query<br/>per cycle, per new ball; not measured"]
  EN --> SV["SaveStart CS:5179<br/>snapshot of the cycle start<br/>self-test only since to-do 38"]
  SV --> SB["StepBalls CS:4290"]
  SB --> GB["GatherBalls CS:869<br/>bodies, CullPrepare, Regather + Refresh per ball<br/>per cycle; not measured"]
  GB --> FI["FindIslands CS:1695<br/>seed pairs, bands, ReachLinks/ReachEnergy fixed point, islands<br/>per cycle; not measured"]
  FI --> GS2["GatherStatic CS:1012 + PairFirstSight + EnergyCheckStart<br/>per cycle; not measured"]
  GS2 --> ISL{"per island<br/>(per cycle at 12 balls: M7)"}
  ISL -->|has a cord| CI["CordIsland CS:2569<br/>not split"]
  ISL -->|every other island| GB2["Group build CS:2569-2960<br/>BeginUse, AddShape/AddPart, Configure, SetShapeItem<br/>per island per cycle; not measured"]
  GB2 --> SO["StepsOver GS:2047<br/>loop until the cycle is covered<br/>steps per cycle at 12 balls: M7"]
  SO --> CH["ChooseStep GS:2536<br/>cost M3, 1 per step"]
  CH --> ST["Step GS:3150: attempt loop"]
  ST --> BA["BeginAttempt GS:8390<br/>cost M3; per step M2"]
  BA --> NR["Newton round GS:8658 (Solve's own code)<br/>cost M3; rounds per step M2"]
  NR --> EV["Eval GS:6119<br/>cost M4; Evals per step M2"]
  EV --> PM["ProbeMove GS:4340 (end + mid read per item)<br/>cost M4, M6"]
  EV --> LW["touching contact: law + rows<br/>cost M4; per contact-Eval M5"]
  EV --> PE2["parts' own Eval GS:7893<br/>cost M4"]
  EV --> LS["SolveLinear GS:5132<br/>cost M3; per step M2"]
  LS -->|not converged| NR
  LS -->|converged| CK["after-solve checks GS:8534<br/>FarStillFar, NearStillNear, Joined: inside Solve's own"]
  CK -->|failed| HV["halve h GS:3481<br/>below 2 us: EnergyStep GS:3870"]
  HV --> BA
  CK --> EC["step end checks GS:3199-3259<br/>touch / spring / stop go-backs, merge, link order<br/>cost M3"]
  EC -->|past a stop| SS["stop search GS:3340<br/>cost M3"]
  SS --> AC
  EC --> AC["Accept GS:9138 + afterStep<br/>cost M3"]
  AC -->|cycle not covered| CH
  AC -->|cycle covered| IE["island end CS:3359-3736<br/>books, events kept, item state back, WriteBack CS:1742,<br/>EnergyCheckEnd CS:2088, SleepConsider CS:4117; not measured"]
  IE --> ISL
  CI --> ISL
  ISL -->|all islands done| PU["PreUpdateDisplacements / UpdateDisplacements PE:1072,1094<br/>not measured"]
  PU --> CO["CheckOverlaps CS:5606: warns if a free ball is inside a part (to-do 38);<br/>PartAdvance CS:5834 -> AdvanceAlone GS:9497 for parts alone; not measured"]
  CO --> DI["Dispatch CS:5041: hit, switch and script events<br/>KickerHold::CycleEnd, NoneZones::CycleEnd; not measured"]
```

## 2. The boxes

### 2.1 Player's cycle entry (PE:917-944)
- Does: per 1 ms cycle, loads every ball's owned state (LoadBalls), pile-sleep wakes (SleepCycleStart), magnets' coil currents and ball forces (Magnets::Step), stock UpdateVelocities, then UnifiedCycle.
- Reads/writes: HitBall state, magnet state. Law: none here (bookkeeping; magnets are a drive).
- Entry: PE:944 (`UnifiedCycle(physics_diff_time)`), PE:1043. Cost: not measured. Frequency: once per cycle.
- Recomputes each cycle: every ball's load from the HitBall, even when nothing outside the engine changed it.
- Why: one contact Step per 1 ms cycle with stock bypassed (goal G4, TODO.md:12; a31a4f066 "One switch, piece 3: the unified cycle"); LoadBalls: the engine owns one exact state per ball, a float is only a rounded copy (law GSD 17.5; R/2026-11-21-ball-state/design.md:7-13; 69bc8c4d1 "One ball state owned by the engine (to-do 1.51)"), loaded once before pile sleep and magnets so all read the same state. UpdateVelocities at entry: no record found (R/2026-11-21-stock-search/design.md:33 only says it stays shared).
- Value: the step is never cut at a stock hit time (to-do 1.37's split sensitivity gone, R/2026-11-21-stock-search/design.md:44); the float-speed reach had caused re-looks on stress (M40). Cost effect: no record found.
- Alternatives considered: stock sub-intervals split at hit times (deleted, stock-search design 3.4); three per-use rules choosing float or kept double (deleted, 69bc8c4d1; ball-state design.md:7-9).

### 2.2 EngageNear (CS:4384)
- Does: a ball not yet in the contact system (new, moved in by a kicker or script) gets its entry, its part query (Regather part 1), its energy reach (LoneReach) and its static query (GatherStatic).
- Rule: one contact path for every ball from its first instant. Frequency: per cycle, loop over all balls; work only for new balls. Cost: not measured.
- Why: a ball entering play gets its entry and first query by the same energy reach before anything else can catch it (ea4d2f702 "Shared finder piece 6b-3: delete the engaged / free split of a ball"); overlap at first sight is a contact with no history, its force one the real contact never had (UCD 11 "Why", archive UnifiedContactDesign.txt:111-115); an overlap from no drive stores nothing (zero rule, GSD 17.4; DR 10b).
- Value: stock nets on stress v2 to 0 (all new balls resting on turntable T1); misses, stuck balls, failed steps 0; embedded balls leave with no gain (M41).
- Alternatives considered: the engaged / free split with release and a host loop (deleted, ea4d2f702); a seat that moves the ball back along its velocity (grew the overlap, M82) replaced by the zero (GSD 14.5) and the 'no past' minimum move (UCD 11 point 6; editor balls a3c03ca9e). SeatAtTouch and the 'no past' move were deleted with the overlap replay (to-do 38, 2026-12-06).

### 2.3 SaveStart (CS:5179)
- CHANGED (to-do 38, user 2026-12-06, runs/2026-12-06-noreplay): the overlap replay is deleted (0 replays in ~2.6M logged cycles); SaveStart runs only under
  VPX_SNAPSHOT_TEST (10.1 us per cycle on the stress drive -> 0); CheckOverlaps only warns (a fault: fix its cause). The text below is the history.
- Does: snapshot of the cycle's start state (for the overlap replay, 2.23, and the snapshot self-test). Frequency: every cycle. Cost: not measured (LastSaveUs exists, CS:5220).
- Recomputes: the whole start state every cycle, whether or not a replay follows.
- Why: the overlap standard (UCD 11, agreed with the user 2026-10-26): an overlap found late is rewound, never seated or pushed, so the cycle start must be restorable; "save every sub-interval if the measured cost is low ... otherwise only when a free ball is within reach of a part" (UCD 11 point 2, archive UnifiedContactDesign.txt:131); built in f2114ea17 "Jet bumper model, moving-part interface, overlap standard (replay, no-past seat)". The snapshot self-test's own reason: no record found (it catches traps MS 6 lines 98, 114).
- Value: snapshot cost then (M42) and today (M8). Snapshot completeness: mismatches cut after g_frameUsedS was added (M43).
- Alternatives considered: saving only when a free ball is near a part (UCD:131-132, the agreed fallback if cost were high; not built). Open: to-do 38 counts replay trips on stress v2 and Gorgar; if it never trips, the replay goes (TODO.md).

### 2.4 StepBalls setup (CS:4290-4345)
- Does: clears the cycle buffers (static Cycle, reused), builds the ball-pair material (rpBall) from settings, optional pile sleep (SleepInStep, off by default: contactsettings.h:29), EnsureEntries.
- Frequency: per cycle. Cost: not measured.
- Recomputes: the ball-pair RubberParams from ContactSettings every cycle (CS:4312-4319).
- Why: the static reused Cycle buffers, and the ball-pair material rebuilt per cycle: no record found. Pile sleep: a resting pile costs steps for nothing (threshold 0.1 mm/s from requirement 4.1, R/2026-11-03-pile-sleep/design.md:10-15).
- Value: pile sleep worst-7 window (M44) -> ~0.1-0.3 ms (INFERRED, pile-sleep design.md:96-105). Why it is off by default: no record found (to-do 10 leaves it to the user: a ball on a flipper never sleeps).
- Alternatives considered: no record found. (Material constants once at setup, not per call: MS 4d; PA 3 item 7.)

### 2.5 GatherBalls (CS:869)
- Does: one Body per engaged ball (LoadBody, LoadState, Sources::Begin); CullPrepare (CS:677): each body's travel bound from all the energy on the table; per ball Regather part 1 (moving parts in reach) and Refresh of each non-mesh surface item (faces reachable at 2 v dt + 5 mm).
- Reads: g_engaged, HitBall, parts' energy and stops. Writes: cy.bodies, each BallContact's items.
- Law: energy conservation bounds the travel (no group can be fed more than the table's energy). Frequency: per cycle, per ball. Cost: not measured.
- Recomputes: every ball's part list and surface face lists every cycle, also for a ball at rest whose surroundings did not change.
- Why: a piece the finder misses is a ball through a surface or a force from nothing; a miss is a fault, never a tuning choice, with no fixed margin (R/2026-11-11-finder/requirements.md:8, 12-16, accepted by the user 2026-11-11); one query per ball per cycle (R5, :24); the travel bound is the energy reach with no margin (GSD 2; the 0.1 mm margin "had no law", removed 5b6a70d25). Non-mesh hosts moved from a fixed box (R + 20 U + 10 U margin, 5 U / 10 ms rescan, "no law, about 13.5 mm guaranteed") to the energy reach (b1e3c9fdc "Shared finder piece 6b-3 B2-1"; CS:933 "no margin, no rescan").
- Value: the fixed box had missed reachable hosts (none touched in those drives) and held unreachable ones (M45). The 2 v dt + 5 mm face reach of Refresh (CS:923, 1034): no record found of its reason or cost.
- Alternatives considered: persistent candidate (Verlet) lists rebuilt only after moving margin/2 (UCD:27-28; built per host in the 2026-10-21 port 94d94e40a because a full rescan per free ball per cycle "would cost milliseconds"); dropped for mesh hosts (8a32a5f29, 90dc34d49) and non-mesh hosts (b1e3c9fdc) for having no law. The margin-list code is still in ContactSurfaceHost::Refresh (CSH:1484-1493, kMargin 0.008); how often it runs today: no record found.

### 2.6 FindIslands (CS:1695)
- Does: sorts balls by x, seed pairs (touching or with a live pair state), band links, ReachLinks (CS:1460) -> ReachEnergy (CS:1187): each body's travel grown to a fixed point by what it can reach and be fed by; BandQuery; Islands::Build (CS:217, union of pairs and links).
- Law: energy reach (a ball can only meet what its energy lets it reach this cycle). Writes: cy.pairs, cy.links, cy.islands, Body::reachS/feedE.
- Frequency: per cycle; ReachEnergy loops until a round adds nothing (no round cap, CS:1186). Cost: not measured.
- Recomputes: the islands and reaches from scratch every cycle.
- Why: balls and parts that can touch within the cycle are solved together (GSD 2, requirement GSD 1 "one path"); the reach bound must be a closure over the whole group, not pairwise: pairwise misses a ball hit mid-cycle (R/2026-11-05-island-reach/design.md:5-8, case 3); "the ball's query is the grouping, once per cycle at its start" (e44c3568b "Shared finder piece 6b-1: one energy reach"; R/2026-11-13-finder-P6/design_reach.md). One group solve per island: no lag between contacts of one ball (GSD 1 last lines; PA 3 item 0b "the engine moves balls and part together in the same step by one rule").
- Value: switch table: more islands, first wire hit cheaper (M46, ecb126a9b "islands by reach instead of the near list"); 0 missed contacts on stress, Gorgar and switch test 2, Gorgar steps (M47); the old 2S term allowed far more speed than the energy bound (M48). Old island loop deleted: few bench cycles still used it; contact cost (M49).
- Alternatives considered: the gap / closing-speed rule (gap < reach + 2 vrel cycle, UCD:29; GSDm:612-614) and the pairwise pair rule, replaced; MotionRange, the 2xS term and the hinge's 8 mm (design_reach.md:53-65); an impulse bound, not used (:21); a second ReachEnergy pass, rejected (:123). Parallel islands on separate cores: user 2026-10-20 "not now" (PA 3 item 6). Islands kept across cycles: no record found (user 2026-12-03, section 5: to design later).

### 2.7 GatherStatic, PairFirstSight, EnergyCheckStart (CS:1012, 1948, 1986)
- Does: each ball's one static-mesh query of the cycle out to its reach; first-sight zero for new ball pairs; what every held ball's contacts hold now against the last cycle's end (energy book).
- Frequency: per cycle, per ball. Cost: not measured.
- Recomputes: the static mesh query per ball every cycle (also for a ball that has not moved).
- Why: GatherStatic: each part type had its own finder and no spatial index; stress v2 examined many faces per working check for the few pressed, static meshes most of the cycle (M52); one query per ball per cycle (R5); it runs after grouping because it waits for the ball's energy travel (CS:909, 928-930). PairFirstSight: the zero rule, no stored energy without the work that stored it (GSD 13.4, 17.4). EnergyCheckStart/End: "a safety net and a test, not the fix" (PA 3 item 5, archive line 88; MS 2b).
- Value: query cost and re-queries, stress step and gather faster, Gorgar step slightly slower (M50), "the stress gain comes entirely from the shorter face lists" (8a32a5f29); index build and 0 misses (M51). Energy check value: no record found.
- Alternatives considered: split boxes for long strip faces (far over the per-evaluation target; dropped, M53); a flat scan against a tree (M53); a query at the old list reach 2 v dt + 7 mm (old bits, no gain; P2b results.txt:10-13). Query kept across cycles for a still ball: no record found.

### 2.8 Group build per island (CS:2569-2960, inside `CordIsland(cy, isl, true)` CS:4361)
- Does: one static GroupStep::Group reused: BeginUse (GS:1612), fields/forces, Size, AddShape per surface item (one SurfaceShape per ball-surface), AddPart per moving part (mp->CycleBegin), AddForm, Configure (GS:1817), then SetShapeItem / SetPairItem (GS:2121, 2178) to carry each contact's kept state (touching, zero, stretch xi, roll angles, patch memory) in from the SurfaceContact / pair state.
- Item count = shapes x balls (1 if the shape is one ball's) + nb(nb-1)/2 ball pairs (GS:1820-1822).
- Frequency: per island per cycle. Cost: not measured.
- Recomputes: the whole group (shapes, items, part list, coordinate offsets) every cycle, also when the island is the same as last cycle.
- Why: storage sized between cycles, never in a step, and no limit on balls, shapes, items or parts (GSD 17.6; GS:58 states the rule; trap MS 6 line 123: a surface limit dropped surfaces, six balls, ball through the playfield); buffers wiped at every use "so no value from an earlier island can be read" (d86cf382e "Goal 1 merge: one state record per part, shared snapshot, group work wiped"; traps MS 6 lines 118, 126: a kept probe reused another shape's field, a launch, M94). Contact state carried in from the SurfaceContact / pair state so a touch keeps its history across cycles (GSD 13.4, 14.4; 3ce5ce8c8: the law is taken anew each cycle, so the held radius is carried or the stiffness jumps mid-touch). Why the group itself is rebuilt each cycle rather than kept: no record found (GSD 16.2 notes only that "the engine's group, rebuilt each cycle" carries no new state).
- Value: the wipe removed a leak (a jet ring kept a force after the ball left) at a cost on the Gorgar cycle mean (M54). Cost of the build itself: not measured (section 0b: island lap beyond the steps, M8, not split).
- Alternatives considered: fixed limits (8 balls, 32 surfaces; GSDm:676) removed (GSD 17.6). A group kept across cycles: no record found (user 2026-12-03, section 5: to design later).

### 2.9 Step loop: StepsOver (GS:2047; called CS:3359)
- Does: `while done < dt`: h = min(ChooseStep, time left), capStep (owner's fixed-step override and STEP_RULE row), Step(h), afterStep (ring step, book, part energy).
- Ends the cycle as lost on a failed step, a zero step, or 3000 steps (GS:2085). Frequency: per island per cycle; steps per cycle at 12 balls (M7).
- Cost: capStep and the loop's own code in "Step:pre+attempt-loop" (M3).
- Recomputes: FinderCycleStart / SkipCycleStart once per cycle (GS:2056-2057).
- Why: the group step runs once per 1 ms cycle and steps to the cycle's end (GSD requirement 7; GSD 8.3); step length by accuracy only, since the step cannot make energy at any length (GSD 6; PA 3 item 0d). A failed step loses the rest of the cycle, no energy can appear (GSD 15.3, 19.4). The 3000-step cap: no record found.
- Value: no record found for the loop itself.
- Alternatives considered: fixed 5 us substeps for band / bat / disc islands (M55) and the old arrival-substep loop (deleted, 1cd57d8f8). Stock's hit-time split (deleted, a31a4f066).

### 2.10 ChooseStep (GS:2536)
- Does: the step's length from the shared step rule. Builds every ball's net force now (gravity, ball forces, fields, forms, each touching contact's spring and shear); probes every item at the start (ProbeStart: a static surface also lists its other pieces and ridges as entries, CS:2198); per item and entry the rules of section 4; then each part's StepFacts.
- Writes: hNow[k] (kept, reused by the first attempt's BeginAttempt), tpList / spList (predicted touches and stops), diag.
- Law: resolve the stiffest unsteady contact's clock, arrivals, turns, parts' own time scales. Cost: M3, once per step.
- Recomputes: a full probe of every item (in or out of reach) every step; M3 does not split its touch search from the probes (evalprof table.md item 12).
- Why: one step rule: the "how long may this substep be" rule had 4 copies with different details, "the root cause of the repeated mistakes on the physics side" (PA 3 item 1; MS 2c: a private omega-h in a part is a fault); step length by accuracy only, never stability, since the discrete-gradient step cannot make energy at any length (BCD 3; GSD 6). One clock, the bounce's: an unsteady step resolves the normal spring and nothing else sets it; the shear clock always bound on the bench (M56) and on a light part followed the rubbing, not the bounce (R/2026-11-10-one-clock/design.md:7-15; 8859e76fd "Group step: one step clock, the bounce's"). Steady test by motion, a slide at the friction limit counts as steady (GSD 16.2-16.3, 17.2). Touch prediction: approach steps were a large share of the worst one-ball cycles' steps, and a 1 m/s wall hit took several approach steps before the touch (M57).
- Value: omega_h 0.6 first from the band sweep (M58). Bounce clock 0.39 against 0.6 and 0.3: hits off-limit and steps (M59); wire switch B steps per cycle (M60). Slide rule: a ring hit and the skid after it (M60). Step model 1 against the old rest step (step_model 0): whole-run step time, wire window, steps per ms (M61). Touch prediction 3.8: PartAccel and steps on Gorgar (M62; 6988fb3e1).
- Alternatives considered: a shear clock lifted by its Coulomb bound (dropped: 750-hit speed p95 worse, M63); shear left out of impacts (dropped: wall1_a0 worse, M63; trap MS 6 line 104); omegaH 0.6 / 0.3 (above); the damped clock on |lambda| (2cb706e37; its check said "do not accept yet", R/2026-11-10-damped-clock/results.txt:11,14); omegaHRest 5 and 10 (post0.10 and pinch, M63); why omegaHRest is 2.4, why turn is 2 deg ("first guess", BCD 3), why arrivalShare is 0.5: no record found beyond the code comments (GS:628-629). A step from the energy reach rather than speed: open (GSD 2, to-do N5).

### 2.11 Step: attempt loop (GS:3150)
- Does: for(;;) Solve(h); after a solve: freed parts re-solve, merges (MergeBeforeAccept GS:4780), link-order cut (LinkOrderCut GS:5574), touch / spring / stop go-backs (TouchEnd GS:2970, SpringEnd GS:2310, StopEnd GS:3088), then StopExcess; if clear, Accept. A failed solve halves h (GS:3481); below hMin (2 us, contactsettings.cpp:259) the energy step (EnergyStep GS:3870; ModelStandards 2b: to be removed, goal 2).
- Cost: end checks M3; halvings per step: not given in M1-M6.
- Recomputes: each go-back re-solves from BeginAttempt (start probes again, 2.12).
- Why: halving: "if the rounds do not settle, the step is retaken at half the size (the solver's own rule, not a fix for the physics)" (BCD 3); halve-and-retry from the saved state is a guard that stays (GSD 6); a failed step is a fault, never a hand-back to stock (MS 2b; GSD requirement 3). hMin 2 us: the six-ball case did not finish without a floor, and did with 2 us at the cost of a few energy steps (M64). EnergyStep to be removed: energy enters only through drives (TODO.md:10 goal 2; Requirements.txt:61-63 "EnergyStep 0"). Go-backs: a touch, spring or stop passed inside a solved step re-solves short of it (min(d, gap)/2), replacing the Illinois search's many solves (R/2026-11-22-touch-predict/design.md:182-200, agreed by the user 2026-11-23).
- Value: line search (2.13) halved the halvings (M65). Floor sweep: failed steps and halvings against the floor (M64). Go-backs: almost all single, PartAccel cut (M62).
- Alternatives considered: a 1e-8 floor ("the flipper measured why 2e-6 is wrong: it sent solves to EnergyStep", R/2026-10-31-bumper-design/design.md:95) and 1e-7 for the cord island (solver notes.md:141): not adopted, no record of why; GS:632 Settings default hMin 1e-9 is overridden to 2 us (contactsettings.cpp:259). One case: a ball placed inside Rubber11 made a long run of energy steps (M66).

### 2.12 BeginAttempt (GS:8390)
- Does: unknowns count (6 per ball + part dofs, NumUnk GS:4614), BuildNear, per item the start probe h0 (reused from ChooseStep's hNow only when nothing moved since, GS:8410), a copy of its patches into h0s, OutOfReach -> farNow[k] (GS:8440), law[k] = item[k] copy (GS:8461), the first guess (last step's acceleration), parts' BeginStep.
- Cost: M3; attempts per step M2.
- Recomputes: the Item copy (holds a std::vector of patch memory, GS:1111) per item per attempt; start probes per attempt after any go-back.
- Why: first guess from the last step's accelerations (GSDm:472, the band cost work); taken from the solve's force / mass, bounded however short the step, after a (v1 - v0) / h guess (M67) stopped every step size converging (83cac089d "Group step: first guess from forces; stop search per stop for every part"). BuildNear: a per-step list of a part's reachable pieces, no term limit (d1686ab7f "Hinge parts: per-step list of reachable pieces"; today it takes the part's cycle list, GS:4051-4070). OutOfReach / farNow: a far surface takes no probe until the ball has moved its gap, since a distance cannot shrink faster than the ball moves (GSD 19.3). The per-attempt law[] copy and the hNow reuse rule: no record found.
- Value: first guess from forces: energy steps in flips to 0 (M67). BuildNear: impact window cheaper, bit-identical (M68). Far skip: same bytes, cheaper on a pile, "not the big lever" (GSD 19.3); with checkFirst and sparseLU (M69).
- Alternatives considered: the first guess kept between steps outside the snapshot (trap MS 6 line 98: steps differed on a retake, M95); every piece in the list (VPX_HINGE_NEAR_ALL, the A/B above). No other record found.

### 2.13 Newton round (SolveOnceCore GS:8629, loop GS:8658)
- Does: per round: Eval with Jacobian (or a cheaper residual-only Eval when the last move was under 1e-6 m/s, GS:8668), convergence test (ball speed change <= tolV 1e-11 m/s, or noise stop), backtracking line search (up to 30 backs), stick-zone trial fractions, SolveLinear, move scaled to <= 2 mm / 500 rad/s per round, InRange halving (60 tries).
- Law: implicit midpoint step of every body's momentum (InertiaRow GS:970) with each contact's force over the move.
- Cost (Solve's own code, excluding Eval and SolveLinear): M3; rounds per step M2.
- Recomputes: the Jacobian from scratch every round it is formed (most Evals carry it, M2).
- Why (implicit midpoint + discrete gradient, solved by Newton): energy by construction, "launches from added energy must be impossible by design, not caught afterwards"; the stepping itself made the energy and every guard added (arrival steps, rewinds, depth checks, overlap replays) fought that one failure (PA 3 item 0, archive line 52-54). Each force from the exact energy difference over the move (Gonzalez 1996, Laursen and Chawla 1997), losses on mid-step rates, so energy at the end = start + drive work - losses at any step size (BCD 3, approved 2026-10-29; GSD opening lines and requirement 2). Newton rounds on the end positions with an approximate stiffness, halving if they do not settle (BCD 3). Correction split by mass (gonzalez_mass, 88768c041), and a seat's gradient in its own arguments (GSD 20.2).
- Value: explicit stepping before it: bumper replay launch at a long step and energy error growing with step length (M70). Offline step 1a: energy checks all pass, most one-ball cases within the contact-ms target (M71). Line search: halvings (M65). Noise stop: the band's sling solves had cycled just above tolV (M72). tolV 1e-9 and 1e-7 against 1e-11 on Gorgar (M73); no decision recorded.
- Alternatives considered: explicit force stepping (UCD 3 step 4, semi-implicit Euler, the first unified design; replaced for making energy: PA 3 item 0, BCD header on the explicit band chain); rigid constraints / impulses for stiff pairs, reserved "only if measurements show the stiff contacts need it" (UCD 4) and an impact law for internal stops only (PA 3 item 4b; MS 3a); Moreau-type stop handling (breaks requirement Q3, rebound too high, M74); Broyden secant update (hundreds of halvings at contact kinks) and the group's true compliance in the grip (same answer, slower) (GSDm:473); quasi-Newton (Broyden) kept only for the cord's sliding arcs (GSDm:498). LCP or fixed-point iteration for the whole group: no record found. maxRounds 60: no record found; noProgressRounds 12: failed attempts cost 12+ rounds instead of 60, "not proved in general" (GSDm:472, 479).

### 2.14 Eval (GS:6119): contact evaluation
- Does: ball trial ends and mids (pre-loop); per item: out-of-reach skip, ProbeMove (2.15), open test, then for a touching contact the law: Elastic (Hertz, levels, bend, terms), damping + N, patch groups (FrictionGroups GS:5602, BLinGroup GS:5831, link windows, GroupMemory GS:6040), tangential (Mindlin + Coulomb), rolling + twist, patch post, Jacobian rows; then parts' Eval (2.16) and residual rows.
- Cost per step MB / FG / BC, whole Eval and each part (pre-loop, item head, touching law + rows and inside it patch groups, Jacobian rows, rolling + twist,
  tangential, Elastic, damping; residual): M4. The largest parts of the touching law are the patch groups and the Jacobian rows.
- Per touching contact per Eval, total and the same parts: M5.
- Recomputes per Eval: the patch groups, their B-lin and link windows from the end and mid probes; depth-dependent coefficients (patch radius A(d), Kt, Kr, Ktw: GS:1308-1354) from depth each call; the material (TakeLaw GS:5038) only when a touch starts.
- Why: one contact law for every ball contact, a new law only where the physics differs (MS 2d; user: "reusing the code was a main reason for the rewrite", GSD 14); normal push as stored energy plus losses, Hertz + thin bonded layer, push only (GSD 4, 17.1); sideways spring kept on every contact because dropping it "would change how balls leave posts with no data to justify it" (GSD 5); Hunt-Crossley and viscoelastic damping taken as the law's integral over the move (GSD 16.5, 20.4); patches: a ball touching one object at several places, each patch its own Hertz contact, no force jump at a change of contact count (R/2026-11-10-multi-contact/design.md:3-6, law accepted by the user 2026-11-10; to-do 1.33; commits 844e91d83, 600ebf50b, ea96c936a "Contacts per patch P1 / P2a / P2b-1"); patch-sized coefficients averaged over the step's depth path (08e00900d).
- Value: push only: a wall rebounded far under its set value when the contact could pull, now on the law's value (M77; trap MS 6 line 108); Hunt-Crossley over the step: longer steps had lost too little, as h^2, now 1 us results unchanged (GSD 16.5); fold: resting, no creep (M78). Patch groups' own value in numbers: not traced here (see R/2026-11-10-multi-contact results files).
- Alternatives considered: three earlier combining rules (FoldSum fit, the cuts' hump weights, the hinge inclusion-exclusion) and nearest-only (multi-contact design.md:7-8); nearest face only (trap MS 6 line 102: a ramp wall hidden by its floor, a launch, M90; V split: halvings, M78); full Mindlin on a thin tube (trap MS 6 line 100); damping at the mid-step depth alone (sqrt(d) slope with no bound, Newton stalls; GSD 20.4). Coefficients kept across rounds: no record found.

### 2.15 ProbeMove: geometry reads (GS:4340)
- Does: for each item in reach, two reads per Eval: the ball's end position and its mid position (a part surface: with the part's trial coordinates). A static surface's read: SurfaceShape::ProbeSeg (CS:2228) -> ProbePatches (CSH:1710): inside check (FinderInside), the ball's face table (FinderTable), NearLists, then BarsTriangles / tubes, patch build, HitPatches into the Hit.
- Cost: M4; per probed item M5. Static and part reads per step (MB): M6.
- Per static read (end / mid), total and its parts: near lookup (FinderInside, FinderTable, NearLists) the largest, then the patch build, then the face distance
  loop; ProbeMove's own lap per pair (Hit construct and copies, content INFERRED): all M6.
- Almost all static reads return one face or none; faces visited per read (M6).
- Recomputes: geometry is not searched per round: the face search is per cycle (the ball's query, face table and near lists; a part's cycle lists, BuildNear GS:4051-4070). Per read, i.e. 2 x rounds per step, while the ball moves under 2 mm per round: the inside check and table lookup, the face distances and the patch build at the trial position (M6); on a flat face the depth is linear in position (runs/2026-12-03-macro/state.md "exact now").
- Why (end + mid read): the discrete-gradient step needs each stored energy at the end (the exact difference V1 - V0) and its gradient at the midpoint, corrected along the move; losses act on mid-step rates (BCD 3: "gradL~ = gradL(midpoint) + a correction along the move"; cost estimate "2 path builds per Newton round (end and midpoint)", BCD 5). The Hit's normal and grad must be the depth's true gradient for the correction to be second order (GSD 20.1). Per-read inside check: every evaluation checks it is inside the queried volume, a miss is a fault (R/2026-11-11-finder/requirements.md:12-16, R1; solver trials stray past the speed x 1 ms reach, M52); one measurement per face per evaluation (R6, :26).
- Value: faces measured per check and step time, stress and Gorgar (M79); edge measurements per cycle cut (M79), ~11.7 us/cycle saved (INFERRED, P3c results.txt:14). Value of the mid read itself: no record found beyond energy exactness (BCD 4 pass lines).
- Alternatives considered: the shared-edge walk (P3b), replaced by one box-filtered pass after it missed faces in a GenieP pocket and launched a ball (M80, 098503f1c; the pass's cost per step: M80); nearest-box-first search, not built: little to gain (M53); the cord's held arcs: mid-turn solve replaced by the derivative at the turn's two ends (GSDm:470). One read per round, or reusing a read across rounds: no record found.

### 2.16 Parts' own Eval (Part::Eval GS:1028, called GS:7893)
- Does: each moving part (bumper, gate, flipper bat, cord, disc, stand-up...) writes its own coordinate rows and its forces on the balls (springs, stops, coil drive) for the trial move.
- Cost: M4 (MB / FG / BC; a third of a BC step). Frequency: per Eval, per part. Internals: not measured (evalprof table2.md item 8).
- Recomputes: the part's whole row set every Eval.
- Why: "models describe, the engine steps": a part supplies bodies, energies, losses, drives, contacts and stops, and moves with its balls in one solve with no lag (PA 3 item 0b; GSD A.1, 18; MS 2a); before it, gates, spinners, bumpers, disc and bats coupled "force out, reaction a step later" (GSD opening lines); the coil circuit solved over the trial move so a retake is identical (GSD 20.3); one-unknown parts share BodyPart (GSD 21.1).
- Value: per part, in each part's design doc (e.g. stop impact law on the bumper ring stops, M76). For the part Eval as a box: no record found.
- Alternatives considered: each part's own stepping and step rule (deleted, MS 2a/2c; PA 3 item 1); a stiff stop spring (trap MS 6 line 85: most of the bumper's step time, M93) against the impact law (MS 3a). Part rows kept between Evals: no record found.

### 2.17 SolveLinear (GS:5132)
- Does: Gaussian elimination with partial pivoting that skips zero entries (GS:5131; GroupStepDesign 17.7: sparse LU) on the nU x nU Jacobian (nU = 6 per ball + part dofs), in place.
- Cost: M3, calls per step M2. By group size (1 / 2-3 / 4-6 balls), us per solve and share of a step: M7, rising with size but a small share. Groups of 7+: not measured.
- Recomputes: a fresh factorization every round (no reuse across rounds or steps).
- Why: elimination over the nonzero entries of each pivot row, "a group's bodies touch few others" (GS:5131); GSD 17.7 calls it "sparse LU is the only linear solve".
- Value: "Elimination over nonzero entries", no change to the law; checkFirst + skipFar + sparseLU together, no change in result (both M69).
- Alternatives considered: plain dense LU (the baseline above); Broyden secant update instead of a fresh matrix (dropped: hundreds of halvings at contact kinks, GSDm:473); the residual looked at first with no factorization once the move is small (tolCheckMove, GSD 17.7). Factorization reuse across rounds: no record found.

### 2.18 After-solve checks (Solve GS:8534)
- Does: FarStillFar (GS:4392): items skipped as out of reach are tested on the solved path (path test or probes, GS:4600); NearStillNear (GS:4216): ball inside its query volume; Joined (GS:8584): a surface found mid-step joins (at most kJoinRounds 8, GS:1808) and the attempt runs again.
- Cost: inside "Solve:own" (2.13) and probes counted as "ProbeOther"; not split. Frequency: per attempt.
- Why: FarStillFar: a distance cannot shrink faster than the ball moves, so a far surface is skipped and re-checked on the solved path (GSD 19.3, 17.7). NearStillNear: a miss is a fault, every evaluation must be inside the queried volume (R/2026-11-11-finder/requirements.md:12-16, R1). Joined: a contact found late (trap MS 6 line 102: a probe that missed a surface, a launch, M90). Why kJoinRounds is 8: no record found.
- Value: far skip "same bytes, cheaper on a pile; not the big lever" (GSD 19.3, M69); speed + force reach cut evaluations outside the volume against speed only (M81).
- Alternatives considered: no record found.

### 2.19 Stop search (GS:3340)
- Does: when a part's move passes a hard stop: pin on it (PinOnStop) or a regula-falsi search for the stop's time, up to 80 solves; then Accept at the stop. Today the
  safety net behind touch prediction's go-backs (GS:3334).
- Law: a body reaches its hard stop at a time inside the step (event location). Cost: M3; entries per step M2.
- Why: a step ends exactly on a hard stop, stops are inelastic (GSD A.1 item 7, 6; BCD 3: "the coil stop is the one event"); stops as events with the stop's own Hertz + damping law giving the rebound, so no stiff stop spring sets the step (GSD 21.2; MS 3a; PA 3 item 4b). Today the search is the net behind touch prediction's go-backs (GS:3334 "today's search is the net", counted and warned).
- Value: impact law on the bumper ring stops (M76); warm-started search solves (M75). Why replaced by the go-back: solves per impact and their cost, kOnStop 1e-10 far tighter than the physics resolves (M74), four nearness constants for one question (R/2026-11-21-stop-search-design/design.md:9-17, 42, 68).
- Alternatives considered (stop-search design.md:70-105, requirements Q1-Q8 approved by the user): (a) predict / confirm, chosen; (b) take the stop without a confirming solve, rejected (error M74, unbounded); (c) closed-form events, rejected (a private path); Moreau time-stepping with stops as constraints, rejected (breaks Q3, rebound M74); a stiff stop spring (trap MS 6 line 85, M93). Why 80 passes: no record found.

### 2.20 Accept and afterStep (GS:9138, 9448; afterStep lambda CS:3359)
- Does: parts' Accept (drive and loss books), balls moved (c, v by EndRate, w), next guess (aLast), each item's touching / zero / stretch / patch memory kept, stamp++ (marks hNow stale), parts' AfterStep; then the owner's ring step, book, part energy, re-engage flags.
- Cost: M3. Frequency: once per step.
- Why: the books close every step: a part books only its own stored energy's change, the group books a given move's work on the balls as a drive (GSD 18; GSDm 18.2); contact state (touch, zero, stretch, patch memory) kept so the next step and cycle continue the same contact (GSD 13.4, 17.4); one shared step update for every part (f532e5261 "Goal 1 merge, pieces 1 and 2: one shared step update and one alone step").
- Value: no record found for the box itself.
- Alternatives considered: no record found.

### 2.21 Island end (CS:3360-3736, WriteBack CS:1742, EnergyCheckEnd CS:2088, SleepConsider CS:4117)
- Does: cycle book end, notices, each cord's and part's held energy for the next cycle's reach, the parts' hit events and touch records, item state copied back to the SurfaceContact / pair state, WriteBall per ball, energy rise check, sleep decision (off by default).
- Frequency: per island per cycle. Cost: not measured.
- Recomputes: the per-contact state carried out of the Group here and back in at 2.8 every cycle.
- Why: the per-cycle energy check is "a safety net and a test, not the fix" (PA 3 item 5; MS 2b; DR 8: shown on screen); state kept between cycles outside the ball is outside its snapshot (trap MS 6 line 114), so contact state lives in the SurfaceContact / pair state; a part's held energy feeds the next cycle's energy reach (GSD 2). Sleep: one rest rule for every part, whole state still incl. coil current (GSD 24; b6aefa4c9; R/2026-11-09-sleep-fix/design.md:4-15: a released flipper slept on its up stop with its current frozen).
- Value: no record found for the island end as a box (section 0b: island lap beyond the steps, M8, not split).
- Alternatives considered: the motion-only rest rule (replaced, GSD 24.1). Keeping the state in the group across cycles: no record found.

### 2.22 Cord island (`CordIsland(cy, isl)` CS:4354)
- An island holding a band (cord) takes the same group step with the cord's parts (cordfixed.h); not split in this draft. Cost: not measured.
- Why: the band's explicit chain made energy "in one place after another"; the cord was the first part on the discrete-gradient group step (BCD header and 3; GSD opening lines, 8); a band on a post is a rubber on a post, same solve (GSD 13; MS 2d); no stock for a cord (GSD 15.2).
- Value: offline sweep omega_h 0.6: sling hit cost and exit, every energy check passed (M58); routes 1-4 to stock gone for a cord (GSD 15.2; a stock cooldown after a failed solve had launched a ball, M92, trap MS 6 line 97).
- Alternatives considered: the old node band (removed 2026-11-01, GSD 8.1); fixed 5 us steps for a band island (GSD 8.2; UCD:186-189). Why a separate CordIsland entry: no record found.

### 2.23 Movers, overlap check, parts alone (PE:1072, 1094, 1099; CS:5606, 5834; contactparthost.cpp:42; GS:9497)
- Does: PreUpdateDisplacements / UpdateDisplacements (orientation); CheckOverlaps: a free ball found inside a moving part replays the cycle with it engaged (RestoreStart, CS:5309); then each part host's PartAdvance: a part steps alone (AdvanceAlone: a fresh Group of one part, same StepsOver) for the time the balls' groups did not step it.
- Frequency: per cycle; replays rare (counted in s_ctReplays, PE:1102). Cost: not measured.
- Recomputes: AdvanceAlone builds its Group (BeginUse, AddPart, Configure) every call.
- Why: order agreed with the user 2026-10-26: step -> UpdateDisplacements (free balls) -> overlap check with the rewind -> dispatch, so nothing has run when a rewind happens, "the order of stock VPX" (UCD 11 point 2, archive UnifiedContactDesign.txt:127-128); an overlap found late is rewound so the contact starts at zero depth with the real velocities, nothing seated, no velocity edited (UCD 11). Parts alone: a part with no ball steps on its own by the same solve, the engine choosing the steps (MS 3b; GSD 19.1; one AdvanceAlone on the shared settings and floor, f532e5261).
- Value: replay check, Bumper1 forced overlap: replays and their cost, ball engaged at overlap 0; overlapped engagements before had left fast with large forces (M82). AdvanceAlone: in the 1 us reference parts alone halve hard steps instead of taking energy steps, bytes identical (M83). No replays in today's runs (M8).
- Alternatives considered: seating the ball (grew the overlap, M82) and editing velocities (UCD 11); five hard-coded 2e-6 alone-step floors (deleted, f532e5261). Open: to-do 38: if the replay never trips on stress v2 and Gorgar, delete it (TODO.md). Group kept for a part alone across calls: no record found.

### 2.24 Events (Dispatch CS:5041 -> DispatchPending CS:4271 -> DispatchEvents CS:3804, DrainDeferred CS:3838)
- Does: after every ball has moved: the step's hit events, then the parts' queued events (switches, script hits) in the order they happened; KickerHold::CycleEnd and NoneZones::CycleEnd (PE:1113-1114). No script runs inside a step (ModelStandards 2f).
- Frequency: per cycle. Cost: not measured.
- Why: scripts never run inside the step because they may move or delete balls, kick, change solenoids (UCD 5; contactparthost.h:21; CS:3803); events are deferred records dispatched in order after write-back (UCD 5; MS 2f); once per cycle at its end since the unified cycle (R/2026-11-21-stock-search/design.md:45).
- Value: no record found in numbers. Cost accepted: up to 1 ms latency between a hit and the script's reaction ("decided 2026-10-11: acceptable", UCD 5).
- Alternatives considered: events at each stock split (before the unified cycle, stock-search design.md:45). No other record found.

## 3. Data model

- Ball (GS:491): centre c, velocity v, spin w (SI), mass, radius, held flag, outside force fExt, field/force scales, spin brake, energy-reach fields (feedE, reachS, vTop, eTop, aOwn). 6 unknowns per ball per step: move dc and spin change dw.
- Part (GS:1000): a moving part's coordinates (NumCoords, NumDof: its unknowns now, Coord rate / mass), Energy, BeginStep, Eval, StepFacts, StopExcess / CrossingStops / PinOnStop, Accept, Save/RestoreState. Implemented by bumpergroup.h, hingegroup.h, batgroup.h, cordfixed.h, contactdiscpart.h and others.
- Shape (GS:390): a surface the balls meet: material (RubberParams), carrying part (-1 fixed), onlyBall (a static surface's face list is one ball's), Probe / ProbeStart, path tests. Static: SurfaceShape over a ContactSurface (CS:2165); part: the part's GroupProbe.
- Hit (GS:299): one read's answer: depth delta, normal n, reff, curvDist, grad, bend kb / ktb, up to 7 part columns, union terms (nt), peaks (np), patches (npat, pieces npc with PieceData), step-start entries (ne). Copied by value (GS:323).
- Item (GS:1104): one ball-shape or ball-ball contact: indices a, b, s; touching; shear stretch xi; roll angles ra; patch memory pm (std::vector); stored stiffnesses; zeros (tZero); law coefficients (TakeLaw). Count per group = shapes x balls + ball pairs.
- Group (GS:1571): ball[], part[], shape[], item[], law[] (Item copies per attempt), hNow (start probes, per step), h0s / d0s (start probes, per attempt), h1c / hmc (cached end / mid reads), farNow, ie (per-item Eval results), x (unknowns), Jacobian (dense nU x nU), books, touch / stop / spring prediction lists.
- Islands (contactsystem.h:129): balls joined by touching pairs, live pair states, bands and energy-reach links; one Group per island per cycle.
- Built per cycle: Bodies, pairs, links, islands, each ball's part list and static query, the Group (shapes, items, parts, offsets), item state carried in and out.
- Built per step: net forces, hNow (all items), step limit, prediction lists, stamp. Per attempt: h0 / h0s, farNow, law[] copies, first guess, near lists (BuildNear). Per round: two reads per in-reach item, the law and rows, parts' rows, Jacobian, one factorization.
- Why: the part describes itself, the engine does all the moving (GSD A.1, 18; MS 2a); fixed surfaces supply only contacts and stops, ball-ball is a contact too (GSD A.1); each ball keeps its 6 unknowns (move and spin), a band adds none (GSD 10.1); a Hit carries at most 7 part columns: one rigid body's 6 coordinates and 1 given motion of its frame (GSDm 18.1); pure SI with no VPX types so the same code runs offline (MS 2e); storage sized between cycles, no limits (GSD 17.6); the Item holds the contact's history (touch, zero, stretch, patch memory) because a touch carries its stretch and zero across steps and cycles (GSD 13.4, 14.4, 17.4).
- Value: no record found for the data model as such.
- Alternatives considered: the first unified model (bodies incl. BandNode, interactions with a Force or Constraint law interface, constraints reserved, UCD 2 and 4); fixed-size arrays and limits (removed: trap MS 6 lines 117, 123; GSD 17.6). Hit copied by value, patch memory as a std::vector, the per-attempt law[] copy: no record found (MS 4d: no allocation in new step code).

## 4. Step limits (ChooseStep and parts) and loop-count drivers

Step limits (h = the smallest):
1. Longest step hMax 1 ms (GS:632); ChooseStep never below 0.1 us (GS:2889).
2. Rule 1 / 7, contact clock: h <= omegaH 0.39 / omega (unsteady) or omegaHRest 2.4 / omega (steady) of the contact's normal spring (GS:2679, 2782; settings GS:527, 536).
3. Steady test: closing rate, net normal acceleration and slip within vSteady 0.02 m/s (GS:2660; GS:535); a slide at the friction limit counts as steady (slideFree).
4. Step model 1: a steady contact's phase error (omega h)^2/12 x amplitude <= epsRest 0.1 um, never below rule 2; no limit when its swing 2A <= epsRest (GS:2680-2690; GS:540-544).
5. Rule 3, arrival: an untouched contact closing at rate v: h <= max(arrivalShare 0.5 x gap / v, its clock) (GS:2779; GS:628).
6. Rule 9, touch prediction: an untouched item's step ends at its predicted touch (GS:2743; touchPredict GS:552).
7. Term arrival: each term of a terms contact not yet pressing, rule 3 by its own normal (GS:2827; GS:549).
8. Rule 4, turn: a ball rolling round a post or ball turns <= 2 deg per step (GS:2840; GS:629).
9. Step entries (rule +10): the other convex pieces and ridges of a static surface take rules 2-8 (GS:2843-2844).
10. Rule 8, parts' StepFacts: Stiffness, Approach / Arrival, Turn, TimeLeft, TimeConstant (tauShare 0.25), Field (fieldShare 0.25), Spring (GS:881-941; call GS:2861).
11. Owner's cap: VPX_GROUP_HFIX fixed step (test only) (CS:3241).
12. wt-bench only: lasting_rule (a lasting contact sets no step by its own clock) and hit_event (a touch ends the step; the hit stepped as points tc / hit_points).

Loop-count drivers:
- Steps per cycle: the limits above; capped at 3000 per island per cycle (GS:2085).
- Attempts per step: halvings of a failed solve to hMin 2 us (GS:3481; contactsettings.cpp:259); go-backs at predicted touches, springs, stops (GS:3199-3259); merges and link-order cuts; joins (kJoinRounds 8, GS:1808); NearStillNear re-queries.
- Rounds per attempt: maxRounds 60, noProgressRounds 12, stallRounds 6, tolV 1e-11 m/s, tolNoise 1e-9 m/s (GS:636-642); line search backs < 30 (GS:8762); InRange scale tries 60 (GS:8836).
- Evals per round: 1 (plus residual-only Evals when the move is tiny, GS:8668; line-search trials).
- Stop search: up to 80 solves (GS:3340).
- Per cycle: islands (one per ball unless joined), items per group (shapes x balls + pairs), ReachEnergy fixed point (no cap, CS:1186), SeatAtTouch (CS:4411, on engagement) 3 passes (CS:4416).

## 5. Review notes (with the user, 2026-12-03)
- Item 1 (cycle shape: the world rebuilt every 1 ms cycle; its share of a multiball cycle, and with one ball plus parts alone: M8): AGREED as described. User: rebuilding
  the world every 1 ms is inefficient; there has to be a better way (to design later: keep groups and contact lists across cycles; count how often they change first).
- Item 2 (group step: one step rule, implicit midpoint + discrete gradient solved by Newton, halving on failure; cost per step M1, rounds M2): AGREED as described.
  Open: whether the round count, the 1e-11 m/s tolerance and the 60-round limit pay for themselves: no record weighs them.
- Item 3 (contact evaluation: one law, push only because a contact cannot pull, end + mid reads for the discrete gradient, patches; cost per touching contact per
  round M5 + M6): AGREED as described. User: energy safety does not cover a contact the geometry misses (the launches M90 / M80 came through geometry, caught by the
  energy check). Open: the mid read's value; patches, links and rows rebuilt every round though they change per step.
  (Review rule, user 2026-12-03: 'agreed' = an accurate record of today: description, reason, cost, open questions; whether it is the right design is judged after
  all items.)
- Item 4 (parts in the same solve as their balls; parts alone in their own small group): AGREED. Open: part rows kept between rounds / cycles never weighed; bumper
  internals not measured.
- Item 5 (around the solve): user 2026-12-03: (1) step choice is right as today's description but must be addressed: it is the source of the small steps to
  eliminate; (2) the after-solve checks are a safety net that probably should be switched off at some point (cost: inside Solve's own, M3, plus some reads, not
  split); (3) stops ending a step: no view yet (data: cost M3; replaced a stop spring that took most of the step time, M93).
- Item 6 (end of cycle: state copied out / energy check / write-back; overlap replay; events queued and dispatched after the step): AGREED. Open: the copy out and
  back in each cycle exists only because groups are not kept (goes with item 1); overlap replay: delete if it never trips (to-do 38).
- Item 7 (data model and how often each piece is rebuilt: per cycle / step / attempt / round, section 3): AGREED. Open: no record for any rebuild frequency; most
  of it is rebuilt far more often than it changes.
- Item 8 (grouping, FindIslands 2.6: energy reach per ball, groups = overlapping reaches, one solve per group, rebuilt every cycle; its cost with Regather in a multiball
  cycle M8; groups average about one ball, M7): user 2026-12-03: question whether grouping was a good design choice or overkill; it is certainly very costly.
- Section 4 (step limits, loop counts): a reference list; its questions are items 2 and 5.

## 6. From scratch: what the engine must do and principles for cost (DRAFT 2026-12-03, lead 20; to review with the user item by item)
Sources: runs/2026-12-03-macro/record.md (requirements, why stock's hits were dropped, faults of every approach tried), modes.md (how play spends its time).
6.1 Must do: requirements, not solutions (rewritten with the user 2026-12-03; record.md 1 holds the written sources):
   R1 Physics: energy enters only through drives (coil, motor, spring preload, gravity, nudge); momentum is exchanged between ball and part; every object behaves by
      its own measured physics (no object follows a different, unmeasured rule).
   R2 No ball passes through, sinks into or overlaps anything; no ball gets stuck; a ball touching several things at once (pinched, in a pile, in a corner) still
      comes out physically right.
   R3 Behaviour (user 2026-12-03: very happy with today's physical behaviour, not its cost): the reference is TODAY'S model, frozen (its laws and values, solved at
      1 us steps), not a law any new engine must use. A new engine reproduces its outcomes (exit speed, direction, spin after a hit; path while rolling; settling)
      within the variation real parts show: the spread of outcomes over each material value's measured range. (Draft wording; replaces '1 mm', which has no recorded
      reason; ranges not measured are set by the user.) Real outcomes stay the final check (today's model is not yet fully compared with them); today's model is
      matched to real behaviour by its material values, so a new engine takes the same physical material values as inputs and the tuning carries over.
      (AGREED with the user 2026-12-03.)
   R4 A bouncing ball settles; a carried or resting ball moves smoothly.
   R5 The script sees every hit and switch change, in the order they happened, at most 1 ms late (accepted 2026-10-11).
   R6 Cost: the budget in 6.2.
6.2 Budget, REVISED with the user 2026-12-03: the numbers below were chosen as a hope of 'no slowdown', not derived. The need: no visible slowdown (the frame
   rate holds) on a MID-RANGE processor, not only on the test machine (Intel i7-12700KF); so the budget on the test machine = the frame's physics share divided by a
   slowdown factor for mid-range (to set, from single-thread benchmarks), plus cost settings that trade accuracy for speed. Open: the physics share of a frame
   (script and frame preparation not measured on the target tables), the target table and refresh rate, the mid-range processor. PassMark single-thread
   (cpubenchmark.net, 2026 snapshots; physics runs on one thread): i7-12700K(F) ~4000; i5-12400 ~3465 (1.16x slower); Ryzen 5 5600 ~3254 (1.23x); i5-10400 /
   Ryzen 5 3600 ~2560 (1.56x); i5-8400 ~2370 (1.69x). AGREED (user 2026-12-03): design for the i5-10400 / Ryzen 5 3600 class (factor ~1.6). Old text:
   (DevelopmentRules 5, user 2026-11-06/07): 30 us per object in EVERY 1 ms cycle (the worst cycle counts); physics over any 7 cycles <= 3 ms. Today a ball's
   cost per cycle (M8, M9) and the worst cycles (M7) run 10-20 times over (INFERRED) (hits, pinches).
6.3 Where play spends its time (M11): on the playfield with nothing else most of the ball-time and of the steps in normal play (steps per ball-ms and speeds
   in M11); hits, parts, pinches / piles / ball pairs small shares. Worst cycles: hits and parts (bumper shot: part + hit a third of the steps, the most steps
   per ball-ms, M11). AGREED (user 2026-12-03: probably close; slowdowns come from worst cases). Reading agreed: with 1-2 balls
   only spikes matter; in multiball the average alone is already large (12 balls on the test machine: M8), so
   both the spikes and the per-ball average must be cut.
6.4 Why stock's event method was dropped (record.md 2): its impulses and position pushes (a ball pushed into a wall and out fast; two balls bouncing for
   seconds) and splitting the cycle at every hit (M97); no recorded fault of finding the hit time itself.
   User 2026-12-03 (reasons as remembered, validity open): (a) everything was an impulse, even long contacts such as rubbers; (b) concern about energy being added,
   though energy still gets added in today's model too, so how founded that was is open; (c) tiny hits and re-hits, which a few small design changes might have
   handled; (d) rules and hacks not based on physical laws. Reading: a new design may find hit times and resolve short hits as events, if each follows the measured
   law (no hacks) and long contacts stay forces over time; energy behaviour is measured, not assumed from the method.
6.5 Principles (each to be checked against 6.1-6.4 and measured before any build):
   P1 Keep the world (REVISED with the user 2026-12-03): groups, surface lists and contacts are kept, never rebuilt; only the differences are found: faces and
      parts entering or leaving a ball's reach region as it moves, groups joining when reaches meet and splitting when they part. A full query only when a ball enters
      the world or is moved by something other than physics (placed, kicked out of a hole, moved by the script) (items 1, 8).
   P2 (AGREED, restated with the user 2026-12-03, no solver assumed): work is done only as often as its inputs change: what changes only at events (which contacts
      exist, their shape and material, how bodies are coupled) at those events; what changes continuously (positions, speeds, forces) at the rate the chosen
      time-stepping method needs; nothing recomputed when its inputs have not changed (items 2, 3, 7).
   Q1 (open decision): the time-stepping method itself (today implicit midpoint + discrete gradient solved by Newton, or another), judged against R1 energy,
      R3 behaviour and the budget. Criteria AGREED (user 2026-12-03): (1) stiff lasting contacts at steps up to 1 ms with no blow-up and no energy created; (2) hits a
      short few-body problem, may use a different method; (3) small coupled sets; (4) cost per step, not only step count, within the i5-10400 budget. So two methods
      may be chosen: lasting / free motion, and hits, each following the law, with an exact hand-over.
      Method C evaluated on paper (M29): rolling, sliding-to-rolling and rolling along a wall at 1 ms close to today's law at 1 us, energy never rising,
      few solves per step (Coulomb by active set); but energy is CREATED where the squash changes a lot within a step (touch-down, ring push with a low exit,
      a settling pile, M29), because a Hertz spring linearized at the step start is too soft; iterating it back to energy-safe costs as many rounds as today (M29, M2). Lead: no cost gain once friction and Hertz need iterating; C not forward. (Corrected with
      the user: the extra solves chased the grip/slide switch, micro detail; C's energy faults were mostly hits, which P4 takes.)
      Method D (squash from the load, M30): stiff lasting contacts at 1 ms fine with ONE solve per step (rolling, resting exact, pile; energy never rising);
      but the soft seat failed (exit too high, energy created) and D became unstable for steps shorter than ~1.4 / w (the lagged squash loop) (M30). Reading (lead): a contact whose period is far below the step is quasi-static (its squash is vibration);
      a soft contact whose period is near or above the step (rubber seats, springs) has real squash motion and must be stepped as dynamics.
      Q1 CLOSED (user 2026-12-03, 'less complexity'): ONE method for all lasting motion: today's energy-exact implicit midpoint + discrete gradient solved by
      Newton (handles stiff and soft contacts, energy never created, any step length); its cost is cut per round by P2 and P6 (each round mostly the law itself)
      and by P3 (lasting contacts set no step). Hits under P4.
   Compact contact (built and CLOSED 2026-12-03, M13): a one-flat-face contact read once per step, patch work skipped: exact (no misses; 750 bench
      unchanged) but a small gain per step on the share of contacts that qualified (M13; ~15-20 % ceiling at full coverage, INFERRED).
      Lead removed it without the user's OK and restored it (2026-12-03): the patch is back in wt-bench, uncommitted. User 2026-12-03: not a full solution; kept
      in wt-bench as P6's flat-face starting piece, decided at the P6 review (P6Design.md). Lesson:
      shape reads and patch work are a real but modest share of a step.
   P3 (AGREED, restated with the user 2026-12-03): a lasting contact (rolling or resting on the playfield, rolling along a wall, carried by a part) never sets how
      finely time is resolved; its own vibration is not resolved, the ball's motion follows the law (R4); with P6 and P2 the playfield needs nothing special (6.3).
   P4 (AGREED, restated with the user 2026-12-03): a hit is resolved by only what takes part in it (the bodies in it and whatever touches them during it; the rest
      of the table neither waits nor pays) and only to the detail its outcome needs (exit speeds and spins follow the measured law; inner vibration and grip/slide
      timing not computed for their own sake) (6.4).
   Judging outcomes (user 2026-12-03, for R3 and P4): an error is judged by its effect on the ball's path, never as a percentage of a spin, and after transients
      settle: on the playfield a spin error dw leaves a rolling speed error 2 R dw / 7 after slide-to-roll (paper 11b's worst, M31: ~0.22 m/s, ~7 %
      (INFERRED): material; 1 rad/s: < 0.004 m/s: immaterial); in flight spin is unchanged until the next contact.
   P5 (AGREED, restated with the user 2026-12-03): bodies are computed together only while they act on each other (balls touching, a pinch, a pile, a part
      pushing or pushed by a ball); everything else on its own; coupling starts when contact starts (a predicted touch) and ends when it ends. Replaces today's
      grouping by energy reach. Condition (user): the touch prediction must be cheap, else it is not worth it (reference: stock finds every hit time inside its
      cost per ball per cycle, M9; a ball-ball touch time is a closed-form quadratic over the step).
   P6 Geometry (PROPOSED with the user 2026-12-03: 'all the ball cares about is total squash, not which face it comes from'): one contact per pressing direction:
      squash = ball radius minus the distance from its centre to the nearest point of the surface, along the line to that point (continuous across seams); a concave
      corner (a ramp floor meeting its wall) is two directions, each its own nearest point (missing it launched a ball, M90); grip and friction state per
      contact, not per face (no patches, unions, levels, friction groups); simplest exact shape where the surface is one (plane, cylinder, ring, extruded wall),
      meshes only for real meshes. Stock is a reference, not a goal: minimise complexity and cost. To check: any recorded fault that needed per-face machinery
      beyond finding the pressing directions.
      CHECKED (runs/2026-12-03-macro/p6check.md; lead spot-checked 2 sources): P6 covers the recorded faults (hidden wall M90, Rubber2 fold stuck ball, hole rim,
      wire switch piece swap, CenterRamp blended normal) if a 'pressing direction' is each local nearest point. Three additions needed: (1) on faceted meshes, a
      ridge term where two pressed faces meet at a shallow crease (creases of a few degrees, M32; without it an energy step that does not shrink with face size);
      exact shapes have none; (2) a squash zero per contact (a ball found inside); (3) a join / split rule when two pressing directions merge or part (rare, M32). Removed by P6: friction groups, link windows, piece memory, per-piece unions. Also: a rounded edge's curvature enters the stiffness.
      P6 AGREED with the user 2026-12-03, with these changes: (2) REPLACED: a ball found inside something (only by a non-physical event: script placement, a part
      moved by animation, a fault) is pushed out along its pressing directions, all pressing contacts cleared together, position only, velocity unchanged (no
      kinetic energy added, no stored zero); paper-check against the recorded push-out faults (along velocity: M82; along a tilted normal: M91). (3) on merge or part the grip stretch restarts at zero (energy only lost; rare). Why the per-face pieces go: today a contact's state is kept
      per face and handed between faces as the ball rolls (link windows, piece memory, friction groups, unions); under P6 the state sits on the contact itself,
      which moves continuously across seams.
   P1 status: AGREED in principle (user 2026-12-03); the search to be as simple as the requirements allow (stock's per-cycle box query as the cost reference).

## 7. Situation map for the new core (DRAFT 2026-12-03; REWRITTEN 2026-12-04 with the user: mechanisms only, measurements by ID; to review with the user whole)
Purpose: every situation the engine meets, mapped to section 6 (R1-R6, P1-P6, Q1 closed, P4 hits): what sets its steps and which bodies are stepped with it, so the
structure is shown to keep cost ADDING, not multiplying, when situations coincide, before anything is built. Mn = measured (Measurements.txt); INF = inferred.

7.0 Target (DevelopmentRules 5, user 2026-12-04): the frame rate holds on the i5-10400 / Ryzen 5 3600 class, judged in the worst frames, with several hits,
  parts, pinches and piles in one frame and every ball rolling. Cost = steps x the cost of a step x the bodies stepped together. A step's Newton work is already
  near its floor (M17), so each row answers two questions: what sets its steps (only its own physics, never a neighbour's contact: P3), and who is stepped with
  it (only the bodies acting on each other: P4, P5). A row that passes both adds to the frame; a row that fails either multiplies with whatever it touches.

7.1 Situations (part kinds found in src/physics: bat / flipper (batgroup.h, contactbat*); jet bumper skirt + ring (bumpergroup.h, contactbumper*); hinge parts on one
coordinate (hingegroup.h, bodypart.h): gate (gategroup.h), spinner (spinnergroup.h), wire switch (wireswitchgroup.h, wireshape.h A-F); cord band (cordfixed.h,
cordband.h) with the sling plate and coil (hitsling.h); turntable disc (discgroup.h, contactdiscpart.h, turntable.*); plunger rod (plungerrod.h, plungerhost.h) and
auto plunger (autoplunger*.h); stand-up face (standupface.h); drop target (droptargetsimple.h); rollover button cap (buttoncap.h); kicker arm (kickerarm.h; the cup is a
static mesh); holes cut in meshes (meshholes.*); none / opto sensing zones (nonezones.h, no force); magnets (magnet*, magnetcore, magnetballs, coilmodel, pairform.h);
static surfaces (contactsurfacehost: playfield, walls, posts, rubbers, ramps, wire ramps, primitives); nudge (cabinet/). No separate VUK kind: a VUK is a kicker's KickZ.)
Row format: Physics / Principles (event or continuous; P5 coupling set; P6 geometry; P4; Q1) / Steps (what sets them; who is stepped with it) / Traps
(ModelStandards 6, by line) / Open.

1. Free flight (airborne off a ramp or a hit; also any ball with no contact at a step end)
   Physics: gravity + nudge only; spin unchanged until the next contact. Principles: continuous but closed form (no Newton); P5 alone; P1 region check; the touch
   prediction ends the ball's step at the next touch (requirement J3), which hands over to row 4/5/9. Steps: none of its own; the ball alone. Today much of the
   multiball "free" time is playfield chatter (M11). Traps: 86 (bound left out a part's drive: overlap at first sight), 102 (nearest face only), 144 (bound built
   term by term). Open: region size vs query rate (P1).
2. Rolling / resting on the playfield (most of the steps and of the ball-time today, M11)
   Physics: one lasting contact, slide-to-roll by Coulomb + Mindlin, rolling and twist resistance, settling (R4). Principles: continuous; P3: the contact sets no
   step, so one step per cycle by Q1's one method; P5 alone; P6 one plane contact, one read per step exact. A bouncing ball: each bounce a P4 hit until the touch
   is within its own squash (J5, J7), then lasting. A still ball whose inputs do not change (P2) need not be stepped (sleep; open). Steps: one per cycle; the ball
   alone. An insert edge or seam adds a second pressing direction and a ridge term (P6 addition 1), not steps. Traps: 93 (long steps create energy: step sweep),
   101, 104, 108, 109, 110, 113. Open: (a) Newton rounds per cycle-long step on a stiff Hertz playfield not measured (Q1 method C needed several to be energy-safe,
   M29); (b) the implicit midpoint does not damp a normal vibration much faster than the step; only the law's own loss over the move does: paper check needed (no
   ringing at a cycle-long step, R4) before any brief.
3. Rolling along a wall, post or rubber (playfield + 1 static, M11)
   Physics: two lasting contacts; round a post the path turns. Principles: continuous; P3 no step from either contact; today's turn rule (a few degrees per step,
   "first guess", 2.10) is the only step setter, so steps rise with speed round a tight post. P6: a concave corner is 2 directions. A soft rubber whose period is
   near the step is stepped as dynamics (Q1 D reading), but resting or rolling squash motion is tiny. Steps: the turn rule; the ball alone. Traps: 100 (thin-tube
   Mindlin), 102, 104, 110. Open: whether the turn rule is needed at all (judge by R3: path).
4. A hit on a fixed surface (M11)
   Physics: (a) steel wall / metal post: rigid on rigid, short; (b) rubber post, ring, sling band at rest: soft, lasting milliseconds (Requirement B5).
   Principles: (a) event: P4 hit set = the ball + the struck surface + what touches the ball (playfield), resolved to the law's outcome inside the cycle, exact
   hand-over back to the lasting method (Q1 criterion 2); the rest of the table neither waits nor pays. (b) continuous: B5 keeps soft contacts on the spring law
   stepped through at the bounce clock; P4 still limits who pays (the hit set only). Steps: (a) the hit's own points (M14), then over; (b) the bounce clock while it
   lasts; the hit set only. Traps: 93, 99, 104, 106 (rebound half read as resting), 108 (pull), 109, 127. Open: the hit / lasting hand-over rule (when a hit
   ends, what state passes) is not designed; (b)'s steps at the bounce clock under the new step rule not measured.
5. A hit on a moving part (flipper striking the ball, ball on a gate, spinner, stand-up, drop target, bumper ring, sling)
   Physics: momentum exchanged with the part (R1, K4); the part's drive (coil) may act during the hit. Principles: event (P4); P5 set = ball + part's coordinates
   + what touches either; prediction uses the surface point's own speed and acceleration (J6); stops are events with the stop impact law (MS 3a). Steps: the hit's
   own points and the part's stops; the hit set only. Today: light sprung parts M98; drop target M96 (trap 146); bumper shot M11. Traps: 85, 86, 118, 122, 126,
   127, 129, 130, 133, 135, 146. Open: a very light part (gate plate, wire actuator) inside one event: outcome law vs its own fast clock.
6. A ball carried or pushed by a part: flipper cradle and flip, plunger launch and rest, kicker / VUK eject (part, no hit: ball-time share and steps per
   ball-ms today, M11)
   Physics: lasting contacts under a drive (coil, plunger spring); the ball leaves when the part slows (H4, K8). Kicker / VUK: the kick arm carries the ball's centre
   on a quarter circle (kickerarm.h), a given motion; energy only from the kick. Principles: continuous; P3: the carried contact sets no step; steps from the part's own
   time scales (coil time constant, stops as events); P5 set = ball + part while touching; a bat held on its stop with nothing moving could add no unknowns (as
   requirement D14 for the skirt). Steps: the coil's and the bat's own clocks and stops, never the carried contact; ball + part only. Plunger lane rest: as row 3.
   Traps: 87, 98, 122 (coil let go with link taut), 129, 130, 133. Open: steps a flip needs under P3 (coil and bat clocks only) not measured.
7. A pinch: jet bumper (ball between the moving ring and the playfield / skirt; ball rolling up the skirt and firing it)
   Physics: 3+ contacts at once, one driven (ring, 10 mm stroke, coil); the ball must squirt out (D5); skirt tilts about its top centre (D9). Principles: P5 set =
   ball + ring + skirt + playfield while touching; several contacts taken together (K10); P3: the ring's push is a driven lasting contact and sets no step, so steps come
   from the coil and ring stops (events); the skirt at rest adds nothing (D14). Steps: the coil's clock and the ring's stops; ball + ring + skirt + playfield.
   Today the ring's contact sets the step for the whole set (M11, M99): the hardest single case. Traps: 85, 93 (bumper replay at a long step, M70),
   101 (push-out along a tilted normal, M91), 110 (fold), 127, 129, 130, 152 (resting skirt halvings, M96). Open: whether P3 truly applies to a contact driven
   through a stiff squash (Q1 method C made energy at the ring push, M29; today's method is energy-exact but its round count there is not measured).
8. A pile (balls touching each other and walls / playfield / magnet / bat; a small share of ball-time, M11; B2 worst cases)
   Physics: many lasting contacts; still under 0.1 mm/s, overlap under 0.05 mm (REQ B4); a hit through the pile: the end ball leaves, the others stay (B3).
   Principles: P5 one set while touching; P3 no contact sets the step, so 1 step per cycle at rest; a hit into it is P4 with the whole touching pile in the hit set (K10);
   P2: a pile whose inputs do not change need not be stepped. Steps: one per cycle at rest, none asleep; a ball landing on it is a P4 hit with the touching
   pile in its set, then over. The whole pile is one set while touching, so its step cost grows with its contacts and its linear solve (today M100, M7).
   Traps: 105, 106, 109, 110, 123, 135.
   Open: (a) a resting pile at 1 ms steps by today's method: creep and rounds not measured (Q1 D's pile result used another method); (b) linear solve cost past 6 balls.
9. Ball against ball (ball-time share and steps per ball-ms today, M11 N2)
   Physics: (a) moving: rigid on rigid, short; (b) resting or rolling together (two in a lane, two on a bat). Principles: P5 coupling starts at a predicted touch (closed-form
   quadratic) and ends when it ends; (a) event P4, set = both balls + their playfield contacts; (b) continuous, set of 2, no step from the contacts (P3).
   Steps: (a) the hit's own points, both balls + their playfield contacts; (b) one per cycle, the pair; prediction per near pair each cycle (closed form).
   Traps: 98, 105, 106, 109. Open: prediction when either ball is under contact forces (not an exact quadratic;
   needs a bound on the relative acceleration, J1/J6).
10. A ball in a hole / kicker cup (catch, hold, kick; drain and trough; virtual kicker store)
   Physics: rolls into the cup and rests by contact (F1, no snap); held switch from depth (F6); kick by the arm (row 6); a virtual kicker parks the ball (F10).
   Principles: continuous; P6 on a faceted cup mesh: 2-3 pressing directions + ridge terms; the hole rim (a recorded P6 case, p6check.md); P2: a held ball with nothing
   changing need not be stepped; catch bounces are P4 hits (row 4). Steps: one per cycle held awake, none asleep or stored; the ball alone. Traps: 101, 110, 112 (a trigger's
   stock Collide moved a ball). Open: the ridge term's cost and whether it adds Newton rounds (P6 addition 1).
11. Wire ramps (ball cradled between 2-4 wire tubes, up to ~3 m/s, curves and ends)
   Physics: lasting contacts on thin tubes (no full Mindlin, trap 100); entry and exit lips are hits. Principles: continuous, P3, P6 exact cylinders per wire (nearest
   point continuous across the wire's joints), 2-3 directions. Steps: the turn rule on curves (wide curves: about one per cycle, INF); the ball alone. Today
   first wire hit cost after islands by reach (M46). Traps: 100, 102, 110, 126.
   Open: exact tubes need each wire's path from the VPX ramp data (INF possible, not checked); today it is a mesh.
12. Spinners, gates and wire switches swung by a ball
   Physics: a hinge on one coordinate with pivot friction and stops; the ball hits then pushes the plate past; a spinner keeps spinning for seconds; events from the
   physical switch state (E3). Principles: hit = row 5; the push = continuous, P5 set ball + hinge, P3; after the ball leaves, the part alone (row 20). Steps:
   the hinge's own clock and stops while pushed; ball + hinge. Today wire switch B with the slide rule (M60). Traps: 125, 127 (gate
   overswing, M96), 129 (zero-length steps, M96), 152. Open: a near-massless actuator treated as quasi-static (no inertia, like the stand-up face's massless coordinate).
13. Magnets (field on balls; magnetised balls attract each other; a ball held on the pole)
   Physics: a drive (coil current, R1); steep near the pole (MS 3d); ball-pair forces as a stored energy of place (pairform.h). Principles: continuous; the field changes
   with current and position at the stepping rate (P2); a steep field sets the step (fieldShare 0.25, today's rule 10); a held ball = row 2 + the field; a magnet pile = row 8.
   Steps: the field's steepness near the pole (a few per cycle as a ball falls in, INF), one per cycle held; the ball (and a magnet pile's set, row 8). Magnets::Step
   per cycle today: M8. Traps: 92, 144; to-do 41 (pull in the reach).
   Open: near-pole step count (MS 8: state results per case only).
14. Turntable (disc driven by a motor; balls dragged by friction, flung off; magnet at its centre)
   Physics: the ball load is an output (PartData 4), so the disc exchanges momentum with every ball on it. Principles: continuous; P5 one set = disc + every ball on it;
   P6 flat disc, its edge gap (1/16 in) crossed like a seam (I7 analogue). Steps: one per cycle; disc + every ball on it as one set. Disc alone with its motor: row 20. Traps: 88 (turntable host across restarts), 89. Open: none beyond row 2's.
15. Drop and stand-up targets
   Physics: stand-up face on a sprung blade, one massless coordinate, plate and foam stop (G2-G4); drop target knocked past its latch falls 15-35 ms on the physics
   clock, hat meets the ball, reset by coil (I3-I8). Principles: hit = row 5 (event); the fall = part alone or with the ball touching (continuous); switch from the state.
   Steps: the hit's own points (row 5); falling: the part's own clock, the part alone or with the ball touching. Today drop target steps per hit (M96, trap 146).
   Traps: 129, 130, 133, 135, 146. Open: none beyond row 5's.
16. Slings and bands (cord)
   Physics: a soft band, a closed form of the balls' positions (cordfixed.h); the sling plate, link, coil and return spring kick it (hitsling.h); a band on a post is a
   rubber on a post (MS 2d). Principles: soft = continuous at the bounce clock (B5, Q1 D reading); P5 set = ball + cord + plate while touching. Steps: the band's
   bounce clock while touching (BandDesign); ball + cord + plate. Offline sling hit per contact ms: M58; requirement A9 for its cost. Traps: 97 (route to stock,
   M92), 103, 107, 117, 121, 122. Open: the cord's own evaluation cost per round not measured.
17. A ball placed or moved by the script (CreateBall, script moves, DestroyBall, kicker store; also a ball found inside a part moved by animation)
   Physics: not physics; must not add energy (R1). Principles: P1 full query at entry; P6 (2) agreed: a ball found inside is pushed out along its pressing directions,
   position only, velocity unchanged; P5 first prediction; events at the cycle end (R5, MS 2f); per-ball state cleared at removal. Steps: none; one full query
   (M50) and the push-out; rare. Traps: 86, 87, 89, 101 (M91), 105. Open: P6 (2)'s paper check against the recorded push-out faults is not yet done (6.5).
18. Rollover buttons, star / wire triggers, none / opto zones
   Physics: a light sprung cap or actuator the ball rolls over with little resistance (C6); a none zone senses the centre only, no force (nonezones.h). Principles: cap =
   row 12's push (P5 ball + cap while touching); zone = event test on the ball's chord, no step. Steps: the cap as row 12; a zone none. Traps: 112, 125, 129. Open: as row 12 (quasi-static light actuators).
19. Formed ramps and other meshes (plastic / metal ramps, habitrails as meshes, primitives)
   Physics: rolling on a faceted surface with creases and seams; floor meeting wall. Principles: P6 nearest point per pressing direction, ridge term at shallow creases
   (M32, P6 addition 1), concave corner = 2 directions (the M90 fault); P1 kept face lists. Steps: as rows 2-3; the ball alone; stress-type meshes give more faces
   per query (M79). Traps: 101, 102, 110, 126. Open: ridge term cost; the CenterRamp
   blended-normal case on paper (p6check.md).
20. Parts with no ball (flips with no ball, spinner spin-down, bumper or sling fired empty, drop falling or resetting, disc motor, plunger pulled, gate swinging)
   Physics: each part's own drive, stops and friction. Principles: P5 alone; steps from the part's own time scales, stops as events (MS 3a); sleeps at rest (MS 3c, P2).
   Steps: the part's own clock while it moves, none asleep; the part alone. Today all parts alone per cycle: M8. Traps: 85, 88, 94, 120, 122, 129, 130.
   Open: none.
21. Nudge and tilt
   Physics: a drive: the table's acceleration acts on every ball and part. Principles: continuous input to every lasting contact (P2): wakes every sleeping ball, pile
   and part. Steps: none of its own; worst = everything awake at once, i.e. the multiball average. Traps: 94 (a copied rule: fixed 9.81 vs gravity + nudge).
   Open: none.

7.2 The scenes that halt the frame, and what carries them (user 2026-12-04: the design states mechanisms; measurements by ID in Measurements.txt)
- Cost is steps times the cost of a step. A step's evaluations are already near their floor (one guess, one correction, the end evaluation the energy book
  needs), so the number of steps, times the balls stepped with them, is what multiplies.
- A hit is short and bounded: a few points over its contact, then over. Separate hits add.
- A lasting stiff contact stepped at the hit clock (a bumper ring on a ball, a pinch, a pile under a soft flipper rubber, a ball landing on a magnet pile) holds
  that clock for as long as it lasts, and every ball in its group is stepped with it. That multiplies: one such scene, or a few at once, takes the frame.
- Rolling adds per ball; it is not the cliff.
- What carries the target: P3 (agreed) under Q1's one method (closed): a lasting contact never sets the step, so a pinch or a pile is stepped like a rolling
  ball; hits keep their short points inside their own small set (P4, P5) and never set the step for a lasting set. Then coinciding events add instead of
  multiply. Today's lasting rule already does part of P3 (M10). Not yet shown, and the checks before any build: a contact driven through a stiff squash at a
  cycle-long step (row 7), a resting pile at a cycle-long step (row 8 a), the stiff playfield at a cycle-long step with no ringing (row 2 a, b).

## 8. The core's step (DRAFT 2026-12-04, lead 20; for review with the user section by section; nothing built)
8.1 What it is and why
- What the measurements say: the law itself is cheap (tens of nanoseconds per evaluation, M12, M19); the method keeps its calls and its solve small; the
  engine's machinery around the step is what costs. A step with only the law, on plain local data, solved per contact
  (squash first, one small linear solve, the 1 uJ rules) costs about a microsecond per round or less (M84, M85, M102); today's engine spends several times
  that per step on machinery around the law: groups rebuilt every cycle, geometry probes, solver rows, judging and bookkeeping (M16, M17, M88, M101).
  The local hit (HitDesign.md) proved the lean step inside today's engine for hits on flat faces and ball-ball: about 2.7-4x cheaper per hit, as accurate
  or better, energy exact (M88, M102); adding each further case one at a time (the bumper's skirt) keeps paying for the machinery around it.
- The change: ONE lean step for every group, hits and lasting contacts alike: each group (the bodies acting on each other, P5) is kept across cycles and
  changed only at events (P1, P2); each contact holds its shape (P6) and its own state; each part is a plain-data block of its own coordinates, masses,
  springs, drive and stops behind one interface, so every part kind (ring and skirt, flipper, gate, plunger) comes in the same way; the step is the local
  hit's: squash first, per contact, the 1 uJ rules, energy exact (Q1's method); its length set by what the group holds: a hit's contact time, a part's own
  clock, else the cycle (P3).
- It is the new core of sections 6-7 (option 2, alongside today's engine behind the one engine switch); the law stays one law, moved into functions on plain
  data that both engines call (HitDesign 1; no copy).
8.2 Groups kept across cycles (forming, joining, splitting; the state a group keeps). Detailed design: KeepDesign.md (3.1 agreed; the rest reviewed with
build piece 3, 8.9).
- A group is the bodies acting on each other (P5): balls touching each other, a ball and a part it presses or is pressed by, a pile. A ball touching only
  static surfaces is a group of one; so is a part with no ball.
- Today a group is rebuilt every cycle from energy reach (the carry had to live outside it, localhit build 4 item 1; per-ball gather and island work each
  cycle, M8). In the core a group is an object that persists. It holds its bodies, its contacts with their held shapes and states (8.3), its parts' blocks
  (8.4), its step length and where it is on its step grid, and any hit in progress. Nothing about it is recomputed at a cycle start.
- It changes only at events (P2): a predicted touch between bodies of two groups joins them; a contact opening by the law's own separation, leaving two
  sets of bodies no longer acting on each other, splits it; a body moved by the script leaves and re-enters (row 17).
- Static shapes come from the kept world (P1): each body's reach region; faces entering or leaving it are found as differences when the body moves on.
  RULE (user 2026-12-05): no search or probe inside a cycle, ever: a step reads only its held shapes in closed form; finding surfaces happens at most
  once per ball per cycle (piece 3 measures a plain per-cycle search first; a kept region only if that costs too much). Today's search costs many times
  stock's whole ball cycle (M9, M4, M6). Measured per piece: searches per step (must be 0), finding cost per ball-cycle (counts) against stock's.
- A pile's solve: per contact while small; past about six balls an ordered sparse factor over the bodies (check 5: 18 balls, dense 259 us per solve,
  ordered 26-48 us). A pile whose inputs do not change sleeps (P2).
8.3 Contacts (state, held shape, the one law on plain data). Detailed design: P6Design.md (3.3, 3.5 agreed; the rest reviewed with build piece 2, 8.9).
- A contact is one pressing direction between two bodies (P6), created at a predicted touch, removed at the law's own separation. It keeps, across steps and
  cycles: its squash and the last depths (the step's predictor), its grip stretch (2 directions), grip or slide and the slide direction, its rolling and twist
  stretches, and the material values copied once when it starts.
- Surfaces, not faces (user 2026-12-04): at load, a mesh's connected coplanar faces become ONE flat surface (a plane with its outline), so a ball crossing
  between its triangles stays one contact. REVISED with the user 2026-12-05 (runs/2026-12-05-core-p2/onecontact.md): exact shapes only for kinds whose
  sizes are known (playfield hole cut, kicker cup, posts, rubbers, bumpers), each REPLACING the mesh region it describes; no shape is fitted to an
  arbitrary mesh (fitted shapes laid over their faces pushed the ball 2x and more; a full exact ring gave one contact in any face order); every other
  mesh stays faces as today. Edge stiffness: today's fade (5-15 deg of normal tilt, rubbercontact.h ProbeTriangles), also on the ring.
  A round rim (a hole, a saucer or kicker lip) is an exact ring contact, the law summed around the touching arc (user 2026-12-05; P6Design 2).
  A rubber drawn as a centreline through points (a rubber ring round a post) takes the circle THROUGH its points (user 2026-12-05): the points lie on the
  curve; the middle-of-sides rule is for faceted solids whose flat sides sit on the set size.
- A real crease: while a hit presses the crease line, the two surfaces' contacts are joined (P6's ridge term), each surface's own touch still an event
  (paper: a hit on the line otherwise counts the patch twice, 3-11 % off; joined, within 0.17 %; runs/2026-12-04-core/chk3_*).
- Shape: held, found once from the kept world, evaluated each round in closed form; a part's surface moved by the part's own coordinates (8.4). Reaching a
  different surface (past an outline, over a real crease) makes a new contact.
- Law: one set of functions on plain data (Hertz; the material's damping, KK or Hunt-Crossley; the loss dashpot; shear spring and damper; Coulomb; rolling
  and twist springs, dampers and limits), called by today's engine and the core alike. Moving them out of today's code left today's results byte-identical
  (localhit build 5, M102). Every term FD-checked on paper (M86, M87, M89).
- Open, on paper before a build: a shallow crease between two held faces (the local hit's flat-test fault, P6's ridge term); a curved shape (a post as a
  cylinder) through a hit.
8.4 Parts as plain-data blocks (the interface; each part kind's coordinates, drive and stops)
- Every part kind gives the step the same block: its coordinates (the ring's stroke; the skirt's height and two tilts; a flipper's or gate's angle; a
  plunger's travel; a drop target's height), their masses or inertias; its stored energy over the coordinates (return springs, blade springs) with its
  slope, so the step's discrete gradient keeps energy exact; its losses (pivot friction, dampers); its drive (a coil's circuit state, so what the coil gives
  is what the circuit supplied, as today's CoilModel::Over; a motor), with the drive's work booked; its stops, each an event by the engine's stop law (an
  impact by restitution; staying on the stop within its contact time; proved inside a hit: ring, out_ringstop2*.txt); its surfaces, each a held shape moved
  by the coordinates, with the shape's slope in them.
- Reuse, not re-solve (user 2026-12-04; P2): a block keeps its state from one step and cycle to the next and starts from it: its coordinates and rates,
  its drive's circuit state, its masses and spring slopes while its coordinates have not moved, its stop state. A coordinate with no mass (the stand-up
  face, a light actuator) is carried the same way: its last value starts the step and it is one more unknown in the step's own solve, not a separate exact
  solve. A block whose inputs have not changed (a part at rest on its stop, coil idle) is not recomputed at all.
- Each part kind's existing law code moves into its block (one law, not rewritten); nothing in the step knows which kind it is.
- A part whose motion is given rather than modelled (today: kicker arm, drop target, auto plunger's held force, turntable motor line, held magnet forces)
  is a prescribed drive in its block: its motion over time is given and the work it does is booked as drive work (paper check 6, runs/2026-12-04-core/
  chk6_*). How each part is modelled is that part's own design, on top of the engine; parts may be rebuilt and enhanced once the core is proven light
  (user 2026-12-04).
- Open, on paper before a build: each part kind's block FD-checked as it moves (the rule for every term); a surface turning with its coordinate through a
  hit (the skirt; the flipper's bat; earlier paper showed a frozen frame wrong there, a moved held shape is the fix, not yet checked).
8.5 The step (squash first, per contact, the 1 uJ rules; what sets the step's length)
- Method: Q1's (implicit midpoint + discrete gradient), solved as the local hit's (HitDesign 3): predict each contact's depth from its carried history;
  one linear solve per contact (each body's motion from the contact forces on it); all squash depths solved together; redo the linear solve only if a
  grip/slide mode changed, a depth is off its prediction by more than a setting (paper value 0.1 %: the grip spring's stiffness taken at the predicted depth
  then mismatches its stored energy by at most ~0.05 % of it, INFERRED; set by R3's effect test in build piece 3; the 1 uJ check guards energy; with an
  absolute floor so a barely touching contact does not redo needlessly, P6 check C2: 1.6 rounds at 0.001 um), the slide direction's remaining work exceeds 1 uJ, or the step's energy (net
  of drive work) rose by more than 1 uJ. About two rounds per step measured (M85, M102). No full Newton, no engine evaluation.
- Friction inside the solve (user 2026-12-04; paper runs/2026-12-04-core/pile_*): the grip force is clipped to mu N within the solve (Coulomb's cone), so
  grip or slide and the slide direction come out of the solve instead of being guessed and checked; a backtracking line search keeps the solve from
  cycling at the clip. Settling piles: no stuck steps, 1.6-1.9 rounds per step, no creep, energy exact; every failed step of check 1 cleared (M103 cases).
- A linear (SAV) step was tried: about one solve per step in hits, but energy rose over 1 uJ on ball-ball and lasting contacts went unstable; on hold.
- Reuse (8.4): the contact-space matrix and each body's projected mass are kept from the last step while the bodies and contacts it was built from have
  not changed; a group with nothing changing (asleep) is not stepped.
- Length, set by what the group holds: a hit in progress: a fraction of its contact time (a setting per kind; measured: flat faces 8, ball-ball 16, ring 30
  local steps per hit, M88, M102, out_ringstop2*.txt); a part moving: its own clock, a fraction of the shortest natural period of its coordinates
  (from its stored energy's second derivatives and its masses; a seat it rests on at its loaded frequency), seat and stop touches as events (paper:
  the skirt, runs/2026-12-04-core/clk_*); otherwise one step per cycle: a lasting contact never sets the step (P3), so a ball resting on a moving part
  goes to the part's clock or the cycle once its own hit vibration has died (8.6), never staying on the hit clock.
- Open, on paper before a build (section 7): a lasting stiff contact at one step per cycle (rows 2 a/b, 7, 8 a): rounds, energy, no ringing.
8.6 Events (touch prediction, joins, the law's own separation, stops, reports to the script R5)
- Touch: each group predicts its next touch over its step (ball-ball: closed form; a ball and a held shape, or a part's surface with its own speed and
  acceleration, J6) and ends the step there (today's touch prediction, design 3.8). The touch makes a contact and, between groups, joins them (8.2).
  Under contact forces the path is not a parabola: the prediction bounds the change of the relative acceleration over the step by each lasting contact's
  force swing (from its vibration energy), the drive's change and Coulomb's cone, and takes today's root only inside that bound, else the longest step
  surely short of the touch (paper check 4, runs/2026-12-04-core/chk4_*: no touch missed; a few short steps per touch; closed form).
- A touch inside a step that the prediction did not end it on is found by the step's own gap test and joins from there (paper: the corner, M34; rule: no
  grip stretch without contact).
- Separation: the law's own (its push is zero while the bodies part): the contact opens, its left-over squash energy is booked as the law's loss, and the
  group splits if its bodies no longer act on each other.
- A hit that never separates (the ball comes to rest pressed) becomes lasting once its contact's own vibration has died down: the lasting step (one per
  cycle) damps that vibration far too slowly to take it over early (drop_*). Rule, from the law: the hit clock holds until the contact's ringing energy is
  below that of a force swing of a set fraction f of its load. f is a setting: bounded by R4 (the swing left must never lift the ball: f well under 1) and set
  by R3's effect test in build piece 3 (the largest f whose hand-over does not change the ball's path); 0.05 was only the paper's trial value. The rule
  uses the contact's own stiffness and mass, needs no static load, and the energy only
  falls (rest_*: drops settle within 2 ms of the reference, force jump at hand-over under 4 % of the weight). The same rule decides a part resting on its
  seat (the skirt). Every touch is a hit, however slow (a slow last touch left on cycle steps rang for 136 ms).
- A hit into a set of bodies (a pile) keeps the hit clock until every contact of the set has passed the same rule, not just the struck one (check 5: ending
  at the struck contact's separation left the pile's wave on cycle steps, pile balls 64-88 mm/s against 4-12).
- Stops: by each part's stop law (8.4).
- Reports (R5): each touch and switch change with its time inside the step, in order, at the cycle's end, at most 1 ms late; switch state from the part's
  physical state (E3).
- A ball moved by the script leaves its group and re-enters through the kept world (row 17).
- Nothing is done at a cycle start for events that did not happen.
8.7 The energy book
- Each group, each step: the change of its energy (kinetic, gravity, fields, each contact's stored squash, grip, rolling and twist energy, each part's
  stored energy and its coil circuit's) equals the drives' work minus the losses, each loss booked by its law (damping, the loss dashpot, slip, the rolling
  and twist dampers, stop impacts, the left-over squash at separation).
- The step's own test (8.5): its energy, net of drive work, never rises by more than 1 uJ (Requirements A 8); the step is redone, never patched (no
  EnergyStep, no recovery, no hand-back to stock). Measured on the local hit: within 1e-5 uJ per hit (M88, M102).
- Cheap: the state energies come from the step's last round (read once on the passing round, localhit build 3); the full book check is a diagnostic,
  on only with the stats switch.
8.8 Open, to check on paper before a build (section 7's rows 2 a/b, 7, 8 a: lasting stiff contacts at cycle-long steps; a pile's linear solve)
STATUS 2026-12-04: checks 1-6 done on paper (runs/2026-12-04-core; M103, M104; results folded into 8.3-8.6). Left: a ball coming to rest against a moving
part's rim (the paper skirt lacked its far side); each part model's own design (8.4).
In order of risk (the first decides whether P3, and so the cliff in 7.2, is carried at all):
1. A lasting stiff contact at one step per cycle with this step: a ball resting and rolling on the playfield (no ringing, R4), a ball pinched by the driven
   ring (row 7), a resting pile (row 8 a): rounds per step, energy never rising, outcome against today's model finely stepped (R3).
2. A turning surface through a hit (the skirt, the flipper's bat) as a held shape moved by the part's coordinates (8.4).
3. Surfaces at load (8.3): coplanar faces merged; a faceted curve as its exact shape; a real shallow crease.
4. Touch prediction for a body under contact forces (8.2, 8.6).
5. A pile's linear solve as the pile grows (8.2).
6. Each part kind's block FD-checked as it moves (8.4); the hit-to-lasting hand-over count (8.6).
8.9 Build order and tests
- Alongside today's engine behind its own switch; with it off, today's results stay byte-identical.
  No hand-over between the engines (user 2026-12-05): each piece runs only on bench shots inside what it covers (piece 3: a ball touching only fixed
  surfaces: the 750-hit bench, rolling and resting drives), judged against today's engine on the same shots; the core plays whole tables only once it
  covers every kind of object. Each piece is paper-checked (8.8) before it is built,
  works on its own, and is measured against today's engine before the next starts.
- Order (most ball-time and the worst frames first): (1) the one law on plain data (started: localhit build 5); (2) surfaces at load (8.3); (3) kept groups
  and contacts for a ball on static surfaces: rolling, resting and hits (most of the ball-time, 6.3); (4) ball-ball; (5) part blocks one kind at a time, the
  jet bumper (ring and skirt: the worst cycles) first, then flippers, gates and spinners, the rest; (6) piles, magnets, the turntable.
- Tests per piece, against today with the switch off: the 750-hit bench (rebuilt index, both sides): no hit over 1 mm, its largest consequence; the energy
  book: no step over 1 uJ; the cost drives (multiball, moving parts, stress): time per event by kind, cycle mean, worst 7-cycle window; one Gorgar load:
  failed steps, stuck balls, warnings; reports to the script in order. The whole core is judged by DevelopmentRules 5: the frame rate holds on the i5-10400
  class in the worst frames.
8.10 What it does not handle or would break (DevelopmentRules 7; checked = on paper, else INFERRED)
- Table restart and a second play in the same process: kept groups, contacts and carries are per-ball stores; all cleared at EndTable (trap: per-ball store
  kept past the play). INFERRED; checked by a restart run in build piece 3.
- A ball placed or moved by the script, or found inside a part: leaves its group, re-enters through the kept world, pushed out by P6 (2) (row 17). INFERRED.
- Many balls: a pile past ~6 balls needs the sparse solve (8.2; checked: 18 balls); larger piles not checked.
- Extreme speed (6 m/s, rule 10b): hit steps scale with the contact time; not checked on paper.
- A ball coming to rest against a moving part's rim: open (8.8).
- A moving part's surface reaching a ball the prediction did not see: the driver in clk_* / rest_* missed such touches; the core's prediction must cover
  part surfaces (J6). Open.
- Touch and separation in the same step, groups joining and splitting in one cycle: INFERRED handled by the events in order (8.6); not checked.
- A table without a part kind, or a part switched off: the block is absent; nothing in the step depends on it. INFERRED.
8.11 Cost and energy entry (ModelStandards 1d, 2h, 4b)
- Cost per cycle with 1, 2 and 6 balls: not measured for the core (no build); measured per build piece against today (8.9). Paper and local-hit measures
  so far: M19, M84-M89, M102, M103.
- Energy enters only through: coils (each with its circuit, CoilModel::Over), motors, spring preload, gravity, nudge, and prescribed drives (8.4), each
  booked as drive work (8.7). No other source; the 1 uJ step check catches any.
