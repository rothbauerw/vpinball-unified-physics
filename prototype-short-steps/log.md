# lead 43 log (2026-12-23, on the laptop: Ryzen 7 4700U; every earlier timing is the desktop's i7-12700KF, not comparable)
User: yes to phase 1 on the new core. Not agreed: the order of the pieces; discuss one piece at a time, short answers, one topic.
User doubts the machinery is the whole cost. Lead's 'the stepping is cheap, the machinery is what costs' was too strong. Split of a playfield hit in the
  short-step build (lead 42's saved data): timed run 136 us contact per hit, its cycles summed (sc_roll_t1/t2, all hits); in-engine clock, stats run
  (sc_roll_gs.txt l.33, 59): 66.6 us in the hit routine, of which stepping incl. shape reads 41.6 (45.9 steps, 0.91 us each), write-back 10.9, copy 4.7, rest ~9.
  Derived, mixes two runs: ~69 us outside the hit routine. Kept ball: ~0.25 us per step (short.md 5.42 us / 22.4 steps, Euler, flat held plane).
  Inferred, not measured: the 0.91 vs 0.25 us gap is the engine's shape read (17187 reads / 14507 steps).
User: 'Yes, measure it' -> brief_stepsplit.md, Opus coder: 11 min, 1 build, 3 runs; stepsplit.md, stepsplit.patch. Lead checked the raw gs lines, on1 / on2 [meas]: playfield hit step
  shares: shape read 51 / 49 % (its setup, ball copy + 6672-byte Hit, 12 of that; Probe 39 / 38), ShortForce 19, rest 27 (holds energy booking that only stats runs do), others ~3. Wall and
  other hits: read 57-58 % (1.84 reads per step). balls equal in all 3 runs. Applied to the desktop's 42 us of stepping per hit: read ~21 us [inf, shares moved across machines].
  So the 0.91 vs 0.25 us gap is NOT the read alone (lead's guess half right): without it ~0.45 us is left.
ODD, open: the laptop is ~4.2x slower than the desktop on every timer (cycle mean 181 vs 45 us, step 3.83 vs 0.91), far more than its clock (~1.7x expected, inf). Even across phases, so
  shares hold; find why (power mode? clock during play?) before any absolute timing here.
Which facts a short step needs from the shape read (user: 'Check it'): the 36 bench hits over 1 mm. Runs: l43s02 (gorp4, repeats l42sc on the laptop: 0 differ), l43s05 (12 chunks,
  VPX_TEMP_SHORT_SHARE 0.05, one at a time: free memory ~0.9 GB, never rr.py's -j 12 here). fastjudge.py = judge_hit.py's rules, 4 s (36 / 10 reproduced); bad36.py, parts11.py, fastjudge.csv.
- Over 1 mm, short / steps 4x shorter / event path with today's solver (evt) / today: ramp 8 / 8 / 1 / 2; wall 3 / 5 / 1 / 0; rubber 25 / 76 / 25 / 8; playfield 0 all [meas].
- Ramp + wall (11): 0 of them bad with evt. 9 of 11: bounce right, grip (slide and spin) 11-25 % too strong, unchanged by step length [meas]. Others: Hst4_43 (leaves 4 ms early),
  Wall59 (two pieces pressed, bounce +4 %). The 4 traced ramp hits press ONE piece only: no other piece's facts were dropped [meas]. Grip cause not found: ShortForce and
  SolveR read alike (limit, spring, damper, patch rule); a frozen contact radius not checked.
- Rubber (25): 15 also bad with evt, so partly the hit_event + lasting_rule start, not the short step; the error GROWS as the steps shrink: a per-step fault [inf].
Plan agreed by the user (RoundCostDesign 8.3); prototype stays in wt-bench-2, the core is written clean later. Context limit now 1M (user, /autocompact).
GRIP CAUSE (no run; grip_paper.py, one contact, 9 bad ramp / wall hits, slide impulse / m|v|): the short stepper slides by the OLD rule (LhSolve / VerletStep: the spring stays loaded at
  mu N while sliding), today's engine and so the 1 us reference by friction_edge (KinkDesign 4e, agreed 12-09: mu N against the slip, the spring never loaded by sliding). Paper old rule =
  short steps within 5 %; paper today's rule = reference within 4 %. Ruled out: the instant reload x = -E/k against the relaxing one (rules A, B: same within ~4 %).
  Not a fault of the read (depth + direction are enough here). Untested in the engine; rubbers and energy gains not explained by this yet.
OPEN PHYSICS (lead): a real sliding contact does keep its elastic stretch (mu N / k; Mindlin, Maw-Barber-Fawcett) and gives some back when the slide ends, so today's rule may give too
  little sideways rebound; it was chosen on 12-09 because the form then in use made energy. For the user, separately.
User agreed: spring-and-pad law, sliding limit 0.8 x grip limit, one ratio per material (RoundCostDesign 8.4). Paper: pad_paper.py (350 bench ramp / wall hits), pad_cases.py.
User asked why it was not so from the start. Docs: a ratio EXISTS ([Contact] mu_dynamic_ratio 0.85, contactsettings.h:18) and acts on pivots (gate, spinner, wire switch, disc, plunger rod)
  and the old one-impulse ball contact; the ball contact law does not read it. No written reason found. Related record: 2108f2b1c (11-21): on pivots the 15 % drop was a jump Newton could
  not cross (60 rounds, halving); fixed there by choosing the limit once per step. That this kept it out of ball contacts is INFERRED.
New reference l43rfe0 (friction_edge 0, HFIX 1, exe sq; chunks gorp1 gorp4 strp2 strp4, ~80-110 s each on the laptop). UNCHANGED prototype (l42ax), over 1 mm, old reference -> new: ramp 5 -> 0
  of 40 (max 8.75 -> 0.50 mm), wall 2 -> 2 of 70, rubber 14 -> 13 of 80, playfield 0. So the ramp errors were the sliding rule [meas]; rubbers are something else [meas].
PAD (brief_pad.md, pad.md, pad.patch, VPXBench_pad.exe 98f751f1; coder 15 min, 1 build; diff read by the lead). Lead's sets, 4 of 12 chunks (gorp1 gorp4 strp2 strp4), -j 2, against l43rfe0:
  over 1 mm / mean mm: off (l43pdoff) 15 / 0.264 = l42ax; ratio 1 (l43pd1) 4 / 0.071; steps 4x shorter (l43pd1s) 4 / 0.069; today with friction_edge 0 (l43tdfe0) 0 / 0.024 [meas].
  Rubber 13 -> 2, and shorter steps no longer make it worse: the instant reload was the rubber fault too. Left: Hgo1_2, Hgo4_44 (both Rubber3), Hst4_0 Wall006, Hst4_19 Wall59.
  Sliding steps with a loss below 0: thousands (worst -0.11 J in the book) -> 7 (worst -1.9 uJ). Hits gaining over 1 uJ: 43 of 3156 -> 31 of 2995, worst 1.6 mJ both (Primitive2,
  zCol_Rubber_Corner_17, Wall59): the big gains are another cause, not located. Ratio 0.8 (l43pd8) runs, 37 of 3085 gain, max 5.0 mJ (Corner_17); no 0.8 reference exists, so its mm count
  (9) is no verdict. Check of plan 8.3 (1) NOT passed: today 0 vs 4, gains left. Full bench needs the other 8 reference chunks (~12 min here).
MEASURE HIDES ERRORS (found from the user's question 'what does touching something else mean?'): 'mm' = exit direction error x distance to the ball's next contact with ANY other surface, the
  playfield included; a ball already on the playfield 'touches' it within a fraction of a mm. 49 of 212 judged hits have < 1 mm, 38 of 250 no next contact (not judged at all). Exit direction
  off over 2 deg, of all 250 (ref l43rfe0): short off 55, short pad 34 (max 10.3), today 0 (max 1.3) [meas]. So short steps are further from today than '4 vs 0' says, mostly rubbers.
  Judge from now on by exit direction as well (exit speed not yet in fastjudge.py).
RUBBER TRACE (user: 'Trace the rubbers'; rub20.py, 4 of 12 chunks, ref l43rfe0, exit direction over 2 deg of 250: all / rubber):
- l43pd1 34 / 29: UNFAIR, today's engine ran the rest of those runs with friction_edge 1. All with friction_edge 0 (keys_any_fe0): l43p1f 25 / 20.
- Of those 20, 18 ended by 'hold': the short steps hand the hit over after local_hit_hold = 8 contact times of the STIFFEST contact (the playfield's, ~5-6 ms); a slow rubber hit lasts 8-14 ms.
  Per-ms impulses (Hgo4_62, Hgo4_38) follow the reference until the hand-over ms, then part at once: the sideways force on the rubber too large [meas]. What is lost there: not located.
- local_hit_hold = 60 (l43p1h): 11 / 6 [meas]. So the hand-over was the fault; the new core has none (EngineDesign 8.9).
Left: rubbers 6 (Hgo1_2 also wrong in the event path alone), walls 4 (Hst4_0 Wall006, Hgo4_17 RightLane1, Hst2_36 Wall59, Hst4_18 Primitive2), playfield 1. Wall59 and Primitive2 bounce 4-6 %
  too hard AND are among the biggest energy gains (29 of 2826 hits still gain, worst 1.6 mJ). For every run from now on: keys_any_fe0_h60.txt.
User: rubbers should run near 1 ms steps. Right in principle: the playfield under the ball sets the step (A rows, l43p1f + l43p1h, longest step: rubber alone median 73, max 433 us; rubber + playfield
  median 31; playfield alone median 18). Split pace added to plan 8.3 step (1), after the accuracy faults (user OK). Asked, not answered ('03', unclear): trace the walls next.
WALL TRACE (no run; walltrace.py on lead 42's saved per-step traces, old slide rule, 4 chunks). Two of the four bad walls are traced (Hst2_36 Wall59, Hgo4_17 RightLane1); Hst4_0, Hst4_18 not.
CAUSE: where the ball presses two or more places (a crease, an edge beside a face) the read merges them into one depth whose slope is n x grad, grad not 1 (ratio of depth change to the move
  along n: one place median 1.001, 5-95 % 0.988-1.005, 6066 steps; two or more 0.81-1.14, 942 steps) [meas]. Today's push is N x n x grad (groupstep.h:12486, 12499-12502) [code]. The short
  stepper's reader returns depth and normal only and DROPS grad (TempAnyRead): push and closing rate as if 1, so the push's work does not match the stored energy.
  Wall59: ratio 1.04-1.13 while two are pressed, 1.00 with one. RightLane1: ratio 1.10-1.17 through most of the hit though the list shows one patch at the step's ends [why not looked at].
  Hits over 1000 uJ in the OLD book: 12 of 12 press two or more; over 100: 32 of 47 [meas]. So a step needs a third fact: how fast the depth grows along the normal.
Fix (not built): grad through the read into the push, the closing rate (damper, touch, hit step, peak depth) and the friction limit as today's engine takes it.
User: 'why wouldn't each contact be treated on its own?' -> agreed: each pressed place its own push, damping, grip; joined creases one contact by the agreed law (12-11). 'Build it' -> brief_sepc.md
  written (plan first, per-contact check as gate), NOT started: needs the user's OK for a 60 min cap. Correction given to the user: today's push is one per object (FoldSum, with its slope);
  only friction is per contact. Reference for the other 8 chunks running: tag l43rfe0b (merge with l43rfe0 for the full bench).
SEPC (sepc.md, sepc.patch, VPXBench_sepc.exe 3946375f; coder 30 of 60 min, 2 builds). Full bench now (l43rfe0 all 12 chunks; the first 4 were the worse ones). Exit direction over 2 deg of 748:
  before (l43p1h) 22, sepc (l43se_on) 13, today 3 (l43tdfe0). Walls 6 -> 2, ramps 3 -> 1, rubbers 12 -> 9, playfield 1 -> 1. Hits gaining over 1 uJ 92 -> 44 of ~8300. Largest now 5.2 mJ 'top glass'
  (refused, today's path took it) and 1.8 mJ Corner_17 (ring). M3 passes for plane / edge / corner / crease, FAILS for rings beside another contact (each rim cell given its own push: coder's mistake,
  known fix: a ring is one contact, friction per cell). OFF path of the delivered exe = l43p1h (125 hits, lead).
RING1 (ring1.md, ring1.patch, VPXBench_ring1.exe fa38db4c; coder 15 min, 1 build; runs by the lead: l43r2 = full bench with VPX_TEMP_RING1TWO=1, a cell's own load at every cell count: the setting to
  keep; l43r1 = the one-slot form on 3 chunks). Per-contact check passes on every kind incl. rings beside other contacts (table in this run's gs.txt). Exit direction over 2 deg: 13 of 748, unchanged;
  gains over 1 uJ 44, unchanged, but zCol_Rubber_Corner_17's 1.8 mJ -> none over 0.11 mJ in the rubber class. Largest left: 'top glass' 5.2 mJ (refused: today's path took that hit), then under 0.17 mJ.
  Losses of 0.7-3.2 mJ in single hits (Wall59, Primitive7) not explained. Without short steps 4 of the 13 are as wrong (Hgo1_2, Hgo1_29, Hgo1_58, Hst5_3): the hit start.
RUBBER TRACE 2 (rubdiv.py, gripms.py, handlog.py; runs l43r2lg, l43r2tr): not a hand-over (none in these hits). CAUSE: RowsOf rebuilds each contact's two sideways axes from the normal every step
  (LhSolve Basis: another reference axis once |n.x| passes 0.9). VerletStep keeps the start stretch as two numbers in the START's axes (f0.xs) and uses them with the END's axes: harmless while the
  axes turn smoothly, wrong direction at the switch: the grip stretch jumps in one step. [meas] single steps with an unbooked energy change over 1 uJ at |n.x| 0.900 +- 0.0006: 13 in gorp0, 10 in
  gorp1; Hgo0_63 (17.3 deg), Hgo1_55, Hgo0_38, Hgo1_58 have one at the ms they part from the reference. Hgo4_27, 4_58, 4_20 (gorp4) not traced: same sudden signature, normals near 0.9 [inf].
  Older than SEPC (in anyhit's code since lead 42). Fix (lead): RowsOf turns the contact's own axes with the normal (smallest rotation) and picks axes only for a new contact.
  RING1 correction: the check had 2 of ~790,000 pushes just over 1e-5 (1.6e-5), plane kinds.
User: 'rings should be rings', why reverted?; fix the frame; a simplicity / complexity check before going further (added: RoundCostDesign 8.3, to-do Now). Lead's fix: frame.patch on ring1.patch (start values
  carry their axes, SF::Tf; turned by ContactList::Turn), VPXBench_frame.exe building.
RINGS HISTORY [log lead37, git]: not reverted: built 12-16 (ringtorus -> ringtidy.patch on 967fe05cb), tested, user said commit; held because the branch had moved that day (flipper lead's change to the same
  files), user: 'merge not now', then bands were to be built on it and all merged once; never merged. The branch reads a rubber as segments + joints: 587ca975f (12-11). So every session on the branch sees
  segments. An exact torus is also worked out at load (ceb4bd2a0, 12-05) and only printed.
FRAME FIX RESULT (VPXBench_frame.exe 85a7df79, frame.patch; l43fr, full bench; build 7 min): exit direction over 2 deg of 748: 13 -> 5, today 3; mean 0.21 -> 0.12, today 0.15. Rubber 9 -> 2, wall 2 -> 1
  (Wall006 8.9 -> 0.1 was this too), ramp 1, playfield 1. Of the 5, three are as wrong with the hit start alone (Hgo1_29, Hst5_3 [also today], Hgo1_2); from the short steps: Hst1_11 JewelRamp 3.7,
  Hgo0_31 sw19 2.1. Push check 2 over of 789251 (1.6e-5), as before. Gains over 1 uJ 45 of 8263, largest now 0.17 mJ (was 5.2, top glass gone too). Large unbooked losses remain (Primitive7 2.96 mJ).
  Plan 8.3 step (1) check: accuracy close (5 vs 3), energy not passed (45 small gains). wt-bench-2 restored.
SIMPLICITY CHECK started: docs/unified-physics/SimplicityCheck.md (draft). Ablation, full bench, frame exe, exit direction moved over 2 deg / bad hits against l43rfe0 (all on: 5): soft_cut 0: 5 / 10;
  soft_sink 0: 1 / 6; mesh_curves 0: 4 / 9; rim_cells 0: 0 / 5; rolling_resistance 0: 0 / 5; twist 0: byte-equal to rim_cells 0 on gorp0 = the key does nothing in this contact law (not a test).
  Also seen: 7450 contacts born already pressed at a step's end, their squash energies summed 5.2 mJ, largest 3.5 mJ: a candidate for the energy gains left [inf].
SOFT_SINK in play (user: more data; pl.sh, firstdiff.py, who.py; today's engine, 60 single balls 1 s each, on vs off; play/): Gorgar 1 ball touched, Monster Bash 32, Jive Time 44 of 60. The very large
  changes on Jive Time's phys_posts (0.8-1.2 m/s) are today's solver FAILING with the rule on (energystep), not the rule's push: see the counts this command printed. Multi-ball plays unusable (butterfly).
  Clean first changes (no rescue step, not placed touching): 67 balls: median 0.00007 (Jive) / 0.00036 m/s (Monster Bash); over 1 % of the ball's speed 5, over 5 % none, largest 0.14 m/s (3.5 %,
  Primitive102). energystep balls on Jive: rule on 5 (P17 P31 P36 P40 P51), off 2 (P36 P59). NOT measured: a ball at rest in a cup (drive_cup gave identical balls on / off, no stats file: not a test).
User 12-23: soft_sink LEFT OUT of the core, on the cup-settling condition (SimplicityCheck 4). Next piece: soft_cut, same play test (plays c*: soft_sink 0, soft_cut 1 / 0).
  soft_cut in play (soft_sink 0 in both; c* runs): clean first changes 49 / 48 / 47 of 60 (Gorgar / Monster Bash / Jive), over 1 % 5 / 14 / 11, over 5 % 0 / 4 / 0, largest 10 % (P13). Lead: keep.
User 12-23: soft_cut KEPT. Next: piece 3, contacts tracked through merging and splitting.
  Contact changes in play (l* runs, play/cl_*.csv, today's engine, 60 single balls each): steps with a contact G 81246 / M 79748 / J 64272; onto the next face (kept + near) 68 / 696 / 137; merges +
  splits 0 / 4 / 4; steps with 2+ contacts on one object 7 / 724 / 56. Proposal in SimplicityCheck row 3: one continues, the rest let go. Effect not measured (needs a prototype switch).
ONE-GRIP RULE (onegrip.patch, VPXBench_onegrip.exe 0259ce6e, VPX_TEMP_ONEGRIP=1; og.sh): bench og0 vs og1 (soft_sink 0 in both): 0 of 748 over 2 deg, max 0.0; 40 / 39 merges + splits; gains 47 / 45 hits.
  Play, today's engine: single balls 180: 8 changed (Monster Bash 4, Jive 4), first change <= 0.0004 m/s, <= 1.5 mm apart at the end of the second; slow rolls (0.05-0.3 m/s start) 180: 0 changed, but 0
  merges / splits happened there, so they do not test it. Lead: take it.
User 12-23: the simpler grip rule goes into the core. Next: piece 4, curves recognised in drawn meshes (mesh_curves), same play test (m* runs, soft_sink 0).
  mesh_curves 0 in play (m* vs c*1): Gorgar 0, Jive 0, Monster Bash 15 clean first changes (11 over 1 %, max 4 %, 0.064 m/s). Shapes found at load: Gorgar 89 cylinders 211 cones, 233 ms; Monster Bash 32 / 14,
  48 ms; Jive 2 / 7, 19 ms. Lead: keep, at load only.
User 12-23: mesh_curves KEPT, load only. Next: piece 6, rim_cells: a ball seated in a hole.
CUP CHECK (gcup.sh, settle.py; Gorgar's physical kicker cup sw15, its own ini, today's engine, 3 drops 1.5 s): soft_sink 1 / 0: same rest place (x 69.788 y 780.756 z 5.2510) in all 3; still at 250 / 234,
  419 / 444, 314 / 347 ms; 0 halvings, 0 failures; the rule acted (34,094 solves, 3 dents). One-grip: byte-equal to shared-out (so no merge happened there: not a test of it). rim_cells 0: byte-equal
  (no rim in the cup). Stress KickerHole001 (seat.sh, 3 drops): rim_cells 1 / 0: same rest, still at 403 / 398, 1218 / 1211, 392 / 410 ms; soft_sink not acting there. drive_seat's S3, S4 did not move:
  parked by the kicker (void). NOT tested: a ball sitting ON a hole's edge all round (the case rim_cells was made for, ContactIdentityDesign 2).
RIM TEST (user: 'Run that test'; piece 6): ball seated on a hole smaller than itself: Gorgar + 2 cuts in a private ini (RimA r 10 mm, RimB r 5 mm), 14 shots x 800 ms: sit, spin about vertical 40 rad/s,
  rock 25 rad/s, pushes 0.06-0.30 m/s; today's engine (VPXBench_sq), rim_cells 1 / 0, and 10 us steps with 1 / 0 (rimSq1, rimSq0, rimSqR, rimSqR0; rimtab.py). Outcome (stays / rolls out) the same in all 14.
  Normal steps: halvings 385 (split) vs 1561 (one point), rounds 90500 vs 219346: the split's gain is the SOLVER's, which short steps do not have. Both damp the rocking much faster than the 10 us run
  (a step-length error of today's engine). holes.vpx is no use here: an implicit flat floor 0.27 mm under the holes. VOID runs: rimOn/rimOff/rimRef on holes.vpx.
  FAULT in the prototype: VPXBench_onegrip crashes with a ball seated on a rim even with every prototype switch off (FeaturePressed, contactsurfacehost.cpp:1108, write to null: ring1's Hit::sp path [inf]);
  to fix before the prototype sees a seated ball.
User 12-23: rim_cells LEFT OUT. Left in SimplicityCheck: 7 rolling resistance in a hit, 8 twist, 9 step cuts, 10 rubber layer law, damping, held radius.
Committed on the user's word, not pushed: 04c118582. Hand-over: context 79 % of 1M (measured).
Pushed: fork/unified-physics f42555d0a..04c118582 (user's word; checked on GitHub).
