# Unified physics to-do

Open items only, one line each (300 characters at most), numbers kept. Finished = deleted; git history is the archive.
No progress notes, results or time stamps here: those go in the lead log, runs/<date>-lead/log.md.
History before 2026-11-07: docs/unified-physics/archive/ (three old to-do files).
A hook refuses an edit that breaks these limits (.claude/hooks/check_todo.py).

## Goals (shared engine; what must be finished, in order; changes only with the user)
G1. One shared path: the old-law switches deleted (10.13).
G2. Energy by construction: energy enters only through drives; EnergyStep removed once no state needs it.
G3. No stock in converted objects (stock_routes.md).
G4. Contact system runs once per 1 ms cycle, not per stock sub-interval.

## Now
Core (1.55): EngineDesign 8 approved; pieces 1 (law) and 2 (surfaces) committed ceb4bd2a0; hit/step patches there off until decided.
Core next: ring out of hold. Later: rest friction at 1 ms (F4). Reads (ReadsDesign): all built; open: timing (no gain seen in play).
Turn table test 4 (1.43, GapTurnDesign): gap_turn + ball_guess_kept committed ea1b1a7a4 (contact 888 -> 459 us/cycle). Faults (user 12-08: none allowed): pair form 9452ba05a, magnet reach 8dc701891; open 1.68 (Newton at the friction kink). runs/2026-12-08-lead/log.md.
Static surfaces (1.64, HeldReadDesign AGREED 12-13): P1a b320f1cc4; rubbers + wires on the one path (key tube_shared_read): 330716671 and the builds 2-3 commit. Next: delete the old tube / wire reads (user OK), then P1b-P1d, P2. runs/2026-12-13-lead29/log.md.
Jet bumpers (section 4): ring overhaul (4.2) waits on the user. runs/2026-12-07-skirt-lead/log.md.
Step halvings (1.42, 1.50): averaged push (push_average, bca6c9925) cleared stress v2 76690 and 249784 (tested on 2df841ee4, not on 6988fb3e1). Cost not run. Rest: 1.50 below. runs/2026-11-23-lead19/log.md.
Drop targets: branch drop-axis (wt-drop-axis, not merged). PAUSED (user 11-22): hits 15-30x over 30 us. To be rewritten on the shared path to ModelStandards; drop-axis code not reused (user 11-22). DropTargetDesign 6 STATUS.
N7. Stress v2 bench: ball travel energy +2 % at 57 ms; spin not counted. Check total energy in the saved run (no new run).
N8. Test driver must refuse a ball placed inside any object, unless the file declares the overlap (rule 10b: then judged on recovery, no energy gained).
N12. Physical kicker hole sizes (user 2026-11-17, 'extend at some point'): today fixed at the Sys7 18.93 mm; another size needs a cup that follows it. Paper first.
N10. Performance tests: not built; review TestMatrixDesign with the user when building them. Includes the stress table driver clock after start-up and the 144 Hz frame budget. Any safety-net trip (e.g. the cord's hold and let-go) fails the run.

## 1. Contact system (tasks)
62. Turning term in the shared Jacobian (user 12-07; hinge wires done; disc rim lacks it at every depth, even pressed: openF2.md): flipper bat, gates/spinners, disc, sling plate (unconfirmed) lack it; the jet bumper has it (skirt, ring, centre body: 57eb128e0).
39. Stress v2 cost over rule 5: worst 7-cycle window 5.97 ms focused (limit 3 ms), worst cycle 1.86 ms, test driver taken out (skirt-lead log, cost read; 2026-12-07). Cause not traced.
13. Moving script/animated primitives: details from the user.
27. Shared stop piece (runs/2026-11-22-stops/design.md): (a) done d408b70ac; (b) on branch stops-wip (ad9578d64), not merged: fix the released-row search first (s4_results 5-6). Then (c) = 1.52 (user 11-22).
61. Never use a ball's rounded VPX position (user 12-06): reach tests read posStart (float m_pos: Regather part 1, GatherNonMesh, EngageImpl, CullPrepare); use the exact owned centre.
63. local_hit and hit_law_end without zero points (user 12-07: keep both): each ends a hit while the rubber is still pressed in; model the rubber's recovery after a hit so the leftover stores no energy. Off and warned until then (ReadsDesign 1).
60. BodyAxis stops (gates, spinners, disc): bounce or stay uses a force from the last step's speed change over its length (bodypart.h:387), so it depends on step size; gap stops fixed 11-22. Paper only. With 27.
32. Env switches that change behaviour (rule: diagnostics only): VPX_PREVENT, VPX_VISCOELASTIC. Remove each or make it an ini key.
31. After G1: check every converted part (flipper, gates, spinners, bumper, disc, rubbers, cord) against the ModelStandards definition of done (top of the file).
30. part_guess_accel (default off): design evaluation for all moving parts, then a test plan if kept. After the shared-engine items, unless one of them needs it.
42. Step halvings: recheck the 11-15 repro: slow ball rocking on a slope below the flippers, 1,269 halvings (runs/2026-11-15-finder-P6b3/drive_burst.txt).
43. tables/turn table/turn table test 4 (user's worst-case table): unplayable (user 12-08). Contact halved (ea1b1a7a4); the magnet's ball-ball model ~210 us/cycle is left; whole loop 707 us per 1 ms on the test machine.
68. Turn table pile halving (9452ba05a exe, drive_tt4, engine t 6789): Newton crosses stick/slide on several contacts; halve-only line search stalls, exact slopes too (core F4). runs/2026-12-08-tt4/fric.md. Fault (user 12-08).
41. Magnet pull in the energy reach: iron-core cells bounded (8dc701891). Left (MagnetReachDesign limit): air core, circuit model and the ball-ball pair form keep the pull at the ball's place; no logged case; a bound needs a derivation first.
50. Mid-probe only (groupstep.h ~11130, ~10134): Newton block of moving parts (not jet, not 2+-peak meshes) and ball pairs; push direction of parts, pairs, wire terms; friction plane, flips at a corner tie (lead19/endslope; skirt-lead log).
67. Per-contact check never saw the rolling depth slope with B-lin at the rolling limit, or B-lin with several friction groups: find a case that has each and check it.
52. touch_predict (built 6988fb3e1, default 1: part stops and ball touches on one go-back): accept, then delete touch_predict 0 and the stop-search net.
54. Playfield and turntable damp the bounce by their own alpha law (contacthost.cpp LoadPlayfieldSettings, TurntableSettings); every other hard surface uses the viscoelastic law: use the shared one (user 2026-11-21). Needs a playfield restitution (see 9.7).
53. One 'on the stop' rule for the engine (design 1.52 Q7): 35 checks and 5+ nearness constants decide it today (runs/2026-11-21-onstop-read/onstop.md). Paper first.
64. Static surfaces (StaticSurfaceDesign 7): pieces 4-5 (curves) left; see Now.
72. P6 contact identity (StaticSurfaceDesign 11.2, step 3b): a ball crossing the join of two author shapes (cup cones) splits its friction in two and loses load (0.22 of 0.72 N, runs/2026-12-09-author-curves/cupgroup.md). Check 3b keeps one contact there. No link patch (user 12-10).
71. Rubber band round a post (cordfixed.h PostShape::Probe ~1052) gives no depth Hessian or normal turning (nh 0): band rows miss up to 2.7 % of their slope (runs/2026-12-09-author-curves/jacdiag.md). Fix: exact torus slopes via NormalSlope; gate: per-contact check on a band.
69. Author mesh reduction and fold rounding (StaticSurfaceDesign 12.3, 12.5 P2-P3; agreed designs): PARKED by the user 12-09 (modifying meshes too risky).
66. Contact radius accuracy (runs/2026-12-07-static-paper 5-7): EffectiveRadius lacks Hertz's elliptic factor (7-14 % soft); KappaEff (bumper, cap, rod, autoplunger) not Hertz (+36-150 %); radius held across an edge; gate plate edge eases to R near its face vs its 0.325 mm rounding (user 12-13).
58. Rolling resistance on every hard surface (user 12-05): only the playfield has the 0.003 floor (contacthost.h:44).
55. Cost of a ball: 21 us/cycle on the bench (stock 2.5), ~90 in play; the step breakdown (step-inventory) predates the massless skirt and touch_predict: re-measure on the head. Bounce: one impulse at touch. Evaluations per object per cycle up to 598 (Hgo2_19, time3).
83. Rubber hit step size (user 12-13): unneeded rubber entries gone (HeldReadDesign Q3) made steps longer; bench: Hgo2_66 1.06 -> 1.27 mm, Hgo1_16 0.12 -> 0.19 mm. If hits need finer steps, the step rule's hit limit gives them (runs/2026-12-13-lead29/bench23.md).

## 2. Flippers
1. Rubber separation at the end stop: details from the user.
2. End stops as impact law.
3. Coil winding coupling.
4. Ball control after a flipper hit (later).
5. Binding that limits top speed: details from the user.
6. Shaft torque in the bushing: details from the user.
7. Solenoids for every era: coil data from the user.
9. Rest angle -79 vs -70 deg, crank 25.4 vs 22.2 mm: user to say.
11. Two balls on a raised bat; table close with balls on a bat (check).
12. Real Gorgar flip data: which clock is time zero for the 0.675 ms first movement (fits put the first 0.1 deg at 6-7 ms); coil delay and rise time are fitted against it.
13. Flipper inertia computed per flipper from its parts (bat from length, base and tip radius; crank, plunger, link), each mass a setting; methods in PartData section 1. Replaces the fixed i_bat and i_crank; then recheck the empty stroke.

## 3. Bands and slings
2. One Switch event instead of SwitchClosed/Opened.
3. SlingTrigger to the jet bumper Solenoid form (check).
9. Bands closed (user 12-06): delete band_path 0 and the old band law (Touch::top, cordfixed.h:199-212 and what only it uses).
11. Cord spans on the one shared contact path (user 12-13): a span has no fixed surface (wrap law through the balls); needs a plan. Kept out of the held-read build (HeldReadDesign 3).
10. Band post and plate-tube contacts: Jacobian errors up to 0.11 (Rubber1/Rubber3 post 0, Rubber1 plate tube; Gorgar d_ring, runs/2026-12-07-skirt-lead/fix2b). Objects inferred: put the shape's name in the dump first.

## 4. Jet bumpers (JetBumperDesign.txt; lead log runs/2026-12-07-skirt-lead/log.md)
2. Ring performance overhaul (user 12-07), likely the worst-performing part: worst Gorgar cycle = BottomJet ring kick on its contact clock; ring kick ~45 % of struck-cycle steps (runs/2026-11-23-struck-skirt). Read-in: runs/2026-12-07-skirt-lead/ring_cost_read.md.
3. Ring geometry (user 12-02): measured OD 62.23, ID 46.99, rise 7.87 mm (45.9 deg; PartData 3); the code has mesh values 63.5 / 45 / 7.7 (39.8 deg, contactbumper.h:44-46). Set the measured values.
4. Ring stops (user 11-23): pinned dead or bounce? Today elasticity 0.4 rest / 0.3 coil stop, code defaults, not measured (contactbumper.h:55). Kept on the bounce rule (touch-predict 3.2d rule 1) until investigated.

## 5. Gates and spinners
1. Cases not covered: gate_hold, gap_back, overlap, spinner switches on a table, two-way and plate gates.
2. Cost over 30 us.
5. Redraw to match the real parts.
7. Plate gates: bottom edge at or above the ball's centre at rest, the wire-gate rule (user 2026-11-19). Today 20 mm from a 31.75 mm pivot puts it 1.1 mm below at the 15 deg rest: a back hit lifts the ball over Gorgar Ramp2 (runs/2026-11-19-laptop-lead/gate).
8. Ball-gate restitution comes from the stock Elasticity (Gorgar 1.1 gives damping 0, no loss in the contact); needs a physical steel-on-steel value (user 2026-11-19).
10. Plate pressed at its edge: the hinge read gives Hw 0 (a face's level form), so the slope there differs from the unpressed side's edge Hessian (runs/2026-12-11-cup-cost/openF1.md 2; user 12-12).
9. Gate flex shared by all its contacts (user 12-11): the bend (kb) is a per-contact series spring, so a ball on two wires flexes the gate per wire: 1 N, kb 977 N/m: old union terms 512 um, bars and joints 588, real ~1023 (runs/2026-12-11-cup-cost/wireplan.md 5).

## 6. Magnets (rules: ModelStandards section 8)
2. Energy by construction for magnets (goal G2): pair force not energy exact; iron-core and plug cases unchecked.
7. Long rod core, moving magnets.

## 7. Turntable
1. Constant-speed AC motor option.

## 8. Testing
1. Accuracy bench: add speed error (arrival timing). 24 bounce step faults, all under 1 mm, parked by the user (judge_RA3).
15. Accuracy bench at zero faults (user 12-09): by the accepted 11-10 rule 153 of 748 hits (head 156; 11-10: 71), 99 on rubbers. The 1 us vs 0.5 us reference gap grew 370x since 11-10 (median 9e-7 -> 3.5e-4): find why.
5. MCP server (later).
14. Play faults the tests missed (user 12-08, older than today's commits): 'found inside playfield' warnings, a kicker (hole not cut) not working, turntable stalls, energy steps. Build a regression set that plays every part kind on the user's tables; later.
11. Accuracy bench for moving parts: real hits on flipper bats, jet bumpers, gates, spinners, wire switches and sling plates, judged by impulse against the 1 us reference as the static bench is (today's 750 hits are static surfaces only).

## 9. Still stock (ask before converting)
6. Playfield material values unverified: compare with the user's video of a ball rolling on a playfield.
7. Playfield bounce too high (user 2026-11-19): a falling ball rebounds at 0.77-0.98 of its fall speed at 0.28-0.56 m/s (Gorgar, runs/2026-11-19-laptop-lead/gate run_F1, t 3559-3871). No measured value in PartData; find where the restitution comes from.

## 10. Branch and housekeeping (release path 3, 5, 10: see ReleasePlan.txt)
3. unified = 0 against a plain upstream build; plunger fix.
5. Stock-file hooks to separate.
6. Editor changes to replace the ini files (panels, settings saved in the .vpx); unified off per table for release.
7. Old keys in 14 inis.
10. Review ReleasePlan with the user, then PR to the official repo after 3-5.
13. Old-law switches to delete once accepted (CLAUDE.md): roll_model / step_model 0 (stock's copies of converted parts are out of the path: balls fall through; load warns).

## 11. Switches and triggers
1. Light-part contact cost (limit 30 us): wire switch 54-181 us, Button 271 us (runs/2026-11-10-rollover/S1); drop target 3 m/s ~180 us, its pinch ring is physical (runs/2026-11-19-drop-rattle). Midpoint solver follows the ball-on-part clock: needs another solver class. Parked to N10.

## 12. Kickers (when kickers are extended)
1. Physical cup settles too slowly (user's play): find the missing damping, maybe the switch blade. Resting cost 102 us per cycle is the contact system's (runs/2026-11-12-lead).

## 13. Ramps (converted: floor and side walls as a hard surface, ramphardsurface.cpp)
1. Performance: cost with a ball rolling and resting on a ramp never measured; measure against rule 5 (worst cycle, worst 7-cycle window).
2. Wire ramps as wires (enhancement, not a priority; user 2026-11-17): today a flat floor with walls, as stock; the ball should ride on the rods, a tube contact along each wire.
3. Holes in ramps: refused with a notice (user 2026-11-17). Physics cuts in ramps left unexplained stray edges (mesh holes P2); a curved ramp's drawing needs per-face clipping.

## 14. Plungers (PlungerDesign.txt; steps 1-3 built)
1. Launch cost FAILS H9: rod worst cycle 305 us vs 30 us, 17 steps/cycle on the tip's stiffness clock (e1-why); auto fork 147 us, 24 steps. Same root as 11.1. User 2026-11-18: does not hold up the model.
2. LimitBOS / LimitEOS: which end each means, and re-firing on the rod's bounces (10-16 per launch); no table in tables/ uses them. Left as built (BOS rest, EOS full pull); user 2026-11-18: later.
3. Release rule (2k MERGED) passes the user's regression set on one board (PinOne). Other boards, a weaker cabinet spring and other players' moves untested: add their recordings to runs/2026-11-18-regression when available.
4. The same 2 mm key launch gives 0.513-0.580 m/s between bench runs (e2d, e2f, e2g); INFERRED driver start offset, unproven. Understand before any release design.
5. Extension (user 2026-11-18, later): design 2h, a cabinet plunger on an auto-plunger table acts as the Launch Ball button (pull-and-release or a press past rest).
6. Auto plunger not rechecked with a clean ball: the tip head, a lower energy (0.64 J), the fork drawing on screen (a3c-clean ran the fork at 1 J only).
7. Plunger button lost control once (user 2026-11-19): Enter went down/up every 308 ms (tables/logs 183700). VPX drops OS repeats and acts on changes only: source outside VPX (runs/2026-11-19-laptop-lead/plunger_input.md). Rod log lines capped at 40 per load (plunger.cpp:163).
8. Other tables, auto plunger, mechanical input (moved from 9.4: the plunger is converted).

## 15. Stand-up targets
1. Face stop (user 12-10): the face is weightless (invM 0), so the energy stop never fires; only the quick check ends it. Skirt has a small weight and stops fine. runs/2026-12-09-lead28/stop.md.
2. Slide column slope wrong (found 12-11, before and after ec570e9f6): 27 of 104 part-coordinate columns off central differences by over 1e-3 of their row; worst 4.6x at a two-piece contact (sw32, 6342 ms). runs/2026-12-11-cup-cost/jac_hA3.txt.