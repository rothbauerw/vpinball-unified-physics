# Gap turning term in the step rule (lead 26, 2026-12-08; all sections agreed)

STATUS (2026-12-08): pieces 1 (gap_turn) and 2 (ball_guess_kept) built and committed. Gate (runs/2026-12-08-tt4: timing3.md, gate.md, gate2.md, banddiag.md):
turn table test 4 contact 888 -> 459 us per cycle (0.517 of the head; accepted by the user), pile within 0.03 mm / 0.001 m/s of a 10 us reference at 10 s;
750-hit bench equal to the head (worst 0.785 mm, 0 over 1 mm); Gorgar multiball cost equal (227 us mean); stress v2: a band_path 'no path' at a plate corner,
an existing band fault the changed path reached (banddiag.md), to-do 3. The pile's halvings (2226) and energy steps (221) are unchanged and are faults: to-do.

Origin: to-do 1.43 (turn table test 4 unplayable). Facts: runs/2026-12-08-tt4 (compare1.md, profile1.md, rule7_read.md); lead log runs/2026-12-08-lead/log.md.

## 1. The problem (measured) (AGREED by the user 2026-12-08)
- Turn table test 4, bench, head 9f7e2682c: 6 balls (a ring of 5 round a centre ball) ride the turntable T1 at 324 rpm over magnet M1. Ring balls move at
  0.88-0.98 m/s; the pile turns as one body.
- Cost, steady state (driver t 9-19 s): contact system 878 us per 1 ms cycle, magnets ~210 us; the whole loop ~1.1 ms per 1 ms of table time on the test machine.
  6.3 group steps per cycle, 4.7 Newton rounds per step, ~31 us per round.
- 99.2 % of steps are set by rule 7 (a steady contact's normal clock), always a ball-ball pair of the pile (B3-B4 66 %). On those rows the overlap is
  0.04 um (median), the closing speed ~2e-5 m/s, and h is ~196 us; 17,764 rows sit at 123.3 us (section 2, last point).
- The 11-23 build is the same within 4 % (compare1.md): this is not a recent regression; the table was at its limit already.

## 2. The cause (read in code, groupstep.h ChooseStep, `one()`, 6236-6286) (AGREED by the user 2026-12-08)
- A steady contact's step (step model 1) is hm = sqrt(12 epsRest / A) / omR, A = sqrt((dDot/omR)^2 + (aN/omR^2)^2): the swing amplitude of the contact's
  normal mode, driven by aN, the gap's acceleration. swing_cap gives the longest step (1 ms) when 2A <= epsRest (0.1 um).
- The code takes aN = aRel . n, the relative acceleration of the two centres along the normal, from the net forces (gravity, fields, contact springs).
  The same value decides 'steady' (|aN| <= vSteady omNow, line 6255).
- The law (kinematics of a distance): for centres a distance s = |cA - cB| apart, n = (cA - cB)/s, relative velocity vr with tangential part vt,
      s'' = aRel . n + |vt|^2 / s.
  The second term is the turning of the line between the centres. The code leaves it out.
- Rigid rotation at w: aRel = -w^2 (cA - cB), so aRel . n = -w^2 s = -31.3 m/s2 at 325 rpm, s = 26.98 mm; |vt| = w s = 0.92 m/s, |vt|^2/s = +31.3:
  s'' = 0. The overlap does not accelerate. The code reads 31.15 m/s2 (log-implied; 324.4 rpm), a 'swing' of 2A = 0.62 um, and steps at ~196 us.
- With the term: A ~ |dDot|/omR = 2e-5 / 9.5e3 = 2e-9 m, 2A = 4e-9 m < 0.1 um: no limit from this contact. The next limit is the turning rule (rule 4,
  2 deg of turn per step): 0.0349 x 26.98 mm / 0.92 m/s = 1.02 ms, so 1 step per cycle.
- Separate, not changed here: the 123.3 us rows are the base clock omegaHRest / omN with omN taken at the reach-depth floor (0.703 um, vFloor 0.01 m/s);
  step model 1 replaces it with hm whenever the contact is steady, so the fix covers them once aN is right (INFERRED: to confirm in the run).

## 3. Design (AGREED by the user 2026-12-08)
- One term, in the one place the step rule reads a contact's normal acceleration: aN = aRel . n + |vt|^2 / curvDist when curvDist > 0, else aRel . n.
  curvDist is the existing per-contact turning distance (groupstep.h 383: 'the ball turns round a centre this far away'): the centre distance D for a
  ball pair (8626), the post / ring / cord / autoplunger radii set by those parts (bumpergroup.h 334, 1098; cordfixed.h 1069, 3125; autoplunger.h 168).
  So the same law serves every convex contact, not only pairs: one shared rule, no turntable case.
- Used for both the steady test (6255) and step model 1's amplitude (6278-6281). vt is the tangential part of vr already computed for the turning rule (6484).
- Setting: [Contact] gap_turn = 1 (default 1 while tested; 0 = today's step rule unchanged), beside step_swing_cap in the same struct and loader, logged.
- No new state, no allocation; a dot product and a divide per steady contact per ChooseStep.
- Energy: the step rule chooses h only; the midpoint step keeps a mode's energy at any h (GroupStepDesign 6). No energy can enter through this term.

## 4. Standard cases on paper (numbers) (AGREED by the user 2026-12-08)
- Ball rolling on the flat playfield: curvDist 0, term 0: unchanged.
- Resting pile, balls side by side moving together in a straight line: vt 0: unchanged.
- This pile turning with the disc: s'' 0 (section 2): steps 6.3 -> ~1 per cycle expected.
- Ball sliding round the outside of a post at 0.5 m/s (post radius 5 mm, curvDist 18.5 mm): a contact can only push outward, so nothing supplies the
  13.5 m/s2 inward: s'' = +13.5 m/s2, the ball leaves the post. Today's rule reads aRel . n ~ 0 (gravity is in the plane); with the term the step is shorter.
  A convex contact is held while turning only when another force pulls inward (here the magnet).
- Grazing pass, two free balls at 1 m/s, little push: aRel . n ~ 0, |vt|^2/s = 37 m/s2: the gap opens at 37 m/s2. Today's rule reads ~0 and may take a long
  step through the opening; with the term, |aN| is larger and the step SHORTER. The term works both ways.
- A hit (closing speed over vSteady 0.02 m/s): not steady, the unsteady clock applies: unchanged.

## 5. What it breaks (DevelopmentRules 7) (AGREED by the user 2026-12-08)
- Concave contacts (ball circling inside a hole wall, a ring's inner face, along a groove's curve): the wall's push IS the centripetal force there, so today's
  rule reads it as swing and steps short, the same fault; the term is -|vt|^2/rho, but curvDist is 0 for them, so this piece does not fix them. Not taken
  further (user 2026-12-08): the term only sets the step length, such contacts are short-lived, so the gain is small; the general form (the depth's Hessian,
  PeakHessian) costs a 3x3 build per contact per step choice. Limit written here, no to-do item.
- A pile at 1 ms steps: rounds per step may rise (long-step paper: up to 18 rounds, runs/2026-11-23-long-step); P6 F4 (grip vibrating at 1 ms, halvings) is open.
  Net cost is measured, not assumed: steps x rounds x us per round.
- Accuracy at 1 ms for a turning pile: checked against a short fixed step reference (section 6).
- Magnet cost (~210 us/cycle) untouched: a separate item.
- Restart, second play, many balls: no state added; nothing to clear.

## 6. Gate (each a number, pass or fail) (AGREED by the user 2026-12-08)
- Turn table test 4 bench, drive runs/2026-12-08-tt4/drive_tt4.txt, gap_turn 1 vs 0: steps per cycle, rounds per step, us per cycle, halvings, energy steps.
  Pass: contact us per cycle falls by at least half; no new halvings or energy steps.
- Same drive against a fixed short step reference (1 us if the bench allows it in the cap, else 10 us): ball positions at 5, 10, 20 s.
- Accuracy bench (750 real hits): no change expected (hits are not steady).
- Stress v2 set and one load of Gorgar: no failed steps, depth warnings, stuck balls; cost.
- Snapshot self-test 0 differences.
- Result of piece 1 (gt1, runs/2026-12-08-tt4/gt1.md, MEASURED): steps per cycle 6.34 -> 1.84, contact 911 -> 782 us per cycle (-14 %): FAILS the first gate line.
  The cost moved into rounds: a 1 ms step of the pile takes 18-19 Newton rounds (gt2.md). Piece 2 below.

## 7. Piece 2: the ball keeps its first guess (AGREED by the user 2026-12-08)
- Measured (gt2.md, TEMP trace, 5 steps): every 1 ms pile step starts with all 9 touching pairs 15.1-15.5 um open; ~13 of 18 rounds find the contact set again
  (cut moves with pairs open, the all-at-once closure and its line search, friction stick-zone cuts); 5 rounds are quadratic convergence.
  15.5 um = 1/2 w^2 r h^2 (w 33.9 rad/s, r 27.0 mm, h 1 ms): the turn left out of the guess.
- Cause (read in code; audit runs/2026-12-08-tt4/wipe_audit.md): the first guess is (v + aLast h/2) h (groupstep.h ~12531); aLast / alphaLast, each ball's
  acceleration over its last step (written at accept, ~13433), live in the group's buffers, which BeginUse wipes (~2749, 2770); the group is formed for every island
  every cycle (contactsystem.cpp 3275). So each cycle's first step guesses a straight line, gravity not in it. It is the only ball- or contact-owned value thrown
  away each cycle and kept nowhere else (contact state, kept reads and law inputs are carried and saved). A part already keeps its own (BodyState::aLast,
  bodypart.h:114, 'kept across cycles', in its KeepState).
- Design: the acceleration and spin acceleration are the ball's, so the ball keeps them in its owned state (HitBall::m_own, contactsystem.cpp ~532, to-do 1.51:
  exact position, velocity and spin kept between cycles), beside its velocity and spin; written where the group writes
  aLast today, read into the first guess. The group copies nothing in (KeepDesign K5 decision 3): it reads the ball's value. KeepDesign section 6 (line ~293,
  'aLast in the group, as today') changes to this. A retry inside a step (halving) already restores it from the step's own attempt save (groupstep.h ~12241).
  The whole-state snapshot (SaveStart) exists only for the self-test (user 12-06, KeepDesign 2.6): the physics is not shaped by it; if the self-test then
  differs, the test is fixed, not the model.
- Kept like the velocity (user 2026-12-08): a placement clears none of the ball's motion values (OwnLoad replaces only a value written outside the engine),
  so the acceleration is not cleared either. A new ball (first load) has none: zero, the straight-line guess as today. A stale guess costs a few rounds once.
- Setting: [Contact] ball_guess_kept = 1 (default 1 while tested; 0 = today's wipe, bit for bit).
- Physics: a start guess only; the solved step is the same to the solve's tolerance; no energy can enter. Results differ from today only at that tolerance.
- What it breaks (rule 7): a guess from a hit's last step carried into the next cycle can start far off (the code takes it from the force of the move taken, not
  (v1 - v0)/h, for this reason, ~13434: a stop search gave 5.7e12 m/s2); the solve recovers as it does inside a cycle today. A ball placed or given a new
  velocity between cycles keeps its old acceleration as a guess: the same recovery.
- Gate: turn table test 4 with pieces 1 + 2: rounds per step, contact us per cycle (pass: at most half of 911 us), halvings, energy steps; then the section 6
  tests (the accuracy bench, stress, one Gorgar load).
