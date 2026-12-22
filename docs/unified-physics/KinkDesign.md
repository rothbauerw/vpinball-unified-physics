# Kink design: how the step's solve crosses the law's kinks (stick/slide first) (lead 27, 2026-12-09; DRAFT for review section by section)

Origin: to-do 1.68 (user 2026-12-09: "the slipping/sticking issue comes up often; we need a more graceful solution for this kind of kink in the
solver"). Facts: runs/2026-12-08-tt4/fric.md; runs/2026-12-09-lead/log.md (09:30); runs/2026-11-08-lead/slip_reversal_design.md. All sections AGREED 2026-12-09.

## 1. The problem (measured) (AGREED by the user 2026-12-09)
- The step's solve is Newton on the law's residual (EngineDesign 2.13). The law has kinks: a contact's friction switches between its stick spring
  (force kS x stretch, below mu N) and sliding (force mu N along the slip, no slope along it); the normal force clamps at zero as a contact opens;
  rolling and twist have limits of the same kind. Newton's linear model holds only on one side of each kink.
- Turn table test 4, engine t 6789 (fric.md, MEASURED): a 6-ball pile on the turntable while it spins up; contacts flip stick <-> slide between
  rounds (B0-B4, B0-B2, the disc under B2, B4, B5); the line search halves the move up to 30 times, only 2^-12 .. 2^-16 of it passes, and the
  cycle repeats (period 31 rounds) until the step is halved (766 -> 383 us, then 4 rounds). Newton with the difference Jacobian cycles the same
  way: the slopes are not the cause; the kink is.
- It is not slow damping of a resting contact (runs/2026-12-09-lead/log.md 09:30, MEASURED from saved balls.csv): the pile slipped for real at
  3767 (the disc speeding up; up to 61 mm/s at the ball contacts), was re-gripping when the step failed (19 ms later), and the 10 us reference
  shows the same slips and settles at the same pace (within about 2x). So the backward-Euler step of P6 F5 does not target it (and it lags a
  rolling ball by half a step: an error the user does not accept).
- The same kink has failed steps before: the Drain kicker 2-cycle (2026-11-09, slip reversing every round across a stick zone 15x narrower than
  the move), the band halving of the same kind, the ring at rest at 1 ms (P6 F4). Each got its own patch or stayed open.

## 2. Requirements (AGREED by the user 2026-12-09; copied to Requirements.txt M)
K1. A step whose root exists is solved at its length: no halving because a move crossed a kink of the law. (AGREED 2026-12-09)
K2. The law's forces are unchanged (grip spring, Coulomb limit, rolling and twist limits, normal clamp), except the slip force, which opposes the
    slip itself. Grip never exceeds mu N, except a contact held on grip after a back-crossing in the same step (4-v2 c): trimmed at the step's
    end and counted. (AGREED 2026-12-09; v2 wording restored after gs8)
K3. One rule (the edge stop, at most one switch per contact per step, the first guess included) for every limit kink of the law: grip / slip,
    rolling and twist limits, on every contact kind and part; no special case per source. A contact opening or closing stays with touch prediction
    and the law's own separation. (AGREED 2026-12-09; v2 wording restored after gs8)
K4. Each contact starts a step in the mode it ended the last one in (a new contact: from the law at the step's start); inside the step its mode
    changes only where its force reaches its bend, as the law says, at most once. (AGREED 2026-12-09; v2 wording restored after gs8)
K5. Energy by construction: grip is a spring (makes none), slip opposes the step's own slip (only removes); at grip -> slip the stretch above
    mu N is released as a loss. The energy book and its 1 uJ step check unchanged. (AGREED 2026-12-09)
K6. Cost: rounds per step no higher than today on Gorgar, stress and turn table test 4, fewer halvings; the edge test once per contact per
    round (a formula that exists); measured by work counts against today's build. (AGREED 2026-12-09; v2 wording restored after gs8)

## 3. Today (read in code, groupstep.h at 9f7e2682c) (AGREED by the user 2026-12-09)
- Each Eval decides each contact's side from its trial force at the current point (stick if |trial| <= mu N, else slide: force r x trial,
  r = mu N / |trial|, slope r C (Pt - f f^T), zero along the slip) (~11420-11470).
- Line search (~12965-13030): a move that does not cut the residual norm (speeds) by 1e-4 is taken back and retried at 1, 1/2, 1/4 ...
  up to 30 times; 12 rounds with no progress or 60 rounds end the attempt and the step halves (Settings noProgressRounds, maxRounds).
- stick_zone_trial (11-09): before the full move, tries the middle of each sliding contact's stick zone along the move (a quadratic in s).
  It covers slide -> stick only, one friction group only (!multiF), and none of the other kinks.

## 4. Design: CURRENT = 4-v2 below (the edge stop inside the step) with its first-guess cut anchored at the exact start values (user 2026-12-09
## after gs8, runs/2026-12-09-kink/review.md). v3 (events in time) is REPLACED: a held slip whose slip stops inside the step has no answer, and its
## stop could not be predicted at table scale (gs8: 43.6k halvings). Kept below as the record of why.
4-built (lead 28, 2026-12-10; user OK; runs/2026-12-09-lead28/log.md). What is committed: 4-v2 ([Contact] friction_edge, gs5) on 30d39e6bf, with the first-guess
cut NOT built (gs6, gs9 failed) and three changes:
- Record slimmed to the mode the last accepted step ended in (set + slip): gs4's end slip, applied force, mean slip and step were written at every Eval and never read.
- Round 1's switch ([Contact] edge_guess_switch): a grip group over mu N at the first guess (sw 0, not held) is switched to slip inside round 1's Eval, not by
  a Newton solve, discarded probes and a second Eval at the same point (98-99 % of grip -> slip switches are there). Later rounds keep 4-v2's s* = 0 switch: their
  Eval also judges the previous move, so a switch there would mix two laws (gs5s stopped). Turn table: same balls.csv, Evals -5.9 %.
- The quick check deleted in b4b0fff07, RESTORED next commit (user 2026-12-10): on Gorgar's 1 us reference replay (VPX_GROUP_HFIX=1) a sliding wire-switch
  contact never meets the energy stop, and the quick check was its only exit: halvings 402 -> 275,856 without it (runs/2026-12-09-author-curves/slow.md,
  runs/2026-12-09-lead28/eng/result_bisect.md). Why the energy stop fails there is open.
Grip first at the guess (keep grip through round 1, gs5g) was dropped: a third of the gap closed, total cost up, a halving back. The per-contact check's slip
mismatches (ball pairs, a ball sliding on a curved surface) are today's shared normal-row term (runs/2026-12-08-tt4/fric.md 3c), also with friction_edge 0;
exact slopes change rounds by under 0.1 % (jac2): left as is (user 2026-12-08, 2026-12-10).
4-v3. Grip / slip changes as events in time, on the shared go-back (2026-12-09, from the user's question after gs6; agreed, then REPLACED after gs8)
Why (MEASURED, runs/2026-12-09-kink): v1 (mode held per step, 4-old) left grip over mu N for a step, one-sided: the turn table pile ran 60 % ahead of the
10 us reference and flew apart (gs4). v2 (edge stop inside Newton, 4-v2 below) fixed the physics (0 halvings, 0 energy made, the pile on the reference's
orbit, gs5 / gs6) but cost +44-58 % on the turn table (7 rounds per step against 5.65): its cuts inside Newton were round trips from the first guess
(ediag), and anchoring the guess's bend failed (gs6). The engine already finds events in time from a solved step's own path and ends the step there:
stops, ball touches and soft springs (touch_predict 3.8, runs/2026-11-22-touch-predict/design.md: solve, detect, go back; 99 % single go-backs).
a. Inside a step each friction group's mode is held (as v1): no bend inside a solve, Newton converges on smooth equations. Grip: today's grip spring
   and damper. Slip: mu N against the step's mean slip, the stretch never raised (agreed after gs3; gs4-gs6: energy made 0).
b. After the solve, per friction group, its distance to its bend, from the solved step's start and end values and rates (the stop check's form):
   grip: g = mu N - |Ft| (the grip force against the cone); slip: g = the slip along its own direction (ut . u^). g's curve over the step
   (brief gs7, lead: a quadratic through g's start, middle and end values, the middle from the step's own mean values; the solve gives no
   force rates, so not the stops' Hermite cubic of values and rates):
   - no root and no dip below 0 (3.8d): an ordinary end;
   - a root inside the step: go back, re-solve to end at the first root (aimed short by d, as stops are), and the group changes mode at the next
     step's start (the law at the bend: grip reaching mu N slips; a slip reaching zero grips). Several groups: the earliest root.
c. A held slip whose slip would reverse inside the step has no solution to check after (4-old h, gs2): its end is PREDICTED before the step from
   the start state, as ball touches are (pieces 1-2): with its record's slip u0 and rate a (gs4's record), the time to zero |u0| / |a . u^| when
   slowing; the step is limited to end there, and the go-back corrects a miss. A failed solve still halves (counted, rule 8).
   g is the SAME quantity at all three points (AGREED 2026-12-09 after build gs7, whose brief left the dampers out at the start and end but not in
   the middle: a gap that never shrinks with h, every go-back dipped again, 3.5 M give-ups): grip, the full instantaneous grip force (spring and
   damper, k xi + ct u) against mu x the full instantaneous normal force (elastic and damping); the middle the step's own mean values of the same.
d. Starting mode (AGREED 2026-12-09 after gs7): a contact not at its bend at the step's start: the record's mode. A contact AT its bend at the
   start (|g0| within event_tol: every contact right after an event): Coulomb's static test: the force the rest of the system pushes along the
   contact, F_o = FtEnd + M a_slip from the record (M the contact's effective mass, gs3's W^-1), against mu N0: above -> slip (in F_o's direction),
   at or below -> grip; so the contact moves away from its bend. A new contact (no record, no load yet): the force to stop its slip within the
   step, M u0 / h, against mu x the normal force at the depth it reaches over the step: above -> slip, else grip (a landing ball with almost no slip
   grips; one arriving at 0.5 m/s slides). A wrong choice (the check finds the root at the very start): the step is solved once more in the other
   mode, one extra solve as a go-back, counted. gs5's 'no load and nonzero slip -> slip' is dropped (gs7: a landing ball with a tiny slip, no answer).
e. Near the bend at a step's start (within d): an 'on the limit' rule is needed so a contact held at its limit (a ball on the speeding-up disc)
   does not make an event every step: OPEN, to be set from data (the same question as to-do 1.53, one 'on the stop' rule).
f. Cost: per real grip / slip change one wasted solve and one re-solve (stops: 99 % single go-backs). No cuts inside Newton, no first-guess issue.
g. Kept from v2's builds: the record and its plumbing, the slip force, the counters. Deleted (dropped ideas): the edge stop in the line search,
   the guess cut, the per-step mode test.

4-v2. (CURRENT again 2026-12-09 after gs8; replaced by v3 earlier the same day) The edge stop inside the step, with the energy-safe slip:
Why rewritten (MEASURED, runs/2026-12-09-kink result_gs4.md, result_gov.md; lead orbit check in runs/2026-12-09-lead/log.md): holding grip or slip
for a whole step (4-old below) left grip over mu N for a step wherever something drives a contact at its limit. The error is one-sided (grip is
never under the cap, only over it), so it accumulates: on turn table test 4 the pile orbited 0.75 m/s at driver 4 s against 0.47 (10 us
reference and today's engine agree), and was thrown off the disc by 4.5 s. Grip steps over mu N: 9.8 % of ball-pair grip steps, 18.8 % of the
pairs' friction impulse; disc 2.5 % / 1.8 %. Capping grip inside the step is the bend itself (the slope break Newton crosses). The user chose to
try the edge stop (user 2026-12-09: 'not 100 % settled, but try it and see if it proves out').
a. Why Newton fails today: the friction force has a bend at mu N. The force is continuous there; its slope is not (below: the grip spring's
   stiffness; at the cap: nothing along the slip). Newton's straight-line move drawn on one side lands on the other, the next lands back: the
   flip, then the halvings.
b. The edge stop: before a round's move is taken, each friction contact's own linear model along the move gives the fraction s of the move where
   it reaches its bend: grip -> slip where its grip force reaches mu N (|a + s C dut| = mu (N0 + s dN), the quadratic stick_zone_trial already
   forms); slip -> grip where its mean slip reaches zero (the slip force's own end, 4d). The move is cut just past the first such s; that contact
   changes mode by the law there, and the next round's Newton works on the new side with that side's exact slopes. No step is redone.
   The first guess is a move too (AMENDED and AGREED 2026-12-09 after build gs5 and diagnosis ediag): the jump from the step's start (zero move,
   where every contact is in its recorded mode and within its cone) to the solver's first guess is cut back to the first bend along it, with no
   switch; from there the edge stop works as for any move. Why: in gs5 99 % of grip -> slip switches were at the first guess at a zero-length move
   (trial p50 1.72 mu N from guess error x a stiff grip spring), 84 % of them came back to grip inside the cone (p50 0.54 mu N): all of the extra
   rounds (runs/2026-12-09-kink/result_ediag.md).
   How the guess's bend is found (FIXED 2026-12-09 after gs6, which extended the guess's tangent back and under-read N at the start: 287k groups
   seemed over the cone at the start and got no cut): from the solver's own values at BOTH ends of the jump. The start end is the COAST POINT
   (CORRECTED and AGREED 2026-12-09 after gs9's pre-build check: the solver's unknowns are each ball's move and its spin change, so the zero move
   keeps every ball's spin without moving it: a rolling ball there slips at its full speed; 'zero move = zero slip' was the lead's error, and
   it likely broke gs6 too): every body carries on at its start speed and spin (ball move v0 h, spin change 0, parts at their start rates).
   There the mean slip is the start slip u0, so f_c = k0 xs + C0 u0 (C0 = k0 h / 2 + ct(k0)) and N_c the step's own mean forms with the depth
   after coasting (fe the chord of F over d0..d_c, fd = cD (d_c - d0) / h, d_c = d0 + the start depth rate x h), computed from start values
   (no extra Eval; exact on flat contacts, approximate on curved ones; user 2026-12-09, option b). The other end: the guess's Eval (fg, Ng = fe + fd).
   The jump coast -> guess is only the last step's accelerations. The force vector and N linear between the two ends; the bend where
   |f_c + s (fg - f_c)| = mu (N_c + s (Ng - N_c)) (the stick-zone quadratic); the starting point becomes x_c + s* (guess - x_c).
   A slip group whose slip reaches zero on the jump switches to grip there (left in slip at zero slip its force is singular: gs6's new class).
c. One switch per contact per step (user's concern 2026-12-09: flipping at the bend, tiny moves): a contact that would cross back in the same
   step stays on grip for the rest of the step (grip always has an answer) and is trimmed to mu N at the step's end (a loss). A crossing back
   happens only where the answer sits at the bend, so the excess is near zero (counted: switches per step, back-crossings held, excess at the trim).
   Edge stops per step are at most the number of friction contacts.
d. Starting mode of each contact at a step: from its record of the last accepted step (gs2-gs4's record: the mode it ended in); a contact with no
   record, from the law at the step's start state (no load and a nonzero slip: slip). The edge stop corrects it inside the step.
e. The slip force (AGREED 2026-12-09 after gs3, unchanged): mu N straight against the step's mean slip; the stretch never raised, only lowered to
   the cap (a loss). Measured in gs4: energy made 0 in every run, Gorgar's book within +0.64 uJ.
f. Grip: today's grip spring and damper, never over mu N except the held back-crossing of c (trimmed at the step's end).
g. Rolling and twist limits: the same edge stop (piece 2). Contact opening and closing: as today (touch prediction, the law's own separation).
h. Acceptance unchanged: the exact residual. The line search's halving stays only as a net, counted (rule 8).
i. Behind [Contact] friction_edge (default 1 while tested; 0 = today). grip_slip_step's per-step hold and its mode test are a dropped idea and
   are deleted (DevelopmentRules 6); kept from gs4: the record, the slip force, the counters. Once accepted: the per-round grip / slip test and
   stick_zone_trial deleted.

4-old. (DROPPED 2026-12-09: kept here as the record of why) Grip or slip held for the whole step:
b. The rule: each contact's mode, grip or slip, is chosen once at the step's start from the forces and held for the whole step. With no mode
   changing inside the step the equations are smooth and Newton converges. The next step chooses again.
c. The choice is Coulomb's: grip if the force needed to grip for this step is at or below mu N, else slip (REVISED 2026-12-09 after two builds;
   AGREED by the user 2026-12-09, with the hold term). Every contact, new ones too; no special case.
   - Needed force = the force the law's own grip (spring kS and damper ct) would carry over this step, the contact taken alone from the step's start
     state (AGREED 2026-12-09 after build gs3, replacing a rigid 'force to stop the slip', which said slip where the law's spring is still loading:
     ball pair sliding 208 mm/s in a 9 us step, spring at 0.0001 mu N). In the code's terms (Ft the friction term, force on ball a -Ft; M = W^-1):
     ut = (2 M / h + C)^-1 (2 M u0 / h - kS xi0 + F_o), Ft_grip = kS xi0 + C ut, C = kS h / 2 + ct, with F_o the force pushing along the contact
     (a slope, the disc's drive, other balls) from the last accepted step: F_o = FtEnd + M a_slip, a_slip = (uEnd - utMean) / (hPrev / 2); none: 0.
     Slip if |Ft_grip| > mu N at the step's start. Stiff spring: Ft_grip -> 2 M u0 / h + F_o (the midpoint step's own rigid answer).
   - u0: the contact point's slip velocity at the step's start. m_eff: the contact point's effective mass from both bodies' masses and inertias
     (a ball on a fixed surface m / 3.5 exactly; two balls m / 7; a moving part's mass and inertia enter).
   - Why the whole step, not half (user 2026-12-09): half a step is only where a slip answer stops existing; the whole step is Coulomb's own
     test (stopping the slip needs at most mu N), and between the two grip is right.
   History: build gs1 took the grip spring's trial force at the solver's first guess (guess error x a stiff spring, ~1 mm/s reads ~1 N against
   mu N ~0.16 N: rolling balls held on slip, stalled); build gs2 took the last step's slip trend and 'new contact: grip' (a 0.2 mm/s rolling slip
   held on slip with no answer, figures/held_slip_no_answer.svg; a light touch slipping 0.5 m/s held on grip at 1e11 x mu N). runs/2026-12-09-kink.
   Scale: on the turntable disc, mu 0.6, friction can change a contact's slip by about 21 mm/s per 1 ms step (3.5 mu g h: it changes the spin
   too); Gorgar's playfield, mu 0.1, 3.4 mm/s; the pile's measured slips while re-gripping are 0.02-0.8 mm/s.
d. Inside the step: grip = the grip spring and its damper, not capped: its force may pass mu N during this step (trimming it there is the
   corner itself; the trim happens at the step's end, e; user 2026-12-09). Once the contact opens there is no force, as today.
   Slip (AGREED 2026-12-09 after build gs3): the friction force is mu N straight against the step's mean slip (Coulomb: kinetic friction opposes the
   slip velocity), and while slipping the grip spring's stretch is never raised, only lowered to the cap (booked as a loss). Its work is -mu N x the
   slip distance: a loss whatever the mode choice was; a wrong choice can cost a halving, never energy. Why: today's slip formula scales the spring's
   trial force up to mu N; held on slip with the spring offering less, that stretched the spring further than the motion did (a slider running
   backward): energy from nowhere, up to 0.97 J in one step, balls thrown off the turntable (runs/2026-12-09-kink/result_gs3.md).
   In steady sliding the two directions agree; they differ only while the slip changes. Slip = mu N (N solved with the
   step) against the step's own mean slip: its work is -mu N times the slip distance, so it never adds energy; it has an answer because the force
   that chose slip exceeds mu N (one contact: shown; several pressing on each other: open, h).
e. Next step: a grip contact whose end force passed mu N slips; the stretch above the cap is released as a loss by today's patch rule (energy only
   falls; ModelStandards 6: the re-seat at the limit without the damper's share). A slipping contact whose needed grip force is back under mu N grips.
f. Rolling and twist limits: the same per-step choice from their own forces.
g. Contact opening and closing are not held per step: a contact held closed through its opening would pull (ModelStandards 6, 'a contact could
   pull'). They stay with touch prediction and the law's own separation, as today.
h. A counter only, no rule now (user 2026-12-09): a held slip has no answer if the pushes on the ball change so much inside the step that its slip
   would reverse there (the driving force falls below mu N and turns the slip within the step: rare). Counted and shown (rule 8); looked at if seen.
   Not chosen: the slip's direction fixed at the step's start (always an answer, but a reversed slip would then be pushed along: up to ~5 uJ on
   the disc, 0.47 N friction over 1 ms on the ball's contact mass m / 3.5, INFERRED, over the 1 uJ step check).
i. Accuracy given up: only in a step where a contact changes mode, at most one step late; grip can hold over mu N, or a slip run on, for that step.
   Judged on the ball's large-scale behaviour against the 1 us reference (section 6), not step by step (user 2026-12-09).
j. Behind [Contact] grip_slip_step (default 1 while tested; 0 = today unchanged). Deleted once accepted (DevelopmentRules 6): the per-round grip /
   slip test in Eval, stick_zone_trial and its setting; noProgressRounds re-judged.
k. K2, K3, K4 re-reviewed against this section and reworded (agreed 2026-12-09). (4-old ends here.)

## 4-cut. The cut rounds on the turn table (lead 28, 2026-12-10; DRAFT for review)
What happens (MEASURED, runs/2026-12-09-lead28/map3.md, head 04e78910c, driver 4.5 s): the centre ball B0 grips all five ring balls, creeping at
~0.002 mm/s. The first guess puts 0.15-0.5 mm/s of slip on those contacts (the ring balls' acceleration carried one step while their orbit turns it,
pairguess.md), over mu N, so round 1 switches them to slip. Round 1's move drives each slip back through zero at s* = 0.0001-0.0045 of the move.
EdgeStops cuts at the first and switches that one group only (to held grip); the next round does the next. 124 of 300 rounds in 31 steps were these
cut rounds, each moving almost nothing; every one of the 124 switches ended the step in grip (a round trip). This is the turn table's extra cost
over the old path (+21 % evaluations per cycle without the curve re-solves, eng/result_cost.md).
Options:
A. Switch every crossing group at the cut, not only the first. Each other group switches before its own bend (at s1 < s_i), with its slip not yet
   zero: not the law's switch point, and the spread of s_i is unbounded in general. One round per cut instead of one per group.
B. A switch made at the first guess is tentative: if round 1's own move drives that group's slip through zero, the group goes back to grip
   (sw cleared, not held) and the move is not cut for it. The guess is not a solved state, so a switch judged there and reversed by the first
   Newton move is the guess's error, not a bend in the answer. Cost: none per round; removes every cut round in the traced window (all 124 were
   this case). A real slip (its slip keeps its direction over round 1's move) keeps its switch, and later crossings are cut as today.
C. Keep grip until the solve converges, then test mu N (rejected by the user 2026-12-10: treats the symptom).
D. A better guess for an orbiting ball (turn the carried acceleration with the path): dropped by the user 2026-12-10 (paper/turnguess.md: halves
   the error but a slow angled wall hit's guess gets 22x worse).
Lead's recommendation: B, measured against the head on the turn table, Gorgar, stress and the 1 us reference replay.

## 5. Alternatives considered (AGREED by the user 2026-12-09)
- Smooth friction (a tanh or a regularised slip curve): the ball creeps where it should stick; a curve patch, against DevelopmentRules 2. Rejected.
- Backward Euler for resting contacts (P6 F5): damps faster but lags a rolling ball by half a step; does not target this fault (section 1). Rejected.
- Resting contact as a constraint with an exact active set (P6 F6, F7): no Newton at all for held contacts, but a different law at rest and a
  pivoting solver still to design (enumeration 4^n points; projected Gauss-Seidel leaked). Stays parked.
- Smaller steps (today's halving): the fault being removed.
- Kink-aware line search (the lead's first draft): each round's move stops at the first contact's corner, the side switched there, exact per
  step; more machinery and a flip-back case still open. Replaced by 4 (user 2026-12-09).
- Mode held per step with the step redone when a mode proves wrong: not chosen; the user's concern: a redo repeats the step as a halving does,
  possibly several times. Kept as an option if the measured per-step error (K2) proves too large.

## 6. How it is checked (AGREED by the user 2026-12-09) (CLAUDE.md 4: the law's forces are unchanged and the method's derivation is plain, so no paper model; coded in the engine behind the setting, judged on saved cases)
- Per-contact check (VPX_GROUP_JAC_MODE) on grip and slip rows: each side's slopes against central differences (the dump's filter prints only
  entries over 10 % of the larger: say so when judging; gs4 R2).
- Turn table pile against the 10 us reference: orbit radius and speed of the outer balls every 100 ms (lead's orbit.py, runs/2026-12-09-lead);
  all six balls on the disc. Counters: edge stops per step, back-crossings held, grip excess impulse.
- Large-scale behaviour against the 1 us reference: a ball sliding into rolling (the slide's length and end speed), a ball at rest on a slope,
  the turn table pile (positions and slips after each slip burst).
- Saved cases at their failing steps: turn table test 4 t 6789 (pf2 exe, drive_tt4), the Drain kicker 2-cycle (Gorgar 5958-6034), the ring
  halving (holes table, if it still halves on the head): halvings 0 and rounds per step, against today and against the 10 us reference's path.
- Whole drives: Gorgar MB, stress v2, turn table test 4: halvings, energy steps, failed steps, rounds per step against today (K6); snapshot test 0.
- Stress set (rule 10): a ball sliding to stick on a slope, two balls pressed while the disc spins up, a grazing slide, at 1 ms and halved steps.
- DevelopmentRules 3 and CLAUDE.md 4: the 750-hit accuracy bench (hits slide and grip inside the contact) and one load of Gorgar (failed steps,
  stuck balls, cost).

## 7. What it breaks (DevelopmentRules 7; INFERRED until measured) (REVISED for v3 2026-12-09; AGREED by the user 2026-12-09)
- Many contacts reaching their bends in one step (a pile): the earliest root ends the step; the others are checked again on the shorter step;
  a chain of short steps is possible: counted (go-backs per grip / slip change, as for stops: more than 2 is a finding), judged by K6.
- A contact held at its limit (a driven disc): an event every step unless the 'on the limit' rule (4e) holds it: OPEN, set from the turn table data.
- The Hermite cubic of g from start and end values and rates misses a crossing that comes and goes inside the step faster than the cubic
  describes (the stops' known limit, 3.8g): the next step's start check sees the mode wrong; counted (a grip starting over mu N).
- A held slip whose stop the prediction misses (4c): no solution; the step halves (counted, rule 8).
- Several friction groups on one contact: each group its own g and its own event.
- A step shortened for another reason (a stop, a touch): its own check after its solve, the same rule.
- Hits (short steps, up to 6 m/s): the same check; the 750-hit bench judges it.
- Restart, a second play, the snapshot: the record (mode, end slip, applied force) is kept state, saved, restored and hashed as gs2-gs4 do
  (snapshot test 0 in gs2-gs4). Setting 0 gives today's path unchanged.
- Parts' own kinks (stops, hinge limits) are not in scope: they end steps by the stop search (2.19). Ring contacts' per-span friction (the
  other lead's work, StaticSurfaceDesign 10) uses the same friction law, so it is covered once that lands.
- Cost: one check per contact per step after the solve, one wasted solve per real change; measured (K6).
