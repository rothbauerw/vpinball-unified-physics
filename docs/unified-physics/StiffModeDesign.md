# Stiff mode design: the step's treatment of a stiff contact mode on any step long against its period (core item F4) (lead 28, 2026-12-09; DRAFT for review section by section)

Origin: to-do 1.68 (KinkDesign.md): the edge stop inside the solve (build gs5) passes the physics but costs too much; the user chose on 2026-12-09
to take core item F4 next as a design question. Facts: runs/2026-12-05-p6/F4.md, F5.md; runs/2026-12-09-kink (result_ediag.md, result_gs9.md);
runs/2026-12-09-lead28/log.md.

## 1. The problem (AGREED by the user 2026-12-09)
- The step is the implicit midpoint (EngineDesign 8.5): the forces are taken at the step's middle, and the end velocity is v1 = 2 vm - v0.
  For a stiff contact mode (a gripping contact's shear spring; a pressed contact's normal spring) whose period is much shorter than the step,
  the midpoint keeps the mode's size and flips its sign every step: per-step factor about -(1 - 4 zeta / (w h)), where w is the mode's
  frequency, zeta its damping ratio, h the step. The real contact damps the same mode within a few of its own periods.
  It is not a 1 ms problem (user 2026-12-09): it holds on any step with w h well over 2 (the midpoint turns the mode more than a quarter
  turn per step). For two pressed balls (estimate below) that is any step over about 80 us; the turn table's measured mean step is 0.44 ms.
  Only the hit clock's fine steps resolve the mode.
- Paper (MEASURED, runs/2026-12-05-p6/F4.md): a ball at rest in a V and on a ring at 1 ms: the slip velocity flips sign almost every step and
  decays 0.9944 per step (predicted 0.9946); the 1 us reference stops. The ring's real per-step factor is 0.001-0.35; the step's 0.989-0.995.
- Engine (MEASURED, gs5 on turn table test 4, engine 6003-9003, ediag1/edges.csv): the same contact switches grip -> slip at the step's first
  round in consecutive steps (7398 of 11500 switches one step after that contact's last one; 48 runs of 20+ steps in a row); 84 % come back to
  grip in the same step (mean slip at the crossing 0.0001 mm/s): the answer is grip, and the start slip reads over mu N only because it is the
  last step's flipped end slip. gs9 (the guess cut at the coast point): 3.3 contacts per step start over mu N on the turn table.
- Size (INFERRED, estimate, to be read from the engine): two steel balls pressed at about 1 N: shear stiffness about 6e6 N/m, effective mass
  m / 7: w about 2.4e4 rad/s, so w h about 10 at the turn table's mean step (0.44 ms) and 24 at 1 ms. A start slip of 0.3 mm/s times the
  grip's step stiffness (about 1400 N s/m) is about 0.4 N against mu N of 0.1-0.3 N: over the limit, as measured (p50 1.72 mu N).
- What it costs: grip -> slip -> grip round trips inside each step (gs5: 5.45 rounds per step against today's 4.27 in that window); on
  today's path, Newton flipping at the bend and halving (turn table t 6789); a resting ball that never settles (nm vibration, P6 F4).
- What it is not: the pile's real slips. The 10 us reference shows the same slip bursts and settles at the same pace (lead 27, 09:30 analysis).
- Tried before: backward Euler for lasting contacts at 1 ms (P6 F5): damps the mode, but a rolling ball lags by half a step (0.4 mm on a
  6.5 deg slope); the user rejected the lag as an introduced error (2026-12-09). A resting constraint with an exact active set (P6 F6, F7):
  parked (needs a pivoting solver).

## 2. Requirements (all AGREED by the user 2026-12-09; copied to Requirements.txt N)
Fits Requirements K8 (a long step does not resolve a contact's own vibration) and M (grip and slip in the solve).
S1. Settles like the real contact: a contact mode the step does not resolve dies out within a few steps, as on the 1 us reference; its slip and
    squash rate are never carried or flipped from step to step. Check: the paper's V and ring at rest (P6 F4) settle within about 20 steps,
    as backward Euler did (P6 F5: 20-24 steps), and the turn table's grip contacts no longer start a step over mu N (gs9's 'coast over' count).
    (AGREED by the user 2026-12-09)
S2. No lag: motion the step does resolve (flight, rolling, sliding, a part's swing, a slow push) keeps today's accuracy: the rolling case of
    P6 F5 as close to the 1 us reference as today's step (midpoint -0.0004 mm over 1 s; backward Euler +0.396 mm, a half-step lag, rejected).
    A lag grows with the step (half a step's travel); today's error falls about 4x per halved step: the check is that order, not a fixed bound.
    (AGREED by the user 2026-12-09: no lag; 0.001 mm too tight, today's step is the standard)
S3. Same law: the contact's forces are unchanged; only how the step treats a mode it does not resolve changes. No damping added to the law.
    (AGREED by the user 2026-12-09)
S4. Energy by construction: the change only removes energy, and only that of the unresolved mode, booked as the contact's own damping loss;
    the energy book and its 1 uJ check unchanged. (AGREED by the user 2026-12-09)
S5. One rule for every contact and part, on every step length; no threshold on the step against the mode, no case per source. Hits on the hit
    clock (the mode resolved) give today's result: the 750-hit accuracy bench unchanged. (AGREED by the user 2026-12-09)
S6. Cost: with the edge stop (KinkDesign 4-v2), rounds per step no higher than today on Gorgar, stress and turn table test 4 (M6).
    (AGREED by the user 2026-12-09) Sharpened by the user 2026-12-09 after the paper checks: the fix exists to cut cost; it must lower rounds
    per step against today, and machinery that adds cost with no measured benefit is not the right solution.

## 3. Today (read in code, groupstep.h at b66cc0e84; runs/2026-12-09-lead28/today_step.md; lead checked the lines marked *) (AGREED by the user 2026-12-09)
- Unknowns: each ball's move dc and spin change dw; each part coordinate's move dq. End rates: v1 = 2 dc / h - v0 (EndRate, 1127*), w1 = w0 + dw,
  rate1 = 2 dq / h - rate0 for parts (flipper and sling plate: midpoint on momentum, MeanInertia). Pure midpoint everywhere.
- Mean slip ut: from dc / h, the mean spin w0 + dw / 2 and the parts' dq / h, tangential part (10323-10328).
- Grip: stretch xi1 = xi0 + ut h; force Ft = kS (xi0 + xi1) / 2 + ct ut (10392-10394*). Over mu N: Ft scaled to mu N, xi1 from the same
  formula solved back, the difference booked as slip loss (10400-10411*).
- Normal: Hertz chord force (V(d1) - V(d0)) / (d1 - d0) along the Gonzalez gradient, plus damping cD (d1 - d0) / h; N = max(0, fe + fd)
  (10118-10124*, 13624).
- Carried to the next step: each contact's stretch xi (and rolling / twist angles, stiffnesses, patch memory). Nothing else: the start slip of the
  next step comes from the end rates above, so a grip whose mean slip is ~0 starts the next step with its last start slip reversed.
- Damping: only the law's own dampers (cD normal, ct grip); no numerical damping or blending setting anywhere in the step (none found).
- Energy book (at Accept): normal loss (N - fe) dd; grip damper ct ut.ut h; slip loss Ft . (xtr - xi1) (10123*, 10416, 10411*).

## 4. Which kind of step (direction C AGREED by the user 2026-12-09; which two-stage step: open; survey runs/2026-12-09-lead28/methods.md, S = read in a source, I = inferred)
- The limit (I, standard result, to be shown on paper): a step that keeps only positions and speeds and solves once (one stage) is second order
  only as the midpoint, whose fast-mode factor is -1. So S1 with S2 needs either a second stage inside the step or state carried between steps.
- A. Carried state (generalized-alpha and kin): one solve, tunable damping, but energy is not bounded on nonlinear problems and grows with
  contact (S: Erlicher 2002, Acary 2014): fails S4; carried accelerations also break on halved steps and snapshots. Rejected.
- B. Dissipation added to the midpoint's discrete gradient (Armero-Romero EDMC, Gebhardt-Romero-Rolfes 2019): one solve, energy decays by
  construction, but it damps the whole frequency range, 'no dissipation function only eliminates the high-frequency content' (S, GRR 4.2.3),
  and a flipped speed (same kinetic energy) is not seen by its speed form: fails S1 / S3. Rejected.
- C. Two stages, damping to 0 at high frequency, nothing carried (TR-BDF2 = Bathe's composite step; ED-alpha, Bottasso-Trainelli 2004):
  second order, one-step (halving and snapshots as today), the law unchanged. Costs two solves per step; energy decay proven for ED-alpha
  on nonlinear systems (S), only observed for Bathe's (S). Open: rounds per stage once the flips are gone (S6), and the stages written in
  the discrete-gradient form so the energy book closes (S4).
