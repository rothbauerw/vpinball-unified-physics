# HitCostDesign: fewer law evaluations per hit point (lead 20, 2026-12-04). SUPERSEDED by HitDesign.md (2026-12-04): build 1 (M17, M18) found the engine
# step's own floor; the hit is to be solved as its own small problem instead. Kept as the record of what was tried.

Evidence: paper models runs/2026-12-03-heldgrip (reportA6, A7, T4) and runs/2026-12-04-hitcost (codemap.md, formA2x.py, formD.py, out_*.txt).
Measured numbers: Measurements.txt, cited by ID (Mn).
Law terms checked against finite differences of the paper model (heldgrip round 1-2): (M20).

## 1. What changes and what it buys
The engine steps a hit as points (hit_event, design 3.11; hit_points 10, points per event (M14)), each a full Newton solve, law evaluations
per point (M15). Three changes, each behind its own [Contact] key, on while tested:
- E1 law-separation end: the hit ends at the end of the point where the law's normal force is 0 while opening (not at depth 0).
- E2 squash-first start: each point's Newton starts from the normal depth solved alone (a scalar solve), where the normal row does not depend on the rest.
- E3 one-round accept: after the first full Newton round, accept the point if (a) the moved state's energy did not rise by more than 1 uJ and (b) every
  contact's grip/slide state implied by the moved state equals the one the round used; else one more round (today's stop).
Paper, engine form, 12 shots (1 and 3 m/s; 30, 60 deg; top, none, back), full evaluations per hit at 6 / 8 / 10 points, today's form, E1, E1+E2,
E1+E2+E3: (M23).
Accuracy: E1, E2, E3 change spin only at the level of (M24) against today's converged answer (worst-shot path error unchanged, M24).
Energy: never rises in a step (M24). Failures 0.
Engine size (INFERRED from M16, M15, M23): a point's evaluations are most of its time inside Step; cutting evaluations per point to E3's paper count saves ~4-5 us
per point, ~40-50 %.

## 2. E1 law-separation end
Today (codemap item 3): a hit's member ends when its depth reaches 0 or the lasting test passes (EvJudge, groupstep.h ~2435-2444). The law clamps the normal
force N = max(0, fe + fd) (~7664) and sets kn = 0 when fe + fd <= 0 (~6406, ~8521). Near the end of a fast hit, the KK damping fd (opening, negative) cancels
the Hertz force fe while the ball is still overlapped (paper T4, M21). From there the law's force is 0 and stays 0 until depth 0: with
no force the opening speed holds and fe / |fd| ~ 4/3 Es d / (gam a vn) only falls as d falls (derived, T4 point 4; the 0.1 us reference shows no force after it).
Two faults follow: (a) a point that straddles the clamp is two-valued for Newton (T4: a 2-cycle across max(0, .), M21); (b) a step that crosses depth 0 takes
the discrete-gradient force (U(d0) - U(d1)) / (d0 - d1) with U = 0 below 0, a push from Hertz energy the law has already lost to damping (INFERRED for the engine).
Change: at a point's end, a member whose law force is 0 while opening ends the hit (EvJudge), and the contact goes OPEN: no force until it closes again; its
stored Hertz energy U(d) at that instant is booked as the law's loss (damping), so the book stays exact and energy never rises.
The forceless tail (M22) is not stepped: the ball flies on (user 12-04: too fast to matter). Re-closing inside it (only a pinch can turn the
ball back that fast) takes the one-line rule: depth counted from where it went open, so no energy enters and no ball passes through. Not analysed further.
Paper: T4 (form a4 + fix): 12/12 converge at every N, spin unchanged, fewer evaluations per hit; engine form A vs A0 (M23): same.
## 3. E2 squash-first start (which contacts; parts with mass and levers)
Today (codemap item 4): a point's Newton starts from the last step's accelerations carried on (groupstep.h ~9778); full evaluations per point on paper (M23).
The normal row needs only depth (fe, fd from d0, d1; ~7620-7664); the tangential law takes N as input (~7929), not the reverse.
Change: before the full Newton, each pressed contact's normal equation is solved alone for its end depth (the same discrete-gradient normal row, the
tangential state held at the point's start), a scalar Newton costing no full evaluation; its result is the full Newton's start guess. It is a start guess
only: the full Newton still converges to today's answer, so a poor guess costs rounds, never accuracy.
Where the scalar is exact (the normal does not depend on anything else): a ball on a static surface (walls, posts, playfield, ramps). Not exact: a part with
mass or a lever (flipper, bumper ring, sling arm: the part's coordinate sets the depth and friction torque drives it), a ball pressed by two contacts at once
(the other contact's force moves it), ball-ball (both balls' motion). There the scalar extends to the few normal unknowns involved (the part's coordinate,
the second ball) with the rest held: still a start guess.
Paper (wall, 12 shots): full evaluations per hit E1 -> E1+E2 at 6 / 8 / 10 points and the scalar iterations per hit (M23), accuracy identical (M24).
Parts (runs/2026-12-04-hitcost/formP2.py, the engine's rubber bat law, ring damper, exact discrete gradient; FD check M26): flipper (resting and swinging bat)
and bumper ring (ball at rest and rolling, two contacts on one ball), 18 cases x 6/8/10 points: full evaluations per point today -> E2 (M26);
E2's start not exact on some points (M26), still converging to today's answer. Ball-ball: not paper-checked (E3 stays off for it).
Cost to measure in the build: E2 adds normal-only law evaluations per point (M27; cheaper than a full one; not timed).
## 4. E3 one-round accept and the grip/slide check
Today: a point stops when the last Newton correction carries under 1 uJ (NewtonEnergyLeft, groupstep.h ~10166), so the last round only confirms.
Change: after the first full round, accept the point if both hold for the moved state, else continue as today:
(a) energy: the group's energy (Energy(), ~2172: kinetic, gravity, each pressed contact's stored energy, parts) at the moved state, net of drive work over
    the point, did not rise by more than 1 uJ (Requirements A 8). Energy() reads the committed state today: the moved state is applied for the check only.
(b) grip/slide: for every pressed contact, the grip force the moved state implies, |k(d1) xi1 + ct vt1| (stretch and slip at the point's middle, k and ct
    reused from the first evaluation), against mu N1 (N1 from the moved state's normal row): grip if under, slide if over, and that equals the mode the round
    used. About 6 multiply-adds per contact, no law evaluation.
Why (b): the wrong answer after one round where grip and slide change inside a point still LOSES energy, so (a) cannot see it (paper C, M25).
Paper: wall (formD.py) 0 misses, final spin = converged (M24), evaluations per point and second rounds (M23); parts (formP2.py)
0 misses in 54 runs, largest difference and evaluations per point (M26). Energy never rose. Failures 0.
Scope: every contact except ball-ball (not on paper); a point with a ball-ball contact runs to today's stop.
## 5. Tests (paper file per term, bench: 750-hit bench on the rebuilt index, cost pairs, book run, Gorgar load)
Build: one build on the bench tree (wt-bench, with newton_energy_lim_uj 1). Keys [Contact] hit_law_end (E1), squash_first (E2), one_round_accept (E3),
each on by default while tested; each key described beside it in the code. Counters per run: full and normal-only evaluations per event point, second
rounds and why (energy or grip/slide), points per event.
Baseline = the same exe with all three keys 0 (nothing else differs). Runs (9 of the default 10):
1. Gorgar load once (CLAUDE.md 4): failed steps, depth warnings, stuck balls, cost.
2. 750-hit bench, baseline and all on, judged with the rebuilt index on both sides: largest consequence and count over 1 mm.
3. Book run (multiball), baseline and all on: largest energy rise per step, steps over 1 uJ, net energy over the run.
4. Cost pairs (multiball and moving parts, hit_event 1), baseline and all on: evaluations per event point, us per point and per cycle (mean, worst
   window). Timed with the STEP_RULE and after-step diagnostic rows off (their cost per step in bench runs: M16).
Pass: 0 failed steps, 0 stuck balls, halvings and energy steps no more than baseline, no step gains over 1 uJ; bench count over 1 mm 0 and its largest
consequence within the paper's (spin differences at 1e-2 rad/s); full evaluations per event point down at least 40 % (paper: M23, M26).
On a fail: each key alone against baseline (3 more runs, needs the user's OK) to find which.
