# Slow touch: touch prediction for slow, opening and within-d approaches, so an untouched pair takes no step clock. ALL SECTIONS AGREED by the user 2026-12-10
Lead 28 brief_slowtouch, 2026-12-10 (Opus draft). Code read: wt-bench-3 at eb7ed22c7, src/physics/groupstep.h. Paper: runs/2026-12-09-lead28/paper/slowtouch_paper.py
(variants A-E as its 2nd argument; outputs slowtouch_paper_out_A..E.txt). Labels: MEASURED, READ (read in code), COMPUTED (paper), INFERRED. Every choice below is a PROPOSAL.

## 1. The problem (AGREED by the user 2026-12-10)
- MEASURED (turn table test 4, eng/result_steprule.md): NEW 50,962 group steps vs OLD 43,314 (+7,648). Rule 7 (steady clock omegaHRest) rose most, +8,236 steps; the rise is
  ball pairs on the ring NOT touching: 4-12 s 13,558 vs 7,839 rows, 12-20 s 9,228 vs 6,321. Their step is 123.3 us, a constant (2.4 / omN at the reach depth of vFloor 0.01 m/s).
- MEASURED (eng/steprule_new.csv, 23,940 rule-7 untouched pair rows): gap: largest tenth above 5.36 um, median 0.898 um, smallest tenth below 0.047 um; closing speed all <= 0 (opening or still), median -0.31 mm/s.
  The closing acceleration a is not logged.
- What the clock guards (rule7.md, COMPUTED): only the start of a slow (< 0.02 m/s) or within-d touch that the prediction rejects and the end check does not see. Energy is
  exact at any step (Gonzalez); one 1000 us step across such a touch ends up to 0.61 um off the 1 us reference, against epsRest 0.1 um (the phase error a steady contact may carry).
- So the clock costs ~8 steps per ms on a pair that is not touching, and (section 4 paper) does not even hold the touch start within epsRest in 2 of the paper's 26 cases.

## 2. Requirements (AGREED by the user 2026-12-10, S1-S5; what, not how; each with what it serves)
S1 (AGREED by the user 2026-12-10) Touch start error: at the first step end after a touch starts, the gap/depth is within epsRest ([Contact] eps_rest_um, today 0.1 um; S1 follows it) of the 1 us reference. Serves: correct physics, the same accuracy the
   steady contact already carries. Measured on paper as 'onset' (section 4).
S2 (AGREED by the user 2026-12-10; the 'on it' rule must still meet S1) No stuck ball, no Zeno chain: at most one predicted step per approach; a touch within d is 'on it' and never an event (keeps the user's 2026-11-23 decision); a touch that
   cannot arrive within the longest step sets no limit. Serves: a stuck ball is a no-go; T5 / T10 of the touch-prediction design.
S3 (AGREED by the user 2026-12-10) No energy: the rule only chooses h; no clamp, no snap, every kept state a solved step. Serves: energy only through drives.
S4 (AGREED by the user 2026-12-10, reworded) No storm of tiny steps for balls resting a fraction of a um apart or brushing in and out: no run of steps under the touch's own
   clock for one approach (S2 already allows one predicted step, which may be shorter). Paper: no step under 10 us in any gap case.
S5 (AGREED by the user 2026-12-10) One rule and one gap acceleration for every untouched item (fixed surface, part surface, ball pair, term), the same s'' the steady test uses. Serves: one shared path (T1).
Why today's rejections exist, and whether they are real limits:
- J5 'within d at the start, closing or receding' (READ 6845; added in 6988fb3e1, user 2026-11-23: a receding ball within d went back step after step, a 750 chunk hung). REAL:
  kept as 'not an event'. Only its fallback changes: today the gap clock (rule 7), proposed the 'on it' rule of 4.3.
- J7 'arrives slower than vSteady' (READ 6845; added in e51656540, piece 1; reason in touch-predict design.md 2.1c: "taken by the contact rules as a resting contact").
  NOT A REAL LIMIT: for an untouched item the contact rules give only the vFloor clock (no phase law, no swing cap: READ 6757 needs delta > 0), and the end check does not
  see it (READ 7099 loops over tpList only). It also contradicts design.md 2.1e (REVISED 11-23, user OK): an untouched item gets the prediction only, never the clock.

## 3. Today (AGREED by the user 2026-12-10; READ, groupstep.h at eb7ed22c7)
- 6667: turnAcc = |vt|^2 / curvDist (gapTurn, default on, 825; a pair's curvDist = the centre distance). Used by the steady test (6735) and the phase law (6762).
- 6713-6716: dE = max(delta, ReachDepth(max(dDot, vFloor))), omN at dE: for a gap and a slow pair, dE = 0.707 um, omN 19,458 rad/s (CSV), 2.4 / omN = 123.3 us.
- 6748-6753: an untouched item is steady when dDot <= vSteady (0.02 m/s): always when opening. 6757-6769: the phase law hm and swingCap only for delta > 0.
- 6828-6858 predict(): arrives = va^2 >= 0 and (v > 0 or a > 0), va^2 = v^2 + 2 a gap; d = ReachDepth(va); 6845 returns false (not an event) for J5 (gap <= d) or J7
  (arrives, va < vSteady); 6847-6856 the root of gap - d/2 = v t + a t^2 / 2 (stable form); no root: t = inf, no limit.
- 6878: a = -aRelNow . n (+ the part point's aPt . n): the turning term is missing (the steady test has it).
- 6901-6905: fallback, dDot > 0: arrival rule max(0.5 gap / dDot, hs) (rule 3 / 1). 6906-6912: dDot <= 0: lim(hs, 7) = rule 7 (oldLim only if lasting; lasting_rule off, 837).
- 6919-6950: a term's prediction uses the same predict(); rejected terms fall to the term arrival rule (rule 3 / 1 when closing, none when not).
- 7099 TouchEnd: checks tpList (filled by record(), 6860) only; a J5 / J7 item is not checked at the step's end. hit_event (849, default off) has its own predict branch (6833).

## 4. Design (DRAFT; PROPOSAL; paper variant C)
4.1 (AGREED by the user 2026-12-10. Lead note: the term exists only for convex turning, curvDist > 0 (posts, tubes, pairs: groupstep.h 6674); a ball running inside a
    concave curve has no term, so there the gap closes faster than predicted (late prediction, as today): open, to check against S1 in section 6) One gap acceleration: a = -aRelNow . n + aPt . n - turnAcc, the steady test's own s'' (6667) with the sign of closing. Turning only opens a gap, so without it the
    prediction is early (a wasted step, never a miss); with it the prediction is exact for a constant vt. Paper: sliding past vt 1 m/s, pushed 2.5 m/s2 (gap turns open at 37 m/s2):
    today 10 steps (5 rule 7), with the term 5 steps, none set by the pair.
4.2 (AGREED by the user 2026-12-10) J7 deleted: every arrival within the longest step is an event at any speed, rule 9, root aimed d/2 short (6847 unchanged), in tpList, so TouchEnd checks it and goes back
    (Hermite, aimed min(d, gap)/2 short) as for any predicted touch. No arrival within hMax (not arriving, or root past hMax): no limit.
4.3 Within d (J5 kept: not an event): 'on it' (touch-predict design 2.4). Closing faster than vSteady: today's arrival rule, unchanged (the 1 m/s hit below). Otherwise the touching
    contact's phase law (6757-6769) at the touch's own size, not at vFloor's depth: dE = max(ReachDepth(va), static squash (mRed a / kH)^(2/3)), om = sqrt(K(dE) / mRed),
    swing A = sqrt((va / om)^2 + (a / om^2)^2) (the phase law's amp at the arrival), h <= min(sqrt(12 epsRest / A) / om, hMax). Its own rule number.
    (AGREED by the user 2026-12-10 with the floor omegaHRest / om DROPPED: with it a landing from rest on the playfield fails S1, 0.244 um; without, 0.097 um; no change
    on the pair cases; runs/2026-12-09-lead28/paper/p43.md)
    No swing cap here (variants A, B below: a touch that rebounds inside a capped step lands its rebound at the wrong time, onset 0.11-0.19 um).
4.4 (AGREED by the user 2026-12-10) A predicted touch: the step ends at it (rule 9, as today). After it the pair is within d: 4.3, then the touching rules once delta > 0 (unchanged).
4.5 (AGREED by the user 2026-12-10) Cost: no new Eval or probe; predict() already runs for every untouched item; 4.3 adds two square roots and a power on within-d items only.
Paper check (COMPUTED; ASSUMED: steel E 200 GPa, nu 0.3, R 13.5 mm, 7850 kg/m3, mRed 40.5 g, kH 1.204e10 N/m^1.5, NO damping, normal line only, constant a (turning
inside a), Gonzalez step as the engine's, 5 ms window, 1 us Gonzalez reference). 'onset' = |depth - reference| at the first step end after the reference's first touch, um.
   case (gap, closing v, closing a)                   steps today -> C   onset today -> C (um)
   hit: 10 um, 1 m/s, 0                                17 -> 17           0.005 -> 0.005 (fast path, unchanged)
   moving together / resting 0.1 um, a 0              5 -> 5             no touch
   resting 0.1 um apart, pushed a 1 / a 9.81           11 -> 10 / 19 -> 21   0.004 -> 0.077 / 0.022 -> 0.049
   sliding past 1 um, vt 0.1, a 0 / pushed 2.5          5 -> 5 / 24 -> 11  - / 0.103 -> 0.018
   slope (rolling 0.79 m/s2 onto a held ball) 0.01 / 0.1 / 1 um   10/9/21 -> 6/7/8   0.001/0.012/0.006 -> 0.047/0.080/0.020
   brushing 0.3 mm/s, gap 0.05 / 0.2 / 1 um, vt 0     7/9/9 -> 7/6/7     0.001/0.001/0.001 -> 0.087/0.087/0.087
   brushing 0.3 mm/s, gap 0.05 / 0.2 / 1 um, vt 0.1   7/7/5 -> 7/5/5     0.000/-/- -> 0.100/-/- (0.2 and 1 um: the turn keeps them apart)
   ring rows, gap 5.36 / 0.898 / 0.047 um, v -0.31 mm/s, a 1 / 2.5 / 6 (a ASSUMED): 9 cases, 189 steps -> 108 (-43 %); onset max today 0.923 (0.898 um, a 6) -> C 0.077
- Onset (S1): C at most 0.100 um in every case; today 0.923 and 0.103 in two. Steps under 10 us (S4): 0 in every gap case, both. Energy (S3): exact at every h (rule7.md item 7).
- After the touch both carry the touching rule's own phase error (undamped, it never decays): up to 0.89 um in the 5 ms window, the same today and in C (not this design's term).
- Turn table rows (COMPUTED, eng/steprule_new.csv, each of the 23,940 rule-7 untouched pair rows under C with a ASSUMED for all, no turning term: vt not logged):
  a 1 / 2.5 / 6 / 20 m/s2: no limit 67 / 49 / 29 / 2 %, predicted touch 23 / 36 / 50 / 67 %, within d 10 / 15 / 21 / 31 %; mean limit 882 / 770 / 626 / 383 us vs 123.3 today.
  INFERRED: most of the +8,236 rule-7 steps go; the count needs a run (a per row is not in StepDiag).

## 5. Alternatives considered (AGREED by the user 2026-12-10; COMPUTED, same cases)
- Keep the clock (today): ring cases 189 steps vs 108; onset up to 0.923 um (the 123 us clock does not hold epsRest either: the touch still lands inside a step); +8,236 measured steps.
- A looser clock (variant E: no prediction for slow items, 4.3's phase law at the arrival for every J5 / J7 item): onset <= 0.098 um, but ring cases 220 steps (more than today's
  189), CSV mean limit 317 / 246 / 195 / 162 us at a 1 / 2.5 / 6 / 20: a clock still set on pairs that will not touch for ms. Rejected (proposal).
- Prediction without the turning term (variant D): the same as C except where the gap turns open: one wasted predicted step (sliding vt 1 pushed 2.5: 6 vs 5; brushing 0.2 um
  vt 0.1: 6 vs 5); never a miss (early side). Its cost on the ring depends on vt, not logged. Rejected for S5 (two gap accelerations), not for safety.
- Swing cap kept (A: also before d, no event when the whole swing 2A <= epsRest; B: only within d): fewer steps (resting a 1: 6 / 7 vs 10) but onset over epsRest on rebounding
  touches: brushing 0.05 um 0.164 (A) / 0.188 (B), resting a 1 0.111 / 0.168, slope 0.1 um 0.157 / 0.162. Rejected (S1).

## 6. How it is checked (AGREED by the user 2026-12-10, with three updates: base f7daa3943 (slope_fix), no gap_clock patch (slow touch replaces that fallback);
   the bench judged by 'off ref' vs today's 98 / 750 (cmp_replay vs p1nref) and the 13 slow hits that stayed off with gap_clock 0 (eng/result_slowconv.md) recovered;
   line-search retakes on Gorgar and stress vs today's 78 / 101)
- Behind [Contact] slow_touch, default 1 while tested; 0 = f7daa3943 bytes. No new slope or solver term (ChooseStep only),
  so the per-contact central-difference check does not apply; no bound is added.
- Bench, turn table test 4 with VPX_STEP_RULE (2 loads, ~25 s each, MEASURED in result_steprule): rule-7 untouched pair rows -> 0; steps vs 50,962 (NEW) and 43,314 (OLD); rows of
  the new within-d rule; touch stats (predicted / taken / short / past / nets 0), go-backs per arrival (over 2 = a finding), halvings, energy steps 0, stuck balls 0.
  Temporary StepDiag column for a (and vt) at 6878, so the paper's ASSUMED a is replaced by the logged one.
- The 750 accuracy bench (0 misses at 1 mm, worst 0.682 mm today), the snapshot self-test (0 differences), one load of Gorgar (failed steps, depth warnings, stuck balls, cost).
- Reference replay: a turn table window (4-12 s) at a fixed 1 us against the new rule, touch starts within epsRest. Times: the lead's measured times of these jobs, not guessed here.

## 7. What it may break (AGREED by the user 2026-12-10; INFERRED unless marked)
- A touch inside a long step with the Newton solve: a within-d pair may start touching inside a step of up to hm (4.3, floor dropped), several hundred us; the same as a steady
  touching contact opening and closing today, but not measured for a pair (rule7.md item 13). Watch halvings and failed solves on the turn table and Gorgar.
- Go-backs at nanometre scale: a slow touch has d of 0.03-0.3 um (COMPUTED), so the go-back aims tens of nm short; a force that changes inside the step (a pile, a ring kick) may
  need more go-backs per arrival than today. Counted (S2); over 2 per arrival is a finding.
- The swing cap on touching contacts (6768) may carry the same rebound timing error found for variants A and B (0.11-0.19 um, undamped paper): not in this design; a to-do proposal.
- The paper has no damping: real bounces decay, so fewer repeat touches than the undamped cases (INFERRED: fewer events, not more).
- One rule for every untouched item: fixed and part surfaces and hinge terms change too (slow arrivals there become events, within d gets 4.3); Gorgar and the stress set show it.
- hit_event (off) keeps its own branch (6833); if turned on later the two must agree. Restart, teardown, second use: nothing kept between steps (as touch_predict).
Recommendation (lead to decide): review 1-2 with the user first (S1's onset limit and J7's removal), then 4.3's within-d rule.
