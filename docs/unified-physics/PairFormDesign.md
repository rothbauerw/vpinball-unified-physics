# Magnets' ball-pair form: no stiffness the solver is not told about (lead 26, 2026-12-08; all sections agreed)

STATUS (2026-12-08): built and committed (runs/2026-12-08-tt4/pf1.md, pf2.md). s from the forces acting now (gravity, nudge, the magnets' pull: the reach's own
terms; pf1's kept acceleration was 0 on a placed ball, so the fake spring stayed: lead's brief error). Fault solve: g -3.1e11 -> -0.02 N/m, own = differences.
Turn table test 4: halvings 2226 -> 1, energy steps 221 -> 0; the one halving (t 6789) is a ball-ball friction slope fault the new path reaches (form rows
exact): to-do 1.68. Fit residual 1.7-2.5x higher (mN). Setting 0 is not bit for bit (rounding at the edited sites, INFERRED).

Origin: to-do 1.68 (turn table test 4: 2226 halvings, 221 energy steps; user 12-08: faults). Facts: runs/2026-12-08-tt4/pilediag.md; lead log runs/2026-12-08-lead/log.md.
ModelStandards 8 applies (magnets: results stated for the case measured; off-axis data for decisions).

## 1. The problem (measured) (AGREED by the user 2026-12-08)
- Every one of the 2225 halvings and 221 energy steps is in one cycle: driver t 0, a group of one ball, B0, placed exactly on magnet M1's axis and pulled down
  0.5 U onto the turntable as the coil switches on (8.1 N). Every attempt fails 'C' (not solved in 60 rounds); only steps of 0.92 us pass. The spin-up and the
  spinning pile have none (20248 group cycles: 0 and 0).
- The Jacobian file at that step: B0's sideways rows, the solve's own 160 N/m*s (the mass term 2m/h) against central differences of 1.55e8: a stiffness of
  about 3e11 N/m the solve does not have. The magnet's pull on B0 is smooth there (116 N/m sideways, measured from PullField).
- A ball on a magnet's centre is an ordinary play state (a ball held by a magnet, a pile over it).

## 2. The cause (read in code) (AGREED by the user 2026-12-08)
- The pair form (pairform.h) stores the magnets' ball-ball force as an energy of place, U = -sum g_k q_k, fitted each solve (magnet.cpp ~974) to the force change dF
  from the ball-ball solve. Kind 1 terms: q = half the squared offset r of a ball from a magnet's axis; its slope is r, its curvature g (I - n n).
- Fit scales each column to unit length (sc = 1 / |slope|): for kind 1, sc = 1 / r. The least-norm fit then costs the same to explain a sideways force on a ball
  1e-13 m off the axis as one 10 mm off, and does it with g = F / r: unbounded as r -> 0 (about -3e11 N/m here, inferred from the Jacobian difference).
- The solver takes the form's force but leaves its curvature out of the Jacobian (groupstep.h ~9867: 'about g / l, 0.4 N/mm ... left out: it changes the rounds,
  not the answer'). With g at 3e11 N/m Newton is stable only for h < sqrt(4 m / |g|) = 1.0 us: the 0.92 us steps that passed.
- Two faults: a fitted stiffness with no physical bound (a fake spring holding the ball to the axis), and slopes that are not the code's own (ModelStandards 3e).

## 3. Design (AGREED by the user 2026-12-08)
- 3a. The fit's norm counts what a term does over the cycle, not only at the fit point: column k of ball i is scaled by 1 / sqrt(|grad q_k|^2 + |H_k|^2 s_i^2),
  with H_k the term's curvature (kind 0: (I - u u) / l; kind 1: I - n n; kind 2: 0) and s_i the ball's travel bound over the cycle (|v| h + |a| h^2 / 2, h the
  cycle; the same bound the contact system's reach uses). A term whose slope vanishes at a ball can then only carry a force up to about g s: g stays bounded by
  F / s, not F / r. No cutoff: the scale is the term's own force change over the ball's own reach.
- 3b. The form's curvature goes into the Jacobian (each term's exact Hessian, at the Gonzalez midpoint as its force is taken), so the solve's slopes are the code's own.
- Setting: [Magnets] pair_form_reach = 1 (default 1 while tested; 0 = today's fit and Jacobian, bit for bit).
- Energy: unchanged in kind: the form is a fixed energy of place for the cycle (energy exact by Gonzalez); 3a only changes which g is fitted.

## 4. Paper checks (numbers, before code) (AGREED by the user 2026-12-08, with 5 and 6)
- B0 on the axis (r ~ 1e-13 m), at rest, a = 8.1 N / 0.08 kg = 101 m/s2, h 1 ms: s = 51 um; the largest g the fit can choose for a sideways force F becomes ~F / s;
  for the h < sqrt(4 m / |g|) condition at 1 ms, |g| must stay under 3.2e5 N/m, i.e. F under 16 N: always (the ball-ball forces are mN to N).
- A ball 10 mm off the axis: s << r, the scale is r as today: the fit is unchanged where it worked.
- The step sweep on the pile: energy may only fall; the per-contact check now covers the form's rows.

## 5. What it breaks (rule 7)
- Fits for balls far off every axis: unchanged (3a reduces to today's scale). Fits on the axis: g smaller, the residual may grow: the fit's residual is logged
  (worst fit residual, mN): compare.
- Cost: the curvature blocks add one 3x3 (kind 1, 2) or 6x6 (kind 0) per term to the Jacobian; terms per cycle ~ pairs + 2 x balls x magnets.
- Moving magnets, iron-core and plug cases: not measured here (to-do 6.2, 6.7).

## 6. Gate
- Turn table test 4 drive: 0 halvings, 0 energy steps; the pile's positions within the earlier 10 us reference's agreement.
- A ball placed on and slightly off a magnet's axis (1e-13 m, 1 um, 1 mm, 10 mm), each alone: 0 halvings; force on it against the ball-ball solve's dF (fit residual).
- Magnet stress shots (stress v2 C1 / the magnet lines of drive_FS): no new halving, energy step or WARN; the per-contact check clean on the form's rows.
