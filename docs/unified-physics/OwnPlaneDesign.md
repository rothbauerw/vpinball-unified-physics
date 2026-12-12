# Own plane design: every pressed face pushes and grips from its own surface (to-do 77) (lead 28, 2026-12-11; ALL SECTIONS AGREED by the user 2026-12-11)

Origin: user 2026-12-11 "yes, its own plane". Facts: runs/2026-12-09-lead28/h77.md, h77term.md. Paper: runs/2026-12-09-lead28/paper/ownplane.py (+ _out.txt).
Code lines are groupstep.h at c6f7a7229.

## 1. The problem (measured) (AGREED by the user 2026-12-11)
- Gorgar 15479 ms: ball M2 lands in the kicker cup sw15 across a 10.3 deg concave crease. Face A is pressed at the step's end; face B is the nearest piece
  at the start (-1.686 um) and mid-step, but presses at most 0.00001 um at the end. The read flips between one group (A) and two (A + tiny B) 13 times in 60 rounds;
  Newton chatters on a residual floor of 2.5e-4 m/s and the step fails (h77.md 3, 5).
- One group gives face A face B's start depth, mid depth and normal: load 0.4629 N, friction normal 10.3 deg off. Two groups give A its own: d0 -3.436 um, 0.3914 N.
  Face A's friction jumps 0.033 N and 5.4e-4 N m at the switch, while B's own share is 1e-8 N (h77term 2-5). The jump is a model switch, not a contact appearing.

## 2. Today (read in code) (AGREED by the user 2026-12-11)
- Merged push, every form: start depth d0 = the start read's nearest piece (d0s[k] = h0.delta, 13560); end d1 = h1.delta (the pressed patches' fold sum,
  the deepest piece while none presses: rubbercontact.h FoldSum 1016); push direction = the mid read's normal hm.n, Gonzalez-corrected so its move equals
  d1 - d0 (Item::Elastic 14874, 14902); load N = chord + damping on that one path (10793-10820). The push stays the merged contact's in both forms (comment 10825).
- Friction, one group (!multiF, 10889-10902): copies the contact's d0, dm, nm and N (so the start/mid reads' nearest piece, whatever it is).
- Friction, two or more groups: FrictionGroups (9859; 9934-9998) takes each group's start, mid and end depth from its own patches, or its reference face's
  plane where unpressed (plane(): the infinite plane for a face, distance for a segment / groove / curve); load from GroupLoad on that path (9456).
- Who shares the path: the per-patch path pfPath (10832: one ball on a static mesh, a tube, a slide-translating or wire-shape part with patches): static
  meshes, primitives, walls and the playfield mesh, ring / groove / curve features. Not on it (ngF 0: one contact, its own smooth surface, unchanged): ball
  pairs, flippers and other turning parts. compact_contact (one face pressed at start and end): unchanged.

## 3. The rule (AGREED by the user 2026-12-11. Convex edge (closed face with its edge round) DEFERRED by the user 2026-12-11: "skip the convex until we see a solve issue";
   the read has no convex flag (fold[t][e] is in the mesh only), so every face keeps the infinite plane as today's FrictionGroups plane())
- A piece that the step's reads find pressed (start, mid or end) is its own Hertz contact: its start, mid and end depth, its normal, its contact point (-R n)
  and its load all come from its own surface, in every form, for the push and for friction. The contact's push is the sum over its groups, each group's
  own chord along its own Gonzalez-corrected direction: sum of fe_g (d1g - d0g) = sum of [U(d1g) - U(d0g)], the fold sum's energy (GroupStepDesign 17.3), exact.
- A face not pressed at the start: start depth from its own plane, negative (A: -3.436 um). Its chord then counts only U(d1) as work, as today.
- 'Own surface': a flat face's plane carries on across a CONCAVE crease (each face's half-space is real material there: the plane past the crease is
  under the neighbour, so it reads negative). Across a CONVEX edge the plane is air: there the face's own surface is the face with its edge's round
  (distance to the closed face; it joins the plane with no kink). A curve or feature (cylinder, cone, sphere, torus, PN patch, ring, groove): its own
  distance function, normal its gradient at the mid point (Gonzalez correction no longer 0 but small, as today).
- Deleted: the one-group copy of the contact's values (10889-10902) for pfPath contacts, and the merged chord for them (one path, one law, per group).
- Open question for the user: past a convex edge, the infinite plane overstates the depth by x^2 / (2R) inside the edge's wedge (4.6 um for x = 351 um,
  1 m/s over one 351-us step) and by R (1 - cos phi) beyond it (218 um for a 10.3 deg ridge). FrictionGroups' plane() uses the infinite plane today;
  whether the read ever makes a convex neighbour its own group (a wrong friction load today) is to be counted (section 5), not assumed.

## 4. Paper (the engine's law fitted to all 71 PTEV group entries: kH 1.675e9 N/m^1.5, damping integral; worst misfit 1.6 %) (AGREED by the user 2026-12-11)
- h77, same state, today: face A 0.4629 N one group, 0.3914 N two groups; friction jump 0.033 N = 1.4e-4 m/s (F h / m) plus 4.4e-4 m/s from its moment
  (M h R / I): the size of the residual floor. Rule: A 0.3896 N in both forms; jump left = B's own share, 1.1e-8 N (5e-11 m/s). Smooth.
- h77 push: today 0.4634 N, 7.5 deg off nA; rule 0.3896 N along nA, Gonzalez correction 1e-5 (a plane needs none). Elastic work 461.4 nJ = U(d1) in both:
  energy exact either way. Damping loss 719 nJ today, 1213 nJ under the rule: the rule's damper sees A's real approach, -nA . move = 4.297 um (A's d1 - d0
  4.297), today's 2.547 um mixes B's start with A's end. Losses only remove energy, so both are allowed; the rule's is the physical one.
- Resting on one flat face (d 0.599 um, N 0.777): nearest piece = own plane: today = rule (to rounding).
- Resting in a 10.3 deg crease on both faces (each 0.381 um, 0.394 N): today's fold force = the sum of the two face forces (0.788 N) at rest: identical.
- Sliding onto a crease, A pressed at the start: B arrives from 0 (0.029 N at +0.18 um end depth); today and rule both smooth (A is the nearest piece).
- Crossing in one step (A 0.599 -> -0.3 um, B -0.3 -> 0.5 um): today one path d0 = A's, d1 = B's: push 0.683 N; rule: A 0.207 N + B 0.148 N on their own
  directions. Work -67.75 nJ both ways (exact), loads differ 2x: today's chord is the mean of a path no face follows.
- A hit on one flat face (touch inside the step): nearest piece = own plane: today = rule.
- Conclusion: the rule changes only steps where the nearest piece at the start or mid-step is not the pressed one (landings and rattles near concave
  creases, crossings); energy stays exact; the switch leaves only the new piece's own share, which starts at 0.

## 5. What it changes or may break, and how it is checked (AGREED by the user 2026-12-11)
- Gate 1 (before any other test): the per-contact slope check on the cup window (15479 ms): each group's rows (its own push, load, friction, moment)
  against central differences of its own forces, every term. Gate 2: the h77 step converges with no halving, residual below 2.5e-4 m/s.
- Counts: steps where the nearest piece at start or mid is not a pressed piece (how often the rule changes anything); start depths read past a convex
  edge (should be 0 with the closed-face surface); energy book: no rise.
- Then Gorgar (failed steps, depth warnings, stuck balls, cost), stress, the 750 bench (within 5 % of the 1 us reference) and the snapshot test.
  Expected: flat-face and resting contacts equal to rounding (plane formula against the read: last-digit drift, trap 112); crease landings change.
- Cost: one chord and one Gonzalez per group instead of one per contact; groups exist today on these steps, so a few multiply-adds each.
- Behind an ini setting (on while tested); the one-group copy and the merged pfPath chord are deleted when it is accepted (DevelopmentRules 6).
