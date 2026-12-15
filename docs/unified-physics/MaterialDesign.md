# Shared material table (to-do 1.85; lead 32, 2026-12-14)
Origin: user 2026-12-14 ('material settings shouldn't be listed in each part's code, there should be a shared material repository parts call'). Today's values:
runs/2026-12-14-lead32/trace_mat.md and mat_values.csv (read at 471909d36). [code] read in the source; [inf] inferred; [prop] proposal.

## 1. One definition of stiffness (AGREED by the user 2026-12-14)
- Today [code]: 'E' means three things: E with nu fixed at 0.5 (rubber, playfield 7875), E with the material's real nu (plastic 2500 / 0.35, hinge steel), and a pair's
  combined stiffness E* passed with nu 0 (bumper ring, autoplunger fork, body stops); ball pairs take ball_e_mpa * 0.5.
- Agreed: every material stores its own E and real nu; one Hertz formula gives any contact's stiffness from its two materials:
  1 / E* = (1 - nu1^2) / E1 + (1 - nu2^2) / E2 (ball on a surface, ball on ball, a part on its stop).
- Conversion: each row's E is solved from the combined stiffness its contacts use today (with its real nu and the ball's steel), so play stays the same; measured values
  then go in one material at a time, each judged on its own.
- DECIDED (user 2026-12-14): the reported value is the INPUT, because sources report stiffness in different forms. Each row holds the value as reported and what it is
  (E with its nu, E taken at nu 0.5, a modulus E / (1 - nu^2), a combined E* against a named partner such as the steel ball, ...); one conversion gives the row's E and nu,
  which the Hertz formula uses. Today's values enter in the form the code uses them, so play stays the same.
- Found by the lead while briefing M1a [code rubbercontact.h:326]: today's law takes E* = E / (1 - nu^2) of the surface alone (a rigid ball). The two-material formula
  adds the steel ball's own give: about 5 % softer on the playfield (7875 MPa), 1.3 % on plastic, under 0.01 % on rubber. That is a physics change, so M1 keeps today's
  law inputs; the two-material formula is a later step, judged on its own.

## 2. Damping (in review)
- Today [code]: restitution is given at 4 reference speeds: 0.5 m/s (bumper skirt, ring, fork), 1 m/s (hard surfaces, hinge wires), 0.1 m/s (gate stops), the same at
  every speed (cap stops). Two laws: alpha (rubber, flipper rubber, playfield, turntable) and the viscoelastic Kuwabara-Kono law (hard surfaces, steel, plastic).
- AGREED (user 2026-12-14): each row holds its damping as reported, with its test speed and partner (e.g. restitution 0.85 at 0.5 m/s on the steel ball); one conversion
  (today CalibrateKK for the viscoelastic law) fixes the law's damping so a hit at the test speed bounces at that restitution; the law gives every other speed.
- DECIDED (user 2026-12-14): the playfield moves to the hard-surface law in this work (to-do 54; it needs a playfield restitution: to-do 9.7, none measured).

## 3. Which row an object uses (AGREED by the user 2026-12-14)
- Today [code]: walls, primitives, ramps, stand-ups, drop targets and gates take restitution (with stock falloff) and friction from the object's VPX material (author-set,
  free-text names, tuned for stock physics); the spinner its elasticity; the playfield the table's friction.
- Agreed: each object kind has a default material row; the physics ini can override it per object. The stock VPX material values are no longer read (play changes where an
  author set their own values).

## 4. Pairs (AGREED by the user 2026-12-14)
- Friction and damping belong to a pair. Rows store theirs against the steel ball (nearly every contact); a few explicit pair rows hold the part-on-stop contacts (ring
  rubber stop, steel stops), which are not ball contacts. Stiffness needs no pair rows (section 1's formula).

## 5. Rows (AGREED by the user 2026-12-14)
- From today's code: steel, rubber, plastic, lacquered wood (playfield), wood (table edge), glass, nylon (magnet body), turntable surface.
- Conflicts kept as two rows for now, so the first conversion leaves play unchanged; the user picks values after: fork steel (restitution 0.6) vs ring steel (0.85);
  skirt plastic (2500 MPa) vs bumper body (7875); rubber at 12 MPa vs PartData's 2 (white) / 4 (black).

## 6. Where it lives (AGREED by the user 2026-12-14)
- One code file holds every row: its values as reported, their form, test speed, partner and source. One physics ini section, [Materials], overrides any row.
- A part's code holds no material numbers: it names its row (the bumper skirt: plastic); the table supplies every value. Geometry (rubber thickness, edge radius, stop
  contact radii) stays with the part (trace_mat (e)).

## 7. Build order [prop]
- M1: the table and its conversions; every part reads its row; the stock per-object values still applied as today: play byte-equal (Gorgar, stress, cup).
- M2: stock VPX material values no longer read (section 3): play change, judged on physics.
- M3: the playfield on the hard-surface law (section 2; needs a playfield restitution, to-do 9.7); VPX_VISCOELASTIC removed (to-do 32).
- M4: the user picks values for section 5's conflicts. Then the flipper bat's plastic top reads 'plastic' (bat step 2).
