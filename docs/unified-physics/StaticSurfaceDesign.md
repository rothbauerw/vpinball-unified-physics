# Static surface design: a static mesh's contact geometry built once at load, read per feature in play (lead 23, 2026-12-07; DRAFT for review section by section)

Origin: to-do 1.64 (user 2026-12-07). Facts: runs/2026-12-07-lane-cost (facts.md: code; counts.md: measured work counts). Nothing here is agreed yet.

## 1. The problem (measured) (AGREED by the user 2026-12-07)
- A ball resting in Gorgar's plunger lane groove (bench, HEAD 3f3d9714a): each near pass scans 83.7 faces of playfield_mesh (2.2 on the flat
  playfield); 99.6 % of mesh reads skip the cheap one-face shortcut (cut B), 88 % take the more-peaks path, 2.02 pressed faces per read; the step
  start lists 14.9 flat groups (0.2 flat); the two-patch friction work 3.78 us per call (0.37 flat; a time, orientation only).
- Why: the groove is 16 flat strips (the cut generator, meshholes.cpp ~2089-2131); a 13.49 mm ball in its 15.875 mm cylinder touches one point at
  the bottom, but rests in a crease between two strips: two pressed faces on a fold (ModelStandards trap: a round shape as a polygon).
- And generally, for every static mesh: at load only each edge's neighbour and fold flag (sf.nb, sf.fold) are made. In play the flat groups are
  flooded again over the ball's face list at every step-start read (StepPieces, contactsurfacehost.cpp 2052-2082); every read measures triangles one
  at a time (NearPass, BarsTriangles, rubbercontact.h ~1029-1098, 1964) and merges the pressed ones into patches (MergeBars 1410, FoldSum 339).
  The surface is re-derived from triangles in play, at every step.

## 2. Requirements (AGREED by the user 2026-12-07; copied to Requirements.txt)
S1. A static mesh's contact geometry (its flat regions, their real edges and corners, any exact curved surface) is built once, at load.
S2. In play a read measures the ball against features, not triangles: its cost does not grow with how finely a flat region is triangulated.
S3. A feature is one contact, with a stable identity from step to step and cycle to cycle (the friction stretch and roll angles belong to it).
S4. The contact law and the solver are unchanged (ContactCore, the group step); only the geometry they are given changes.
S5. Shapes the engine makes itself (playfield cuts: the groove, kicker holes, slots) keep their exact curved surfaces (a cylinder, a torus rim).
S6. Physics on flat faces, convex edges and corners equals today's law (paper check, section 5); the groove changes to its true one-point contact.
S7. Nothing per step that can be read: a ball's feature list is kept until it moves past its margin (ReadsDesign's rule).

## 3. Design (direction; details after review) (AGREED by the user 2026-12-07)
a. Load: join connected faces whose shared edge is flat (fold 0, within a tolerance to be set on paper) into flat regions: a plane and its outline
   (loops of real edges). Each outline edge is classified by the angle to its neighbour: convex (a ridge the ball can touch, with the mesh's edge
   radius), concave (an inward fold: the two regions are two contacts) or open; outline corners likewise. The playfield cuts give their curved
   floors and rims as exact primitives instead of strips.
b. One spatial index over the features (regions, convex edges, convex corners, primitives), built once.
c. Per cycle per ball: the features within its reach from the index, kept while the ball stays inside the margin they were found with.
d. Per read: each listed feature's depth, normal and curvature in closed form (plane inside its outline; distance to an edge line; to a corner
   point; to the cylinder / torus). A pressed feature is a contact; no patch merge.
e. Kept from today: the energy reach, the contact table rows (one row per mesh, features inside it), overlap repair at load, the push-out.
f. From the paper (parts 2-3, 2026-12-07; for review):
   - A concave crease is one crease feature built at load (its line, its two planes, its tilt b). Each read decides in closed form from the depth
     whether it presses one patch or two (today's rule, within -12.6 / +9.5 % of an elastic half-space solve; a fixed angle per mesh cannot be
     right: the one-patch limit is b below about 0.45 sqrt(d / R)). The feature owns both contacts' friction memory (S3).
   - KNOWN LIMIT (DECIDED with the user 2026-12-07: not modelled): two contacts on one body are independent springs; the elastic interaction of
     nearby contacts (each sinks under the other's load, P / (pi E* s) at distance s) is left out. It matters only a fraction of a mm apart, beside
     a near-flat crease: -6.7 % of the force at 1 deg, -1 % at 5 deg at rest; most such creases are curves or one merged contact in this design.
   - Curves: a chain of 3 or more folds of one sign, each at most 22.5 deg, neighbouring curvatures within 1.5x, shared vertex normals, is a curve
     (first values, set on paper, not measured). It becomes an exact primitive (cylinder, cone, sphere, torus) where the vertex residual is at most
     0.1 um (exact to float rounding), else a PN-triangle surface (rest error ~ Rc turn^4 / 43; G0 in 3-D: normal steps 0.019 deg at 64 strips,
     0.17 deg at 32). Anything else is a crease.
   - The groove (paper 2): the cylinder of the cut (R 15.875 mm, depth 0.188 in at the plunger fading linearly to 0 at the far end, user 11-10),
     its rim at the table's edge_radius_mm. One contact, reff 34.84 mm; today's strips: two contacts, sideways stiffness 6211 against 330 N/m.
     The floor-to-rim join changes reff 34.84 -> a few mm; a touch keeps its start radius (SurfaceShape heldReff, contactsystem.cpp ~2333, 3280),
     so no energy is made there; the radius's accuracy across a join is to-do 1.66.

## 4. Open questions (DECIDED with the user 2026-12-07)
Q1. Author meshes that draw a curve as thin strips (ramp floors, cylinders, round toys): the same polygon fault as the groove, common on tables.
    DECIDED (user: it is the right thing or it is not; no count): the ball touches the smooth surface the author meant. At load, faces joined by
    small folds form a smooth surface: an exact primitive (cylinder, cone, torus, sphere) where it fits within a tolerance, else a smooth surface
    through the mesh's vertices and their normals. Which folds are 'small' (against a real edge) is set on paper with Q2.
Q2. The flatness tolerance: set on paper from the depth error a crease causes (about R theta^2 / 8), below the contact's own scale.
Q3. A concave V narrower than the ball gives two contacts (right); T-junctions are mended by the overlap repair at load; faces facing away: paper.
Q4. The new path behind an ini setting, on by default while tested; once accepted BarsTriangles, MergeBars, FoldSum, the ridge term, cut B,
    StepPieces and the patch friction memory are deleted (DevelopmentRules 6).

## 5. Paper first (before any code brief) (AGREED by the user 2026-12-07)
A paper model from the code's own formulas: a ball on a flat region, across an internal triangle edge, at a convex edge, at a convex corner, in a
concave fold, resting and sliding: depth, normal, force and stored energy against today's read (same numbers on flat, edge and corner; the
difference at internal edges and creases stated), every slope against finite differences of the model (ModelStandards 3e). The groove: the
cylinder's contact against the 16 strips (rest height, force, steps). The small-fold limit (Q1, Q2) from the depth error it causes; the smooth
surface through vertices and normals against the exact cylinder it approximates (rest height, normal, curvature).

- PART 1 DONE (2026-12-07, runs/2026-12-07-static-paper/paper1.md; the engine's own LinkFaces / BarsTriangles / Law offline). Flat faces: same
  (2 or 32 triangles, 3e-16). Concave folds 90-179 deg: same (9e-10). Convex edges: depth and normal same; today takes the 0-15 deg rounding blend's
  reff against the face loaded first (asymmetric; force 0.40 -> 0.79 N step where the geometry is smooth): the feature read measures against the
  nearer face, symmetric. DECIDED with the user: a convex corner is a sphere of the edge radius (reff R rho / (R + rho), 0.931 mm; today a tube,
  3.544 mm); a near-flat concave fold is one contact where the ball's contact patch spans the crease (fold tilt below about sqrt(2 d / R): ~179 deg
  at rest, ~170 deg at a 50 um hit): part 3 sets the rule. Shared by both, a law fault, not geometry: across the blend band the stored energy changes
  up to 49 % at a held depth with no work (the force omits the reff slope term). CORRECTED (lead, 2026-12-07): that is the paper's per-position
  radius; the engine holds a touch's radius from its start (heldReff), so it makes no energy in play: no fault (to-do 1.65 deleted). Accuracy: 1.66.

## 6. What it breaks (DevelopmentRules 7) (AGREED by the user 2026-12-07)
- Other sources of the same case: moving meshes and parts keep their own probes (out of scope); ramps (ramphardsurface.cpp) and every other static
  host go through the same features; the push-out and the energy reach read features too (one geometry for every reader).
- Restart and teardown: features belong to the table load; freed at table end, nothing kept in a static across plays (ModelStandards trap: a host
  left in the registry).
- Extreme values: a huge mesh (load time, memory: measured at load, logged); degenerate or zero-area faces; a smooth-surface fit that fails (falls
  back to flat regions, WARN + notice once per mesh, rule 8).
- Order of events: a script toggling collidable (the index skips disabled hosts, as the search does today). An object the script moves is not a
  static surface: out of scope here, to-do 1.13 (moving script / animated primitives, details from the user). A moving surface pushes a ball
  through its contact (a drive), never by placing the ball.
- A table with no static mesh, and a second play in the same process: nothing built / rebuilt per play.
- Snapshot self-test: feature ids replace patch memory in the kept state and the hash.
- Feel: tables whose authors tuned against the strips' feel get the smooth surface (S6: the right physics over the old feel).
