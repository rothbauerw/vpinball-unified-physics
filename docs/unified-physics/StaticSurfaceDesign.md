# Static surface design: a static mesh's contact geometry built once at load, read per feature in play (lead 23, 2026-12-07; DRAFT for review section by section)

Origin: to-do 1.64 (user 2026-12-07). Facts: runs/2026-12-07-lane-cost (facts.md: code; counts.md: measured work counts). Nothing here is agreed yet.

OBJECTIVE (user 2026-12-08): cost. The primary purpose of this work is a large saving in the per-cycle cost of static mesh contacts (the read, its
pieces, the step's groups), judged in the worst cycles. Every piece states its measured cost against today's read before it is proposed; accuracy
gains are kept only where they do not cost more.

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
   - REVERSED by the user 2026-12-11 ("I don't think I ever said leave it out, I don't remember it ever being presented to me"): the cross sinking IS
     modelled (ContactIdentityDesign 5.2 (b); runs/2026-12-09-lead28/foldblend.md). Old text: KNOWN LIMIT (DECIDED with the user 2026-12-07: not modelled): two contacts on one body are independent springs; the elastic interaction of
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

## 7. Code plan (lead 24, 2026-12-07; the user's go; piece 1 BUILT: runs/2026-12-07-surface-p1/piece1.md)
Facts: runs/2026-12-07-surface-lead/log.md (code map, file:line). Baseline for every piece: HEAD 5a67a82a9, the lane counts (runs/2026-12-07-lane-cost/counts.md).
7.1 What exists and where the change plugs in
- Reused, not rewritten: coresurfaces.h (core piece 2, ceb4bd2a0, [Contact] core_surfaces, default 0) already builds at load the flat regions (plane through all
  vertices, outline, regrown within the float band), crease neighbours, rims and arcs, hole walls from declared sizes, rubber tori, T-junction and profile
  checks, and a geometry check (core_surfaces 2). Load 225 / 87 ms (Gorgar / stress). The feature build extends it: one geometry for today's engine and the core.
- One seam: every reader of a static mesh goes through ContactSurfaceHost::ProbePatches (CS:2428), ProbeNearest (push-out), PathReach, QueryRoom, OnePlane,
  StepPieces, LinkWindows. The feature read answers the same calls, with feature ids in place of face / edge ids (S4: law and solver unchanged).
- The ids are the coupling: friction groups (SharePiece, LinkUnion), B-lin (PieceAdj, geoDepth), grip memory (pm, in the snapshot hash), compact_contact and
  local_hit's one-face test (PieceGeo kind 3), step-piece ridges. Each is adapted to feature ids in piece 4, not before.
- Lost at the cut today: the groove's radius and axis, the slot ends, the chamfer cone (meshholes.cpp keeps only triangles; round holes keep theirs,
  DrawnHole::round). Piece 1 keeps them.
7.2 Slopes and sides (no paper: CLAUDE.md 4, user 2026-12-07; checked in the engine)
- Pieces 1-4 need no new slope term: a flat (no turn), a convex edge (r > 0 about its axis), a corner (a point, r > 0), a crease (two planes) are the forms
  PeakHessian (groupstep.h:458) already takes. Piece 5's curves need both principal curvatures (inside a cylinder r < 0, a torus, a PN surface): coded in
  the engine from the surface's shape operator, gated by the per-contact check (VPX_GROUP_JAC_MODE, groupstep.h:772, 12730) on groove contacts.
- Q3: an open mesh is touched from either side; a feature keeps its signed crease angle and the read decides convex or concave from the ball's side (as
  today's fold test does relative to c, and core piece 2d's edgeSide).
7.3 Pieces (each measured against the piece before; work counts, not wall time on a busy machine)
- 1. Features at load, nothing reads them: flat regions, convex edges (edge radius), convex corners (sphere), crease features; a box index over the
  features. Gate: ball paths byte-identical; the geometry check (closed-form distance to the features against the nearest face: equal within the float
  band everywhere, the geometry being the same); the index finds every feature a full scan finds; feature counts and load time on Gorgar and stress.
- 2. The feature read (pure SI, ModelStandards 2e), in the engine as a compare mode only (diagnostic switch): each mesh read also read by features,
  differences counted by kind. Gate: same on flat interiors, edges, corners and wide folds (paper 1); every
  difference at an internal edge, a crease or a curve, none elsewhere.
  BUILT (runs/2026-12-07-surface-p2, piece2 / 2b / 2c): the nearest-point (normal cone) test; a corner's radius 1/reff = 1/R + w / rho (w the
  edge blend against the nearest region). Ball paths byte-identical; depths within the float band; patch counts equal except 8 touches at
  1e-13 m (the fitted plane's rounding); today's extra pieces of one patch are all shallower than its root (MergeBars), so one feature each.
- 3. Per-cycle feature lists: the ball's query returns features (kept while the ball stays inside its margin, S7). Gate: no feature missed against the face
  query (check mode), lane near-pass list from 83.7 faces toward the flat playfield's 2.2.
  BUILT (runs/2026-12-07-surface-p3/piece3.md): lists filled in the ball's query beside its faces; 0 misses in 6.3 M reads; one build per ball query,
  no re-queries, so no margin kept across cycles. Lane 33.8 features per list; faceted cups longer than their face lists until piece 5 (sw15 290
  against 123). Load: T-junction edges dropped, collinear runs held to their end-to-end chord.
- 4. The switch ([Contact] static_features, default 1 while tested; 0 = today unchanged): ProbePatches and the other readers take features; the id users
  adapted; curves still read as their crease chain. Gate: 750-hit bench, stress, Gorgar C1 / MB (no failed steps, stuck balls, energy steps), snapshot 0,
  lane cost (full-law share, StepPieces entries, patch-group time per call against the flat playfield).
- 5. Lead decisions 2026-12-08 (piece5.md's open points): the groove is a true circular cylinder of R 15.875 mm with its axis tilted along the
  lane (a round cutter on a straight inclined path; the cut generator's own form, the same circle in every vertical section, differs by ~2 um,
  inside its strips' 20 um, and has no closed-form read). Its rim stays the playfield top's polygon edges
  (20 um outside the cylinder, under the 1 mm edge radius), each pressing only outside the cylinder's normal cone (the pressing rule regions and edges
  already use): no iterative ellipse rim. A round hole's region outline is tested as its circle (|p - centre| >= r), not its tangent polygon (whose
  corners stand 0.2 mm over the hole). Split: 5a the groove (with the concave-curvature slope term), 5b round holes (ring and wall), 5c author-mesh
  fits; slots and chamfer cones when a test table has one.
- 5. Curves: the cuts' declared shapes kept by meshholes (groove cylinder and rim, slot ends, chamfer cone), the curve test and fit (primitive within
  0.1 um, else PN), the curvature slopes. Gate: the groove's rest (one contact, paper 2's height and stiffness), a shot up
  the lane, the stress set (rule 10) for curves, cost; the per-contact check clean on curve contacts. Then the jet bumper's centre body and cap are
  read as ordinary static meshes and their own profile read (nh 3, paper 33) deleted (user 12-07: one shared contact path; to-do 4.5).
  Cost (user 12-08: "one complex mesh could cripple a table"): simplifying a mesh is accepted only for a large cost saving. Gate: the stress
  table's GenieP (7,120 faces; 7,075 regions at piece 4) and any author mesh: cost per query and per contact bounded, not growing with the mesh's
  face count, measured against today's triangle read; no saving, no simplification.
- 6. Translating meshes (SlideMesh, contactmovingpart.h:66-174: stand-up face, drop target): their mesh is read in its rest frame at the ball's centre
  less the part's move, so they take the same features and read; the slope along the move stays n . a. Gate: the stand-up stress set, snapshot 0.
- 7. Deletion once you accept (DevelopmentRules 6, Q4): BarsTriangles, MergeBars, FoldSum, the ridge term, cut B, StepPieces' flood, face-id memory.
7.4 Not covered (DevelopmentRules 7): meshes that turn or are moved by the script (to-do 1.13); a mesh whose curve fit fails (falls back to regions, WARN + notice);
  the cup lip's real mesh breaks (sw15, gaps.md 2) stay edges.

## 8. Rims as ring contacts in today's engine (lead 25, 2026-12-08; user: "build it", option B; conditions: costs no more than today's polygon rim,
## adds nothing to non-rim contacts)
Why: a ball seated on a curve it can conform to (a hole smaller than the ball, a slot end, a chamfer's cone) touches a whole arc; one nearest point
flips side across the axis (chatter), the polygon's N edge contacts give an N-dependent stiffness. The agreed law: P6Design 2 (round rim = one ring
contact, the law summed around the touching arc, 3 Gauss nodes, friction per node), paper runs/2026-12-05-ring (ring_core.py), runs/2026-12-05-p6 (E, F-F7).
R1. Each cut's rim is ONE closed rim loop: straight sides, circle arcs, the slot's ramp parabola as a G1 chain of circle arcs (within 2 um of it, the
    groove's accepted error). Read by the line law: energy per unit length e = c delta^2, delta(s) = R - |c - q(s)| (sharp in depth, as every edge),
    c = 3 kH / (8 sqrt(2 R)), kH = 4/3 E* sqrt(reff) with today's edge fade per node (reff from the edge radius against the adjoining surface, 5-15 deg).
    A short span gives the point law (ring_core's calibration, to O(d / R)).
R2. Touching spans in closed form per segment (circle: cos phi_max; straight: the quadratic); each connected span is one contact, 3 Gauss nodes over
    its arc length (P6Design out of hold).
R3. A chamfer's cone: the same line law around its parallel circles (per azimuth, the nearest point of the generator; c with reff R); span ends by a
    bracketed Newton on the azimuth, converged to tolerance, a failure counted and shown (rule 8). The hole wall stays the concave cylinder (piece B).
R4. In the engine the ring is one Hit: depth D with 0.4 kH D^2.5 = V (the node sum), its gradient and its own Hessian from the node sum (the nh 3
    path); damping by the shared law on D (the paper damped per slice: a stated difference, judged on the bench).
R5. Friction per node (the paper: one limit on the total grips 2.3x too weakly): each node a patch with its own piece id (memory per node), depth
    d_k = (F_k / kH)^(2/3) so the shared friction groups give its normal force and limit mu F_k; its shear stiffness the line law's kt W_k
    (kt = 2 sqrt(2) Gs sqrt(reff / R), W_k its arc length) through ONE optional per-patch value in the shared friction code (option B), unset for
    every other contact. Rolling and twist per node by today's rule on d_k (not in the paper: stated).
R6. Gates: the per-contact check on ring contacts; holes table: no chatter at the centre, energy never rises; cost per ball at a rim not above the
    head's polygon; every non-rim drive byte-identical to the build without the ring, and its cost unchanged.
R7. Author curves (user 2026-12-08, correcting the bundle's first build, which read every curve as PN with straight borders): the exact shape
    (cylinder, cone, sphere, torus) is read where every vertex lies on it within the float band; the flat neighbour's outline follows the fitted
    surface's border curve (as a round hole's region follows its circle), so the two meet on one edge. The PN surface's borders are its edge cubics
    (from the vertex normals), not chords. Every such border is a rim curve: a G1 chain of circle arcs within 2 um, read by R1's line law, the
    neighbour's outline tested against the same chain (one rule). Figure figures/curve_exact_vs_smooth_edge.svg: the lead's first picture; user:
    it does not match the agreed fit (with the neighbour's edge on the curve there is no gap), and a chord-bordered smooth surface is still a polygon
    along its rim.

## 9. After the bundle (lead 26, 2026-12-08; AGREED with the user 2026-12-08)
Principle (user): the features answer one question: given the ball's centre, the nearest point of the surface (its distance and direction).
One path: every mesh, fixed or moving, is built by the one feature build and read by the one read. How a part uses it (its frame, motion, slopes,
stops) is the part's model; the features know nothing of targets, drop targets or bumpers.
The bundle split (runs/2026-12-08-surface-split): [Contact] static_curves (cuts and ring), slide_features (translating meshes), author_curves
(default 0: a 3 mm wall was read as a 40 mm sphere, a launch), [Bumpers] drawn_hosts (bumper base and cap). Each alone against all off: all
three cost more than today's reads; translating meshes froze every ball beside a stand-up target.
Removed 2026-12-11 (user): the triangle read, VPX_FEATURE_COMPARE and the keys static_features, static_curves, slide_features and
drawn_hosts (all default 1): the feature read is the only static mesh read. Every mesh host had a feature object (holes 47, stress 196,
Gorgar 162; runs/2026-12-07-surface-p1/run_count_*); one without is a load fault, never read. A removed key left in an ini is warned.
Plan: 1. prove the read on every mesh kind (fixed meshes, cut rims, bumper base and cap, target meshes): its answer against the true nearest
point on the triangles, differences only where designed (rounded edges, true curves); 2. one path: models hand their mesh to the one build and
read with the ball's centre in their own frame; the separate copies deleted (the translating mesh's own build and triangle read, the bumper's
own body read); 3. cost: the feature read cheaper than the triangle read it replaces (work counts; Gorgar, stress, holes; worst frames);
4. the 750-hit bench and the stress set; a commit per piece on the user's word. Author curves after 3, redesigned.
STATUS (lead 26, end of 2026-12-08; tree wt-bench-2 = 9f7e2682c + runs/2026-12-08-surface-split/s2b.patch, exe VPXBench_s2b):
- Built: a nearest read answers within the radius it is asked for, from the ball's list where complete, else the object's tree (never a farther
  point); a round rim answers on its axis; one list query (CoreSurf::FeatureList); the finder admits every mesh host with features (bumper base
  and cap); stand-up and drop target lists per ball in their own frame (GroupCycleNear, NearList {ids, c0, r}, the part's move bound).
- Strict nearest check (VPX_FEATURE_NEAREST_CHECK, every read against the brute-force nearest face within its radius): Gorgar, stress, holes clean
  except rims (polygon vs circle, under 0.07 mm: designed).
- Open, in order: (1) the stand-up still freezes balls (push-out sees 22 mm inside at a placement; clean with the earlier unbounded read; trace
  first); (2) ring contact on the holes table: 5 halvings, a 0.1 mJ gain, the slope check against an all-off baseline; (3) cost (step 3): hold the
  touching feature, no search per read; ring +77 %, bumper base and cap +8 %; (4) author curves redesign: fit checked against the faces (a 3 mm
  wall was read as a 40 mm sphere), a cheap read; (5) before a commit: the static path onto NearList, mixed line endings in the edited files.

## 10. Ring friction grouped by the touching arc (lead 26, 2026-12-09; DRAFT for review section by section; replaces R5's group per node)
10.1 Why (measured, runs/2026-12-08-surface-split result_col.md, result_turnfix.md): R5 makes every Gauss node its own friction group; nodes
  are 3 per piece of the rim's outline, so a ball sliding on a large rim had 12 groups where the touching arc's normals differ by a few degrees:
  one patch physically. The count follows how the rim is cut, not the physics; each group adds solver rows, and the several-group path's missing
  turn made a step fail (t 12720; with the turn added, smaller, still failing).
10.2 What R5 was for (P6Design 2, paper runs/2026-12-05-p6 E, F): a ball seated in a hole smaller than itself presses points whose normals
  nearly cancel; one Coulomb limit on the NET normal force grips 2.3x too weakly. The capacity must be mu times the SUM of the points' normal
  loads (mu x integral of pressure), not of their vector sum.
10.3 Proposal: the normal law keeps its nodes (3 per piece: the integrand has kinks at piece joins, so the energy needs them). Friction: ONE
  group per touching span (a connected touching arc), keyed by feature and span (grip memory per span, not per node):
  - load N_s = sum_k F_k (scalar sum: the capacity 10.2 asks for); normal n_s = the span's contact normal (-grad D direction);
  - shear stiffness and damper the line law's span totals (ktS and its damper, today's values), one 2-D stretch in the span's tangent plane;
  - twist about n_s: capacity mu sum_k F_k rho_k (rho_k each node's lever from the span's contact point, perpendicular to n_s), the ring's own
    twist law (a point contact's patch-radius twist does not hold on a ring);
  - the span is one contact for the solver: its turn, rows and slopes are the one-group path's, which is exact today (nh 3 own Hessian).
10.4 What it gives up (INFERRED until the paper check): inside one span the slip direction is one vector in one plane; on a long arc (a ball
  seated in a small hole) points slip in different directions (e.g. a ball rolling round inside the rim). The paper check measures it.
10.5 Paper first (new law: the ring's twist capacity, and the span group against per-node friction): ring_core / F's per-node model
  (runs/2026-12-05-p6) as the reference, from the code's own formulas: (a) a short arc on a 30 mm rim, sliding and sticking; (b) a ball seated
  in a 0.9 R hole pushed sideways (grip limit) and spun about the axis (twist limit); (c) a ball rolling round inside a 1.2 R hole. Pass: the span
  group within 5 % of the per-node force and torque limits in (a), (b); (c) reported. Every slope against central differences (ModelStandards 3e).
10.6 Cost: friction groups per ring contact 6-16 -> 1 per span (typically 1-2); the step-3 cost work counts it.
10.7 What it breaks (DevelopmentRules 7): grip memory keyed per node (snapshot hash, kept state) becomes per span: a span that splits or joins
  takes today's parallel rule (P6Design 3.3); a touch where the span set changes mid-step: the join/split rule, energy only falls.
10.8 DECIDED with the user 2026-12-09 (after runs/2026-12-08-surface-split/sizing_friction.md): build the per-span group now in today's engine
  (load, normal, stiffness of 10.3); the ring twist law and the paper check 10.5 are not built now (today's per-contact twist law kept: a ball
  spinning in a small hole is under-resisted, a stated limit). Engine-wide friction per contact is decided with P6's contact identity.
10.9 KNOWN LIMIT (user 2026-12-09: a table design error, not designed or tested for): a hole whose throat is within microns of the ball's
  radius (holes table Hole6: 13.500 mm against 13.494) lets a falling ball touch opposite sides inside one step; the solver halves there
  (1 halving on the holes drive). No rule added.

## 11. Plan step 3: the held-feature read (lead 26, 2026-12-09; DRAFT for review section by section)
11.1 Measured (runs/2026-12-08-surface-split/prof.md, idle machine): contact time per contact cycle features vs triangles: Gorgar 15.7 vs 21.2 us,
  plunger lane 11.9 vs 48.7, stress 55.0 vs 59.4. One feature read 228 / 340 / 446 ns (G / L / S): box pass, region outline, edge cone tests
  over every listed feature (1.1 / 3.9 / 8.7 per read), merge, patch build and the copy into the hit, at every end and mid read of every round.
  Reads are 19 / 18 / 38 % of contact time; friction groups and rows another 22 / 14 / 16 %. AGREED with the user 2026-12-09; the target is
  both parts of a read: the search (grows with the features listed: stress 8.7 per read) and the fixed work of every read (list lookup, outline
  and cone tests, merge, radius, patch build, the copy into the hit: most of Gorgar's 228 ns at 1.1 features per read).
11.2 Principle (P6Design 1 cost rule; EngineDesign 8.2: no search inside a cycle; AGREED with the user 2026-12-09, corrected): the one
  search is the ball's per-cycle list (exists). A step ends at every touch and release (touch prediction, the go-backs), so what presses cannot
  change inside a step: the held features are fixed for all its rounds, each round closed-form arithmetic only, no bookkeeping. Inside a cycle
  bookkeeping happens only at a real event (a touch, a release) and at a hand-over from one feature to the next on the same contact (rolling over
  a rounded edge), where today's friction memory lives per feature: 3a counts these hand-overs.
  3a (now): held features. 3b (after 3a's measurements, designed with the user): P6 contact identity, which removes the hand-over bookkeeping and
  the friction groups and rows (sizing_friction.md).
11.3 Held set (AGREED with the user 2026-12-09): a step holds the features pressing at its start (the step-start read, which runs today) plus
  those touch prediction says the ball reaches inside the step (the step ends there anyway). A trial that needs a feature not held is caught by
  the existing after-step check and the step is redone; counted, target 0. No completeness radius or other new structure.
  Fault found 2026-12-10 (runs/2026-12-09-author-curves/sleeve.md): the read searched the list only within its room, so a ball leaving a
  listed surface past the room got the room's bound (R - Room, normal 0) as its end depth; the chord force ran too long. Rule (AGREED with
  the user 2026-12-10; no redo, no threshold): (a) every piece on the list is measured at its true distance, however far; (b) if the nearest
  listed is within the room, that is exact; (c) else a piece off the list could be nearer (at least the room away): search again on the spot
  only when that can change the push: the end read of a contact pressing at the step's start (the chord uses d1's value), or a room smaller
  than the ball's radius (a piece off the list could press); otherwise no piece can press: the listed distance, or no contact when nothing is
  listed; (d) the room's bound is never a depth. Whether the start presses is passed to the read as an argument.
  After-step check from saved gaps (AGREED with the user 2026-12-10, point by point; runs/2026-12-09-author-curves/brief_aftercheck.md,
  brief_aftercheck2.md): no surface is read after the step. (1) A far item keeps the gap measured at its attempt's start. (2) Fixed surface:
  clear if the ball's move |dA| < every saved gap of its far fixed items (none far: no check); a distance to a fixed surface shrinks no faster
  than the ball moves. (3) A pair: clear if the closing part of the relative move along the start centre line < the pair's gap. (4) A surface
  its part carries: clear if |dA| + PathMotion < its gap; a turning part's lever is rho(P) + dLen/2 + R (the touching point lies within R of
  the ball's centre). (5) Otherwise the travel bound broke: a fault, the step solved again with every item in, its terms logged; a mid-step
  join is the same fault (gap 0). (6) A saved gap is never above the true one: a list read's gap is at most Room(c) - R (ListReach); a
  'not there' stand-in is never a gap. (7) The main far test's travel is the step's share of the list margin's TravelBound (the steps never
  add up past the margin; figure far_test_list_range.svg, user: "Why is X smaller than T? I don't think it ever should be."); the own-speed
  test keeps its step-start inputs, its stored energy from the energy book, and is not used for a ball a part pushes directly (a band cord:
  Part::PushesBall). (8) Every travel limit is end speed x time (TravelSpeed; user 2026-12-11): the exact integral is met with equality in
  free fall, so the solve's accepted precision (an energy stop's leftover 5.9e-10 m/s, runs/2026-12-09-author-curves/step1.md) beat it
  by 8e-14 m; end speed x time is still a true limit and in free fall exceeds the travel by a t^2 / 2 (4.9 um per 1 ms): a measured margin.
11.4 Per round, per held feature, closed form only (AGREED with the user 2026-12-09): a region R - |n.c - d|; an edge the distance to its
  line; a corner the point distance; a ring span today's span sum; a groove today's cylinder. A hand-over inside a step (a ball rolling from a
  region onto its rounded edge: not a touch, so no step end): the held set also takes the held region's edges and corners the ball can reach in
  the step (its move bound); the outline and cone tests run on those 1-3 held features only, never on the list. The answer is the same number
  the full read gives (a check mode compares every read: 0 differences is the gate).
11.5 When the deciding happens (AGREED with the user 2026-12-09): which features a contact holds, how they combine (the merge roles at a
  crease) and its friction membership are decided ONLY after an event: a touch, a release, or a hand-over (11.4). A step that did not start at
  an event carries the last accepted round's result and its held set over (ReadsDesign 3: that round already read them at that position): no
  read, no deciding. Each round updates only the numbers (depth, normal, slopes, the crease's combined depth) in place.
  CHANGED (user 2026-12-11, runs/2026-12-11-cup-cost/heldplan.md): the merge roles are not fixed between events. A ball seated in a faceted
  cup presses ~3 faces at near-equal depth, so the deepest changes from round to round; each round runs the existing merge (MergeBars) on the
  held nodes only (no list, no tests), bit-identical to the full read. 3b moves it to events when it deletes the friction groups. The held set
  has no count limit (user 2026-12-11): it holds every feature that presses or can press in the step. Built so far was one feature only (3a
  pieces 1-2): any count is the missing piece (lead's miss, user 2026-12-11).
  DECIDED (user 2026-12-11, runs/2026-12-11-cup-cost/heldA2.md): the held set is chosen once per cycle from the ball's list (and at a touch
  or release): every listed feature within R + the cycle's travel bound; each round tests and reads the held features only (own validity
  test, formula, MergeBars). The step start is served from the held set; its step-clock entries cover held features only (a listed feature
  beyond the cycle's reach cannot be touched this cycle). Gorgar kicker cup, one resting ball: 175 -> 105 us per contact cycle.
11.6 (AGREED with the user 2026-12-09) Reuse, not new: compact_contact (groupstep.h ~786, 5767, 8362: one face's inside read by the plane's shift from CompactBegin) is this rule
  for one mesh face; it is generalised to held features and its face version deleted (it is off with features today: contactsettings.cpp 235).
11.7 (AGREED with the user 2026-12-09; 50 / 80 ns are the lead's estimates, INFERRED) Targets (each piece measured with the same timers as prof.md): a held flat read under 50 ns, an edge or corner under 80, the read share of
  contact time on stress from 38 % to under 10 %; contact time per cycle on stress well below the triangle read's (today -7 %).
11.8 (AGREED with the user 2026-12-09) Pieces: (1) the check mode (held answer against the full read, counted by kind) with held regions only;
  (2) edges, corners, rings, grooves; (3) the deciding only after an event, carried over otherwise (11.5), hand-overs counted; (4) compact_contact's
  face version deleted. Each: identical ball paths where the
  check shows 0 differences (fp:fast digits aside), the profile table against prof.md.
11.9 (AGREED with the user 2026-12-09) Not covered (DevelopmentRules 7): friction groups and rows (22 / 14 / 16 % of contact time) stay until
  3b, P6's contact identity. Moving meshes (targets) take the same held read through the one path (they only pass their frame): no special
  handling. Piece 1's profile also explains the stress table's 50 % more static reads with features on (prof.md).
11.10 STATUS (lead 26, 2026-12-09; tree wt-bench-2 = 9f7e2682c + runs/2026-12-08-surface-split/held5.patch, uncommitted; backups/ has held3):
  built: held regions (piece 1), open items, held single edges and corners (piece 2), records kept until an event with a rebuild when the radius
  runs low (piece 3). Measured (section timers, idle): every held read equals the full read (check, every Eval field); stress contact time
  32.7 against 47.1 us/cycle with compact_contact 0 (read share 35.5 -> 1-4 %), Gorgar 12.2 against 13.9. Open: (1) the snapshot self-test fails
  (G 319 of 15001: open records' start gap depends on finder state not in the snapshot; a hash reset); (2) the rebuild rule uses the cycle's
  reach, not the step's move (costs stress ~3 us/cycle); (3) piece 4, deleting the triangle compact read; (4) open records holding their nearest
  feature so they carry over too (user 2026-12-09 question). A stress halving at a kicker hole is a solve stall, not a held read (held5.md 3).
  UPDATE (snap3, 2026-12-09): (1) DONE: the snapshot self-test passes on G (0 of 15001; the finder's per-ball record and cycle count saved and
  restored, only under VPX_SNAPSHOT_TEST); tree = 9f7e2682c + runs/2026-12-08-surface-split/snap3.patch. Before a commit: rebase onto the branch
  head (it moved: ea1b1a7a4, b66cc0e84), the 750-hit bench and the stress sets (DevelopmentRules 3), the static path onto NearList, line endings,
  TestingPlaybook 8 for VPX_FEATURE_NEAREST_CHECK and the compact check's classes, compact_contact's comment and default (1).
  Rebuild rule on the step's move (tight.patch, 2026-12-09): FAILED its aim (stress 35.5 vs 32.7 us/cycle; INFERRED: balls with no speed bound
  end their records every step); not taken: wt-bench-2 must be restored to snap3.patch (backups/wt-bench-2_snap3_2026-12-09.patch) first.
  CLOSED (lead 27, count.md, MEASURED on stress): no ball lacks a speed bound (0 records); vTop * h (top speed x time) is 1.76x snap3's bound
  (the cycle's travel, reachS) at a cycle's first step, so tight ended 1.85x as many records. The user kept snap3's rule (2026-12-09).
  DONE (lead 27, 2026-12-09): step 3a committed 6f06b937f; piece 4 (the triangle compact read deleted) 571eb7c1f. Item (4), open records
  carried over, DROPPED by the user: every full read left is 1.0 % of stress contact time (held5.md 4), its ceiling.

## 12. Author curves redesign (lead 27, 2026-12-09; DRAFT for review section by section; replaces R7's fit test and Q1's smooth fallback if agreed)
12.1 The problem (MEASURED, runs/2026-12-09-author-curves/facts.md; 5 tables loaded with author_curves 1: Gorgar, stress, Monster Bash, Fish
  Tales, Twister; 4,505 curve groups on 468 meshes):
  - The fit is accepted on the group's VERTICES only, first of sphere, cylinder, cone, torus within ~0.3 um (coresurfaces.h ~2118). A tube drawn
    as one band of faces has its vertices on two rings at its ends, and any two equal coaxial rings lie on a sphere: the sphere is tried first and
    wins. stress zCol_Rubber_Corner_13: a 0.81 mm tube 82 mm long read as a 40.5 mm sphere (face normals 87 deg off, centroids 40 mm off): the launch.
  - Of 307 groups read as spheres in play, 290 disagree with their own faces (normal over 5 deg or a face point over 0.1 mm off; median 3-31 deg,
    0.3-8 mm). A cylinder or cone matching the faces exists for 273 of the 433 wrong sphere fits. Tori never fit.
  - 3,696 groups fit no shape and are read as smooth PN surfaces; 2,345 of them match no primitive even by their faces.
  - Cost: a PN read box-sorts every patch of the group (up to 1,506 faces), then Newton per nearby patch (inside, 3 edges, 3 corners, up to 16
    iterations each); reach and one-plane shortcuts are lost near any curve. Measured 12-08 (all author curves on vs off): Gorgar 3.2x, stress
    33x, holes table 50x contact cost, steps and rounds equal.
  - Shapes are unbounded: the exact shape is read wherever the PN locator's nearest point is inside a patch (rubbercontact.h ~2476), never
    checked against the group's own extent.
  Not yet known: what the 2,345 unmatched groups are (ramp floors, toys, cabinet parts) and how many a ball can reach.
  User 2026-12-09: not OK with any of it. The build is DELETED (30d39e6bf; R7 and Q1's smooth fallback no longer describe code); designed again below.
12.2 Requirements (AGREED by the user 2026-12-09, A1-A7): what the ball must feel on a curved surface an author's mesh draws with flat triangles meeting at small folds.
  A1. No faceting artefacts: rolling along or inside such a curve, the ball feels no fold between faces (no bumps, no two-contact creases,
      no stiffness that depends on how finely the curve was drawn). Serves physical correctness.
  A2. Never a shape the faces do not show: a shape is accepted only if every face lies on it within that face's own sagitta (derived from the
      face's width and the shape's radius) and each face's normal matches the shape's at the face's centre within half the fold to its
      neighbour. No tolerance picked by hand; the order shapes are tried in does not decide.
  A3. Bounded: a shape answers only over its own faces; past them the neighbouring regions, edges and corners answer, meeting it on one line.
  A4. Cost: reading a curve costs no more than reading the flat faces it replaces: closed form, held like any other feature (11), no search
      or iteration per patch.
  A5. (first draft 'stays the polygon': REJECTED by the user 2026-12-09.) Lead proposal: a curve no exact shape fits (cylinder, cone, sphere,
      torus) is read as its faces with every small fold rounded: each fold a cylinder piece whose radius makes it meet both faces tangentially
      (the largest that fits the narrower face), so the normal turns smoothly, the ball feels no fold (A1), and each piece is a closed-form
      read already in the engine (a rounded edge with its own radius). Within the faces' own sagitta of the curve the author meant (A2).
      Open, for paper: where several folds meet at one vertex (a dome), the blend that joins their roundings.
      Figure figures/author_curve_rounded_folds.svg (lead's picture for the user, 2026-12-09). (AGREED by the user 2026-12-09, after A7)
  A7. (user 2026-12-09: "one fine mesh cripples the table"; detail much smaller than the ball adds nothing to its behaviour.) At load every
      mesh is reduced to the surface a ball can feel: fine detail merged into fewer faces or replaced by a shape, so the work per ball never
      grows with how finely the mesh was drawn. The tolerance comes from the ball (paper): a ball of radius R reaches only depth w^2 / (8 R)
      into a dip of width w, and a change in the surface below what moves the ball's path measurably is not kept. A5 rounds what is left.
      (AGREED by the user 2026-12-09)
12.3 Outline (AGREED by the user 2026-12-09; each step's numbers on paper before any code): at load, per mesh, in order:
  1. Reduce (A7): merge faces while the merged surface stays within a tolerance of the original as the ball feels it (a dip narrower than
     the ball can enter counts only to the depth the ball reaches, w^2 / 8R). The tolerance from the ball: the paper finds the surface change
     that moves a ball's path by a measurable amount, and takes a fraction of it.
  2. Shapes (A2, A3): groups of the reduced faces that bend one way are tested against cylinder, cone, sphere and torus by their faces (every
     face within its sagitta, normals matching); a match replaces the faces, bounded by their outline.
  3. Rounding (A5): every bend left gets a rounding of the largest radius that meets both faces tangentially (its ends at most mid-face).
  Then the read is today's feature read (regions, edges, corners, shapes), each rounded bend an edge with its own radius, held as in 11.
  Open for paper: the joining piece where several rounded bends meet at one corner; the reduction tolerance; the reduction's load time on the
  largest meshes (stress GenieP 7,120 faces, Monster Bash groups of 1,506).
  Tolerance (paper runs/2026-12-09-author-curves/tol.md; user 2026-12-09): over-drawn smooth surfaces reduce with no change the ball can
  measure (10 um, 0.02 deg, rounding keeping directions exact). Fine detail smaller than the ball (a toy's hair, fingers, seams: GenieP,
  genie/genie_front.png) is smoothed to the ball's scale: AGREED by the user ("a ball only touches its bottom 20 mm or so; smoothing is no
  issue"); lead's value 0.1 mm of surface movement (about a 3 m/s hit's depth), confirmed in the reduction paper.
  DECIDED with the user 2026-12-09 (GenieP pictures, runs/2026-12-09-author-curves/genie/genie_facets_front.png): tolerance 0.3 mm (0.1 mm needs
  more faces than the original, 12,654 vs 7,116; 1 mm loses hands and face and breaks the bench's position limit). Each mesh is reduced ALONE,
  never with the playfield or another surface (a joint closing melds them; meshes may move later). Learned: an open author mesh (GenieP: 286
  open edges, open base) needs an inside test of its own (winding number); faces must be sized by local curvature to hold the limit.
  Reduction method (paper P3a, runs/2026-12-09-author-curves/genie/reduce.md, genie_reduce.py; AGREED by the user 2026-12-09, "good enough"; the
  build checks each face at a fixed ~1 mm sample spacing, the fix for the 0.39 mm overshoot, not rerun on paper): (1) the mesh's
  inside by generalized winding number (closes an open base by itself); (2) closing from outside by a sphere of R/2 on 0.5 mm voxels; (3) fine
  surface nets (1 mm); (4) edge-collapse decimation, a collapse refused if any point of a touched face would lie over t from the fine surface.
  GenieP: 4,448 faces (552 below 27 mm), p99 0.285 mm, max 0.39 mm: the check sampled 28 points per face, so long faces overshoot between
  samples; next: samples at a fixed ~1 mm spacing, then max <= t. Engine: a sparse narrow band (memory by surface area, not box: 0.5 mm over a
  400 x 300 x 200 mm box is 1 GB per field) and a fast winding number (tree); load estimate GenieP 2-3 s, a 1,500-face group ~0.5 s (estimated).
  Corner joins (paper P2, runs/2026-12-09-author-curves/corner/corner.md, corner_dome.png; DECIDED with the user 2026-12-09): a vertex whose
  bends all turn one way (convex or concave) is rounded with ONE radius (opening / closing: the largest whose join ends by mid-face; it drops
  below A5's bend radius there), exactly tangent, read as today's plane, cylinder and sphere, plus a cone along a bend whose two vertices have
  different radii. A saddle vertex (ridges and valleys meeting; 77 % of the original GenieP's vertices) keeps a small crease (11-21 deg at
  10-20 deg folds): ACCEPTED by the user, no new read for it. Concave rounding is felt only with a radius above R (the ball touches both faces).
  Shapes kept (DECIDED with the user 2026-12-09, figures/author_cylinder_round_vs_shape.svg): rounding a regular n-gon gives its inscribed
  circle, short of the corner circle by r (1 - cos(pi / n)) (r 20 mm: 12 faces 0.68 mm, 8 faces 1.52 mm). CORRECTION (lead, after the
  user's 12.4 c): the shape's radius is set by the faces, i.e. the inscribed circle, so the figure's '0.68 mm too small' compared with the
  wrong circle; on a regular post rounding and the shape give the same circle. Shapes still give one feature in place of n faces and n
  roundings (one contact, no hand-overs rolling round a post) and handle uneven faceting.
  ORDER (AGREED by the user 2026-12-09; replaces the outline's 1-2 order): fit shapes on the AUTHOR's faces before the reduction (the reduction moves vertices off the shape, so a fit
  after it could not be exact); the reduction and rounding then take only the faces no shape took.
  Round or angular (DECIDED by the user 2026-12-09): the face checks alone cannot tell a box from a cylinder (a regular n-gon's faces sit on
  its circumscribed circle the same way for any n), so the author's intent is read from the bend: a curve drawn with at least 16 sides
  (bends of 22.5 deg or less) is round; fewer sides stay angular (regions, edges, corners as today). Research (lead 27, 2026-12-09; abstracts):
  fits judged by distance AND normal (Schnabel 2007, CGAL), faces grouped by fit error (Cohen-Steiner 2004 VSA); Wu & Kobbelt 2005 recover
  planes, spheres, cylinders and rolling-ball blends from a mesh (our shapes + A5 rounding). Wu & Kobbelt read (lead log): taken: errors over
  whole faces (distance and normal), the least-error shape wins, a cylinder's axis from the curvature directions with an isotropy test (a tube
  curves one way, a sphere all ways); left: a fixed piece count, random seeds, B-spline blends.
  Shapes converted (DECIDED by the user 2026-12-09): cylinders (posts, pegs, tubes) and cones (chamfered cones) only. Spheres and tori are not
  converted: they take the reduction and rounding (a 16-sided curve of radius 20 mm then reads 0.38 mm inside its drawn corners, r(1-cos 11.25 deg)).
  Next: the shapes section in detail, then the code plan, section by section with the user.
12.4 Shapes: cylinders and cones (lead 27, 2026-12-09; DRAFT for review section by section). Reuses earlier decisions: 3f (a curve is a chain
  of 3 or more folds of one sign, each at most 22.5 deg, neighbouring curvatures within 1.5x; the user's 16 sides gives the same 22.5 deg),
  R7 (the flat neighbour's outline follows the shape's border curve, so the two meet on one line), 7.3-5 (a round outline is tested as its
  circle, not its polygon; rim edges press only outside the shape's normal cone), R1-R3 (a convex border is a rim read by the line law;
  a chamfer cone per azimuth), and the existing reads (CurveFootOf: circle, wall, cone; the groove's cylinder and its curvature slope).
  a. Candidates: author faces joined across folds of one sign, each at most 22.5 deg, at least 3 folds, neighbouring curvatures within 1.5x (3f).
  b. Type, from the faces' normals: a cylinder's normals all lie perpendicular to its axis, a cone's all make one angle with it, anything else
     (a dome, a saddle) is neither. The normals' spread decides it (the isotropy test, Wu & Kobbelt): axis = the direction the normals leave
     out; no cylinder or cone when the normals spread in all directions. A cone whose half-angle is zero within the band is a cylinder.
  c. Size: CORRECTED by the user 2026-12-09 ("for cylinders the diameter is determined by the face, not the points"): the radius is the
     distance from the axis to the faces' planes (the circle touching each face at its middle line, as the ball does), not a circle through
     the corners; a cone the same per face along its slant. (a, b AGREED; c as corrected)
  d. Accept (A2), all over the faces, nothing by hand: every face's plane touches the shape along its middle line (measured at the face's
     own middle-line point, within the float band, FitBand; never extrapolated to the axis, which multiplies a vertex's rounding by
     radius / face length: kicker cup cones 9-41x, cupfit.md; user 2026-12-10); every face normal equals the shape's normal there within the band's angle
     (band / the face's smallest height: a vertex moved by the band tilts the face by at most band / that height); every vertex lies outside the shape by its face's own sagitta, within the band. One failure and the faces are not converted (12.3 reduction and rounding take them).
     Every check (fit, ends, neighbours, joins) is measured at the vertices or faces it tests, never carried through the fitted axis to a
     far point; where the axis must enter, its own tilt band (FitBand / h) times that distance is added (kicker cups, lead 2026-12-10).
  e. Bounds (A3): the shape is read only over its own faces: its length along the axis and the arc its faces span (a tube cut lengthwise is
     an arc of a cylinder). Past them the neighbours answer; a flat neighbour's outline follows the border curve (R7); a convex border is a rim.
  f. Read: the existing closed-form curve reads, held like any feature (11); a check mode compares each shape with its faces at load (largest
     face distance and normal angle per shape), the gate for every table. (d-f AGREED by the user 2026-12-09)
12.5 Code plan (lead 27, 2026-12-09; DRAFT for review). One ini key, [Contact] mesh_curves (default 1 while tested; 0 = today's features
  unchanged). Each piece measured against the one before; engine terms gated by the per-contact check (CLAUDE.md 4).
  P1 Shapes: cylinders and cones on the author's faces at load (12.4), read by the existing curve reads; a load check per shape (largest face
     distance and normal angle). Gate: the check clean on Gorgar, stress, Monster Bash, Fish Tales, Twister; stress Corner_13 a 0.81 mm
     cylinder; the 750-hit bench and stress sets no worse than the head; load time logged.
  P2 Reduction: each remaining mesh alone (12.3): inside by a fast winding number, closing by R/2 on a sparse narrow band, fine faces, then
     collapses refused past 0.3 mm (checked at ~1 mm spacing). Gate: every reduced mesh within 0.3 mm of its closed surface (load check), face
     counts and load time per table, GenieP under the original count, stress sets.
  P3 Rounding: bends of 22.5 deg or less rounded (A5), one radius per all-convex or all-concave vertex with cones between (corner joins),
     saddles creased. Gate: the per-contact check on rounded contacts, the bench and stress sets, cost against the head (work counts).
  P4 One path (A6): translating meshes and the bumper's base and cap through the same build; their stress sets.
  The cost run comes once all pieces are in (user 2026-12-09). A commit per piece on the user's word.
  DECIDED by the user 2026-12-09: P1 only (shape fitting). P2 reduction and P3 rounding PARKED ("any modification to meshes feels too
  risky"; to-do 1.69). Scope check (code, lead): every static mesh (playfield mesh, wall, primitive; an upper playfield is one of these) is
  built by the same feature build, and a part's hole is cut in whatever host its key names (meshholes.h: playfield, wall or primitive; ramps
  refused, to-do 13.3), so shape fitting runs on an upper playfield as on the main one.
  P1a BUILT (runs/2026-12-09-author-curves/p1a.md, p1a2.md; uncommitted, p1a2.patch on 30d39e6bf): 263 shapes on five tables, each within the
  float band of its faces; stress Corner_13 a cylinder of 0.8096 mm (its face circle); play byte-identical; load +6-22 ms. Fold curvature
  measured across the edge (the centres' spacing along the edge depends on the triangulation: it split cylinders at diagonal seams).
  KNOWN LIMIT (user 2026-12-09, speak.md): the flat band is set at the world size; a mesh whose own coordinates are larger (a scaled primitive)
  has rounding noise above it, read as tiny bends that split one cone into pieces (Gorgar Primary_speakers: 8 and 25 pieces, out of the
  ball's reach). Pieces of one shape meet smoothly; a piece that fails its check stays faces (a step up to its sagitta). Not changed: a band
  from each mesh's own size would also change flat-region merging on every table. Revisit if a reachable mesh shows it.
  P1b settled with the user 2026-12-10 (the P1b coder's item 0, runs/2026-12-09-author-curves/p1b.md): (1) each shape is read along its own
  axis, which the fit finds (the saved record must keep it; the cut reads assumed vertical); (2) the side comes from the ball's position, never
  the face winding (Q3): centre farther from the axis than the surface is outside (convex), nearer is inside (concave); a thin open tube is
  read from whichever side the ball is on; no special case for a tube narrower than the ball; (3) outside a cone: one point contact by the
  shared law with the cone's curvatures; inside a chamfer: the ring read (R3) as today; (4) an arc under 360 deg ends at the middle line of
  its first and last face, where check d makes that face tangent to it; the faces' outer halves stay flat (a tangent seam, never an edge
  contact) and meet their neighbours at the drawn edges as today (figures/author_halftube_ends.svg). (5) ends: an end square to the axis
  is a circle, read as a cut's rim (R1) with the cap's outline tested as that circle; a shape with an end not square to the axis (its end
  vertices not all at one axial position within the band plus the fitted axis's own tilt band times the radius: band (1 + r / h), h the
  faces' smallest height, as for the normal check, lead 2026-12-10) stays faces, counted in the load log (user 2026-12-10).
  A6. One path: fixed meshes, translating meshes and the jet bumper's base and cap take the same build and read. (AGREED by the user 2026-12-09)
