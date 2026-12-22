# P6 design: one contact per pressing direction, for every surface (DRAFT 2026-12-03, lead 20 sub-session; paper only, no code, no build, no run)

DECISION this document serves: whether P6 (EngineDesign.md 6.5 P6, AGREED with the user 2026-12-03) replaces today's surface handling for EVERY surface kind, shown on paper
to meet every requirement before any code. Review with the user section by section (ModelStandards 1). Nothing here is measured on a P6 build (none exists).

Marks: M = measured (source named); I = INFERRED (my reasoning or arithmetic, shown); OPEN = a question for the user or a paper check.
Code references are today's tested tree, wt-bench\src\physics (committed tree plus the uncommitted compact-contact patch, runs/2026-12-03-compact):
GS = groupstep.h, CS = contactsystem.cpp, CSH = contactsurfacehost.cpp, CSu = contactsurface.h, RC = rubbercontact.h, CMP = contactmovingpart.h.
Sources: EngineDesign.md 2.14-2.15, 3, 6.5 (P6 and its CHECKED note), 7; runs/2026-12-03-macro/p6check.md (items 1-9, a-f); runs/2026-11-22-per-peak/plan.md (1.x, 2.x);
Requirements.txt A-K; ModelStandards.txt 1-3, 6; runs/2026-12-03-compact (results.md, plan.md).

## 0. P6 in one paragraph, and what it changes (AGREED 2026-12-04, with the two changes below)
Changes from EngineDesign 8 (2026-12-04): the step is 8.5's (squash first, per contact, friction inside the solve), not "Newton with the line search and
halving"; the per-cycle query gives way to the kept world (P1, 8.2) where that is built; coplanar faces are merged at load (8.3).

The ball cares about how much it is squashed in each direction it is pressed, not which face does the pressing. For a ball of radius R with centre c and ONE object
(a ramp, a wall, the playfield, a rubber, a part's surface), take the distance from c to every point of the object. Each place where that distance has a local
minimum is a pressing direction: its squash d = R - that distance (a tube adds its radius), its normal the line from that point to c. Where d > 0 the direction is a
contact with its own state (grip stretch, rolling and twist angles, held stiffness radius). A concave corner has two such minima (floor and wall: two contacts). Inside
one face, across a seam between two faces of the same flat or convex region, or round a convex edge, there is one minimum and it moves continuously, so the contact and
its state go with it: no state sits on a face, an edge or a joint. The one extra term is the ridge term: where two pressed minima are joined by a pressed pass (a nearly
flat crease of a faceted mesh, the inside of a bent wire or tube), their energies are combined by the level form already in the code (two peaks less their pass) and
they act as one contact until the pass lets go. A ball found inside something (only after a non-physics event) is pushed out along all its pressing directions at
once, position only, velocity unchanged, every pressing contact of that ball cleared; there is no stored zero any more.

What goes (section 6 has file:line): friction groups, B-lin, link windows, piece memory, per-patch zero, per-term zeros of the hinge unions, union terms as a separate
mechanism, the patch list as carrier of identity, the zero rule at cycle start, the two seat paths. What stays: the contact law (Hertz + layer, damping integral, Mindlin +
Coulomb, rolling, twist), the patch-size step means, push_average, the energy-exact step and Newton, the step rule, the per-cycle query, the level-form arithmetic
(MergeBars' peaks and passes) and the flat-face read of the compact piece.

## 1. Every surface kind: its exact shape for P6 and how its nearest points and normals are found

Rule for the whole section: P6 does not change WHAT a surface is (R3: today's model is the reference); it changes how the contacts on it are found and kept.
"Simplest exact shape" = the shape today's surface already is, read exactly; a smoother shape replaces a faceted one only where the user agrees (OPEN Q1).
Q1 ANSWERED (user 2026-12-04, EngineDesign 8.3): at load connected coplanar faces become one flat surface; a faceted curve becomes its exact shape (cylinder,
ring, extruded wall), radius to the middle of the flat sides; only real creases and real meshes stay pieces.
C6 (user 2026-12-05; runs/2026-12-05-p6/B_c6*): CORRECTION to the bumper / button / plunger rows below: every profile turn is convex, so today's nearest-only
closed-form read (Revolve::Closest) gives the one true contact; nothing is missed. Keep it for revolved profiles, with a load-time check that every turn is
convex; the piece walk is NOT used for them (at the star's tip it finds a false second minimum, up to 2 % energy in deep hits).
COST RULE (user 2026-12-04; section 1 AGREED with it): time spent finding contacts is minimised. Carrying the surfaces within reach from one cycle to the next
(differences only) is KeepDesign's (its section 2). Here: a contact holds its shape and reads it in closed form each round; the piece walk below runs only at events (a
contact starting, a contact crossing onto another piece), never per round, step or cycle; no probe each cycle or step. Each round a held piece checks that the
nearest point is still inside its edges (a few multiply-adds); the carried region covers the ball's largest move before its next refresh (R2). Piece 2's
first test times a carried region against a per-cycle box query (P1's cost reference) per ball on real table data.
Two ways of finding minima, shared by all kinds:
- Closed form, one minimum (the object is convex, or the minimum is unique by its geometry): one contact or none. No search beyond the formula.
- Piece graph (an object made of pieces: triangles, capsule segments, profile segments): each piece gives its own nearest point and depth; neighbouring pieces share a
  feature (a mesh edge or vertex, a tube joint, a profile vertex) with its own depth. The pressed minima are the peaks of depth over this graph, the passes are the
  features where two peaks' regions meet. This is exactly what RC MergeBars (RC:1556) already computes (its nodes RC:1364, peaks and passes RC:1375, level form
  RC:484 FoldSum); P6 keeps that arithmetic and drops everything built on top of it (patches as identity, pieces' memory, zeros).

| Surface (where built today) | Today's shape and read (file:line) | P6 shape | P6 minima |
|---|---|---|---|
| Playfield (PhysicsEngine.cpp:369; holes cut by meshholes.cpp:1369-1384) | triangle mesh, BarsTriangles RC:2291 via CSH:1716-1753 | the same mesh; its flat part is one plane | flat region: one minimum, read by the plane's linear shift (compact read GS:2952, exact, M 0 misses in 524k reads); hole rims: piece graph (rim edges convex, minima per rim edge, passes at rim vertices) |
| Walls (parts/surface.cpp:197-262) | extruded polygon as triangles, BarsTriangles | the same prism (planes) | flat faces as playfield; concave outline vertices: two minima + pass (ridge term when the pass is pressed, a smoothed wall's fine polyline) |
| Ramps, flat and wire (parts/ramphardsurface.cpp:11-56: floor quads + side-wall quads for every ramp type, wire ramps included) | sheets, BarsTriangles | the same sheets | floor + wall corner: two minima (the 69 m/s case); floor creases along the ramp: piece graph |
| Primitives, hit-target static meshes, magnet guide meshes, table edges and glass (parts/primitive.cpp:348, parts/hittarget.cpp:595, PhysicsEngine.cpp:422, 490) | triangle meshes | the same meshes | piece graph; a convex primitive (post) one minimum |
| Kicker cup (parts/kicker.cpp:182-198, kind "kicker") | triangle mesh | the same mesh | piece graph: a seated ball has 2-3+ minima (cup facets), passes at facet edges (joined when nearly flat) |
| Rubbers / rubber rings / posts' rubbers (parts/rubber.cpp:455-465: centreline of the drawn mesh, radius thickness/2) | tube: capsules + joints, BarsTube RC:1882, segments from SegsFor CSH:1550 | the same capsule chain (exact torus arcs OPEN Q1) | outside of a bend: one minimum (the joint sphere is covered); inside of a bend: two segment minima + the joint as pass |
| Cord band (cordfixed.h:3-9, Length 1537) and its posts (PostShape::Probe cordfixed.h:976-994, torus) and plate tube (cordfixed.h:2130-2147, capsule) | not a probe: one closed-form energy of the balls' positions; posts and plate closed form | unchanged | the band is its own model (MS 2d); its torus posts and plate capsule are convex pieces read in closed form: one minimum each |
| Ball pair (GS:6094-6101) | sphere-sphere closed form | unchanged | one minimum |
| Jet bumper skirt, ring, body (bumpergroup.h:238-270, 1215-1230; contactbumper.h:103-130 Revolve::Closest) | surface of revolution, profile polyline, NEAREST segment only (contactbumper.h:115) | the same profile | the nearest points lie in the meridian plane through c: piece graph in one dimension (profile segments, passes at profile vertices); a concave profile vertex gives two minima, which today's nearest-only read drops (I: same fault class as the 69 m/s hidden wall; not recorded on a part) |
| Rollover button cap (buttoncap.h:243-256), plunger tip (plungerrod.h:281-302), auto plunger tip (autoplunger.h:173-195) | revolved profiles, nearest only | the same | as the bumper |
| Auto plunger fork tines (autoplunger.h:160-171) | spheres, closed form | unchanged | one minimum each (each tine its own surface, autoplungerhost.h:174) |
| Flipper bat rubber (batgroup.h:178-193, RC:239-252, Outline::NearestPoint RC:148) | convex 2D outline extruded, z clamped, closed form | unchanged | one minimum (convex) |
| Turntable disc (discgroup.h:175-234) | solid cylinder, closed form | unchanged | one minimum (convex); its edge gap crossed like a seam between two objects |
| Gate, spinner, wire switch (hingegroup.h:98-214 nearest wire; hinge_piece_sum ProbeTerms hingegroup.h:343-456, deleted 2026-12-13 in 79785e5dc; wire shapes wireshape.h:135-214; plates gategroup.h:67-112) | capsule chains + plate triangles; union of terms with joint weights (default on, contactsettings.h:51) | the same pieces in the part's frame | piece graph over capsules, joints and plate triangles; the union's joint term "-(deg - 1) U(joint)" is the level form's pass (p6check 2) and is replaced by it |
| Stand-up face (standupface.h:330-339), drop target (droptargetsimple.h:332-341) | SlideMesh CMP:110-208: triangle mesh in the rest frame, patches, peaks, per-patch zero, link windows | the same mesh in the rest frame | piece graph, as a static mesh (the shared mesh read) |
| Kicker arm (kickerarm.h:9-24) | no surface: the carried ball is a held ball of infinite mass, others meet it by the ball-pair law | unchanged | ball pair |
| None / opto zones (nonezones.h) | no force | unchanged | none |

C12 (user 2026-12-05; runs/2026-12-05-p6/D_c12*): the edge fade's angle is measured against the NEARER of the edge's two faces (the smaller angle), not the
first face found: today's ProbeTriangles (rubbercontact.h:1194-1205) uses whichever triangle wins the nearest test, so the same touch near an edge gets 0.51
or 1.0 of flat stiffness by triangle order, then held for the touch. The radius stays held from the touch's start (reading it live creates energy, C12).
Normals: the unit vector from the minimum's point to c. Curvature for stiffness: the radius at that point (flat face: none, ball radius governs; convex edge or
vertex of a mesh: the edge radius setting edgeRadiusMm, contacthost.h:26, faded over 5-15 deg as today, per-peak plan 2.7; tube: its own radius and bend, RC:505;
profile vertex: its rounding). As today it is HELD from the touch's start (CS:2171-2172, 2238-2243) so the law's energy stays one function during a touch; p6check (a)
asks that the edge's curvature enter continuously: the hold already gives that within one touch (I); a touch that starts on an edge keeps the edge's radius after it
rolls onto the flat (today the same).

## 2. Pressing directions: finding every local nearest point within reach; the ridge term (AGREED 2026-12-05: 2.1-2.5 run at events only (section 1's cost
rule). Rims (2.4's exact-circle case): AGREED 2026-12-05: a round rim is an exact RING contact, one contact, the law summed around the touching arc by a fixed
8-point Gauss sum (runs/2026-12-05-ring: matches the point law where one arc touches, no flip at the centre, energy never rises; the polygon rim never converges
and its ridge-joined sides go soft past ~4,000 sides). Open before its build: the Coulomb sum around the ring; convergence at one step per cycle at rest.
Ring friction (2026-12-05, runs/2026-12-05-p6/E_*, user agreed): the grip and its limit are summed point by point around the touching arc (a single limit on
the total grips 2.3x too weakly in a 0.9 R hole); each point's stretch is labelled by the ring's own fixed angle. Undisturbed at rest at 1 ms: 4 rounds.
OUT OF HOLD (user 2026-12-06, runs/2026-12-05-p6/F-F7): 3 Gauss points over the touching arc (push and friction available as 128 points to 1e-11; twist
-3.3 %), each point's friction force an unknown, exact slopes (ModelStandards 3e), stop on the residual (< 1e-5 N). Left, shared with flat friction (F4): at
rest at 1 ms the grip vibrates (nm) and the solver halves; solved for flat and rim together. A resting constraint (F6-F7) is parked. A ball landing on the far side of a rim is an impact:
the hit rule must start fine steps when a contact's touching arc grows, not only when a contact is born.)

2.1 Within reach. A read at centre c (end or mid of a trial, or the step start) needs every minimum with depth above minus the entry reach (the step start: the gap
the step rule can close, today's StepPieces CSH:1886; end and mid reads: depth above 0 only, as today's near pass "faces within R", CSH:1748-1753).
2.2 Closed-form kinds (plane, sphere, capsule, convex outline, cylinder, torus post): one formula, one minimum (section 1).
2.3 Piece-graph kinds. Per read:
   a. each candidate piece (from the per-cycle list, section 5) gives its nearest point and depth: a triangle by ClosestOnTriangle (RC:763; inside, edge or vertex),
      a capsule segment by its axis, a profile segment in the meridian plane (contactbumper.h:103-130 already computes it per segment);
   b. each shared feature between two candidate pieces gives its own depth: a mesh edge (the mesh's edge links, LinkFaces RC:2148, kept), a tube joint sphere, a
      profile vertex;
   c. sort pieces and features by depth, deepest first, and join pieces through features in that order (union-find, MergeBars RC:1556). A piece that starts a new
      group is a PEAK (a local minimum of the distance); a feature that joins two groups is the PASS between them (the saddle). Ties: pieces before the features
      that join them (BarNode::order RC:1368), as today.
   d. A piece whose nearest point lies ON a feature it shares with a neighbour at least as deep (a face whose foot is on its edge next to a coplanar or convex
      neighbour, a capsule whose foot is its end joint) is not a minimum: it joins that neighbour through the feature with no pass. Its terms cancel anyway
      (U(piece) - U(feature) = 0 at equal depth), so the energy is the same either way; the rule matters for counting contacts and events (3.3): without it every
      coplanar seam and convex edge would read as a pressed pass and restart the grip. A true pass is a feature strictly shallower than the feet of both groups it
      joins, each foot inside its own piece (a concave crease, the inside of a bend). Rounding: equal within the depth noise of the read (I: same tolerance as
      today's tie rule; paper check C9 covers coplanar seams).
   This is the existing code's topology pass; it already finds every pressed minimum of a mesh, a tube and a hinge part's pieces. What P6 changes is what is done
   with its output (2.5, section 3), and that bumper / button / plunger profiles go through it instead of nearest-only.
2.4 Cases:
   - Concave corner (ramp floor and its wall, playfield and a wall face of the same object, a cup's sides): two peaks; the pass is the corner line, farther away
     than both feet (not pressed at play depth): two separate contacts. This is the fault class of the 69 m/s launch (trap MS 6 line 102) and of CenterRamp's
     blended normal (missing slope 0.67 of the normal stiffness today vs 0 with separate contacts, per-peak plan 1.5, M paper).
   - Fold (Rubber2's two arms meeting; the inside of a tube or wire bend): two segment peaks and the joint as pass. A ball resting in the fold has two contacts whose
     sum has a root (the stuck ball of static-group notes:123 came from nearest-only, whose push flipped over 1e-8 m; p6check 1).
   - Crease (two faces at a small angle theta): two peaks while the crease line is not pressed; the pass becomes pressed only when the depth exceeds R theta^2 / 8
     (per-peak plan 2.0, M paper): at play depth 0.6 um a crease under 1.1 deg, in a 50 um hit under 7.8 deg. So only nearly flat creases of faceted meshes and the
     inside of fine polylines ever have a pressed pass.
   - Convex edge or vertex, seam inside a flat region: one minimum (the distance to a convex set is smooth outside it, p6check a). No term, no event.
   - Thin wall seen from both sides: the nearest point is on the near side; past half the thickness it flips to the other side, as today (p6check c; I: only a ball
     already through half the wall, which R2 forbids).
   - Closed corner (three faces): three peaks, edges press only in deep hits (p6check d).
   - Two faces sharing only a vertex: counted once (the pieces meet at a feature), removing today's double count (p6check f, I).
   - Degenerate minimum: a ball centred over an EXACT circle (a round hole rim, a round cup lip) has the same distance to the whole circle, a ring of minima, not a
     point. Nearest-point P6 cannot model a ring contact and an off-centre ball would see its one contact jump side (a fold with no root, trap MS 6 line 110). So exact
     circles are not used for rims; rims stay polygons (today: meshholes cuts polygons, the cup is a mesh): N rim edges give N peaks whose passes (rim vertices) are
     pressed when the polygon is fine, so they join by the ridge term into one contact (I; paper check C13).
2.5 The ridge term (when and its law).
   When: a pass between two peaks of the same object has positive depth (the feature between them is inside the ball's squash). Exact shapes have none; faceted meshes
   and polylines have it at the creases of 2.4.
   Law (the 11-10 multi-contact law, accepted by the user 2026-11-10; level form, RC:484): the joined region is ONE Hertz contact patch whose elastic energy is
   U(peak A) + U(peak B) - U(pass), for more peaks every peak less every pressed pass. U is the law's own energy of a depth, zero at or below zero depth, so the same
   sum holds whether or not a pass is pressed: an unpressed pass adds nothing. Continuity: when peak A sinks to its pass (its region absorbed), U(A) - U(pass) goes to
   0, so nothing jumps; at a birth a peak starts at depth 0. Measured without it (p6check 3, M paper): a shallow notch takes an energy step of 1.23e-4 that does not
   shrink with face size (with it 5e-9); a faceted groove 0.71 vs 0.26.
   Why one contact while joined (not one per peak): every split of one patch's energy between its peaks was tried and jumps somewhere: 17 % of the energy at a depth
   swap, or the force direction at a change of ridge order (per-peak plan 1.6, M paper). Physics: a connected pressed area is one contact patch.
   So: a CONTACT = a group of peaks joined by pressed passes (almost always one peak). Its depth for the law: the level form's depth (the sum's 0.4 power, as FoldSum
   RC:484-502 does today); its normal: the level form's gradient direction; its slope (Newton's): the per-peak Hessian terms already written for peak_slope
   (GS:373, 8544-8708).
   Today's equivalence: the hinge union's joint term -(deg - 1) U(joint) (hingegroup.h:402-409, FoldSum at 430-432) is the same pass term for a joint of degree
   deg (I: on the outside of a bend the segments' and joint's depths are equal at the foot, so the union gives U(joint) once, as the level form does).
2.6 What 2.3-2.5 replace: the patch list as an identity (HitPatch GS:235, pieces PatchPieceList RC:1415, HitPatches CMP:35-64), cut B's one-peak shortcut
   (inside BarsTriangles RC:2291-2340: replaced by the flat-region read and the single-peak case), nearest-only reads of the profiles and of the hinge default path.

## 3. Per-contact state; following the ball across seams; merge and part; push-out

3.1 State of one contact (per ball, per object, per contact; replaces Item::pm, pmMulti, pmEs, pmEr, kStored, kt1, kr1, kw1, kReff, pmLev, dZero, tZero, GS:1144-1165,
   and SurfaceState's zero, tZero, tEnd, pm and the fields after it, CSu:26-40):
   touching, lasting (wt-bench lasting_rule), grip stretch xi, rolling and twist angles ra, the held stiffness radius and bends (reff, kb, ktb), the stored stiffnesses
   the stretch and angles were stored at (today's kStored rule, needed by the patch rule), its point and normal at the last accepted step's end, and the features of its
   pressed passes then (for 3.3). No squash history: the depth is always geometric (the zero is gone, 3.5).
   The item (ball and object) keeps what is per object today: the hit event (first contact to touch), "touching any", the end depth for the energy book (the object's
   level-form energy), the snapshot.
   Storage: a short list per item, first few in place and the rest grown between cycles (the InList pattern GS:243: storage, not a limit; trap MS 6 line 123 forbids a
   cap that drops contacts).
   A new contact's grip stiffness is taken at its PREDICTED depth, not 0 (user 2026-12-05; C4, runs/2026-12-05-p6/B_c4*: at 0 every new contact forces one
   redo; 27 solves on the recorded wire-switch swap step, each wire piece its own contact, the joint never pressed).
3.2 Following the ball across seams: within one object a minimum moves continuously while it lives (it is born at depth 0, dies only by joining at a pass or by its
   depth reaching 0), so a contact is matched step to step by continuity:
   a. one contact before and one minimum group now on the object (the usual case, I: 98 % of static reads return one face or none, EngineDesign 2.15, M T2): the same
      contact;
   b. otherwise each current contact takes the stored contact whose point, moved by the ball's tangential move since, is nearest its own point and whose normal is
      within the angle to the next nearest candidate's half; a stored contact nobody takes has ended (its stretch lost, a loss as today's patch rule); a current one
      no stored contact claims is born (stretch zero).
   This needs no piece ids and no link windows: the ball crossing a whole face in a step (67 of 168 end patches lost memory that way with memory on faces, p6check 7,
   M paper) does not matter, since nothing is stored on the face.
   Energy safety of a wrong match (I): the elastic energy does not depend on matching (it is one function of position); a stretch handed to the wrong contact is turned
   into that contact's plane (length kept) and then put through the patch rule onto that contact's stiffness (force held if it is stiffer), so stored energy can only
   fall. A wrong match costs accuracy only; paper check C9 counts how often it happens.
   Between two objects (a flush ramp lip on the playfield, the disc's edge): two items, two contacts, grip does not pass between them, as today (p6check e). OPEN Q4.
3.3 REPLACED 2026-12-05 (user): the grip is NOT restarted; today's rule is reused unchanged, keyed on contacts instead of piece memory: at a merge the joined
   contact takes each old contact's stretch turned into its plane (length kept) combined by the parallel rule (k1 x1 + k2 x2) / (k1 + k2) per spring, then the
   patch rule onto the new stiffness (GroupMemory GS:9904-9934); the joined stiffness by the level form per term, peaks +1 and the pressed pass -1 (LevelRoles
   GS:9895), equal to the sum when the crease starts to press. Merges are NOT rare on fine meshes (runs/2026-12-05-ring/merge_*: 45-100 per ball-second on 1 deg
   facets, ~2,600 in a 20 mm groove); restarting lost 192 N of grip in a crease hit. The text below is the old 2026-12-03 rule, kept for history.
   OLD: Merge and part (AGREED 2026-12-03: grip restarts at zero, energy only lost; rare: Gorgar 1 join in 63 s, stress 4 joins and 8 splits in 70.6 s, M targets-patch
   results via p6check). Events are changes in the set of CONTACTS (connected pressed regions, 2.5), never in single peaks: a peak born or absorbed inside a joined
   contact (a ball rolling along a finely faceted concave floor, each facet's foot entering and leaving) changes nothing. A merge: two contacts at the step's start
   are one at its end (a true pass between them, 2.3d, became pressed). A part: one contact at the start is two at the end (that pass let go). A new contact whose
   pass to an existing one was not pressed at the start is a birth (stretch zero; the existing contact keeps its state). The step-end check compares the true passes
   of the start and end reads (features are mesh edges or joints: identity of geometry, no state kept on them). On merge the joined contact starts with zero stretch
   and angles; on part both contacts start at zero. The lost spring energy is booked as a loss. This replaces today's parallel-spring join / split rule
   (per-peak plan 2.4), B-lin (52d32b261) and the memory read through pieces (GroupMemory GS:7184).
   A merge or part inside a step: the level form keeps the elastic energy continuous through it (2.5); the grip restart is applied at the accepted step's end, as
   today's patch events are applied at step ends. The step rule's ridge entries (today GS rule +10, CS:2199-2227) end a step near a pass about to press or let go,
   so the restart happens close to the true time (I).
3.4 The patch-size coefficients (shear Kt ~ a, rolling and twist ~ a^3, their dampers) of one contact: today's step means over the depth path (patch_path,
   PatchMeans GS:1511, contactsettings.h:50) on the contact's own depth. A joined contact: the level form's size (each peak's term less its pass's, per-peak plan
   2.4b) at its start and end depths with today's means per term; the patch rule between them only loses energy. The exact per-term cut times of plan 2.4b are NOT
   built: with the grip at zero at every merge and part their only effect is accuracy inside rare joined contacts (I; paper check C8).
3.5 Push-out of a ball found inside (AGREED 2026-12-03, replaces the zero rule).
   Found inside means: at a cycle's start, at engagement, or after a move outside physics (script placement, CreateBall, a kicker offset, a part moved by animation, a
   fault), some contact of the ball is deeper than the last accepted step left it (a kept contact: its end depth; a new one: 0). Today this is the zero rule
   (SetShapeItem GS:2682-2706, the cycle-start raise CS:2887-2935, per-patch zeros, term zeros) and two seats (SeatAtTouch CS:4550, SeatNoPast CS:4660 used by
   EngageImpl and PushOutAtStart CS:5216).
   P6: the ball's centre is moved by the shortest move that brings EVERY contact of that ball, on every object and every other ball, back to its allowed depth at once
   (each contact a half-space along its normal; a few planes, solved exactly in 3D; re-read and repeat while the reads move). Position only; velocity and spin
   unchanged, so no kinetic energy is added; every pressing contact of that ball cleared (stretch, angles zero) and its touch restarted. Nothing is stored as squash:
   the energy book sees the ball at its new place with what it really holds there.
   Against the recorded push-out faults (paper check C7): along the velocity (overlap grew 55 -> 169 um, left at 4.5 m/s; UCD:113-115) - P6 never moves along the
   velocity; along one tilted normal into another surface (1.95 mm into the playfield, 109 J, 34 m/s; trap MS 6 line 101) - P6 moves against all contacts together,
   the playfield included, so it cannot push into one to leave another; one zero per object (BigRamp1: found 0.45 mm in the floor, sank 0.40 mm into the wall with
   no force; p6check 9) - no zero exists, the wall pushes at once.
   Two balls found overlapping (both created by script, a trough): both balls move, split by mass, in the same solve (I; today a pair takes a zero, SetPairItem
   GS:2740). The overlap replay is deleted (to-do 38, user 2026-12-06: never fired); CheckOverlaps only warns
   (a free ball inside a moving part is a fault whose cause is fixed). Push-out acts only where no clean past exists. A ball that cannot be pushed out (squeezed between two things closer than its diameter, which only a non-physics move can cause): OPEN Q3.

## 4. How the energy-exact step uses it; friction, rolling, twist; what is unchanged

4.1 The step itself is EngineDesign 8.5 (AGREED 2026-12-05: section 4 keeps only what each contact hands the step; 4.2-4.6 agreed, C10 and C15 open).
4.2 Elastic energy per item (ball and object): the sum over its contacts of each contact's law energy (a single peak: U(d); a joined contact: its level form).
   The discrete gradient stays per item, as today (one exact difference V(end) - V(start) of the item's total, one gradient at the mid read summed over its contacts,
   the Gonzalez correction along the move; GS end + mid reads, BCD 3). So energy is exact for the item whatever contacts are born, merge or part inside the step
   (the item's energy is one continuous function of the ball's position, 2.5).
   A difference from today (I, paper check C10): today one object with two separate patches takes the law on the level-form merged depth of the whole object (plan
   2.5a "one energy per object"); P6 takes each contact's own law energy and sums. For pure Hertz both are the same (U ~ d^2.5); for the layer term they differ. The
   size of that difference is the R3 check.
   C15 (user 2026-12-05; runs/2026-12-05-p6/D_c15*): each contact takes its OWN chord and its own Gonzalez correction (EngineDesign 8.5), not a share of one
   per item: a share makes a contact born after mid-step push 45 deg off its own normal (today's merged item: 45 deg, 5-14 with push_average); per contact 0.
   C10 MEASURED (runs/2026-12-05-p6/D_c10*, user agreed 2026-12-05): per contact against today's merged law, rubber V-hits: peak force 7-33 % lower, 3-23 %
   deeper, exit 2-7 % of entry faster, off-axis exit direction 2-35 deg; today's merged law turns singular at 0.76 of the layer, per contact stays finite.
   Pure Hertz: the stored energy is the same, but the damping on the merged depth is 2^0.4 = 1.32x the per-contact damping in a symmetric pair (exit 1-7 %).
   Go-forward (user 2026-12-05): the core uses per contact (two touches on one rubber are on different arms, a ball radius apart against sub-mm patches:
   independent); the bench lists rubber V and fold hits as an expected change from today, judged on energy and stability, not failed for differing.
4.3 Rows (Newton's slope): each contact's own normal and its own Hessian (a face's inside: none; an edge or vertex: the turn about the edge or point, today's
   OnePeak form RC:1388; a joined contact: today's peak_slope terms). Because each contact has its own normal, the slope the merged normal left out (0.67 of the normal
   stiffness at CenterRamp; 48 failed solves in 70 ms, plan 1.1-1.2, M) is in the rows by construction.
4.4 Friction, damping, rolling, twist: per contact, on its own normal, its own load (its elastic force at the mid read plus its damping), its own Coulomb limit mu N,
   its own stretch and angles. This is today's per-group computation applied to contacts that need no grouping: FrictionGroups (GS:6746) found which patches belong
   together at the start and end; P6 contacts carry their identity (3.2), so the grouping step is gone. Where the Gonzalez correction of 4.2 is shared among an item's
   several contacts for their loads: today's rule kept (OPEN, paper check C15 confirms what today does and that the loads stay continuous).
4.5 The flat-face read (compact contact, built, M exact): a contact whose minimum is on a face's inside reads its end and mid depth by the plane's linear shift while
   the trial stays over the face and short of every other piece's gap (GS:2889-2960, 5348-5364). Under P6 it covers every flat-region contact, not only "one face, one
   patch, no peaks" (GS:2889 conditions): the patch work it skipped no longer exists for anyone.
4.6 Removed from Eval (GS:7656-7800 and their rows 8275-8394): friction groups, B-lin per group (GS:6975), link windows (GS:6507), group memory (GS:7184), the
   per-patch zero (ZeroHit's patch and term branches GS:5961-6025, PatchZeroItem GS:2235, FirstSightPatches GS:5746), the union terms' zeros and floors (GS:1167,
   1232-1240, 2370-2393, 3423-3434).

## 5. Search: how candidate surfaces and pieces are found
AGREED 2026-12-05 (user): candidates come from KeepDesign (P1: each ball's carried region, kept and updated by differences; P2 across steps). P6 takes the
pieces it is given and finds the contacts on them (sections 1-3); it does no search of its own. 5.1-5.3 below are today's search and history only.

5.1 Today (EngineDesign 2.5, 2.7, 2.15): per cycle, each ball's one static query out to its energy reach (FinderQuery CSH:3187) gives each mesh object's faces
   (SurfaceContact::qFaces CSu:83); tubes their segments (SegsFor CSH:1550); parts their cycle lists (GroupCycleNear). Per read: the inside check (FinderInside
   CSH:3243), the measurement table (FinderTable CSH:3380), the near pass (NearLists CSH:322), then the bars and patches. Per read cost (T2, M, end / mid): total
   0.252 / 0.213 us, of which near lookup 0.110 / 0.093, patch build 0.055 / 0.044, face distances 0.030 / 0.027; 1.49 faces visited per read.
5.2 P6 keeps the per-cycle query (one per ball per cycle, R5 of the finder requirements; a miss is a fault, so the inside check stays) and the near pass (it is what
   keeps reads at 1.49 faces). It replaces: the patch build and piece lists (5.1's 0.05 us per read), StepPieces' separate step-start lookup (CSH:1886: the same
   minima pass at the step start, run out to the entry reach, gives the unpressed minima as entries and the passes as ridge entries), link-window lookups
   (LinkWindows CSH:2238, LinkWindowsMesh RC:2255), cut B. Tubes get arrival entries from the same pass (today ArrivalS never runs for tubes, plan 2.7 F6, M).
5.3 With P1 later (kept world): P6 needs only "the pieces of each object within reach of the ball"; who keeps that list (rebuilt per cycle today, kept and updated by
   differences under P1) does not change P6. The flat-region read already reuses a step's read across rounds; under P1 a contact on a flat region could be carried
   across steps and cycles while its region holds (I; for P1's design).

## 6. Where the code goes
REWRITTEN 2026-12-05 (user; EngineDesign 8.9): P6 is core code, built alongside today's engine behind the core's own switch; today's engine is not changed
and stays the reference (R3) until the core is accepted.
- Core, new: the surfaces at load (EngineDesign 8.3: connected coplanar faces merged into planes with outlines; faceted curves fitted to exact shapes, radius
  to the middle of the flat sides; round rims as ring contacts; real creases and real meshes kept as pieces); the contact list per ball and object (3.1);
  the pressing-minima walk at events (sections 1-2); the ring contact (2, runs/2026-12-05-ring); push-out (3.5).
- Core, moved from today's code (one code, not copied): the law (contactlaw.h, piece 1); MergeBars' ordering and union and the level form (FoldSum, LevelRoles
  GS:9895) for the ridge term; GroupMemory's parallel rule and the patch rule for merge and part (3.3, GS:9904-9934); ClosestOnTriangle and LinkFaces' edge
  adjacency; Revolve::Closest's per-segment part; the compact flat-face read.
- Core, not built: friction groups, B-lin, link windows, piece memory, per-patch and term zeros, union terms, cut B, the per-read near pass (KeepDesign
  supplies candidates).
- Today's engine: nothing deleted until the core is accepted; then the 6.3 list below goes (DevelopmentRules 6), less what moved.
The 6.1-6.4 text below is the pre-core plan (2026-12-03), kept for its file:line lists.

6.1 Setting: [Contact] pressing_contacts (default 1 while tested; 0 = today's path), beside compact_contact (contactsettings.cpp:153, contactsettings.h:56,
   GS Settings beside compactContact GS:567-569), written to the log, reloaded like its neighbours (MS 2g). On 1 the keys hinge_piece_sum (retired 2026-12-13, 79785e5dc) and compact_contact are
   not read (their work is P6's). When accepted: the 0 path is deleted (DevelopmentRules 6) and the two keys join the retired list (contactsettings.cpp:39).
6.2 New or rewritten (one shared code for every kind):
   - RC: one "pressing minima" read for piece graphs (meshes, tubes, profiles, hinge pieces), built from today's ClosestOnTriangle (RC:763), ProbeTube's segment part
     (RC:596), Revolve::Closest's per-segment part (contactbumper.h:103-130) and MergeBars' ordering and union (RC:1556), returning a contact list (per contact: depth,
     normal, point, peaks and pressed passes with their depths and normals) and the unpressed minima as entries.
   - GS Hit (GS:308-330): the contact list replaces nt / t (terms), np / pk (peaks), npat / pat, npc / pc / pd (patches and pieces); ne / en (entries) stay.
   - GS Item (GS:1134-1165): the per-contact list of 3.1 replaces pm and the memory fields, dZero and tZero.
   - GS Eval: the law and rows looped per contact (4.3-4.4); the item's elastic total and its Gonzalez correction as today (4.2).
   - GS Accept (GS:10423, memory at 10500-10532): each contact's state kept; matching (3.2) and merge / part (3.3) at the step's end.
   - CS SurfaceShape::ProbeSeg / ProbeStart (CS:2195-2280): fill the contact list; parts' GroupProbe (section 1 rows) fill it through the same writer.
   - CS one push-out (3.5) replacing SeatAtTouch, SeatNoPast and the zero paths; called at engagement, cycle start and PushOutAtStart.
   - CS carry in / out (CS:2861, 3707-3793): the per-contact list in place of pm, tZero, tEnd.
6.3 Removed (on 1 not run; deleted after acceptance):
   - Patch identity and memory: PieceGeo, PieceData, PatchPieceList, PieceMem, RidgeStart (RC:1398-1453), FillPatchPieces / AllPatchPieces (RC:1508-1536), HitPatch
     (GS:235), HitPatches (CMP:35-64), Item::pm..pmLev (GS:1144-1152), SurfaceState pm..pmC (CSu:34-40), CS:2357-2358, 2704-2705, 3733-3734.
   - Friction groups, B-lin, group memory: FrictionGroups (GS:6746), BLinGroup (GS:6975), GroupMemory (GS:7184), gStart / GmRead (GS:7255-7256), Eval's group section
     and the group rows (GS:7656-7800, 8275, 8394).
   - Link windows: Shape::LinkWindows (GS:413-416), its use (GS:6507), CS:2177-2183, CSH:2238-2322, LinkQuadRoots / LinkWinPt / LinkWinSeg (RC:1805-1880),
     LinkWindowsMesh (RC:2255), LinkWindow (RC:1462), SlideMesh's link windows (CMP:164-181).
   - Zeros: Item::dZero, tZero, TermZero, FloorJointZeros (GS:1153-1185), PatchZeroItem (GS:2235), FirstSightPatches (GS:5746), ZeroHit's subtractions
     (GS:5961-6025), PatchZeros / ShiftedBars / ZeroPatch / PieceZero (RC:1686-1790), GroupPatchZero / PatchZeroOn (CS:1830-1848, 2733; CMP:74; standupface.h:349,
     droptargetsimple.h:342-348), the cycle-start raise (CS:2887-2935), SeatAtTouch (CS:4550), SeatNoPast (CS:4660); SurfaceState zero, tZero, tEnd (CSu:26, 30-31).
   - Union terms: ProbeTerms and TermPatches (hingegroup.h:343-456, 496-560), HitTerm / HitTerms (GS:208-224), term energy (GS:1232-1240), frozen-frame terms
     (GS:2370-2393), term arrival (GS:3423-3434), the term rows (GS:7750-7764 and the term branches in 8480-8784), CS:2926-2928, 3708, 3777; the setting
     hinge_piece_sum (contactsettings.h:51) and the nearest-wire default path (hingegroup.h:98-214, its deepest-wire loop 134-152).
     DONE 2026-12-13 for the wire terms (79785e5dc: union terms, term rows, term arrival, nearest-wire path and hinge_piece_sum deleted).
   - Peaks as a separate Hit list and push-average's one-peak record: folded into the contact list (GS:225, 321; RC:1375-1395 stay as the contact's slope terms).
   - Cut B (RC:2291-2340 region) and StepPieces' own lookup (CSH:1886-2237: replaced by the minima pass at the step start).
6.4 Kept: Elastic and the law (GS:1263; RC ContactCore RC:299), PatchMeans (GS:1511), the level-form arithmetic (FoldSum RC:484, MergeBars' ordering and union),
   ClosestOnTriangle, LinkFaces (RC:2148: the mesh's edge adjacency and fold flags), the finder (CSH:2842-3700), the compact read (GS:2872-2960), the path tests
   (CSH:1792), the cord model (cordfixed.h), the ball pair, every part's own model.

## 7. Requirement by requirement
UPDATED 2026-12-05 (user; these override the lines below): R1 and 7.4 item 6: merges and parts carry the grip by today's parallel rule and patch rule (3.3),
energy only falls; no restart. R2 and F1: round rims (holes, saucer and kicker lips) are exact ring contacts (2), not excluded polygons. R3: joins are frequent on
fine meshes (merge_*: 45-100 per ball-second on 1 deg facets), so the bench includes faceted ramps and grooves. Traps 7.3 add: the polygon rim that never
converges and the ridge term going soft on fine polygons (ModelStandards 6, 2026-12-05): covered by the ring contact.

7.1 Engine requirements (EngineDesign 6.1):
- R1 energy only through drives: elastic energy is one continuous function per item (2.5, 4.2) and the discrete gradient keeps the step exact; grip restarts only lose
  (3.3); push-out moves position only (3.5). OPEN Q3 (squeezed ball). Every object by its own physics: per-contact law on its own normal (4.4).
- R2 no pass-through, sinking, overlap, stuck ball: every minimum is a contact (the hidden wall, the fold, the rim; 2.4); push-out instead of a zero that let a ball sink
  into a wall (3.5). Stuck: the fold has a root with two contacts (C3); degenerate circles excluded (2.4).
- R3 today's outcomes: same surfaces, same law, same values (section 1, 4.1); differences: per-contact law vs object-merged law on the layer term (C10), grip restart
  at joins (rare), contact matching (C9), profiles' second minimum (bumper, button, plunger) where today reads the nearest only. Judged on the bench (section 8).
- R4 settles, smooth: no state jumps at seams (3.2); the ridge term keeps creases smooth (2.5).
- R5 events: the hit event per item, first contact (3.1); unchanged timing.
- R6 cost: section 8, cost per contact.
7.2 Requirements.txt:
- A1-A11 cord: the band is its own closed-form model (cordfixed.h), unchanged; its posts (torus) and plate (capsule) are convex: one contact each, read as today.
  A8 (no EnergyStep, no stock, shared path) as R1. A10 (posts, plate and other rubbers by the same law and code): kept, the posts use the same contact list.
- B1-B5 piles: each ball-ball and ball-surface contact is one contact (unchanged law); a pile ball in a concave corner gets its two contacts (B4.3 right forces);
  no zero, push-out only after non-physics moves (B4.2 no sinking). B5 soft contacts stay on the spring law. Cost B1-B2 unchanged except the per-round saving (section 8).
- C1-C7 switches: wire switches through the hinge piece graph (section 1); C6's resistance comes from the switch model, unchanged; the wire's bend inside and the
  deepest-piece swap (45-59 Newton rounds, peak 12852 us/ms before per-piece terms, p6check 2, M) are covered: each pressed wire minimum is its own contact, joined
  by its joint pass when pressed (C4).
- D1-D14 jet bumper: the model unchanged; the skirt, ring and body read through the profile piece graph instead of nearest-only (section 1): D5 (a pinched ball
  squirts out) gains the second minimum where the ring and skirt or body profiles form a concave corner (I). D14 unchanged.
- E1-E6 gates and spinners: hinge pieces through the piece graph; E4 (no energy at any angle): per-contact law, exact step (4.2).
- F1-F10 kickers: F1 (rests by contact, no snap) - the cup's 2-3 facets are separate contacts, joined at nearly flat facet edges (2.4); F3's cup mesh unchanged; F10
  virtual kicker unchanged (no surface). F4 "an offset that starts the ball inside something falls under the overlap rule": now the push-out (3.5).
- G1-G11 stand-up targets: the face mesh through the shared mesh read in its rest frame; G7 (resting ball, pinched ball squirts out) as R2; per-patch zero and link
  windows removed (6.3).
- H1-H10 plungers: tip profile through the piece graph; H5a (a resting ball stays put) and H5d (lane groove unchanged) as R2/R3.
- I1-I15 drop targets: as stand-ups; I7 (the slot is a real hole, crossed as the turntable edge) two objects, as today; I8 (a ball over a rising target is pushed
  through the contact law, never left inside): the rising target is a drive, its contact grows by the law, no push-out (I: a drive moves it, not a non-physics move).
- J1-J8 touch prediction: entries are the unpressed minima of every kind (5.2), tubes included (today none, plan 2.7 F6); J6 moving surfaces unchanged.
- K1-K10 long steps: K10 several contacts at once (corner, pinch, pile, part on its stop) - every pressing direction a contact, taken together in one solve. K1-K9
  unchanged by P6 (step rule, hits), except that the per-round cost falls (section 8).
7.3 ModelStandards traps (section 6, by line):
- 102 nearest face only (69 m/s): covered, every minimum. 110 fold with no root: covered (C3), circles excluded. 101 seat along a tilted normal (109 J): push-out
  against all contacts at once (C7). 105 stock ball-ball move: not used. 112 trigger Collide moved a ball: not a surface question (stock off). 114 state outside the
  snapshot: the per-contact list lives in the item and the kept state, both in the snapshot (C14: snapshot self-test). 118, 119, 126 a kept read / kept state used by
  another shape or kind: the contact list is written whole by every read (no field left from an earlier read; I) and no kind has a state another kind must set
  (no end depth per part any more). 123, 135 limits: storage grown, no cap (3.1). 125 slope near rounding: the joined contact's level form near a pass at the noise
  floor is the existing peak_slope form (no new chord). 133 touch watched only for positive gap: entries include every minimum within reach. 138, 139 a total that
  closes is not a right book: the book reads the same per-contact energies the step stores (one function, 4.2). 149 slope against the textbook, not the solver:
  paper checks C1-C15 are built from the code's own formulas with finite differences (CLAUDE.md 4).
- 85, 86, 87, 88, 89, 92, 93, 94, 95, 96, 97, 98, 99, 100, 103, 104, 106, 107, 108, 109, 111, 113, 115, 116, 117, 120, 121, 122, 124, 127, 128, 129, 130, 131-132, 136,
  140-148, 150-153: not touched by P6 (part models, step rule, books, test practice); the law that carries 99, 100, 104, 106-109, 127 is unchanged.
7.4 p6check faults (runs/2026-12-03-macro/p6check.md):
1 patches (hidden wall, Rubber2 fold, hole rim): covered (2.4). 2 unions (wire piece swap): covered; the joint term is the level form's pass (2.5). 3 levels (notch,
groove): covered by the ridge term (2.5). 4 peaks (CenterRamp blended normal): covered by separate contacts (4.3); inside a joined contact the peak_slope terms stay.
5 friction groups: covered (grip per contact, 4.4). 6 B-lin: replaced by the grip restart at merge / part (3.3); joined-contact stiffness OPEN C8. 7 link windows:
removed, matching by continuity (3.2). 8 piece memory: removed. 9 per-patch zero: replaced by push-out (3.5). a convex edge stiffness: held radius (section 1).
b shallow crease: ridge term. c thin wall: as today. d closed corner: three contacts. e grip across a seam between objects: OPEN Q4. f vertex double count: removed.

## 8. Paper checks before code; bench and cost after
C14 (user 2026-12-05; runs/2026-12-05-p6/C_c14_snapshot.txt): the core's snapshot self-test hashes EVERY per-contact field (today's hash, CS:5593-5673,
misses lasting and the held stiffnesses kt1, kr1, kw1, kReff) and covers steps with a ball on a band (today skipped, CS:5762). Today's test left as it is.
STATUS 2026-12-05 (user agreed): C1 covered (runs/2026-12-04-core chk3_*: crease, ridge term); C9 covered (runs/2026-12-05-ring merge_*); C5, C13 replaced by the
ring contact; C8 settled by reusing today's LevelRoles and parallel rule (3.3). To do before the build: C2, C3, C4, C6, C7, C10, C11, C12, C14, C15. Bench judged
against the core's switch off. The cost estimate below is OBSOLETE (sized on today's 1.6 us per contact-round): P6's cost in the core is a held shape's
closed-form read per round plus the walk per event, measured in build piece 2.

Each paper check is a model built from the code's own formulas, every term against finite differences of that model (CLAUDE.md 4; trap 149); the brief names the
file and its numbers. None is done.
- C1 Level form continuity: shallow notch and faceted groove (p6check 3 cases): energy step at birth, merge and death under 1e-8 relative (today's level form 5e-9),
  force continuous; FD of the joined contact's slope.
- C2 Concave corner: CenterRamp floor 0.61 um + wall 0.001-0.36 um (plan 1.1): two contacts, the slope the merged normal missed (0.67) now 0; a 1 ms step converges
  in today's round count; the 69 m/s ramp case (ring-launch/case_ramp): both contacts found.
- C3 Fold: ball at rest in Rubber2's fold (two tube arms) and inside a bent wire: a root exists, no push flip over 1e-8 m, grid of resting balls (mk_grid.py, trap 110).
- C4 Wire switch: the recorded piece swap (piece 5 -> 0, normals ~100 deg): each pressed wire minimum's own contact, rounds per step against 45-59.
- C5 Hole rim polygon: second rim edge kept (the cut-B case, 0.77 of the first's energy); a ball centred over a fine polygon hole: joined contact, smooth.
- C6 Profiles: bumper ring + skirt + body, button cap, plunger tip: where a concave profile vertex is within reach of a ball, and the force today's nearest-only read
  leaves out (I: may be none on today's profiles; if none, the profile change is cost-neutral).
- C7 Push-out: the three recorded cases (55 -> 169 um along velocity; 1.95 mm tilted normal, 109 J; BigRamp1 floor 0.45 + wall 0.40 mm): all depths at or below their
  allowed depth after the push, kinetic energy unchanged, no other contact deepened; two overlapping balls.
- C8 Joined contact stiffness: the level-form size at start and end with means per term against plan 2.4b's exact cut-time average; energy only falls; the force
  error inside a joined contact (plan 2.4b measured 11 / 4.6 / 16 % jumps for roles held over a step).
- C9 Matching and events: random rolls over faceted meshes (plan 2.2's slideoff cases, triangles smaller than the move): how often 3.2 matches wrongly; stored energy
  never rises; zero merge / part events on coplanar seams, convex edges and along a finely faceted concave floor (2.3d, 3.3); events only at true passes.
- C10 Per-contact law vs object-merged law on the layer term: two separate contacts, the difference in force and rebound against today's 1 us reference (R3).
- C11 Flat-region read: already measured (0 misses in 524,288 reads, compact results 2); extend to every flat-region contact.
- C12 Edge stiffness: a touch starting on a 1 mm edge (0.51 as stiff as a flat, p6check a) and rolling onto the face: energy continuous with the held radius.
- C13 Degenerate minimum: ball centred over a round hole polygon and in the cup: N peaks joined, no root problem.
- C14 State in the snapshot: the per-contact list saved and restored whole (snapshot self-test, MS 5b) - a code check, then bench.
- C15 Loads per contact with the item's Gonzalez correction: what today does, continuity at a contact's birth.
Bench after (one build, CLAUDE.md 4; caps set by the lead): Gorgar load (failed steps, depth warnings, stuck balls, cost); the 750-hit accuracy bench (under 1 mm at
the next contact, judged against pressing_contacts 0); the three drives MB / FG / BC (cost per step, VPX_EVAL_PROF); the stress table; snapshot self-test 0
differences; energy steps and GROUP_STATS on (compact results 9 missed them). Deterministic work counts compared, not wall time (trap 142).
Cost per contact (all I from M tables; nothing measured on P6):
- Today per pressed static contact per Newton round (its sections and reads; compact results 5, M): MB 1.641 us (0.0 compact) / 1.462 (compact on), FG 1.675 / 1.489,
  BC 2.301 / 1.926. Of a touching contact per Eval: patch groups 0.31 / 0.25 us (MB / FG), rows 0.24 / 0.26, rolling 0.12 / 0.11, tangential 0.10 / 0.11, Hertz
  0.045 / 0.055, damping 0.044 / 0.050 (EngineDesign 2.14, M). Per static read: patch build 0.055 / 0.044 us end / mid (2.15, M).
- P6 removes for every contact what compact removed for 28-86 % of them (compact results 6, I there): patch groups and patch build; the flat-region read for every
  flat contact. Estimate: per contact-round about 1.64 - 0.31 x 0.72 (groups, contacts compact did not reach) - 0.1 (patch build, end + mid) - 0.5 x (share of
  flat contacts compact did not reach, unknown) = 1.0-1.3 us on MB (I), against 1.46 today with compact. Per step MB 7.8 -> ~7.0-7.4 us (I: -5 to -10 %); the 15-20 %
  ceiling INFERRED for full coverage (EngineDesign 6.5) is the upper bound. Plus: the per-attempt law[] copy of each Item no longer copies a memory vector
  (EngineDesign 2.12; its cost not measured).
- New costs: a concave corner is two contacts with their own rows (today also two friction groups: about equal, I); the step-start minima pass out to the entry reach
  replaces StepPieces (about equal, I); push-out only after non-physics events (rare: 0 replays and a few editor balls in today's runs, EngineDesign 0b, M).
- P6 alone does not meet the budget (EngineDesign 7.0): it cuts the per-round cost; P2 and P3 cut the rounds and steps.

## 9. Open questions (for the user, one at a time)
Q1 Exact smooth shapes where today's surface is a polyline approximation (rubber centrelines as arcs, smoothed wall outlines as splines, faceted metal posts as
   cylinders): better physics and no ridge terms, but today's model (the R3 reference) uses the polylines. Proposal: keep today's shapes; decide per kind later.
Q2 Wire ramps collide as flat sheets today (ramphardsurface.cpp:26-46); EngineDesign 7.1 row 11 assumed wires. P6 keeps the sheets unless the user asks for wires.
   ANSWERED 2026-12-05 (user): wire ramps become wires (exact cylinders along the path, held shapes), correct physics over old results (CLAUDE.md 3); their own
   later piece after the static surfaces, first a paper check of a ball on two rails against today's sheet (path, speed loss, cost).
Q3 A ball that cannot be pushed out of everything (squeezed tighter than its diameter by a non-physics move): proposal: move to the least stored-energy place and book
   what is left as script / animation drive work with a notice (rule 8), not a zero.
   ANSWERED 2026-12-05 (user): the push-out searches the nearest free position in 3D, lifting included (a ball between two close posts goes up); only if no free
   position exists (fully enclosed: a table or script fault) a safety net holds the left-over overlap so it gives the ball no energy (rule 10b), with an
   on-screen notice (rule 8); a net, never the fix (DevelopmentRules 2). Not booked as drive work.
   C7 (2026-12-05, runs/2026-12-05-p6/C_*): passes (the three recorded faults cleared, velocity untouched, balls split by mass, 3D search = grid). A lift's
   height energy (5.9 mJ over 12 mm posts) is accepted (user: the aim is no high-speed launch from overlap; gravity's few mJ is not one). The search's cost
   (~230,000 reads per search after a script move) is measured in the build, with fewer directions plus the local refine.
Q4 Two objects meeting at a seam (ramp lip on playfield, disc edge): two contacts, stiffer at the seam, grip not passed. Treat all static objects as one surface?
   Materials differ per object, so the law would change at the seam. Proposal: as today; measure first.
Q5 The layer law per contact vs merged per object (C10): accept the per-contact sum (the physics: separate patches are separate Hertz contacts)?
   ANSWERED 2026-12-05 (user): per contact (correct physics, CLAUDE.md 3); joined patches by the level form; C10 measures the change against today (R3).
Q4 ANSWERED 2026-12-05 (user; runs/2026-12-05-ring/seam_*): a flush seam between two objects is joined by the level form, the pass taking half of each side's
   law (energy one continuous function; damping and friction by each term's force share); it matches a one-body reference (today's two contacts doubled the
   support: force peak up to 1.84 weight, a hit +29 %). A seam with a real step (0.05 mm or more) is two separate patches: two contacts, each first touch an
   event (P6 already). Open: a 1 m/s hit on a 0.05 mm step (the corner term).
REVIEW STATUS 2026-12-05: sections 0-9 reviewed with the user; open before the build: the paper checks listed in section 8's status, Q4's result, the ring's
Coulomb sum and rest convergence.
