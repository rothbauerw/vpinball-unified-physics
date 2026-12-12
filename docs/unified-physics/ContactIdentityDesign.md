# Contact identity: P6's contact on the held read (StaticSurfaceDesign step 3b) (lead 28, 2026-12-11; REWRITE per brief_cid2.md; every section DRAFT for review)

3b = P6's contact identity (EngineDesign 6.5 P6, AGREED 2026-12-03; P6Design reviewed 2026-12-04/05) as step 3b of the static-surface plan (StaticSurfaceDesign
11.2 / 11.9, AGREED 2026-12-09). Scope: the contact, its state, energy, push and friction on top of 3a's held read; the read (lead 27: 6f06b937f, 571eb7c1f;
its completion for any number of features in progress, user 12-11) is an INPUT. Nothing built. M measured, I inferred, P paper (runs/2026-12-09-lead28/
paper/cid.py, cid_out.txt item n). Code lines: groupstep.h (GS) at c5fd922a9.

## 1. Purpose (AGREED by the user 2026-12-11)
- Cost: friction groups and rows are 22 / 14 / 16 % of contact time on Gorgar / plunger lane / stress (StaticSurfaceDesign 11.1, M prof.md); patch groups
  0.31 / 0.25 of ~0.97 us per touching contact per Eval, MB / FG (sizing_friction.md 3, M). P6Design 4.4: "the grouping step is gone".
- Bookkeeping: memory lives per piece, handed between features by shared pieces or link windows (FrictionGroups GS:9869, GroupMemory GS:10352): 11.2's hand-over.
- Physics (P6Design 2.5, 0): "a connected pressed area is one contact patch"; one contact per pressing direction, state on the contact, none on a face or edge.

## 2. What P6 already decided (AGREED; restated only, not for review again) (DRAFT)
- Contact = a local minimum of the ball-centre-to-object distance with depth > 0; a concave corner gives two; a convex edge, a coplanar or smooth seam one,
  moving continuously (P6Design 0, 2.4; AGREED 12-03/04). A face whose foot lies on a feature shared with an equally deep neighbour joins it with no pass (2.3d).
- Peaks and passes by MergeBars' ordering and union; a CONTACT = peaks joined by pressed passes; its energy the level form (peaks less pressed passes, FoldSum
  depth), its normal the level form's gradient, its rows peak_slope (2.3c, 2.5). Merge/part keep the grip: parallel rule (k1 x1 + k2 x2) / (k1 + k2) per
  spring, then the patch rule; roles by LevelRoles (3.3, REPLACED 12-05). For 3b the energy, normal and rows come from the 5.2 law instead (soft energy
  per surface, per-pair fade and sinking, one stiffness per dent; no peaks less passes, nothing subtracted) (reworded to the agreed law 12-11).
- A round rim is ONE exact ring contact, law summed round the touching arc (2, AGREED 12-05); ring grip capacity mu x the SUM of node loads (one limit on the
  net load grips 2.3x too weakly: P6Design 2 E, StaticSurfaceDesign 10.2); today's engine: one friction group per span (10.8, 12-09).
- State per contact (3.1): touching, lasting, stretch, rolling and twist angles, held radius and bends, stored stiffnesses, point, normal, the dent's surfaces (was pressed passes; reworded to the agreed law 12-11); a new
  contact's grip stiffness at its predicted depth (C4, 12-05). Matching by continuity, no piece ids (3.2); a wrong match only loses energy.
- Energy per item = sum over its contacts of each contact's own law energy (4.2; per-contact law, Q5 12-05); each contact its OWN chord and Gonzalez
  correction (C15, 12-05); rows, friction, damping, rolling, twist per contact on its own normal and load (4.3-4.4).
- Seam between two objects: flush joined into one dent by the 5.2 law (not the level form; whether the fade joins surfaces of two objects is open, 5.7)
  (reworded to the agreed law 12-11); a 0.05 mm step: two contacts (Q4, 12-05). Push-out replaces zeros (3.5, 12-03).
- Search and deciding at events only (P6Design 1 cost rule 12-04; StaticSurfaceDesign 11.5, 12-09): each round updates numbers in place.

## 3. What is open for 3b (what P6 left to its build) (DRAFT)
O1 Where: P6Design 6 (12-05) puts P6 in the new core behind its own switch; StaticSurfaceDesign 11.2 / 11.9 (12-09) put 3b in today's engine on 3a.
   DECIDED by the user 2026-12-11: today's engine ("we can't test it to know if it works if we wait for the new engine"), but DESIGNED as it would be in the
   new core (P6Design as agreed), with only the extra machinery the existing engine needs to host it, each piece of that machinery named and kept apart.
O2 Forming contacts from 3a's held features (regions, edges, corners, ring spans, grooves): P6 2.3 is written for pieces. The meshes stay as the author made them
   (user 12-11: "meshes still exist"; mesh reduction and rounding parked 12-09): the features are the mesh's own faces, edges and corners as 3a reads them. AGREED by the user 2026-12-11 (with 5.2).
O3 Where the per-contact state lives (Item::pm, pmMulti, pmEs, pmEr, pmLev GS:1491-1497; SurfaceState pm..pmC, contactsurface.h:68-76), the kept state, the snapshot hash (C14).
O4 Push on the held read: each contact's chord (C15) from its own held features' depths; the ring contact's energy without a second depth (section 4.3).
O5 Friction load per contact: P6 4.4 says "its own load, mu N"; on a ring that grips 2.3x too weakly unless N is the scalar node sum (sizing_friction 4, A4).
   ALREADY BUILT (user 2026-12-11: "don't we already have friction built for a ring?"): StaticSurfaceDesign 10.8 (user 12-09), contactsurfacehost.cpp ~740
   brief_span: a span's capacity mu sum_k F_k. 3b keeps it; P6 4.4's "own load" means that sum on a ring.
O6 Users of the group path today (pfPath GS:10845: not a ball pair, and a fixed surface, a one-column translating mesh, or a terms contact on one turning
   column, with patches written): patches are written only by HitPatches (contactmovingpart.h:38; callers contactsystem.cpp:2541 static, contactmovingpart.h:187
   SlideMesh) and TermPatches (hingegroup.h:501). So: (a) every static mesh read by features (contactsurfacehost.cpp:2933-2946: playfield, the implicit one
   PhysicsEngine.cpp:369 included, walls, primitives, ramps, kicker cups, targets' bodies, bumper base and cap, table edge and glass, coil bodies) with their
   ring spans (one patch per span, contactsurfacehost.cpp:731-767); (b) static tubes (rubbers that are not cord bands: BarsTube, contactsurfacehost.cpp:2202);
   (c) slide meshes (drop targets, stand-up faces: SlideMesh, feature read in the rest frame contactmovingpart.h:141); (d) wire shapes of gates, spinners and
   wire switches (hinge_piece_sum 1, contactsettings.h:54; TermPatches). Not users: ball pairs (!pr), cord bands and every other part (no patch writer).
O7 Zeros: CLOSED. Every stored zero was deleted and P6's push-out (3.5) built in 4b7480ce1 (2026-12-07); nothing for 3b to carry.
O8 (figure figures/cup_tiles.svg, lead's picture for the user 2026-12-11: a closed loop of touched cup tiles removes one overlap too many; the fix reads the smooth bowl. ring_count.svg was wrong (a 6-triangle fan) and is superseded) P6 paper checks still open (P6Design 8 STATUS) that touch 3b: C2 concave corner, C3 fold root, C12 edge radius, C14 snapshot, C15 loads (C9 matching is
   covered there: runs/2026-12-05-ring merge_*). DONE on paper 2026-12-11 (runs/2026-12-09-lead28/o8.md; paper/o8_c2.py, o8_c12_c15.py): C3, C12, C15 pass;
   C2 FAILS at a concave corner ringed by pressed edges (5.7); C14 lists fields 3b must add to the kept state and the hash (5.7). C2's fault belonged to
   the cell counting and went with it; under the 5.2 law the 24-facet cup fan is one dent within -5.6 / +7.1 % of C (xspair.md) (reworded to the agreed law 12-11).
O9 (DECIDED by the user 2026-12-11: lead 27 builds the held read for moving parts, by 3a's rule; 3b uses it as the static one) (for the user) The held read covers fixed feature-read surfaces only (CompactBegin GS:5990, 6000: part < 0; lead 27's heldplan.md 3b the same). Tubes,
   slide meshes and wire shapes have none, yet 3b's contacts are formed only at events on held pieces (11.5). Proposal: 3b builds their held read by the same
   rule (a tube's or wire's segment held as an edge, a joint as a corner; a slide mesh's or wire shape's pieces in its rest or body frame, RestCentre). Is
   that 3b's piece or an extension of lead 27's?
O10 (DECIDED by the user 2026-12-11: accept, then test: the bench and a side-by-side run of gates, spinners and wire switches measure the change) Wire shapes: P6 makes the union terms (ProbeTerms, TermPatches, term energy and rows, hinge_piece_sum; P6Design 6.3) contacts, the joint
   a cap of the 5.2 law (was a pass, 2.5; reworded to the agreed law 12-11). Today each term is stepped by its own exact difference (hinge_piece_sum, 11-05); P6 gives one chord per contact (4.2). The feel on
   gates, spinners and wire switches may change (INFERRED; size unknown, to be measured on the bench against contact_identity 0).

## 4. Measured cases it must meet (lead 28 findings, 2026-12-11) (AGREED by the user 2026-12-11; 4.1's P1, 4.2's P2 and 4.5's P3-P4 re-checked on paper
   under the 5.2 LAW EXTENDED, runs/2026-12-09-lead28/cidfin.md, paper/cidfin.py (reworded to the agreed law 12-11))
4.1 h77 crease switch (h77.md, h77term.md, M): Gorgar 15479 ms, a ball lands in kicker cup sw15 across a 10.3 deg crease; the read flips 13 times in 60 rounds
  between one group (face A) and two (A + B at 1e-8 N); the one group takes B's start and mid depth and normal (nearest, unpressed): load 0.463 vs A's own 0.391 N,
  friction plane 10.3 deg off, friction jump 0.033 N / 5.4e-4 N m, residual floor 2.5e-4 m/s, step halved. P6 as agreed MEETS it: A and B are two contacts
  (crease unpressed), each on its own depth and normal; B starts from 0 force (P1, 5.2 law: N_B 0.088 N at 0.164 um, smooth from 0; plain Hertz's 0.111
  less the far sinking; load split convex, margin >= 0.999) (reworded to the agreed law 12-11).
4.2 Cup seam crossing (to-do 72; cupgroup.md, M): crossing the seam of two author cones splits the friction: loads 0.039 + 0.180 N against 0.720 N, 30 % of the
  grip. P6 MEETS it by matching (3.2a: one contact before, one after, same contact; no feature ids, no link). P2 (5.2 law; reworded to the agreed law 12-11):
  the two cone pieces fade to one dent at a smooth seam (f = 0 exactly, as on a flat vertex); crossing +-150 um at 0.72 N on a 20 mm concave cone, depth
  and stiffness equal the same cone with no seam to 1e-15 at every offset, the summed load stays 0.720 N (piece A's share 0.72 -> 0 smoothly), and
  law vs C is within 0.1 %, but only with the cone's own c (its elliptic Hertz factor squared, 0.600); with a face's c = 1 it is 15.6 % shallow, 18.5 % stiff.
4.3 Ring span energy depth (cordgain.md, M; own_plane on): a span pushed on its friction load depth d_s = 0.738 D stores U(d_s) = 0.468 V: a 7.05 mJ book swing
  (stress 49374). P6's ring contact (energy = its arc sum) meets it. Addition (lead 28 proposal): a contact's push is always its own energy's slope; d_s
  only sizes the shear law. P6: with V_ring as the term the swing is 0 by construction.
4.4 End-slope gap (opslope.md, M): a group with no end patch extrapolated d1 from its start feature but took the start normal as its gradient (0.13 off-diagonal
  gap). P6 meets it if every held feature gives its signed depth and exact gradient at any centre, pressed or not (an input requirement on 3a's read; the
  per-contact check is the gate).
4.5 2 deg fold (opterm.md, M): own_plane pushed 3000x: a coding slip (/ dm^2.5 for / dm^1.5), fixed; not a design fault. P3 (5.2 law; reworded to the agreed
  law 12-11): sliding 6 mm across a 2 deg fold (1 deg per face) at 100 um, the force is continuous (largest change per unit path 1621 / 1622 N at 121 / 241
  points), load split convex (margin >= 0.994); at the fold centre vs C depth -0.6 %, vertical stiffness +0.4 %. P4 (5.2 law): rest at 0.791 N in a
  10 / 2 / 1 deg-per-side crease has a root: sideways 9.08e4 / 3969 / 1047 N/m, vertical 3.00e6 / 2.96e6 / 2.83e6 N/m; vs C within 0.2 % depth, 0.1 %
  vertical, 0.4 % sideways.
4.6 Cup rest cost (lead 27's data, runs/2026-12-11-cup-cost/read.md, M): ~3 cup patches; the held record needs one patch of one piece (CompactBegin GS:6004), so
  patch groups (FrictionGroups, BLinGroup, GroupMemory) cost 8.8 us per touching Eval against 0.19 on a flat. The groups' part is 3b's: P6 meets it by
  construction (no grouping per Eval; 2-3 contacts, each its own rows; I). The read's part is 3a's; the rule-11 entry clock is lead 27's.

## 5. Design for the open items (PROPOSAL, lead 28) (DRAFT)
5.1 (O1) Today's engine, on 3a's read, behind [Contact] contact_identity (1 while tested; 0 = today's groups), as 11.2 / 11.9 / sizing_friction A1-A5 put it;
  one code the core takes later (P6Design 6's rule: moved, not copied). The user decides.
5.2 (O2; REWRITTEN by the user 2026-12-11, replacing the signed counting and its earlier agreement: "no subtracting"; "a contact is a contact with a depth
  regardless of how many triangles"; simplify) A contact is a place where the ball presses the surface; its depth is the ball's distance to that surface,
  whatever triangles it is drawn with. A flat region (coplanar triangles, joined at load, S1) is one surface. Where the ball presses in several directions at
  once (a crease, a cup), each is its own contact and their pushes add. Nothing is subtracted, grouped or counted. Which contacts a ball has is decided at
  events only (11.5), fixed through the step's rounds. OPEN (lead's check of this reasoning, for the user): (a) a concave crease's second face: the nearest
  point of the whole surface finds only the nearer face, so each pressed face must count with its own depth; (b) a nearly flat fold (below the one-patch
  limit, about 0.45 sqrt(d / R): 1.6 deg at 50 um) where one dent spans both faces: adding two full pushes counts one dent twice.
  (a) WITHDRAWN (each face's local nearest point counts: both crease faces are found). (b) DECIDED by the user 2026-12-11: add the CROSS-SINKING law: contacts
  on one body each sink the body under the others (P / (pi E* r) at distance r), so the dents deepen smoothly into one as the fold flattens; no subtracting.
  Paper (foldblend.md): Hertz per contact + cross sinking matches an elastic half-space solve to 0.1 % from 0.3 deg up; added contacts alone (= today's FoldSum)
  sit at 0.63 of the flat dent, 1.59 x as stiff, then jump at flat. To design on paper next: its energy form (a potential), slopes, the merge into one dent.
  LAW (AGREED by the user 2026-12-11; paper runs/2026-12-09-lead28/xssoft.md, xsfade.md): per face a soft-surface foundation p = k sqrt(g) over the ball's
  overlap with that face's own half-plane, k = 3 kH / (4 pi R) (exactly Hertz on a flat; merges dents with no rule; closed form); plus the far sinking
  f P_A P_B / (pi E* s) between two dents on one body, s their centroid spacing, f = phi_A + phi_B - 1 (phi = a face's uncut overlap-volume share).
  f is FITTED (chosen from 7 candidates against the elastic half-space solve), kept on the user's word; the elasticity-derived fade (xsfade.md) has the
  same shape (within 0.03 on the rest path) but no closed form and an 8 % stiffness step. A potential, convex split, 2-4 Newton steps for 2 contacts.
  Error vs the half-space solve: depth and vertical stiffness within 1.3 %, sideways up to +16 % on folds of 0.05-1 deg. Not yet covered: corners,
  convex edges (paper before code).
  LAW EXTENDED (AGREED by the user 2026-12-11; paper runs/2026-12-09-lead28/xscorner.md, xspair.md, xsdent.md; user: "the simpler the better even if
  we lose some accuracy"): (1) the soft law on every surface: faces, each convex edge's held round, each convex corner's cap; (2) the fade PER PAIR,
  f_ij = phi_i|j + phi_j|i - 1, phi_i|j = V_ii / (V_ii + V_i->j) (overlap-volume shares; exactly 0 on any flat vertex: one Hertz dent), FITTED; (3) the
  far sinking per pair as before; (4) ONE STIFFNESS PER DENT: each surface's k times q_i = sqrt(sum_j w_ij V_j c_j / sum_j w_ij V_j), c set at load (face 1,
  round its elliptic Hertz factor squared: 5.00 at 1 mm, corner cap R / Rx; a curved author surface (a fitted cone,
  cylinder, sphere, torus) its elliptic Hertz factor squared too, set at load: AGREED by the user 2026-12-11, cidfin.md: the cup cone 0.600, law vs C 0.1 %,
  15.6 / 18.5 % off with a face's 1), w_ij = 1 - max(f_ij, 0)^2; the RMS form chosen by test, FITTED. Position-only,
  so a potential. Worst error vs C: concave folds -1.3 / +1.1 %, pits 3.8 %, 24-facet cup fan -5.6 / +7.1 %, convex ridges with a 1 mm round <= 5.9 %,
  convex tips +8.5 / -5.7 %; convex load split; no jumps. Dropping any piece costs 12-41 %. Cost over xspair: 1 sqrt + ~4 flops per neighbour, ~20 flops
  per pair. Before build: the per-contact check must cover the U_i grad q_i term; untested: a round dent plus a separate dent on one body (what w buys).
  The read must give each face's edges within the dent radius, each convex edge's round radius and each convex corner. All paper at rest load except folds.
5.3 (O4; AGREED by the user 2026-12-11) Push: each contact's push is the slope of the 5.2 law's energy (its surfaces' soft energies with the per-dent
  stiffness q, plus the per-pair sinking), read from its own held surfaces at start, mid and end (never another contact's or the nearest piece's depth);
  over the step one chord from that energy, so the step's work equals the energy change exactly; damping on its own rate (reworded to the agreed law 12-11).
  A ring contact's energy is V_ring(c), its gradient exact, its chord on its own energy; d_s is not a depth. The item's book is the sum (P6 4.2).
5.4 (O5) Friction per contact: one stretch, rolling and twist; normal its push direction; point -R n; load its elastic + damping force; a ring contact's
  capacity mu x sum of node loads (today's span group law, 10.3). Rows per contact (P6 4.3). FrictionGroups and link windows are not run; the one-group fill takes the contact's own values, not the item's.
5.5 (O3; AGREED by the user 2026-12-11: THE BALL holds the list, each entry tagged by the object it touches; a ball-ball contact is held by the
  lower-numbered ball; moving today's per-pair carry onto the ball is hosting work, one-time, and matches the new core) A per-contact list (storage grown, no cap: trap 123) replaces pm, pmMulti, pmEs, pmEr; matched at events by 3.2 (a) / (b); merge / part by
  GroupMemory's arithmetic keyed on contacts; in the kept state and the snapshot hash, every field (C14).
5.6 (O6, O7) DECIDED by the user 2026-12-11: EVERY user of the group path is in this deliverable, wire shapes included; nothing is 'later' (one shared
  path; the groups cannot be deleted while any user keeps them). Rewritten after the code check (cidcheck.md, 2026-12-11). Each user of O6 becomes P6
  contacts by 5.2-5.5 on held pieces:
  (a) static meshes, the playfield included (feature read, 3a's held record, lead 27's any-number completion): regions, edges, corners as held surfaces
      of the 5.2 law (a region's face, a convex edge's round, a convex corner's cap), the contacts decided at events (reworded to the agreed law 12-11); a ring span one exact ring contact (section 2, 5.4's capacity).
  (b) static tubes: segments and joints are MergeBars' own bars and joints today (BarsTube); under the 5.2 law each segment is a
      surface (its tube) and each joint a convex corner's cap, nothing subtracted (reworded to the agreed law 12-11); needs O9's held read.
  (c) slide meshes: (a) in the mesh's rest frame (RestCentre), each contact's depth slope on the move column n . a as today (contactmovingpart.h:187);
      needs O9's held read.
  (d) wire shapes: each wire a surface and each joint a cap of the 5.2 law, as a tube's (reworded to the agreed law 12-11); the body frame by RestCentre, the angle column's slope as each contact's own (today
      B-lin's turn to world, GS:10870-10893); the union terms are deleted (O10); needs O9's held read.
  Zeros: nothing to do (O7). Not in 3b because they never use the groups: ball pairs, cord bands, other parts (their own one-contact fill, GS:10899).
5.7 Paper before code (O8 and new; rewritten 12-11 to the 5.2 law: the corner's +1, the signed cells, the cell sum vs MergeBars results and the cup-fan
  ring question went with the counting; nothing is subtracted). DONE on paper under the 5.2 law (P): folds, 3-face pits, flat vertices of 3 and 24 faces,
  the 24-facet cup fan, convex ridges and tips with a 1 mm round, all at rest (xspair.md, xsdent.md; errors in 5.2); 4.2's seam, 4.5's fold and crease
  (cidfin.md). Kept from o8.md (not tied to the old counting): C12 held radius conservative (live: 44 % of the stored energy made per loop); C15 per-contact
  chord exact (2e-12), birth load continuous, ring 2.29x; C14: the hash misses lasting; BallSnap and the hash hold no list on the ball (5.5): 3b adds the
  list and every field (object, point, normal, the dent's surfaces, held radius, stiffnesses c and q, sm, lasting).
  STILL OPEN: (1) the per-contact check's form for the U_i grad q_i term (the per-dent stiffness's slope), with the fade's and sinking's slopes (section 6);
  (2) a round dent plus a separate dent on one body: what the weight w buys (inferred about 20 %, not tested against C); (3) convex ridges and tips at hit
  load (the paper grid is too coarse there); (4) a region whose outline is not convex within the dent (its own-region overlap and the fade's volumes);
  (5) c of a curved author surface (cone, cylinder): 5.2 names faces, rounds and caps only; 4.2 shows it must be its elliptic Hertz factor squared, as a
  round's (0.600 on a 20 mm concave cone; c = 1 misses by 15.6 / 18.5 %): for the user; (6) whether the fade joins surfaces of two objects (section 2 seam).

## 6. How it is checked, and what it deletes (AGREED by the user 2026-12-11, with two additions: the per-contact check covers the 5.2 LAW EXTENDED terms
   (the per-dent stiffness's U_i grad q_i, the fade's and sinking's slopes); O10's side-by-side runs of gates, spinners and wire switches, contact_identity 0 vs 1)
- Gate 1 (CLAUDE.md 4): the per-contact check (each contact's push and friction rows against central differences, every term) on the cup drive
  (runs/2026-12-09-lead28/drive_cup.txt), cupgroup 4628 ms, the h77 window 15479, hst537 11419 and the stress ring corner 49374.
- Gate 2: h77 converges without halving; cupgroup one contact, load ~0.72 N; cordgain book under 1 uJ; cup at rest 0 FrictionGroups calls, group time vs 8.8 us
  per touching Eval (prof.md timers). Then one Gorgar load, stress, the 750-hit bench (against contact_identity 0), snapshot self-test 0 differences.
- Deleted once accepted (DevelopmentRules 6; list sizing_friction.md 1, ~2,000 lines I): FrictionGroups (GS:9869), LinkGate / LinkUnion (GS:9532, 9600),
  link windows (Shape::LinkWindows, CSH FeatureLinkWindows 942, SlideMesh's contactmovingpart.h:205, the wire shapes' hingegroup.h:477 and
  contacthingepart.h GroupLinkWindows), BLinGroup (GS:10135), GroupLoad (GS:9466), GroupMemory's piece reads (GS:10352; its parallel rule kept),
  Item::pm..pmLev and SurfaceState pm..pmC, piece ids as memory keys, the per-group turn and rows, the union terms (O10; P6Design 6.3); own_plane's
  eng/ownplane3.patch (never committed) is dropped. NOT deleted: the one-group fill (GS:10899-10919) is the friction fill of every contact (ball pairs
  and parts too); on 3b's users it takes each contact's own depths and normal instead of the whole item's read (the h77 copy, 4.1).

## 7. What it may break (DevelopmentRules 7) (AGREED by the user 2026-12-11, with two additions: the FITTED pieces (per-pair fade, per-dent RMS blend)
   may misbehave on shapes not tested on paper (watched by the per-contact check and the bench); a many-facet vertex costs N(N-1)/2 pairs (276 at 24 facets)
   plus an N x N inner solve per round (counted))
- Merges on fine concave meshes: 45-100 per ball-second on 1 deg facets (P6Design 3.3, M paper); each is an event (cost; counted).
- Per-contact law vs today's merged one: rubber V hits 7-33 % lower peak force (C10, M paper), judged on energy and stability (P6 4.2). Wrong matches: accuracy only.
- Ring spin: point twist law stays (10.8, under-resisted in a small hole); Hole6 (10.9) unchanged. Snapshot: a per-contact field missed is a replay fault (trap 114).
