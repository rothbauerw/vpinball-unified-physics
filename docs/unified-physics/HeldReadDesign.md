# Held read: ONE shared path for every object that touches a ball (lead 27, 2026-12-13; corrected by lead 29; every section and open question AGREED with the user 2026-12-13)
Origin: user 2026-12-13 ("a held read is a held read, one shared path"). StaticSurfaceDesign 11.2-11.5 (AGREED / CHANGED / DECIDED) still hold;
this replaces the per-object held adapters built 12-11..12-13 (0c4f8295d, ec570e9f6, 587ca975f, 71cf4417f) with one path, and puts every
refused kind on it. Source: runs/2026-12-11-cup-cost/heldone.md (read at 79785e5dc). [code] read in the source; [inf] inferred; [prop] proposal.
GS = groupstep.h, CS = coresurfaces.h, CSH = contactsurfacehost.cpp, RC = rubbercontact.h, SYS = contactsystem.cpp.

## 1. Today [code; checked by lead 29 at head 35f13d9b6: runs/2026-12-13-lead29/coverage.md] (AGREED by the user 2026-12-13)
Held, through four adapters, each with its own chooser, round loop and tail:
- Static meshes (every static host: playfield incl. the implicit one PhysicsEngine.cpp:369, primitives, walls, ramps, kicker cups, table edge and
  glass PhysicsEngine.cpp:422, magnet coil bodies 490, target rubber faces hittarget.cpp:595, jet bumper base bumper.cpp:278): chooser CS:4419
  HeldSetReach (list = the finder's featPer, CSH:3831 HeldListOf; box, then true distance < R + reach; humps; 3b links). Loop CS:4174
  FeatureReadHeld: per held node FeatTakeAt CS:3823 (= the full read's per-kind code). Tail CS:4220 FeatureReadTail -> CSH:708 FeaturePressed ->
  SYS:2610 ProbeTail. Entries CSH:896 via CSH:3876. The ONLY reader that writes 3b's pressed nodes (CSH:734) and record links (CSH:3871).
- Slide mesh (drop target, stand-up): contactmovingpart.h:187 HeldSet / 194 HeldRead = the static chooser and loop at cr = c - s a through a second
  adapter (CSH:1182 FeatureProbeHeldShared); tail PressedOf 214 (column n.a). No step-start entries, no links (190), no pressed nodes.
- Static tube (Rubber objects, not cord bands): RC:2583 TubeHeldSet; RC:2830 BarsTubeHeld -> RC:2623 BarsTube(held): TubeSegNode 2564,
  TubeJointNode 2554, its own links, MergeBars, its own patch tail. Entries CSH:2327 TubeStepPieces. No record links, no pressed nodes.
- Hinge wire shape (gate, spinner, wire switch): hingegroup.h:195 HeldSet (body frame at cycQ0); 211 ProbeHeld -> 274 ProbeBars(held); links
  barPairs + wire ends 388-402, walking every pair of the side, held or not (388); its own tail 403-530 (MergeBars, column (cb x n).x, Bend,
  PeakHessian / TurnHess); entries every read; plate faces write no patches (272); no pressed nodes.
- Host: GS:536 CompactRec (held = id*4 + role, c0, gap2, R, links, 'hinge' tag); GS:719-729 seven Shape virtuals routed per object type
  (SYS:2458-2517, contactmovingpart.h:442-449, contacthingepart.h:203-216, droptargetsimple.h:381-383, standupface.h:374-376); HeldKeep GS:5899,
  HeldList 5918, HeldC 5928 / HeldMove 5936, CompactBegin 5961, CompactRead 6066, HeldStart 6096, HeldEntries 6126, round reads 8938-9010.
Refused (the full read, or the object's own formula, every round):
- Grooves and curved features: CS:4440-4444 drops the WHOLE record when any groove or curve box is in reach (every hole rim and wall, rim loop,
  author cylinder / cone, the kicker cup's lip: cupB 0 held reads, 71068 full reads).
- Moving parts other than slides and wires (CompactBegin GS:5995-5997). Each is one nearest-point formula: no pieces, no MergeBars, no patches,
  no pressed nodes, no entries. Flipper bat batgroup.h:183 (outline RC:179: 2 faces + 2 end arcs); Revolve profiles contactbumper.h:104 (jet skirt
  bumpergroup.h:313, ring 1077, button cap buttoncap.h:244, plunger tip plungerrod.h:282, autoplunger tip autoplunger.h:174); autoplunger tines
  (sphere, autoplunger.h:161; two surfaces, autoplungerhost.h:173); disc and turntable (discgroup.h:147, turntable.cpp:360); cord plate tube
  (cordfixed.h:3079).
- Cord posts: fixed shapes (no part, cordfixed.h:1081-1086), one torus each: they pass the gate, but the default HeldSet (GS:723) answers none.
- A slide mesh with no feature object (triangle loop, contactmovingpart.h:152-181); a part still on the old loop, read as a fixed shape with the
  default HeldSet (SYS:3651) [inf].
- Record rules: no record unless the start read is the step's own (fromNow, GS:5987; called 13730-13747); held only when touching (6013) and pressed
  at the start (6017), else an open record when the start gap is in (0, 1 m) (5999), else the full read every round; event mode's frozen items
  (5999, 6015); a round where no held piece presses (8985-8995, counted); CompactOn excludes the hinge (6047).
Not surface reads: cord spans (wrap law, cordfixed.h:2666), cord band rubbers (CSH:2038), ball pairs and kicker-held balls (pair law, it.b >= 0).

## 2. The one path [prop] (AGREED by the user 2026-12-13, with the piece kinds below)
- Record (CompactRec, kept across steps and cycles): pieces {kind, id in its object} in the object's node order (MergeBars sees the full read's
  order: same bits); frame tag (fixed, translate along a, turn about E at A, tilt pose, bat turn + pivot) and the frame's coordinates at build;
  c0 in that frame; reach; R; touch; links = the object's load-time link table filtered to held pieces.
- Chooser (once per cycle, and at a touch or release): from the object's own per-cycle list, every piece whose lower-bound distance from c0
  < R + reach; reach = the cycle's travel bound + the object's own motion in the cycle. No count limit. A part with no cycle list (bat, skirt,
  ring, cap, plunger, disc, cord) holds all its pieces (2-20 [inf]). Groove and curve by their box distance (a superset: still exact).
- Round loop (one function): each held piece: c into the frame at the trial's coordinates (one Shape::ToFrame), its piece function (own-foot
  test, then node d, n, order, r, t, k2, or a ring span's node + own term); links -> adj; MergeBars; one tail (FeatureReadTail + FeaturePressed);
  then the frame's columns (Shape::Columns: fixed none; slide n.a; hinge (cb x n).x, Bend, TurnHess; bat turn, pivot; skirt tilts; ring, cap,
  plunger drop / slide).
- Step start: HeldStart serves it; entries from the same loop: one entry code for every object.
- Piece kinds (AGREED by the user 2026-12-13: no new shapes; every object is built from the existing ones, one formula each, no copies; shapes
  checked in the code by lead 29, runs/2026-12-13-lead29/log.md): flat face (region, CS:3828); straight edge (FeatTakeAt edge CS:3830, TubeSegNode
  RC:2564); ball (ONE shared formula, the gap also when apart: today TubeJointNode RC:2554, the pair read GS:9245, the tines autoplunger.h:160);
  cylinder (author cylinder, CurveShape kind 5); sloped band (author cone, kind 6); rim (circle edge, kind 0), sharp or rounded: the rounding
  size is cupB.patch's 'tube' (inside the ring read with R + rounding, outside the distance less it; not committed, and that patch carries the
  cup's unexplained landing fault); plus the static-only hump (CS:3782 + 4152), groove (CS:3941) and ring span (CS:3955-4145). Each carries its
  curvature for the radius. Parts in these shapes: skirt = flat ring + sloped band + rounded rim; jet ring = sloped band + 2 rounded rims; button
  cap = flat top + cylinder + rounded rim; plunger / autoplunger tip = ball + cylinder; tines = balls; bat = 2 cylinders + 2 flat sides + their
  edges; disc = flat top + cylinder + rim; cup lip = rounded rim. Parked: whether the slot rim loop (kind 4) copies the edge and rim reads.

## 3. Per object: what it hands the path [prop] (AGREED by the user 2026-12-13)
Rule (user 2026-12-13): one shared path, simplified code, no copies of code; a part has its own code only where it needs something truly unique.
So every object hands the path its pieces as the shared kinds of section 2, plus its frame; the path's code reads them. No object keeps its own read.
- Static meshes (every host in section 1): their feature object (every kind incl. groove, curve, ring span); fixed.
- Slides: own feature object; translate a; column n.a. A slide with no feature object gets one at load (no triangle loop).
- Rubbers: segments (line edge with the tube radius) and joints (point with the tube radius); fixed.
- Hinges: wires, joints / ends, plate (open question 5), shared lines; turn (E, A).
- Flipper bat: 2 flat faces (regions), 2 end arcs (cylinder walls), their rim edges; bat frame; columns turn, pivot.
- Jet skirt and ring, button cap, plunger tip, autoplunger tip: their profiles as cone bands and torus rounds (the same kinds as author cones and
  hole rims); tilt / drop / slide frame. Autoplunger tines: points (spheres).
- Disc and turntable: top face (region), side (cylinder wall), rim edge; column spin.  Cord posts: torus round, fixed.  Plate tube: line edge and
  torus corners, plate frame.
- Every profile turn on these parts bends outward (P6Design C6, user 12-05), so each gives one contact as today: open question 2 has no case.
  Check before P4: on 12-05 a piece read gave a false second contact at the jet star's tip (up to 2 % energy in deep hits); the shared read with
  its own-foot tests is checked there first. If it recurs, the Revolve read is the one truly unique case, with that data.
- Ball pairs incl. kicker-held balls: no held record and no tail (one piece, nothing to choose or merge; 3b already lists pairs on the ball,
  CID 5.5). DECIDED (user 2026-12-13): ONE shared ball formula, centre distance less both radii, giving the gap when apart too, used by ball pairs
  (GS:9245-9252), tube and wire joints (TubeJointNode RC:2554, today no answer when apart) and the autoplunger tines (autoplunger.h:160); today
  three copies. Static corners: same formula [inf, to check].
- Cord spans: kept out of this build (user 2026-12-13): no fixed surface (a wrap law through the balls); they need their own plan (to-do 3.11).
- 3b's pressed nodes and links: today only static meshes write them (section 1); the one tail writes them for every object, so slides, tubes and
  hinges are new work here as well as the refused parts.

## 4. Deleted, and what 3b reads [prop] (AGREED by the user 2026-12-13)
- Deleted: HeldSetReach's refusal and every per-object held function (FeatureReadHeld, FeatureProbeHeld, FeatureProbeHeldShared, the tube branches
  and TubeHeldSet / BarsTubeHeld, hinge HeldSet / ProbeHeld, GroupHeldSlide / Wire / Set / Read, SlideMesh HeldSet / HeldRead, SurfaceShape's held
  routes, Shape's 7 held virtuals -> Shape::Pieces, ToFrame, Columns), the 'hinge' tag, CompactBegin's gate, CompactOn's !hinge.
- The full read becomes the same loop over the list's pieces.
- DECIDED (user 2026-12-13): ONE push-out read: the nearest of the same shared pieces, no merge (a merged depth is not a distance: ModelStandards
  trap of 12-07). Deleted: every object's own ProbeNearest (contactmovingpart.h:371 and its 11 overrides: autoplunger, button cap, bat, bumper,
  disc, hinge, drop target, stand-up, plunger, part host, surface host). Also deleted: each part's own contact read (bat, disc, Revolve unless
  the star-tip check keeps it, tines, the pair formula copy).
- 3b reads one interface: at events the record's pieces and links; each round the pressed nodes and links, written by the one tail for every object.

## 5. Pieces in order (AGREED by the user 2026-12-13)
Each gated: held = full read (VPX_COMPACT_CHECK 0 misses per piece kind); the per-contact check passes on every part moved (its frame's terms);
play identical, trap 112 digits only; snapshot 0; cost not above today's.
- P1 the one path on today's held kinds (static, slide, tube, wire), the four adapters deleted; the one ball formula; the one push-out read; the
  one tail writes 3b's pressed pieces and links for every object. Split (user 2026-12-13, after the P1a coder found that a rubber's and a wire's
  tail differ from the feature tail: contact size and gap from the nearest segment, the wire's bend; runs/2026-12-13-lead29/p1a.md):
  P1a static meshes and slides (they already share FeatureReadTail: play unchanged); P1a2 rubbers and wires together (one shape: tube segments
  and joint balls; the wire adds only its turning frame and its bend) onto the shared tail, play change judged on physics and the 750-hit bench;
  then P1b ball formula, P1c push-out, P1d pressed pieces for all.
  STATUS (lead 29, 2026-12-13): P1a BUILT b320f1cc4 (static + slide, play identical). P1a2 in three builds (user 12-13; map runs/2026-12-13-
  lead29/trace.md): build 1 BUILT 330716671 (a rubber's segments / joints as bare edges / corners with a geometric rounding in the meshes'
  shape table, readers take S = R + rounding, FeatReff = the tube's law, corner hump at two bare edges, VPX_TUBE_TABLE_CHECK: 0 differences;
  play never reads it). Build 2: rubbers read their table in play (HeldMeshRead), their own read deleted (TubeHeldSet, BarsTube(held),
  BarsTubeHeld, TubeStepPieces, ProbeTube's play use), piece ids and neighbours (nbA-nbD, GS:10468's joint link from the table's links),
  entries; gate: check 0, per-contact check on a rubber, a shot into a rubber's bend (hump untested in build 1), 750-hit bench. Build 3: wires
  (per-side table in the body frame; plate as region + rounded edges / corners). Open for the user: the tube's 0.05/R along-radius guard
  (a cutoff); the pre-existing su 'piece neighbours' misses (build 2 should clear them).
  BUILT (lead 29, 2026-12-13, builds 2-3 in one commit, key [Contact] tube_shared_read default 1, [Contact] pressed_all default 0 = P1d's gate):
  rubbers and hinge wire shapes read their tables through the one path; wire extras (column, Bend, TurnHess, pin slopes) after the tail;
  plates as a two-sided region + rounded outline, the plate edge keeping today's face-edge blend (user 12-13; the law: to-do 66); the su
  misses gone; entries only where a second contact can start (Q3): bench23 no new faults, rubber hits slightly less accurate (to-do 83).
  Next: delete the old tube and wire reads and the key's 0 path (user's acceptance), then P1b-P1d, P2.
  DONE 448b1db0a (user accepted 12-13): old tube and hinge reads, tube_shared_read and VPX_TUBE_TABLE_CHECK deleted, play byte-equal. Kept
  with their users: BarsTube / ProbeTube (cord bands), HeldWire + the hinge tag (a plate region must not take the compact plane read).
  Next: P1b one ball formula (tube joints = corners already; the pair read GS:9245 and the tines autoplunger.h:160 left), P1c push-out,
  P1d pressed_all on with the contact identity lead, P2 rims / grooves / curves.
  DONE P1b (lead 30, 2026-12-13, user OK): RubberContact::SphereGap (depth, normal, distance; 1e-12 m cutoff) is the one copy for ball pairs,
  autoplunger tines, static corners / humps and the step-start corner entries; each keeps its own fallback, drop test, reff and curvDist (a
  rubber joint keeps the tube law: it stands for a bent tube). Play byte-equal (Gorgar, stress, gate, Monster Bash fork). Next: P1c.
  DONE P1c step 1 (lead 30, 2026-12-13, user OK): the push-out's nearest read for hinge sides, drop targets and stand-ups is the one table read
  (FeatureNearestProbe in the part's frame, ContactPartHost::ProbeNearest; normal back by GroupRestToWorld); their own copies deleted; pair rows
  through SphereGap; a slide mesh with no feature object keeps SlideMesh::Nearest's triangle read until that path is deleted. Byte-equal, route
  shown called (TEMP log) on placed-overlap drives. Left: step 2, the pressed rows' merged depths (ContactSystem push-out ~3073-3080, a patch's
  fold sum, not a distance); bat, Revolve parts, tines, disc keep their own nearest until P3-P5.
  DONE P1c step 2 (lead 30, 2026-12-14, user OK; key [Contact] push_piece_rows default 1, 0 = the old push-out): the push-out is geometry only
  (user 12-14: 'depth is irrelevant when looking for where to move the ball'): one row per nearby piece, its nearest point's true distance
  (NearestOne over every candidate within R + reach; closed rings as 4 arcs, so a ball over a ring sees it on every side; parts one row per
  surface from their nearest read); no contact-law depth, no merge; it stops at the first read where every distance >= R - allowed. Fixes two
  stuck balls the old push-out froze (a W gate's V: one side per read, cycling; the sw15 cup: 200 reads). Revolved surfaces (cylinder, cone,
  cut wall) still one foot each (no failing case).
  DONE (user accepted 2026-12-14): the old push-out, push_piece_rows, the ProbeNearest overrides of the surface hosts and FeatureNearestProbe
  deleted; play byte-equal. Next: P1d (pressed pieces for every object, with the contact identity lead), P2.
- P2 rims (with the rounding size), grooves, curves held, the refusal deleted; cost re-measured on hole rims. CHANGED (user 2026-12-14: every
  object on the held read, nothing left out): the rounded rim is in P2, not parked; cupB's landing fault (134 halvings) is found and fixed as
  part of P2 (DevelopmentRules 9a), not a reason to leave the rim out. Pieces: P2a the full read's groove / curve / ring code as one function both
  reads call (byte-equal); P2b the refusal deleted, these kinds held, the rounded rim with them (a rim's rounding is the shared S = R + rounding
  rule, user 12-14: no shape treated apart); P2c the cup's landing fault's mechanism, once the cup runs on the held read.
  DONE P2a (lead 30, 2026-12-14, user OK): CoreSurf::FeatCurvedAt, the full read's groove node, ring spans and curve node as one function per
  feature id (the held read's to call in P2b). Byte-equal on Gorgar, sw15 cup drives; stress table last-digit drift (trap 112). Next: P2b.
  DONE P2b (lead 30, 2026-12-14, user OK; key [Contact] held_curves default 1, 0 = the refusal): grooves, curves and rings held by their box,
  read by FeatCurvedAt (id-range dispatch), edge-groove links, check classes per kind with a ring's own Hessian and ktGrads compared. Check:
  stress 2.1 M curve pieces + 4096 ring spans, 0 misses; Hole1 groove's records 65,536 reads, 0 misses; full reads -20 % (stress), -53 % (groove
  lane). UNCHECKED: a groove's floor node (no test ball reaches a floor: the lane wall keeps it 8.13 U off the axis). User accepted 12-14:
  held_curves and the refusal deleted, play byte-equal.
- P2c (user 2026-12-14): the physical kicker cup is the one hole built backwards: parts/kicker.cpp:184-192 turns the cup data (meshes/kickerCupSys7.h)
  into triangles, and the engine fits curves back from them (the crease of to-do 77). Declare the cup straight from its data as the shared pieces
  (cylinder, cone, rim with its rounding size: the shared S = R + rounding rule), as playfield cuts declare their rims (coresurfaces.h:346), and
  delete the triangle build. cupB.patch (runs/2026-12-11-cup-cost) started this; its landing fault (134 halvings, 30 re-looks) is judged on the
  shared path after. Then P1d with the contact identity lead; then P3 (bat).
  Trace (lead 30, runs/2026-12-13-lead30/trace_cup.md): today's cup file holds only triangles (151 vertices, 245 faces) that fit no shape, so the
  cup is read as faceted faces / edges / corners (a polygon rim: ModelStandards trap). Declared pieces enter by CurveIn / CircleIn + PutCurve
  (CS:1115-1148), the cut rims' path. cupB = cupA + cupA2 less temporaries: declare (cup file, BuildSys7Cup, kicker.cpp, host shape list), rounding
  ('tube', circle edges only), plus a check fix (leave out); applies to 8b995c2b6 except 2 coresurfaces.h hunks P2a moved. The landing fault shows
  with the declared cup in every run and never with the triangle cup. Open: the arm tip is still a 32-sided polygon (declare it as a cylinder with
  two end circles?); rest depth 10.790 (cupB) vs 10.774 (KickerDesign:146), open depth 7.15 vs 7.29.
  Figure: figures/kicker_cup_sys7_section.svg (lead 30, drawn at the user's request 12-14): the declared pieces in section, ball at rest. From
  cupB's numbers. The cup's shapes, what is read and the build pieces A-D are AGREED in KickerDesign 'Sys7 cup as drawn' (12-13): seat and
  shelf not read (the seat joins only past a 31.6 um press), lip R + 0.55, arm tip a fixed cylinder, key [Contact] cup_shapes. The P2c build
  follows that plan.
  DECIDED (user 2026-12-14): the arm tip is declared as a cylinder (with its end circles) for now; no to-do for the arm as a moving part.
  Seat (user 2026-12-14): stays unread as agreed 12-13: the ball (13.494) is larger than the seat (13.4725), so it can only meet the seat at the
  seat's top edge, where the lip already holds it; no bowl kind.
  STATUS (lead 31, 2026-12-14; runs/2026-12-14-lead31/log.md, p2c.md): built on 707775d22 behind [Contact] cup_shapes (uncommitted, wt-bench, p2c_fix3.patch 42b7c0b9):
  one shared rounding (Features::round on curves, S = R + rounding), declared pieces by the cut rims' entry, lip and hole rim as whole circles (user 12-14), no over-lip
  slot edges. Rest 10.788 mm: right. Fails at rest: 2676 halvings vs 0 (triangle cup); 8 with friction fully off. Cause [code + paper, ringfric.md]: a ring span's friction
  is one group at one point under the ball with the whole ring's grip (229x a face), ringing at 1 ms. Sent to the contact identity lead (ContactIdentityDesign 21-22,
  user 12-14). PARKED (user 12-14): ring friction is on hold (to-do 84: needs the two-stage step, core F4); play keeps the triangle cup. To resume: apply
  runs/2026-12-14-lead31/p2c_fix3.patch (42b7c0b9) on 707775d22, then rerun brief_p2c_fix3's runs 1-6. Partial rims read with the ball on their axis split at a random azimuth
  (0.04-14 % sideways error, paper): not fixed (user: full rings for the cup).
- P3 flipper bat. STATUS (lead 31, 2026-12-14; runs/2026-12-14-lead31: trace_p3.md, p3s1.md, p3prof.md): step 1 built, uncommitted in wt-bench-2 (707775d22 +
  p3s1.patch 84184c93): the bat as a table in its body frame (2 flat side regions, base / tip cylinder arcs kind 5, top / bottom straight edges and circle edges kind 0, sharp),
  load check VPX_BAT_TABLE_CHECK: distance exact at 142k samples, play byte-equal. Cost per call: shared read 416 ns vs ProbeRubber 116 (3.6x); the curves' angle work is
  210 ns (atan2 x2, cos, sin: CurveFootOf / CurveInArc). Proposed shared speed-up (ii): no angle in the curve read (about -35 ns per curve piece per read everywhere; bat ->
  about 205 ns, 1.8x), last-bit changes: DECIDED (user 2026-12-14): build (ii) as its own shared piece (CurveFootOf / CurveInArc: er = (dx e1 + dy e2) / rho, the arc test by
  the ends' half-planes, cos / sin of an end only off the arc), on 707775d22 in its own tree or before bat step 2; gate: rings and curves on the per-contact check, the
  1e-12 m nearest check, Gorgar / stress / cup drives last-digit only, ns per call re-measured (p3prof's buckets). Step 2 adds the plastic body and top face (PartData R1b: bat 0.4-24.5 mm, rubber 9.14-20.32 mm) and the turn +
  pivot columns; today's bat has no top face and reads a ball over its middle from inside (contactbatpart.h 91-102).
  DONE (ii) 166a644ed (lead 32, 2026-12-14, user OK): arc ends as unit vectors set in PutCurve, arc test by half-planes, no angle per read; bat read 412 -> 224 ns (ProbeRubber
  115); distances identical; Gorgar, cup byte-equal; stress 8th digit from 11960 ms (runs/2026-12-14-lead32/noang.md). Next: bat step 2.
  DONE 471909d36 (lead 32, 2026-12-14, user OK): nearest read with the region test uncached and the curve foot stopping after q, f, n; byte-equal. With the bat table's
  bottom rims dropped (user 12-14: a ball centre below the rubber's bottom is in the playfield; in the uncommitted bat step): bat read 224 -> 136 ns (runs/2026-12-14-lead32/cuts.md).
  DONE step 1 + 2a (lead 34, 2026-12-15, user OK; runs/2026-12-15-lead34: bat2a.md, bat2a3.md, dcdiag.md): the bat's table (8 pieces, bottom rims dropped) read by play on
  the held path ([Contact] bat_table, default 1; 0 = ProbeRubber), turn column with the turning Hessian (nh = 3 + nc), pivot column slope only (a given coordinate).
  Per-contact check 0 overs on the bat (today's read failed it: no turning term); compact and snapshot checks 0; bat drive 0 failed / halvings / energy steps; 10 of 12
  shots within 0.6 % of the old read, drop catches 2.4 % (splits at the solve's tolerance, amplified by the catch [inf]). The rubber's top edges are sharp (user 12-15, PartData R1c);
  the plastic top's edges are rounded ~0.5 mm, which needs the shared curve rounding (lead 31's P2c piece). bat contacts off the per-contact friction path (one friction group,
  as before); step 2b the plastic top (face + 4 top edges, 'plastic' row); then delete ProbeRubber and bat_table 0 (S3).
  COST CUTS (proposal, lead 34, 2026-12-15; IN REVIEW with the user, change by change). Measured (runs/2026-12-15-lead34/batprof.md, batprof2.md; 40-flip Gorgar drive):
  a ball on the bat costs 2.2 us per cycle in bat reads with ProbeRubber, 12.8 with 2a (5.7x), 16.3 with 2b (7.3x). The force call (held read, 18 per touching cycle):
  519 ns vs ProbeRubber's 78 = piece reading ~255 + the untouched-piece list ~120 + slope terms ~100. 2b also reads its top every bat step, ball near it or not.
  Change 1, the untouched-piece list (step-start entries) as agreed in section 6 Q3 (user 2026-12-13), for every object, one shared rule:
  - What the list is for: a ball pressing one piece of an object can start pressing a second piece of the same object within a step only at an inward join (a groove,
    a concave corner); the list gives those pieces' gaps and closing speeds so the step ends before the second touch.
  - At load the shape build marks each object's inward joins (it already knows each join's angle). An object with none (the bat's rubber and top, a hinge plate,
    a post) writes no list, ever. An object with some lists only the pieces at its inward joins, with gap and closing speed at the step's start.
  - Today [code]: PartStepEntries (contactmovingpart.h ~105) lists every untouched piece, inside the bat's and hinge's read on every force call; fixed surfaces
    (EntriesOf, contactsystem.cpp ~2602) once per step, over all pieces.
  - Saves ~120 ns per bat force call [inf: batprof2 'rest of TableHit']; on fixed meshes, fewer entries per step. No physics change where no inward join exists.
  - What breaks (rule 7): an inward join the build fails to mark: a second contact found late (a step too long into it). Gate: the finder check (VPX_FINDER_CHECK)
    and a ball rolled into each inward join of the test tables (cup, grooves) against today's entries; byte-equal on objects with none.
  Change 2, nearest piece only on a convex surface:
  - Law: a ball against a convex body overlaps it by R - d, d the distance to the body's nearest point, pushed along that point's normal. Two pieces press at once
    only at an inward join; the merge (the energy sum over pressed pieces) exists for those.
  - At load an object (or a part's surface) whose joins all turn outward is marked convex. Its full and held reads take the nearest piece alone: its depth,
    normal and curvature; no merge, no peak list. Other objects unchanged.
  - Saves part of the ~255 ns piece reading [inf; measured after the build]. Paper first: flat side, round end, the tangent join, the sharp top edge, numbers
    from the code's formulas: the nearest-only answer equals the merged one (depth, normal, Hessian) at each.
  - What breaks (rule 7): a surface wrongly marked convex (an author mesh with a hidden fold) reads one piece where two press: too little force. Gate: a load check
    (merged vs nearest-only at sampled centres on every convex-marked object, 0 differences) and the per-contact check on a bat contact.
  Not cut: the slope terms (~100 ns): the per-contact check needs them (the old read failed it without). Expected after both [inf]: ~250-300 ns per force call,
  still 3-4x ProbeRubber; measured after each change, one change per build. Change 1's scope (user 12-15): the flipper bat only, convex by construction (declares no
  inward corners). Change 2 not yet reviewed.
  DONE 2b + bat friction per contact (lead 34, 2026-12-15, user OK; runs/2026-12-15-lead34: bat2b.md, egain.md, batcid.md - batcid4.md): the plastic top ([Flippers]
  bat_top_mm 24.5, its own surface on the 'plastic' row, top face + 4 sharp edges; host box up to the top; notice when no top fits). The energy book read the bat's friction
  springs as 0 (its nodes filled its contact list, its friction off the per-contact path): now the bat writes patches as the hinge's and the per-contact path takes one turning
  column plus given columns (the pivot's rate in the slip). Shared fix found there: d1's slope on a turning column used the mid read's point speed; now the end centre's
  (li and the q-q entry read it too; hinges take the same branch). Gates on 4934f88e3: bat per-contact check 0 overs; book within 2 uJ; no gain warning; compact / snapshot 0.
  Open: cost (COST CUTS above); rounded plastic edges (curve rounding now on the branch, 9ab3fd85a).
  ENTRIES (lead 36, 2026-12-15, with the user; [code] at 28e2b1c8c, not measured; runs/2026-12-15-lead36/log.md): the step-start list (Hit::en) is read in one place, the
  step rule at each step's start (groupstep.h 7103; a cycle holds one step at rest, several in a hit or while a part moves). Built: fixed meshes once per step (EntriesOf,
  contactsystem.cpp 2602), stand-ups / drop targets once per step (SlideMesh::StartEntries); hinge sides (gates, spinners, wire switches; hingegroup.h 440) and the bat
  (contactbatpart.h 559) inside every read (TableHit: end, mid, each Newton round), only the step start's used: not one shared path. Jets, plunger, disc, bands, ball pairs:
  none. Why a list exists (runs/2026-11-22-ringcap design_v1.md:9, design.md:59): a second nearest point appears only at an inside corner (without the list a 1 ms step went
  through the far face 4 of 4 starts; a convex cylinder needed it 0 of 200 states). User 12-15: the pieces are shape-only, so define them at load, not rebuilt. Next (user to
  approve the write-up): one shared rule for every part: inside corners marked at load (Q3); the list built only for those, once per step, in the shared step-start code;
  hinge and bat reads write none. A bat surface has no inside corner (the rubber-to-top step spans two surfaces, each its own contact and gap). Open: fine meshes, where a
  ball spans many faces (neighbours alone are not enough). Reply to the user: 2-4 short direct points, no padding (user 12-15).
  The rule's write-up: StepListDesign.md (lead 37, 2026-12-15; in review with the user).
  P4 jet skirt and ring, button cap, plunger and autoplunger tips (the star-tip check first).  P5 disc and turntable, cord
  posts, plate tube.  P6 the remaining refusals (event mode, the record rules of section 1).

## 6. Open questions for the user
1. ANSWERED (user 2026-12-13): ball pairs share the ball formula only, no record or tail; cord spans out of this build (to-do 3.11).
2. ANSWERED (user 2026-12-13): no case: every bend on these parts points outward (P6Design C6); pending only the star-tip check before P4.
3. ANSWERED (user 2026-12-13): entries only where a second contact can start on an object already touched: an inward (concave) join, known at
   load from the shape build, for any object, from the one shared code. A convex part never needs them (a ball moves from piece to piece as one
   contact). Drop targets can have inward corners (today none written: a gap, contactsystem.cpp:2485, 2549); stand-ups should not.
4. ANSWERED (user 2026-12-13): no full read. A round where no held piece presses answers 'open' with the held pieces' own gaps (the shared
   formulas give the gap when apart); a piece not held is out of reach for the cycle (EngineDesign 8.2: no search inside a cycle). The full-read
   fallback (GS:8985-8995) is deleted.
5. ANSWERED (user 2026-12-13): the plate as the shared shapes (flat face, straight edges, corners); its triangle read (hingegroup.h:349) deleted.
