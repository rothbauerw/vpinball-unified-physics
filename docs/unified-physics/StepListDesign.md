# Step-start list: one shared rule for every object (lead 37, 2026-12-15; DRAFT, for review with the user section by section)
Where it came from: HeldReadDesign 5 P3 ENTRIES and 6 Q3; the user's rules of 2026-12-15 (lead 37 log, runs/2026-12-15-lead37-flip/log.md).
Tags: [code] read at 967fe05cb; [meas] measured, with its run; [inf] reasoned only; [prop] proposed.

## 1. What the list is for [physics] (AGREED by the user 2026-12-16)
- The agreed step rule (ContactIdentityDesign 8, P0 (f)): a step ends when any surface near the ball starts to press it, so the ball never goes through one.
- Contacts are tracked one per pressed place, not per object (ContactIdentityDesign 5.5; user 2026-12-16).
- So every surface near the ball is watched the same way: its gap and closing speed at the step's start (groupstep.h 7104-7105 [code]).
- Surfaces near the ball are chosen once per cycle; inside the cycle only their gaps are measured (user 2026-12-16).
- The 'list' is only the pieces of an object the ball is already pressing. On an outward-only (convex) object it is always empty: the ball has one nearest
  point on it, so a second press can never start there; sliding from a flat side onto a round tip is the same press moving.
- A second press on one object can start only at an inside corner (two faces meeting inward) or between two separate bodies in one object (two posts in one mesh).
- A piece's gap counts only where its nearest point to the ball is its own; else a piece beside the pressed one reads as pressed where they share an edge.

## 2. Today [code] (AGREED by the user 2026-12-16)
- The list is read in one place: the step rule, at each step's start (groupstep.h 7103-7105).
- Each piece's gap is already a direct formula measured to the real piece: a face only where the ball is over it, an edge only between its ends, a corner,
  a curve (FeatureStepPieces, contactsurfacehost.cpp 1015-1120).
- Two more entries exist only when one object is pressed in two places: the unpressed edge between the two, and the low point between them
  (ridges and passes; passes are written only at 2 or more pressed places, rubbercontact.h 1076-1077).
- Every kind that builds a list uses that one formula; a moving part first puts the ball's centre in its own frame (PartStepEntries). Only the timing differs:
  - once per step, at its start: fixed meshes, stand-up and drop targets (EntriesOf, contactsystem.cpp 2602; SlideMesh::StartEntries, contactmovingpart.h 275);
  - on every read, only the step start's copy used: gates, spinners, wire switches, flipper (hingegroup.h 440; contactbatpart.h 559);
  - never: jet bumpers, plunger, disc, bands, ball pairs.
- Cost on the flipper [meas, runs/2026-12-15-lead34/batprof2.md]: about a quarter of each read (136 of 519 ns), about 18 reads per ms while a ball touches it.
- At a step's end the touch check updates each entry's gap: its start gap plus the ball's move along the start normal, less the part's move (groupstep.h 7284).
  Exact for a flat face; for an edge, corner or curve it is the gap to a flat plane through the start's nearest point, which can read 0 or less with nothing
  there (the fault the user named 2026-12-15). The next step's start then works every gap out again by the formula, at the same ball position.
- Outward-only objects build it too, though it is always empty there [inf: one nearest point; code: one pressed place gives no edge or low-point entry].
- Load marks of in / out exist but nothing in play reads them: leftovers of the old triangle read (fold sides, turned-part turns, ring sides).

## 3. The rule [prop] (AGREED by the user 2026-12-16)
a. At load, every object is marked outward-only or not, by one shared test (section 4). A moving part's surfaces are each tested in the part's own frame.
b. Outward-only: no list, ever. Nothing is built or measured for it.
c. Not outward-only: the list's pieces are chosen once per cycle: the object's pieces within reach of the ball this cycle (the held set, which exists
   already). A fine mesh is covered: reach decides, not which faces are neighbours.
d. Each listed piece's gap is measured once per step, at the step's end, by the touch check, as the true distance to the real piece (today's formula).
   The next step starts from that number; nothing is measured again (user 2026-12-16). The cycle's first step takes the gaps measured when the pieces are chosen.
e. The edge and low point between two pressed places come from the step's last accepted read, which the next step already reuses (no new read).
f. No read builds a list: not the end read, the middle read or any solver round (no round reads it [code, lead 36]).
g. Every part kind takes this one path. A part with no list today that fails the test gets a notice on screen and a to-do line (rule 8).

## 4. Which surfaces are outward-only [prop] (AGREED by the user 2026-12-16; changed the same day: our own parts declared by kind, author shapes by a cheap test)
- 'Object' here is one surface (one shape table): the flipper's rubber and its plastic top are two, each watched on its own (section 1).
- The law: a surface is outward-only when, at every point of it, the whole surface lies behind the tangent plane there, seen from the side the ball can be on.
- Our own parts, declared by kind (built by our code from a few settings; any valid settings give an outward-only shape) (user 2026-12-16): flipper rubber
  (outside; its inside is the plastic body) and plastic top; spinner and gate plates when one flat quad (both sides; a plate with a bend, e.g. 15 deg, is
  several quads and keeps its list: on the bend's inner side a ball presses both flats at once, each 13.5 x tan 7.5 deg = 1.8 mm from the fold; user 2026-12-16); plunger and auto plunger tips; each auto plunger
  fork side as its own surface; jet bumper ring (outside; the body fills its middle) and skirt; button caps; rollover stars (built round, without points).
  [code: plunger tip and button from our settings, plungerrod.h 150-157, buttoncap.h 160-181] [meas: today's turned-shape check logs 'convex' for skirt,
  ring, plunger tip, star and button on every recent load: 93, 93, 31, 18, 18 loads, runs/2026-12-1[45]-*/vpinball.log].
- Author shapes, one pass at load:
  - a wall: outward-only if its drawn outline turns the same way at every corner. Every wall is taken as closed, its bottom included (user 2026-12-16;
    the code builds a bottom face only when the author ticks 'bottom solid', parts/surface.cpp 251-255; this changes the test only, not the faces);
  - a mesh: outward-only if closed, in one piece, wound one way, and every fold turns outward (the fold sides LinkFaces already builds at load, unused today);
    an open edge lying on the playfield counts as closed (the ball cannot get under the playfield; user 2026-12-16); otherwise an open mesh only if it is
    one flat sheet. [meas, Gorgar load 12-16: 47 of 53 walls and 19 of 95 primitives have open edges.]
- Everything else is not outward-only and keeps its list (safe): rubbers round posts, ramps, cut rims, grooves, cups, any shape not covered above.
- Logged per surface: outward-only or not, and why not.

## 5. What breaks (DevelopmentRules 7) [inf] (AGREED by the user 2026-12-16)
- A surface wrongly marked outward-only: a second press found late, a step into a face. Checked once, in the first build's test (not on every load: it tests
  our code, it fixes nothing; user 2026-12-16): sample ball centres round every marked surface on the test tables, at most one piece nearest (VPX_FINDER_CHECK).
- A mesh that passes through itself could pass the fold test and not be outward-only. Rare; not checked whether any table has one [inf].
- A flipper with no plastic top (today a notice: 'no top fits'): the ball can get over its middle, so its rubber is not declared outward-only and keeps a list.
- A gap carried from a step that was not kept (a halving, a go-back): only the accepted end's gaps carry on; they are kept state, so they go in the step's
  snapshot (ModelStandards trap: state outside the snapshot) [prop].
- A ball faster than the cycle's reach: the same limit as today's held set (EngineDesign 8.2), not new.
- Moving parts: each surface tested in its own part's frame; two surfaces that move against each other stay two surfaces, each watched on its own.
- Table restart, a second play: the mark is shape-only, built again with the shape. A table without the part: nothing built.

## 6. Pieces, each gated, one build each [prop] (AGREED by the user 2026-12-16)
Every gate also: vpinball.log grep 'beyond its drives' 0; snapshot test 0; Gorgar load read for failed steps, depth warnings, stuck balls.
- S1 the marks (section 4) and no list for a marked surface, every kind. Expected: ball paths byte-equal (a marked surface's list is empty today [inf, 2]).
  Gates: Gorgar and stress drives byte-equal; the sampling check once (section 5); the log's per-surface marks read against section 4's list;
  cost: flipper read time (today 519 ns, of it ~136 the list [meas, lead 34]).
  DONE (lead 37, 2026-12-16, user OK; key [Contact] outward_only default 1; runs/2026-12-15-lead37-flip: s1b.md, s1t.md, s1c.md, s1h.md): Gorgar flipper and stress
  drives byte-equal (also on the head 967fe05cb); Gorgar 109 of 177 static surfaces marked (walls 45/53, primitives 64/95), both flippers, the spinner plate; check:
  no second press from the ball's side (every miss a thin body's far face, through the body); snapshot 0 of 135501 steps; flipper rubber held read 562 -> 438 ns.
  Review fixes in the build: the mesh test turns faces to agree before the folds (a wall's top is drawn against its sides); a post fitted as a cylinder is judged by its folds.
- S2 one place, once per cycle (user 2026-12-16): the list's pieces are chosen once per cycle, in one shared place for every kind, from the cycle's held set
  (no scan of a whole shape: FeatureStepPieces with no held set scans every piece today). No read builds a list (gates, spinners, wire switches and the
  flipper stop building it inside every read). Until S3, each listed piece's gap is still measured at each step's start, as today. Expected byte-equal
  [inf; CHECK the same inputs, HeldReadDesign 5 ENTRIES; where no held set exists today, the whole-shape scan's extra pieces are out of reach]. Gates as S1.
  DONE (lead 37, 2026-12-16, user OK; key [Contact] entries_one_place default 1; runs/2026-12-15-lead37-flip: s2c.md, s2d.md, s2e.md, s2t.md): the flipper's and hinge
  sides' reads build no entries (they keep their passes and seg in the Hit); the one step-start code builds every part surface's entries over the held set, else this cycle's
  list (built before the cycle's first step start); slide meshes the same. Judged on physics (user 2026-12-16: a read kept from the last cycle no longer brings that cycle's
  list): Gorgar flipper, stress, stress gates and stand-up drives byte-equal and clean; whole-shape scans 0 for every kind (hinge sides had been 37-40 % of step starts);
  flipper path with marks off: 34926 builds, balls = old path; snapshot 0 (Gorgar marks off, stand-up). Read cost on gates not measured. A whole-shape fallback stays for an
  item with no cycle list at all; it never ran.
- S3 gaps carried from the step's end: the touch check measures each listed piece's true distance at the kept end; the next step starts from it; kept in
  the snapshot. Not byte-equal: today's flat-plane gap at edges, corners and curves goes. Gates: 750-hit bench against today, stress and Gorgar drives
  (failed steps, halvings, steps per cycle), snapshot 0.
- S4 parts not covered (from S1's log), each decided with the user. Auto plunger fork (user 2026-12-16): each fork side its own surface; NOT CHECKED how
  the fork is built today.

## 7. Open for the user
1. ANSWERED (user 2026-12-16): S1-S4 in order. S1 briefed: runs/2026-12-15-lead37-flip/brief_s1.md.
