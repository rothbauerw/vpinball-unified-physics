# Rubber ring read as an exact torus (to-do 92; lead 37, 2026-12-15; every section AGREED by the user 2026-12-16)
Facts: runs/2026-12-15-lead37/result_ringcircle.md, result_bandcircle.md (code at 967fe05cb).

## 1. Requirement (AGREED by the user 2026-12-16)
A rubber ring on a post is a tube wrapped round the post (user 2026-12-15): a torus. Read it as that exact torus, not as today's straight pieces and
joints along the drawn centreline (coresurfaces.h:2840). Serves physical correctness (a polygon ring is ModelStandards 6's "round rim as a polygon" trap)
and, expected, cost (one closed form against the nearest of many pieces: INFERRED, measured in 6). Later the band on a post shares this read (to-do 90 step 1),
from the band's own stored circle, so the band's handover to its span stays where it is today (result_bandcircle.md).

## 2. Shape at load (AGREED by the user 2026-12-16; the OPEN point checked before the build)
(Rewritten 2026-12-16 after the user's decisions in section 3.) A collidable rubber with no straight stretch of band_min_span_mm is a ring (today's
sort, contactsurfacehost.cpp:1355-1359). Its torus: the best-fit circle and plane of its drawn centreline (BuildTube's fit, coresurfaces.h:2790-2833),
rounded by the tube radius; every fit accepted, no pass / fail test. Straight pieces only for a band shorter than the minimum with a post or wall behind
it. On Gorgar all 15 fixed rubbers fit one circle within float rounding (MEASURED, run_cm_Gcc). OPEN: how the load tells a ring from a short backed band
(not checked).

## 3. Law (OPEN: paper check before code)
The curve read applies the line law (contactlaw.h:800-812): calibrated to Hertz's point law for a ball on a STRAIGHT line (to O(d / R)). A ring is a small
circle (3.4-7.6 mm, smaller than the ball's 13.5 mm) seen from outside. Not checked: whether the line law summed round that circle gives Hertz for a ball on
a torus (elliptic contact, curvatures 1 / tube radius and 1 / (circle + tube radius)), within what error, at rest and hit loads. Paper: force and stiffness
of the curve law against Hertz elliptic, against today's pieces and against the band post's point law (cordfixed.h:1053-1072), for Gorgar's ring sizes.
PAPER 2026-12-15 (runs/2026-12-15-lead37/result_ringlaw.md, paper/ringlaw.py; low loads, ball centre in plane and 2-4 mm above): the line law with reff R
gives 0.4 kH(R) d^2.5 sqrt(a / (a + R + rr)): 0.97 / 1.07 of Hertz on Gorgar's two rings only by their size; 0.56-1.46 over ring radii 1-1000 mm, 1.46 on a
straight rounded edge (its curvature along the line enters as a square root, Hertz's as a fourth root). With the side-face reff: 0.34-0.60. The band post's
point law (reff sqrt(R1 R2) at the torus foot): 0.94-0.99, the gap Hertz's elliptic factor. Lead checked B0 and C by hand for both rings and the straight edge.
DECIDED by the user 2026-12-15: the ring's read = the exact torus with the band post's point law; NO elliptic factor (1-6 % low is not worth the complexity).
User 2026-12-15: a tube rubber is a band or a ring. User 2026-12-16 (after result_bandring.md: the load sorts by drawn shape, a collidable rubber
with a straight stretch >= band_min_span_mm is a band, any other a ring): straight pieces stay only for a band shorter than the minimum with a post or wall
behind it; a ring takes its best-fit circle (no pass / fail circle test: Ring001-003 miss the float-rounding test by ~0.09 mm); the editor makes rings round
(to-do 92). Open: how the load tells a ring from a short backed band (posts found: 1 vs 2+? not checked).

## 4. Contacts and friction (AGREED by the user 2026-12-16)
A ball touches the outside of a ring at one place: one contact per ring, its friction memory its own on the shared per-contact path. The band post's read
forms no contact of its own today (one-group fill, result_map90.md), so the read hands its one contact to the list (section 5). No rim cells: those are for
a ball seated on a hole's rim, touching a whole arc.

## 5. Code (AGREED by the user 2026-12-16; the circle-edge curve route of the first draft is dropped)
(a) ONE torus read, moved out of the band post's (cordfixed.h:1053-1072: depth R + tube - distance to the circle, its contact radius), widened from a
    level circle to any plane (the ring's fitted normal); the band post calls it too (to-do 90 step 1).
(b) Its exact slopes: depth Hessian and normal turning (today none: old to-do 71, band rows miss up to 2.7 % of their slope).
(c) It hands its one contact to the per-contact list (section 4).
(d) The static rubber host reads a ring through it instead of the shape table; the finder box = the circle + tube radius.
(e) The shape table (BuildRubberFeatures) stays only for short backed bands (section 2).
Not checked: where (c) and (d) hook in, and their size. Behind [Contact] ring_torus (1 while tested; 0 = today's pieces), deleted once accepted.
Area of the static-surfaces line: told 2026-12-15; tell its current lead before editing.

## 6. Checks and timing (AGREED by the user 2026-12-16)
In order, each a gate for the next:
1. The per-contact check (every row against central differences of the contact's own forces) on a few ring hits from
   runs/2026-10-31-flipper-hop/routes/drive_rings.txt, slow and fast, in plane and above it.
2. A ball resting against a ring (drive to write): comes to rest, no halvings, no stuck ball.
3. One Gorgar load: failed steps, depth warnings, stuck balls, cost.
4. Timing, ring_torus 0 vs 1 on the same drive: read time per call (VPX_EVAL_PROF's tube bucket), work counts (VPX_GROUP_STATS, finder totals), plus a
   load-time time-per-read sample as VPX_BAT_TABLE_CHECK does.
5. The 750-hit bench against the 1 us reference (rubber hits move: the law changes), the rubber stress set, snapshot self-test 0 differences.

## 7. What it may break (AGREED by the user 2026-12-16)
- Rubber hits on the bench move (law and shape change): judged against the 1 us reference.
- A ring drawn far from round (Rubber Test 2's RubberPost3, several mm: INFERRED) reads as its best-fit circle, off its drawing by that much; each ring's
  distance from its circle is logged at load; new tables: the editor makes rings round (to-do 92).
- Tilted rings: read at their own tilt (the band's post read is level only today).
- A rubber a script makes collidable later (user 2026-12-16: no rubber is treated differently): every rubber is sorted at load, on or off, and a band
  is a band and a ring a ring whenever it is on (the ringtorus build missed this: DetectBand ran only for collidable rubbers).
- Two balls on one ring: one contact each. A ball on a ring and its post: two objects, as today.
- Restart and snapshot: the circle is built at load; the contact's memory is in the snapshot (gate 5's self-test).
- Band posts unchanged until to-do 90 step 1.
