# HitDesign: a hit solved as its own small problem (EngineDesign 6.5 P4) (lead 20, 2026-12-04). DRAFT, for review with the user section by section.

Replaces HitCostDesign.md's approach (fewer evaluations per engine step; its engine build found the step's own floor, M17-M18). Measurements by ID (Measurements.txt).
Evidence: runs/2026-12-04-localhit (local.py paper, cpp/localhit.cpp timing).

## 1. What it is and why
Today a hit is stepped by the whole engine: about ten engine steps per hit (M14), each a full step with geometry reads, rows, the group's linear solve and the
step's bookkeeping (M16, M17). A hit is short and involves few bodies, so most of that work does not change during it.
The change: when a hit starts, set up its small local problem once (the ball, the struck surface or part, and whatever else touches the ball, such as the
playfield) in the frame the hit already freezes, step it finely with the contact law alone, energy-exact, until the law's push is zero while the ball leaves
(the law's own separation), then hand the exit state back to the engine. The rest of the table neither waits nor pays (P4).
Why it is better: the hit is stepped at reference detail, so its outcome follows the law closely (paper: path effect at or under today's), energy never rises
in a step, and in C++ a whole wall hit costs a small fraction of today's engine steps for the same hit (M19 against M14 x M16, INFERRED product).
Not every contact is a hit: a contact lasting while its surface turns or moves far (the flipper carrying or flipping a ball, a ball rolling along a part) stays
on the engine's lasting path (EngineDesign 7.1 row 6); the frozen frame is wrong there (paper: the flipper's exit moved with a frozen frame).

## 2. The local problem (bodies, unknowns, which contacts join; a contact that starts mid-hit)
Bodies: the ball; what it strikes (a static surface, or a part with its coordinates, mass and drive acting through the hit); every other contact the ball has
when the hit starts (usually the playfield); for a ball-ball hit, both balls and each one's contacts. Nothing else: balls and parts not touching stay outside.
Unknowns: each ball's position, velocity and spin; each contact's grip stretch; each part's coordinate and rate.
Contacts that may start during the hit: every surface or part inside the ball's reach over the hit (found once at the start from the kept world, P1) is carried
with its gap; when a gap closes inside a local step, that contact joins the problem from that instant (how the step is landed there: being proved,
runs/2026-12-04-localhit/brief_prove.md, case b). A ball that reaches another ball mid-hit joins it the same way.
Why this set: it is exactly what acts on the ball while the hit lasts (P5); anything else cannot change the outcome within the hit.
## 3. Stepping inside the hit (energy-exact method, local step size, the Jacobian, the stop at the law's separation)
Method: the engine's own (Q1): implicit midpoint + discrete gradient on the local unknowns only. Energy cannot rise by construction (R1); paper: never rose in
any step, any case (M19, M33, M34). An explicit method was tried: it needs far finer steps to stay within 1 uJ and has no guarantee, so it is not used.
Solving a local step (user 2026-12-04: only the squash is strongly nonlinear; proved on paper and timed, M35): (1) predict each contact's depth from its last
steps; (2) with the depths and each contact's grip/slide mode fixed, the rest is linear (grip spring, damping, spin, a part's motion): one small linear solve;
(3) solve all the contacts' squash depths together (a small system: two contacts pushing one ball are coupled through it); (4) the grip/slide check (grip force
against friction times the squash force): redo (2) if a mode changed or a solved depth differs from the prediction by more than a setting (0.1 % proved).
No full Newton per step. The hit books its own energy; each step's energy from the state (kinetic + squash + grip spring + part), net of drive work, must not
rise by more than 1 uJ (Requirements A 8), else redo (2) at the solved depths. Paper: no step rose (M35).
Local step: a fraction of the hit's contact time; about thirty steps per hit (3 us on a wall hit) was the cheapest that keeps the outcome better than today's.
Sliding friction's direction is nonlinear when the slip turns in the plane: (2) is redone only while the work the direction error can still do over the
step exceeds 1 uJ (the agreed rule; M85: about two rounds per step, answer unchanged). Putting the direction's slope into the solve was tried: fewer
rounds but a bigger solve, slower; not used.
Solved per contact, not per body (user 2026-12-04): the unknowns of (2) and (3) are each contact's few numbers (its squash, its 2 slip directions); each
body's motion follows from the contact forces on it. A ball-ball hit is one squash and two slips, not every body's full motion (paper with the full body
system: M36, far too slow for the simplest collision).
The step's length comes from the hit's own contact time (the engine's existing estimate, design 3.11 F2), so a soft hit takes as many local steps as a hard one;
the fraction is a setting. Slopes: the law's own analytic slopes (FD-checked, M35).
End: the hit ends at the end of the local step where the law's push is zero while the ball leaves (the law's own separation; HitCostDesign 2): the contact
opens, the stored squash energy left at that instant is booked as the law's loss, and the ball flies on. No landing at depth zero.
## 4. The frozen frame (where it holds, where it does not)
The whole gain of this design is that a local step runs only the law, never the engine's machinery. So geometry inside a hit is never an engine probe.
Once, at the hit's start: the search, through the kept world (P1): which shape each contact uses, copied into the hit's local problem.
Each local step: only that shape's closed-form distance and normal (P6's simplest exact shapes: a plane, cylinder, ring or extruded wall; a mesh face as its
plane), a few multiply-adds; a part's surface moved by the part's own coordinate in the local problem (a translating ring; a turning face with its angle).
Why not one frozen frame: exact only on still, flat faces; wrong on a turning surface (paper: the flipper); evaluating the held shape costs about nothing.
The ball reaching a shape the search did not hold (another mesh face) is a new contact (section 2), found from the shapes held at the start.
Depends on P6 (agreed; P6Design.md not yet reviewed): the same shapes serve the lasting path, so this is not a second geometry path.
## 5. Hand-over to and from the engine (state passed, energy book, events to the script R5)
Start: at a predicted touch (touch prediction, design 3.8; hit_event F1 already ends a group step at gap 0). The engine hands over the ball's state, each
member part's state, each contact already touching (its squash and grip stretch) and the shapes in reach (section 4). The rest of the table carries on.
Across a cycle end: a hit longer than what is left of the cycle (a ring or soft rubber hit) keeps its local problem into the next cycle; the ball's state at
the cycle end is reported from it (drawing, script).
End, two ways: (a) the law's own separation (section 3): the exit state goes back (ball position, velocity, spin; each part's coordinate and rate); a contact
still touching (usually the playfield) goes back with its squash and grip stretch and continues on the lasting path. (b) The ball does not leave (it ends
pressed or resting against the surface): after a set number of contact times with no separation the hit hands the same state to the lasting path, where the
contact sets no step (P3). The number is a setting; which one is right is open (the hit / lasting hand-over, EngineDesign 7.1 row 4).
Energy book: the hit's change booked into the engine's book: losses by the law (squash damping, slip, rolling), drive work by the part's drive.
Events (R5): each touch and each switch change during the hit, with its time inside the hit, reported in order at the cycle end, at most 1 ms late.
## 6. Tests (paper per term, C++ timing, bench: the 750-hit bench, cost runs, Gorgar load)
Done on paper and in standalone C++: wall, bumper ring with the playfield, corner with a second wall mid-hit (M19, M33, M34, M35); every law term and slope
checked against finite differences.
Still on paper before a code brief: a ball-ball hit; a hit on a turning part face (stand-up or gate); the no-separation hand-over (section 5 b); a hit carried
across a cycle end.
Build: inside today's engine, behind its own [Contact] key, replacing the hit's stepped points (hit_event) for hits whose shapes are planes or cylinders
(nearly all static reads are one flat face, M6); other hits keep today's path until P6 exists. Proves the method on real tables before the new core.
AGREED (user 2026-12-04): build it in today's engine first.
Bench, against the same exe with the key off: the 750-hit bench (rebuilt index, both sides): path effect within R3; the multiball energy run: no step over
1 uJ; cost runs (multiball, moving parts; diagnostic rows off): time per hit event and the worst frames; one Gorgar load: failed steps, stuck balls, cost.
