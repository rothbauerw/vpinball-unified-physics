# Reads design: no contact is read again unless an input of its read changed (lead 22, 2026-12-06; reviewed with the user section by section)

Objective (user 2026-12-06): nothing in a cycle is redone or recalculated unless its inputs changed; every unnecessary read goes, also those that take work,
done right the first time. Success: counts per cycle (work repeated with unchanged inputs = 0), ball paths byte-identical, no new faults, snapshot
self-test unchanged. Facts: runs/2026-12-06-lead22/inventory.md (every repeated read) and reads_facts.md (every zero source and read site, file:line).
Sections: 1 zero point out, push-out in; 2 cycle start; 3 between steps; 4 cycle end; 5 one energy formula; 6 small repeats.

## 1. Zero point out, push-out in (AGREED by the user 2026-12-06)
- Deleted: every stored zero (item dZero, per-term and per-patch tZero, SurfaceState gs.zero / tZero, ball-pair zero) and every read that only sets or
  moves one: ZeroInside / FirstSightPatches at the carry-in (one extra probe per untouched contact every cycle), the cycle-start depth comparison
  (CS ~3220-3291), Accept's back-out (BackOutPatches, term re-probe), StartMerges, the carry-out zero reads, the first-sight and hand-in probes, RingHandIn's
  zero probes (reads_facts.md A1-A14).
- Replaced by P6Design 3.5 (AGREED 2026-12-03): a ball found inside something is pushed out along all its pressing directions at once, position only,
  velocity unchanged, its pressing contacts cleared; WARN + count + notice (DevelopmentRules 8).
- Checked only after an event that can cause it: a script or driver placement (marked today, NotePlaced), a new contact row, a part moved outside a step
  (no marker today: one is added).
- Normal play: no zero set in Gorgar MB, stress v2 or the 12-ball drive (counters 0): ball paths byte-identical expected.
- Before code: P6Design's paper check of the push-out against the recorded faults (along the velocity, M82; along a tilted normal, M91): no energy added,
  nothing deepened. Open from P6 (Q3): a ball squeezed tighter than its diameter.
- When the push-out fails (user 2026-12-07, after runs/2026-12-07-pushout-gaps: balls jammed in a slot too narrow, a pocket too small): no search, no
  zero. A net catches the failure and alerts (counted, WARN + notice, DevelopmentRules 8; KeepDesign 2.7: nets warn and count only). The ball is FROZEN where it is: out of the contacts, not stepped, not queried, not grouped (no cost to the rest of the table), as a kicker-held
  ball (checked 2026-12-07: a held ball, w.held CS:502, has no surface rows CS:1080, gets no gravity, nudge or magnets CS:422, and moves only as given
  (PinHeld, x = Given(h)); its ball-pair contacts stay, so other balls hit it as a ball with given motion, here zero: they bounce off it); WARN + notice with the ball and the place. It stays until the script moves or removes it; that placement goes through the push-out again.
  A ball the script puts where it cannot fit staying stuck is the table's fault, not the physics' (user). Read cap of the push-out: 200 (C2 needed 113).
- Side (user 2026-12-07): the shortest move, always (a ball centred past a thin wall's middle goes out the far side; on a low wall it may lift onto the
  top: runs/2026-12-07-pushout-gaps g2). A ball cannot get into a surface on its own: only a placement puts it there (script, new ball, animation). Found
  inside with no placement = an engine fault (the energy reach and touch prediction must catch every contact): the net alerts; no rule for it.
- BUILT as reads piece 5 (2026-12-07, runs/2026-12-07-reads-p5, build 6 = reads_p5c.patch): every stored zero deleted; the push-out (PushOut, Hildreth's
  dual coordinate ascent on C7's linearised QP; ends when the violation is under 1e-9 m and the last move under 1e-10 m; 200 reads) runs once per cycle
  after the gather. Every contact within the reach (2 R) is a constraint, slack ones too (C7): a pressed one by its patch read, a clear static one by a
  nearest-point read (ContactSurface::ProbeNearest at R + reach). Not ProbePatches there: its depth is the Hertz energy sum of every pressed peak, not a
  distance (build 5: 5.8 mm false overlaps, balls lifted or frozen). A clear moving part likewise, by its own geometry's true distance
  (ContactMovingPart::ProbeNearest; hinges the deepest piece, moving meshes every face). Fixed 2026-12-07 (runs/2026-12-07-skirt-lead, brief_pf): moving
  parts had no slack row, the step landed a ball on the part, the row went and the next step put it back inside (200 reads, FAILED, a 52.9 m/s ring
  launch); the net now judges 'inside' at x0, where a failed ball stays.
  Bands are not in the push-out (rule 10b); their found-inside check reads the taut path (PathDist). hit_law_end / local_hit off with a WARN (to-do 1.63).
  Measured: C1 / Gorgar MB identical up to the first push-out (the driver respawn, 4412 / 4414 ms), every push-out a ball pair, kinetic energy unchanged,
  none frozen; snapshot 0 of 15001; overlap drive: a ball 1.7 mm out of a ring, pairs split equally, three coincident balls to touching; stress: the
  start push-outs equal the old start seats. Not measured: reads removed per cycle, timing. Open: a ball found inside a band (to-do 3.10).
- Bands: rule 10b stays. CordFixed's d0 was a stored zero: deleted with the rest (piece 5).

## 2. Cycle start: no read when nothing changed (AGREED by the user 2026-12-06)
- Each contact row keeps its last accepted read of the previous cycle (with its step pieces). The rebuilt group (until groups are kept) and the energy
  check's start value take it instead of reading.
- Read again only when: the ball was placed (NotePlaced); the contact is new; the ball's face set changed (compare what the query found, not that it ran:
  FinderRun bumps ver every run); a settings reload (ReloadChangedIni, contactsystem.cpp:183-196: on focus gain when the ini file changed; drop every kept read).
- Moving parts (CORRECTED 2026-12-07, code check): only a row that was in the ball's group at the last Accept keeps its read (the part moved only
  inside that group). A row outside the group (the part may have moved alone, PartAdvance contactparthost.cpp:53-56) has no kept read: section 6's gap
  bound decides whether it is read at all. Script or animation moves are section 1's non-physical events.
- Proof: a kept read equals a fresh read on the same faces (byte-identical ball paths).
BUILT as reads piece 4 with section 6's grouping part read (2026-12-07, runs/2026-12-07-reads-p4): a read keeps its raw reff / kb / ktb and the shape's
held values are applied at use by one function (SurfaceShape::Held), so a kept read equals a fresh one (the held radius is set per cycle from touching:
the first cause found); face check by a per-ball count of query runs; a parked part row's gap lowered each cycle by the ball's move and the part's move
bound stored at that cycle's start (check mode: 0 skip misses); ProbeOff is each part probe's own first test. Byte-identical on C1, Gorgar MB, stress v2;
snapshot 0 of 15001. C1 per cycle: step start 14.3 -> 4.9 reads; cycle-start group setup 2.2 read / 9.4 kept; energy check 0.9 read / 9.2 kept.

## 3. Between steps: the accepted round's result is written, not read again (AGREED by the user 2026-12-06)
- The solver's last round reads every in-reach contact at the accepted position (that is how it converged). Accept WRITES that result to each contact
  (today: discarded by stamp++, GS:13453, and read again by the next step's ChooseStep, GS:6079-6083: 27.4 reads, 17.4 us per C1 cycle).
- Needs: the result kept for every contact (today only the layered ones, h1c/hmc); the step pieces (StepPieces) built at Accept from it, so the probe's
  segment data is kept with it; a moving part's cycle list left on after Accept (commit d1686ab7f: list vs every piece bit-identical); every solve exit
  accepting the last round's position.
- Exactness (code check 2026-12-07, runs/2026-12-06-lead22/log.md): the result is copied inside Eval from its own read (h1), never from the trial cache
  (h1c/hmc, qEnd/qMid: an untaken trial, InRange or a stick-zone trial, overwrites them after the last Eval, GS:12962-13016, 8882-8902); the two exits that
  end on another point than their last read (line search with nothing in range GS:12913-12915: accepted at the move's start with the rejected guess's
  data, up to a whole solver move apart, frequency unknown: counted in the first build; noise stop with tolEndRes > 0 GS:13162-13164: a body part and a
  rubber-layer contact in one group, below the noise threshold) get a final Eval at x (user 2026-12-07: fixed here, no separate to-do item); trial poses computed exactly as Accept's (button cap q + dq, buttoncap.h:248; bat pivot P + d1, batgroup.h:180, 304, 627-628); a drop target
  changing phase in the step gets a fresh read; ChooseStep takes the part's cycle-list read (hinge piece sum: termArrival, GS:6154-6166); an energy step's
  Restore drops the written results (GS:12197-12206).
- Read fresh: a contact out of reach in the last step (no result), a contact joined mid-step, every contact after an energy step (it moves the balls).
- Retries of a step reference the start results (no copies); a moving part is not re-read per retry; the law is taken once per step.

BUILT with section 4 as reads piece 1 (2026-12-07, runs/2026-12-07-reads-p1): byte-identical ball paths on C1, Gorgar MB and stress v2, snapshot
self-test 0 of 15001. Kept fresh in piece 1 (counted, for the next piece): the two solve exits, the button cap / bat pulse / drop target phase, hinge
cycle-list items, items with a zero (ball-pair zeros from the test driver's respawn placing a ball on another, testdriver.cpp:42). C1 step-start reads:
14.4 probed + 6.2 taken from the written result per cycle.
Piece 2 (2026-12-07, runs/2026-12-07-reads-p2): the two solve exits end with an Eval at the accepted x (counted 0 on C1, Gorgar MB, stress v2: checked
by code review only); button cap and bat pivot trial poses formed as Accept forms them (bat: pivotEndX - (pivotMoveX - s), exact at the end trial);
hinge cycle-list reads written. Ball paths byte-identical to piece 1 on all three drives; snapshot 0 of 15001. Section 3 done; zero refusals stay until
section 1.

## 4. Cycle end: no reads (AGREED by the user 2026-12-06)
- Every end value comes from the results written at the last Accept: the energy books (ShapesContactJ / PartContactJ -> ItemHeldJ, g.Energy() of part
  groups), the hit event's normal and speed (ringStep CS:3359), the read kept for the next cycle (section 2). Zero-only carry-out reads went in section 1.
- Exception: a cycle that ended in an energy step (it moves the balls after the last Accept): one fresh read, counted; the energy step is itself a warned net.
- The energy check's own reads (ContactHolds) are section 5.

## 5. One energy formula (AGREED by the user 2026-12-06)
- The cycle's energy check (EnergyCheckStart / End) sums each contact's energy by the group's law (Item: Energy + ShearE + RollE) from the results written
  at Accept; the end value is kept as the next cycle's start (section 2). ContactHolds' own reads (about 26 per C1 cycle) and its copy of the law go,
  with its old-loop branch (group false).
- Why the group's: it is the energy the solver stores and conserves. ContactHolds (CS:2145-2183) lacks the rolling and twist springs (roll_model 1,
  default), the multi-piece grip (pmEs) and moving parts, clamps the depth at 0.999 hL, and has the old loop's layer term; its endStored feeds the next
  cycle's energy bound, which therefore misses those terms (ModelStandards trap: a bound built term by term).
- Ball paths may change (the bound sizes the search and grouping): judged on the 750-hit bench and the stress table, not by byte identity.
- PLAN (lead 23, 2026-12-07, for review; facts: runs/2026-12-07-reads-s5/facts.md at 4b7480ce1; the band-island pair law fixed first, 4e40872b0):
  Today the check runs outside the group: EnergyCheckStart before the islands (kept value or ContactHolds), EnergyCheckEnd after each island, every
  row read fresh (CS:2485), pairs by PairHolds from the centres. ContactHolds lacks rolling + twist, the multi-piece and level grip (pmEs, pmLev),
  clamps at 0.999 hL, counts overlapped rows that are not touching; its old-loop branch (groupLoop false: a new ball's first start, a ball only ever
  in band islands) has a layer term of its own and a shear always 0 (st is never written).
  Piece 1, one formula: the check's start and end per ball are taken inside CordIsland from the group: start from each item's start read (the kept
  read or a fresh probe, StartRead, piece 4), end from each item's written result (ItemHeldJ), touching items only, as Group::Energy counts them.
  The end writes what the bound and the push-out read today: each row's endHeld / endDepth, the ball's endStored (its static rows only: part items stay
  in the part's squashJ, band posts and plate in heldJ, so nothing counts twice), each pair's endHeld / endDepth (half to each ball as today); the
  bound reads ps->endHeld instead of PairHolds. Rows not made items (no faces, part out) hold 0; a ball not stepped (asleep, held) keeps its values.
  Deleted: ContactHolds, PairHolds, the check's own reads (about 26 per C1 cycle). Paths may change (the bound gains the missing terms).
  Piece 2, the old loop's hand-in: groupLoop, RingHandIn (it resets a band ball's kept stretch at its first ring island, CS:2718-2729) and the row's
  RubberState st (written only by Reset) deleted. Paths may change for band balls entering a ring island.
  Each piece: stress, Gorgar C1 and MB against the piece before (first difference and its cause), fault counts, snapshot 0, reads per cycle by kind;
  piece 1 also the 750-hit bench (cmp_replay). (How short the old bound was is not measured: no decision depends on it.)
  Not covered (rule 7): magnets enter the bound as a force (each ball's magReach in its acceleration, CS:939, 1564), not as field energy: adding the
  group's FieldEnergy / FormEnergy too would count the pull twice; the pull taken at the ball's place is to-do 1.41; a ball asleep for long keeps its last end values (an upper bound, its
  stretch unchanged); an energy step's contacts read fresh by ItemHeldJ (as today).
- BUILT as section 5 piece 1 (2026-12-07, runs/2026-12-07-reads-s5): the check inside CordIsland (ItemStartJ / ItemHeldJ, one ItemJ), ContactHolds,
  PairHolds, EnergyCheckStart / End deleted; the bound reads ps.endHeld. Ball paths byte-identical on stress, C1, Gorgar MB and the 750-hit bench;
  snapshot 0 of 15001; C1 start-check probes 1.58 -> 0.22 per cycle, end books from written results (ContactHolds' every-row end probes gone).
  A moving part with no group part now counts as a fixed shape in endStored (it is in no part's squashJ).
- BUILT as section 5 piece 2 (2026-12-07): groupLoop, RingHandIn and the row's RubberState st deleted. Stress, C1, Gorgar MB, stress bench
  byte-identical; snapshot 0. Gorgar bench: two balls starting beside a band keep their carried grip (first sample ~2 um apart, 3-7 mm at the end);
  15 others differ in spin last digits only (RingHandIn wrote defaults for them: /fp:fast codegen, trap 112, INFERRED). Section 5 done.

## 6. Small repeats (AGREED by the user 2026-12-06)
- Once per cycle, reused: a part's distance bound (CullDist at posStart, CS:964 and TablePart1 812/829), ball-pair gaps (CS:1415, 1553, 2204), the energy
  bound's sums (body energies, band holds, part caps: CullPrepare and every ReachEnergy round recompute them; only the grouping changes between rounds).
- A direct link from each ball pair's record to its balls (KeepDesign 2.3, agreed): no FindPair search (about 9 per pair per cycle).
- Once per cycle, not per group / part: the magnet pulls copy (CS:2917-2927), gravity + nudge (PartGravitySI), Sources' ExternalVelocityIncrement (twice today).
- Diagnostics only when their switch is on: lastHosts joined/left counters, g_partWorkMax keyed by type name every round, the trace's island search.
- The grouping's part read (ReachLinks mp->Probe, CS:1668-1676, every ball-part row every cycle) (CHANGED with the user 2026-12-07): a row in the
  ball's group takes its kept read (gap = minus the largest kept per-surface depth; same geometry function, code check 2026-12-07; a part off or not solid:
  infinite gap). A row outside the group keeps its last measured gap and lowers it each cycle by the ball's travel bound and the part's surface move
  bound (both from the energy bound, already computed); it is read only when that bound can no longer rule out a touch this cycle. Count those reads.

## Before any code brief
- Section 1: P6's check C7 is done (runs/2026-12-05-p6/C_c7_out.txt, FAILS: none; extra cases runs/2026-12-06-pushout-paper). Open on paper: several
  balls squeezed together (C7's search and net are one-ball only); a ball placed past the middle of a thin wall (pushed out the far side). The brief names
  who sets the allowed depth for every surface kind (moving parts and band post rings included) and searches every surface within reach of the whole move.
  CordFixed d0 (band_path 1): a value stored where the ball was found, no energy (bandpath.h never reads it): set to 0; the post rings' zero goes with the
  item zero; band_path 0 is deleted (to-do 3.9). Stale 'C7 not done' lines to fix: P6Design:368, EngineDesign ~531.
- Sections 3 and 6: code checked 2026-12-07 (changes above).
- Pieces (each measured against the baseline before the next; order for the user): exact pieces first (sections 3, 4, 6; then 2), proven by
  byte-identical ball paths; then section 1 (byte-identical in normal play + an overlap shot); then section 5 (bench + stress).
