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
- Bands: rule 10b stays. Whether CordFixed's d0 is a stored zero or the cord's geometry is to be checked before the brief.

## 2. Cycle start: no read when nothing changed (AGREED by the user 2026-12-06)
- Each contact row keeps its last accepted read of the previous cycle (with its step pieces). The rebuilt group (until groups are kept) and the energy
  check's start value take it instead of reading.
- Read again only when: the ball was placed (NotePlaced); the contact is new; the ball's face set changed (compare what the query found, not that it ran:
  FinderRun bumps ver every run); a settings reload (ReloadChangedIni, contactsystem.cpp:183-196: on focus gain when the ini file changed; drop every kept read).
- No part marker: parts move only inside the group of a ball that reads them; a part stepped alone (PartAdvance, rest of the cycle) has no ball reading it
  (its rows parked). Script or animation moves are section 1's non-physical events.
- Proof: a kept read equals a fresh read on the same faces (byte-identical ball paths).

## 3. Between steps: the accepted round's result is written, not read again (AGREED by the user 2026-12-06)
- The solver's last round reads every in-reach contact at the accepted position (that is how it converged). Accept WRITES that result to each contact
  (today: discarded by stamp++, GS:13453, and read again by the next step's ChooseStep, GS:6079-6083: 27.4 reads, 17.4 us per C1 cycle).
- Needs: the result kept for every contact (today only the layered ones, h1c/hmc); the step pieces (StepPieces) built at Accept from it, so the probe's
  segment data is kept with it; a moving part's cycle list left on after Accept (commit d1686ab7f: list vs every piece bit-identical); every solve exit
  accepting the last round's position (converge branch GS:12788-12802 checked; the others to check).
- Read fresh: a contact out of reach in the last step (no result), a contact joined mid-step, every contact after an energy step (it moves the balls).
- Retries of a step reference the start results (no copies); a moving part is not re-read per retry; the law is taken once per step.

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

## 6. Small repeats (AGREED by the user 2026-12-06)
- Once per cycle, reused: a part's distance bound (CullDist at posStart, CS:964 and TablePart1 812/829), ball-pair gaps (CS:1415, 1553, 2204), the energy
  bound's sums (body energies, band holds, part caps: CullPrepare and every ReachEnergy round recompute them; only the grouping changes between rounds).
- A direct link from each ball pair's record to its balls (KeepDesign 2.3, agreed): no FindPair search (about 9 per pair per cycle).
- Once per cycle, not per group / part: the magnet pulls copy (CS:2917-2927), gravity + nudge (PartGravitySI), Sources' ExternalVelocityIncrement (twice today).
- Diagnostics only when their switch is on: lastHosts joined/left counters, g_partWorkMax keyed by type name every round, the trace's island search.
- The grouping's part read (ReachLinks mp->Probe, CS:1675) takes section 2's kept read; fresh only under section 2's rules (a different probe function:
  its equality with the group's read is to be proven).

## Before any code brief
- Section 1: P6Design's paper check of the push-out (M82, M91; no energy added, nothing deepened); CordFixed's d0 (stored zero or geometry).
- Section 3: every solve exit accepts the last round's position. Section 6: ReachLinks' probe against the group's.
- Pieces (each measured against the baseline before the next; order for the user): exact pieces first (sections 3, 4, 6; then 2), proven by
  byte-identical ball paths; then section 1 (byte-identical in normal play + an overlap shot); then section 5 (bench + stress).
