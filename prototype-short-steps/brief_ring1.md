# brief_ring1 (lead 43, 2026-12-23): a round edge (ring span) is ONE contact with one push, friction per cell. Opus coder, one build. THROWAWAY prototype.
DECISION: whether the short steps pass the per-contact check on every contact kind and stop making energy at round edges (plan 8.3 step 1: the last known push fault).
TOTAL CAP: 15 minutes wall from your first `date` (user told 2026-12-23), 1 build. No bench sets: the lead runs the check and the sets.
HAND OVER: runs\2026-12-23-lead43\ring1.patch (diff a28e251d6 -- src), Release\VPXBench_ring1.exe + md5, ring1.md (8 lines or less); tree and exe restored; a short final message.

FAULT (sepc.md, GATE M3): with rim_cells on, the read lists each touched rim cell as its own node (kind kRing, Entry node d = C.dk); sepc made each cell a contact WITH a push. A cell's depth is its
friction load's, not a share of the ring's energy: the pushes no longer add to the ring's stored energy (off by up to 72 %).
LAW (agreed: ContactIdentityDesign section 2 'a ring is ONE contact, its friction acts at each of its nodes', 5.3-5.4; StaticSurfaceDesign 8, 10.8):
1. Push, damping, depth rate, touch, separation and step length of a ring span: once per span, from the span's own energy depth, normal and slope as the read computes them (its own term: OwnTerms, FeatAnswer::Ring's
   node, before FeaturePressed replaces the span's node by its cells). It must sum with the item's other contacts to the item's merged energy (sum D^2.5).
2. Grip, rolling and twist: per cell, each on its own normal, point and load, the load as today's friction groups take it for a ring cell. A cell has no push, no damper and no energy.
   How: a flag per slot (pushes / grips), not a new kind of object; a ring = one pushing slot + its cells' gripping slots. A ring with one cell or no cells listed: one slot doing both.
3. If the span's own energy answer does not reach the Hit today, carry it there in one new field, TEMP; no second computation.
No clamps, cutoffs, special cases by surface name. All other kinds unchanged.
CHECK CODE: M3's check (VPX_TEMP_SEPCHK) compares pushing slots only; add the item's sum of pushing slots' V against the merged depth's for rings.

START: wt-bench-2, claim, `git diff a28e251d6 -- src` empty, keep VPinballX_BGFX64.exe (md5 0fbf6f2e), apply runs\2026-12-23-lead43\sepc.patch. Lines /* TEMP ring1 */. Same switch (VPX_TEMP_SEPC=1).
If the span's energy depth cannot be had without a design choice, stop and tell the lead (SendMessage to "main") at once. BUILD per TestingPlaybook section 2; check no VPXBench_* runs first.
END: src diff empty, exe restored (md5), release line. Edit tool for source; no launcher scripts, no background jobs, no commit / stash / checkout.
