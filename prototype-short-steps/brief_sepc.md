# brief_sepc (lead 43, 2026-12-23): each contact on its own in the short-step prototype. Opus coder, MANAGED by the lead. THROWAWAY.
DECISION: whether short steps with one contact per pressed place are as accurate as today's engine and stop making energy at corners and creases (plan 8.3 step 1), or have another fault.
TOTAL CAP: 60 minutes wall from your first `date` (user OK 2026-12-23), 2 builds, 4 bench sets of 4 chunks. One VPX batch at a time, -j 2 at most, nothing running during a build. The lead's reference chunks (VPXBench_sq.exe) may still run at your start: they end by themselves; wait for them before your build.
HAND OVER: runs\2026-12-23-lead43\sepc.md (15 lines or less), sepc.patch (diff a28e251d6 -- src), Release\VPXBench_sepc.exe + md5; tree and exe restored. The lead judges the sets.

FAULT (log.md, WALL TRACE): TempAnyRead returns the item's MERGED depth and normal (FoldSum: D^2.5 = sum d^2.5) and drops grad, the depth's slope along the normal. Two contacts on one object
become one, with the wrong push, closing rate and grip direction.

LAW (agreed: ContactIdentityDesign 5.2-5.5, P6Design 3.2-3.3; nothing new here):
1. A contact = one pressed patch of the item's read (Hit::pat[p], npat; npat 0 or 1: the read's one answer): its own depth d, normal n, slope grad, radius. The read has already joined faces
   whose crease is pressed and applied the crease cut and the sinking (soft_cut, soft_sink): do not redo or undo any of it.
2. Push F(d) x grad along n. Rate of the depth: -grad (n . v), in EVERY place a closing speed or depth prediction is used: PushAt, DPk / DOfE's energy (check the effective mass: m / grad^2),
   WnClose, HitH, TouchRoot's three uses, HitTrim, exit cut, ReadNow's plane form (dA), the energy books. One helper, not a factor pasted in each place.
3. Friction, rolling and twist per contact on its own normal, point and load. The load N the limits take: as today's friction groups take it (GroupLoad, groupstep.h:10397): read it, state it.
4. Each contact keeps its own squash, stretches, sliding state (padSl), touching flags. Contacts are matched from step to step by today's code (ContactList::Match and what CidGroups uses for joins
   and splits): call it; no second copy. A new contact starts with no stretch, gripping; a join combines the stretches by the parallel rule; a split carries them on.
5. A second place that starts pressing inside a step: end the step at its touch as an open contact's touch is ended now, from its gap if the read gives one; if it does not, say so in the plan.
6. A hit ends when every contact has separated. More contacts than LhSolve::kC: the hit is refused before it starts or handed over (counted), never cut short silently.
No clamps, cutoffs, snaps or special cases per shape. Item-to-contact index: one map, used by the write-back (LhWrite), the impulse log (LhImp) and the carry (LhCarry).

ORDER
M1 (no edit): read the code; send the lead (SendMessage to "main") a plan of 20 lines or less: the contact map, the matching calls, where grad enters, point 5, what the write-back does with several
   contacts of one item, and what will not be handled. WAIT for the lead's OK.
M2 code under env VPX_TEMP_SEPC=1 (read once; unset = pad.patch's behaviour). Start: wt-bench-2, claim, src diff to a28e251d6 empty, keep VPinballX_BGFX64.exe (md5 0fbf6f2e), apply
   runs\2026-12-23-lead43\pad.patch. Every line /* TEMP sepc */. Build per TestingPlaybook section 2.
M3 GATE before any accuracy set (CLAUDE.md 4): every contact's force against central differences of its own stored energy, and its depth rate against the read's depth at moved centres, on steps with
   2 or more contacts (diagnostic under its own env, a few hundred steps from strp2 and gorp4): worst relative error for one-contact and several-contact steps. State it. If it fails, stop.
M4 sets (b.py, tags l43se_off, l43se_on; chunks gorp1,gorp4,strp2,strp4; keys runs\2026-12-23-lead43\keys_any_fe0_h60.txt; env VPX_TEST_IMPULSES=1, VPX_TEMP_ANYHIT=1, VPX_TEMP_PAD=1,
   VPX_TEMP_ANYTERMS and VPX_GROUP_STATS as in brief_pad.md). Off against l43p1h with cmp_replay.py: 0 hits over its limits.
END: src diff empty, exe restored, release line. Edit tool for source; no launcher scripts, no background jobs, no commit / stash / checkout. Measured and inferred apart.
