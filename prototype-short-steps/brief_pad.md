# brief_pad (lead 43, 2026-12-23): the agreed grip and slide law (RoundCostDesign 8.4) in the short-step prototype. Opus coder. THROWAWAY prototype, one build.
DECISION: whether short steps, given the same sliding law as their reference, are as accurate as today's engine (then the grip step of plan 8.3 (1) is done) or still have a fault of their own.
TOTAL CAP: 15 minutes wall from your first `date`, 1 build, 2 bench sets. At the cap stop, restore, report.
HAND OVER: runs\2026-12-23-lead43\pad.md (12 lines or less), pad.patch (diff a28e251d6 -- src), Release\VPXBench_pad.exe + md5. The lead runs and judges the accuracy sets.
CORE RULE: change only how a sliding element's force and stretch are formed. No clamps, cutoffs, snaps or special cases; reuse the existing functions, no second copy (DevelopmentRules 2, 3).

START (tree C:\Pinball\VPX-Physics\wt-bench-2, claim in IN_USE.txt): `git diff a28e251d6 -- src` empty; copy build-bgfx\Release\VPinballX_BGFX64.exe to your scratchpad;
`git apply C:\Pinball\VPX-Physics\runs\2026-12-21-lead42\score.patch`.

LAW (paper: pad_paper.py `run`, rule 'pad'; read it first). Per element (grip kind 0, tilt kind 1, twist kind 2), trial force Ev = -k x - cc r as ShortForce forms it now:
- limit = Coef x N, times the ratio when the element was SLIDING at the end of the last step AND its kind is 0 or 2 (both are Coulomb sliding; the rolling limit, kind 1, is not: ratio 1).
- |Ev| <= limit: gripping, as now. |Ev| > limit: sliding, the force = Ev / |Ev| x (Coef N x ratio for kinds 0 and 2, Coef N for kind 1).
- the sliding element's end stretch (VerletStep, the block 'an element past its cap at the end slides'): today x1 = -Ev / k at once. New: xT = -Ev1 / k1 (Ev1 the capped end force),
  xs = al x0 (the start stretch with the step's patch factor, no motion term), x1 = xT + (xs - xT) exp(-h k1 / cc1). Derivation: spring + damper carry the capped force,
  k x + cc dx/dt = -Ev, solved over the step with the end's k, cc and force. cc1 = 0: x1 = xT.
- each element's gripping / sliding state is kept from step to step and in the carry across cycles beside the stretches (a new contact: gripping). It must start the next step as it ended the last.
The loss of a sliding step (VerletStep's identity -wMv - dS) must be >= 0: count steps with a loss below -1e-6 uJ and print the worst (the anyhit stats line).
SWITCH: env VPX_TEMP_PAD=<ratio> (1 or 0.8), read once; unset = today's prototype code path unchanged. Every line /* TEMP pad */.
Send the lead (SendMessage to "main") only if something here cannot be done as written; otherwise go on without waiting.

BUILD: TestingPlaybook section 2's cmake line in wt-bench-2\build-bgfx, foreground with a 600 s timeout. Copy to Release\VPXBench_pad.exe. IMPORTANT: the lead runs bench chunks at the same time
until your build starts: before building, wait until no VPXBench_* process runs (tasklist), at most 3 minutes, since memory is short. Never more than one VPX at a time.
RUNS (from runs\2026-11-19-standup-p2\bytes; ALWAYS -j 1, never rr.py; memory is short):
 python -I b.py l43pdoff C:\Pinball\VPX-Physics\wt-bench-2\build-bgfx\Release\VPXBench_pad.exe C:\Pinball\VPX-Physics\runs\2026-12-21-lead42\anyhit\keys_any.txt gorp4,strp2 -j 1 -env VPX_TEST_IMPULSES=1 -env VPX_TEMP_ANYHIT=1 -env "VPX_TEMP_ANYTERMS=@RUN@\any_A.csv" -env "VPX_GROUP_STATS=@RUN@\gs.txt"
 the same with tag l43pd1 and -env VPX_TEMP_PAD=1.
CHECK: off against l42sc with runs\2026-11-01-roll-smooth\cmp_replay.py: 0 of the hits over its limits (not byte-equal: another compiler version). PAD=1: runs, no stuck ball, loss count.
END: src back to a28e251d6's (diff empty), VPinballX_BGFX64.exe restored (md5 0fbf6f2e), release line. Edit tool for source. No launcher scripts, no background jobs, no commit / stash / checkout.
Report measured and inferred apart.
