# brief_stepsplit (lead 43, 2026-12-23): where one short hit step's ~0.9 us goes. Opus coder, one build. Measurement only, no fix. THROWAWAY.
DECISION: whether the new core needs its own cheaper shape read from the start (the read is most of a step), or can call today's read (it is not).
TOTAL CAP: 15 minutes wall from your first `date`, 1 build, 3 runs, one run per tool call. At the cap stop and report what you have.
HAND OVER: runs\2026-12-23-lead43\stepsplit.md (15 lines or less) + stepsplit.patch (diff a28e251d6 -- src); then your final message: the same table. No recommendation.
MACHINE: a laptop (Ryzen 7 4700U). Earlier times are another machine's: do not compare us with them, only shares and counts.

START (tree C:\Pinball\VPX-Physics\wt-bench-2): read IN_USE.txt's last lines; if claimed by another, stop. Append a claim line. `git diff a28e251d6 -- src` must be empty.
Copy build-bgfx\Release\VPinballX_BGFX64.exe to your scratchpad (to restore). `git apply C:\Pinball\VPX-Physics\runs\2026-12-21-lead42\score.patch` (it applies clean).

ADD (all in src\physics\groupstep.h if possible, each line /* TEMP stepsplit */), under env VPX_TEMP_STEPSPLIT=1 read once into a static bool; reuse the __rdtsc clock of
the phase timers (lap / TouchStats lhPh). Static accumulators of ticks and call counts, playfield hits and other hits apart if cheap, printed on one new line beside
'local phase playfield' in the VPX_GROUP_STATS output, in us per step and calls per step:
 a. TempAnyRead setup: the Ball copy and the construction of Hit hp (also print sizeof(Hit), sizeof(Ball)).
 b. TempAnyRead: the G.Probe call alone.
 c. ReadNow outside the read: the RowsOf calls.
 d. ShortForce (every call from the anyhit step, inside VerletStep's end evaluation too; no double counting with b).
 e. HitTrim.
 f. the scoreboard and bookkeeping lines inside the anyhit step (aLoss2, the wobble block, TempAloneHitCyc, aCr).
 g. everything else in the lpStep phase (= lpStep total - a..f).
Only time inside the lpStep phase counts; a read made in another phase goes to its own count (h), so a..g add up to lpStep.
Timer cost: time ~1000 empty rdtsc pairs once, print the mean, and give each row raw and with (its pairs x that cost) taken out.

BUILD: the cmake command of docs\unified-physics\TestingPlaybook.md section 2, from wt-bench-2\build-bgfx, in the foreground. Check the exe's time. Copy it to Release\VPXBench_stepsplit.exe.
RUNS (scoreboard\README.md section 1's play command, drive_roll, with -Exe C:\Pinball\VPX-Physics\wt-bench-2\build-bgfx\Release\VPXBench_stepsplit.exe and VPX_GROUP_STATS / VPX_TEMP_ANYTERMS
paths in runs\2026-12-23-lead43). Names l43_split_on1, l43_split_off, l43_split_on2; STEPSPLIT=1 on the on runs, unset on the off run.
CHECK: balls.csv equal in all 3 runs; lpStep us per step on vs off (says how much the timers disturb it); steps ~14500 and reads ~17200 as sc_roll_gs.txt; a..g add up.

END: tree back to a28e251d6's src (git diff empty), VPinballX_BGFX64.exe restored from your copy (md5 checked), release line in IN_USE.txt.
Edit tool for source, Write tool for the .md. No launcher scripts, no background processes, no git commit / stash / checkout of another commit. Leave wt-bench and wt-bench-3 alone.
If anything cannot be done as written, stop and say so.
