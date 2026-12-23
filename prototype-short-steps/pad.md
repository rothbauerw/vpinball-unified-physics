# pad (lead 43 coder, 2026-12-23 13:52-14:07): RoundCostDesign 8.4 slide law in the short-step prototype. 1 build, 0 runs.
STATUS: built, NOT RUN. Both bench sets (l43pdoff, l43pd1) and the off check against l42sc are not run: 6 min went to waiting for the reference chunks, 6.4 min to the build (link about 3.5 min, low memory). DECISION open.
FILES: pad.patch (score.patch + TEMP pad lines, vs a28e251d6); Release\VPXBench_pad.exe md5 98f751f1b5a6e3136f368df7bb6aafaf.
SWITCH: VPX_TEMP_PAD=<ratio>; unset = old slide rule (by reading the code; not yet shown by a run).
CODE: ShortForce: limit and capped force; VerletStep: end stretch x1 = xT + (al x0 - xT) exp(-h k1/cc1), state set from the start force, then from the end force; LhCarry From/Into carry the state; LocalHit resets it at a new hit (S is reused).
CHOICE to know: today's code never lets an element with cc = 0 slide ("cc > 0 && nE > lim"). With PAD set that condition is off, since the brief gives a cc1 = 0 rule. slides_no_damper counts how often it matters.
STATS (gs.txt, 3 lines "TEMP pad ratio .. kind .."; needs VPX_GROUP_STATS): per kind (0 grip, 1 tilt, 2 twist) sliding_steps, loss_below_-1e-6uJ, worst_uJ, slides_no_damper. A sliding step = sliding at its start or its end. Counted with PAD unset too, so off is the comparison.
NOT COVERED: contactsystem.cpp's kept-ball loop also calls VerletStep; its contact changes were not checked for the kept state (VPX_TEMP_ALONE, not used by these runs).
RESTORED: src diff to a28e251d6 empty, VPinballX_BGFX64.exe 0fbf6f2e, claim released; build-bgfx objects are the pad build's.
