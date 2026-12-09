# Bench tools: how to run them

Detail for two tools the testing playbook (TestingPlaybook.md) points to. Current practice only: when a practice changes, edit its line in place; the reason goes in the commit message.

## Accuracy bench (TestingPlaybook section 3)
- Folder `runs\2026-11-01-roll-smooth`: the 750 hits (`replay\*_rp*.txt`, index `replay\index.csv`), the judge and the compare. One copy of each tool, here; older copies in other run folders are stale.
- Replay (12 chunks in parallel), from `runs\2026-11-19-standup-p2\bytes`: `python -I rr.py <tag> <exe full path> C:\Pinball\VPX-Physics\runs\2026-12-07-reads-s5\mode_none.ini -env VPX_TEST_IMPULSES=1`
  (+ `-env VPX_STEP_SCALE=0.5` tag `<tag>k5`, `0.25` tag `<tag>k25`); runs land in `runs\2026-11-19-standup-p2\bytes\bruns`. References: the head's exe with `-env VPX_GROUP_HFIX=1` and `=0.5`
  (make fresh ones when the geometry changed; ~37 s and ~87 s). A set at k1 ~7 s, k0.5 ~30 s, k0.25 ~15 s.
- Judge, from `runs\2026-11-01-roll-smooth`: `python -I judge_hit.py <ref> <ref05> <tag> <tag>k5 <tag>k25 judge_<tag>` (~7 min; writes `judge_judge_<tag>.txt`; do not pipe it into `select -First`).
  Same-vs-same: `python -I cmp_replay.py <base tag> <new tag>` (limits 5 % speed, 2 deg).
- `judge_hit.py` (VPX_STEP_SCALE) judges each hit by the impulse its surface gave (bounce, slide, spin; runs\2026-11-10-hit-judge\design.md):
  noise floor from the 0.5 us twin, step error or fault by convergence, and pass = the exit direction error moves the ball under 1 mm by its next contact.
- `check_imp.py <run out folder>` checks the log adds up to each ball's momentum change.

## VPX driver run, run.ps1 (TestingPlaybook section 4)
- `powershell -ExecutionPolicy Bypass -File runs\2026-10-09-slow-contact\run.ps1 -Name N -Drive <full path> -Table <full> -Ini <full>`, every path full, no helper function wrapping it.
- run.ps1 defaults to the BGFX exe. It refuses a run without `-Drive`; a run that cannot use the driver (load check, restart, real input, the table script acting on the game)
  gives `-NoDriver "<reason>"`, kept in `run_N\nodriver.txt` and `runs\nodriver_runs.txt`.
- `-Vbs` takes a FILE NAME inside `runs\2026-10-09-slow-contact` (a full path breaks it); with `-Drive` the script only logs events.
- Other options: `-NoTrace` (trace is on by default, a huge log), `-Mass`, `-TimeoutS`, `-Seed`, `-Focused`, `-Timing`.
