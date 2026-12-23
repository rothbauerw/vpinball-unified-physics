# stepsplit (lead 43, 2026-12-23): one short hit step, drive_roll, laptop. us per step, timer cost out (raw in l43_split_on1/on2_gs.txt); on1 / on2
| row | playfield us (13193 steps) | share of net sum | calls | wall us (1154 steps) | share | calls |
|---|---|---|---|---|---|---|
| a read setup (Ball copy + Hit; Hit 6672 B, Ball 296 B) | 0.446 / 0.475 | 12 / 12 % | 1.03 | 0.783 / 0.827 | 12 / 11 % | 1.84 |
| b read, G.Probe | 1.484 / 1.539 | 39 / 38 % | 1.03 | 3.139 / 3.262 | 46 / 45 % | 1.84 |
| c RowsOf | 0.037 / 0.115 | 1 / 3 % | 1.05 | 0.062 / 0.160 | 1 / 2 % | 1.85 |
| d ShortForce | 0.723 / 0.780 | 19 / 19 % | 1.04 | 1.366 / 1.422 | 20 / 20 % | 1.03 |
| e HitTrim | 0.024 / 0.026 | 1 / 1 % | 1.00 | 0.037 / 0.042 | 1 / 1 % | 1.00 |
| f scoreboard lines in the anyhit step | 0.035 / 0.035 | 1 / 1 % | 2.00 | 0.022 / 0.030 | 0 / 0 % | 2.00 |
| g the rest (a remainder, so a..g add up by construction) | 1.036 / 1.120 | 27 / 27 % | - | 1.350 / 1.492 | 20 / 21 % | - |
| net sum; timers off, whole step (1 run) | 3.785 / 4.090; 3.826 | | | 6.759 / 7.234; 6.974 | | |
Read a+b: playfield 51 / 49 %, wall 58 / 57 %. h: 1537 reads outside lpStep (setup 0.72 / 0.76, probe 2.99 / 3.16 us each, raw).
Timers on vs off, playfield lpStep: 4.166 (+9 %) / 4.471 (+17 %) vs 3.826; own cost by count +0.38. on2's untimed phases were slower too. Pair 0.0268 us inside a row, 0.0534 whole.
Checks: balls.csv equal in all 3. Steps 14347, reads 17183 in all 3 (sc_roll_gs.txt 14507, 17187); balls.csv differs from l42_sc_roll_e (other build and machine; cause not tested).
Limits: g includes VerletStep's per-term energy booking (cr), on only in stats runs: f is not all the scoreboard cost, g and the total are above a timed run's by an unmeasured amount. c differs 3x between on1 and on2, not explained. Rows timed in one exe with branches left in when off.
