# Simplicity check before the new core (lead 43, 2026-12-23; user: "before we get too far down the road"; DRAFT, to decide with the user piece by piece)
Rule (CLAUDE.md 2): question, remove, simplify, then build. A piece goes into the core only if it serves a named behaviour and an experiment shows it pays.
Scope: one ball on fixed surfaces (RoundCostDesign 8.3). Moving parts, bands, piles and magnets get their own check when their phase starts.
How measured [meas]: the full bench (748 real hits), short-step prototype (VPXBench_frame.exe), one piece switched off per run (runs/2026-12-23-lead43/ablate.sh, tags l43ab_*).
"Hits changed" = hits whose exit direction moves over 2 deg against everything on. LIMITS: single hits only: no long rolling, no ball at rest in a hole or cup, no pile. The
reference uses the same laws, so it says what a piece changes, not whether it is right.

## 1. Goes away by itself in the core (no choice needed; the core never gets it)
- The round-by-round solver and all that feeds it: its slopes (lever_roll_slope, twist_slope, push_average, gonzalez_mass), its handling of the grip / slide bend (stick_zone_trial,
  friction_edge, edge_guess_switch), first guesses (ball_guess_kept), round limits (newton_energy_tol), step halving on failure. Holds only while every later phase can also do without
  a solver: piles are the open one (RoundCostDesign 8, phase 4).
- The hit's special start, its time limit, the carry across cycles and the hand-back to today's engine (hit_event, lasting_rule, local_hit, local_hit_hold): 533 hand-backs in the bench run.
- Grouping balls by energy reach, copying the contact state in and out each cycle.

## 2. To decide, one by one
| # | Piece | Serves | Measured | Lead's proposal |
|---|---|---|---|---|
| 1 | Dents lowering each other (soft_sink) | two close dents push a little less | bench: 1 hit changed, 5 -> 6 bad hits. Play, 60 single balls of 1 s: path touched on 1 (Gorgar), 32 (Monster Bash), 44 (Jive Time); at the first such hit the speed changes by under 0.0004 m/s in half of them, over 1 % in 5 of 67, 3.5 % at most. With it on, today's solver failed on 3 more balls (Jive Time posts). A ball at rest in a cup not measured | drop from the core (user leans so, 12-23) |
| 2 | Each face counts only its own side of a pressed crease (soft_cut) | no double push at a shallow crease | bench: 5 hits changed, 5 -> 10 bad hits, up to 14 deg. Play (as row 1, soft_sink off): clean first changes on 144 of 180 balls (Gorgar 49, Monster Bash 48, Jive Time 47); over 1 % of the ball's speed 30, over 5 % 4, largest 10 % | keep |
| 3 | Contacts tracked through merging and splitting | grip carried on | bench: 17 merges / splits in 730,000 short steps, 8,400 hits. Play (180 single balls of 1 s, Gorgar, Monster Bash, Jive Time; VPX_CONTACT_LIST): in 225,000 steps with a contact, 8 merges / splits, about 900 moves onto the next face, the rest unchanged | simpler: a contact continues the nearest one it touches on the same object and keeps its grip; at a merge or split one contact carries the grip on, any other lets go or starts fresh (energy can only fall). Today: about 150 lines of sharing rules. Effect of the simple rule: bench 0 hits moved (max under 0.05 deg); play and slow rolls, 360 balls: 8 changed, 1.5 mm at most after a second; energy gains no worse (47 -> 45 hits) |
| 4 | Curves recognised in drawn meshes (mesh_curves) | a drawn cylinder or cone is round, not faceted | bench: 4 hits changed, 5 -> 9 bad hits (a kicker hole, rubber posts and corners). Play (180 single balls): 15 changed, all on Monster Bash; 11 of them over 1 % of the ball's speed, 4 % at most; none on Gorgar or Jive Time. Load time 0.02-0.23 s | keep, at load only |
| 5 | Rubber rings as 8 tubes and 8 joints | none | - | replace by one true ring (user 12-23; built 12-16) |
| 6 | Grip split into spots round a hole's rim (rim_cells) | a ball seated in a hole | bench: 0 hits changed. A ball settling in two kicker holes: same rest, settling within 18 ms. Not tested: a ball sitting ON a hole's edge all round, the case it was made for TESTED 12-23 (holes r 10 and 5 mm, 14 shots: sit, spin, push; also at 10 us steps): stays or rolls out the same in all 14; the spin differs by about 1 rad/s of 40. What the split buys is fewer solver failures (halvings 1561 -> 385), and the core has no solver | drop: one grip per round edge |
| 7 | Rolling resistance in a hit | a rolling ball slows | under 0.1 deg in every hit | keep for rolling; leave out of a hit's short steps if rolling proves it can |
| 8 | Twist (spin about the push direction) | a spinning ball slows | NOT TESTED: the [Contact] twist key does not reach this contact law | needs its own switch |
| 9 | Entry, exit and touch step cuts | energy exact at the first and last touch | about 5,300 cuts in 8,400 hits | revisit with the last energy gains |
| 10 | A stiffer law for thin rubber (layer), two kinds of damping, contact radius held for a hit | the rebound | not looked at | look next |

## 3. The prototype itself
Throwaway: over 3,000 marked lines, several hundred from tries that are no longer used (kept ball, squash-only steps, plain steps). None of it is copied into the core: the core is written clean.

## 4. Decisions
1. Dents lowering each other (soft_sink): LEFT OUT of the core (user 2026-12-23). Condition: once the core holds a ball in a kicker cup, check that it settles properly without it; if not,
   the rule is looked at again. Checked in today's engine 2026-12-23 (Gorgar's physical cup, 3 drops): same resting place with and without it, settling 16 ms sooner to 33 ms later, no
   failures. To repeat in the core.
2. Each face counts only its own side of a pressed crease (soft_cut): KEPT (user 2026-12-23).
3. Contacts that merge or split: the SIMPLER RULE (user 2026-12-23): one contact carries its grip on, any other lets go or starts fresh; nothing is shared out. Moving onto the next face keeps
   the grip. Same condition as 1: checked with a ball settling in a kicker cup.
4. Curves recognised in drawn meshes (mesh_curves): KEPT, at load only (user 2026-12-23).
5. Rubber rings: one true ring, never straight pieces (user 2026-12-23).
6. Grip split into spots round a hole's edge (rim_cells): LEFT OUT (user 2026-12-23): a round edge is one contact, one push, one grip. To repeat in the core: the 14 seated-ball shots
   (runs/2026-12-23-lead43/play/drive_rim.txt), and whether the ball rocks as long as in 10 us steps (today's engine stops it much too soon).
