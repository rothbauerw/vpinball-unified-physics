# The magnets' pull in the energy reach: the largest pull over the ball's reach (lead 26, 2026-12-08; agreed with the user 2026-12-08: 3a as one read, 3d added)

Origin: to-do 1.41 (user 12-08: fix it, no faults). Facts: runs/2026-12-08-tt4/reach41.md. ModelStandards 8 applies (magnets: state results for the case measured).

## 1. The problem (measured)
- The energy reach bounds each ball's travel over a 1 ms cycle; a ball that moves past it trips the net ('Energy reach re-look'). With a magnet on, every logged
  re-look that is not superseded or rounding is one case: a ball on an iron-core magnet's axis falling toward its face.
  Turn table test 4 drive, B0 just placed: 0.1089 mm moved against a bound of 0.1075 (+1.2 %); with two balls 0.2265 vs 0.2168 (+4.5 %); played by hand
  (11-23 build) 1.98 vs 1.92 (+3 %). No logged case with an air-core magnet or from the ball-to-ball pull.

## 2. The cause (read in code)
- The bound's acceleration takes the magnets' pull at the ball's centre now (contactsystem.cpp ReachAccFrom 436-444, TravelBound 107): magReach.
- On the axis the pull grows as the ball nears the face: 191.6 m/s2 at a 0.535 mm gap, 196.6 at 0.487 mm (about 104 m/s2 per mm, measured, same current).
  Over 0.11 mm of travel that is +6 %, enough for both excesses.
- Not causes: the current is held for the whole cycle (PullField uses the current Magnets::Step set before the cycle), so no rise within it; saturation is
  inside each force law at that current.
- Also read: the bound reads the bilinear force table while the step uses minus the gradient of the Hermite energy fit (equal at the nodes only), and adds the
  magnets' pull and the held ball-to-ball part as vectors (they can cancel in the magnitude).

## 3. Design (proposal)
- 3a. A ball's magnet term in the bound is the largest |pull| of the step's own law (minus the Hermite energy's gradient, at the held current) over the box its
  reach covers, not the value at its centre. One read (user 2026-12-08, after the monotone check runs/2026-12-08-tt4/monocheck.md): at load, each cell's
  largest |force| of the step's law per current level (a strict upper bound from the Hermite energy's coefficients), then an envelope table: each entry the
  largest over that cell and every cell farther from the axis and the face. At play, one read at the reach box's corner nearest the axis and the face, levels
  mixed with |weights|. Safe whatever the field's shape; equal to the pull itself where it is strongest toward the axis and the face.
- 3d. The rim rule made continuous and conservative (user 2026-12-08; runs/2026-12-08-tt4/row.md, rim1.md): the per-row walk switched on and off between
  neighbouring rows (+10-13 % moving away from the face at 0.45 -> 0.50 mm). Every row's down correction is d(x, h) = min(raw, chord) - raw in the band;
  it enters the ENERGY as dU(x, h) = integral from h to the table's top of d(x, h') dh', so the down AND side forces come from one energy (the side gains
  -d(dU)/dx); the least-squares fit then has no circulation to absorb (rim1: down-only correction raised it 0.02 -> 0.33 % and the step's wobble to 2 %).
- 3b. Reach and pull settle together: reach from the pull, the pull over that reach, again, until the reach stops growing (it only grows, and the pull near the
  face is finite). 2 rounds in the cases measured (section 4).
- 3c. Each magnet's term and the held ball-to-ball part are added as magnitudes, not vectors.
- Scope: iron-core cells model, the case that fails. The air-core and circuit models and the ball-to-ball pull keep today's term, with their limit written
  here and proposed for the to-do (no logged case; a bound needs a derivation first).
- Setting: [Magnets] reach_max_pull = 1 (default 1 while tested; 0 = today's term, bit for bit).

## 4. Paper checks (numbers from reach41.md; the measured 104 m/s2 per mm taken as linear between the two points)
- Case A (6 balls): |v| 6.8 mm/s, pull 191.6 at a 0.535 mm gap. Round 1: reach 0.1075 mm; the nearest point of the box is 0.428 mm from the face: pull 202.8,
  a = 212.6, reach 0.1131 mm. Round 2: pull 203.2, reach 0.1133 mm. Moved 0.1089: bounded, 4 % to spare.
- Case B (2 balls): |v| 113.6 mm/s, pull 196.6 at 0.487 mm. Round 1: reach 0.2168, pull at 0.270 mm 219.2, a 229.0, reach 0.2281. Round 2: 0.2287 mm.
  Moved 0.2265: bounded, 1 % to spare (the cells' true maximum is above the linear guess nearer the face, so the margin grows).
- A ball 10 mm from the axis, magnet off, or no magnet: the box's largest pull is the same order as today's; nothing changes there.

## 5. What it breaks (rule 7)
- A larger bound draws more items into reach near a magnet: a little more culling work there; nothing elsewhere.
- Cost: about 15 cell reads per ball per energised cells magnet in reach, 1-2 rounds; the load-time table per cell and level (memory: one value per cell).
- Air core, circuit model, ball-to-ball pull: today's term stays (no case; written limit).

## 6. Gate
- Turn table test 4 drive and the two-ball offset-0 drive: no 'Energy reach re-look'.
- The bound against the step's own pull: at every cell node and between nodes on a sweep along the axis and across the core rim, the per-cell maximum is
  never below the law's value (offline, the engine's own magnet code).
- Stress v2 (magnet lines) and Gorgar multiball: no new WARN, halving or energy step; cost of the bound (ns per ball).
