# BAND DESIGN - rubber bands and slings (to-do bands and slings)

The one place for the band model (ModelStandards 1d). Part A: today's model as it is. Part B: the complete design, reviewed with the
user section by section before any code. Requirements: Requirements.txt section A. Run folders keep test data only.

Contents
- Part A. Today's model (band_round 0, branch head 0d7d26faa): 1 picture, 2 state, 3 laws, 4 logic chart, 5 code map, 6 solver
  interface, 7 special cases, 8 evidence.
- Part B. The complete design: not written yet. Starting rules from the user (2026-12-03): no piecewise fixes; a simplified tube, not a
  point or a line; what matters is rebound, exit speed and spin. Earlier round-band work (runs/2026-12-02-band-round/) is input, not design.

---------------------------------------------------------------------------------------------------------------------------------------

# Part A. Today's model (band_round 0)

From the map sub-session's reading (2026-12-03, runs/2026-12-03-band-map/brief_map.md); the lead spot-checked Span::Set (cordfixed.h:61-70),
SideLen (73-86) and the notch tangents (contactsurfacehost.cpp:2488-2497) against the code. READ = read in the code at file:line;
MEASURED = from runs on disk; INFERRED = not checked. Files are in src/physics unless given.

## A1. Physical picture - REVIEWED with the user 2026-12-03 ("picture is right")

```mermaid
flowchart LR
  subgraph Plane["band plane z = zc (fixed height, mean of centreline z)"]
    PA((post A circle<br/>r = centreline r + rcDelta)) -- "span j: straight A->B on outer tangents, own l0, k = EA/l0" --- PB((post B circle))
    PB -- span j+1 --- PC((post C))
    PC -- span j+2 --- PA
    ST((stop post<br/>band_stops)) -. "Obstacle on one span: squash law, may bend span at rest" .- PA
    PL[["plate face segment x0..x1 on its span<br/>1 dof phi, spring+preload, coil drive, hard rest + coil stops"]] -. "edges lift runs (Edge), pushes along +-yh" .- PB
    SW{{switch blades<br/>sense cord depth only}} -.- PC
  end
  BALL((ball R)) -- "wrap: tangents + arc of circle radius Rr in plane (SideLen)" --> PA
  BALL -- "ring Item (PostShape) when touching a post or stop" --> PB
  BALL -- "ring Item (PlateTube) on the plate face" --> PL
```

Modelled (READ):
- Cord (cordfixed.h:3-9): massless, no nodes. Each span's length L is a closed form of the ball positions (tangents and an arc round each
  ball, in the band plane); V is one function of them. Spans are independent (own l0, k); nothing shared round a post: no tension transfer
  or slip between spans (253-264, 1919-2023).
- Span ends: fixed notch points, the outer common-tangent points on the post circles (contactsurfacehost.cpp:2488-2497).
- Rest stretch: one for the loop (ring size vs loop of tangents plus arcs), every span gets it (contactsurfacehost.cpp:2509-2521; Span::Set 61-70).
- Stops (band_stops): an Obstacle with a squash law on the cord (34-52), a ring circle for the ball (contactsurfacehost.cpp:2566-2570); a
  stop on the straight line bends the span at rest (2597-2606).
- Plate: one rigid body (plate + plunger), unknown phi; spring and preload stored (PlateV 1427-1432); coil a drive (CoilModel::Over
  1447-1458); rest seat and coil stop hard, pinning (608-664); face pushes the cord through Limit() (1470-1475); edges are Obstacles
  (contactsurfacehost.cpp:2644-2651).
- Switches: read the cord's displacement at the blade (SwitchPush 1199-1232), no force; the sling fires at a dent of swGapM by a ball on
  the plate span (CycleBegin 1234-1255).
- Ball on a post, stop or plate: the group's own Item with the ring's law, the ring's code (970-1039, 2124-2171).

Simplifications (READ):
- Fixed height: the cord never leaves z = zc (contactsurfacehost.cpp:2461-2465); off the plane only the sphere/plane cut changes Rr (1554-1557).
- Posts are notch points for the cord; a post's arc only enters the rest stretch (contactsurfacehost.cpp:2500-2508).
- The cord is a plane curve; a run's bend radius is rounded by the bending length w = sqrt(EI/T0) (179-180, 1497).
- No cord mass, no wave, no slip along a post. At most kMaxEdges = 4 Obstacle edges per ball run (115, 1652); at most 8 balls in a cord
  island (cordband.h kMaxBalls). Rest seat has no compliance (RestStop returns 0, 1435-1439).
- The ball's own squash on the cord is not in series with the wrap: Out::sq is set to 0 and never used (1530, 1598).

## A2. State - REVIEWED with the user 2026-12-03 (snapshot line corrected)

| Holder | Field | Meaning | Set / changed by (READ) | In SaveState? |
|---|---|---|---|---|
| Touch (ball i x span j) | on | touching at step end | AfterStep 888; Label 200 | yes (KeepVector(&tch), 113) |
| | nh | side the ball came from | Label 198; AfterStep 879-884 (past an end) | yes |
| | top | came down onto the cord | Label 199 | yes |
| | d0 | zero depth (found-inside) | Label 201-206 (FirstSight, Join, BeginGroupCycle, RemapBalls, AfterStep) | yes |
| | xiT, xiB, kT, kB | grip springs along / round the cord, stiffness | Accept 817-820 | yes |
| CordState | phi, omega, iCoil | plate angle, rate, coil current | Accept 757-769; PinOnStop 650-653; SetupPlate 170-171 | yes (KeepState, 112) |
| | pinned, atRest | plate on a stop, which | PinOnStop, FreedByStep, Accept 754-755, AfterStep 851-866 | yes |
| | plateRest, plateIdle | plate-alone rest watch | PlateRestStep 1190-1197; contactsystem.cpp:2800-2801 | yes |
| Part | keep[] (post / plate Items per ball x shape) | kept between cycles | AfterStep 828-838; RestorePostItems 1041-1053 | NO |
| | lastC, lastR | ball positions at last step end | AfterStep 839-843; AttachGroup, RemapBalls, BeginGroupCycle | no |
| | driver, tNow, fireAtS | coil pulse timer | Accept 771-772; AfterStep 846-850; CordBegin (contactsurfacehost.cpp:2717-2730); CycleBegin | no |
| | books, scratch (farS, startReady, startV/T, st[], V0S, dLS, TdS, TmS, gv, plate g*) | per step | BeginStep, StepFacts, Eval, AfterStep | no (gAlpha carried as a guess, Accept 748 / 279) |
| | span geometry, circles, pl, geo, stopBodies | load | CordEnsure (contactsurfacehost.cpp:2446-2685); FixedCordValues reload (1405-1415) | no |
| CordBand | attached, slots, heldJ, heldCycles, onCord, hits | contact-system bookkeeping | contactsystem.cpp:2453-2478, 3447-3452, 3656-3735 | no |

- SaveState/RestoreState copy only registered records (groupstep.h:1060-1069), used by the energy step's net (8218-8229).
- The cord is not in the engine's snapshot (comment at cordfixed.h:97). The snapshot self-test skips every band step: code1/run_r0snap
  log, "5 steps compared, 1 different (balls, contacts, memory), 907 skipped (band)" (MEASURED). So band steps are not checked at all;
  the one difference was in a step the test did compare (t 6114), cause not traced.

## A3. Laws - REVIEWED with the user 2026-12-03

Gorgar Rubber1 values (MEASURED, runs/2026-12-02-band-round/code1c/run_r0/vpinball.log): cord 6.477 mm, zc 16.73 mm, E 2 MPa, EA 65.9 N,
tan_delta 0.3, loop 295.0 mm, stretch 34.19 %, T0 22.53 N, ring 2.5 in, plate edges 57.0-67.3 mm of 113.6 mm, rest -6.48 deg, 28 V.

| Term | Formula (READ) | Parameters, source | Drives (INFERRED) |
|---|---|---|---|
| Stretch | V = 1/2 k (L - l0)^2 for L > l0 (Es 2055-2059); T = k max(L - l0, 0) (1929, 1993); k = EA/l0, l0 = len/(1 + stretch) (61-70); EA = E pi rc^2 (contactsurfacehost.cpp:2458) | e_mpa (2 MPa white, PartData 166); rc from band_section_mm or thickness; band_ring_in (2.5 in; PartData 165 measures 22.56 N) or automatic 35-60 N (CordRing 2690-2715, range ASSUMED) | rebound, exit speed |
| Length, one ball | SideLen s = sqrt(bx^2 + dy^2 - Rr^2), beta = atan2(Rr, s) - atan2(dy, bx), val = s + Rr beta (73-86); Rr = Rc from the side, or sqrt(Rc^2 - dz^2) when sph (1555-1557); cen = signed y (side) or sqrt(y^2 + over^2 + w^2) - e1 (top) (1562-1586); D = Rr - cen, Deff = D - d0 | geometry | force direction: lift, spin lever |
| Length, several balls one side | lower hull of circles; shadowed balls no force; notch inside a circle by Radial (Chain 1688-1838) | chain = true hard-coded (120) | multi-ball |
| Bodies on a run | massless series springs: lift x where T(x/r1 + x/r2) = law.F(gr - x) (Share 2025-2054); lift length (Lift 1913-1917); squash V added (1972-1990) | LawOf reff = rc/sqrt2, kH, hL = 2rc, cL (contactsurfacehost.cpp:2523-2530, 2594, 2643, 2649); NO damping | plate hits, stops |
| Plate push | yl = originN + a/cos t + h tan t + rc/cos t, t = phi + rest (Limit 1470-1475); BaseY (1478-1507); edges in Solve (1936-1949) | SlingPlace (contactsurfacehost.cpp:1073-1250); sling_gap_mm 4.7625 | sling kick |
| Grip along / round the cord | elastic-plastic chord (Chord 2064-2085); kT = EA(1/l0a + 1/l0b), kB = kT/6 twistScale (337-338); limit mu T Gfree (472-473, 350); xi rescaled when k rises (347-348) | mu 0.8 (user 2026-10-30); band_twist_scale 1 (kT/6 calculated); grip_in_step true | spin, exit angle, grip climb |
| Patch shear in series | kP = Mindlin Kt at N = T Gfree (289-313); k kP/(k + kP) (339-344) | patchShear true hard-coded; sideways_stiffness 0.1 (TUNED to a ring rebound) | spin, grip |
| Twist and patch damper | tr = fc + tanD sqrt(k mt) S/h, clamped +-f; loss fD S (501-519) | band_twist_loss 1; tan_delta 0.3 | spin loss |
| Stretch dashpot | eta = EA tanD/(2 pi refHz); Td = eta dLf/(h l0) along the closed path (433-449); Rubber1 eta ~ 0.157 N s | tan_delta; band_ref_hz 20 (ASSUMED) | rebound loss |
| Hunt-Crossley on stretch | feS = Tm max(-Ld, 0); c = 1.5 alpha feS (groupstep.h:1532-1540); fS = max(c dD/h, -feS), push-only (450-469) | band_stretch_alpha_s_per_m 0.09 (TUNED to ~0.8 at 3 m/s) | rebound vs speed |
| Rolling resistance on the cord | none (ring Items have one) | - | - |
| Plate spring and coil | PlateV (1427-1432); coil CoilModel::Over (1447-1458); pivot damping (590); rest seat hard; inertia (1422-1426) | [Slings] keys | sling kick |
| Post / stop ring contact (PostShape) | torus probe delta = R + rc - dist; reff (990-991); TakeLaw (groupstep.h:5038-5076): Hertz + thin layer (Item::F 1233-1249), shear, DampC, tanDelta; normalLoss off for a band (contacthost.cpp:215) | ringRp (e_mpa, alpha 0.18 not measured, betaLayer 0.33 unchecked, mu, sideways_stiffness, tan_delta) | rebound on posts, spin |
| Plate tube contact (PlateTube) | segment probe, reff = sqrt(R1 R), carried by phi (2124-2145), ring law | as above | plate hits |

## A4. Logic chart (one cycle, one group step) - REVIEWED with the user 2026-12-03

```mermaid
flowchart TD
  A[Cycle start] --> Q["BandQuery (contactsystem.cpp:1566), up to 16 passes"]
  Q --> Q1{"cull: no held ball and box out of every travel?"}
  Q1 -- yes --> Qskip[skip band]
  Q1 -- no --> Q2["QueryGap(c,R,dNow,push,PlateMoveM) <= reachS ? (1628)"]
  Q2 -- "held, no reach, pass 0" --> REL["BandRelease 'clear'"]
  Q2 -- "not held, reaches, no band" --> ENG["BandEngage -> EngageBand"]
  Q2 -- "reaches, has another band" --> TWO[held by both: bandsMore]
  ENG & TWO & REL --> LNK[BandLinks + ReachLinks, repeat until no change]
  LNK --> ISL{island has a cord?}
  ISL -- no --> ALONE["BandAdvance: StepCordAlone -> CordAlone: quiet? return : AdvanceAlone(plate)"]
  ISL -- yes --> CI["CordIsland (2569): balls (max 8), shapes"]
  CI --> CF["CordFollow: AttachGroup | RemapBalls ; BeginGroupCycle -> FirstSight (Label)"]
  CF --> AP["AddPart(cord); AddPostShapes; CordBegin (driver, switches CycleBegin)"]
  AP --> CFG[g.Configure] --> RPI["RestorePostItems; found[] -> FoundInside WARN"]
  RPI --> SO["StepsOver (groupstep.h:2047): while done < dt"]
  SO --> CS["ChooseStep: StepFacts (100 stiffness, 102 approach, 103/104 plate, 105 coil)"]
  CS --> ST["Step(h) (3150)"]
  ST --> SV["Solve(h) -> BeginAttempt: BeginStep (farS span: V0 = restV, else BeginSpan)"]
  SV --> NW["Newton rounds: Eval (far span skipped; Length o1/om, Chain, Solve V1/Vm, Gonzalez close, dashpot, HC, grip, Jacobian; plate row)"]
  NW --> GIS{grip_in_step?}
  GIS -- no --> UG[UpdateGrip between rounds] --> NW
  GIS -- yes --> CV{converged?}
  CV -- no --> HV["h *= 0.5, halvings++; h < hMin -> EnergyStep"]
  HV --> SV
  CV -- yes --> FR{"FreedByStep?"}
  FR -- yes --> SV
  FR -- no --> TP{touch / stop / spring go-back?}
  TP -- yes --> SV
  TP -- no --> SE{"StopExcess > 0?"}
  SE -- yes --> PIN{"PinOnStop?"}
  PIN -- pinned --> SV
  PIN -- no --> SRCH["stop search -> Accept(hBelow, onStop)"]
  SE -- no --> ACC["Accept(h): books, grip keep, plate; balls move"]
  SRCH --> ACC
  ACC --> AS["AfterStep: keep post items; lastC; fire timer; coil-stop release; farS; relabel"]
  AS --> SO
  SO -- "cycle done" --> END["hits; energySteps WARN; heldJ; fail 20 cycles -> CordSolveFailed (release all)"]
  END --> FIN["CordFinish: Hit/BandHit events, switches, sling primitive"]
```

## A5. Code map - REVIEWED with the user 2026-12-03

| Function (file:line) | Reads | Writes | Called by |
|---|---|---|---|
| DetectBand (contactsurfacehost.cpp:827) | centreline, band_posts, band_curve_radius_mm, band_min_span_mm | m_bandPosts, m_bandSpans | constructor (753) |
| SlingAttach / SlingPlace (1040 / 1073) | plate mesh, sling_gap_mm | plate pose, geometry, slingSpan, switch spans | load / Reload |
| BandSwitchesAttach / SwitchPlace (1253 / 1270) | blade primitives | m_switches | load |
| FixedCordValues (1405) | mu, tan_delta, band_ref_hz, alpha, twist keys | Part values, patch law | CordEnsure, Reload (1450-1454) |
| CordEnsure (2446) / CordRing (2690) | posts, settings, stops, plate, switches | circles, spans, obstacles, pl, geo; SetupRest | BandEngage, BandAdvance, BandQuery |
| BandWants / Engage / Release / ReleaseAll (2375 / 2380 / 2396 / 2428) | ball owner | engagement | BandQuery, CordSolveFailed |
| CordBegin / CordFinish / CordSolveFailed (2717 / 2732 / 2796) | driver, switches, hits | events, release | CordIsland, CordAlone |
| BandQueryGap / BandHeld / BandQuery / BandLinks (contactsystem.cpp:1545 / 1552 / 1566 / 1670) | QueryGap, SpanPush, PlateMoveM | membership, links | cycle grouping |
| CordFollow (2453) / CordIsland (2569) / CordAlone (3769) | island | group, WARNs, hits | island loop 4354, StepCordAlone 4702 |
| Part::Label / FirstSight / Join (cordfixed.h:192 / 212 / 219) | ball c, v | Touch nh, top, on, d0; found | AfterStep, BeginGroupCycle, RemapBalls, AttachGroup |
| Energy (247) | tch, phi, omega | - | books, heldJ |
| BeginStep / BeginSpan (267 / 314) | b, tch, startV/T | b0, V0S, grip state, guess | BeginAttempt (groupstep.h:8496) |
| SetPatchLaw / PatchKt (289 / 298) | ringRp | patchLaw | FixedCordValues, BeginSpan, BallForceNow |
| Eval (371) | x, st, tch, phi | F, M, Res, J, scratch | group Eval (groupstep.h:7893) |
| StopExcess / StopsNow / CrossingStops / PinOnStop / FreedByStep (609 / 622 / 639 / 645 / 657) | phi, omega | pinned, atRest, gPinJ | Step 3190-3315 |
| UpdateGrip (668) / StepFacts (683) / Accept (735) / AfterStep (824) | as A4 | as A4 | group |
| AttachGroup / RemapBalls / BeginGroupCycle (911 / 925 / 952) | balls | tch, keep, lastC/R | CordFollow |
| PostShape::Probe / PathReach (975 / 995); AddPostShapes / RestorePostItems (1018 / 1041) | circles, keep | Hits, items | group, CordIsland |
| OnCord / ClosingOnCord / CordGap (1054 / 1062 / 1079); QueryGap / SpanPush / PlateMoveM (1108 / 1146 / 1163) | tch, lastC, spans | - | CordBand, BandQuery, wake test |
| PlateQuiet / PlateAtRest / PlateRestStep (1178 / 1180 / 1190); SwitchPush / CycleBegin (1199 / 1234) | driver, phi, lastC | plateIdle, swClosed | CordAlone, CordFinish |
| Draw* (1260-1363); SetupRest / SetNShapes (1365 / 1384) | lastC, spans | drawS, restV | renderer, CordEnsure |
| Plate helpers (1410-1507) | sling | - | Eval, StepFacts, QueryGap |
| Length (1535) / Chain (1688) / Solve, Share, Lift, Es (1919 / 2025 / 1913 / 2055) | span, Touch, balls | Out, V, L, T, grads | everywhere |
| BallForceNow (1864); Chord / ChordDf (2064 / 2087); PlateTube (2128 / 2150) | tch, balls, phi | F, Hit | touch prediction, Eval, group |

## A6. Solver interface (READ) - REVIEWED with the user 2026-12-03
- Unknowns: the group's ball moves and spins (6 per ball); the band adds one, the plate's dphi (NumDof 231; CoordInfo invM = 1/I, kArm 0.05).
- Residual on ball i (Eval 371-563): -gv[i] (mid-step V gradient); -dc close, close = (V1 - V0 - mid)/dn, zero when |missV| <= roundV
  (416, 426-432, 444); -Gd Td (dashpot); -gDd fS (Hunt-Crossley); grip -t fT - up(upB fB), torque Rn x Fs (520-522).
- Plate row: Res = MeanInertia.Row - h Fl, Fl = -Vp + tauD - bd omega + tauC - dT/dphi + tauCord (591-597).
- Jacobian added (528-561, 603): string 0.5 h kg (I - t t^T), kg = Tm(1/aw + 1/bw); stretch 0.5 h k G_i G_k^T; HC cD gD gD^T; grip limit
  slope; plate diagonal. NOT in J: the grip springs' own stiffness, the dashpot slope, the twist damper slope, ball-plate cross terms.
- Step facts (683-734): 100 stiffness omega = sqrt(kTens/m), kTens = k|G|^2 + T(1/aw + 1/bw) + sum T/a1; 102 approach; 103 plate;
  104 field; 105 coil time constant.
- Stops: bit 0 coil stop, bit 1 rest (609-619); AssumedStopK (620-638); PinOnStop inelastic (645-655).
- Energy closure: Gonzalez discrete gradient over the whole span (plate included) up to roundV; dashpot and HC on closed paths (only remove);
  grip chord of the elastic-plastic Psi.
- Books (Accept 735-823): lossJ, driveJ = coil work, bk* diagnostics; cord energy rise per cycle (contactsystem.cpp:3436-3445); energy
  steps WARNed (3667-3673).

## A7. Special cases (READ; nearly all from a98373e33, 2026-11-01; dPhys / found-inside 2fcfe752f, 2026-11-15) - REVIEWED with the user 2026-12-03

| Case | file:line | What | Why (comment) |
|---|---|---|---|
| top label | 199 | top = dz > 0 and downward speed > sideways | came down onto the cord |
| side wall | 1554-1557 | side ball above the plane: Rr = Rc | tension never lifts the ball |
| dPhys | 205-207 | side above plane: d0 >= in-plane sphere gap | circle in plane smaller than Rc |
| d0 found inside | 206-207, 215-216 | d0 = max(dPhys, D, 0); depth > 1e-6 logged | nothing stored without work |
| top rounding | 1562-1567 | cen = sqrt(y^2 + over^2 + w^2) - e1 | line rounded by bending length |
| over the end | 1578-1584, 1593-1595, 1605 | behind a span end: distance to the notch | no jump where y changes sign |
| side flip past an end | 877-885 | nh reset behind an end | V even in y there |
| pastLine | 1585, 889-890 | counted only | diagnostic |
| shadow | 1757, 1788; J 532 | ball clear of the hull: no force | lower hull |
| Radial notch | 1715-1743 | notch inside a circle: radial point | V does not jump |
| SideLen inside the circle | 79-80 | s = 0 when D^2 < R^2 (clamp) | C1 at s = 0; the 12-03 stall trace ties a kink to it in the round law |
| floors / guards | 79, 416, 432, 457 | 1e-18, 1e-24 | - |
| edge skips | 1630, 1633, 1647, 1652 | no edge on short/odd runs, nEd >= 4 | only a straight run can be blocked |
| lift smooth min | 1655, 1663 | gr = raw ell / sqrt(raw^2 + ell^2) | run lifts only until it lies on the ball |
| Share / Solve iterations | 2028-2051 / 1968-1997 | 60 at 1e-14 / 30 at 1e-11 | - |
| roundV | 431-432 | close = 0 below eps(abs V1 + abs V0 + 2 Tm Lm) | else a force grows as the ball slows |
| far span | 354-370, 379-391 | span skipped (5 mm + R + rc + bend; 4 mm move) | cost |
| grip active / release / rescale | 478, 803 / 808-812 / 347-348 | grip needs f > 0, Deff > 0; off at end -> heat; xi scaled | Mindlin-Deresiewicz |
| plate pin / freed / coil release | 645-655 / 657-664 / 851-866 | stop rules | Stop rule 2 |
| startReady reuse | 318 | single ball only | same positions |
| twin post | contactsurfacehost.cpp:2480, 978-985 | duplicate circle never touched | loop passes a post twice |
| PostShape reff floor | 991 | max(1/R + kLong, 0.05/R) | - |
| take test | QueryGap 1108-1143 | span line as placed, posts within 1 mm | design_take.md |
| cull box / release / second band / kMaxBalls / held cycles | contactsystem.cpp:1586-1620 / 1630 / 1646-1657 / 2626 / 3713-3729 | cost; fixed point; two cords; 8 balls; 20-cycle release | GroupStepDesign 15 |
| ring stretch <= 0 | contactsurfacehost.cpp:2511-2515 | forced to 0.001, WARN | - |
| stop match / detection / switch / draw | 2576-2588 / 869, 886, 989, 1010-1018 / 1209 / 1340, 1356 | tolerances | - |
| hard-coded, no ini key | 116-120, 144-145, 2115 | grip, chain, patchShear true; kArm 0.05; T0 default 37.4 | - |

## A8. Evidence for today's path (MEASURED from CSVs on disk; Gorgar right sling Rubber1, coil off) - REVIEWED with the user 2026-12-03

runs/2026-12-02-band-round/code1/ (span 2 mid span, plate 4.76 mm behind):

| shot | out/in | lift mm | contact ms | peak N | steps | halvings / failed / energy steps |
|---|---|---|---|---|---|---|
| 1 m/s roll | 0.88 | 0.1 | 18 | 30 | 55 | 0/0/0 |
| 2 m/s roll | 0.77 | 0.8 | 12 | 101 | 122 | 0/0/0 |
| 3 m/s roll | 0.68 | 1.4 | 9 | 196 | 141 | 0/0/0 |
| 3 m/s slide | 0.66 | 0.0 | 9 | 199 | 136 | 0/0/0 |
| quarter 2 m/s | 0.84 | 4.4 | 23 | 23.7 | 74 | 0/0/0 |

- Fixed 10 us: same ratios to 0.01; snapshot test run: same results.

runs/2026-12-02-band-round/code1b, code1c (span 2 quarter point 28.4 mm from post A; span 1 head-on):

| shot | out/in | lift mm | contact ms | peak N | steps/cycle | halvings | cost us/cycle mean/max | rounds/step |
|---|---|---|---|---|---|---|---|---|
| 1 m/s roll | 0.908 | 0.4 | 26 | 9.7 | 1.7/3 | 0 | 31/74 | 5.59 |
| 3 m/s roll | 0.610 | 3.9 | 25 | 72.7 | 2.9/15 | 0 | 86/408 | 5.04 |
| 3 m/s slide | 0.758 | 0.0 | 22 | 38.1 | 2.7/3 | 0 | 89/124 | 5.31 |
| span 1 2 m/s | 0.810 | 6.0 | 23 | 23.1 | 1.8/11 | 0 | 38/191 | 5.55 |

- Per band step: 5.6-6.8 Evals, 26-38 span V evaluations. Max rise 0.0000 uJ.
- 60-ball Gorgar run (band_round 0, coil on): 0 failed, 0 energy steps, max rise 0.0153 uJ; 1 halving (Rubber16 post ring contact,
  60 rounds, vpinball.log:940); 353 releases, 266 BandHits, 1 held by both; 12 bands, rest tensions 3.1-32.4 N.
- NOT covered yet: spin out per shot (in the cord-trace w columns, not extracted); the ring Item's full law term by term; groupstep
  Settings values and the EnergyStep path; parts of contactsystem.cpp (cull box, energy reach, wake test); per-part cost (load rows mix
  parts); plate-firing hits.

---------------------------------------------------------------------------------------------------------------------------------------

# Part B. The complete design

Reviewed with the user section by section (ModelStandards 1d) before any paper check or code.

## B1. Where today's band is not a round tube - AGREED by the user 2026-12-03

A round tube: a rubber cord with a round cross-section all along its length; a ball touching it anywhere (side, top, bottom, next to a
post) is pushed straight away from the cord's centre line. Simplified: only what changes rebound, exit speed and spin (user 2026-12-03).
Kept, not a fault: the band stays at its posts' height (user 2026-12-02).

Fault 1. The band has no rule for height. It can only move sideways in its own level, so anything above or below its middle is handled
   by patches, none of which is a tube:
   - a label set at first touch, "from the side" or "came down from above" (cordfixed.h:199), with a different rule for each (1554-1586),
     so two balls in the same place can be pushed differently depending on how they arrived;
   - an invisible wall: a side ball above the band's middle is pushed only sideways (1554-1557); it was added to stop a launch on
     2026-10-29 (Requirements A, risk note), treating the symptom, not the cause;
   - for a ball from above, a stand-in shape (the slice of the ball at the band's height, 1555) that can give an unlimited push near the
     band's top; the code only floors it.
Fault 2. Posts are points. The band's ends are fixed points on the posts (cordfixed.h:9; contactsurfacehost.cpp:2488-2497); the post's
   roundness only enters the rest length. When a ball reaches a post the length formula switches branch (SideLen 79-80), a sudden change
   in stiffness. Today a ball on a post is mostly handled by the post's own ring contact; the corner stalled the round-band build
   (runs/2026-12-02-band-round/stall/).
Open question (not a fault). What a ball landing on top of a span bounces off. The band cannot move down and the span has no squash
   (Out::sq unused, 1530, 1598). A squash on every touch might overcomplicate the model (user 2026-12-03); not decided. Side hits work without
   it (12-19 % on paper) and in the round-band build it forced the bend unknown that caused the halvings and cost. One option: the ring's existing contact law for
   that case only, as posts and the plate already use it (ModelStandards 2d, reuse physics we have).
   Lead 2026-12-03: a split by direction (ring law up/down, stretch sideways) brings back the wall or the slice, so the one law checked
   is the squash in series with the stretch, round posts (runs/2026-12-03-band-tube/law1/, law1b/ reports). Paper: smooth from side to
   top and along the span into a post. On top, past 12.25 N at mid span the band slides sideways out from under the ball (it cannot sag):
   ACCEPTED by the user 2026-12-03 as the fixed-height model's way of giving; piece 2 of the paper check tests centred and 0.1 mm
   off-centre drops at 0.5 and 1 m/s for the solver.

What today does right and the design keeps (from Part A evidence): the stretch law and rest tension; the grip, twist and their losses;
energy that closes every step; several balls on one span; the plate, stops and switches; no halvings or energy steps on single hits, one
halving in the 60-ball Gorgar run.

## B2. Physical picture - AGREED by the user 2026-12-03

What is modelled. Only what changes rebound, exit speed and spin.
- The band: a closed loop of round rubber cord. Cross-section diameter is a setting, standard 1/4 in (6.35 mm) (user 2026-12-03).
  Its centre line stays at the posts' height (user 2026-12-02); sideways it is free and stretches.
- The tube: the band's surface is every point d/2 from its centre line, all the way round, on the spans and on the posts.
- Posts: round. The band wraps each post and leaves it along a tangent, so a span never ends in a point (fault 2).
- The ball: a sphere. It touches the band where its centre is R + d/2 from the band's centre line; the push is along the line from the
  nearest point of the centre line to the ball's centre, the same rule from the side, above, below or next to a post (fault 1).
- Sideways part of the push: carried by the band's stretch (spring per span, as today).
- Up/down part of the push: carried by the fixed height, i.e. by the posts. How the rubber itself gives in that direction is the open
  question in B1 (landing on top); this section does not decide it.
- Grip: the ball's surface holds the band's surface along and round the cord until it slips (as today): spin and exit angle.
- The plate: a rigid body on its pivot with a round face, spring, stops and coil (as today).

```
 Top view (one span, ball pushing in)          End view (across the span)
                                                      ball
   ( post A )~~~~~~.        .~~~~~~( post B )        .---.
                    \  __  /                         /  o  \   o = ball centre
                     \(  )/   ball                   \     /
                      '--'                            '-.-'    push along o-c
   band wraps each post, leaves on a tangent,        ( c )     c = band centre line,
   wraps the ball, stretches                          '-'      fixed height
```

What is left out, and why (each one a simplification for review):
- The band's own mass: a 295 mm loop of 6.35 mm cord is about 11 g at an ASSUMED rubber density of 1.15 g/cm3; the tension's wave
  crosses a 114 mm span in about 5 ms against a 9-30 ms contact (A8), so the shape follows the balls (CALCULATED, density not measured).
- Up/down motion of the band (jump-rope): fixed height kept (user 2026-12-02); posts and leaf switches behind long spans help hold it up
  (user 2026-12-02).
- The band sliding round a post: each span keeps its own rest length (as today); not reviewed yet.
- Flattening of the cross-section: open with B1's squash question.

## B3. Laws - AGREED by the user 2026-12-03

One energy for the band and the balls on it; every push on a ball is its slope (paper: runs/2026-12-03-band-tube/law1/, law1b/).
Values for Gorgar Rubber1 span 2 at 1/4 in cord. MEASURED = hardware data, CALCULATED = from measured values, TUNED = fitted, ASSUMED.

| Term | Law | Values, source | Drives |
|---|---|---|---|
| Stretch | each span a spring: V = 1/2 k (L - l0)^2, k = EA/l0, EA = E pi rc^2, rc = d/2 (as today) | E 2 MPa (user, white rubber); rest tension from the ring, 22.53 N (MEASURED ring, PartData); EA 63.3 N (CALCULATED) | rebound, exit speed |
| Band length L | centre line: post arcs (cord-centre radius), tangents, and at each ball an arc of radius R + rc bent in by D | geometry (law1: matches finite differences to 1e-7) | push direction |
| Squash | the ring law (Hertz + thin layer, groupstep.h Item::F) on delta = R + rc - distance from the ball's centre to the nearest point of the centre line; push along that line | reff 5.89 mm, layer = cord diameter (READ cordfixed.h 289-311, CALCULATED); layer factor 0.33 (not measured) | rebound on top and at posts; push direction |
| Band's bend D | per ball and span, no mass: where the band's forces balance, either way, up to the post's block. No side rule: design 2.4's "side kept from first touch" (D >= 0) is deleted (user 2026-12-03, law2a3: it held the band under a centred drop); the squash stops the band passing through a ball; the push includes the blocked-bend part (law1b item 5) | none | how stretch and squash share the push |
| Grip | as today: the ball's surface holds the band's surface along and round the cord until it slips; patch shear in series. Change: the normal force for the slip limit is the squash force (today T x a geometric factor) | mu 0.8 (user); round-the-cord stiffness kT/6 (CALCULATED, not measured); patch shear 0.1 (TUNED to a ring rebound) | spin, exit angle |
| Losses | stretch damper from the rubber's loss factor; the squash's own damping as the ring law on posts; twist loss as today | tan delta 0.3 (ini key tan_delta, shared with the rings; source not recorded); 20 Hz reference (ASSUMED); ring damping alpha 0.18 (not measured) | rebound loss |
| Plate | as today: rigid body on its pivot, spring, stops, coil. The ball never meets the plate, only the band: the plate stops the band giving as a post does, then the rubber squashes between ball and plate (ring law); the moving plate drives the band into the ball. Today's stand-in (PlateTube, cordfixed.h:2123, the band on the face as a tube carried by the plate) is deleted (user 2026-12-03) | [Slings] keys | sling kick |

Open, for the review or paper piece 2:
- Today's speed-dependent stretch damper (Hunt-Crossley on the stretch, 0.09 s/m, TUNED to the user's 0.8 at 3 m/s guess,
  Requirements 4): KEPT (user 2026-12-03). The lead's proposal to drop it was withdrawn: on a side hit the squash is small (0.39 mm,
  2.1 N at mid span 3 mm in, law1), so its damping cannot replace the stretch's loss. Piece 2 reports rebound at 1 and 3 m/s.
- Posts the band wraps: AGREED by the user 2026-12-03. The band is the rubber on the post: the span gives until the post stops it
  (law1b: 4.4 / 9.7 / 13.1 mm from the post at 1 / 3 / 5 mm deep), then only the squash acts, ring law. Today's separate post ring
  (PostShape, cordfixed.h:970-991) is deleted at band posts: one contact for one rubber. On the post the band's squash matches the ring:
  the same law and damping, the post ring's curvature (PostShape reff, about 4.0 mm against 5.9 mm on a straight span, CALCULATED),
  and the same grip and spin. Curvature in the law (user 2026-12-03, after law2b: a 21-28 % step where the touch crossed from the post's
  arc to the straight span, reff 4.06 against 5.94 mm): the rubber pushes back over its whole touch patch, so the along-band curvature the
  ring law takes is the band's centre-line curvature averaged over the patch's length (2a, a = sqrt(reff x squash)), at every point of the
  band, weighted by the patch's pressure (Hertz: sqrt(1 - x^2/a^2), most in the middle, none at the edge; user 2026-12-03 after law2c, where
  an even weight left a 6 % stiffness step at the patch edge). It equals today's on an arc or a straight span and changes smoothly where
  they meet. Paper checks law2c, law2d.
  Piece 2 hits a post with both and compares rebound, spin and contact time: they must match.
- Rolling resistance on the band: none (as today).
- Band on the plate face - AGREED by the user 2026-12-03: the plate is a body behind the band's run, as today's code already treats its edges and the
  stop posts (Edge + Share in Length and Solve, cordfixed.h:1615-1663, 1936-1959; law LawOf(rc/sqrt2), hL = 2 rc, contactsurfacehost.cpp:
  2594, 2643, 2649, READ). The plate takes the reaction (dVdP, as today); a firing plate moves its bodies (Limit, as today). Replaces PlateTube.
  CORRECTED by the user 2026-12-03, ONE RULE for every solid part behind the band (the band's own posts, stop posts, the plate face): the
  band gives until the part stops it; then the ball squashes the band against that part by the ring law (rubber on a post: Hertz + the thin
  layer of the cord's thickness, counted once), with the ring's curvature, damping, grip and spin. Not two squashes in a row (ball on band,
  then band on the part): that would let the cord squash to twice its thickness. Where the band is lifted off a part away from the ball,
  today's Edge/Share stays as it is. Today's stand-in rings at stop posts (contactsurfacehost.cpp:2566-2570) go, as at the band's posts.
  Paper check 2b compares a hit at each of the three against today's ring / PlateTube: rebound, spin, contact time.
  Plate corners (user 2026-12-03, after law2f: today's edge smoothing gr = raw ell/hypot faded the edge's hold to 0 as the ball neared an
  edge and the edge was then skipped under the wrap, so the band passed 1.3 mm through the face and snapped back at the edge, push 5 -> 28 N):
  the band never passes through the plate. The plate's two rounded corners (edge radius 1 mm, load log 481) are circles the band wraps like
  posts, in the same hull today's code uses for several balls (Chain); the face between them is the straight run between those circles.
  The smoothing and the skip are deleted. Where the band is stopped by a corner or the face under the ball, the one rule applies.
  Parts away from the ball (lead, from the one rule; told to the user 2026-12-04): stop posts are hull circles like posts and plate corners;
  every solid part the band can touch is in the hull, so today's Edge/Share (the run lifted off a body, LawOf(rc/sqrt2)) is not used under
  band_tube. This replaces the earlier line "Where the band is lifted off a part away from the ball, today's Edge/Share stays".
  law2g (paper): push and torque continuous across both edges (largest 0.01 mm step 0.67 %), torque the slope of the energy. Stiffness
  changes left, ACCEPTED by the user 2026-12-03 as real geometry: 70-91 % in the small along-span stiffness where the round corner meets
  the flat face (curvature step), 4-7 % where the band starts or stops being held under the ball.
  The edge law's radius rc/sqrt2 is today's value; its source is not recorded.
- On top past the limit there are two balances of the band's forces: held under the ball (one a real band cannot keep) and squeezed out
  sideways. The solve takes the squeezed-out one, where a real band ends up (user 2026-12-03, after law2a2_trace: the paper solve
  switched between them round after round, 14.1 N against 12.2 N).
- Test cases: a 3 m/s ball is not in full roll; rolling at 3 m/s is not a real case and is not used to judge the band (user 2026-12-03,
  said many times). law2a's 202 mm lift came from that case (runs/2026-12-03-band-tube/law2a/report.md) and is set aside.

## B3a. The band's shape: one path - AGREED by the user 2026-12-04 (replaces the per-part rules)

User 2026-12-04: rules per part (post block, plate block, plate corners, the kick, stop posts, several balls) are special cases, not design.
- The band's centre line in its plane is ONE taut path from its end posts' circles around a list of circles, each pressing from one side:
  posts and stop posts (fixed circles, radius = post + rc), the plate's two corners (radius edge + rc, moved by the plate angle), and each
  touching ball (its wrap circle, radius R + rc, its centre moved along the ball's normal by that ball's bend D, as B2/law1). The plate's
  face is the straight run between its two corner circles. Geometry: the tangent between two circles of signed radius and the arcs between
  tangents (law3b gapA, exact first and second slopes), nothing else.
- Energy: V = stretch(L) + the sum of the balls' squash (B3); each ball's D is found on force as B5 (all balls of a span together). A post,
  stop post or the plate stopping the band is the path touching that circle; the kick is the corner circles moving; several balls and stop
  posts on either side are more circles. No block, plate, edge or chain rule of its own.
- Replaces: SideLen's post forms, BlockD and PlateBlock as separate rules, PlateHull's wrap sets, Chain, Edge/Share under band_tube.
  Paper check of the one path before code (CLAUDE.md 4).

## B4. State - AGREED by the user 2026-12-03

What the band keeps from one slice to the next (today's list: A2):
| Kept | Who sets it | Change from today |
|---|---|---|
| Per ball touch: d0 (depth found inside at first touch, rule 8) | Label / FirstSight | kept as today |
| Per ball touch: the grip's springs along and round the cord | Accept | kept as today |
| Per ball touch: the band's signed bend D at that ball | Accept, from the inner solve | NEW. The inner solve starts from it, so the band stays in the place it was (law2a4: never changed side between slices with it). Today's Share keeps nothing (cordfixed.h:1517) |
| Plate: angle, speed, coil current | Accept | kept as today |
| Per ball touch: top/side label, side kept (nh) | - | DELETED (fault 1; side rule deleted 2026-12-03) |
| Post and plate stand-ins' items (keep[] at band posts, PlateTube) | - | DELETED (one rule) |

Snapshot: today the band is not in the engine's snapshot and the snapshot self-test skips every band step (A2). The new D joins the
part's SaveState with the rest. Band steps enter the snapshot self-test (user 2026-12-03; today 907 band steps skipped): the band's
saved state must be complete for a step redone from the save (halvings, go-back). The test is a diagnostic switch, no cost in play.

## B5. Solver interface - AGREED by the user 2026-12-03

From the paper checks (law2a2-2a4, law2b-2d, law2g) and today's code (A6; reuse/report.md):
- Unknowns of the group's Newton: each ball's move and spin, the plate's angle: as today. The band's bend at a ball is NOT an unknown:
  it is solved inside every force evaluation, on force, starting from its saved value and following the force to the balance where a
  real band ends up (law2a3, 2a4), as today's Share solves a body on a run (cordfixed.h:2025-2054).
- Forces: exact slopes of the one energy at the solved bend (push on the ball, torque on the plate); no finite differences (law2a2's
  stalls came from those).
- Slopes for Newton (Jacobian): every term with its exact slope, the bend's change with the ball's place included (law1/law1b terms).
  Today four are missing (A6: grip springs, stretch damper, twist damper, ball-plate cross terms); they are added. Lead's proposal.
- Stopping test, halvings, stop rules for the plate: the engine's own, unchanged (law2a3 copied them and settled every real case at 1 ms).
- Energy closure: today's (Gonzalez over the whole band's energy, squash included, with the rounding guard 431-432); dampers only remove.
- Step size facts: the stiffness includes the squash in series; the approach uses the tube's distance (reuse 9b).
- The bend solve's rule (from the balance agreed 2026-12-03, written for the code 2026-12-04): a balance is accepted only where the
  band's own slope V_DD > 0 (a small move is pushed back); otherwise the solve steps in the force's direction until it brackets one, then
  Newton inside the bracket. Bounds: the blocks and the cord's wall. Several balls: the same with the span's bend Hessian positive
  definite, stepping along the force where it is not.
- Squash kept in its simplest form (user 2026-12-04): point contact; the band's curve around the ball itself is NOT counted (a known
  simplification: on hard hits the real touch is a strip along the wrap, stiffer than the point law; bounded by the squash's share of the
  give, 12-19 % on side hits). Cost measured once the slopes are exact; if it breaks DevelopmentRules 5, the choice comes back to the user.
- Several balls on one span (user 2026-12-04, after the piece 2+3 plan, GAP 1): the band's shape is today's hull (Chain) over the balls'
  squashed wraps, so a ball hidden behind another gets no push, as today; all the balls' bends on a span are found together, on force,
  in one small solve started from last slice's bends (exact slopes), not one ball after another. Kept: the massless band and the bend
  found inside each force calculation (user 2026-12-04, after weighing the bend as a main-solver unknown and the band's real mass).

## B6. Special cases - AGREED by the user 2026-12-03

Today's list is A7. With B1-B5:
- Deleted (the law covers them): top label, side wall, dPhys, top rounding (fault 1); over-the-end distance, side flip past an end,
  SideLen's clamp, the Radial notch (round posts in the hull); the side rule (nh); edge skips and the lift smoothing (plate corners in the
  hull); PostShape with its twin probe and reff floor, PlateTube (one rule).
- Kept, physics or numerics: found inside (d0, rule 8, WARN); shadow (a ball behind another gets no force, lower hull); floors 1e-18 /
  1e-24 in square roots; inner-solve iteration limits; the rounding guard on the energy closure; grip active / release / rescale
  (Mindlin-Deresiewicz); plate pin / freed / coil release (stop rules); take test, cull box, second band, at most 8 balls a band.
- Kept for cost, with no physics effect: the far-span skip (a span 5 mm + R + rc away from every ball is not evaluated).
- Against the no-hacks rule, lead's proposals:
  1. The 20-cycle release (a band that fails to solve 20 cycles drops all its balls, contactsystem.cpp:3713-3729): keep only as an alarm;
     any release in a test is a fault to fix, never accepted behaviour. The held ball (a step not solved: the balls stay put for the rest
     of the cycle, GroupStepDesign 15, contactsystem.cpp:3711-3729) is the shared engine's net and stays as it is (user 2026-12-04); every
     hold in a test is a fault to fix.
  2. A ring with no stretch forced to 0.1 % (contactsurfacehost.cpp:2511-2515): delete; a slack band has zero tension until stretched,
     which the stretch law already gives (T = k max(L - l0, 0)).
- Hard-coded today (grip, several balls, patch shear always on; kArm 0.05; default tension 37.4 N = PartData's Sling-table value): stay
  as today.

## B7. Build plan - AGREED by the user 2026-12-03

One ini setting (band_tube, on by default while tested; CLAUDE.md 5); the old path deleted once the user accepts. Each piece is built,
then: one load of Gorgar (failed steps, depth warnings, stuck balls, cost), the bench hits named, the 60-ball Gorgar run (halvings,
energy steps, releases, cost per cycle), all against the baseline: today's build on the same tests, run first. Default cap per piece.
1. Round posts: the span leaves each post on its tangent (SideLen with the radii added, law1); round posts join the hull (Chain).
   A ball inside the loop: the same identity with the post on the ball's side, SideLen(bx, dt - rp, Rr - rp), the band unwrapping from
   the post (ACCEPTED by the user 2026-12-04; code slopes checked both sides, runs/2026-12-03-band-tube/piece1/report.md).
   PIECE 1 ACCEPTED by the user 2026-12-04 (piece1/test_report.md: away from posts within 0.2 % of the baseline; 10-15 mm from a post
   out/in +0.03..0.04, smooth; 0 halvings). Code: piece1/p1.patch in wt-bench-2, not committed.
   Delete: over-the-end distance, side flip past an end, SideLen's clamp, the Radial notch. Must stay: mid-span hits within 1 % of
   the baseline. Changes: hits within 15 mm of a post (no corner).
2. The ball's squash in series with the stretch (B3), the bend solved on force inside each evaluation from its saved signed value (B4,
   B5), the grip's slip limit from the squash force, step facts with the squash. Delete: the top/side label, the wall, dPhys, the slice,
   top rounding, the side rule. Bench: side hits 1 m/s rolling and 3 m/s sliding, drops on top 0.5 / 1 m/s centred and off, a ball set
   down on top (rolls off). Changes expected: rebound and lift on side hits (squash added), every top landing.
3. One rule at solid parts: the band stopped by a post, stop post or plate corner / face, then the ring law with the patch-weighted
   curvature; plate corners in the hull. Delete: PostShape at band posts and stop posts, PlateTube, the edge smoothing and skip. Bench: a
   hit on a post and on the plate face (must match the baseline's ring and PlateTube: law2b), a ball crossing each plate edge, the sling
   firing with a ball resting and with one at 1.4 m/s (hop against the 13 mm video).
   MERGED by the user 2026-12-04: pieces 2 and 3 are one piece (the squash at posts and the plate IS the one rule; piece 2 alone created
   energy where the new squash and the stand-ins acted together and at the post with no block: runs/2026-12-03-band-tube/piece2/report.md).
   Run as: the coder gets B2-B7 as the spec, writes a design-to-code plan (every item, its code place, exact slopes, no finite differences,
   no saved value but the solve's start) that the lead checks against the design before any build; checks repeat the paper's cases.
4. The four missing Jacobian slopes (B5). Must stay: every output of piece 3's bench within rounding; expected: fewer Newton rounds.
5. Special cases (B6): the 20-cycle release becomes an alarm, the slack band's 0.1 % deleted; band steps enter the snapshot self-test
   (band state complete in SaveState). Must stay: piece 4's results.

---------------------------------------------------------------------------------------------------------------------------------------

# Part C. Build design: the band as one path (2026-12-04, for review with the user section by section)

Built from B1-B6 and B3a. Where C and the older B7 build plan or piece notes differ, C wins. Code in wt-bench-2 so far (piece23/*.patch) is
a quarry, not a base.

## C1. Picture - REVIEWED with the user 2026-12-04 (2-D band, 3-D squash; gradual stiffness over the patch)

```
 Top view of one span (the band's plane, at the posts' height)

        ball (outside)                       circles the path goes round:
          .---.                                o post A, o post B   end circles (fixed)
         (  b  )                               o plate corners       inside, move with the plate angle
          '-.-'                                o stop posts          inside (or outside), fixed
  (A)~~~~~\_/~~~~~~~~~[c1]______[c2]~~~~~(B)   o balls               outside, one free number each (q)
           ^ band     plate face = straight run
                      between corner circles c1, c2
```
- The band's centre line is the shortest taut path from post A's circle to post B's, staying on the correct side of every circle.
- A ball bends the band with a wrap circle of radius R + rc lying in the band's plane (as law1/design.md 2.2). Its place across the span
  is the ball's one unknown q; it is NOT the ball's slice (that was fault 1). For a ball beside the band the circle sits about at the ball;
  for a ball on top it sits beside the ball with the band nearly straight. The contact is 3-D: the squash is R + rc minus the ball centre's
  3-D distance to the nearest point of the path (C3), so the push points along the line between centres, up or down included.
- The centre line is in one plane because its height is fixed (B2, user 2026-12-02/03); the ball, the contact, the squash and the push
  are 3-D. The tube's radius is everywhere: the path is the tube's centre line, the posts' and plate's circles carry + rc.
- A circle the path does not touch does nothing (a ball hidden behind another, a stop post the band is clear of).

## C2. State (what is kept between slices) - REVIEWED with the user 2026-12-04 (start from the last path; compute only what moved)

| Kept | Why |
|---|---|
| q per ball touch (signed) | the solve starts from it; the band stays where it was (B4) |
| d0 per touch (found inside, rule 8), the grip's springs | as today |
| plate angle, speed, coil current | as today |
| the path's active set: which circles it touches, in order | the next path starts from it and is only corrected (user 2026-12-04) |
Fixed circles (posts, stop posts, the plate corners' offsets) are built once at load. Per evaluation only the moving circles move (balls,
plate corners with the plate angle), the active set starts from the last accepted one and changes only where a circle joins or leaves.
A slice starts from the accepted path as it is (nothing recomputed). Runs and arcs between two fixed circles are worked out once (at load
or when the active set changes). Only the runs and arcs next to a moving circle are worked out at the solver's trial positions, because
those positions are what the step is finding. Everything kept is in the band's SaveState.

## C3. Laws (one energy; every force is its exact slope) - REVIEWED with the user 2026-12-04

- Length L = the sum of the straight tangents between consecutive circles + the arcs round them (law3b gapA formulas, exact slopes).
- Stretch: Es(L) = 1/2 k (L - l0)^2, T = k (L - l0), as today.
- Squash per ball: delta = R + rc - (3-D distance from the ball's centre to the nearest point of the path), the ring law (Item::F, patch-
  weighted curvature of the path at that point, cord thickness as the layer). The nearest point may be on the ball's own arc, a post's arc
  or the plate's face: that is the one rule (rubber on a post / on the plate) with no rule of its own.
- Fixed averaging width (user 2026-12-04, for cost): the path's curvature is Hertz-weighted over a FIXED half-width a0 = the patch at
  1 mm squash on a straight band, sqrt(reff_straight x 1 mm) = 2.44 mm for Gorgar's cord (CALCULATED), not a width that grows with the
  squash. reff then depends on the place along the band only, and the squash energy is the ring law's closed form (no quadrature, no fixed
  point). The stiffness still changes gradually across a join, over 2 x a0. The averaging weight has zero slope at its edge,
  (1 - t^2)^1.5 normalised (lead 2026-12-04, step 2e: the Hertz weight's square-root edge made the along-band stiffness spike to -infinity
  at a0 with a fixed width; the user asked for gradual stiffness).
- The pinch (lead 2026-12-04, from path1 item 11): a ball's wrap and a circle on the other side of the band (post, corner, stop post)
  cannot come closer than the sum of their radii: the band between them has no room left. That distance bounds the ball's q (the solve's
  bound, as the post block of law1b, which this generalises). At the bound the run between the two circles has zero length and is taken in
  gapA's closed form along the stop (f = -dr(theta + acos(sign dr))); pushing further only squashes (the one rule). A ball already over a
  post at first touch starts at that bound. The bound is taken against the other side's OUTLINE - its circles and the straight runs between
  them (the plate's face between its corners) - not circle by circle (lead 2026-12-04, step 2f: circle-by-circle gave a false double pinch
  midway between the plate corners, a kink in the bound and a Jacobian of 1e10). At the cord's wall the q solve halves its step (the ring
  law's energy is unbounded there); hold and release follow B5's bracket rule (Newton only inside the bracket, halving when it leaves it).
  The outline is solid parts only: circles and the plate's face; a run of band between two parts is not solid (lead, step 2g). The bound
  uses the EXACT outline (user 2026-12-04, option A): averaging it (step 2i) put it 0.02 mm inside the parts, the wrap overlapped them and
  the path failed. Accepted: a ball held against a rounded corner changes its along-band stiffness at the corner's tangent point (43 % of a
  small stiffness within 0.01 mm at the plate corner), with no jump in force. The curvature average (reff) uses the weight (1 - t^2)^2
  (zero slope at the edge, elementary closed forms). The patch is centred on the ball's own place along the span (its centre projected on
  the span's straight line), not on the contact point's place along the band: the contact moves at a different rate on a post arc and on
  the ball's wrap, which made the force jump 0.066 N where the wrap joins the path (step 2j). A circle joins or leaves the path at exact
  tangency (no entry tolerance; step 2j: a 1e-12 m tolerance left a 0.0002 mm window with a different force). Lead 2026-12-04.
- Lead decisions from path2's gaps (2026-12-04): na (the normal's in-plane share in the patch curvature) follows the current contact,
  nothing held (B4, GAP 5); the curvature at the nearest point takes its sign from the geometry (TubeAlongCurvature with the point's cosine:
  a run wrapped round a circle on the far side is concave to the ball), no per-part rule; end posts' arcs continue round the post (the band
  goes on to the next span); where the q Hessian is not positive, the step along the force uses the stretch's own (positive) stiffness,
  then the bounds; inputs use the table's own cord radius (Gorgar 3.2385 mm).
- V = Es(L) + sum of squash energies (+ grip springs, as today). Dampers (stretch, Hunt-Crossley, squash, twist) as B3.
- Each ball's q: where dV/dq = 0 (the band's pull meets the squash). All balls on a span together (Newton, exact Hessian). Only a balance
  where the band holds (Hessian positive) is taken; else step along the force (B5 rule).
- Push on a ball = -dV/d(ball's place) at the solved q's; torque on the plate = -dV/d(plate angle) through the corner circles. Posts take
  the rest. Energy enters only through the coil (plate) and gravity.

- ONE CONTACT STIFFNESS (user 2026-12-04, supersedes the curvature average, the fixed width, the weights and the patch centring above):
  a ball touching the band is a band hit wherever it touches, a post's wrap included (the band squashed against the post by the pinch bound
  is still rubber on a post). The squash uses the band's own contact radius everywhere, reff = sqrt(R x R1), R1 = 1/(1/R + 1/rc) (5.94 mm
  for Gorgar's cord), the ring law's closed form, no average, no window. The along-band curvature no longer enters the contact.
- Path membership of a held wrap (lead 2026-12-04, step 2l): a wrap held on a circle (post, corner, stop post) is on the path by the hold;
  a wrap held on the plate's face is off the path (the band lies flat on the face; its arc there has zero length, so the path is the same).
  Free wraps join and leave at exact tangency, no tolerance.
- ONE SQUASH PER BALL (user 2026-12-04): one band, one contact. A ball's squash is taken once, from its nearest point on the whole band
  (every span's path together), not summed span by span (that counted a ball at a post twice: each span's end arc goes round the post).
  At a post the spans' paths are the same circle, so there is no seam. A ball near a post has its wraps on both spans solved together.
  CORRECTED (user 2026-12-04): ONE SQUASH PER PLACE the ball touches the band (a ball in the Band table's groove between two spans 13.5 mm
  apart, baseline run I, touches it in two). Lead, for the code: a place = a local minimum of the ball's distance along the band's closed
  centre line (every span's runs and wraps, each post's actual wrap once, no arc continued round a post); a piece's nearest point counts
  only inside its window (a clamped end is not a minimum); at a joint the neighbours' distances and first slopes agree.

## C4. Logic chart (one force evaluation, inside the engine's step) - REVIEWED with the user 2026-12-04

```mermaid
flowchart TD
  E[Eval at trial positions: end and mid of the step] --> S{for each span with a ball near}
  S --> C[move the moving circles: balls at q, plate corners at the plate angle; fixed circles from load]
  C --> P[taut path: start from the last accepted active set; add a circle it cuts on the wrong side; drop one wrapped the wrong way; usually no change]
  P --> L[L, T, nearest points, squash per ball, exact slopes]
  L --> Q{dV/dq = 0 for every ball, band holds?}
  Q -- no --> N[Newton step on q, exact Hessian; along the force if it does not hold] --> C
  Q -- yes --> F[V, push per ball, plate torque, Jacobian rows]
  F --> G[engine: Gonzalez closure, Newton on balls and plate, halving if it fails]
  G --> A[Accept: save q per touch]
```
The start of the q solve: last slice's q moved by its exact slope times the ball's move (law3c: 3 tries on average). Callers at the accepted
positions (energy book, touch prediction, AfterStep) use the saved q with no solve (reuse.patch measured: 527 -> 58 solves per slice).

## C5. Code map - REVIEWED with the user 2026-12-04
Files (src/physics, line numbers at 0d7d26faa): bandpath.h NEW (the path, pure SI); cordfixed.h (new q solve replacing SolveBend; Solve,
Eval, BeginStep, Accept, StepFacts read BandPath; bypassed under band_tube: post forms ~73-86, Chain ~1688, height labels ~192-233 and
1554-1586, edges ~1615-1663, Share ~2025, PostShape ~970, PlateTube ~2123); contactsurfacehost.cpp (fixed circles at load: posts ~2478,
stop posts ~2560, plate corners from SlingPlace ~1073; stop rings ~2564 off); contacthost.h/.cpp (band_tube, piece 1); contactsystem.cpp
(snapshot test includes band steps; releases counted); groupstep.h unchanged. Offline test program for bandpath.h in the run folder.

| New / kept | Where | What |
|---|---|---|
| NEW BandPath | new header bandpath.h (pure SI, no VPX types; MS 2e) | circles with side; taut path; L, nearest point, exact first and second slopes (gapA) |
| NEW SolveQ | cordfixed.h, replaces SolveBend | Newton on the span's q's with BandPath; B5 rule; start from saved q |
| KEEP, rewired | cordfixed.h Solve, Eval, BeginStep, Accept, StepFacts | sum energy from BandPath; Gonzalez; save q; stiffness from the exact Hessian |
| KEEP | grip (Chord), dampers, plate (Limit, coil, stops), BandQuery, take test, cull box, events, drawing (from the path) | as today |
| KEEP (one place) | contactsurfacehost.cpp CordEnsure | builds the fixed circles at load: posts, stop posts, plate corners' offsets |
| DELETED under band_tube | SideLen post forms, Chain, BlockD, PlateBlock, PlateHull, Edges, Share, base[], PostShape, PlateTube, Label's height rules | each is now the path or the squash |
Cost: one path build + one q solve per span per evaluation; 2 evaluations per Newton round; no loops beyond the q Newton.

## C6. Solver interface - REVIEWED with the user 2026-12-04

Unknowns of the engine's Newton: each ball's move and spin, the plate angle (as today). q is internal (solved per evaluation). Jacobian
rows from the exact push slopes with q eliminated (dq/dx = -V_qq^-1 V_qx, law3 check.py item 2), and the plate row likewise. Stop test,
halvings, stops, energy check: the engine's own. Nets kept: held ball, 20-cycle release (any one in a test is a fault).

## C7. Things the review must look at (called out) - REVIEWED with the user 2026-12-04

1. Where the surface the ball touches changes curvature (a circle joins or leaves the path, the face meets a corner): real rubber changes
   gradually, over the touch patch (2-5 mm). The squash is evaluated over the patch (law2d's Hertz-weighted curvature), so the stiffness
   changes gradually there too (user 2026-12-04). law2g's 70-91 % step was a point-contact check without it; C8 step 1 must show the
   gradual change at the plate corner and at a post.
2. A ball whose circle is inside the others' hull is off the path: no force from the stretch, squash from the nearest point only. The band
   moves at a ball from its first touch (user 2026-12-04, after step 3j: holding q at its saved value kept the band still, the ball only
   squashed it, 72 N against 2.1 N): an off-path q sits where its wrap just touches the path (from the positions, nothing kept), and the
   solve takes the wrap onto the path whenever that lowers V (slope inward, or slope zero and curvature negative: on top past the limit). The pinch bound applies only while the ball's wrap is on the path (lead 2026-12-04,
   path4 gap 4). The solve's stop is never set below 1e-10 N (the float floor at a q stiffness ~3e4 N/m; engine stop 8e-9 N).
3. Plate past the band line (the kick, about 6.5 deg in) is the corner circles crossing the chord: covered by the same path; to prove on paper.
4. Cost target: today's band 38-98 us per cycle; rule 30 us. Measured so far on parts of this design: 15 us free span, 115 us at a post.

## C8. Build and test order (each step proved before the next) - REVIEWED with the user 2026-12-04; Part C agreed

1. Paper: BandPath + SolveQ offline (Python, the code's own formulas): every slope vs finite differences; the earlier cases must reproduce
   (law1 side/top, law1b post, law2b ring match, law2g plate, law3 two balls) plus the kick and a stop post either side.
2. Code BandPath as its own header with an offline test (MS 5a) against the paper; then SolveQ.
3. Wire into cordfixed.h under band_tube; delete the C5 list under band_tube; Gorgar load; baseline shots and drops; energy, halvings, cost.
4. Stress set (DR 10), snapshot test, then cost work (user 2026-12-04: model first, then cost).

# Part D. The band as one path, no ball squash (2026-12-05, for review with the user section by section)

Why (user 2026-12-05): the ball squash (12-02) forced the free bend (D, then q) behind the faults since 12-02 (B1 open question; lead log
2026-12-04). Today's committed band has no ball squash (Out::sq unused, cordfixed.h:1598). Part D = Part C's path without the squash, the
q unknown, the pinch bound or the membership rules. Requirements A unchanged (checked 2026-12-05).

## D1. Laws - DRAFT

- Path and length: as C3. L = the taut path from post A's circle to post B's round every circle it touches: end posts and stop posts
  (radius + rc), plate corners (moving with the plate angle), and each ball's circle. Straight tangents + arcs, exact slopes.
- A ball's circle: centred on the ball's centre projected on the band's plane, radius Rs = sqrt((R + rc)^2 - dz^2), dz = the ball centre's
  height above the band's centre line. That is where the ball's sphere meets the tube (B2): the band's centre line can't enter it. No
  unknown; no circle when |dz| >= R + rc.
- Side: which side of the ball the band lies on, kept per touch. It is the band's topology, not a law choice: at fixed height the band can't
  pass through the ball's circle, so the side changes only when the circle is gone (|dz| >= R + rc) or the ball is past a span's end.
- Stretch: Es = 1/2 k (L - l0)^2 per span, as today. V = sum of Es + grip springs (as today). No ball squash on a span.
- Push on a ball = -dV/d(ball centre); torque on the plate = -dV/d(angle). Along the line from the band's centre line to the ball's centre
  (B2), up or down included, through the slice's slope dRs/dz = -dz/Rs.
- Posts (ModelStandards 2d, Requirements A10): a ball pressing the band onto a post / end post / stop post is a rubber on a post and uses
  the ring's solve (the shared contact law). Where the span law hands over to the post's: D2 (open).
- Deleted against today's band: the top label (cordfixed.h:199), the wall (Rr = Rc above the plane, :1556-1557), the bending-length
  rounding of the line (:1562-1567), the point posts and their stand-ins (PostShape, PlateTube), the plate-edge fade and skips (:1630-1663).

Open (paper first, before D2):
1. Landing on top. With no squash and no sag a ball pressing down on the band pushes it sideways through the slice's lever: at mid-span
   a constant 4 T (R + rc) / Ls = 13.2 N from first touch (CALCULATED, runs/2026-12-05-band-tied/norigid.py; the 12.25 N slide-out the
   user accepted 2026-12-03, now from the start). Energy is continuous but the force steps at touch: a ball resting there sits on a fold
   (ModelStandards 6, trap: no root for an implicit step). Today's rounding avoids the step but is not derived from the bending law
   (INFERRED: bending only stiffens the band; the lever stays). To check: drops centred and 0.1 mm off, the solver at the step.
   PAPER 2026-12-05 (runs/2026-12-05-band-tied/d1check.py, d1_case1.txt; mid-span, no dampers or grip, FD slopes): drops at 0.5 and
   1 m/s, centred and 0.1 mm off: peak push 13.0-13.5 N; the band slides out and the ball leaves sideways and up (1 m/s in: 0.95 m/s
   sideways, 0.22 up). Engine-like step (Gonzalez, Newton) at 1000/250/100 us: 0 halvings, 3.6-4.5 Newton rounds per step at 1 ms,
   energy rise under 1e-8 uJ, matches 1 us. No rest on top exists: at y = 0 the kept side already pushes the ball sideways, so no fold.
2. A ball rising over the band while the band is deflected. As |dz| -> R + rc the circle shrinks with the band still pushed aside, so the
   lever dz / Rs grows without bound and the stored stretch goes into the ball upward (about 10 mJ, a 13 mm hop, for 5 mm of deflection
   at mid-span; CALCULATED by hand, to check). Physical for a rigid band at fixed height (Requirements A3 allows lift through the stretch),
   but a steep field for the step (ModelStandards 3d). To check: the hop against the sling video (about 13 mm) and the step.
   PAPER 2026-12-05 (d1_case2.txt): the hand estimate was WRONG. A ball rising through the band's plane with the band 5 / 10 mm aside
   leaves SIDEWAYS (0.48 / 0.99 m/s) and gains only about 1 mm of height (top 5.65 mm against 4.6 mm free flight at 0.3 m/s up): it
   moves off sideways before its circle shrinks, so the lever never grows. Peak push 4.1 / 8.5 N, 0 halvings, energy rise under 1e-8 uJ.
   Not the sling hop's cause (a ball on the playfield sits 3.5 mm below the band's line, so the lever presses it down).
   Not yet checked (D2 onward): posts, plate, two balls, dampers and grip, slopes exact against FD.

## D2. Posts, stop posts and the plate - DRAFT

- Today (READ, cordfixed.h:970-1035, 2124): each post carries a ring of cord (PostShape: a torus at the band's height, radius post +
  rc) and the plate a straight cord tube on its face (PlateTube). A ball meets them with the shared ring law (Item), the reaction on the
  post or the plate. The span law runs beside them with point posts. Kept: the ring law and these reactions (ModelStandards 2d, A10).
- New: the path goes round each post's circle (radius post + rc, B2), the plate's corner circles and the face between them, and the stop
  posts. These are SOLID: the band's centre line can't come closer to them than their circle (or the face's line).
- The pinch (REVISED 2026-12-05, the committed band's principle, user): a ball pressing the band onto a solid part. The cord stays with
  the ball, as on the open span: its centre line follows the ball's slice circle (never shrunk) into the solid, which is cut there (a
  corner where the ball's circle crosses the solid's outline; the cord bends round that corner). The ring law acts on the ball from the
  solid: depth delta = R + rc - (3-D distance from the ball's centre to the solid's circle or face line), exactly today's PostShape /
  PlateTube depth, starting from 0 where the ball's circle first touches the outline (checked: (D - rp - rc)^2 + dz^2 = (R + rc)^2).
  The band's push carries on through the touch (its directions at the ball don't change there); the ring adds to it from 0. No unknown.
  One ring contact per solid the ball presses on. (First draft, cord stopped at the solid: force jumps, see the PAPER note below.)
- The outline is the solid's real shape: post circles, and the plate's corner circles joined by the face line (Part C step 2f: not
  circle by circle). A corner circle is outline only on its outer half; the band can't wrap a corner's part that lies under the face.
- V = sum of Es + sum of ring energies (pinches) + grip springs. Push and plate torque are its slopes.
- Deleted: the point posts, the post-end clamp in SideLen (:79-80) and the over-the-end distance (:1578-1595), the plate-edge fade and
  skips (:1630-1663), Share/Lift for the plate edges and stop posts (:1509-1530, :1968-2053): the plate and stop posts are now circles
  in the path.

Open (paper first):
1. Force at the pinch's onset. Before it the path's ball circle follows the slice (moves with height); after it, the solid's tangent
   (moves with the distance to the solid). The slope of V can change there, a crease: a ball resting against the band at a post may sit
   on it (ModelStandards 6, trap: no root for an implicit step). To check: push and its slope across the onset, a ball resting there.
2. The span's end posts: where a span's path leaves the post (tangent point) and where the next span starts; a ball touching both spans
   at a post (Part C's double squash): here one ring contact per solid, so no double count. To check on paper with two spans.
   PAPER 2026-12-05 (runs/2026-12-05-band-tied/d2check.py, d2sweep.py, d2_sweep.txt; one span, round posts, plate at rest, 1 um sweeps,
   FD slopes): D2 AS DRAFTED FAILS. Where the cord first touches a solid (plate face, corner, post) the push drops by the band's whole
   push in one step: 3.9 -> 0 N on the face (x 62, 57.04, 67.29 mm), 17 -> 6.5 N against corner 1 (band 8 mm in), 11.4 N at corner 2,
   5.8 N near post A. Elsewhere smooth (largest step 0.0001 N). Cause: past the touch the ball's circle shrinks with the gap, so the band's
   length stops changing and its push vanishes, while the ring law starts from 0. A contact with no squash on the span cannot hand over to
   a contact with one at the solid without a jump. This is a force step at every plate edge and post: the halving source the user named.
   PAPER 2026-12-05, REVISED pinch (d2bcheck.py, d2bsweep.py, d2b_sweep.txt, d2dyn.py, d2_dyn.txt; same setup): no force jump anywhere.
   Across the face, both corners and near post A the push grows smoothly (largest 1 um step 0.024 N, the ring's own stiffness deep in).
   Where the ball's circle first crosses a corner circle from the side, a short stiff bump: about 0.2 N extra over 5-10 um (the crossing
   corner moves as the square root of the overlap), continuous. Shots at 1 and 3 m/s, straight and 45 deg, at the corners (57.04,
   67.29), mid-face, the bump places (46, 74.35) and the post (20 mm), reaching 6.7-12.3 mm into the band (ring 1.9-6.0 mm): 0 halvings
   at 1000 and 250 us steps, 1.8-4.7 Newton rounds per step, energy rise under 1e-7 uJ.
   Two model slips found and fixed on the way (sampled obstacle checks; asin near +-1), each first seen as a 'jump' (lead log).
   PAPER 2026-12-05, KICK (d2kick.py, d2_kick.txt): plate as a body (arms' inertia 2.77e-5 kg m^2; ASSUMED coil torque 0.25 N m, no
   spring or stops), the span's ends as gripped notches (the band lifts off a post when the plate pushes it past the line). Ball resting
   on the band or arriving at 1 m/s, coil fired, over the face (62), near and outside both corners (56, 57.5, 67, 68.5): 20 runs, 1 halving
   (68.5 mm, 1 ms step, t = 0: the ball's first touch inside one 1 ms step, plate still at rest; the engine ends a step at the touch, the
   paper doesn't: INFERRED), 2.9-8.6 Newton rounds per step, energy book under 1e-8 uJ. Ball out 0.78 m/s from rest; 1 m/s arrivals
   differ 6 % between 1 ms and 250 us steps (accuracy, to look at with the dampers in).
   Three paper-model slips on the way (lead log): ordering of the path's pieces, a corner point next to a corner's centre. Fixed.
   Not covered: dampers and grip, height (ball on the playfield only), the ring law's layer term (Hertz part only, so the 3 m/s depths
   are too deep), the plate's spring and stops, exact slopes against FD.
   PAPER 2026-12-05, LAST CASES (d2ccheck.py, d2cruns.py, d2c_sweeps.txt, d2c_shots.txt; several spans, balls and stop posts):
   - Stop post (3 mm behind mid-span) and two balls on one span: no jump (largest 4 um step 0.26 N, the corner-crossing bump), no
     missing path. 21 shots in all three cases: 0 halvings except two balls together at 3 m/s with 1 ms steps (4 halvings, 14 Newton
     rounds per step; 0 at 250 us).
   - Two spans at a post, gripped notch: a FORCE JUMP where the ball's circle covers the notch: 3.6 N (band 9 mm in), 0.9 N (6 mm).
     The notch rule moves the gripped point along the post's ray onto the ball's circle; the two spans' net pull at the notch then
     passes to the ball in one step. A rule, not a law: what the band does at a post (grip, slide, friction) is the open question in
     B2 ("each span keeps its own rest length, as today; not reviewed yet").
   - USER 2026-12-05: the band does not move on a post; the band on a post is one solid piece, no special handling. So: the band on a
     post is part of the post (a solid rubber ring, today's PostShape, ring law); a span is only the free band between posts, its ends
     fixed on the posts; a ball's circle may overlap the band on the span's own posts (that is the ring contact), and where the free
     band leaves the post under a ball it bends round the ball's edge. The notch rule is deleted.
   - PAPER RERUN (d2c_sweeps2.txt, d2c_shots2.txt): no jump anywhere. Two spans at a post: largest 4 um step 0.42 N, traced at 1 um as
     a short stiff bump (the corner-crossing kind), not a step. Stop post and two balls unchanged. 18 shots: 0 halvings except two balls
     together at 3 m/s with 1 ms steps (4; 0 at 250 us). A ball pressing onto a span's own post now pushes harder than with the notch
     rule (20.5 against 15.8 N along the span at 20 mm, band 12 mm in): the band there stays on the post.
   - The two-ball halvings: the paper's Newton stop (1e-12 m) sat below its own FD noise with large forces; at 1e-11 m, 0 halvings and
     the same exit speeds. Not the law. All D2 shots now: 0 halvings.

## D3. Losses, grip and the ring contacts - DRAFT (ring contacts kept: AGREED by the user 2026-12-05)

| Term | Law | Change from today |
|---|---|---|
| Stretch damper | Hunt-Crossley on the stretch, 0.09 s/m (TUNED, kept by the user 2026-12-03) | none |
| Ring contacts | the shared Item law (Hertz + the cord's thin layer, damping alpha 0.18 not measured, grip, spin) where a ball presses the band onto a solid: today's PostShape (posts) and PlateTube (face); the same for stop posts and the plate's corners (circles) | B3's deletion of PostShape / PlateTube is REVERSED: the band on a post is part of the post (user 2026-12-05); the face tube follows the corners' outline |
| Grip on the free span | as today: along and round the cord until it slips; slip limit from today's normal force (T x geometric factor) | none (no span squash to take it from) |
| Twist loss | as today | none |
| Plate | rigid body, spring, stops, coil (as today) | none |
Every loss only removes energy; drives: coil, gravity, nudge (ModelStandards 2h).

## D4. State - DRAFT

| Kept | Why |
|---|---|
| per ball touch: d0 (found inside, rule 8), the grip's springs | as today |
| per ball touch: the band's side of the ball | the band can't pass through a ball (D1); set while the ball is clear |
| plate angle, speed, coil current | as today |
| every solid's side (plate, stop posts, other posts) | constant from load: the band lies on the face side of the plate and in front of its stop posts; no state |
REVISED 2026-12-05 (user, after D8 step 3 part 2: the plate kick put the path behind the plate, 67,951 halvings on Gorgar): the path is the
shortest one (D8 step 2b, no kept pieces), so the kept sides must be ENFORCED by the search, not only used for the wrap direction. Every
ball circle and solid carries a barrier: a ray from its circle's back point (the point farthest from the band), perpendicular to the span,
away from the band. A run that crosses a barrier is not a path. The plate's two corners carry one each, so the plate is closed back past
the post line (as the committed band's Limit / BaseY, where the face is a wall with nothing behind it). The search may change which circles
the band touches, never which side it lies on. A ball's side changes only with its circle gone (D1). To check on paper before code.
Deleted: the top label, the bend D / q, Part C's hold, tangent, in/out and column states. Snapshot: the band joins the engine's snapshot
and its steps enter the snapshot self-test (ModelStandards 5b; today 907 band steps are skipped).

## D5. Solver interface - DRAFT

- Unknowns: each ball's move and spin, the plate's angle (as today). The band adds NONE: no inner solve (Part C's q solve, B5's bend
  solve deleted).
- Forces: exact slopes of V; Jacobian: exact second slopes, the corner terms included. Review point: where a ball's circle first crosses
  a post's or a plate corner's circle the force has a square-root onset (D2: about 0.2 N over 5-10 um at a corner, 0.4 N at a post),
  so its slope is unbounded there; the paper's shots (FD
  Jacobian) took it with no halving; the code's exact Jacobian must be checked at that point. AGREED by the user 2026-12-05: D8 step 1
  checks it; trouble there comes back to the user before any code.
  D8 STEP 1 DONE 2026-12-05 (runs/2026-12-05-band-tied/d8slopes.py, d8_report.md, d8_out.txt; d8shots.py, d8_shots.txt): exact first
  and second slopes (automatic differentiation of the same formulas) match finite differences at 22 states (worst 2.3e-9). At the post
  and corner onsets the second slope grows like 1/sqrt(distance) on both sides (stiffer than the band's normal 3e4 N/m within 6 um of a
  post, 32 um of a corner), the force continuous. 27 shots aimed at those onsets with the EXACT Jacobian in Newton: 0 halvings at 1 ms and
  250 us, 1.5-3.5 rounds per step. Bending stiffness (the physical rounding) not needed: no test shows it pays (ModelStandards 1e).
- Step facts: the stiffness of the stretch plus the ring at each solid; the approach from the slice circle's distance.
- Stopping, halvings, stops, energy closure (Gonzalez over the whole band energy): the engine's own, unchanged.

## D6. What it does not handle, what it breaks (DevelopmentRules 7) - DRAFT

- A ball's first touch inside a step: the engine's touch prediction must end the step there (D2 kick: 1 halving on paper without it).
- Balls touching each other on a band: their own contact (shared path); the band only sees their slice circles.
- A ball inside the loop (other side): the same law with the side flipped; not checked on paper yet.
- Slack band: tension k max(L - l0, 0); the 0.1 % forced stretch (contactsurfacehost.cpp:2511-2515) is deleted (B6).
- Deep hits past the cord's thickness: the ring law's layer term (not in the paper's Hertz-only checks).
- Nets kept as nets (DevelopmentRules 2): the held ball, the 20-cycle release as an alarm only.
- Breaks on purpose: the feel where a ball presses onto a post (the band stays on the post: 20.5 against 15.8 N in D2) and on top
  (13.2 N slide-out from first touch); rebound targets rechecked in the build.
  AGREED by the user 2026-12-05 (near a post): the free band gives, then the ball presses it onto the post and the ring law adds from 0;
  a ball hitting the band where it lies on the post meets the ring law at once.
  AGREED by the user 2026-12-05 (on top): the band can't give down, it slides out sideways from first touch; the ball leaves sideways.

## D7. Cost - DRAFT (ESTIMATE, to measure)

Per evaluation: the path round the touched circles, closed form, started from last slice's pieces; no inner solve, no quadrature.
Part C's path code without its squash and q solve measured 2.1-3.8 us (one ball) and 6.8 us (two balls) per evaluation offline
(bandpath_step2_final.h, with those parts in), so this should be at or under that. Today's band: 27-46 us per cycle on the baseline shots,
38 us on a post hit. Reported with 1, 2 and 6 balls (ModelStandards 4b).
REVISED 2026-12-06, DRAFT for review (user, after the cost profile runs/2026-12-06-band-cost: per band per cycle in contact 168 us mean,
761 p99, 2490 max against the committed band's 14.7 / 97; 83 % is the path search, 75 searches a cycle, 43 % of the time repeats work on
unchanged inputs). Target (user 2026-12-06): no more than the committed band, by keeping work, never redoing it. The band keeps its path as
state, as this section first said (step 2b's "no kept pieces" is reversed; the barrier rule of D4 stays):
1. Kept per span: the circles the band wraps, in order, each with its wrap direction; saved in the snapshot with the rest (D4).
2. Eval: L, slopes and Hessian from the kept circles alone (tangents between neighbours, arcs on each, closed form): no search.
3. Each Eval checks the kept path, locally: (a) every piece passes the search's own tests, with the search's tolerances (tangent, run,
   arc, a corner's arc on the corner's real outline, an arc not entering another circle); (b) no straight run crosses a circle in reach that
   is not in the path (else the band now touches it); (c) no barrier crossed. With the sides fixed, a path passing (a)-(c) is the shortest
   one, the one the search would return. Only when a check fails: the full search. (A local repair before the search - drop the failing
   circle, insert the crossing one - was exact but saved nothing measurable: 26.9 against 27.1 us; deleted 12-06, runs/2026-12-06-band-repair.)
   (12-06 paper check runs/2026-12-06-band-keep: with (a) as "arc > 0" only, a kept plate corner drifted past its outline: L up to 1.4 %
   long, 22 of 90 shots off; a zero-turn end post the search itself returns failed (a): 96 % of the full searches.)
4. After an accepted step, AfterStep, BallForceNow, StepFacts and the next step's start read the kept path: nothing searched again.
   QueryGap's path distance (inputs: span, plate angle, ball radius only) is made at load for a band without a plate, once per plate angle
   in a cycle with one. The Hessian is built only when Newton asks for it.
Paper check before code: on step 2b's 61 reference states, 2958 sweep points and 90 shots, the kept path's L, slopes and Hessian equal the
full search's to 1e-12 at every point; the number of full searches taken; the cost per Eval.
ESTIMATE (to measure): searches fall from 75 to a few a cycle (topology changes). What is left without search is about 28 us a cycle
(slopes 9, world conversion 2, the rest 15: MEASURED), so this alone reaches about 30-40 us, not 15: that remainder is the next look.

## D8. Build and test order - DRAFT

1. Paper (CLAUDE.md 4): a model from the code's own formulas, every term's first and second slopes against finite differences, with
   the dampers, grip, layer term and the plate's spring and stops; the D1/D2 cases rerun on it.
2. Code the path as its own header (about 40 % of bandpath.h reused: tangents, arcs, slopes; its squash, q solve and rules deleted) with
   an offline test against the paper (ModelStandards 5a, step sweep: energy may only fall).
3. Wire into cordfixed.h behind an ini key, on by default while tested; delete the list in D1/D2; Gorgar load; baseline shots and drops,
   energy, halvings, cost.
4. Stress set (DevelopmentRules 10), snapshot self-test, then cost work.
