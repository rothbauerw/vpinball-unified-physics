# bash seat.sh <name> <exe> "<key = value>" ... : the seated-ball drive on the stress table, keys under [Contact]
n=$1; x=$2; shift 2; K=""; for k in "$@"; do K="$K\\n$k"; done
D='C:\Pinball\VPX-Physics\runs\2026-12-23-lead43\play'
sed "/^\[Contact\]/a soft_sink = 0$K" /c/Pinball/VPX-Physics/runs/2026-10-31-parts-check/run_r_p1_new/vpx_physics.ini > play/$n.ini
VPX_GROUP_STATS="$D\\$n.gs.txt" powershell -ExecutionPolicy Bypass -File 'C:\Pinball\VPX-Physics\runs\2026-11-01-roll-smooth\bench.ps1' -Name $n -Exe "C:\\Pinball\\VPX-Physics\\wt-bench-2\\build-bgfx\\Release\\$x.exe" -Table 'C:\Pinball\VPX-Physics\runs\_tables\ea9465039ef7b301.vpx' -Ini "$D\\$n.ini" -Drive "$D\\drive_seat.txt" -Dir "$D" -TimeoutS 100 | cut -c1-70
