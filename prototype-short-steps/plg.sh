# bash pl.sh <name> <table path (windows)> <drive (windows)> <soft_sink 0|1>: one bench play with today's engine, its stats in play/run_<name>/gs.txt
D='C:\Pinball\VPX-Physics\runs\2026-12-23-lead43\play'
sed '/^\[Contact\]/a soft_sink = 0\nsoft_cut = '"$4" /c/Pinball/VPX-Physics/runs/2026-10-31-pile-energy/bench_runs/run_g1/vpx_physics.ini > /c/Pinball/VPX-Physics/runs/2026-12-23-lead43/play/$1.ini
VPX_GROUP_STATS="C:\\Pinball\\VPX-Physics\\runs\\2026-12-23-lead43\\play\\$1.gs.txt" powershell -ExecutionPolicy Bypass -File 'C:\Pinball\VPX-Physics\runs\2026-11-01-roll-smooth\bench.ps1' -Name $1 -Exe 'C:\Pinball\VPX-Physics\wt-bench-2\build-bgfx\Release\VPXBench_onegrip.exe' -Table "$2" -Ini "$D\\$1.ini" -Drive "$3" -Dir "$D" -TimeoutS 100 | cut -c1-80
