# bash og.sh <drive: alone|slow>: 3 tables, today's engine, shared-out grip (0) and one-grip (1)
T='C:\Pinball\VPX-Physics\tables'; D='C:\Pinball\VPX-Physics\runs\2026-12-23-lead43\play\'; P="${D}drive_$1.txt"
t() { case $1 in G) echo "$T\\gorgar\\Gorgar (Bally 1979) 1.1 New.vpx";; M) echo "$T\\monster bash\\Monster Bash (Williams 1998) VPWmod v1.0.vpx";; J) echo "$T\\Jive Time\\Jive Time (Williams 1970) 2.0.2.vpx";; esac; }
for k in G M J; do ( for o in 0 1; do VPX_TEMP_ONEGRIP=$o VPX_CONTACT_LIST="${D}og_$1_$k$o.csv" bash plg.sh og_$1_$k$o "$(t $k)" "$P" 1 | grep -v "exit=0"; done ) & done; wait
