
scan = ARG1
dir = ARG2
t_stable = real(ARG3)
r_stable = real(ARG4)

file = sprintf("%s/%s_accuracy_icp_to_icp.dat", dir, scan)
set terminal jpeg size 1280, 720
set output sprintf("%s/accuracy_icp_to_icp_%s.jpeg", dir, scan)

set multiplot layout 1,2

set grid
set xlabel 'fractional bits'
set xrange [0:64]
set xtics 10


set style line 1 \
    linecolor rgb '#008000' \
    linetype 1 linewidth 2 \
    pointtype 7 pointsize 1.5

# Translation
set title sprintf("Translation difference between Fix-point and double ICP-function\n acc. to fractional bits\n%s", scan)
set ylabel 'Difference [mm]'
if(t_stable >= 0) set arrow 1 from t_stable, graph 0 to first t_stable, graph 1  nohead
if(t_stable >= 0) set label 1 sprintf(" stable at x = %.0f", t_stable) at first t_stable, graph 0.5 textcolor ls 1
plot file using 1:2 with lines ls 1 title "ICP to ICP"
unset arrow 1
unset label 1

# Rotation
set title sprintf("Rotation difference between Fix-point and double ICP-function\n acc. to fractional bits\n%s", scan)
set ylabel 'Difference [degree]'
if(r_stable >= 0) set arrow 2 from r_stable, graph 0 to first r_stable, graph 1  nohead
if(r_stable >= 0) set label 2 sprintf(" stable at x = %.0f", r_stable) at first r_stable, graph 0.5 textcolor ls 1
plot file using 1:3 with lines ls 1 title "ICP to ICP"

unset arrow 2
unset label 2
unset multiplot
unset output

