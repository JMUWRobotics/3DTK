
scan = ARG1
dir = ARG2
t_stable = real(ARG3)
r_stable = real(ARG4)

file = sprintf("%s/%s_accuracy.dat", dir, scan)
set terminal jpeg size 1280, 720
set output sprintf("%s/accuracy_%s.jpeg", dir, scan)

set multiplot layout 1,2

set grid
set xlabel 'fractional bits'
set xrange [0:64]
set xtics 10


set style line 1 \
    linecolor rgb '#0060ad' \
    linetype 1 linewidth 2 \
    pointtype 7 pointsize 1.5

set style line 2 \
    linecolor rgb '#dd181f' \
    linetype 1 linewidth 2

# Translation
set title sprintf("Accuracy of translation error according to fractional bits\n%s", scan)
set ylabel 'Error [mm]'
if(t_stable >= 0) set arrow 1 from t_stable, graph 0 to first t_stable, graph 1  nohead
if(t_stable >= 0) set label 1 sprintf(" stable at x = %.0f", t_stable) at first t_stable, graph 0.5 textcolor ls 1

plot file using 1:2 with lines ls 1 title "Fixed-point", \
     file using 1:3 with lines ls 2 title "Floating-Point"
unset arrow 1
unset label 1

# Rotation
set title sprintf("Accuracy of rotation error in azimuth according to fractional bits\n%s", scan)
set ylabel 'Error [degree]'
if(r_stable >= 0) set arrow 2 from r_stable, graph 0 to first r_stable, graph 1  nohead
if(r_stable >= 0) set label 2 sprintf(" stable at x = %.0f", r_stable) at first r_stable, graph 0.5 textcolor ls 1

plot file using 1:4 with lines ls 1 title "Fixed-point", \
     file using 1:5 with lines ls 2 title "Floating-point"

unset arrow 2
unset label 2
unset multiplot
unset output

