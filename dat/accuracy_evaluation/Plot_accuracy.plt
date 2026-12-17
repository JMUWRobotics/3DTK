
scan = ARG1
t_stable = real(ARG2)
r_stable = real(ARG3)
t_diff_stable = real(ARG4)
r_diff_stable = real(ARG5)
file = ARG6
const_name = ARG7
constant = ARG8

if(const_name eq "fixed_val"){
	x_col = 2}
else {
x_col = 1}

# file name without ".dat"
name = file[1:strlen(file)-4]

#file = sprintf("%s/%s.dat", dir, name)
set terminal jpeg size 1280, 720
set output sprintf("%s.jpeg", name)

set multiplot layout 1,2

set grid
set xlabel 'fractional bits'
set xrange [0:128]
set xtics 10


set style line 1 \
    linecolor rgb '#0060ad' \
    linetype 1 linewidth 2 \
    pointtype 7 pointsize 1.5

set style line 2 \
    linecolor rgb '#dd181f' \
    linetype 1 linewidth 2

# Absolute error 

# Translation
set title sprintf("Accuracy of translation error according to fractional bits\n %s: Constant: %s - %s bits", scan, const_name, constant) noenhanced
set ylabel 'Error [cm]'
if(t_stable >= 0) set arrow 1 from t_stable, graph 0 to first t_stable, graph 1  nohead
if(t_stable >= 0) set label 1 sprintf(" stable at x = %.0f", t_stable) at first t_stable, graph 0.5 textcolor ls 1

plot file using (column(x_col)):3 with lines ls 1 title "Fixed-point", \
     file using (column(x_col)):4 with lines ls 2 title "Floating-Point"
unset arrow 1
unset label 1

# Rotation
set title sprintf("Accuracy of rotation error in azimuth according to fractional bits\n %s: Constant: %s - %s bits", scan, const_name, constant) noenhanced
set ylabel 'Error [degree]'
if(r_stable >= 0) set arrow 2 from r_stable, graph 0 to first r_stable, graph 1  nohead
if(r_stable >= 0) set label 2 sprintf(" stable at x = %.0f", r_stable) at first r_stable, graph 0.5 textcolor ls 1

plot file using (column(x_col)):6 with lines ls 1 title "Fixed-point", \
     file using (column(x_col)):7 with lines ls 2 title "Floating-point"
     
                        


unset arrow 2
unset label 2
unset multiplot
unset output
			
			
			
# Icp-to-Icp error 
set output sprintf("%s_icp2icp.jpeg", name)
set multiplot layout 1,2

set style line 3 \
	linecolor rgb '#008000' \
	linetype 1 linewidth 2 \
	pointtype 7 pointsize 1.5


# Translation
set title sprintf("Translation difference between Fix-point and floating-point ICP-algorithm\n acc. to fractional bits\n%s: Constant: %s - %s bits", scan, const_name, constant) noenhanced
set ylabel 'Difference [cm]'
if(t_diff_stable >= 0) set arrow 3 from t_diff_stable, graph 0 to first t_diff_stable, graph 1  nohead
if(t_diff_stable >= 0) set label 3 sprintf(" stable at x = %.0f", t_diff_stable) at first t_diff_stable, graph 0.5 textcolor ls 3
plot file using (column(x_col)):5 with lines ls 3 title "ICP to ICP"
unset arrow 3
unset label 3

# Rotation
set title sprintf("Rotation difference in azimuth between Fix-point and floating-point ICP-algorithm\n acc. to fractional bits\n%s: Constant: %s - %s bits", scan, const_name, constant) noenhanced
set ylabel 'Difference [degree]'
if(r_diff_stable >= 0) set arrow 4 from r_diff_stable, graph 0 to first r_diff_stable, graph 1  nohead
if(r_diff_stable >= 0) set label 4 sprintf(" stable at x = %.0f", r_diff_stable) at first r_diff_stable, graph 0.5 textcolor ls 3
plot file using (column(x_col)):8 with lines ls 3 title "ICP to ICP"

unset arrow 4
unset label 4
unset multiplot
unset output



