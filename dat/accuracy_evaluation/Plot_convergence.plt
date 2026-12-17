scan = ARG1
dir = ARG2
fp_t_stable = real(ARG3)
fp_r_stable = real(ARG4)
ref_t_stable = real(ARG5)
ref_r_stable = real(ARG6)
fixed_int = int(word(ARG7, 1))
fixed_frac = int(word(ARG7, 2))
small_int = int(word(ARG7, 3))
small_frac = int(word(ARG7, 4))



dat = sprintf("%s/%s_convergence.dat", dir, scan)

set terminal jpeg size 1280, 720 noenhanced
set output sprintf("%s/%s_convergence.jpeg", dir, scan)
set grid
set xlabel 'Iterations'
set xrange [0:100]
set xtics 10
set multiplot layout 1, 2

set style line 1 \
    linecolor rgb '#0060ad' \
    linetype 1 linewidth 2 \
  #  pointtype 7 pointsize 1.5
set style line 2 \
    linecolor rgb '#dd181f' \
    linetype 1 linewidth 2 \
  #  pointtype 5 pointsize 1.5



#Translation
   set title sprintf("Convergence of absolute translation error in ICP algorithms\n%s\nfixed_val: %d integer bits, %d fractional bits\nfixed_small_val: %d integer bits, %d fractional bits", scan, fixed_int, fixed_frac, small_int, small_frac)
   set ylabel 'Error [cm]'
   
   if(fp_t_stable >= 0){
   	stats dat using ($1 == fp_t_stable ? $2:1/0) nooutput
   	fp_t_value = STATS_min
   	set arrow 1 from fp_t_stable, graph 0 to first fp_t_stable, graph 1  nohead 
   	set label 1 sprintf("  stable at x = %.0f\n                y = %.4f", fp_t_stable, fp_t_value) at first fp_t_stable, graph 0.5 textcolor ls 1 }
   
   
   if(ref_t_stable >= 0) {
   	stats dat using ($1 == ref_t_stable ? $3:1/0) nooutput
   	ref_t_value = STATS_min
   	set arrow 2 from ref_t_stable, graph 0 to first ref_t_stable, graph 1  nohead
  	set label 2 sprintf("  stable at x = %.0f\n                y = %.4f", ref_t_stable, ref_t_value) at first ref_t_stable, graph 0.75 textcolor ls 2 }
   
   
	plot sprintf("%s/%s_convergence.dat", dir, scan)\
	using 1:2 with line ls 1\
	title "Fixed-point", \
	sprintf("%s/%s_convergence.dat", dir, scan)\
	using 1:3 with lines ls 2 \
	title "Floating-Point"
	
   unset arrow 1
   unset arrow 2
   unset label 1
   unset label 2
	
	
#Rotation
	set title sprintf("Convergence of absolute rotation error in ICP algorithms\n%s\nfixed_val: %d integer bits, %d fractional bits\nfixed_small_val: %d integer bits, %d fractional bits", scan, fixed_int, fixed_frac, small_int, small_frac)
	set ylabel 'Error [degree]'

   if(fp_r_stable >= 0) {
        stats dat using ($1 == fp_r_stable ? $4:1/0) nooutput
   	fp_r_value = STATS_min
   	set arrow 3 from fp_r_stable, graph 0 to first fp_r_stable, graph 1  nohead
   	set label 3 sprintf("  stable at x = %.0f\n                y = %.4f", fp_r_stable, fp_r_value) at first fp_r_stable, graph 0.5 textcolor ls 1}
   
   
   if(ref_r_stable >= 0) {
      	stats dat using ($1 == ref_r_stable ? $5:1/0) nooutput
   	ref_r_value = STATS_min
  	set arrow 4 from ref_r_stable, graph 0 to first ref_r_stable, graph 1  nohead
      	set label 4 sprintf("  stable at x = %.0f\n                y = %.4f", ref_r_stable, ref_r_value) at first ref_r_stable, graph 0.75 textcolor ls 2}



plot dat using 1:4 with line ls 1\
	 title "Fixed-point", \
	 sprintf("%s/%s_convergence.dat", dir, scan)\
	 using 1:5 with lines ls 2 \
	 title "Floating-Point"
	
unset label 3
unset label 4
unset arrow 3
unset arrow 4	
unset multiplot
unset output
