scan = ARG1
file = ARG2
fixed_int = int(ARG3)
small_int = int(ARG4)

min_t = real(word(ARG5, 1))
max_t = real(word(ARG5, 2))
min_t_diff = real(word(ARG5, 3))
max_t_diff = real(word(ARG5, 4))
min_r = real(word(ARG5, 5))
max_r = real(word(ARG5, 6))
min_r_diff = real(word(ARG5, 7))
max_r_diff = real(word(ARG5, 8))


# file name without ".dat"
name = file[1:strlen(file)-4]

set terminal jpeg size 1280, 720
set output sprintf("%s.jpeg", name)
set termoption noenhanced
set multiplot layout 1,2 spacing 0.5

set grid
set xlabel 'fixed_val fractional bits'
set xrange [0:128]
set xtics 10
set ylabel 'fixed_small_val fractional bits'
set yrange [0:128]
set ytics 10

set palette model RGB
set palette defined (0 "dark-green", 1 "green", 1 "yellow", 2 "dark-yellow", 2 "red", 3 "dark-red")
set colorbox


# Translation
set format cb "%.0f"
set cbrange [min_t:max_t]
set title sprintf("Accuracy of translation error according to fractional bits\n %s: fixed_int: %d, small_int: %d bits", scan, fixed_int, small_int) noenhanced
set cblabel "Translation error [cm]"
plot file using 1:2:3 with points palette pointtype 5 pointsize 1.5 notitle



# Rotation

set palette model RGB
set palette defined (00 "dark-green", 0.25 "green", 0.5 "yellow", 0.75 "dark-yellow", 1.0 "red", 1.000001 "dark-red")

set format cb "%.2f"
set cbrange[0:1.1]
set title sprintf("Accuracy of rotation error in azimuth according to fractional bits\n %s: fixed_int: %d, small_int: %d bits", scan, fixed_int, small_int) noenhanced
set cblabel "Rotation error [degree]"
plot file using 1:2:(abs($6)) with points palette pointtype 5 pointsize 1.5 notitle




unset multiplot
unset output
unset terminal


set terminal jpeg size 1280, 720
set output sprintf("%s_icp2icp.jpeg", name)
set multiplot layout 1,2 spacing 0.5
set termoption noenhanced

set grid
set xlabel 'fixed_val fractional bits'
set xrange [0:128]
set xtics 10
set ylabel 'fixed_small_val fractional bits'
set yrange [0:128]
set ytics 10


set palette model RGB
set palette defined (0 "dark-green", 1 "green", 1 "yellow", 2 "dark-yellow", 2 "red", 3 "dark-red")
set colorbox



# Translation
set format cb "%.0f"
set cbrange [min_t_diff:max_t_diff]
set title sprintf("Translation difference between Fix-point and floating-point ICP-algorithm\n acc. to fractional bits\n %s: fixed_int: %d, small_int: %d bits", scan, fixed_int, small_int) noenhanced
set cblabel "Translation difference [cm]"
plot file using 1:2:5 with points palette pointtype 5 pointsize 1.5 notitle


# Rotation
set palette model RGB
set palette defined (00 "dark-green", 0.25 "green", 0.5 "yellow", 0.75 "dark-yellow", 1.0 "red", 1.000001 "dark-red")

set format cb "%.2f"
set cbrange[0:1.1]
set title sprintf("Rotation difference in azimuth between Fix-point and floating-point ICP-algorithm\n %s: fixed_int: %d, small_int: %d bits", scan, fixed_int, small_int) noenhanced
set cblabel "Rotation difference [degree]"
plot file using 1:2:(abs($8)) with points palette pointtype 5 pointsize 1.5 notitle



unset multiplot
unset output
