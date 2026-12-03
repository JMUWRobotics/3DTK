import math
import random
import os
import re
import subprocess
import sys
import argparse
import statistics

threshold = 1e-2

def main():
    # Evaluate arguments

    parser = argparse.ArgumentParser(prog = 'accuracy_evaluation', description='Compares accuracy of two ICP-Algorithms')
    parser.add_argument("-d", "--directory", required = True, help="output directory")
    parser.add_argument("-s", "--start", required = False, default = 1, type = int,  help = "start at scan number")
    parser.add_argument("-e", "--end", required = False, type = int, help = "end at scan number")
    parser.add_argument("-m", "--mode",required = True, choices=["convergence", "accuracy", "icp2icp"], help = "Select evaluation mode")
    parser.add_argument("--mean", required = False, action="store_true", help = "Mean values over all scans")
    parser.add_argument("--median", required = False, action="store_true", help = "Median values over all scans")
    #parser.add_argument("--threshold", required = False, default = 1e2, help = "Threshold for stable-evaluation")

    args = parser.parse_args()
    dir = args.directory
    scan_nr = args.start
    end = args.end
    mode = args.mode
    mean = args.mean
    median = args.median
    #threshold = threshold



    if not os.path.exists(dir):
        parser.error("Path does not exist")


    match mode:
        case "convergence":
            convergence(scan_nr, end, dir)
        case "accuracy":
            accuracy(scan_nr, end, dir, mean, median)
        case "icp2icp":
            accuracy_icp_to_icp(scan_nr, end, dir, mean, median)
        case _:
            print("Unknown mode")


def convergence(scan_nr, end, dir):
    # Open scans
    while end is None or scan_nr <= end:
        fp_file = dir + f"/fix_scan{scan_nr:03d}.frames"
        ref_file = dir +f"/scan{scan_nr:03d}.frames"
        try:
            with open(fp_file, "r") as fp:
                fp_frame = fp.readlines()
            with open(ref_file, "r") as ref:
                ref_frame = ref.readlines()
        except FileNotFoundError:
            print(f"One or both frames for scan{scan_nr:03d} missing \n")
            break
        #evaluate(fp_frame, ref_frame, scan_nr, dir)
        fp_t_err = get_translation_errors(fp_frame)
        ref_t_err = get_translation_errors(ref_frame)
        fp_r_err = get_rotation_errors(fp_frame)
        ref_r_err = get_rotation_errors(ref_frame)
        # write transformation errors
        with open(f"{dir}/scan{scan_nr:03d}_convergence.dat", "w") as file:
            for i in range(max(len(fp_t_err), len(ref_t_err))):
                fp_t_error = fp_t_err[i] if i < len(fp_t_err) else "NaN"
                ref_t_error = ref_t_err[i] if i < len(ref_t_err) else "NaN"
                fp_r_error = fp_r_err[i] if i < len(fp_r_err) else "NaN"
                ref_r_error = ref_r_err[i] if i < len(ref_r_err) else "NaN"
                file.write(f"{i}\t{fp_t_error}\t{ref_t_error}\t{fp_r_error}\t{ref_r_error}\n")
        fp_t_stable, fp_r_stable = get_stable_point(fp_t_err, fp_r_err, None,threshold)
        ref_t_stable, ref_r_stable = get_stable_point(ref_t_err, ref_r_err, None, threshold)
        subprocess.run(["gnuplot", "-c", "Plot_convergence.plt", f"scan{scan_nr:03d}", dir, str(fp_t_stable), str(fp_r_stable), str(ref_t_stable), str(ref_r_stable)])
        scan_nr += 1


def accuracy(scan_nr, end, dir, mean, median):
    fp_t_errors = {}
    ref_t_errors = {}
    fp_r_errors = {}
    ref_r_errors = {}
    digit_list = []

    #Open scans
    while end is None or scan_nr <= end:
        scan_t_err = []
        scan_r_err = []
        # find frames for scan
        frames = [file for file in os.listdir(dir) if re.fullmatch(rf"(\d+)fix_scan{scan_nr:03d}\.frames", file)]
        if not frames:
            break
        ref = os.path.join(dir + f"/scan{scan_nr:03d}.frames")
        with open(ref, "r") as ref:
            ref_frame = ref.readlines()
        ref_t_error = get_translation_errors(ref_frame)[-1]
        ref_r_error = get_rotation_errors(ref_frame)[-1]
        # stream for current scan
        output = os.path.join(dir, f"scan{scan_nr:03d}_accuracy.dat")
        with open(output, "w") as out:
            for frame in sorted(frames, key = lambda f: int(f.split("fix_scan")[0])):
                digits = int(frame.split("fix_scan")[0])
                with open(os.path.join(dir, frame), "r") as fp:
                    fp_frame = fp.readlines()
                fp_t_error=get_translation_errors(fp_frame)[-1]
                fp_r_error = get_rotation_errors(fp_frame)[-1]
                out.write(f"{digits}\t{fp_t_error}\t{ref_t_error}\t{fp_r_error}\t{ref_r_error}\n")
                # Collects errors over all scans for statistics
                if digits not in fp_t_errors:
                    fp_t_errors[digits] = []
                    ref_t_errors[digits] = []
                    fp_r_errors[digits] = []
                    ref_r_errors[digits] = []
                    digit_list.append(digits)
                fp_t_errors[digits].append(fp_t_error)
                ref_t_errors[digits].append(ref_t_error)
                fp_r_errors[digits].append(fp_r_error)
                ref_r_errors[digits].append(ref_r_error)
                scan_t_err.append(fp_t_error)
                scan_r_err.append(fp_r_error)
        t_stable, r_stable = get_stable_point(scan_t_err, scan_r_err, digit_list,threshold)
        subprocess.run(["gnuplot", "-c", "Plot_accuracy.plt", f"scan{scan_nr:03d}", dir, str(t_stable), str(r_stable)])
        scan_nr += 1

    if mean:
        t_mean = []
        r_mean = []
        with open(os.path.join(dir, "mean_accuracy.dat"), "w") as out:
            for digits in fp_t_errors:
                fp_t_mean = statistics.mean(fp_t_errors[digits])
                ref_t_mean = statistics.mean(ref_t_errors[digits])
                fp_r_mean = statistics.mean(fp_r_errors[digits])
                ref_r_mean = statistics.mean(ref_r_errors[digits])
                t_mean.append(fp_t_mean)
                r_mean.append(fp_r_mean)
                out.write(f"{digits}\t{fp_t_mean}\t{ref_t_mean}\t{fp_r_mean}\t{ref_r_mean}\n")
        t_stable, r_stable = get_stable_point(t_mean, r_mean, digit_list, threshold)
        subprocess.run(["gnuplot", "-c", "Plot_accuracy.plt", "mean", dir, str(t_stable), str(r_stable)])

    if median:
        t_median = []
        r_median = []
        with open(os.path.join(dir, "median_accuracy.dat"), "w") as out:
            for digits in fp_t_errors:
                fp_t_median = statistics.median(fp_t_errors[digits])
                ref_t_median = statistics.median(ref_t_errors[digits])
                fp_r_median = statistics.median(fp_r_errors[digits])
                ref_r_median = statistics.median(ref_r_errors[digits])
                t_median.append(fp_t_median)
                r_median.append(fp_r_median)
                out.write(f"{digits}\t{fp_t_median}\t{ref_t_median}\t{fp_r_median}\t{ref_r_median}\n")
        t_stable, r_stable = get_stable_point(t_median, r_median, digit_list, threshold)
        subprocess.run(["gnuplot", "-c", "Plot_accuracy.plt", "median", dir, str(t_stable), str(r_stable)])



def accuracy_icp_to_icp(scan_nr, end, dir, mean, median):
    t_diffs = {}
    r_diffs = {}
    digit_list = []

    #Open scans
    while end is None or scan_nr <= end:
        scan_t_diff = []
        scan_r_diff = []
        # find frames for scan
        frames = [file for file in os.listdir(dir) if re.fullmatch(rf"(\d+)fix_scan{scan_nr:03d}\.frames", file)]
        if not frames:
            break
        ref_dat = os.path.join(dir + f"/scan{scan_nr:03d}.frames")
        with open(ref_dat, "r") as ref:
            ref_frame = ref.readlines()
        # stream for current scan
        output = os.path.join(dir, f"scan{scan_nr:03d}_accuracy_icp_to_icp.dat")
        with open(output, "w") as out:
            for frame in sorted(frames, key = lambda f: int(f.split("fix_scan")[0])):
                digits = int(frame.split("fix_scan")[0])
                with open(os.path.join(dir, frame), "r") as fp:
                    fp_frame = fp.readlines()
                t_diff, r_diff = get_difference(fp_frame, ref_frame)
                out.write(f"{digits}\t{t_diff}\t{r_diff}\n")
                # Collects errors over all scans for statistics
                if digits not in t_diffs:
                    t_diffs[digits] = []
                    r_diffs[digits] = []
                    digit_list.append(digits)
                t_diffs[digits].append(t_diff)
                r_diffs[digits].append(r_diff)
                scan_t_diff.append(t_diff)
                scan_r_diff.append(r_diff)
        t_stable, r_stable = get_stable_point(scan_t_diff, scan_r_diff, digit_list, threshold)
        subprocess.run(["gnuplot", "-c", "Plot_accuracy_icp_to_icp.plt", f"scan{scan_nr:03d}", dir,  str(t_stable), str(r_stable)])
        scan_nr += 1

    if mean:
        t_means = []
        r_means = []
        with open(os.path.join(dir, "mean_accuracy_icp_to_icp.dat"), "w") as out:
            for digits in t_diffs:
                t_mean = statistics.mean(t_diffs[digits])
                r_mean = statistics.mean(r_diffs[digits])
                out.write(f"{digits}\t{t_mean}\t{r_mean}\n")
                t_means.append(t_mean)
                r_means.append(r_mean)
        t_stable, r_stable = get_stable_point(t_means, r_means, digit_list, threshold)
        subprocess.run(["gnuplot", "-c", "Plot_accuracy_icp_to_icp.plt", "mean", dir, str(t_stable), str(r_stable)])

    if median:
        t_medians = []
        r_medians = []
        with open(os.path.join(dir, "median_accuracy_icp_to_icp.dat"), "w") as out:
            for digits in t_diffs:
                t_median = statistics.median(t_diffs[digits])
                r_median = statistics.median(r_diffs[digits])
                out.write(f"{digits}\t{t_median}\t{r_median}\n")
                t_medians.append(t_median)
                r_medians.append(r_median)
        t_stable, r_stable = get_stable_point(t_medians, r_medians, digit_list, threshold)
        subprocess.run(["gnuplot", "-c", "Plot_accuracy_icp_to_icp.plt", "median", dir, str(t_stable), str(r_stable)])


def get_translation_errors(frame):
    errors = []
    for line in frame:
        values = line.split()
        if (values[-1] == "1"):
            values = [float(value) for value in values]
            t = [values[12], values[13], values[14]]
            errors.append(math.sqrt(t[0]*t[0] + t[1]*t[1] + t[2]*t[2]))

    return errors

def get_rotation_errors(frame):
    # Errors in azimuth -> around y-axis, left-handed
    errors = []
    for line in frame:
        values = line.split()
        if (values[-1] == "1"):
            values = [float(value) for value in values]
            angle = math.atan2(values[8], values[0]) # atan2(sin(theta), cos(theta))
            errors.append(math.degrees(angle))
    return errors

def get_difference(fp_frame, ref_frame):
    for fp_line in reversed(fp_frame):
        fp_values = fp_line.split()
        if(fp_values[-1] == "1"):
            fp_values = [float(fp_value) for fp_value in fp_values]
            fp_t = [fp_values[12], fp_values[13], fp_values[14]]
            fp_angle = math.degrees(math.atan2(fp_values[8], fp_values[0]))
            break
    for ref_line in reversed(ref_frame):
        ref_values = ref_line.split()
        if (ref_values[-1] == "1"):
            ref_values = [float(ref_value) for ref_value in ref_values]
            ref_t = [ref_values[12], ref_values[13], ref_values[14]]
            ref_angle = math.degrees(math.atan2(ref_values[8], ref_values[0]))
            break
    t_diff = math.sqrt(math.pow(ref_t[0]-fp_t[0],2) + math.pow(ref_t[1]-fp_t[1], 2) + math.pow(ref_t[2]-fp_t[2], 2))
    angle_diff = abs(ref_angle - fp_angle)
    return t_diff, angle_diff

def get_stable_point(t_errors, r_errors, digits, threshold):
    t_stable, r_stable = -1, -1
    for i in range(3, len(t_errors)):
        if t_stable == -1 and (abs(t_errors[i]-t_errors[i-1]) < threshold) and (abs(t_errors[i-1]-t_errors[i-2]) < threshold) and (abs(t_errors[i-2]-t_errors[i-3]) < threshold):
            t_stable = i-3 if digits is None else digits[i-3]

        if r_stable == -1 and (abs(r_errors[i]-r_errors[i-1]) < threshold) and (abs(r_errors[i-1]-r_errors[i-2]) < threshold) and (abs(r_errors[i-2]-r_errors[i-3]) < threshold):
            r_stable =  i-3 if digits is None else digits[i-3]
        if t_stable != -1 and r_stable != -1:
            break
    return t_stable, r_stable
if __name__ == "__main__":
    main()
