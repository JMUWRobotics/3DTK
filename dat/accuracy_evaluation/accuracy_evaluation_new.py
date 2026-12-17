import math
import os
import re
import subprocess
import argparse

import numpy
import numpy as np

import plot_accuracy_evaluation

def main():
    # Evaluate arguments

    parser = argparse.ArgumentParser(prog = 'accuracy_evaluation', description='Compares accuracy of two ICP-Algorithms')
    parser.add_argument("-d", "--directory", required = True, help="output directory")
    parser.add_argument("-s", "--start", required = False, default = 1, type = int,  help = "start at scan number")
    parser.add_argument("-e", "--end", required = False, type = int, help = "end at scan number")
    parser.add_argument("-m", "--mode",required = True, choices=["convergence", "accuracy", "accuracy_both"], help = "Select evaluation mode")
    parser.add_argument("--mean", required = False, action="store_true", help = "Mean values over all scans")
    parser.add_argument("--median", required = False, action="store_true", help = "Median values over all scans")
    parser.add_argument("--maximum", required = False, action="store_true", help = "Max values over all scans")
    parser.add_argument("--digits_of", required = False, choices=["fixed_val", "fixed_small_val"], help = "Constant type")
    parser.add_argument("--constant", required=False, type=int, help = "Number of constant fractional digits (fixed_val or fixed_small_val according to type in digits_of")
    parser.add_argument("--threshold", required = False, default = 1e-2, help = "Threshold for stable-evaluation")

    args = parser.parse_args()
    dir = args.directory
    scan_nr = args.start
    end = args.end
    mode = args.mode
    mean = args.mean
    median = args.median
    maximum = args.maximum
    constant = args.constant
    digits_of = args.digits_of
    threshold = args.threshold




    if not os.path.exists(dir):
        parser.error("Path does not exist")


    match mode:
        case "convergence":
            convergence(scan_nr, end, dir, threshold)
        case "accuracy":
            if digits_of is None:
                parser.error("Type of constant digits (--digits_of) is required for accuracy mode")
            if constant is None:
                parser.error("Value of constant digits (--constant) is required for accuracy mode")
            accuracy(scan_nr, end, dir, digits_of, constant, threshold)
        case "accuracy_both":
            accuracy_both(scan_nr, end, dir, threshold)
        case _:
            print("Unknown mode")


def convergence(scan_nr, end, dir, threshold):
    constellation = [0, 0, 0, 0]  # fixed_int, fixed_frac, small_int, small_frac
    match = re.search(r"fixed_int_word_length_(\d+)/fractional_bits_(\d+)/fixed_small_int_word_length_(\d+)/fractional_bits_(\d+)$", dir)
    if match:
        constellation = [int(match.group(1)), int(match.group(2)), int(match.group(3)), int(match.group(4))]
    # Open scans
    while end is None or scan_nr <= end:
        fp_file = dir + f"/fix_scan{scan_nr:03d}.frames"
        ref_file = dir +f"/scan{scan_nr:03d}.frames"
        try:
            with open(fp_file, "r") as fp:
                fp_frame = fp.readlines()
                if not fp_frame:
                    print(f"Skip empty file")
                    scan_nr+=1
                    continue
            with open(ref_file, "r") as ref:
                ref_frame = ref.readlines()
                if not ref_frame:
                    print(f"Reference file is empty")
                    return
        except FileNotFoundError:
            print(f"One or both frames for scan{scan_nr:03d} missing \n")
            break
        fp_t_err = get_translation_errors(fp_frame)
        ref_t_err = get_translation_errors(ref_frame)
        fp_r_err = get_rotation_errors(fp_frame)
        ref_r_err = get_rotation_errors(ref_frame)
        # write transformation errors
        dat_file = f"{dir}/scan{scan_nr:03d}_convergence.dat"
        with open(dat_file, "w") as file:
            for i in range(max(len(fp_t_err), len(ref_t_err))):
                fp_t_error = fp_t_err[i] if i < len(fp_t_err) else "NaN"
                ref_t_error = ref_t_err[i] if i < len(ref_t_err) else "NaN"
                fp_r_error = fp_r_err[i] if i < len(fp_r_err) else "NaN"
                ref_r_error = ref_r_err[i] if i < len(ref_r_err) else "NaN"
                file.write(f"{i}\t{fp_t_error}\t{ref_t_error}\t{fp_r_error}\t{ref_r_error}\n")
        stable_points = [get_stable_convergence(fp_t_err, threshold), get_stable_convergence(fp_r_err, threshold), get_stable_convergence(ref_t_err, threshold), get_stable_convergence(ref_r_err, threshold)]
        subprocess.run(["gnuplot", "-c", "Plot_convergence.plt", f"scan{scan_nr:03d}", dir, *map(str, stable_points), " ".join(map(str, constellation))])
        scan_nr += 1


def accuracy(scan_nr, end, dir, digits_of, constant, threshold):
    collected_data = []
    while end is None or scan_nr <= end:
        # Reference error:
        ref_file = dir +f"/scan{scan_nr:03d}.frames"
        try:
            with open(ref_file, "r") as ref:
                ref_frame = ref.readlines()
                if not ref_frame:
                    print(f"Reference file is empty")
                    return
        except FileNotFoundError:
            print(f"Reference frames for scan{scan_nr:03d} missing \n")
            break
        ref_t_error = get_translation_errors(ref_frame)[-1]
        ref_r_error = get_rotation_errors(ref_frame)[-1]

        const_name = "fixed_val" if digits_of == "fixed_small_val" else "fixed_small_val"
        name = dir.rstrip("/").split("/")[-1] + "_evaluation"
        out_dir = os.path.join(dir, "..", name)
        os.makedirs(out_dir, exist_ok=True )
        data_file = f"{out_dir}/scan{scan_nr:03d}_{const_name}:{constant}_accuracy.dat"

        with open(data_file, "w") as dat_file:
            fix_digits, small_digits, fixed_int, small_int = " ", " ", " ", " "
            t_diff, r_diff = 0, 0
            # fix frames
            files = os.listdir(dir)
            if digits_of == "fixed_val":
                files.sort(key = lambda f: int(re.search(r"fix(\d+)", f).group(1)) if re.search(r"fix(\d+)", f) else -1)
            else:
                files.sort(key = lambda f: int(re.search(r"small(\d+)", f).group(1)) if re.search(r"small(\d+)", f) else -1)


            for file in files:
                match = re.fullmatch(rf"fix(\d+)_small(\d+)_int(\d+)_small(\d+)_(.+)_fix_scan{scan_nr:03d}\.frames", file)
                if match:
                    fix_digits = int(match.group(1))
                    small_digits = int(match.group(2))
                    fixed_int = int(match.group(3))
                    small_int = int(match.group(4))
                    constant_digits = fix_digits if digits_of == "fixed_small_val" else small_digits
                    if constant_digits == constant:
                        with open(f"{dir}/{file}", "r") as fp:
                            fp_frame = fp.readlines()
                            if not fp_frame:
                                print(f"Skip empty file")
                                continue
                            fp_t_error = get_translation_errors(fp_frame)[-1]
                            fp_r_error = get_rotation_errors(fp_frame)[-1]
                            t_diff, r_diff = get_difference(fp_frame, ref_frame)
                        dat_file.write(f"{fix_digits}\t{small_digits}\t{fp_t_error}\t{ref_t_error}\t{t_diff}\t{fp_r_error}\t{ref_r_error}\t{r_diff}\n")
        stable_points = get_stable_accuracy(data_file, digits_of, threshold) # t_stable, r_stable, t_diff_stable, r_diff_stable
        collected_data.append(data_file)
        subprocess.run(["gnuplot", "-c", "Plot_accuracy.plt", f"scan{scan_nr:03d}", *map(str, stable_points), data_file, const_name, str(constant)])

        scan_nr += 1
    (mean_file, median_file, max_file) = get_stats(collected_data, digits_of, const_name, constant, out_dir)
    #mean median etc plotten
    subprocess.run(["gnuplot", "-c", "Plot_accuracy.plt", f"mean", *map(str, get_stable_accuracy(mean_file, digits_of, threshold)), mean_file, const_name, str(constant)])
    subprocess.run(["gnuplot", "-c", "Plot_accuracy.plt", f"median", *map(str, get_stable_accuracy(median_file, digits_of, threshold)), median_file, const_name, str(constant)])
    subprocess.run(["gnuplot", "-c", "Plot_accuracy.plt", f"max", *map(str, get_stable_accuracy(max_file, digits_of, threshold)), max_file, const_name, str(constant)])



def accuracy_both(scan_nr, end, dir, threshold):
    collected_data = []
    while end is None or scan_nr <= end:
        # Reference error:
        ref_file = dir +f"/scan{scan_nr:03d}.frames"
        try:
            with open(ref_file, "r") as ref:
                    ref_frame = ref.readlines()
                    if not ref_frame:
                        print(f"Reference file is empty")
                        return
        except FileNotFoundError:
            print(f"Reference frames for scan{scan_nr:03d} missing \n")
            break
        ref_t_error = get_translation_errors(ref_frame)[-1]
        ref_r_error = get_rotation_errors(ref_frame)[-1]

        name = dir.rstrip("/").split("/")[-1] + "_both_frac_evaluation"
        out_dir = os.path.join(dir, "..", name)
        os.makedirs(out_dir, exist_ok=True)

        data_file = f"{out_dir}/scan{scan_nr:03d}_fractional_accuracy.dat"
        scan_name = f"scan{scan_nr:03d}"
        with open(data_file, "w") as dat_file:
            fix_digits, small_digits, fixed_int, small_int = " ", " ", " ", " "
            t_diff, r_diff = 0, 0
            # fix frames
            for file in os.listdir(dir):
                match = re.fullmatch(rf"fix(\d+)_small(\d+)_int(\d+)_small(\d+)_(.+)_fix_scan{scan_nr:03d}\.frames", file)
                if match:
                    fix_digits = int(match.group(1))
                    small_digits = int(match.group(2))
                    fixed_int = int(match.group(3))
                    small_int = int(match.group(4))

                    with open(f"{dir}/{file}", "r") as fp:
                        fp_frame = fp.readlines()
                        if not fp_frame:
                            print(f"Skip empty file")
                            continue

                        fp_t_error = get_translation_errors(fp_frame)[-1]
                        fp_r_error = get_rotation_errors(fp_frame)[-1]
                        t_diff, r_diff = get_difference(fp_frame, ref_frame)

                    dat_file.write(f"{fix_digits}\t{small_digits}\t{fp_t_error}\t{ref_t_error}\t{t_diff}\t{fp_r_error}\t{ref_r_error}\t{r_diff}\n")
        collected_data.append((data_file, scan_name))
        scan_nr += 1
    global_errors = get_global_errors(collected_data)
    for d_file, scan_name in collected_data:
        subprocess.run(["gnuplot", "-c", "Plot_fractional_accuracy.plt",scan_name, d_file, str(fixed_int), str(small_int), " ".join(map(str, global_errors))])


def get_global_errors(collected_data):
    first = True
    for data_file, _ in collected_data:
        data = np.atleast_2d(np.loadtxt(data_file))
        min_t = np.min(data[:, 2:4])
        max_t = np.max(data[:, 2:4])
        min_t_diff = np.min(data[:, 4])
        max_t_diff = np.max(data[:, 4])

        min_r = np.min(data[:, 5:7])
        max_r = np.max(data[:, 5:7])
        min_r_diff = np.min(data[:, 7])
        max_r_diff = np.max(data[:, 7])
        if first:
            global_errors = [min_t, max_t, min_t_diff, max_t_diff, min_r, max_r, min_r_diff, max_r_diff]
            first = False
        if min_t < global_errors[0]:
            global_errors[0] = min_t
        if max_t > global_errors[1]:
            global_errors[1] = max_t
        if min_t_diff < global_errors[2]:
            global_errors[2] = min_t_diff
        if max_t_diff > global_errors[3]:
            global_errors[3] = max_t_diff
        if min_r < global_errors[4]:
            global_errors[4] = min_r
        if max_r > global_errors[5]:
            global_errors[5] = max_r
        if min_r_diff < global_errors[6]:
            global_errors[6] = min_r_diff
        if max_r_diff > global_errors[7]:
            global_errors[7] = max_r_diff

    return global_errors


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
            angle = MatrixToEuler(values)
            errors.append(angle)
    return errors

def get_difference(fp_frame, ref_frame):
    for fp_line in reversed(fp_frame):
        fp_values = fp_line.split()
        if(fp_values[-1] == "1"):
            fp_values = [float(fp_value) for fp_value in fp_values]
            fp_t = [fp_values[12], fp_values[13], fp_values[14]]
            fp_angle = MatrixToEuler(fp_values)
            break
    for ref_line in reversed(ref_frame):
        ref_values = ref_line.split()
        if (ref_values[-1] == "1"):
            ref_values = [float(ref_value) for ref_value in ref_values]
            ref_t = [ref_values[12], ref_values[13], ref_values[14]]
            ref_angle = MatrixToEuler(ref_values)
            break
    t_diff = math.sqrt(math.pow(ref_t[0]-fp_t[0],2) + math.pow(ref_t[1]-fp_t[1], 2) + math.pow(ref_t[2]-fp_t[2], 2))
    angle_diff = abs(ref_angle - fp_angle)
    return t_diff, angle_diff


def MatrixToEuler(values):
    rPosTheta = [0.0, 0.0, 0.0]
    if values[0] > 0.0:
        rPosTheta[1] = np.asin(values[8])
    else:
        rPosTheta[1] = np.pi - np.asin(values[8])
    C = np.cos(rPosTheta[1])
    if np.abs(C) > 0.005:
        trX = values[10] / C
        trY = -values[9] / C
        rPosTheta[0] = np.arctan2(trY, trX)
        trX = values[0]/C
        trY = -values[4]/C
        rPosTheta[2] = np.arctan2(trY, trX)
    else:
        rPosTheta[0] = 0.0
        trX = values[5]
        trY = values[1]
        rPosTheta[2] = np.arctan2(trY, trX)
    return math.degrees(rPosTheta[1])


def get_stats(collected_data, digits_of, const_name, constant, out_dir) :
    all_data = []

    for data_file in collected_data:
        data = np.atleast_2d(np.loadtxt(data_file))
        all_data.append(data)
    data = np.vstack(all_data)
    column = -1
    if(digits_of == "fixed_small_val"):
        column = 1
    elif digits_of == "fixed_val":
        column = 0

    digits = data[:, column]
    unique_digits = np.unique(digits)

    mean_file = f"{out_dir}/mean_{const_name}:{constant}_accuracy.dat"
    median_file = f"{out_dir}/median_{const_name}:{constant}_accuracy.dat"
    max_file = f"{out_dir}/max_{const_name}:{constant}_accuracy.dat"

    with open(mean_file, "w") as mean_dat, open(median_file, "w") as median_dat, open(max_file, "w") as max_dat:
        for digit in unique_digits:
            rows = data[digits == digit]
            errors = rows[:, 2:8]

            mean_dat.write(f"{rows[0, 0]}\t{rows[0, 1]}\t" + "\t".join(map(str, np.mean(errors, axis=0))) + "\n")
            median_dat.write(f"{rows[0, 0]}\t{rows[0, 1]}\t" + "\t".join(map(str, np.median(errors, axis=0))) + "\n")
            max_dat.write(f"{rows[0, 0]}\t{rows[0, 1]}\t" + "\t".join(map(str, np.max(errors, axis=0))) + "\n")

    return mean_file, median_file, max_file

def get_stable_accuracy(data_file, digits_of, threshold):
    data = np.atleast_2d(np.loadtxt(data_file))

    if(digits_of == "fixed_small_val"):
        digits = data[:, 1]
    elif digits_of == "fixed_val":
        digits = data[:, 0]
    dat_in_order = np.argsort(digits)
    digits = digits[dat_in_order]

    t_errors = data[dat_in_order, 2]
    r_errors = data[dat_in_order, 5]
    t_diffs = data[dat_in_order, 4]
    r_diffs = data[dat_in_order, 7]

    t_stable_index = get_stable_convergence(t_errors, threshold)
    r_stable_index = get_stable_convergence(r_errors, threshold)
    t_diff_stable_index = get_stable_convergence(t_diffs, threshold)
    r_diff_stable_index = get_stable_convergence(r_diffs, threshold)

    t_stable = digits[t_stable_index] if t_stable_index is not None else None
    r_stable = digits[r_stable_index] if r_stable_index is not None else None
    t_diff_stable = digits[t_diff_stable_index] if t_diff_stable_index is not None else None
    r_diff_stable = digits[r_diff_stable_index] if r_diff_stable_index is not None else None
    stable_points = [t_stable, r_stable, t_diff_stable, r_diff_stable]

    return stable_points

def get_stable_convergence(errors, threshold):
    final_error = errors[-1]

    for i in range(len(errors)):
        if all(abs(value - final_error) < threshold for value in errors[i:]):
            return i
    return None

if __name__ == "__main__":
    main()
