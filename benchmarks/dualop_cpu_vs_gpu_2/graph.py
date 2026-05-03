#!/usr/bin/env python3

import sys
import os
import io
import csv
import math
import mytikzplot



def read_csv_to_arrays(file_path):
    rows = []
    with open(file_path, 'r') as file:
        csv_reader = csv.reader(file, delimiter=";")
        rows = [row for row in csv_reader]
        return rows



basedir = "benchmarks/dualop_cpu_vs_gpu_2"
datestr = sorted([f for f in os.listdir(basedir + "/results/") if os.path.isfile(basedir + "/results/" + f) and ".csv" in f])[-1][:-4]

if len(sys.argv) > 1:
    datestr = sys.argv[1]

csv_file = basedir + "/results/" + datestr + ".csv"
csv_data_all = read_csv_to_arrays(csv_file)
csv_data = csv_data_all[1:]

print("summarizing results from '" + csv_file + "'")

domain_dofs_col = 1
update_impl_cpu_col = 2
apply_impl_cpu_col = 3
update_expl_gpu_col = 4
apply_expl_gpu_col = 5

tp = mytikzplot.tikzplotter()

niters_min = 1
niters_max = 10000
niters_count = 100
xs = range(0,niters_count+1)
xs = [x / niters_count for x in xs]
xs = [x * (math.log(niters_max) - math.log(niters_min)) for x in xs]
xs = [x + math.log(niters_min) for x in xs]
xs = [math.exp(x) for x in xs]

miny = float("inf")
maxy = 0.0

for row in csv_data:
    ndofs = row[domain_dofs_col]
    time_update_impl_cpu = float(row[update_impl_cpu_col])
    time_apply_impl_cpu = float(row[apply_impl_cpu_col])
    time_update_expl_gpu = float(row[update_expl_gpu_col])
    time_apply_expl_gpu = float(row[apply_expl_gpu_col])
    
    ys_ic = [time_update_impl_cpu + x * time_apply_impl_cpu for x in xs]
    ys_eg = [time_update_expl_gpu + x * time_apply_expl_gpu for x in xs]
    better_ic = [y_ic < y_eg for y_ic,y_eg in zip(ys_ic,ys_eg)]
    better_eg = [y_ic >= y_eg for y_ic,y_eg in zip(ys_ic,ys_eg)]

    pairs_ic = [(x,y_ic) for x,y_ic,y_eg in zip(xs,ys_ic,ys_eg) if y_ic < y_eg]
    pairs_eg = [(x,y_eg) for x,y_ic,y_eg in zip(xs,ys_ic,ys_eg) if y_ic >= y_eg]

    xs_ic,ys_ic = map(list, zip(*pairs_ic)) if len(pairs_ic) > 0 else ([],[])
    xs_eg,ys_eg = map(list, zip(*pairs_eg)) if len(pairs_eg) > 0 else ([],[])

    miny = min([miny, min(ys_ic) if len(ys_ic) > 0 else miny, min(ys_eg) if len(ys_eg) > 0 else miny])
    maxy = max([maxy, max(ys_ic) if len(ys_ic) > 0 else maxy, max(ys_eg) if len(ys_eg) > 0 else maxy])

    tp.add_line(mytikzplot.line(xs_ic, ys_ic, "cyan", "--", None, "Implicit CPU"))
    tp.add_line(mytikzplot.line(xs_eg, ys_eg, "green", "-", None, "Explicit GPU"))
    tp.add_text(mytikzplot.textbox(ndofs + " DOFs", xs[-1] * 1.1, ys_eg[-1] if len(ys_eg) > 0 else ys_ic[-1]))

tp.set_bounds(0.5, 5 * niters_max, 0.5 * miny, 2 * maxy)
tp.logx = 10
tp.logy = 10
tp.xlabel = "Number of iterations"
tp.ylabel = "Step time per subdomain [ms]"
tp.save(basedir + "/results/" + datestr + ".tex")
