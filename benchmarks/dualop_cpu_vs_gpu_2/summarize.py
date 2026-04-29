#!/usr/bin/env python3

import sys
import os
import io



def read_file_to_string(file_path):
    try:
        with open(file_path, 'r') as file:
            return file.read()
    except FileNotFoundError:
        print("could not open file " + file_path)
        sys.exit(2)

def write_string_to_file(file_path, str):
    try:
        with open(file_path, 'w') as file:
            file.write(str)
    except FileNotFoundError:
        print("could not open file " + file_path)
        sys.exit(3)



basedir = "benchmarks/dualop_cpu_vs_gpu_2"
datestr = sorted([d for d in os.listdir(basedir + "/results/") if os.path.isdir(basedir + "/results/" + d)])[-1]

if len(sys.argv) > 1:
    datestr = sys.argv[1]

resultsdir = basedir + "/results/" + datestr

print("summarizing results from '" + resultsdir + "'")

domain_sizes = ["3","4","5","6","8","10","13","16","20","25","32","40"]
approaches = ["IMPLICITCPU", "EXPLICITGPU"]
update_greps = ["finishd 'TotalFETIImplicitGeneralSparseSolverCpu::update'", "finishd 'TotalFETIExplicitGeneralSchurGpu::update'"]
apply_greps = ["finishd 'TotalFETIImplicitGeneralSparseSolverCpu::apply (vector)'", "finishd 'TotalFETIExplicitGeneralSchurGpu::apply (vector)'"]

output = io.StringIO()

output.write("domain_size;domain_dofs;update_impl_cpu;apply_impl_cpu;update_expl_gpu;apply_expl_gpu\n")

for ds in domain_sizes:
    output.write(ds)
    d = int(ds)+1
    dd = d*d*d
    output.write(";")
    output.write(str(dd))
    for approach_idx in range(len(approaches)):
        approach = approaches[approach_idx]
        lines = read_file_to_string(resultsdir + "/out_" + approach + "_" + ds + ".txt").split("\n")
        domain_count_line = [l for l in lines if "DOMAINS                  :" in l][0]
        domain_count_str = domain_count_line[30:42].replace(" ", "")
        domain_count = float(domain_count_str)

        update_time_lines = [l for l in lines if update_greps[approach_idx] in l]
        update_time_str = update_time_lines[-1][100:-3].replace(" ", "")
        update_time = float(update_time_str)
        update_time_per_subdomain = update_time / domain_count
        output.write(";" + str(update_time_per_subdomain))

        apply_time_lines = [l for l in lines if apply_greps[approach_idx] in l][2:]
        apply_time_strs = [l[100:-3].replace(" ", "") for l in apply_time_lines]
        apply_times = [float(s) for s in apply_time_strs]
        apply_time_avg = sum(apply_times) / len(apply_times)
        apply_time_per_subdomain = apply_time_avg / domain_count
        output.write(";" + str(apply_time_per_subdomain))
    output.write("\n")
    
write_string_to_file(basedir + "/results/" + datestr + ".csv", output.getvalue())
