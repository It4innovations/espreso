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



basedir = "benchmarks/trsm_split_factor_new"
datestr = sorted(os.listdir(basedir + "/results/"))[-1]

if len(sys.argv) > 1:
    datestr = sys.argv[1]

resultsdir = basedir + "/results/" + datestr

print("summarizing results from '" + resultsdir + "'")

domain_sizes = ["3","4","5","6","8","10","13","16","20","25","32","40"]
schurs = ["tria", "tria", "manual"]
versions = ["old", "new", "none"]

output = io.StringIO()

output.write(";domain_size")
for ds in domain_sizes:
    output.write(";" + ds)
output.write("\n")

output.write(";domain_dofs")
for ds in domain_sizes:
    d = int(ds)
    d = d + 1
    d = d * d * d
    output.write(";" + str(d))
output.write("\n")

for idx in range(3):
    version = versions[idx]
    schur = schurs[idx]
    output.write(schur)
    output.write(";")
    output.write(version)
    for ds in domain_sizes:
        lines = read_file_to_string(resultsdir + "/out_" + schur + "_" + version + "_" + ds + ".txt").split("\n")
        domain_count_line = [l for l in lines if "DOMAINS                  :" in l][0]
        domain_count_str = domain_count_line[30:42].replace(" ", "")
        domain_count = float(domain_count_str)
        update_time_lines = [l for l in lines if "finishd 'TotalFETIExplicitGeneralSchurGpu::update'" in l]
        update_time_str = update_time_lines[-1][100:-3].replace(" ", "") if (len(update_time_lines) > 1) else "nan"
        update_time = float(update_time_str)
        update_time_per_subdomain = update_time / domain_count
        output.write(";" + str(update_time_per_subdomain))
    output.write("\n")
    
write_string_to_file(basedir + "/results/" + datestr + ".csv", output.getvalue())
