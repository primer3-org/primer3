#!/usr/bin/env python3

import numpy as np
import re
import sys

def sortLoops(lines, fname):
    # calc_hairpin_loop() looks the loop bonuses up with bsearch(), so the
    # tables must be sorted by the loop in the order of base2int()
    # (A < C < G < T < N), like getTriloop()/getTetraloop() sort loaded
    # files. The lines may be in any order; a loop given twice is an error.
    order = "ACGTN"
    lines = sorted(lines, key=lambda l: [order.find(c) for c in l.split()[0]])
    for i in range(1, len(lines)):
        if lines[i].split()[0] == lines[i - 1].split()[0]:
            sys.exit(f"Duplicate entry {lines[i].split()[0]} in {fname}")
    return lines

def cleanString(data):
    # Remove comments and empty lines
    data = re.sub("#[^\n]*\n?", "", data)
    data = re.sub("\n\t+", "\n", data)
    data = re.sub("\n +", "\n", data)
    data = re.sub("\n\n+", "\n", data)
    data = re.sub("^\n", "", data)
    data = re.sub("\n$", "", data)
    return data.split("\n")

def removeFirstColumn(data):
    for i in range(0, len(data)):
        data[i] = re.sub("^[ACTGN_ \t]*", "", data[i])
    return data

outstr = "#include <math.h>\n"
outstr += "#include <stdio.h>\n"
outstr += "#include \"thal.h\"\n\n"

infile = open("./primer3_config/stack.ds", "r", encoding="utf-8-sig")
stack_ds_values = cleanString(infile.read())
stack_ds_values = removeFirstColumn(stack_ds_values)
infile.close()
infile = open("./primer3_config/stack.dh", "r", encoding="utf-8-sig")
stack_dh_values = cleanString(infile.read())
stack_dh_values = removeFirstColumn(stack_dh_values)
infile.close()
infile = open("./primer3_config/tstack2.ds", "r", encoding="utf-8-sig")
tstack2_ds_values = cleanString(infile.read())
tstack2_ds_values = removeFirstColumn(tstack2_ds_values)
infile.close()
infile = open("./primer3_config/tstack2.dh", "r", encoding="utf-8-sig")
tstack2_dh_values = cleanString(infile.read())
tstack2_dh_values = removeFirstColumn(tstack2_dh_values)
infile.close()
infile = open("./primer3_config/stackmm.ds", "r", encoding="utf-8-sig")
stackmm_ds_values = cleanString(infile.read())
stackmm_ds_values = removeFirstColumn(stackmm_ds_values)
infile.close()
infile = open("./primer3_config/stackmm.dh", "r", encoding="utf-8-sig")
stackmm_dh_values = cleanString(infile.read())
stackmm_dh_values = removeFirstColumn(stackmm_dh_values)
infile.close()
infile = open("./primer3_config/loops.dh", "r", encoding="utf-8-sig")
loops_dh_values = cleanString(infile.read())
infile.close()
infile = open("./primer3_config/loops.ds", "r", encoding="utf-8-sig")
loops_ds_values = cleanString(infile.read())
infile.close()
infile = open("./primer3_config/dangle.dh", "r", encoding="utf-8-sig")
dangle_dh_values = cleanString(infile.read())
dangle_dh_values = removeFirstColumn(dangle_dh_values)
infile.close()
infile = open("./primer3_config/dangle.ds", "r", encoding="utf-8-sig")
dangle_ds_values = cleanString(infile.read())
dangle_ds_values = removeFirstColumn(dangle_ds_values)
infile.close()
infile = open("./primer3_config/triloop.ds", "r", encoding="utf-8-sig")
triloop_ds_values = cleanString(infile.read())
infile.close()
infile = open("./primer3_config/triloop.dh", "r", encoding="utf-8-sig")
triloop_dh_values = cleanString(infile.read())
infile.close()
infile = open("./primer3_config/tetraloop.ds", "r", encoding="utf-8-sig")
tetraloop_ds_values = cleanString(infile.read())
infile.close()
infile = open("./primer3_config/tetraloop.dh", "r", encoding="utf-8-sig")
tetraloop_dh_values = cleanString(infile.read())
infile.close()
# The values are read by their position, so a line too many would put all
# values behind it at the wrong place
for values, number, fname in ((stack_ds_values, 256, "stack.ds"),
                              (stack_dh_values, 256, "stack.dh"),
                              (stackmm_ds_values, 256, "stackmm.ds"),
                              (stackmm_dh_values, 256, "stackmm.dh"),
                              (tstack2_ds_values, 256, "tstack2.ds"),
                              (tstack2_dh_values, 256, "tstack2.dh"),
                              (dangle_ds_values, 128, "dangle.ds"),
                              (dangle_dh_values, 128, "dangle.dh"),
                              (loops_ds_values, 30, "loops.ds"),
                              (loops_dh_values, 30, "loops.dh")):
    if len(values) != number:
        sys.exit(f"{fname} must have {number} lines with values, found {len(values)}")
# readLoop() in thal_params.c skips the size and reads the lines in their
# order, so they must be sorted by size
for values, fname in ((loops_ds_values, "loops.ds"), (loops_dh_values, "loops.dh")):
    for n, line in enumerate(values, start=1):
        if int(line.split("\t")[0]) != n:
            sys.exit(f"{fname}: line {n} with values must be for loop size {n}")
triloop_ds_values = sortLoops(triloop_ds_values, "triloop.ds")
triloop_dh_values = sortLoops(triloop_dh_values, "triloop.dh")
tetraloop_ds_values = sortLoops(tetraloop_ds_values, "tetraloop.ds")
tetraloop_dh_values = sortLoops(tetraloop_dh_values, "tetraloop.dh")
# A loop with its closing pair has 5 (triloop) or 6 (tetraloop) bases,
# as readLoopBonus() in thal_params.c checks; a shorter key would be padded
# with 0, which is A, in the C initializer
for values, key_len, fname in ((triloop_ds_values, 5, "triloop.ds"),
                               (triloop_dh_values, 5, "triloop.dh"),
                               (tetraloop_ds_values, 6, "tetraloop.ds"),
                               (tetraloop_dh_values, 6, "tetraloop.dh")):
    for l in values:
        if len(l.split()[0]) != key_len:
            sys.exit(f"Illegal loop length in {fname}: {l}")
# calc_hairpin_loop() searches the .ds and the .dh table of a loop type with
# the same count, so both must have the same loops (compared after
# sorting, the lines may be in any order)
for ds, dh, name in ((triloop_ds_values, triloop_dh_values, "triloop"),
                     (tetraloop_ds_values, tetraloop_dh_values, "tetraloop")):
    if [l.split()[0] for l in ds] != [l.split()[0] for l in dh]:
        sys.exit(f"{name}.ds and {name}.dh must have the same loops")


stack_ds = np.zeros((5,5,5,5), dtype=float)
stack_dh = np.zeros((5,5,5,5), dtype=float)
stackmm_ds = np.zeros((5,5,5,5), dtype=float)
stackmm_dh = np.zeros((5,5,5,5), dtype=float)
tstack2_ds = np.zeros((5,5,5,5), dtype=float)
tstack2_dh = np.zeros((5,5,5,5), dtype=float)
dangle3_ds = np.zeros((5,5,5), dtype=float)
dangle3_dh = np.zeros((5,5,5), dtype=float)
dangle5_ds = np.zeros((5,5,5), dtype=float)
dangle5_dh = np.zeros((5,5,5), dtype=float)


# The rules for N and inf are the same as in getStack(), getStackmm(),
# getTstack2() and getDangle() in thal_params.c: change both together, otherwise
# built-in and loaded tables differ.
idx = 0
for i in range(5):
    for j in range(5):
        for k in range(5):
            for l in range(5):
                if 4 in [i, k]:
                    tstack2_ds[i][j][k][l] = -1.0
                    tstack2_dh[i][j][k][l] = float('inf')
                elif 4 in [j, l]:
                    tstack2_ds[i][j][k][l] = 0.00000000001
                    tstack2_dh[i][j][k][l] = 0.0
                else:
                    tstack2_ds[i][j][k][l] = float(tstack2_ds_values[idx])
                    tstack2_dh[i][j][k][l] = float(tstack2_dh_values[idx])
                    if float('inf') in [tstack2_ds[i][j][k][l], tstack2_dh[i][j][k][l]]:
                        tstack2_ds[i][j][k][l] = -1.0
                        tstack2_dh[i][j][k][l] = float('inf')

                if 4 in [i, j, k, l]:
                    stack_ds[i][j][k][l] = -1.0
                    stack_dh[i][j][k][l] = float('inf')
                    stackmm_ds[i][j][k][l] = -1.0
                    stackmm_dh[i][j][k][l] = float('inf')
                else:
                    stack_ds[i][j][k][l] = float(stack_ds_values[idx])
                    stack_dh[i][j][k][l] = float(stack_dh_values[idx])
                    stackmm_ds[i][j][k][l] = float(stackmm_ds_values[idx])
                    stackmm_dh[i][j][k][l] = float(stackmm_dh_values[idx])
                    idx += 1
                    if float('inf') in [stack_ds[i][j][k][l], stack_dh[i][j][k][l]]:
                        stack_ds[i][j][k][l] = -1.0
                        stack_dh[i][j][k][l] = float('inf')
                    if float('inf') in [stackmm_ds[i][j][k][l], stackmm_dh[i][j][k][l]]:
                        stackmm_ds[i][j][k][l] = -1.0
                        stackmm_dh[i][j][k][l] = float('inf')

idx = 0
for i in range(5):
    for j in range(5):
        for k in range(5):
            if 4 in [i, j, k]:
                dangle3_ds[i][k][j] = -1.0
                dangle3_dh[i][k][j] = float('inf')
                dangle5_ds[i][j][k] = -1.0
                dangle5_dh[i][j][k] = float('inf')
            else:
                dangle3_ds[i][k][j] = float(dangle_ds_values[idx])
                dangle3_dh[i][k][j] = float(dangle_dh_values[idx])
                dangle5_ds[i][j][k] = float(dangle_ds_values[idx+64])
                dangle5_dh[i][j][k] = float(dangle_dh_values[idx+64])
                idx += 1
                if float('inf') in [dangle3_ds[i][k][j], dangle3_dh[i][k][j]]:
                    dangle3_ds[i][k][j] = -1.0
                    dangle3_dh[i][k][j] = float('inf')
                if float('inf') in [dangle5_ds[i][j][k], dangle5_dh[i][j][k]]:
                    dangle5_ds[i][j][k] = -1.0
                    dangle5_dh[i][j][k] = float('inf')




stack_ds = stack_ds.flatten()
stack_dh = stack_dh.flatten()
tstack2_ds = tstack2_ds.flatten()
tstack2_dh = tstack2_dh.flatten()
stackmm_ds = stackmm_ds.flatten()
stackmm_dh = stackmm_dh.flatten()
dangle3_ds = dangle3_ds.flatten()
dangle3_dh = dangle3_dh.flatten()
dangle5_ds = dangle5_ds.flatten()
dangle5_dh = dangle5_dh.flatten()



# Each numeric table is written twice: the table that thal uses, which
# get_thermodynamic_values() overwrites when a parameter set is loaded,
# and a constant copy of the built-in values, from which
# thal_restore_default_values() in thal_params.c restores it.
def with_defaults(tables):
    defaults = []
    for decl, values in tables:
        name = decl[len("double "):]
        defaults.append(["static const double default" + name[0].upper() + name[1:], values])
    return tables + defaults

matrices_5_5_5_5 = []
matrices_5_5_5_5.append(["double stackEntropies[5][5][5][5]", stack_ds])
matrices_5_5_5_5.append(["double stackEnthalpies[5][5][5][5]", stack_dh])
matrices_5_5_5_5.append(["double stackmmEntropies[5][5][5][5]", stackmm_ds])
matrices_5_5_5_5.append(["double stackmmEnthalpies[5][5][5][5]", stackmm_dh])
matrices_5_5_5_5.append(["double tstack2Entropies[5][5][5][5]", tstack2_ds])
matrices_5_5_5_5.append(["double tstack2Enthalpies[5][5][5][5]", tstack2_dh])

matrices_5_5_5 = []
matrices_5_5_5.append(["double dangleEntropies3[5][5][5]", dangle3_ds])
matrices_5_5_5.append(["double dangleEnthalpies3[5][5][5]", dangle3_dh])
matrices_5_5_5.append(["double dangleEntropies5[5][5][5]", dangle5_ds])
matrices_5_5_5.append(["double dangleEnthalpies5[5][5][5]", dangle5_dh])

# 6.9 and 2200.0 are AT_S and AT_H in thal_params.c, which are used when a
# parameter set is loaded: change both together.
outstr += "double atpS[5][5] = {"
for i in range(5):
    outstr += "\n\t{"
    for j in range(5):
        if ((i == 0) and (j == 3)) or ((i == 3) and (j == 0)):
            outstr += "6.9"
        else:
            outstr += "0.00000000001"
        if j != 4:
            outstr += ", "
    outstr += "}"
    if i != 4:
        outstr += ","
outstr += "};\n\n"

outstr += "double atpH[5][5] = {"
for i in range(5):
    outstr += "\n\t{"
    for j in range(5):
        if ((i == 0) and (j == 3)) or ((i == 3) and (j == 0)):
            outstr += "2200.0"
        else:
            outstr += "0.0"
        if j != 4:
            outstr += ", "
    outstr += "}"
    if i != 4:
        outstr += ","
outstr += "};\n\n"

for mat in with_defaults(matrices_5_5_5_5):
    outstr += mat[0] + " = {\n\t"
    idx = 0
    for i in range(5):
        outstr += "{"
        for j in range(5):
            outstr += "{"
            for k in range(5):
                outstr += "{"
                for l in range(5):
                    if mat[1][idx] == float('inf'):
                        outstr += "_INFINITY"
                    else:
                        outstr += str(mat[1][idx])
                    idx += 1
                    if l != 4:
                        outstr += ", "
                outstr += "}"
                if k != 4:
                    outstr += ",\n\t"
            outstr += "}"
            if j != 4:
                outstr += ",\n\n\t"
        outstr += "}"
        if i != 4:
            outstr += ",\n\n\t"
    outstr += "};\n\n"

for mat in with_defaults(matrices_5_5_5):
    outstr += mat[0] + " = {\n\t"
    idx = 0
    for i in range(5):
        outstr += "{"
        for j in range(5):
            outstr += "{"
            for k in range(5):
                if mat[1][idx] == float('inf'):
                    outstr += "_INFINITY"
                else:
                    outstr += str(mat[1][idx])
                idx += 1
                if k != 4:
                    outstr += ", "
            outstr += "}"
            if j != 4:
                outstr += ",\n\t"
        outstr += "}"
        if i != 4:
            outstr += ",\n\n\t"
    outstr += "};\n\n"

bulge_loop_ds = np.zeros(30, dtype=float)
internal_loop_ds = np.zeros(30, dtype=float)
hairpin_loop_ds = np.zeros(30, dtype=float)
bulge_loop_dh = np.zeros(30, dtype=float)
internal_loop_dh = np.zeros(30, dtype=float)
hairpin_loop_dh = np.zeros(30, dtype=float)

for line in loops_dh_values:
    values = line.split("\t")
    idx = int(values[0]) -1
    internal_loop_dh[idx] = float(values[1])
    bulge_loop_dh[idx] = float(values[2])
    hairpin_loop_dh[idx] = float(values[3])

for line in loops_ds_values:
    values = line.split("\t")
    idx = int(values[0]) -1
    internal_loop_ds[idx] = float(values[1])
    bulge_loop_ds[idx] = float(values[2])
    hairpin_loop_ds[idx] = float(values[3])

loops_30 = []
loops_30.append(["double internalLoopEntropies[30]", internal_loop_ds])
loops_30.append(["double internalLoopEnthalpies[30]", internal_loop_dh])
loops_30.append(["double bulgeLoopEntropies[30]", bulge_loop_ds])
loops_30.append(["double bulgeLoopEnthalpies[30]", bulge_loop_dh])
loops_30.append(["double hairpinLoopEntropies[30]", hairpin_loop_ds])
loops_30.append(["double hairpinLoopEnthalpies[30]", hairpin_loop_dh])

for loop in with_defaults(loops_30):
    outstr += loop[0] + " = {"
    for i in range(len(loop[1])):
        if i % 5 == 0:
            outstr += "\n\t"
        if loop[1][i] == float('inf'):
            outstr += "_INFINITY"
        else:
            outstr += str(loop[1][i])
        if i != len(loop[1]) - 1:
            outstr += ", "
    outstr += "};\n\n"

outstr += f"int numTriloops = {len(triloop_dh_values)};\n"
outstr += f"int numTetraloops = {len(tetraloop_dh_values)};\n"

bases = ['A', 'C', 'G', 'T']

outstr += "struct triloop defaultTriloopEntropies[] = {\n"
for i in range(len(triloop_ds_values)):
    line = triloop_ds_values[i].split("\t")
    outstr += "\t{{"
    for j in range(len(line[0])):
        outstr += f"{bases.index(line[0][j])}"
        if j != len(line[0]) - 1:
            outstr += ","
    outstr += "}, " + line[1] + "}"
    if i != len(triloop_ds_values) - 1:
        outstr += ","
    else:
        outstr += "};\n"
    outstr += "\n"

outstr += "struct triloop defaultTriloopEnthalpies[] = {\n"
for i in range(len(triloop_dh_values)):
    line = triloop_dh_values[i].split("\t")
    outstr += "\t{{"
    for j in range(len(line[0])):
        outstr += f"{bases.index(line[0][j])}"
        if j != len(line[0]) - 1:
            outstr += ","
    outstr += "}, " + line[1] + "}"
    if i != len(triloop_dh_values) - 1:
        outstr += ","
    else:
        outstr += "};\n"
    outstr += "\n"

outstr += "struct tetraloop defaultTetraloopEntropies[] = {\n"
for i in range(len(tetraloop_ds_values)):
    line = tetraloop_ds_values[i].split("\t")
    outstr += "\t{{"
    for j in range(len(line[0])):
        outstr += f"{bases.index(line[0][j])}"
        if j != len(line[0]) - 1:
            outstr += ","
    outstr += "}, " + line[1] + "}"
    if i != len(tetraloop_ds_values) - 1:
        outstr += ","
    else:
        outstr += "};\n"
    outstr += "\n"

outstr += "struct tetraloop defaultTetraloopEnthalpies[] = {\n"
for i in range(len(tetraloop_dh_values)):
    line = tetraloop_dh_values[i].split("\t")
    outstr += "\t{{"
    for j in range(len(line[0])):
        outstr += f"{bases.index(line[0][j])}"
        if j != len(line[0]) - 1:
            outstr += ","
    outstr += "}, " + line[1] + "}"
    if i != len(tetraloop_dh_values) - 1:
        outstr += ","
    else:
        outstr += "};\n"
    outstr += "\n"

outstr += "struct triloop *triloopEntropies = defaultTriloopEntropies;\n"
outstr += "struct triloop *triloopEnthalpies = defaultTriloopEnthalpies;\n"
outstr += "struct tetraloop *tetraloopEntropies = defaultTetraloopEntropies;\n"
outstr += "struct tetraloop *tetraloopEnthalpies = defaultTetraloopEnthalpies;\n"

comment_str = """/*
This file is created by thal_default_params_create.py. Modify that script, not this file.
requires python3, python3-numpy
run "python3 thal_default_params_create.py" to regenerate this file.

Globals initialized in this file:
double atpS[5][5]; AT penalty 
double atpH[5][5];  AT penalty 
int numTriloops;  number of entries in each triloop table
int numTetraloops;  number of entries in each tetraloop table
double dangleEntropies3[5][5][5]; thermodynamic parameters for 3' dangling ends
double dangleEnthalpies3[5][5][5];  ther params for 3' dangling ends 
double dangleEntropies5[5][5][5];   ther params for 5' dangling ends 
double dangleEnthalpies5[5][5][5];  ther params for 5' dangling ends 
double stackEntropies[5][5][5][5];  ther params for perfect match pairs 
double stackEnthalpies[5][5][5][5];  ther params for perfect match pairs 
double stackmmEntropies[5][5][5][5]; pair and single mismatch (stackmm)
double stackmmEnthalpies[5][5][5][5];  pair and single mismatch (stackmm)
double internalLoopEntropies[30];  internal loop params according to length of the loop 
double bulgeLoopEntropies[30];  bulge loop params according to length of the loop 
double hairpinLoopEntropies[30];  hairpin loop params according to length of the loop
double internalLoopEnthalpies[30];  same as internalLoopEntropies but values of enthalpy 
double bulgeLoopEnthalpies[30];  same as bulgeLoopEntropies but values of enthalpy 
double hairpinLoopEnthalpies[30];  same as hairpinLoopEntropies but values of enthalpy 
double tstack2Entropies[5][5][5][5];  mismatch at a helix end or loop edge
double tstack2Enthalpies[5][5][5][5];  mismatch at a helix end or loop edge
struct triloop* triloopEntropies;  ther penalties for given triloop seq-s 
struct triloop* triloopEnthalpies;  ther penalties for given triloop seq-s 
struct tetraloop* tetraloopEntropies;  ther penalties for given tetraloop seq-s 
struct tetraloop* tetraloopEnthalpies;  ther penalties for given tetraloop seq-s 
static const double default...: constant copies of the built-in values of the
  double tables, from which thal_restore_default_values() restores them
struct triloop default...[], struct tetraloop default...[]: the built-in loop
  tables, to which destroy_thal_structures() returns
*/\n\n"""

outfile = open("thal_default_params.h", "w+", encoding="ascii", newline="\n")
outfile.write(comment_str)
outfile.write(outstr)
outfile.close()