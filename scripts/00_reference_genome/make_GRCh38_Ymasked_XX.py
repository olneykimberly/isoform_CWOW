#!/usr/bin/env python3
"""Build the GRCh38 female (XX) reference: every A/C/G/T of chrY set to N; all other contigs copied unchanged.
Usage: python make_GRCh38_Ymasked_XX.py <input primary assembly .fa> <output .fa>   (make_GRCh38_Ymasked_XX.slurm)
"""
import re
import sys

filepath, out = sys.argv[1:3]
newFile = open(out, "w")

with open(filepath, 'r') as oldFile:
    checkpoint1 = False  # checkpoint is false to begin with, only true when hits the Y chr
    for line in oldFile:  # loop through lines in fasta file
        if line.startswith(">chrY"):
            checkpoint1 = True  # checkpoint1 is true when you reach the Y chr
        elif line.startswith(">"):
            checkpoint1 = False  # turn off replacements for other chromosomes

        if checkpoint1:
            newLine = re.sub(r"[ACGT]", "N", line)  # modify line
        else:
            newLine = line  # don't modify line
        newFile.write(newLine)
newFile.close()
