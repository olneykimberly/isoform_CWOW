#!/usr/bin/python3
import re

filepath = "GRCh38.primary_assembly.genome.fa"
newFile = open("GRCh38_Ymasked_XX.fa","w+")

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
