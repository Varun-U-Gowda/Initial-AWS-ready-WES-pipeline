#!/usr/bin/env python3
"""
generate_signature.py — Build the 96-channel trinucleotide mutational
signature matrix + plot for the somatic PASS VCF, using SigProfilerMatrixGenerator
(Alexandrov Lab, the reference implementation behind COSMIC's SBS signature catalog).

Run inside a dedicated conda environment (see setup commands).
"""
from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as matGen

matrices = matGen.SigProfilerMatrixGeneratorFunc(
    project="Pt3",
    reference_genome="GRCh38",
    path_to_input_files="sigprofiler_input/",
    plot=True,
    exome=True,
)

print("Matrix generation complete. Output in sigprofiler_input/output/")
