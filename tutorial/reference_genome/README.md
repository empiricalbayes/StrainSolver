# Toy reference genome

This folder contains the reference FASTA used by the bundled StrainSolver tutorial:

```text
ref_toy.fasta
```

Reference contig:

```text
ref_toy:17767-117766
```

Length: 100,000 bp.

The matching tutorial BAM in `../sample_bam/` was aligned against this exact reference sequence and coordinate system. `run_all_toy_modes.sh` verifies the FASTA/BAM contig name and length before analysis.

A FASTA index (`.fai`) is generated locally when the tutorial is run and is intentionally not tracked by Git.
