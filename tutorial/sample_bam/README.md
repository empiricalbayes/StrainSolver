# Toy BAM

This folder contains the BAM and BAM index used by the bundled StrainSolver tutorial:

```text
toy_sample.bam
toy_sample.bam.bai
```

The BAM reference header is:

```text
SN:ref_toy:17767-117766
LN:100000
```

It matches `../reference_genome/ref_toy.fasta`.

The BAM intentionally has no `@RG/SM` sample name. This exercises StrainSolver's generated-VCF fallback behavior: the BAM filename stem is used, so the VCF sample is named `toy_sample`.
