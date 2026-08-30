# StrainSolver toy tutorial

This folder provides a small, self-contained reproducibility test using the validated **100-kb** toy reference/BAM pair.

## 1. Bundled toy data

The repository includes:

```text
reference_genome/ref_toy.fasta
sample_bam/toy_sample.bam
sample_bam/toy_sample.bam.bai
```

The FASTA and BAM both use the contig `ref_toy:17767-117766` with length 100,000 bp. No additional data download is required.

## 2. Create and activate the Conda environment

From the repository root:

```bash
conda env create -f environment.yml
conda activate strainsolver
```

If the environment already exists, only the second command is needed.

## 3. Verify the reference coordinate system

```bash
samtools faidx tutorial/reference_genome/ref_toy.fasta
cut -f1,2 tutorial/reference_genome/ref_toy.fasta.fai
samtools view -H tutorial/sample_bam/toy_sample.bam | grep '^@SQ'
samtools idxstats tutorial/sample_bam/toy_sample.bam
```

Both the FASTA and BAM should report `ref_toy:17767-117766` and length `100000`.

## 4. Run every supported toy workflow

From the repository root:

```bash
bash tutorial/scripts/run_all_toy_modes.sh
```

The script creates the toy VCF and panel, then runs direct BAM, direct VCF, BAM-to-VCF, BAM+panel, VCF+panel, BAM-to-VCF+panel, and a Beta-Binomial BAM sensitivity analysis. Results are written under `tutorial/output/`.

## 5. Verify your results

The validated reference results are stored in:

```text
tutorial/reference_results.tsv
```

Run:

```bash
python tutorial/scripts/verify_toy_results.py
```

A successful run reports `PASS` for all seven workflows. The checker compares the number of retained sites, selected component count, `pi`, `alpha`, `phi`, `rho` when applicable, and BIC. Runtime is deliberately not checked because it depends on the computer and current system load.

Reference values are:

| Workflow | Sites | m | pi | alpha | phi | rho | BIC |
|---|---:|---:|---|---|---:|---:|---:|
| Direct BAM | 40 | 2 | 0.3953, 0.6047 | 0.4082, 0.5918 | 1.0364 | NA | 203.229 |
| User VCF | 40 | 2 | 0.4071, 0.5929 | 0.3562, 0.6438 | 0.9799 | NA | 197.402 |
| BAM -> VCF | 40 | 2 | 0.4071, 0.5929 | 0.3562, 0.6438 | 0.9799 | NA | 197.402 |
| BAM + panel | 38 | 2 | 0.4093, 0.5907 | 0.3247, 0.6753 | 1.0182 | NA | 187.387 |
| VCF + panel | 40 | 2 | 0.4071, 0.5929 | 0.3562, 0.6438 | 0.9799 | NA | 197.402 |
| BAM -> VCF + panel | 40 | 2 | 0.4071, 0.5929 | 0.3562, 0.6438 | 0.9799 | NA | 197.402 |
| Beta-Binomial BAM | 40 | 2 | 0.3979, 0.6021 | 0.4049, 0.5951 | 1.0448 | 0.0030 | 206.892 |

Values should agree to the displayed rounding when using the bundled data and documented analysis settings. Very small floating-point differences can occur across numerical-library versions.

## 6. Run only the panel-construction step

```bash
bash tutorial/scripts/make_toy_panel.sh
```

This creates:

```text
sample_vcf/toy_variants.vcf.gz
sample_vcf/toy_variants.vcf.gz.csi
panel/toy_panel.tsv
```
