# StrainSolver command examples

These shell scripts are templates for the major StrainSolver workflows. Edit the path variables at the top of each file before running.

1. `01_bam.sh` — direct BAM analysis
2. `02_vcf.sh` — user-provided VCF/BCF analysis
3. `03_bam_to_vcf.sh` — BAM -> internally generated VCF -> StrainSolver
4. `04_bam_panel.sh` — direct BAM restricted to an SNP panel
5. `05_vcf_panel.sh` — user-provided VCF restricted to an SNP panel
6. `06_bam_to_vcf_panel.sh` — generated VCF restricted to an SNP panel
7. `07_beta_binomial.sh` — Beta-Binomial sensitivity analysis

The examples use the manuscript analysis settings explicitly:

```text
--criterion bic
--max_k 4
--min_threshold 0.05
--alt_frac_threshold 0.10
--init_method jenks
```

For a fully runnable version of these workflows using bundled data, run:

```bash
bash tutorial/scripts/run_all_toy_modes.sh
python tutorial/scripts/verify_toy_results.py
```

Validated numerical reference values are stored in `tutorial/reference_results.tsv`.
