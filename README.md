# StrainSolver

StrainSolver is a constrained finite-mixture framework for estimating microbial strain composition from allele-count data. The current implementation supports **BAM**, **VCF/BCF**, and **predefined SNP-panel** workflows and can fit either the original constrained **Binomial** model or an optional common-dispersion **Beta-Binomial** extension.

The canonical executable is:

```text
scripts/strainsolver.py
```

## Main features

- BAM input with whole-reference polymorphic-site discovery
- VCF/VCF.GZ/BCF input using `FORMAT/AD` allele depths
- Optional predefined SNP panels with either BAM or VCF input
- Optional BAM -> VCF preprocessing with BCFtools
- Constrained Binomial mixture with both `sum(pi)=1` and `sum(alpha)=1`
- Optional common-rho Beta-Binomial observation model
- Sequential information-criterion model selection
- BIC, AIC, AICc, and ICL output
- Residual-dispersion diagnostic `phi`
- Beta-Binomial dispersion estimate `rho`
- Per-sample runtime reporting
- Reuse of previously generated polymorphic-site files when available

## Repository layout

The recommended repository layout is:

```text
StrainSolver/
├── README.md
├── LICENSE
├── environment.yml
├── requirements.txt
├── scripts/
│   └── strainsolver.py
├── panel/
│   ├── tbtyper_targets_NC000962.tsv
│   └── README.md
├── examples/
│   ├── 01_bam.sh
│   ├── 02_vcf.sh
│   ├── 03_bam_to_vcf.sh
│   ├── 04_bam_panel.sh
│   ├── 05_vcf_panel.sh
│   ├── 06_bam_to_vcf_panel.sh
│   └── 07_beta_binomial.sh
├── docs/
│   └── StrainSolver_User_Guide.tex
└── tutorial/
    ├── README.md
    ├── reference_genome/
    │   └── ref_toy.fasta
    ├── sample_bam/
    │   ├── toy_sample.bam
    │   └── toy_sample.bam.bai
    ├── sample_vcf/
    ├── panel/
    └── scripts/
        ├── make_toy_panel.sh
        ├── run_all_toy_modes.sh
        └── verify_toy_results.py
```

The FASTA, BAM/VCF, and panel must use the **same reference coordinate system and contig naming**. The bundled tutorial BAM/FASTA pair is the validated matching 100-kb pair.

The `examples/` scripts provide editable command templates for each supported workflow.

## Installation

A Conda environment is recommended. The repository includes `environment.yml`, so the simplest setup is:

```bash
conda env create -f environment.yml
conda activate strainsolver
```

Alternatively, create the environment manually:

```bash
conda create -n strainsolver python=3.10 -y
conda activate strainsolver

conda install -c conda-forge \
  numpy scipy biopython jenkspy scikit-learn -y

conda install -c bioconda \
  pysam samtools bcftools -y
```

`bcftools` is required only when using `--preprocess_vcf` or when creating VCFs externally for testing/tutorial purposes.

Verify the Python dependencies:

```bash
python - <<'PY'
import numpy, scipy, pysam, jenkspy
from Bio import SeqIO
from sklearn.cluster import KMeans
print("StrainSolver dependencies imported successfully")
PY
```

## Basic command structure

Define the executable once:

```bash
SCRIPT_DIR=/path/to/StrainSolver/scripts
STRAINSOLVER="$SCRIPT_DIR/strainsolver.py"
```

All runs require:

```text
--genome_file
--output_root
--genome_name
```

and exactly one input directory:

```text
--bam_file_loc
```

or

```text
--vcf_file_loc
```

## Recommended analysis settings used in the manuscript

The manuscript analyses use:

```bash
--criterion bic \
--max_k 4 \
--min_threshold 0.05 \
--alt_frac_threshold 0.10 \
--init_method jenks
```

These values are specified explicitly in the examples below for reproducibility.

> **Note:** the current program defaults are `--min_threshold 0.01` and `--alt_frac_threshold 0.05`. Specify the manuscript values explicitly when reproducing the reported analyses.

---

# Input workflows

## 1. Direct BAM mode

Use this when you have sorted, indexed BAM files and want StrainSolver to discover polymorphic sites directly from the BAM.

```bash
python "$STRAINSOLVER" \
  --genome_file /path/to/reference.fasta \
  --bam_file_loc /path/to/bam_folder \
  --output_root /path/to/results_bam \
  --genome_name NC_000962.3 \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

Requirements:

- BAM files must be sorted.
- BAM index files (`.bai`) must be available.
- The BAM reference contig must match the FASTA contig supplied with `--genome_name`.

If `<sample_output>/polymorphic_sites.txt` already exists, StrainSolver reuses it instead of repeating whole-reference pileup.

---

## 2. User-provided VCF mode

Use this when allele depths have already been called into a VCF/VCF.GZ/BCF file.

```bash
python "$STRAINSOLVER" \
  --genome_file /path/to/reference.fasta \
  --vcf_file_loc /path/to/vcf_folder \
  --output_root /path/to/results_vcf \
  --genome_name NC_000962.3 \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

VCF requirements:

- Records must be SNPs with valid REF/ALT nucleotides.
- The selected sample must contain `FORMAT/AD` allele depths.
- For a single-sample VCF, the sample is selected automatically.
- For a multi-sample VCF, specify:

```bash
--vcf_sample SAMPLE_NAME
```

A user-provided VCF is analyzed directly; StrainSolver does **not** generate another VCF.

---

## 3. BAM -> VCF -> StrainSolver mode

Use this when you have BAM files but want StrainSolver to generate an intermediate SNP VCF with BCFtools and then analyze the generated VCF.

```bash
python "$STRAINSOLVER" \
  --genome_file /path/to/reference.fasta \
  --bam_file_loc /path/to/bam_folder \
  --output_root /path/to/results_bam_to_vcf \
  --genome_name NC_000962.3 \
  --preprocess_vcf \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

The generated file is stored per sample as:

```text
<output_root>/<sample>/strainsolver_input.vcf
```

VCF generation is **never automatic**. It occurs only when `--preprocess_vcf` is explicitly supplied with `--bam_file_loc`.

For generated single-sample VCFs, StrainSolver uses a stable sample identifier: it prefers a unique BAM `@RG/SM` sample name when present and otherwise uses the BAM filename stem (for example, `toy_sample.bam` becomes `toy_sample`). This avoids absolute BAM paths appearing as VCF sample names.

---

# SNP-panel workflows

A SNP panel is optional. Supply it using:

```bash
--panel_file /path/to/panel.tsv
```

For **Mycobacterium tuberculosis H37Rv (NC_000962.3)** analyses, this repository includes:

```text
panel/tbtyper_targets_NC000962.tsv
```

This is the same BCFtools target-list format documented by **TBtypeR** and is derived from the TBtypeR SNP barcode resource. TBtypeR compiles phylogenetic SNP barcode sites from multiple published lineage/sublineage schemes and documents conversion of its `tbt_panel.tsv.bz2` resource to a three-column BCFtools target file (`CHROM`, `POS`, `REF,ALT`). StrainSolver does not claim authorship of this panel; it is included for convenience and reproducibility.

TBtypeR source and citation:

- Repository: https://github.com/bahlolab/TBtypeR
- Munro JE, Coussens AK, Bahlo M. *TBtypeR: Sensitive detection and sublineage classification of Mycobacterium tuberculosis complex mixed-strain infections.* Communications Biology. 2025;8:260. https://doi.org/10.1038/s42003-025-07705-9

The bundled file contains 10,903 H37Rv target rows and uses the form:

```text
NC_000962.3    45      G,A
NC_000962.3    1131    C,A
NC_000962.3    1534    T,C
```

StrainSolver itself only requires the first two usable columns:

```text
CHROM    POS
```

where `POS` is **1-based**. Additional columns such as the TBtypeR `REF,ALT` allele specification are allowed and ignored by StrainSolver. Therefore, users may supply the bundled TBtypeR-derived file directly without reformatting it.

For the examples below, define:

```bash
PANEL=/path/to/StrainSolver/panel/tbtyper_targets_NC000962.tsv
```

## 4. BAM + panel

With BAM input, only panel coordinates are queried rather than performing genome-wide polymorphic-site discovery.

```bash
python "$STRAINSOLVER" \
  --genome_file /path/to/reference.fasta \
  --bam_file_loc /path/to/bam_folder \
  --output_root /path/to/results_bam_panel \
  --genome_name NC_000962.3 \
  --panel_file "$PANEL" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

Panel-specific BAM counts are cached in:

```text
panel_polymorphic_sites.txt
panel_polymorphic_sites.meta.txt
```

The metadata file is used to make sure a cached panel corresponds to the same panel file and contig.

---

## 5. User-provided VCF + panel

With VCF input, StrainSolver reads the supplied VCF but retains only records whose `CHROM/POS` occur in the panel.

```bash
python "$STRAINSOLVER" \
  --genome_file /path/to/reference.fasta \
  --vcf_file_loc /path/to/vcf_folder \
  --output_root /path/to/results_vcf_panel \
  --genome_name NC_000962.3 \
  --panel_file "$PANEL" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

---

## 6. BAM -> VCF + panel

StrainSolver can also generate a VCF from BAM and then restrict that generated VCF to the supplied panel:

```bash
python "$STRAINSOLVER" \
  --genome_file /path/to/reference.fasta \
  --bam_file_loc /path/to/bam_folder \
  --output_root /path/to/results_bam_to_vcf_panel \
  --genome_name NC_000962.3 \
  --preprocess_vcf \
  --panel_file "$PANEL" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

---

# Binomial and Beta-Binomial models

## Binomial model

The constrained Binomial mixture is the primary StrainSolver model:

```bash
--model binomial
```

The model enforces:

```text
sum(pi) = 1
sum(alpha) = 1
```

For a selected Binomial model, StrainSolver also reports a Pearson residual-dispersion diagnostic `phi`. This is a **post-fit diagnostic**, not a fitted Beta-Binomial dispersion parameter.

## Beta-Binomial model

Use:

```bash
--model beta-binomial
```

Example:

```bash
python "$STRAINSOLVER" \
  --genome_file /path/to/reference.fasta \
  --bam_file_loc /path/to/bam_folder \
  --output_root /path/to/results_beta_binomial \
  --genome_name NC_000962.3 \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model beta-binomial
```

The Beta-Binomial extension estimates a common dispersion parameter `rho` while retaining the simplex constraints on `pi` and `alpha`.

Optional Beta-Binomial controls include:

```text
--rho_min
--rho_max
--rho_starts
--bb_maxiter
```

The Binomial model is the primary analysis model; the Beta-Binomial option is useful for assessing sensitivity to extra-Binomial variation.

---

# Output files

Each sample receives its own output directory.

Important outputs include:

### `estimated_parameters.txt`

Example Beta-Binomial output:

```text
haplotypes: 2
pi: 0.36494471    0.63505529
alpha: 0.43399675    0.56600325
n_sites: 1667
model: beta-binomial
phi: 0.9244421920
rho: 0.0061831541
```

### `model_selection_table.tsv`

Contains the fitted candidate models and information criteria, including:

```text
k
ll
AIC
AICc
BIC
ICL
n_sites
model
rho
optimizer information
```

### `dispersion_diagnostics.txt`

Contains selected-model diagnostic information including:

```text
model
m
n_sites
pi
alpha
phi
rho
ll
AIC
AICc
BIC
ICL
min_pi
min_alpha
```

For a Binomial fit, `rho` is not estimated. `phi` remains available as a residual-dispersion diagnostic.

### `strain_snps.txt`

For mixture solutions, records SNP assignments based on posterior component responsibilities.
Positions in this user-facing file are **1-based genomic coordinates**, consistent with VCF and panel conventions.

The cache/intermediate site files (`polymorphic_sites.txt`, `panel_polymorphic_sites.txt`, and `vcf_polymorphic_sites.txt`) retain StrainSolver's historical **0-based internal coordinates** so that existing cached files remain reusable. These files should therefore not be interpreted as VCF-style position tables.

### `timing.txt`

Reports site-extraction, filtering, model-fitting, VCF-generation (when applicable), and total processing times.

---

# Reproducible toy example

A fully self-contained tutorial is provided under `tutorial/`. It uses the bundled validated **100-kb** FASTA/BAM pair:

```text
tutorial/reference_genome/ref_toy.fasta
tutorial/sample_bam/toy_sample.bam
tutorial/sample_bam/toy_sample.bam.bai
```

Both files use `ref_toy:17767-117766` with length 100,000 bp.

## Set up the environment

From the repository root:

```bash
conda env create -f environment.yml
conda activate strainsolver
```

If the environment already exists:

```bash
conda activate strainsolver
```

Verify that the executable is available:

```bash
python scripts/strainsolver.py --help
```

## Run all toy workflows with one command

```bash
bash tutorial/scripts/run_all_toy_modes.sh
```

The runner first verifies that the FASTA and BAM contig names and lengths match. It then creates a toy VCF and toy panel and runs all of the following:

1. direct BAM + Binomial;
2. user-provided VCF + Binomial;
3. BAM -> internally generated VCF + Binomial;
4. BAM + panel + Binomial;
5. user-provided VCF + panel + Binomial;
6. BAM -> generated VCF + panel + Binomial; and
7. direct BAM + Beta-Binomial.

Results are written under `tutorial/output/`.

## Representative commands run by the tutorial

The all-in-one script is convenient for validation, but the same analyses can be run individually. From the repository root, first define:

```bash
STRAINSOLVER="$PWD/scripts/strainsolver.py"
REF="$PWD/tutorial/reference_genome/ref_toy.fasta"
BAM_DIR="$PWD/tutorial/sample_bam"
VCF_DIR="$PWD/tutorial/sample_vcf"
PANEL="$PWD/tutorial/panel/toy_panel.tsv"
CONTIG='ref_toy:17767-117766'
```

Create the toy VCF and panel before VCF/panel examples:

```bash
bash tutorial/scripts/make_toy_panel.sh
```

### Direct BAM

```bash
python "$STRAINSOLVER" \
  --genome_file "$REF" \
  --bam_file_loc "$BAM_DIR" \
  --output_root "$PWD/tutorial/output_manual/01_bam" \
  --genome_name "$CONTIG" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

### User-provided VCF

```bash
python "$STRAINSOLVER" \
  --genome_file "$REF" \
  --vcf_file_loc "$VCF_DIR" \
  --output_root "$PWD/tutorial/output_manual/02_vcf" \
  --genome_name "$CONTIG" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

### BAM -> VCF

```bash
python "$STRAINSOLVER" \
  --genome_file "$REF" \
  --bam_file_loc "$BAM_DIR" \
  --output_root "$PWD/tutorial/output_manual/03_bam_to_vcf" \
  --genome_name "$CONTIG" \
  --preprocess_vcf \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

### BAM + panel

```bash
python "$STRAINSOLVER" \
  --genome_file "$REF" \
  --bam_file_loc "$BAM_DIR" \
  --output_root "$PWD/tutorial/output_manual/04_bam_panel" \
  --genome_name "$CONTIG" \
  --panel_file "$PANEL" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
```

### Beta-Binomial BAM sensitivity run

```bash
python "$STRAINSOLVER" \
  --genome_file "$REF" \
  --bam_file_loc "$BAM_DIR" \
  --output_root "$PWD/tutorial/output_manual/07_beta_binomial" \
  --genome_name "$CONTIG" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model beta-binomial
```

Full editable examples for all seven cases are also provided under `examples/`.

## Expected toy results

The table below gives the validated results from `tutorial/scripts/run_all_toy_modes.sh`. It provides a reproducibility check for a new installation.

| Workflow | Sites | Selected m | pi | alpha | phi | rho | BIC |
|---|---:|---:|---|---|---:|---:|---:|
| Direct BAM | 40 | 2 | 0.3953, 0.6047 | 0.4082, 0.5918 | 1.0364 | NA | 203.229 |
| User VCF | 40 | 2 | 0.4071, 0.5929 | 0.3562, 0.6438 | 0.9799 | NA | 197.402 |
| BAM -> VCF | 40 | 2 | 0.4071, 0.5929 | 0.3562, 0.6438 | 0.9799 | NA | 197.402 |
| BAM + panel | 38 | 2 | 0.4093, 0.5907 | 0.3247, 0.6753 | 1.0182 | NA | 187.387 |
| VCF + panel | 40 | 2 | 0.4071, 0.5929 | 0.3562, 0.6438 | 0.9799 | NA | 197.402 |
| BAM -> VCF + panel | 40 | 2 | 0.4071, 0.5929 | 0.3562, 0.6438 | 0.9799 | NA | 197.402 |
| Beta-Binomial BAM | 40 | 2 | 0.3979, 0.6021 | 0.4049, 0.5951 | 1.0448 | 0.0030 | 206.892 |

With the bundled toy files and documented settings, users should obtain the same **site counts and selected component number**, and numerical values should agree to approximately the displayed rounding. Tiny floating-point differences can occur across SciPy/NumPy versions. Processing times are not expected to match because they depend on hardware and system load.

The exact reference values are stored in:

```text
tutorial/reference_results.tsv
```

An automated comparison is available:

```bash
python tutorial/scripts/verify_toy_results.py
```

A validated installation should report `PASS` for all seven workflows.

### Example output files

For the direct BAM run:

```text
tutorial/output/01_bam/toy_sample/
├── estimated_parameters.txt
├── model_selection_table.tsv
├── dispersion_diagnostics.txt
├── polymorphic_sites.txt
├── strain_snps.txt
└── timing.txt
```

The corresponding `estimated_parameters.txt` should look approximately like:

```text
haplotypes: 2
pi: 0.39530683    0.60469317
alpha: 0.40824347    0.59175653
n_sites: 40
model: binomial
phi: 1.0364095449
```

For the same direct BAM analysis, `model_selection_table.tsv` begins approximately as follows:

```text
k    ll           AIC         AICc        BIC         ICL         n_sites  model
2   -97.925721   199.851442  200.175766  203.229201  171.762722  40       binomial
3   -97.917141   203.834281  204.977138  210.589799  178.459810  40       binomial
```

BIC is lower for `m=2` than for `m=3`, so the sequential BIC procedure selects two components and stops. The complete file also includes `rho` and optimizer-status columns.

For the Beta-Binomial run, the file additionally contains the fitted common dispersion parameter:

```text
haplotypes: 2
pi: 0.39791141    0.60208859
alpha: 0.40488603    0.59511397
n_sites: 40
model: beta-binomial
phi: 1.0447649488
rho: 0.0029705935
```

The VCF-based workflows use the stable VCF sample name `toy_sample`, and `strain_snps.txt` reports **1-based genomic positions**. Internal cache files retain their historical 0-based coordinates.

---

# Key command-line arguments

| Argument | Description |
|---|---|
| `--genome_file` | Reference FASTA file |
| `--bam_file_loc` | Directory containing BAM files |
| `--vcf_file_loc` | Directory containing VCF/VCF.GZ/BCF files |
| `--output_root` | Root directory for per-sample outputs |
| `--genome_name` | Reference contig name |
| `--genome_len` | Optional reference length; auto-detected when omitted |
| `--panel_file` | Optional SNP panel (`CHROM`, 1-based `POS`) |
| `--vcf_sample` | Sample to analyze in a multi-sample VCF |
| `--preprocess_vcf` | Generate a VCF internally from BAM before analysis |
| `--model` | `binomial` or `beta-binomial` |
| `--criterion` | `bic`, `aic`, `aicc`, or `icl` |
| `--max_k` | Maximum mixture size considered |
| `--min_threshold` | Minimum allowed fitted `pi` or `alpha` component |
| `--alt_frac_threshold` | Minimum observed alternate-allele fraction retained |
| `--init_method` | `jenks` or `kmeans` |
| `--rho_min`, `--rho_max` | Bounds for Beta-Binomial `rho` |
| `--rho_starts` | Multi-start values for Beta-Binomial optimization |
| `--bb_maxiter` | Maximum L-BFGS-B iterations per `rho` start |
| `--all_criteria` | Report/select additional information-criterion results |

Run:

```bash
python scripts/strainsolver.py --help
```

for the complete current interface.

---

# Interpreting the inferred component number

StrainSolver estimates the number of distinguishable allele-frequency components supported by the retained SNP data. Interpreting those components as biological strains assumes that the analyzed markers provide sufficient strain-specific information. Shared mutations, within-strain polymorphism, limited informative SNPs, or strong preprocessing differences can affect that interpretation.

---

# Citation

If you use StrainSolver in published work, please cite the associated StrainSolver manuscript. The final bibliographic citation will be added here when available.

## License

MIT License. See `LICENSE`.
