# StrainSolver — Toy Example Tutorial (Real-data Subset)

This tutorial provides a **complete, verified, and minimal example** of running the StrainSolver pipeline on a *real-data subset* extracted from the *Mycobacterium tuberculosis H37Rv* genome and BAM.  
It reproduces the exact configuration that runs successfully end-to-end.

---

## 🧩 Overview

We provide a lightweight toy example dataset (ref_toy.fasta and toy_sample.bam) derived from real Mycobacterium tuberculosis H37Rv data.
This example runs quickly (typically under a minute) and demonstrates SNP detection and strain proportion estimation using the StrainSolver pipeline.

---

## 1️⃣ Environment setup (conda)

Create a clean conda environment called `strainsolver`:

```bash
conda create -n strainsolver python=3.10 -y
conda activate strainsolver
```

### Install dependencies

#### Core bioinformatics tools
```bash
conda install -c bioconda bwa samtools pysam -y
```

#### Python libraries required by StrainSolver
```bash
conda install -c conda-forge numpy pandas biopython jenkspy scikit-learn -y
```

#### Verify installation
```bash
python - <<'PY'
import numpy, pandas, pysam
from Bio import SeqIO
import jenkspy
from sklearn.cluster import KMeans
print("✅ All libraries imported successfully")
PY
```

> If you see “Defaulting to user installation...”, reinstall using `conda install` rather than `pip --user` to keep packages inside the environment.

---

## 2️⃣ Repository layout
The tutorial assumes the following directory structure for demonstration:
```
StrainSolver_tutorial/
├── README.md
├── reference_genome/
│   └── ref_toy.fasta            # random 50 kb region extracted
├── sample_bam/
│   ├── toy_sample.bam                # toy subset BAM
│   └── toy_sample.bam.bai
├── scripts/
│   └── strain_em_pipeline.py
└── output/
```

Assumptions:

The reference_genome/ folder contains the reference FASTA used for alignment.

The sample_bam/ folder contains BAM files and their corresponding .bai index files.

The output/ folder stores all generated results (e.g., estimated parameters, SNP tables).

The scripts/ folder contains the StrainSolver pipeline script and any helper utilities.

You can adapt this structure to your own platform (e.g., different directories, drive names, or project paths), but you must update command-line arguments accordingly:

--genome_file → path to your FASTA file

--bam_file_loc → folder containing your BAM files

--output_root → desired output directory

Note: The code assumes that all BAM files and their corresponding .bai index files are located in the same directory (sample_bam/).
---

## 3️⃣ Running StrainSolver

Run the pipeline using your new toy FASTA and BAM:

```bash
python3 scripts/strain_em_pipeline.py   --genome_file reference_genome/ref_toy.fasta   --bam_file_loc sample_bam/   --output_root output/   --genome_name ref_toy   --genome_len 50000   --init_method kmeans   --criterion bic   --max_k 6   --min_threshold 0.01   --alt_frac_threshold 0.01
```

### ✅ Example output
```
Found 1 BAM files.

Processing: toy_sample
SNPs -> create polymorphic_sites.txt (progress in positions):
17669 
Saved: output/toy_sample/estimated_parameters.txt
Saved SNPs to: output/toy_sample/strain_snps.txt
```

This confirms SNP discovery and model fitting completed successfully.

---

## 4️⃣ Parameter reference

| Parameter | Description | Typical Range / Notes |
|------------|--------------|-----------------------|
| `--genome_file` | Reference FASTA file | Must match BAM contig header |
| `--bam_file_loc` | Directory containing BAM(s) | BAM(s) must be sorted & indexed |
| `--output_root` | Output folder | Default `output/` |
| `--genome_name` | Contig name (must match `>` in FASTA & `SN:` in BAM) | e.g. `ref_toy` |
| `--genome_len` | Length of region analyzed (bp) | e.g. 50000 |
| `--init_method` | EM initialization method (`jenks` or `kmeans`) | Default = `kmeans` |
| `--criterion` | Model selection criterion (`bic`, `aic`, `aicc`, `icl`) | Default = `bic` |
| `--max_k` | Maximum number of strains to test | Default = 6 |
| `--min_threshold` | **Minimum allele-frequency threshold** for inclusion (default = 0.01). Increase (e.g., 0.05 – 0.1) for stricter filtering. | 0.01 – 0.1 |
| `--alt_frac_threshold` | Minimum fraction of reads supporting ALT allele | 0.01 – 0.1 |

> **Tip:** Lower thresholds increase sensitivity for minor strains but may introduce noise. Higher thresholds focus on confident SNPs.

---

## 5️⃣ Citation

> Karimnezhad et al., *StrainSolver: An Expectation–Maximization Framework for Strain Proportion Estimation*, 2025.

---

**Maintainer:** Ali Karimnezhad  
**Contact:** ali.karimnezhad@gmil.com 
**License:** MIT
