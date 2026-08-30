#!/usr/bin/env python3
"""StrainSolver: estimate strain components and mixture proportions from SNP allele counts.

Overview
--------
StrainSolver infers the number of distinguishable allele-frequency components
and their relative proportions from sequencing data. Under the strain-specific
marker assumptions described in the StrainSolver manuscript, these components
are interpreted as strains in a mixed sample.

The program supports three principal sources of allele-count information:

1. BAM input
   StrainSolver reads an indexed BAM directly and discovers polymorphic sites
   from pileup counts across the requested reference contig.

2. VCF input
   StrainSolver reads allele depths (FORMAT/AD) from a single-sample VCF/BCF.
   Multi-sample VCFs are also supported when --vcf_sample is specified.

3. SNP-panel-restricted analysis
   With --panel_file, either BAM- or VCF-derived data are restricted to a
   predefined set of 1-based CHROM/POS target sites. For M. tuberculosis, the
   repository includes a TBtypeR-derived H37Rv target list as a reproducible
   example.

For BAM input, --preprocess_vcf provides an additional explicit pathway:
BAM -> BCFtools SNP VCF -> StrainSolver. VCF generation is never automatic;
it occurs only when this option is supplied.

Statistical models
------------------
The primary model is a constrained Binomial finite mixture. For m components,
pi=(pi_1,...,pi_m) contains component allele-frequency parameters and
alpha=(alpha_1,...,alpha_m) contains component weights. Both vectors are
constrained to the simplex:

    sum(pi_j) = 1,   sum(alpha_j) = 1.

The optional common-rho Beta-Binomial model retains the same simplex
constraints while estimating one additional overdispersion parameter rho.

For each candidate m, StrainSolver fits the selected model and computes AIC,
AICc, BIC, and ICL. Candidate values are evaluated sequentially beginning at
m=2. With the default selection criterion (BIC), fitting continues only while
BIC decreases. After selection, the minimum-component threshold can trigger a
fallback to the previously fitted smaller model.

Coordinates
-----------
Genomic coordinates are handled deliberately as follows:

* VCF POS and input panel positions are 1-based.
* strain_snps.txt is a user-facing report and is also 1-based.
* polymorphic_sites.txt, panel_polymorphic_sites.txt, and
  vcf_polymorphic_sites.txt are internal/cache files and store 0-based
  positions for compatibility with Python/pysam indexing and earlier runs.

Main outputs
------------
Each analyzed sample receives its own output directory. Important files are:

* estimated_parameters.txt      selected m, pi, alpha, model, phi, and rho
                                when the Beta-Binomial model is used;
* model_selection_table.tsv     likelihood and information criteria for each
                                candidate m actually evaluated;
* dispersion_diagnostics.txt   residual-dispersion summary, including phi and
                                Beta-Binomial rho when applicable;
* strain_snps.txt               informative SNP assignments, in 1-based
                                coordinates when a mixture is selected;
* timing.txt                    extraction, filtering, model-fitting, and total
                                runtime information;
* polymorphic-site cache files  retained allele counts used by the analysis.

Reproducibility and usage
-------------------------
Random seeds are fixed below for deterministic initialization where applicable.
The repository README and LaTeX user guide contain complete Conda setup,
command-line examples, a bundled toy dataset, and reference results. The
script processes every supported BAM or VCF/BCF file in the supplied input
directory non-recursively, so input directories should contain only the
samples intended for analysis.

Run
---
    python strainsolver.py --help

for the complete command-line interface.
"""
import warnings, os, glob, numpy as np, pysam
import subprocess
import math
from Bio import SeqIO
import jenkspy
from sklearn.cluster import KMeans
from scipy.optimize import fsolve, minimize
from scipy.special import comb, betaln, gammaln, logsumexp
import argparse
import time

import random
# Fixed seeds make stochastic initialization reproducible across repeated runs.
random.seed(42); np.random.seed(42)
warnings.filterwarnings("ignore", category=RuntimeWarning)

# Preliminary polymorphic-site rule: at least two nucleotide states must each
# have more than SEQUENCE_ERROR supporting reads before a site reaches the
# alternate-fraction filtering stage.
SEQUENCE_ERROR = 3

# ============================================================================
# 1. Input handling and polymorphic-site extraction
# ============================================================================
# All downstream models consume rows of the form
#     [position_0_based, A_count, C_count, G_count, T_count].
# BAM, VCF, and panel pathways are normalized to this representation.
def fetch_polymorphic_sites(genome_len, genome_name, bam_path, res_dir, tick=None):
    """
    If <res_dir>/polymorphic_sites.txt exists, reuse it.
    Otherwise compute from BAM pileup and write it.

    Whole-genome BAM progress is reported at approximately 10% increments
    of the reference coordinate range.  These percentages describe reference
    positions traversed by pileup, not the fraction of reads processed.
    """
    poly_path = os.path.join(res_dir, 'polymorphic_sites.txt')
    if os.path.exists(poly_path) and os.path.getsize(poly_path) > 0:
        print(f"SNPs -> reuse {poly_path}", flush=True)
        data = []
        with open(poly_path) as f:
            for line in f:
                parts = line.strip().split()
                data.append([int(parts[0])] + list(map(int, parts[1:])))
        return data

    print(f"Processing BAM: {bam_path}", flush=True)
    print(
        f"BAM pileup -> scanning contig {genome_name} "
        f"({genome_len:,} reference bp) for polymorphic sites",
        flush=True,
    )
    print("SNPs -> create polymorphic_sites.txt", flush=True)

    res = [{'A':0,'C':0,'G':0,'T':0} for _ in range(genome_len)]
    samfile = pysam.AlignmentFile(bam_path, 'rb')
    if not samfile.has_index():
        samfile.close()
        raise ValueError(
            f"BAM index not found for {bam_path}. Create one with: samtools index {bam_path}"
        )

    # By default report ~10%, 20%, ..., 90% based on reference position.
    # A positive explicit tick remains supported for backward compatibility.
    if tick is None:
        progress_step = max(int(genome_len) // 10, 1)
    else:
        progress_step = max(int(tick), 1)
    next_progress = progress_step

    for pileupColumn in samfile.pileup(genome_name, 0, genome_len):
        pos = pileupColumn.pos
        while pos >= next_progress and next_progress < genome_len:
            pct = min(100.0 * next_progress / max(genome_len, 1), 99.9)
            print(
                f"  BAM progress: {pct:5.1f}% "
                f"(reference position {next_progress:,}/{genome_len:,})",
                flush=True,
            )
            next_progress += progress_step

        tmp = {'A':0,'C':0,'G':0,'T':0}
        for read in pileupColumn.pileups:
            if not read.is_del and not read.is_refskip:
                base = read.alignment.query_sequence[read.query_position].upper()
                if base in tmp:
                    tmp[base] += 1
        if 0 <= pos < genome_len:
            res[pos] = tmp
    samfile.close()
    print(
        f"  BAM progress: 100.0% (reference scan complete: {genome_len:,} bp)",
        flush=True,
    )

    snps = []
    for i, bc in enumerate(res):
        counts = [bc[nt] for nt in 'ACGT']
        if sum(c > SEQUENCE_ERROR for c in counts) > 1:
            snps.append([i] + counts)
    with open(poly_path, 'w') as f:
        for row in snps:
            f.write('\t'.join(map(str,row))+'\n')
    return snps

def load_panel_positions(panel_file, genome_name):
    """Read a TBtypeR-style target file; use only CHROM and 1-based POS."""
    positions = []
    with open(panel_file) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2 or parts[0] != genome_name:
                continue
            try:
                pos1 = int(parts[1])
            except ValueError:
                continue
            if pos1 > 0:
                positions.append(pos1)
    positions = sorted(set(positions))
    if not positions:
        raise ValueError(
            f"No usable panel positions found for {genome_name} in {panel_file}. "
            "Check chromosome naming and file format."
        )
    return positions


def fetch_panel_polymorphic_sites(genome_name, bam_path, res_dir, panel_file, tick=1000):
    """
    Query only predefined panel positions. The rest of StrainSolver is unchanged.
    Panel coordinates are assumed 1-based; returned coordinates remain 0-based.
    """
    poly_path = os.path.join(res_dir, "panel_polymorphic_sites.txt")
    meta_path = os.path.join(res_dir, "panel_polymorphic_sites.meta.txt")
    expected_meta = f"panel={os.path.abspath(panel_file)}\ncontig={genome_name}\n"

    if (os.path.exists(poly_path) and os.path.getsize(poly_path) > 0 and
            os.path.exists(meta_path)):
        try:
            cache_ok = open(meta_path).read() == expected_meta
        except Exception:
            cache_ok = False
        if cache_ok:
            print(f"Panel SNPs -> reuse {poly_path}", flush=True)
            data = []
            with open(poly_path) as f:
                for line in f:
                    parts = line.strip().split()
                    if parts:
                        data.append([int(parts[0])] + list(map(int, parts[1:])))
            return data

    positions1 = load_panel_positions(panel_file, genome_name)
    print(f"Panel SNPs -> querying {len(positions1)} predefined positions", flush=True)

    samfile = pysam.AlignmentFile(bam_path, "rb")
    if not samfile.has_index():
        samfile.close()
        raise ValueError(f"BAM must be indexed for panel mode: {bam_path}")

    snps = []
    n_covered = 0
    for idx, pos1 in enumerate(positions1, start=1):
        pos0 = pos1 - 1
        tmp = {"A":0, "C":0, "G":0, "T":0}
        found = False
        # One-base indexed pileup: same counting logic as the original code,
        # without whole-genome SNP discovery.
        for pileupColumn in samfile.pileup(genome_name, pos0, pos0 + 1, truncate=True):
            if pileupColumn.pos != pos0:
                continue
            found = True
            for read in pileupColumn.pileups:
                if not read.is_del and not read.is_refskip:
                    qpos = read.query_position
                    if qpos is None:
                        continue
                    base = read.alignment.query_sequence[qpos].upper()
                    if base in tmp:
                        tmp[base] += 1
        if found:
            n_covered += 1

        counts = [tmp[nt] for nt in "ACGT"]
        if sum(c > SEQUENCE_ERROR for c in counts) > 1:
            snps.append([pos0] + counts)

        if idx % tick == 0 or idx == len(positions1):
            print(
                f"  panel progress: {idx}/{len(positions1)}; "
                f"covered={n_covered}; polymorphic={len(snps)}",
                flush=True,
            )

    samfile.close()
    with open(poly_path, "w") as f:
        for row in snps:
            f.write("\t".join(map(str, row)) + "\n")
    with open(meta_path, "w") as f:
        f.write(expected_meta)

    print(f"Panel SNPs -> retained {len(snps)} polymorphic sites", flush=True)
    return snps

def infer_bam_sample_name(bam_path):
    """Return a stable single-sample name for BAM->VCF preprocessing.

    Prefer a unique @RG SM value when present; otherwise use the BAM filename
    without its .bam suffix.  This prevents BCFtools from exposing an absolute
    BAM pathname as the VCF sample name when the BAM lacks read-group metadata.
    """
    try:
        with pysam.AlignmentFile(bam_path, "rb") as bam:
            header = bam.header.to_dict()
        sample_names = sorted({
            rg.get("SM") for rg in header.get("RG", []) if rg.get("SM")
        })
        if len(sample_names) == 1:
            return sample_names[0]
    except Exception:
        pass

    base = os.path.basename(bam_path)
    return base[:-4] if base.lower().endswith(".bam") else os.path.splitext(base)[0]


def reheader_single_sample_vcf(vcf_path, sample_name, bcftools_path="bcftools",
                               stderr_path=None):
    """Rename the sole VCF sample column to a stable sample name."""
    tmp_vcf = vcf_path + ".reheader.tmp.vcf"
    stderr_handle = open(stderr_path, "ab") if stderr_path else subprocess.DEVNULL
    try:
        subprocess.run(
            [bcftools_path, "reheader", "-n", str(sample_name),
             "-o", tmp_vcf, vcf_path],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=stderr_handle,
        )
        os.replace(tmp_vcf, vcf_path)
    finally:
        if stderr_path:
            stderr_handle.close()
        if os.path.exists(tmp_vcf):
            os.unlink(tmp_vcf)

def generate_mixinfect2_style_vcf(bam_path, genome_file, output_vcf, bcftools_path="bcftools"):
    """
    Generate a single-sample SNP VCF from an indexed BAM using the same
    BCFtools preprocessing recipe used in the MixInfect2 benchmark:

      mpileup -q 1 -Q 10 -d 10000 -a FORMAT/AD,FORMAT/DP
      | call -m -A -v
      | view -v snps
      | filter -m x -s LowQual -e 'QUAL<=20'

    The resulting VCF contains FORMAT/AD and is written to disk so that
    BAM->VCF preprocessing time is explicitly included in end-to-end runtime.
    """
    os.makedirs(os.path.dirname(output_vcf), exist_ok=True)
    stderr_path = output_vcf + ".bcftools.stderr.log"

    commands = [
        [bcftools_path, "mpileup", bam_path,
         "-q", "1", "-Q", "10", "-d", "10000",
         "-f", genome_file, "-a", "FORMAT/AD,FORMAT/DP", "-Ou"],
        [bcftools_path, "call", "-m", "-A", "-v", "-Ou"],
        [bcftools_path, "view", "-v", "snps", "-Ou"],
        [bcftools_path, "filter", "-m", "x", "-s", "LowQual",
         "-e", "QUAL<=20", "-Ov", "-o", output_vcf],
    ]

    print(f"VCF preprocessing -> {output_vcf}", flush=True)
    with open(stderr_path, "wb") as err:
        procs = []
        prev_stdout = None
        try:
            for i, cmd in enumerate(commands):
                is_last = (i == len(commands) - 1)
                p = subprocess.Popen(
                    cmd,
                    stdin=prev_stdout,
                    stdout=None if is_last else subprocess.PIPE,
                    stderr=err,
                )
                if prev_stdout is not None:
                    prev_stdout.close()
                if not is_last:
                    prev_stdout = p.stdout
                procs.append(p)

            return_codes = [p.wait() for p in procs]
        except Exception:
            for p in procs:
                try:
                    p.kill()
                except Exception:
                    pass
            raise

    if any(rc != 0 for rc in return_codes):
        raise RuntimeError(
            "BCFtools BAM->VCF preprocessing failed; "
            f"return codes={return_codes}. See {stderr_path}"
        )
    if not os.path.exists(output_vcf) or os.path.getsize(output_vcf) == 0:
        raise RuntimeError(f"BCFtools produced no VCF output: {output_vcf}")

    # BCFtools uses the BAM pathname as the sample name when @RG/SM metadata
    # are absent. Normalize the generated single-sample VCF to a stable name.
    sample_name = infer_bam_sample_name(bam_path)
    reheader_single_sample_vcf(
        output_vcf, sample_name, bcftools_path=bcftools_path,
        stderr_path=stderr_path
    )
    print(f"VCF sample name -> {sample_name}", flush=True)

    return output_vcf, stderr_path


def fetch_vcf_polymorphic_sites(vcf_path, genome_name, res_dir,
                                panel_file=None, vcf_sample=None):
    """
    Read SNP allele depths directly from a VCF/VCF.GZ/BCF.

    Requirements:
      * REF and ALT must be single-nucleotide alleles.
      * FORMAT/AD must be present for the selected sample.
      * If panel_file is supplied, retain only records whose CHROM/POS occur in
        the panel. Panel coordinates are 1-based.

    Returned coordinates follow the rest of StrainSolver and are 0-based:
        [pos0, A_count, C_count, G_count, T_count]
    """
    panel_positions = None
    if panel_file:
        panel_positions = set(load_panel_positions(panel_file, genome_name))
        print(
            f"VCF -> restricting to {len(panel_positions)} predefined panel positions",
            flush=True,
        )

    vcf = pysam.VariantFile(vcf_path)
    samples = list(vcf.header.samples)
    if not samples:
        vcf.close()
        raise ValueError(f"VCF contains no sample columns: {vcf_path}")

    if vcf_sample is None:
        if len(samples) != 1:
            vcf.close()
            raise ValueError(
                f"VCF contains {len(samples)} samples ({', '.join(samples[:5])}). "
                "Specify --vcf_sample explicitly."
            )
        selected_sample = samples[0]
    else:
        if vcf_sample not in samples:
            vcf.close()
            raise ValueError(
                f"VCF sample '{vcf_sample}' not found. Available samples: "
                + ", ".join(samples[:20])
            )
        selected_sample = vcf_sample

    print(f"VCF -> sample={selected_sample}", flush=True)

    snps = []
    n_records = 0
    n_wrong_contig = 0
    n_outside_panel = 0
    n_non_snp = 0
    n_missing_ad = 0
    n_low_support = 0

    for rec in vcf:
        n_records += 1

        if rec.contig != genome_name:
            n_wrong_contig += 1
            continue

        pos1 = int(rec.pos)
        if panel_positions is not None and pos1 not in panel_positions:
            n_outside_panel += 1
            continue

        ref = (rec.ref or "").upper()
        alts = tuple(a.upper() for a in (rec.alts or ()))
        if (
            len(ref) != 1 or ref not in "ACGT" or not alts or
            any(len(a) != 1 or a not in "ACGT" for a in alts)
        ):
            n_non_snp += 1
            continue

        sample_call = rec.samples[selected_sample]
        ad = sample_call.get("AD")
        if ad is None or len(ad) < 1 + len(alts):
            n_missing_ad += 1
            continue

        counts = {nt: 0 for nt in "ACGT"}
        try:
            ref_depth = 0 if ad[0] is None else int(ad[0])
            counts[ref] += ref_depth
            for alt, depth in zip(alts, ad[1:1 + len(alts)]):
                counts[alt] += 0 if depth is None else int(depth)
        except (TypeError, ValueError):
            n_missing_ad += 1
            continue

        count_vec = [counts[nt] for nt in "ACGT"]
        # Preserve the same pre-filter used by BAM mode: at least two bases
        # must have > SEQUENCE_ERROR supporting reads.
        if sum(c > SEQUENCE_ERROR for c in count_vec) <= 1:
            n_low_support += 1
            continue

        snps.append([pos1 - 1] + count_vec)

    vcf.close()

    out_path = os.path.join(res_dir, "vcf_polymorphic_sites.txt")
    with open(out_path, "w") as f:
        for row in snps:
            f.write("\t".join(map(str, row)) + "\n")

    print(
        "VCF -> "
        f"records={n_records}, retained_polymorphic_snps={len(snps)}, "
        f"non_snp={n_non_snp}, missing_AD={n_missing_ad}, "
        f"low_support={n_low_support}",
        flush=True,
    )
    if panel_positions is not None:
        print(f"VCF -> records outside panel={n_outside_panel}", flush=True)
    if n_wrong_contig:
        print(f"VCF -> records on other contigs={n_wrong_contig}", flush=True)

    return snps, selected_sample


def check_reference_bases(snp_data, fasta_path):
    """Return the reference nucleotide for every retained 0-based SNP position.

    The FASTA is read as a single sequence. Therefore --genome_file should
    correspond to the same reference/contig coordinate system as the BAM, VCF,
    and optional panel used for the analysis.
    """
    ref = str(SeqIO.read(fasta_path, "fasta").seq)
    return {row[0]: ref[row[0]].upper() for row in snp_data}

def filter_snps(snp_data, ref_bases, alt_frac_threshold=0.05):
    """Convert base counts to [pos0, total_depth, alt_depth] and filter sites.

    A site is retained when its alternate-allele fraction is strictly greater
    than alt_frac_threshold. Alternate depth is the summed depth of all
    non-reference A/C/G/T alleles at that position.
    """
    filtered=[]
    for row in snp_data:
        pos, counts = row[0], row[1:]
        ref = ref_bases.get(pos,'N')
        if ref not in 'ACGT': continue
        ref_count = counts['ACGT'.index(ref)]
        alt_count = sum(c for i,c in enumerate(counts) if 'ACGT'[i] != ref)
        total = ref_count + alt_count
        if total>0 and (alt_count/total)>alt_frac_threshold:
            filtered.append([pos,total,alt_count])
    return filtered

# ============================================================================
# 2. Initialization for the constrained Binomial mixture
# ============================================================================
def initial_params_jenks(data, numHaps):
    """Initialize pi and alpha by Jenks natural-break clustering of ALT fractions."""
    ratios = [x[2]/x[1] for x in data]
    breaks = jenkspy.jenks_breaks(ratios, n_classes=numHaps)
    labels = np.digitize(ratios, breaks[1:], right=True)
    labels = np.asarray(labels)
    alpha = [np.mean(labels==i) for i in range(numHaps)]
    pi = [np.median([ratios[j] for j in range(len(ratios)) if labels[j]==i]) or 0.1 for i in range(numHaps)]
    pi = np.array(pi); pi[-1] = 1.0 - sum(pi[:-1]); alpha[-1] = 1.0 - sum(alpha[:-1])
    return pi, alpha

def initial_params_kmeans(data, numHaps):
    """Initialize pi and alpha by one-dimensional K-means on ALT fractions."""
    ratios = np.array([[x[2]/x[1]] for x in data])
    kmeans = KMeans(n_clusters=numHaps, random_state=42).fit(ratios)
    labels = kmeans.labels_
    alpha = [np.mean(labels==i) for i in range(numHaps)]
    pi = [np.median(ratios[labels==i]) for i in range(numHaps)]
    pi = np.array(pi); pi[-1] = 1.0 - sum(pi[:-1]); alpha[-1] = 1.0 - sum(alpha[:-1])
    return pi, alpha

# ============================================================================
# 3. Constrained Binomial mixture
# ============================================================================
# Each retained SNP contributes total depth T_i and alternate depth X_i.
# Conditional on latent component j, X_i is modeled as Binomial(T_i, pi_j),
# with component weight alpha_j. Both pi and alpha are constrained to sum to 1.
def find_pi(numHaps, post, x1, x2, p_init):
    """Update the Binomial component parameters while enforcing sum(pi)=1.

    The system solved here combines the likelihood score equations with the
    simplex constraint. ``post`` contains current component responsibilities.
    """
    W = sum(x1 + x2)
    def equations(z):
        eqs=[]
        for j in range(numHaps-1):
            z_j = z[j]
            grad_j = np.sum(post[j]*(x2/z_j - x1/(1-z_j)))
            constraint = (1/(numHaps-1))*(W - np.sum([np.sum(post[k]*x2)/z[k] for k in range(numHaps)]))
            eqs.append(grad_j + constraint)
        eqs.append(1.0 - np.sum(z))
        return eqs
    with np.errstate(divide='ignore', invalid='ignore'):
        return fsolve(equations, p_init)

def log_likelihood(data, alpha, pi):
    """Observed-data log likelihood of the constrained Binomial mixture."""
    x2 = np.array([d[2] for d in data]); x1 = np.array([d[1] for d in data]) - x2
    ll=0.0
    for i in range(len(data)):
        mix = sum(alpha[j]*comb(x1[i]+x2[i],x2[i])*pi[j]**x2[i]*(1-pi[j])**x1[i] for j in range(len(alpha)))
        ll += np.log(mix + 1e-10)
    return ll

def EM(data, numHaps, max_iter=300, tol=1e-5, init_method='jenks'):
    """Fit the constrained Binomial mixture by expectation-maximization.

    E-step
        Compute posterior probabilities that each SNP belongs to each mixture
        component.
    M-step
        Update alpha from average responsibilities and update pi subject to
        sum(pi)=1.

    Returns ``pi, alpha, log_likelihood, responsibilities``.
    """
    x2 = np.array([d[2] for d in data]); x1 = np.array([d[1] for d in data]) - x2
    try:
        if init_method == 'jenks':
            pi, alpha = initial_params_jenks(data, numHaps)
        else:
            pi, alpha = initial_params_kmeans(data, numHaps)
    except Exception:
        pi, alpha = initial_params_kmeans(data, numHaps)

    ll_prev = -np.inf
    for _ in range(max_iter):
        resp = np.array([alpha[j]*pi[j]**x2*(1-pi[j])**x1 for j in range(numHaps)]).T
        resp /= resp.sum(axis=1, keepdims=True)
        alpha = resp.mean(axis=0)
        pi = find_pi(numHaps, resp.T, x1, x2, pi)
        ll = log_likelihood(data, alpha, pi)
        if abs(ll-ll_prev) < tol: break
        ll_prev = ll
    return pi, alpha, ll, resp


# ============================================================================
# 4. Optional common-rho Beta-Binomial mixture
# ============================================================================
# This sensitivity/diagnostic extension replaces each Binomial component by a
# Beta-Binomial component with one rho shared across all mixture components.
def normalize_model_name(model):
    """Normalize accepted CLI spellings to an internal model name."""
    name = str(model).strip().lower().replace('_', '-').replace(' ', '-')
    if name == 'binomial':
        return 'binomial'
    if name in {'beta-binomial', 'betabinomial'}:
        return 'beta-binomial'
    raise ValueError(
        f"Unknown model '{model}'. Use 'binomial' or 'beta-binomial'."
    )


def softmax_reference(theta):
    """Map m-1 unconstrained values to an m-component simplex."""
    eta = np.concatenate([np.asarray(theta, dtype=float), [0.0]])
    eta = eta - np.max(eta)
    exp_eta = np.exp(eta)
    return exp_eta / np.sum(exp_eta)


def inverse_softmax_reference(p):
    """Map an m-component simplex vector to the m-1 reference-logit scale."""
    p = np.asarray(p, dtype=float)
    p = np.clip(p, 1e-10, None)
    p = p / p.sum()
    return np.log(p[:-1] / p[-1])


def logistic(x):
    """Numerically stable scalar logistic transformation."""
    if x >= 0:
        z = math.exp(-x)
        return 1.0 / (1.0 + z)
    z = math.exp(x)
    return z / (1.0 + z)


def logit(p):
    """Scalar logit with clipping to avoid infinities at 0 and 1."""
    p = min(max(float(p), 1e-10), 1.0 - 1e-10)
    return math.log(p / (1.0 - p))


def unpack_beta_binomial_params(theta, m, rho_min=1e-7, rho_max=0.5):
    """
    Parameterization for the common-rho Beta-Binomial mixture.

    * m-1 free values -> pi simplex
    * m-1 free values -> alpha simplex
    * one free value  -> rho in [rho_min, rho_max]
    """
    q = m - 1
    pi = softmax_reference(theta[:q])
    alpha = softmax_reference(theta[q:2*q])
    s = logistic(theta[-1])
    rho = rho_min + (rho_max - rho_min) * s
    return pi, alpha, rho


def beta_binomial_logpmf_matrix(x, T, pi, rho):
    """Return an n x m matrix of Beta-Binomial log probabilities."""
    x = np.asarray(x, dtype=float)
    T = np.asarray(T, dtype=float)
    pi = np.asarray(pi, dtype=float)

    rho = float(np.clip(rho, 1e-12, 1.0 - 1e-12))
    concentration = (1.0 - rho) / rho
    a = np.clip(pi * concentration, 1e-12, None)
    b = np.clip((1.0 - pi) * concentration, 1e-12, None)

    log_choose = (
        gammaln(T + 1.0)
        - gammaln(x + 1.0)
        - gammaln(T - x + 1.0)
    )

    out = np.empty((len(x), len(pi)), dtype=float)
    for j in range(len(pi)):
        out[:, j] = (
            log_choose
            + betaln(x + a[j], T - x + b[j])
            - betaln(a[j], b[j])
        )
    return out


def beta_binomial_observed_loglik(theta, x, T, m, rho_min, rho_max):
    """Observed-data log likelihood for the common-rho Beta-Binomial mixture."""
    pi, alpha, rho = unpack_beta_binomial_params(
        theta, m, rho_min=rho_min, rho_max=rho_max
    )
    logpmf = beta_binomial_logpmf_matrix(x, T, pi, rho)
    log_alpha = np.log(np.clip(alpha, 1e-300, None))
    ll = np.sum(logsumexp(logpmf + log_alpha[None, :], axis=1))
    if not np.isfinite(ll):
        return -1e300
    return float(ll)


def _beta_binomial_initial_simplexes(data, m, init_method='jenks'):
    """Use the fitted Binomial model as the preferred BB starting point."""
    try:
        pi0, alpha0, _, _ = EM(data, m, init_method=init_method)
        pi0 = np.asarray(pi0, dtype=float)
        alpha0 = np.asarray(alpha0, dtype=float)
        if (
            len(pi0) != m or len(alpha0) != m
            or np.any(~np.isfinite(pi0)) or np.any(~np.isfinite(alpha0))
        ):
            raise RuntimeError('invalid Binomial initialization')
    except Exception:
        ratios = np.array([a / t for _, t, a in data], dtype=float)
        qs = np.linspace(0.1, 0.9, m)
        pi0 = np.quantile(ratios, qs)
        pi0 = np.clip(pi0, 1e-4, None)
        pi0 = pi0 / pi0.sum()
        alpha0 = np.repeat(1.0 / m, m)

    pi0 = np.clip(pi0, 1e-6, None)
    pi0 /= pi0.sum()
    alpha0 = np.clip(alpha0, 1e-6, None)
    alpha0 /= alpha0.sum()
    return pi0, alpha0


def fit_beta_binomial_mixture(
    data,
    m,
    init_method='jenks',
    rho_min=1e-7,
    rho_max=0.5,
    rho_starts=(0.001, 0.005, 0.02, 0.05),
    maxiter=1000,
):
    """
    Fit a constrained common-dispersion Beta-Binomial mixture by direct
    maximization of the observed-data likelihood.

    The same simplex constraints as the Binomial StrainSolver are retained:
        sum(pi) = 1 and sum(alpha) = 1.
    """
    if not (0.0 <= rho_min < rho_max < 1.0):
        raise ValueError('Require 0 <= rho_min < rho_max < 1.')

    x = np.array([a for _, _, a in data], dtype=float)
    T = np.array([t for _, t, _ in data], dtype=float)
    pi0, alpha0 = _beta_binomial_initial_simplexes(
        data, m, init_method=init_method
    )

    best = None
    for rho_start in rho_starts:
        rho_start = min(max(float(rho_start), rho_min + 1e-12), rho_max - 1e-12)
        scaled = (rho_start - rho_min) / (rho_max - rho_min)
        theta0 = np.concatenate([
            inverse_softmax_reference(pi0),
            inverse_softmax_reference(alpha0),
            [logit(scaled)],
        ])

        result = minimize(
            lambda th: -beta_binomial_observed_loglik(
                th, x, T, m, rho_min, rho_max
            ),
            theta0,
            method='L-BFGS-B',
            options={
                'maxiter': int(maxiter),
                'ftol': 1e-10,
                'gtol': 1e-7,
                'maxls': 50,
            },
        )

        ll = -float(result.fun)
        if not np.isfinite(ll):
            continue

        if best is None or ll > best['ll']:
            pi, alpha, rho = unpack_beta_binomial_params(
                result.x, m, rho_min=rho_min, rho_max=rho_max
            )
            logpmf = beta_binomial_logpmf_matrix(x, T, pi, rho)
            log_joint = logpmf + np.log(np.clip(alpha, 1e-300, None))[None, :]
            log_norm = logsumexp(log_joint, axis=1, keepdims=True)
            resp = np.exp(log_joint - log_norm)

            # Keep component ordering stable for output and SNP assignment.
            order = np.argsort(pi)
            pi = pi[order]
            alpha = alpha[order]
            resp = resp[:, order]

            best = {
                'k': int(m),
                'pi': np.asarray(pi, dtype=float),
                'alpha': np.asarray(alpha, dtype=float),
                'rho': float(rho),
                'll': float(ll),
                'resp': resp,
                'optimizer_success': bool(result.success),
                'optimizer_message': str(result.message),
                'optimizer_iterations': int(result.nit),
            }

    if best is None:
        raise RuntimeError(f'No finite Beta-Binomial fit for k={m}.')
    return best

# ============================================================================
# 5. Information criteria and sequential model selection helpers
# ============================================================================
def compute_criteria(ll, p, n_sites, resp=None):
    """Compute AIC, AICc, BIC, and ICL for a fitted candidate model.

    ICL is computed from BIC with a posterior-classification entropy penalty
    when component responsibilities are available.
    """
    n=max(int(n_sites),1)
    aic = -2.0*ll + 2.0*p
    aicc = aic + (2.0*p*(p+1.0))/max(n-p-1.0,1.0)
    bic = -2.0*ll + p*np.log(n)
    icl = bic
    if resp is not None:
        with np.errstate(divide='ignore', invalid='ignore'):
            ent = -np.nansum(resp*np.log(np.clip(resp,1e-12,1.0)))
        icl = bic - 2.0*ent
    return {"AIC":aic,"AICc":aicc,"BIC":bic,"ICL":icl}

def violates_threshold(pi, alpha, min_thr):
    """Return True when any fitted pi or alpha component is below min_thr."""
    try:
        return (np.any(np.asarray(pi) < min_thr) or np.any(np.asarray(alpha) < min_thr))
    except Exception:
        return True

def pick_best(results_by_k, which):
    """Global minimum criterion selector retained for backward compatibility."""
    key = which.upper(); best_k=None; best_score=None
    for h,r in results_by_k.items():
        s = r["crit"].get(key, np.nan)
        if np.isnan(s) or np.isnan(r["ll"]): continue
        if best_score is None or s<best_score:
            best_score=s; best_k=h
    return (None,None) if best_k is None else (best_k, results_by_k[best_k])


def criterion_improves(previous_score, current_score):
    """Return True only when the information criterion strictly decreases."""
    return (
        np.isfinite(previous_score)
        and np.isfinite(current_score)
        and current_score < previous_score
    )

# ============================================================================
# 6. End-to-end analysis for one sample
# ============================================================================
def run_pipeline(genome_file, input_file, input_type, output_dir, genome_name, genome_len,
                 init_method='jenks', criterion='bic', max_k=4, min_threshold=0.01,
                 alt_frac_threshold=0.05, all_criteria=False, panel_file=None,
                 vcf_sample=None, preprocess_vcf=False, bcftools_path="bcftools",
                 model='binomial', rho_min=1e-7, rho_max=0.5,
                 rho_starts=(0.001, 0.005, 0.02, 0.05), bb_maxiter=1000):
    """Run the complete StrainSolver analysis for one BAM or VCF/BCF file.

    Processing stages
    -----------------
    1. Resolve the requested input pathway (direct BAM, provided VCF, or
       explicit BAM->VCF preprocessing), optionally restricted to a SNP panel.
    2. Extract allele counts and apply the alternate-fraction filter.
    3. Fit candidate mixture sizes sequentially from m=2 through max_k.
    4. Stop at the first non-improvement of the requested information
       criterion and apply the minimum pi/alpha fallback rule.
    5. Write parameter estimates, model-selection results, SNP assignments,
       dispersion diagnostics, and timing information.

    The function deliberately keeps preprocessing mode and statistical model
    separate: --preprocess_vcf changes how allele counts are obtained, whereas
    --model chooses Binomial versus Beta-Binomial fitting.
    """

    os.makedirs(output_dir, exist_ok=True)
    total_t0 = time.perf_counter()
    model = normalize_model_name(model)

    # Optional fair-runtime pathway: start from BAM, create a MixInfect2-style
    # VCF internally, then feed that VCF to the selected StrainSolver model.
    vcf_creation_seconds = 0.0
    generated_vcf = None
    analysis_input_file = input_file
    analysis_input_type = input_type

    # Make the selected input pathway explicit. VCF generation is never automatic:
    # it occurs only for BAM input when --preprocess_vcf is supplied.
    if input_type == "bam" and preprocess_vcf:
        print("Input mode: BAM -> VCF -> StrainSolver", flush=True)
        print(f"Source BAM: {input_file}", flush=True)
        print("Generating intermediate VCF with BCFtools...", flush=True)
    elif input_type == "bam":
        print("Input mode: direct BAM", flush=True)
        print(f"BAM file: {input_file}", flush=True)
        print("No BAM-to-VCF preprocessing requested.", flush=True)
    elif input_type == "vcf":
        print("Input mode: user-provided VCF", flush=True)
        print(f"VCF file: {input_file}", flush=True)
        print("Using provided VCF directly; no BAM-to-VCF preprocessing will be performed.", flush=True)

    if input_type == "bam" and preprocess_vcf:
        vcf_t0 = time.perf_counter()
        generated_vcf = os.path.join(output_dir, "strainsolver_input.vcf")
        generate_mixinfect2_style_vcf(
            input_file, genome_file, generated_vcf, bcftools_path=bcftools_path
        )
        vcf_creation_seconds = time.perf_counter() - vcf_t0
        analysis_input_file = generated_vcf
        analysis_input_type = "vcf"
        print(f"Generated VCF: {generated_vcf}", flush=True)
        print(
            f"BAM->VCF preprocessing completed in {vcf_creation_seconds:.3f}s",
            flush=True,
        )
        print("Analyzing generated VCF with StrainSolver...", flush=True)

    site_t0 = time.perf_counter()
    selected_vcf_sample = None
    if analysis_input_type == "bam":
        if panel_file:
            print(f"Input: BAM; site source: predefined panel -> {panel_file}", flush=True)
            snps = fetch_panel_polymorphic_sites(genome_name, analysis_input_file, output_dir, panel_file)
            site_mode = "bam_panel"
        else:
            print("Input: BAM; site source: whole-genome polymorphic-site discovery", flush=True)
            snps = fetch_polymorphic_sites(genome_len, genome_name, analysis_input_file, output_dir)
            site_mode = "bam_whole_genome"
    elif analysis_input_type == "vcf":
        if preprocess_vcf:
            site_mode = "bam_to_vcf_panel" if panel_file else "bam_to_vcf"
            if panel_file:
                print(f"Generated VCF site source: predefined panel -> {panel_file}", flush=True)
            else:
                print("Generated VCF site source: eligible SNP records genome-wide", flush=True)
        elif panel_file:
            print(f"Provided VCF site source: predefined panel -> {panel_file}", flush=True)
            site_mode = "vcf_panel"
        else:
            print("Provided VCF site source: eligible SNP records genome-wide", flush=True)
            site_mode = "vcf"
        snps, selected_vcf_sample = fetch_vcf_polymorphic_sites(
            analysis_input_file, genome_name, output_dir, panel_file=panel_file,
            vcf_sample=vcf_sample
        )
    else:
        raise ValueError(f"Unsupported analysis_input_type: {analysis_input_type}")
    site_seconds = time.perf_counter() - site_t0

    filter_t0 = time.perf_counter()
    ref_bases = check_reference_bases(snps, genome_file)
    filtered = filter_snps(snps, ref_bases, alt_frac_threshold=alt_frac_threshold)
    filter_seconds = time.perf_counter() - filter_t0
    n_sites=len(filtered)
    model_t0 = time.perf_counter()

    print(
        f"Sites: raw_polymorphic={len(snps)}, after_alt_filter={n_sites}; "
        f"site_extraction_seconds={site_seconds:.3f}", flush=True
    )
    print(f"Model: {model}", flush=True)

    # Preserve the original first seven columns; append model-specific details.
    mtab = os.path.join(output_dir,"model_selection_table.tsv")
    with open(mtab,"w") as g:
        g.write(
            "k\tll\tAIC\tAICc\tBIC\tICL\tn_sites\tmodel\trho\t"
            "optimizer_success\toptimizer_iterations\toptimizer_message\n"
        )

    if n_sites==0:
        print("No SNPs after filtering.", flush=True)
        empty_result = {
            "k":1, "pi":np.array([1.0]), "alpha":np.array([1.0]),
            "rho":np.nan, "model":model
        }
        write_estimates_in_place(output_dir, empty_result, n_sites=0, model=model)
        write_runtime_summary(
            output_dir, site_mode, site_seconds, filter_seconds, model_t0,
            total_t0, 0, panel_file, input_file, input_type,
            selected_vcf_sample, vcf_creation_seconds, generated_vcf,
            model=model
        )
        return

    results_by_k={}
    ratios = np.array([a/t for _,t,a in filtered], dtype=float)
    uniq = np.unique(np.round(ratios, decimals=6))
    key = criterion.upper()

    # Sequential information-criterion selection:
    # fit k=2 first, then increase k one at a time. Continue only while the
    # selected criterion strictly improves; stop at the first non-improvement.
    best_k = None
    r = None
    previous_score = None

    for h in range(2, max_k+1):
        if uniq.size < h:
            print(
                f"[sequential] Cannot fit k={h}: only {uniq.size} unique "
                "allele-frequency values; stopping.",
                flush=True,
            )
            break

        try:
            if model == 'binomial':
                pi, alpha, ll, resp = EM(filtered, h, init_method=init_method)
                fit = {
                    'k': h,
                    'pi': np.asarray(pi, dtype=float),
                    'alpha': np.asarray(alpha, dtype=float),
                    'rho': np.nan,
                    'll': float(ll),
                    'resp': resp,
                    'optimizer_success': True,
                    'optimizer_message': 'EM',
                    'optimizer_iterations': np.nan,
                }
                n_params = 2 * h - 2
            else:
                fit = fit_beta_binomial_mixture(
                    filtered,
                    h,
                    init_method=init_method,
                    rho_min=rho_min,
                    rho_max=rho_max,
                    rho_starts=tuple(rho_starts),
                    maxiter=bb_maxiter,
                )
                pi = fit['pi']; alpha = fit['alpha']; ll = fit['ll']; resp = fit['resp']
                n_params = 2 * h - 1
                print(
                    f"[beta-binomial] k={h}: rho={fit['rho']:.8f}; "
                    f"optimizer_success={fit['optimizer_success']}",
                    flush=True,
                )
        except Exception as e:
            print(f"[sequential] Fit failed for k={h}: {e}; stopping.", flush=True)
            break

        crit={"AIC":np.nan,"AICc":np.nan,"BIC":np.nan,"ICL":np.nan}
        if np.isfinite(ll):
            crit = compute_criteria(ll, n_params, n_sites, resp=resp)

        fit['crit'] = crit
        fit['model'] = model
        results_by_k[h] = fit
        current_score = crit.get(key, np.nan)

        if not np.isfinite(current_score) or not np.isfinite(ll):
            print(
                f"[sequential] {key} not improved for k={h}; stopping.",
                flush=True,
            )
            break

        print(f"[sequential] k={h}: {key}={current_score:.6f}", flush=True)

        if best_k is None:
            best_k = h
            r = results_by_k[h]
            previous_score = current_score
            continue

        if criterion_improves(previous_score, current_score):
            print(
                f"[sequential] {key} improved from {previous_score:.6f} "
                f"to {current_score:.6f}; continuing with k={h}.",
                flush=True,
            )
            best_k = h
            r = results_by_k[h]
            previous_score = current_score
        else:
            print(
                f"[sequential] {key} did not improve at k={h} "
                f"({current_score:.6f} >= {previous_score:.6f}); "
                f"stopping and selecting k={best_k}.",
                flush=True,
            )
            break

    # Save only the models that were actually evaluated before stopping.
    with open(mtab,"a") as g:
        for h in sorted(results_by_k):
            rr=results_by_k[h]; c=rr["crit"]
            if (np.isnan(rr["ll"]) or np.isnan(c["AIC"]) or np.isnan(c["AICc"]) or
                np.isnan(c["BIC"]) or np.isnan(c["ICL"])):
                continue
            rho_val = rr.get('rho', np.nan)
            rho_text = "" if not np.isfinite(rho_val) else f"{rho_val:.10g}"
            opt_success = rr.get('optimizer_success', '')
            opt_iter = rr.get('optimizer_iterations', '')
            if isinstance(opt_iter, float) and np.isnan(opt_iter):
                opt_iter = ''
            opt_msg = str(rr.get('optimizer_message', '')).replace('\t', ' ').replace('\n', ' ')
            g.write(
                f"{h}\t{rr['ll']:.6f}\t{c['AIC']:.6f}\t{c['AICc']:.6f}\t"
                f"{c['BIC']:.6f}\t{c['ICL']:.6f}\t{n_sites}\t{model}\t"
                f"{rho_text}\t{opt_success}\t{opt_iter}\t{opt_msg}\n"
            )

    if best_k is None:
        empty_result = {
            "k":1, "pi":np.array([1.0]), "alpha":np.array([1.0]),
            "rho":np.nan, "model":model
        }
        write_estimates_in_place(output_dir, empty_result, n_sites=n_sites, model=model)
        write_runtime_summary(
            output_dir, site_mode, site_seconds, filter_seconds, model_t0,
            total_t0, n_sites, panel_file, input_file, input_type,
            selected_vcf_sample, vcf_creation_seconds, generated_vcf,
            model=model
        )
        return

    # Preserve the original threshold fallback rule: after sequential model
    # selection, reject a selected model if any pi or alpha is below min_threshold
    # and fall back to the already-fitted k-1 model.
    k_cur=best_k
    while k_cur>1 and violates_threshold(r["pi"], r["alpha"], min_threshold):
        print(f"[revert] Sequential {criterion.upper()} selected k={k_cur} but min(pi/alpha) < {min_threshold:.3f}; falling back to k={k_cur-1}", flush=True)
        k_cur-=1
        r = results_by_k.get(
            k_cur,
            {"k":1,"pi":[1.0],"alpha":[1.0],"rho":np.nan,"resp":None,"crit":{},"model":model}
        )

    if k_cur>=2:
        r_to_write=dict(r); r_to_write["k"]=k_cur
    else:
        r_to_write={
            "k":1,"pi":np.array([1.0]),"alpha":np.array([1.0]),
            "rho":np.nan,"model":model
        }

    write_estimates_in_place(
        output_dir,
        r_to_write,
        n_sites=n_sites,
        filtered=filtered if k_cur>=2 else None,
        ref_bases=ref_bases if k_cur>=2 else None,
        model=model,
    )
    write_runtime_summary(
        output_dir, site_mode, site_seconds, filter_seconds,
        model_t0, total_t0, n_sites, panel_file, input_file,
        input_type, selected_vcf_sample, vcf_creation_seconds,
        generated_vcf, model=model
    )

# ============================================================================
# 7. Output files, timing, and dispersion diagnostics
# ============================================================================
def write_runtime_summary(out_dir, site_mode, site_seconds, filter_seconds,
                          model_t0, total_t0, n_sites, panel_file=None,
                          input_file=None, input_type=None, vcf_sample=None,
                          vcf_creation_seconds=0.0, generated_vcf=None,
                          model='binomial'):
    """Write wall-clock timing and provenance information for one sample."""
    model_seconds = time.perf_counter() - model_t0
    total_seconds = time.perf_counter() - total_t0
    path = os.path.join(out_dir, "timing.txt")
    with open(path, "w") as f:
        f.write(f"model={normalize_model_name(model)}\n")
        if input_type:
            f.write(f"input_type={input_type}\n")
        if input_file:
            f.write(f"input_file={os.path.abspath(input_file)}\n")
        if vcf_sample:
            f.write(f"vcf_sample={vcf_sample}\n")
        if generated_vcf:
            f.write(f"generated_vcf={os.path.abspath(generated_vcf)}\n")
        f.write(f"site_mode={site_mode}\n")
        f.write(f"vcf_creation_seconds={vcf_creation_seconds:.6f}\n")
        if panel_file:
            f.write(f"panel_file={os.path.abspath(panel_file)}\n")
        f.write(f"n_sites={int(n_sites)}\n")
        f.write(f"site_extraction_seconds={site_seconds:.6f}\n")
        f.write(f"filtering_seconds={filter_seconds:.6f}\n")
        f.write(f"model_fitting_seconds={model_seconds:.6f}\n")
        f.write(f"total_seconds={total_seconds:.6f}\n")
    print(
        f"Timing: vcf_creation={vcf_creation_seconds:.3f}s, "
        f"extraction={site_seconds:.3f}s, filtering={filter_seconds:.3f}s, "
        f"model={model_seconds:.3f}s, total={total_seconds:.3f}s", flush=True
    )



def compute_posterior_weighted_dispersion(filtered, r, model='binomial'):
    """
    Posterior-weighted Pearson-type residual dispersion for the selected model.

    Binomial:
        Var(X_i | Z_i=j,T_i) =
            T_i*pi_j*(1-pi_j)

    Common-rho Beta-Binomial:
        Var(X_i | Z_i=j,T_i) =
            T_i*pi_j*(1-pi_j) * [1 + (T_i-1)*rho]

    The diagnostic is
        phi_hat =
          sum_i sum_j gamma_ij * (X_i-T_i*pi_j)^2 / Var_ij
          -------------------------------------------------
                         n - p

    with p = 2m-2 for the Binomial model and p = 2m-1 for the
    common-rho Beta-Binomial model.

    For a final m=1 fallback the statistic is treated as undefined, matching
    the convention used in the manuscript sensitivity analysis.
    """
    model = normalize_model_name(r.get('model', model))
    k = int(r.get('k', 1))

    out = {
        'model': model,
        'm': k,
        'n_sites': int(len(filtered)) if filtered is not None else 0,
        'n_parameters': np.nan,
        'dispersion_df': np.nan,
        'dispersion_numerator': np.nan,
        'phi': np.nan,
        'rho': np.nan,
        'll': np.nan,
        'AIC': np.nan,
        'AICc': np.nan,
        'BIC': np.nan,
        'ICL': np.nan,
        'pi': np.array([], dtype=float),
        'alpha': np.array([], dtype=float),
        'min_pi': np.nan,
        'min_alpha': np.nan,
    }

    pi = np.atleast_1d(r.get('pi', np.array([1.0]))).astype(float)
    alpha = np.atleast_1d(r.get('alpha', np.array([1.0]))).astype(float)
    out['pi'] = pi.copy()
    out['alpha'] = alpha.copy()
    out['min_pi'] = float(np.nanmin(pi)) if pi.size else np.nan
    out['min_alpha'] = float(np.nanmin(alpha)) if alpha.size else np.nan

    # Final m=1 results deliberately have undefined rho/BIC/phi.
    if k < 2 or filtered is None or len(filtered) == 0:
        return out

    resp = r.get('resp', None)
    if resp is None:
        return out

    resp = np.asarray(resp, dtype=float)
    if resp.shape != (len(filtered), k):
        return out

    T = np.asarray([d[1] for d in filtered], dtype=float)
    X = np.asarray([d[2] for d in filtered], dtype=float)

    if model == 'binomial':
        p = 2 * k - 2
        rho = np.nan
    else:
        p = 2 * k - 1
        rho = float(r.get('rho', np.nan))
        if not np.isfinite(rho):
            return out
        out['rho'] = rho

    means = T[:, None] * pi[None, :]
    variances = T[:, None] * pi[None, :] * (1.0 - pi[None, :])

    if model == 'beta-binomial':
        variances = variances * (1.0 + (T[:, None] - 1.0) * rho)

    valid = np.isfinite(variances) & (variances > 0.0)
    pearson = np.zeros_like(variances, dtype=float)
    pearson[valid] = (
        (X[:, None] - means)[valid] ** 2 / variances[valid]
    )

    numerator = float(np.sum(resp * pearson))
    df = int(len(filtered) - p)

    out['n_parameters'] = int(p)
    out['dispersion_df'] = df
    out['dispersion_numerator'] = numerator
    if df > 0 and np.isfinite(numerator):
        out['phi'] = numerator / df

    ll = r.get('ll', np.nan)
    out['ll'] = float(ll) if np.isfinite(ll) else np.nan

    crit = r.get('crit', {}) or {}
    for key in ('AIC', 'AICc', 'BIC', 'ICL'):
        val = crit.get(key, np.nan)
        out[key] = float(val) if np.isfinite(val) else np.nan

    return out


def _format_parameter_vector(values, digits=10):
    """Compact, reproducible formatting for pi/alpha diagnostic output."""
    arr = np.atleast_1d(values).astype(float)
    return ",".join(
        f"{v:.{digits}g}" if np.isfinite(v) else "nan" for v in arr
    )


def write_dispersion_diagnostics(out_dir, filtered, r, model='binomial', diag=None):
    """Write selected-model residual/overdispersion diagnostics as key=value text."""
    if diag is None:
        diag = compute_posterior_weighted_dispersion(
            filtered, r, model=model
        )
    path = os.path.join(out_dir, 'dispersion_diagnostics.txt')
    ordered = [
        'model', 'm', 'n_sites', 'n_parameters',
        'pi', 'alpha',
        'dispersion_df', 'dispersion_numerator', 'phi', 'rho',
        'll', 'AIC', 'AICc', 'BIC', 'ICL',
        'min_pi', 'min_alpha'
    ]
    with open(path, 'w') as f:
        for key in ordered:
            value = diag.get(key, np.nan)
            if key in {'pi', 'alpha'}:
                f.write(f"{key}={_format_parameter_vector(value)}\n")
            elif isinstance(value, (float, np.floating)):
                if np.isfinite(value):
                    f.write(f"{key}={value:.10g}\n")
                else:
                    f.write(f"{key}=nan\n")
            else:
                f.write(f"{key}={value}\n")

    phi = diag.get('phi', np.nan)
    rho = diag.get('rho', np.nan)
    bic = diag.get('BIC', np.nan)
    pi_text = _format_parameter_vector(diag.get('pi', []))
    alpha_text = _format_parameter_vector(diag.get('alpha', []))

    if diag['model'] == 'beta-binomial':
        print(
            "Beta-Binomial dispersion summary: "
            f"m={diag['m']}, "
            f"pi=[{pi_text}], alpha=[{alpha_text}], "
            f"phi={phi if np.isfinite(phi) else 'NA'}, "
            f"rho={rho if np.isfinite(rho) else 'NA'}, "
            f"BIC={bic if np.isfinite(bic) else 'NA'}",
            flush=True,
        )
    else:
        print(
            "Binomial residual-dispersion check: "
            f"m={diag['m']}, pi=[{pi_text}], alpha=[{alpha_text}], "
            f"phi={phi if np.isfinite(phi) else 'NA'}, "
            f"BIC={bic if np.isfinite(bic) else 'NA'}. "
            "The Beta-Binomial dispersion parameter rho is not estimated in "
            "Binomial mode; use --model beta-binomial to estimate rho.",
            flush=True,
        )
    print(f"Saved diagnostics: {path}", flush=True)
    return diag

def write_estimates_in_place(out_dir, r, n_sites, filtered=None, ref_bases=None,
                             model='binomial'):
    """Write the selected model and, when available, 1-based SNP assignments.

    ``estimated_parameters.txt`` is intended as the compact primary result.
    ``strain_snps.txt`` is written only for selected mixtures with posterior
    component assignments. Its positions are converted from internal 0-based
    indexing to conventional 1-based genomic coordinates.
    """
    model = normalize_model_name(r.get('model', model))
    k=int(r["k"])
    pi=np.atleast_1d(r.get("pi",np.array([1.0]))).astype(float)
    alpha=np.atleast_1d(r.get("alpha",np.array([1.0]))).astype(float)
    rho=float(r.get('rho', np.nan))
    if k==1: pi=np.array([1.0]); alpha=np.array([1.0])

    # Compute the selected-model dispersion summary once so that the same phi
    # value is written consistently to both estimated_parameters.txt and
    # dispersion_diagnostics.txt.
    diag = compute_posterior_weighted_dispersion(
        filtered if k >= 2 else None, r, model=model
    )
    phi = float(diag.get('phi', np.nan))

    est_path=os.path.join(out_dir,'estimated_parameters.txt')
    with open(est_path,'w') as f:
        # Keep the original first four lines unchanged for downstream parsers.
        f.write(f"haplotypes: {k}\n")
        f.write("pi: " + "\t".join(f"{p:.8f}" for p in pi) + "\n")
        f.write("alpha: " + "\t".join(f"{a:.8f}" for a in alpha) + "\n")
        f.write(f"n_sites: {int(n_sites)}\n")
        f.write(f"model: {model}\n")
        f.write("phi: " + (f"{phi:.10f}" if np.isfinite(phi) else "nan") + "\n")
        if model == 'beta-binomial':
            f.write("rho: " + (f"{rho:.10f}" if np.isfinite(rho) else "nan") + "\n")
        else:
            f.write("note: phi is a Pearson residual-dispersion diagnostic; "
                    "rho is only estimated with --model beta-binomial\n")
        if k==1:
            f.write("note: no mixture detected (collapsed to k=1)\n")
    print(f"Saved: {est_path}", flush=True)

    if k>=2 and filtered is not None and ref_bases is not None and ("resp" in r) and (r["resp"] is not None):
        strain_snps={f"Strain_{i+1}":[] for i in range(k)}
        resp=r["resp"]
        for idx,(pos,total,alt) in enumerate(filtered):
            j_hat=int(np.argmax(resp[idx]))
            strain_snps[f"Strain_{j_hat+1}"].append(f"ALT,{pos + 1}")
        snp_path=os.path.join(out_dir,'strain_snps.txt')
        with open(snp_path,'w') as f:
            for s,snps in strain_snps.items():
                f.write(f">{s}\n")
                for snp in snps: f.write(f"{snp}\n")
        print(f"Saved SNPs to: {snp_path}", flush=True)

    # Always write a selected-model dispersion diagnostic. For m=1, phi/rho/BIC
    # are intentionally recorded as undefined (nan).
    write_dispersion_diagnostics(
        out_dir,
        filtered if k >= 2 else None,
        r,
        model=model,
        diag=diag,
    )

# ============================================================================
# 8. Batch processing and command-line interface
# ============================================================================
def _strip_vcf_extension(path):
    """Return a stable sample/output name from common VCF/BCF extensions."""
    name = os.path.basename(path)
    for suffix in (".vcf.gz", ".vcf.bgz", ".vcf", ".bcf"):
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return os.path.splitext(name)[0]


def run_all_input_files(genome_file, input_dir, input_type, output_root,
                        genome_name, genome_len, init_method='jenks',
                        criterion='bic', max_k=4, min_threshold=0.01,
                        alt_frac_threshold=0.05, all_criteria=False,
                        panel_file=None, vcf_sample=None, preprocess_vcf=False,
                        bcftools_path="bcftools", model='binomial',
                        rho_min=1e-7, rho_max=0.5,
                        rho_starts=(0.001, 0.005, 0.02, 0.05),
                        bb_maxiter=1000):
    """Process every supported input file in a directory non-recursively.

    Each BAM or VCF/BCF file gets a separate output subdirectory. Users should
    therefore avoid leaving intermediate BAMs or unrelated VCFs in the input
    directory unless they intend those files to be analyzed as samples.
    """
    if input_type == "bam":
        input_files = sorted(glob.glob(os.path.join(input_dir, "*.bam")))
    elif input_type == "vcf":
        candidates = []
        for pattern in ("*.vcf", "*.vcf.gz", "*.vcf.bgz", "*.bcf"):
            candidates.extend(glob.glob(os.path.join(input_dir, pattern)))
        input_files = sorted(set(candidates))
    else:
        raise ValueError(f"Unsupported input_type: {input_type}")

    model = normalize_model_name(model)
    print(f"Found {len(input_files)} {input_type.upper()} files.", flush=True)
    print(f"Selected model: {model}", flush=True)
    for input_path in input_files:
        if input_type == "bam":
            sample_name = os.path.splitext(os.path.basename(input_path))[0]
        else:
            sample_name = _strip_vcf_extension(input_path)

        outdir = os.path.join(output_root, sample_name)
        os.makedirs(outdir, exist_ok=True)
        print(f"\nProcessing: {sample_name}", flush=True)
        try:
            run_pipeline(
                genome_file, input_path, input_type, outdir, genome_name,
                genome_len, init_method, criterion, max_k, min_threshold,
                alt_frac_threshold, all_criteria, panel_file, vcf_sample,
                preprocess_vcf, bcftools_path, model, rho_min, rho_max,
                rho_starts, bb_maxiter
            )
        except Exception as e:
            print(f"Failed to process {sample_name}: {e}", flush=True)

def auto_detect_genome_len(fasta_path):
    """Return the length of the single-sequence reference FASTA."""
    seq = str(SeqIO.read(fasta_path, "fasta").seq)
    return len(seq)


if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description=(
            "StrainSolver pipeline with BAM or VCF input, optional SNP panel, "
            "Binomial or common-rho Beta-Binomial likelihood, sequential "
            "information-criterion stopping, robust initialization, and "
            "revert-by-threshold."
        )
    )
    p.add_argument("--genome_file", required=True)

    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--bam_file_loc",
        help="Directory with one or more BAM files (non-recursive)."
    )
    source.add_argument(
        "--vcf_file_loc",
        help=(
            "Directory with one or more VCF/VCF.GZ/BCF files (non-recursive). "
            "VCF records must contain sample FORMAT/AD allele depths."
        )
    )

    p.add_argument("--output_root", required=True)
    p.add_argument("--genome_name", required=True)
    p.add_argument("--genome_len", type=int, default=None)
    p.add_argument("--init_method", choices=["jenks", "kmeans"], default="jenks")
    p.add_argument("--criterion", choices=["bic", "aic", "aicc", "icl"], default="bic")
    p.add_argument("--max_k", type=int, default=4)
    p.add_argument("--min_threshold", type=float, default=0.01)
    p.add_argument(
        "--model", default="binomial",
        choices=["binomial", "beta-binomial", "beta_binomial", "betabinomial"],
        help=(
            "Observation model used for mixture fitting. 'binomial' preserves "
            "the original StrainSolver EM; 'beta-binomial' fits a common-rho "
            "overdispersed extension (default: binomial)."
        )
    )
    p.add_argument(
        "--rho_min", type=float, default=1e-7,
        help="Beta-Binomial only: lower bound for common rho (default 1e-7)."
    )
    p.add_argument(
        "--rho_max", type=float, default=0.5,
        help="Beta-Binomial only: upper bound for common rho (default 0.5)."
    )
    p.add_argument(
        "--rho_starts", type=float, nargs="+",
        default=[0.001, 0.005, 0.02, 0.05],
        help=(
            "Beta-Binomial only: starting rho values for multi-start "
            "L-BFGS-B optimization."
        )
    )
    p.add_argument(
        "--bb_maxiter", type=int, default=1000,
        help="Beta-Binomial only: maximum L-BFGS-B iterations per rho start."
    )
    p.add_argument(
        "--alt_frac_threshold", type=float, default=0.05,
        help="Retain SNPs where alt_count/total > this threshold (default 0.05)."
    )
    p.add_argument(
        "--alt-freq-min", type=float, dest="alt_frac_threshold",
        help=argparse.SUPPRESS
    )
    p.add_argument(
        "--panel_file", default=None,
        help=(
            "Optional whitespace/tab-delimited SNP panel. The first two usable "
            "columns must be CHROM and 1-based POS; additional columns are ignored. "
            "Works with either BAM or VCF input."
        )
    )
    p.add_argument(
        "--vcf_sample", default=None,
        help=(
            "Sample column to use for VCF input. Optional for single-sample VCFs; "
            "required when a VCF contains multiple samples."
        )
    )
    p.add_argument(
        "--preprocess_vcf", action="store_true",
        help=(
            "BAM input only: internally create a MixInfect2-style SNP VCF with "
            "BCFtools, then analyze that VCF. BAM->VCF time is included in "
            "total runtime. Useful for fair end-to-end runtime benchmarking."
        )
    )
    p.add_argument(
        "--bcftools_path", default="bcftools",
        help=(
            "BCFtools executable used by --preprocess_vcf "
            "(default: bcftools from PATH)."
        )
    )
    p.add_argument("--all_criteria", action="store_true")

    args = p.parse_args()
    g_len = (
        args.genome_len if args.genome_len is not None
        else auto_detect_genome_len(args.genome_file)
    )

    if args.bam_file_loc:
        input_dir = args.bam_file_loc
        input_type = "bam"
    else:
        input_dir = args.vcf_file_loc
        input_type = "vcf"

    if args.preprocess_vcf and input_type != "bam":
        p.error("--preprocess_vcf can only be used with --bam_file_loc")

    try:
        args.model = normalize_model_name(args.model)
    except ValueError as e:
        p.error(str(e))

    if not (0.0 <= args.rho_min < args.rho_max < 1.0):
        p.error("Require 0 <= --rho_min < --rho_max < 1")

    run_all_input_files(
        args.genome_file, input_dir, input_type, args.output_root,
        args.genome_name, g_len, args.init_method, args.criterion,
        args.max_k, args.min_threshold, args.alt_frac_threshold,
        args.all_criteria, args.panel_file, args.vcf_sample,
        args.preprocess_vcf, args.bcftools_path, args.model,
        args.rho_min, args.rho_max, args.rho_starts, args.bb_maxiter
    )
