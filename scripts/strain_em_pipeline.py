#!/usr/bin/env python3
import warnings, os, glob, numpy as np, pysam
from Bio import SeqIO
import jenkspy
from sklearn.cluster import KMeans
from scipy.optimize import fsolve
from scipy.special import comb
import argparse

import random
random.seed(42); np.random.seed(42)
warnings.filterwarnings("ignore", category=RuntimeWarning)

SEQUENCE_ERROR = 3

# ---------------------------
# I/O: sites (reuse if present)
# ---------------------------
def fetch_polymorphic_sites(genome_len, genome_name, bam_path, res_dir, tick=100000):
    """
    If <res_dir>/polymorphic_sites.txt exists, reuse it.
    Otherwise compute from BAM pileup and write it (printing simple progress ticks).
    """
    poly_path = os.path.join(res_dir, 'polymorphic_sites.txt')
    # FIX: correct getsize call
    if os.path.exists(poly_path) and os.path.getsize(poly_path) > 0:
        print(f"SNPs -> reuse {poly_path}", flush=True)
        data = []
        with open(poly_path) as f:
            for line in f:
                parts = line.strip().split()
                data.append([int(parts[0])] + list(map(int, parts[1:])))
        return data

    print("SNPs -> create polymorphic_sites.txt (progress in positions):", flush=True)
    res = [{'A':0,'C':0,'G':0,'T':0} for _ in range(genome_len)]
    samfile = pysam.AlignmentFile(bam_path, 'rb')
    last_tick = 0
    for pileupColumn in samfile.pileup(genome_name, 0, genome_len):
        pos = pileupColumn.pos
        if pos >= last_tick:
            print(pos, end=' ', flush=True)
            last_tick += tick
        tmp = {'A':0,'C':0,'G':0,'T':0}
        for read in pileupColumn.pileups:
            if not read.is_del and not read.is_refskip:
                base = read.alignment.query_sequence[read.query_position].upper()
                if base in tmp:
                    tmp[base] += 1
        if 0 <= pos < genome_len:
            res[pos] = tmp
    samfile.close(); print("", flush=True)

    snps = []
    for i, bc in enumerate(res):
        counts = [bc[nt] for nt in 'ACGT']
        if sum(c > SEQUENCE_ERROR for c in counts) > 1:
            snps.append([i] + counts)
    with open(poly_path, 'w') as f:
        for row in snps:
            f.write('\t'.join(map(str,row))+'\n')
    return snps

def check_reference_bases(snp_data, fasta_path):
    ref = str(SeqIO.read(fasta_path, "fasta").seq)
    return {row[0]: ref[row[0]].upper() for row in snp_data}

def filter_snps(snp_data, ref_bases, alt_frac_threshold=0.05):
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

# ---------------------------
# Inits
# ---------------------------
def initial_params_jenks(data, numHaps):
    ratios = [x[2]/x[1] for x in data]
    breaks = jenkspy.jenks_breaks(ratios, n_classes=numHaps)
    labels = np.digitize(ratios, breaks[1:], right=True)
    labels = np.asarray(labels)
    alpha = [np.mean(labels==i) for i in range(numHaps)]
    pi = [np.median([ratios[j] for j in range(len(ratios)) if labels[j]==i]) or 0.1 for i in range(numHaps)]
    pi = np.array(pi); pi[-1] = 1.0 - sum(pi[:-1]); alpha[-1] = 1.0 - sum(alpha[:-1])
    return pi, alpha

def initial_params_kmeans(data, numHaps):
    ratios = np.array([[x[2]/x[1]] for x in data])
    kmeans = KMeans(n_clusters=numHaps, random_state=42).fit(ratios)
    labels = kmeans.labels_
    alpha = [np.mean(labels==i) for i in range(numHaps)]
    pi = [np.median(ratios[labels==i]) for i in range(numHaps)]
    pi = np.array(pi); pi[-1] = 1.0 - sum(pi[:-1]); alpha[-1] = 1.0 - sum(alpha[:-1])
    return pi, alpha

# ---------------------------
# Core math
# ---------------------------
def find_pi(numHaps, post, x1, x2, p_init):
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
    x2 = np.array([d[2] for d in data]); x1 = np.array([d[1] for d in data]) - x2
    ll=0.0
    for i in range(len(data)):
        mix = sum(alpha[j]*comb(x1[i]+x2[i],x2[i])*pi[j]**x2[i]*(1-pi[j])**x1[i] for j in range(len(alpha)))
        ll += np.log(mix + 1e-10)
    return ll

def EM(data, numHaps, max_iter=300, tol=1e-5, init_method='jenks'):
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

# ---------------------------
# Model selection
# ---------------------------
def compute_criteria(ll, p, n_sites, resp=None):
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
    try:
        return (np.any(np.asarray(pi) < min_thr) or np.any(np.asarray(alpha) < min_thr))
    except Exception:
        return True

def pick_best(results_by_k, which):
    key = which.upper(); best_k=None; best_score=None
    for h,r in results_by_k.items():
        s = r["crit"].get(key, np.nan)
        if np.isnan(s) or np.isnan(r["ll"]): continue
        if best_score is None or s<best_score:
            best_score=s; best_k=h
    return (None,None) if best_k is None else (best_k, results_by_k[best_k])

# ---------------------------
# Orchestration
# ---------------------------
def run_pipeline(genome_file, bam_file, output_dir, genome_name, genome_len,
                 init_method='jenks', criterion='bic', max_k=4, min_threshold=0.01,
                 alt_frac_threshold=0.05, all_criteria=False):

    os.makedirs(output_dir, exist_ok=True)

    snps = fetch_polymorphic_sites(genome_len, genome_name, bam_file, output_dir)
    ref_bases = check_reference_bases(snps, genome_file)
    filtered = filter_snps(snps, ref_bases, alt_frac_threshold=alt_frac_threshold)
    n_sites=len(filtered)

    # Always write a model table header (helps debugging)
    mtab = os.path.join(output_dir,"model_selection_table.tsv")
    with open(mtab,"w") as g:
        g.write("k\tll\tAIC\tAICc\tBIC\tICL\tn_sites\n")

    if n_sites==0:
        print("No SNPs after filtering.", flush=True)
        write_estimates_in_place(output_dir, {"k":1,"pi":np.array([1.0]),"alpha":np.array([1.0])}, n_sites=0)
        return

    results_by_k={}
    ratios = np.array([a/t for _,t,a in filtered], dtype=float)
    uniq = np.unique(np.round(ratios, decimals=6))

    for h in range(2, max_k+1):
        if uniq.size < h:
            results_by_k[h] = {"k":h,"pi":[np.nan],"alpha":[np.nan],"ll":np.nan,"resp":None,
                               "crit":{"AIC":np.nan,"AICc":np.nan,"BIC":np.nan,"ICL":np.nan}}
            continue
        try:
            pi, alpha, ll, resp = EM(filtered, h, init_method=init_method)
        except Exception:
            pi, alpha, ll, resp = [np.nan],[np.nan],np.nan,None

        crit={"AIC":np.nan,"AICc":np.nan,"BIC":np.nan,"ICL":np.nan}
        if not np.isnan(ll):
            crit = compute_criteria(ll, 2 * h - 2, n_sites, resp=resp)
        results_by_k[h]={"k":h,"pi":pi,"alpha":alpha,"ll":ll,"resp":resp,"crit":crit}

    # Save per-k rows
    with open(mtab,"a") as g:
        for h in sorted(results_by_k):
            r=results_by_k[h]; c=r["crit"]
            if (np.isnan(r["ll"]) or np.isnan(c["AIC"]) or np.isnan(c["AICc"]) or
                np.isnan(c["BIC"]) or np.isnan(c["ICL"])):
                continue
            g.write(f"{h}\t{r['ll']:.6f}\t{c['AIC']:.6f}\t{c['AICc']:.6f}\t{c['BIC']:.6f}\t{c['ICL']:.6f}\t{n_sites}\n")

    best_k, r = pick_best(results_by_k, criterion)
    if best_k is None:
        write_estimates_in_place(output_dir, {"k":1,"pi":np.array([1.0]),"alpha":np.array([1.0])}, n_sites=n_sites)
        return

    k_cur=best_k
    while k_cur>1 and violates_threshold(r["pi"], r["alpha"], min_threshold):
        print(f"[revert] {criterion.upper()} picked k={k_cur} but min(pi/alpha) < {min_threshold:.3f}; falling back to k={k_cur-1}", flush=True)
        k_cur-=1
        r = results_by_k.get(k_cur, {"k":1,"pi":[1.0],"alpha":[1.0],"resp":None,"crit":{}})

    if k_cur>=2:
        r_to_write=dict(r); r_to_write["k"]=k_cur
    else:
        r_to_write={"k":1,"pi":np.array([1.0]),"alpha":np.array([1.0])}

    write_estimates_in_place(
        output_dir,
        r_to_write,
        n_sites=n_sites,
        filtered=filtered if k_cur>=2 else None,
        ref_bases=ref_bases if k_cur>=2 else None
    )

def write_estimates_in_place(out_dir, r, n_sites, filtered=None, ref_bases=None):
    k=int(r["k"])
    pi=np.atleast_1d(r.get("pi",np.array([1.0]))).astype(float)
    alpha=np.atleast_1d(r.get("alpha",np.array([1.0]))).astype(float)
    if k==1: pi=np.array([1.0]); alpha=np.array([1.0])

    est_path=os.path.join(out_dir,'estimated_parameters.txt')
    with open(est_path,'w') as f:
        f.write(f"haplotypes: {k}\n")
        f.write("pi: " + "\t".join(f"{p:.8f}" for p in pi) + "\n")
        f.write("alpha: " + "\t".join(f"{a:.8f}" for a in alpha) + "\n")
        f.write(f"n_sites: {int(n_sites)}\n")
        if k==1:
            f.write("note: no mixture detected (collapsed to k=1)\n")
    print(f"Saved: {est_path}", flush=True)

    if k>=2 and filtered is not None and ref_bases is not None and ("resp" in r) and (r["resp"] is not None):
        strain_snps={f"Strain_{i+1}":[] for i in range(k)}
        resp=r["resp"]
        for idx,(pos,total,alt) in enumerate(filtered):
            j_hat=int(np.argmax(resp[idx]))
            strain_snps[f"Strain_{j_hat+1}"].append(f"ALT,{pos}")
        snp_path=os.path.join(out_dir,'strain_snps.txt')
        with open(snp_path,'w') as f:
            for s,snps in strain_snps.items():
                f.write(f">{s}\n")
                for snp in snps: f.write(f"{snp}\n")
        print(f"Saved SNPs to: {snp_path}", flush=True)

# ---------------------------
# Batch: run dir with *.bam
# ---------------------------
def run_all_bam_files(genome_file, bam_file_loc, output_root, genome_name, genome_len,
                      init_method='jenks', criterion='bic', max_k=4, min_threshold=0.01,
                      alt_frac_threshold=0.05, all_criteria=False):
    bam_files = glob.glob(os.path.join(bam_file_loc, "*.bam"))
    print(f"Found {len(bam_files)} BAM files.", flush=True)
    for bam_path in bam_files:
        sample_name = os.path.splitext(os.path.basename(bam_path))[0]
        outdir=os.path.join(output_root, sample_name)
        os.makedirs(outdir, exist_ok=True)
        print(f"\nProcessing: {sample_name}", flush=True)
        try:
            run_pipeline(genome_file, bam_path, outdir, genome_name, genome_len,
                         init_method, criterion, max_k, min_threshold,
                         alt_frac_threshold, all_criteria)
        except Exception as e:
            print(f"Failed to process {sample_name}: {e}", flush=True)

def auto_detect_genome_len(fasta_path):
    seq=str(SeqIO.read(fasta_path,"fasta").seq); return len(seq)

if __name__=="__main__":
    p=argparse.ArgumentParser(description="StrainSolver pipeline (robust init, revert-by-threshold).")
    p.add_argument("--genome_file", required=True)
    p.add_argument("--bam_file_loc", required=True, help="Directory with one or more BAMs (non-recursive).")
    p.add_argument("--output_root", required=True)
    p.add_argument("--genome_name", required=True)
    p.add_argument("--genome_len", type=int, default=None)
    p.add_argument("--init_method", choices=["jenks","kmeans"], default="jenks")
    p.add_argument("--criterion", choices=["bic","aic","aicc","icl"], default="bic")
    p.add_argument("--max_k", type=int, default=4)
    p.add_argument("--min_threshold", type=float, default=0.01)
    p.add_argument("--alt_frac_threshold", type=float, default=0.05,
                   help="Filter SNPs where alt_count/total > this threshold (default 0.05).")
    p.add_argument("--alt-freq-min", type=float, dest="alt_frac_threshold", help=argparse.SUPPRESS)  # alias
    p.add_argument("--all_criteria", action="store_true")
    args=p.parse_args()
    g_len = args.genome_len if args.genome_len is not None else auto_detect_genome_len(args.genome_file)
    run_all_bam_files(args.genome_file, args.bam_file_loc, args.output_root, args.genome_name, g_len,
                      args.init_method, args.criterion, args.max_k, args.min_threshold,
                      args.alt_frac_threshold, args.all_criteria)

