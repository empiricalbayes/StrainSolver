#!/usr/bin/env python3
"""Compare toy StrainSolver outputs with the bundled validated reference results."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

TOL = {"pi": 5e-4, "alpha": 5e-4, "phi": 5e-4, "rho": 5e-5, "BIC": 5e-3}


def read_key_values(path: Path):
    out = {}
    for line in path.read_text().splitlines():
        if ":" in line:
            key, value = line.split(":", 1)
            out[key.strip()] = value.strip()
        elif "=" in line:
            key, value = line.split("=", 1)
            out[key.strip()] = value.strip()
    return out


def as_vector(text: str):
    return [float(x) for x in text.replace("\t", " ").replace(",", " ").split()]


def close_vec(obs, exp, tol):
    return len(obs) == len(exp) and all(abs(a-b) <= tol for a, b in zip(obs, exp))


def fmt_vec(v):
    return ",".join(f"{x:.4f}" for x in v)


def main():
    script = Path(__file__).resolve()
    tutorial = script.parents[1]
    outroot = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else tutorial / "output"
    ref_file = tutorial / "reference_results.tsv"
    refs = list(csv.DictReader(ref_file.open(), delimiter="\t"))

    print("Toy result verification")
    print(f"Output root: {outroot}")
    print()
    header = f"{'workflow':24} {'sites':>5} {'m':>2} {'pi':>17} {'alpha':>17} {'phi':>8} {'rho':>8} {'BIC':>10}  status"
    print(header)
    print("-" * len(header))

    failures = 0
    for ref in refs:
        sample_dir = outroot / ref["workflow"] / ref["sample"]
        ep = sample_dir / "estimated_parameters.txt"
        dd = sample_dir / "dispersion_diagnostics.txt"
        if not ep.exists() or not dd.exists():
            print(f"{ref['workflow']:24} MISSING OUTPUTS")
            failures += 1
            continue

        p = read_key_values(ep)
        d = read_key_values(dd)
        m = int(p["haplotypes"])
        n_sites = int(p["n_sites"])
        pi = as_vector(p["pi"])
        alpha = as_vector(p["alpha"])
        phi = float(p["phi"])
        rho = float(p["rho"]) if "rho" in p else math.nan
        bic = float(d["BIC"])

        exp_pi = as_vector(ref["pi"])
        exp_alpha = as_vector(ref["alpha"])
        exp_phi = float(ref["phi"])
        exp_bic = float(ref["BIC"])
        exp_rho = math.nan if ref["rho"] == "NA" else float(ref["rho"])

        checks = [
            n_sites == int(ref["n_sites"]),
            m == int(ref["m"]),
            close_vec(pi, exp_pi, TOL["pi"]),
            close_vec(alpha, exp_alpha, TOL["alpha"]),
            abs(phi - exp_phi) <= TOL["phi"],
            abs(bic - exp_bic) <= TOL["BIC"],
            (math.isnan(exp_rho) and math.isnan(rho)) or
            (not math.isnan(exp_rho) and abs(rho - exp_rho) <= TOL["rho"]),
        ]
        status = "PASS" if all(checks) else "CHECK"
        if status != "PASS":
            failures += 1
        rho_text = "NA" if math.isnan(rho) else f"{rho:.4f}"
        print(f"{ref['workflow']:24} {n_sites:5d} {m:2d} {fmt_vec(pi):>17} {fmt_vec(alpha):>17} {phi:8.4f} {rho_text:>8} {bic:10.3f}  {status}")

    print()
    if failures:
        print(f"{failures} workflow(s) differed from the bundled reference values.")
        print("Small platform/library differences may occur, but inspect any CHECK result before proceeding.")
        return 1
    print("All workflows match the bundled reference results within the documented tolerances.")
    print("Runtime is intentionally not checked because it depends on hardware and system load.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
