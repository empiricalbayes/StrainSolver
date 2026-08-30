# H37Rv SNP panel

`tbtyper_targets_NC000962.tsv` is included for convenience when running StrainSolver in panel mode on the H37Rv reference (`NC_000962.3`).

## Provenance

The file uses the same BCFtools target-list format documented by **TBtypeR** and is derived from the TBtypeR SNP barcode resource. TBtypeR documents downloading `TBtypeNF/resources/tbt_panel.tsv.bz2` and converting it to a three-column target list containing:

1. chromosome/contig,
2. 1-based position, and
3. `REF,ALT`.

The bundled file contains **10,903** target rows. StrainSolver uses only columns 1 and 2 for panel restriction; the third allele column is retained to preserve the TBtypeR/BCFtools representation.

Source: https://github.com/bahlolab/TBtypeR

TBtypeR is distributed under the MIT License. See the upstream repository for its license and source panel.

## Citation

If you use this panel, please cite TBtypeR:

Munro JE, Coussens AK, Bahlo M. **TBtypeR: Sensitive detection and sublineage classification of Mycobacterium tuberculosis complex mixed-strain infections.** *Communications Biology*. 2025;8:260. https://doi.org/10.1038/s42003-025-07705-9

## StrainSolver usage

```bash
PANEL=/path/to/StrainSolver/panel/tbtyper_targets_NC000962.tsv

python /path/to/StrainSolver/scripts/strainsolver.py \
  --genome_file /path/to/H37Rv.fasta \
  --bam_file_loc /path/to/bam_folder \
  --output_root /path/to/results \
  --genome_name NC_000962.3 \
  --panel_file "$PANEL" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --model binomial
```
