# ADR-0002: H1 Pre-Registration — Frozen Model Config, Endpoints, and Clustering Thresholds Before `held_out` Evaluation

- **Date:** 2026-12-25
- **Phase:** `benchmark`
- **Status:** Frozen (locked prior to single `held_out` evaluation)
- **Split Hash:** `data/splits/rfam_viral_split.json` (`SHA-256: de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`)
- **Source `dev` Run:** `experiments/20261225-h1-dev-full/` (`outputs/locked_prereg_config.json`)

## Pre-Registered Primary & Secondary Endpoints (H1 on `held_out`)

Evaluated in **one single immutable run** (`experiments/20261225-h1-held-out-final/`) with zero hyperparameter or threshold re-tuning:

1. **Primary Endpoint (H1 — Twilight-Zone Recovery):**
   - `twilight_lt55` AUPRC (with 1,000-rep family-level bootstrap 95% CI)
   - `deep_twilight_lt45` AUPRC (with 95% CI)
   - `blast_invisible_lt20` AUPRC (Fremin et al. 2023 blind spot, with 95% CI)
   - `macro_map_lt55` (family-balanced twilight-zone MAP, paired Wilcoxon signed-rank + Benjamini-Hochberg FDR)
2. **Primary Head-to-Head Comparisons:**
   - **Full Multimodal:** `VirDec-Full` vs. `blastn_bitscore`, `kmer_k4`, `kmer_k4_5_6`, `nspdk_mfe_seq_struct` (GraphClust), and `Flat-Full-Combined` (strongest flat multi-modal baseline).
   - **Pure Structure (zero raw sequence):** `VirDec-Struct` vs. `nspdk_ens_struct_only`, `struct_kmer_ens`, `ncd_zstd_covar_tokens`, and `Flat-Struct-Combined`.
   - **BLASTn Rescue:** `BLASTn+VirDec-Struct` vs. `blastn_bitscore` and `BLASTn+Flat-Struct`.
3. **Secondary Endpoints:**
   - Sensitivity checks: `non_mirna` (excluding the 2 herpesvirus miRNAs in `held_out`), `hcv_collapsed`, and `clan_fold_level`.
   - Task 1B Clustering (`ARI`, `AMI`, overall & twilight) evaluated **strictly at the frozen `dev` clustering thresholds** from `locked_prereg_config.json` (no threshold sweep on `held_out`!).
   - Task 1C Structure vs. Dinucleotide-Shuffled Decoy Detection (`mfe_zscore`, `tree_repair_bits_per_node`, `str_covar_compression_gain`, `ncd_zstd_covar_resid`, and combined `mfe_zscore + tree_repair_bpn_gc_resid`), with GC/length/low-complexity confounds and per-`structural_class` H3 breakdown.

## Locked Composite Weights (`dev`-Selected)

- `VirDec-Struct` (`mode=zscore`): `G3_tree_edit_ens=0.50`, `G4_edit_both_boltz=0.25`, `G5_covar_repair_boltz=0.25`
- `VirDec-Full` (`mode=zscore`): `G1_raw_sequitur=0.30`, `G1b_seq_paired_boltz3=0.20`, `G1b_seq_ctx_boltz5=0.20`, `VirDec-Struct=0.30`
- `Flat-Struct-Combined` (`mode=raw`): `nspdk_ens_struct_only=0.20`, `struct_kmer_ens=0.35`, `ncd_zstd_covar_tokens=0.35`, `boltzmann_shapes_l5_3_1=0.10`
- `Flat-Full-Combined` (`mode=raw`): `kmer_k4_5_6=0.40`, `nspdk_mfe_seq_struct=0.40`, `struct_kmer_ens=0.20`
- `BLASTn+VirDec-Struct` (`mode=zscore`): `blastn_log1p=0.60`, `VirDec-Struct=0.40`
- `BLASTn+Flat-Struct` (`mode=zscore`): `blastn_log1p=0.40`, `Flat-Struct-Combined=0.60`
- Low-complexity filter: `false` (TF-IDF/MDL weighting already yielded `0.0%` strict LC repeats in top-100 weighted rules on `dev`).

## Exact Locked Invocation

```bash
uv run python scripts/run_h1_benchmark.py \
  --split held_out \
  --allow-held-out \
  --slug h1-held-out-final \
  --n-bootstrap 1000 \
  --locked-config experiments/20261225-h1-dev-full/outputs/locked_prereg_config.json
```
