**EXPLORATORY POST-AUDIT DIAGNOSTIC (NOT A NEW BLIND CONFIRMATORY RUN)**

The holdout was previously evaluated. Length and length plus GC are retrieval-only controls without registered clustering thresholds.

# H1 Benchmark Run Summary (`split=held_out`)

- **Split:** `held_out` (`SHA-256: de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`, 745 sequences across 64 families)
- **Bootstrap reps:** `1000` (family-level resampling)
- **Locked config mode:** `experiments/20261225-h1-dev-full/outputs/locked_prereg_config.json`
- **Total runtime:** `313.6s`

## Task 1A Summary (Pairwise & Twilight Retrieval)

| Method | all_pairs | twilight <55% (95% CI) | deep <45% | BLAST<20 | macro mAP <55% | hcv_coll <55% |
|---|---:|---:|---:|---:|---:|---:|
| `blastn_bitscore` | 0.7308 | 0.3135 (0.1587–0.4831) | 0.2148 | 0.0075 | 0.4600 | 0.3135 |
| `kmer_k4` | 0.5301 | 0.2828 (0.1032–0.5319) | 0.2735 | 0.0893 | 0.3207 | 0.2828 |
| `kmer_k4_5_6` | 0.6383 | 0.3044 (0.1323–0.5835) | 0.2906 | 0.0905 | 0.3906 | 0.3044 |
| `mfe_feature_rbf` | 0.1560 | 0.0395 (0.0170–0.0714) | 0.0220 | 0.0250 | 0.1195 | 0.0395 |
| `nspdk_mfe_seq_struct` | 0.5744 | 0.2837 (0.0926–0.4743) | 0.2236 | 0.0856 | 0.3379 | 0.2837 |
| `nspdk_ens_seq_struct` | 0.5647 | 0.1555 (0.0378–0.3200) | 0.0986 | 0.0429 | 0.2632 | 0.1555 |
| `nspdk_ens_struct_only` | 0.3087 | 0.2202 (0.0301–0.4240) | 0.1460 | 0.1744 | 0.1951 | 0.2202 |
| `nspdk_ens_covar_struct` | 0.2565 | 0.0560 (0.0159–0.1742) | 0.0273 | 0.0248 | 0.1540 | 0.0560 |
| `boltzmann_shapes_l5_3_1` | 0.2188 | 0.0440 (0.0096–0.1459) | 0.0126 | 0.0712 | 0.1494 | 0.0440 |
| `struct_kmer_ens` | 0.4785 | 0.1735 (0.0470–0.3064) | 0.0950 | 0.1343 | 0.1736 | 0.1735 |
| `covar_kmer_ens` | 0.4209 | 0.1135 (0.0220–0.2543) | 0.0946 | 0.0471 | 0.1637 | 0.1135 |
| `ncd_zlib_raw_seq` | 0.3467 | 0.0153 (0.0068–0.0398) | 0.0043 | 0.0254 | 0.2277 | 0.0153 |
| `ncd_zlib_structural_tokens` | 0.2500 | 0.0403 (0.0120–0.1013) | 0.0174 | 0.0591 | 0.2006 | 0.0403 |
| `ncd_zlib_covar_tokens` | 0.3466 | 0.0513 (0.0124–0.1776) | 0.0100 | 0.0957 | 0.2979 | 0.0513 |
| `ncd_zstd_covar_tokens` | 0.4378 | 0.0944 (0.0162–0.2694) | 0.0197 | 0.1657 | 0.3513 | 0.0944 |
| `Flat-Struct-Combined` | 0.6426 | 0.2331 (0.0523–0.4966) | 0.1055 | 0.3201 | 0.4396 | 0.2331 |
| `Flat-Full-Combined` | 0.6479 | 0.3330 (0.1717–0.5824) | 0.3105 | 0.1176 | 0.3990 | 0.3330 |
| `G1_raw_sequitur` | 0.3550 | 0.0969 (0.0313–0.1991) | 0.0735 | 0.0333 | 0.1953 | 0.0969 |
| `G1_raw_repair` | 0.2093 | 0.0550 (0.0187–0.1183) | 0.0370 | 0.0235 | 0.1365 | 0.0550 |
| `G1b_seq_paired_boltz3` | 0.4462 | 0.2177 (0.0637–0.4300) | 0.2208 | 0.0719 | 0.2188 | 0.2177 |
| `G1b_seq_ctx_boltz5` | 0.5403 | 0.2701 (0.1174–0.4824) | 0.2684 | 0.1032 | 0.3224 | 0.2701 |
| `G2_struct_repair_boltz` | 0.3897 | 0.1709 (0.0380–0.3072) | 0.1131 | 0.1131 | 0.1791 | 0.1709 |
| `G2b_shape_repair` | 0.1121 | 0.0388 (0.0159–0.0750) | 0.0227 | 0.0294 | 0.0880 | 0.0388 |
| `G3_tree_dag_ens` | 0.3460 | 0.0680 (0.0307–0.1133) | 0.0358 | 0.0550 | 0.1054 | 0.0680 |
| `G3_tree_repair_ens` | 0.4447 | 0.1411 (0.0488–0.2646) | 0.0668 | 0.1367 | 0.1700 | 0.1411 |
| `G3_tree_edit_ens` | 0.6376 | 0.2785 (0.1050–0.4592) | 0.1487 | 0.2902 | 0.3672 | 0.2785 |
| `G4_edit_struct_boltz` | 0.2958 | 0.1591 (0.0322–0.3241) | 0.1431 | 0.0757 | 0.2226 | 0.1591 |
| `G4_edit_both_boltz` | 0.2746 | 0.1323 (0.0282–0.2694) | 0.1206 | 0.0491 | 0.2536 | 0.1323 |
| `G5_covar_repair_boltz` | 0.3724 | 0.1527 (0.0331–0.3203) | 0.1368 | 0.0550 | 0.2045 | 0.1527 |
| `VirDec-Struct` | 0.5970 | 0.3106 (0.1350–0.4574) | 0.2338 | 0.2472 | 0.3737 | 0.3106 |
| `VirDec-Full` | 0.5804 | 0.2735 (0.1273–0.4922) | 0.2687 | 0.1106 | 0.3859 | 0.2735 |
| `BLASTn+Flat-Struct` | 0.8527 | 0.4923 (0.3457–0.6240) | 0.2858 | 0.1948 | 0.6458 | 0.4923 |
| `BLASTn+VirDec-Struct` | 0.7926 | 0.3840 (0.2415–0.5540) | 0.2824 | 0.0436 | 0.5708 | 0.3840 |
| `length_only` | 0.4963 | 0.1505 (0.0803–0.3140) | 0.0737 | 0.1176 | 0.4190 | 0.1505 |
| `length_plus_gc` | 0.5491 | 0.1520 (0.0696–0.3142) | 0.0834 | 0.1156 | 0.4461 | 0.1520 |

## Paired Wilcoxon Signed-Rank Tests (`map_lt55`, Benjamini-Hochberg FDR)

| Group | Method A | Method B | Mean Diff | Wins | p-value | BH-FDR (group) | BH-FDR (global) |
|---|---|---|---:|---:|---:|---:|---:|
| structure_enriched | `VirDec-Struct` | `nspdk_ens_struct_only` | +0.1786 | 17/20 | 0.001432 | 0.002865 | 0.005252 |
| structure_enriched | `VirDec-Struct` | `struct_kmer_ens` | +0.2002 | 20/20 | 1.907e-06 | 7.629e-06 | 2.098e-05 |
| structure_enriched | `VirDec-Struct` | `ncd_zstd_covar_tokens` | +0.0224 | 10/20 | 0.7012 | 0.7012 | 0.7713 |
| structure_enriched | `VirDec-Struct` | `Flat-Struct-Combined` | -0.0659 | 6/20 | 0.04844 | 0.06459 | 0.1066 |
| full_multimodal | `VirDec-Full` | `blastn_bitscore` | -0.0740 | 7/20 | 0.2273 | 0.7356 | 0.4168 |
| full_multimodal | `VirDec-Full` | `kmer_k4` | +0.0652 | 13/20 | 0.2943 | 0.7356 | 0.4624 |
| full_multimodal | `VirDec-Full` | `kmer_k4_5_6` | -0.0047 | 11/20 | 0.9854 | 0.9854 | 0.9854 |
| full_multimodal | `VirDec-Full` | `nspdk_mfe_seq_struct` | +0.0480 | 11/20 | 0.6215 | 0.7769 | 0.7596 |
| full_multimodal | `VirDec-Full` | `Flat-Full-Combined` | -0.0130 | 10/20 | 0.4749 | 0.7769 | 0.653 |
| blast_rescue | `BLASTn+VirDec-Struct` | `blastn_bitscore` | +0.1108 | 14/20 | 0.003762 | 0.003762 | 0.01035 |
| blast_rescue | `BLASTn+VirDec-Struct` | `BLASTn+Flat-Struct` | -0.0750 | 2/20 | 0.0008375 | 0.001675 | 0.004606 |

## Task 1B Clustering Highlights (Agglomerative ARI / AMI)

| Method | Overall ARI | Overall AMI | Twilight ARI | Twilight AMI | Agg Thresh (all) |
|---|---:|---:|---:|---:|---:|
| `blastn_bitscore` | 0.7079 | 0.8242 | 0.7003 | 0.8151 | 0.9697 |
| `kmer_k4` | 0.2543 | 0.7052 | 0.2118 | 0.6242 | 0.5251 |
| `kmer_k4_5_6` | 0.3787 | 0.7670 | 0.2209 | 0.6513 | 0.7862 |
| `mfe_feature_rbf` | 0.1851 | 0.3440 | 0.2103 | 0.3579 | 0.1296 |
| `nspdk_mfe_seq_struct` | 0.2183 | 0.6820 | 0.2688 | 0.6239 | 0.6634 |
| `nspdk_ens_seq_struct` | 0.2910 | 0.6914 | 0.3350 | 0.6202 | 0.6277 |
| `nspdk_ens_struct_only` | 0.2426 | 0.4982 | 0.1412 | 0.3841 | 0.1353 |
| `nspdk_ens_covar_struct` | 0.1925 | 0.5036 | 0.0900 | 0.2985 | 0.3224 |
| `boltzmann_shapes_l5_3_1` | 0.2331 | 0.3970 | 0.2553 | 0.3702 | 0.6483 |
| `struct_kmer_ens` | 0.4867 | 0.6500 | 0.2221 | 0.4973 | 0.9025 |
| `covar_kmer_ens` | 0.4252 | 0.6718 | 0.3312 | 0.5501 | 0.8896 |
| `ncd_zlib_raw_seq` | 0.3833 | 0.5699 | 0.3408 | 0.4950 | 0.4117 |
| `ncd_zlib_structural_tokens` | 0.2533 | 0.4021 | 0.1539 | 0.2878 | 0.4607 |
| `ncd_zlib_covar_tokens` | 0.4629 | 0.5884 | 0.3420 | 0.4520 | 0.5274 |
| `ncd_zstd_covar_tokens` | 0.5049 | 0.6305 | 0.4722 | 0.5737 | 0.5142 |
| `Flat-Struct-Combined` | 0.6204 | 0.7208 | 0.4648 | 0.6479 | 0.6582 |
| `Flat-Full-Combined` | 0.3229 | 0.7657 | 0.2394 | 0.6876 | 0.7745 |
| `G1_raw_sequitur` | 0.3628 | 0.6558 | 0.2841 | 0.5351 | 0.9271 |
| `G1_raw_repair` | 0.2331 | 0.4223 | 0.2222 | 0.3500 | 0.0008 |
| `G1b_seq_paired_boltz3` | 0.1426 | 0.6279 | 0.1431 | 0.5325 | 0.9419 |
| `G1b_seq_ctx_boltz5` | 0.2083 | 0.7019 | 0.1793 | 0.6043 | 0.9453 |
| `G2_struct_repair_boltz` | 0.3310 | 0.5785 | 0.3037 | 0.4984 | 0.6789 |
| `G2b_shape_repair` | 0.1147 | 0.2416 | 0.1532 | 0.2977 | 0.0211 |
| `G3_tree_dag_ens` | 0.4119 | 0.5368 | 0.3401 | 0.4515 | 0.9535 |
| `G3_tree_repair_ens` | 0.5141 | 0.6344 | 0.4202 | 0.5593 | 0.8952 |
| `G3_tree_edit_ens` | 0.6552 | 0.7739 | 0.5894 | 0.7277 | 0.8973 |
| `G4_edit_struct_boltz` | 0.2986 | 0.5620 | 0.1796 | 0.4477 | 0.3998 |
| `G4_edit_both_boltz` | 0.2692 | 0.5866 | 0.1978 | 0.4484 | 0.3830 |
| `G5_covar_repair_boltz` | 0.3132 | 0.5970 | 0.1994 | 0.4587 | 0.6760 |
| `VirDec-Struct` | 0.5387 | 0.7764 | 0.3405 | 0.6721 | 0.8077 |
| `VirDec-Full` | 0.3063 | 0.7598 | 0.3338 | 0.6934 | 0.9152 |
| `BLASTn+Flat-Struct` | 0.8304 | 0.9068 | 0.9199 | 0.9418 | 0.6789 |
| `BLASTn+VirDec-Struct` | 0.7830 | 0.8961 | 0.7637 | 0.8760 | 0.8656 |

## Task 1C Decoy Detection & Orthogonality / H3 Breakdown

| Method | AUROC | AUPRC | Paired Win | r(GC) | r(Len) | r(LC) |
|---|---:|---:|---:|---:|---:|---:|
| `mfe_zscore` | 0.8778 | 0.8898 | 0.8859 | +0.012 | +0.068 | -0.099 |
| `mfe_per_nt` | 0.7087 | 0.7236 | 0.8859 | +0.623 | +0.025 | -0.049 |
| `ncd_zstd_covar_resid` | 0.7466 | 0.7429 | 0.7510 | -0.076 | +0.000 | +0.076 |
| `tree_repair_bits_per_node` | 0.6703 | 0.6710 | 0.6644 | +0.317 | -0.152 | +0.093 |
| `tree_combined` | 0.6676 | 0.6663 | 0.6685 | +0.340 | -0.228 | +0.164 |
| `str_covar_compression_gain` | 0.6836 | 0.6438 | 0.7007 | +0.241 | -0.295 | +0.246 |
| `mfe_zscore+tree_repair_bits_per_node` | 0.8047 | 0.8180 | 0.8242 | +0.188 | -0.048 | -0.003 |
| `mfe_zscore+tree_repair_bpn_gc_resid` | 0.8085 | 0.8225 | 0.8188 | +0.007 | +0.004 | -0.044 |
| `mfe_zscore+0.25*tree_repair_bpn_gc_resid` | 0.8618 | 0.8749 | 0.8738 | +0.010 | +0.045 | -0.081 |

### Composite Weights Used

- `Flat-Struct-Combined` (`mode=raw`): nspdk_ens_struct_only=0.2000, struct_kmer_ens=0.3500, ncd_zstd_covar_tokens=0.3500, boltzmann_shapes_l5_3_1=0.1000
- `Flat-Full-Combined` (`mode=raw`): kmer_k4_5_6=0.4000, nspdk_mfe_seq_struct=0.4000, struct_kmer_ens=0.2000
- `VirDec-Struct` (`mode=zscore`): G3_tree_edit_ens=0.5000, G4_edit_both_boltz=0.2500, G5_covar_repair_boltz=0.2500
- `VirDec-Full` (`mode=zscore`): G1_raw_sequitur=0.3000, G1b_seq_paired_boltz3=0.2000, G1b_seq_ctx_boltz5=0.2000, VirDec-Struct=0.3000
- `BLASTn+Flat-Struct` (`mode=zscore`): blastn_log1p=0.4000, Flat-Struct-Combined=0.6000
- `BLASTn+VirDec-Struct` (`mode=zscore`): blastn_log1p=0.6000, VirDec-Struct=0.4000

### Low-Complexity / Repeat Audit (Top-100 Rules)

- `raw_sequitur` (4340 rules): top-100 by count LC=21.0% (strict H<1: 43.0%), by TF-IDF/MDL weight LC=0.0% (strict H<1: 0.0%)
- `struct_repair` (8336 rules): top-100 by count LC=4.0% (strict H<1: 4.0%), by TF-IDF/MDL weight LC=0.0% (strict H<1: 0.0%)
- `edit_grammar` (1728 rules): top-100 by count LC=4.0% (strict H<1: 4.0%), by TF-IDF/MDL weight LC=1.0% (strict H<1: 1.0%)
- `tree_repair` (4230 rules): top-100 by count LC=4.0% (strict H<1: 4.0%), by TF-IDF/MDL weight LC=0.0% (strict H<1: 0.0%)
