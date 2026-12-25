# H1 Benchmark Run Summary (`split=dev`)

- **Split:** `dev` (`SHA-256: de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`, 1337 sequences across 86 families)
- **Bootstrap reps:** `1000` (family-level resampling)
- **Locked config mode:** `none (dev selection + prereg freeze)`
- **Total runtime:** `593.9s`

## Task 1A Summary (Pairwise & Twilight Retrieval)

| Method | all_pairs | twilight <55% (95% CI) | deep <45% | BLAST<20 | macro mAP <55% | hcv_coll <55% |
|---|---:|---:|---:|---:|---:|---:|
| `blastn_bitscore` | 0.7540 | 0.0684 (0.0210–0.2212) | 0.0085 | 0.0040 | 0.2825 | 0.0719 |
| `kmer_k4` | 0.6163 | 0.0932 (0.0123–0.2472) | 0.0406 | 0.0284 | 0.2240 | 0.1032 |
| `kmer_k4_5_6` | 0.7149 | 0.0848 (0.0187–0.2379) | 0.0262 | 0.0253 | 0.2823 | 0.0946 |
| `mfe_feature_rbf` | 0.0722 | 0.0088 (0.0046–0.0151) | 0.0038 | 0.0084 | 0.0443 | 0.0131 |
| `nspdk_mfe_seq_struct` | 0.5317 | 0.0342 (0.0118–0.0948) | 0.0070 | 0.0185 | 0.2120 | 0.0465 |
| `nspdk_ens_seq_struct` | 0.5165 | 0.0236 (0.0096–0.0532) | 0.0066 | 0.0168 | 0.1484 | 0.0300 |
| `nspdk_ens_struct_only` | 0.2110 | 0.0125 (0.0056–0.0338) | 0.0038 | 0.0113 | 0.1317 | 0.0171 |
| `nspdk_ens_covar_struct` | 0.1864 | 0.0082 (0.0046–0.0162) | 0.0026 | 0.0069 | 0.1323 | 0.0103 |
| `boltzmann_shapes_l5_3_1` | 0.1324 | 0.0086 (0.0047–0.0189) | 0.0033 | 0.0159 | 0.1469 | 0.0133 |
| `struct_kmer_ens` | 0.2999 | 0.0178 (0.0071–0.0368) | 0.0059 | 0.0186 | 0.1409 | 0.0237 |
| `covar_kmer_ens` | 0.3350 | 0.0181 (0.0054–0.0495) | 0.0055 | 0.0138 | 0.1129 | 0.0244 |
| `ncd_zlib_raw_seq` | 0.2820 | 0.0056 (0.0032–0.0114) | 0.0020 | 0.0124 | 0.0973 | 0.0076 |
| `ncd_zlib_structural_tokens` | 0.1964 | 0.0098 (0.0053–0.0180) | 0.0040 | 0.0140 | 0.1025 | 0.0141 |
| `ncd_zlib_covar_tokens` | 0.3202 | 0.0135 (0.0060–0.0297) | 0.0047 | 0.0277 | 0.1481 | 0.0208 |
| `ncd_zstd_covar_tokens` | 0.3365 | 0.0120 (0.0059–0.0327) | 0.0038 | 0.0242 | 0.1779 | 0.0152 |
| `Flat-Struct-Combined` | 0.4635 | 0.0341 (0.0140–0.0923) | 0.0098 | 0.0616 | 0.2621 | 0.0449 |
| `Flat-Full-Combined` | 0.7135 | 0.1043 (0.0238–0.2826) | 0.0303 | 0.0393 | 0.3612 | 0.1150 |
| `G1_raw_sequitur` | 0.5008 | 0.0967 (0.0317–0.2053) | 0.0388 | 0.0500 | 0.1910 | 0.1243 |
| `G1_raw_repair` | 0.0940 | 0.0129 (0.0053–0.0263) | 0.0046 | 0.0105 | 0.0531 | 0.0202 |
| `G1b_seq_paired_boltz3` | 0.4741 | 0.1056 (0.0202–0.2420) | 0.0512 | 0.0480 | 0.1805 | 0.1237 |
| `G1b_seq_ctx_boltz5` | 0.5315 | 0.0891 (0.0251–0.2367) | 0.0353 | 0.0482 | 0.2071 | 0.1038 |
| `G2_struct_repair_boltz` | 0.2489 | 0.0264 (0.0084–0.0616) | 0.0100 | 0.0211 | 0.1285 | 0.0327 |
| `G2b_shape_repair` | 0.0547 | 0.0077 (0.0043–0.0127) | 0.0033 | 0.0092 | 0.0406 | 0.0099 |
| `G3_tree_dag_ens` | 0.2102 | 0.0126 (0.0061–0.0235) | 0.0052 | 0.0111 | 0.0818 | 0.0165 |
| `G3_tree_repair_ens` | 0.2463 | 0.0181 (0.0088–0.0348) | 0.0067 | 0.0174 | 0.1291 | 0.0245 |
| `G3_tree_edit_ens` | 0.3887 | 0.0315 (0.0142–0.0660) | 0.0109 | 0.0356 | 0.1967 | 0.0398 |
| `G4_edit_struct_boltz` | 0.2000 | 0.0336 (0.0072–0.0938) | 0.0140 | 0.0249 | 0.1461 | 0.0416 |
| `G4_edit_both_boltz` | 0.1953 | 0.0386 (0.0058–0.1320) | 0.0182 | 0.0196 | 0.1316 | 0.0460 |
| `G5_covar_repair_boltz` | 0.2771 | 0.0280 (0.0068–0.0883) | 0.0099 | 0.0161 | 0.1033 | 0.0346 |
| `VirDec-Struct` | 0.4344 | 0.0535 (0.0165–0.1323) | 0.0185 | 0.0447 | 0.2103 | 0.0642 |
| `VirDec-Full` | 0.6688 | 0.1876 (0.0715–0.3844) | 0.0953 | 0.0967 | 0.3777 | 0.1990 |
| `BLASTn+Flat-Struct` | 0.7892 | 0.0945 (0.0398–0.2097) | 0.0151 | 0.0290 | 0.3797 | 0.1100 |
| `BLASTn+VirDec-Struct` | 0.7854 | 0.1169 (0.0358–0.2973) | 0.0219 | 0.0169 | 0.3333 | 0.1259 |

## Paired Wilcoxon Signed-Rank Tests (`map_lt55`, Benjamini-Hochberg FDR)

| Group | Method A | Method B | Mean Diff | Wins | p-value | BH-FDR (group) | BH-FDR (global) |
|---|---|---|---:|---:|---:|---:|---:|
| pure_structure | `VirDec-Struct` | `nspdk_ens_struct_only` | +0.0786 | 24/31 | 0.008061 | 0.01612 | 0.01478 |
| pure_structure | `VirDec-Struct` | `struct_kmer_ens` | +0.0694 | 28/31 | 2.223e-05 | 8.892e-05 | 0.0002445 |
| pure_structure | `VirDec-Struct` | `ncd_zstd_covar_tokens` | +0.0325 | 19/31 | 0.2241 | 0.2241 | 0.2241 |
| pure_structure | `VirDec-Struct` | `Flat-Struct-Combined` | -0.0517 | 12/31 | 0.06062 | 0.08083 | 0.0741 |
| full_multimodal | `VirDec-Full` | `blastn_bitscore` | +0.0952 | 22/31 | 0.04136 | 0.0517 | 0.05687 |
| full_multimodal | `VirDec-Full` | `kmer_k4` | +0.1537 | 22/31 | 0.004139 | 0.01035 | 0.009107 |
| full_multimodal | `VirDec-Full` | `kmer_k4_5_6` | +0.0954 | 21/31 | 0.03048 | 0.05081 | 0.0479 |
| full_multimodal | `VirDec-Full` | `nspdk_mfe_seq_struct` | +0.1658 | 25/31 | 0.0003451 | 0.001726 | 0.001898 |
| full_multimodal | `VirDec-Full` | `Flat-Full-Combined` | +0.0165 | 21/31 | 0.2241 | 0.2241 | 0.2241 |
| blast_rescue | `BLASTn+VirDec-Struct` | `blastn_bitscore` | +0.0507 | 25/31 | 0.003162 | 0.00386 | 0.009107 |
| blast_rescue | `BLASTn+VirDec-Struct` | `BLASTn+Flat-Struct` | -0.0464 | 8/31 | 0.00386 | 0.00386 | 0.009107 |

## Task 1B Clustering Highlights (Agglomerative ARI / AMI)

| Method | Overall ARI | Overall AMI | Twilight ARI | Twilight AMI | Agg Thresh (all) |
|---|---:|---:|---:|---:|---:|
| `blastn_bitscore` | 0.7857 | 0.8828 | 0.6810 | 0.8203 | 0.9697 |
| `kmer_k4` | 0.6489 | 0.7887 | 0.5895 | 0.7793 | 0.5251 |
| `kmer_k4_5_6` | 0.7337 | 0.8322 | 0.6382 | 0.8202 | 0.7862 |
| `mfe_feature_rbf` | 0.0920 | 0.2588 | 0.0796 | 0.2255 | 0.1296 |
| `nspdk_mfe_seq_struct` | 0.6044 | 0.7673 | 0.4767 | 0.6346 | 0.6634 |
| `nspdk_ens_seq_struct` | 0.6194 | 0.7857 | 0.4455 | 0.6406 | 0.6277 |
| `nspdk_ens_struct_only` | 0.2478 | 0.4400 | 0.2526 | 0.3947 | 0.1353 |
| `nspdk_ens_covar_struct` | 0.2616 | 0.4899 | 0.2325 | 0.4656 | 0.3224 |
| `boltzmann_shapes_l5_3_1` | 0.1779 | 0.4105 | 0.2392 | 0.4046 | 0.6483 |
| `struct_kmer_ens` | 0.3854 | 0.5263 | 0.3331 | 0.4690 | 0.9025 |
| `covar_kmer_ens` | 0.4674 | 0.6196 | 0.3714 | 0.5102 | 0.8896 |
| `ncd_zlib_raw_seq` | 0.3795 | 0.5305 | 0.3014 | 0.4820 | 0.4117 |
| `ncd_zlib_structural_tokens` | 0.2690 | 0.4387 | 0.1991 | 0.3596 | 0.4607 |
| `ncd_zlib_covar_tokens` | 0.4442 | 0.5840 | 0.3196 | 0.4655 | 0.5274 |
| `ncd_zstd_covar_tokens` | 0.4230 | 0.5900 | 0.3778 | 0.5063 | 0.5142 |
| `Flat-Struct-Combined` | 0.5461 | 0.6765 | 0.4490 | 0.6047 | 0.6582 |
| `Flat-Full-Combined` | 0.7365 | 0.8375 | 0.6323 | 0.8121 | 0.7745 |
| `G1_raw_sequitur` | 0.6737 | 0.7979 | 0.4599 | 0.6424 | 0.9271 |
| `G1_raw_repair` | 0.1414 | 0.3409 | 0.1209 | 0.2696 | 0.0008 |
| `G1b_seq_paired_boltz3` | 0.5678 | 0.7639 | 0.4557 | 0.6412 | 0.9419 |
| `G1b_seq_ctx_boltz5` | 0.6385 | 0.7929 | 0.5456 | 0.7182 | 0.9453 |
| `G2_struct_repair_boltz` | 0.3421 | 0.5032 | 0.3106 | 0.4388 | 0.6789 |
| `G2b_shape_repair` | 0.0735 | 0.2056 | 0.0733 | 0.1809 | 0.0211 |
| `G3_tree_dag_ens` | 0.3091 | 0.4483 | 0.2496 | 0.3817 | 0.9535 |
| `G3_tree_repair_ens` | 0.3542 | 0.5116 | 0.2786 | 0.4397 | 0.8952 |
| `G3_tree_edit_ens` | 0.4874 | 0.6414 | 0.4457 | 0.5674 | 0.8973 |
| `G4_edit_struct_boltz` | 0.2331 | 0.4470 | 0.2392 | 0.4295 | 0.3998 |
| `G4_edit_both_boltz` | 0.2327 | 0.4760 | 0.2071 | 0.3980 | 0.3830 |
| `G5_covar_repair_boltz` | 0.3291 | 0.5178 | 0.2555 | 0.4258 | 0.6760 |
| `VirDec-Struct` | 0.5031 | 0.6632 | 0.4260 | 0.5929 | 0.8077 |
| `VirDec-Full` | 0.6954 | 0.8514 | 0.5780 | 0.7489 | 0.9152 |
| `BLASTn+Flat-Struct` | 0.7786 | 0.8763 | 0.7209 | 0.8431 | 0.6789 |
| `BLASTn+VirDec-Struct` | 0.8155 | 0.9092 | 0.7244 | 0.8486 | 0.8656 |

## Task 1C Decoy Detection & Orthogonality / H3 Breakdown

| Method | AUROC | AUPRC | Paired Win | r(GC) | r(Len) | r(LC) |
|---|---:|---:|---:|---:|---:|---:|
| `mfe_zscore` | 0.8010 | 0.8219 | 0.7981 | -0.014 | +0.065 | -0.108 |
| `mfe_per_nt` | 0.6879 | 0.7171 | 0.7996 | +0.612 | +0.094 | +0.113 |
| `ncd_zstd_covar_resid` | 0.6794 | 0.6731 | 0.6960 | -0.053 | -0.000 | +0.078 |
| `tree_repair_bits_per_node` | 0.6594 | 0.6496 | 0.6694 | +0.274 | -0.058 | +0.018 |
| `tree_combined` | 0.6639 | 0.6483 | 0.6739 | +0.263 | -0.179 | +0.052 |
| `str_covar_compression_gain` | 0.6646 | 0.6417 | 0.6664 | +0.128 | -0.226 | +0.032 |
| `mfe_zscore+tree_repair_bits_per_node` | 0.7564 | 0.7747 | 0.7524 | +0.148 | +0.004 | -0.052 |
| `mfe_zscore+tree_repair_bpn_gc_resid` | 0.7576 | 0.7756 | 0.7509 | -0.008 | +0.033 | -0.083 |
| `mfe_zscore+0.25*tree_repair_bpn_gc_resid` | 0.7933 | 0.8135 | 0.7838 | -0.012 | +0.055 | -0.102 |

### Composite Weights Used

- `Flat-Struct-Combined` (`mode=raw`): nspdk_ens_struct_only=0.2000, struct_kmer_ens=0.3500, ncd_zstd_covar_tokens=0.3500, boltzmann_shapes_l5_3_1=0.1000
- `Flat-Full-Combined` (`mode=raw`): kmer_k4_5_6=0.4000, nspdk_mfe_seq_struct=0.4000, struct_kmer_ens=0.2000
- `VirDec-Struct` (`mode=zscore`): G3_tree_edit_ens=0.5000, G4_edit_both_boltz=0.2500, G5_covar_repair_boltz=0.2500
- `VirDec-Full` (`mode=zscore`): G1_raw_sequitur=0.3000, G1b_seq_paired_boltz3=0.2000, G1b_seq_ctx_boltz5=0.2000, VirDec-Struct=0.3000
- `BLASTn+Flat-Struct` (`mode=zscore`): blastn_log1p=0.4000, Flat-Struct-Combined=0.6000
- `BLASTn+VirDec-Struct` (`mode=zscore`): blastn_log1p=0.6000, VirDec-Struct=0.4000

### Low-Complexity / Repeat Audit (Top-100 Rules)

- `raw_sequitur` (4638 rules): top-100 by count LC=18.0% (strict H<1: 52.0%), by TF-IDF/MDL weight LC=0.0% (strict H<1: 0.0%)
- `struct_repair` (7692 rules): top-100 by count LC=3.0% (strict H<1: 3.0%), by TF-IDF/MDL weight LC=0.0% (strict H<1: 0.0%)
- `edit_grammar` (1635 rules): top-100 by count LC=7.0% (strict H<1: 7.0%), by TF-IDF/MDL weight LC=2.0% (strict H<1: 2.0%)
- `tree_repair` (3703 rules): top-100 by count LC=2.0% (strict H<1: 2.0%), by TF-IDF/MDL weight LC=0.0% (strict H<1: 0.0%)
