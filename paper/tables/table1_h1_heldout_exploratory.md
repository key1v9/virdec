# H1 · Exploratory held_out after the C1 correction

The grouped-order result is retracted. Reusing this split removes blind confirmation. AP is pooled. MAP55 and R5 average over twilight families. ARI uses all records and the frozen agglomerative cut (— if absent). AP55 bounds use the family bootstrap. Trimmed lengths and dependent families limit interpretation.

## Retracted historical result

| method | status | AP55 | AP45 | BLAST<20 AP | MAP55 | ARI | R5 | AP55 low | AP55 high |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| VirDec-Full | RETRACTED (order leakage) | 0.333639 | 0.347454 | 0.147562 | 0.499963 | 0.458585 | 0.336231 | 0.216187 | 0.571487 |

## Exploratory post-fix retrieval and clustering

| method | status | AP55 | AP45 | BLAST<20 AP | MAP55 | ARI | R5 | AP55 low | AP55 high |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| blastn_bitscore | Exploratory post-C1 held_out | 0.313508 | 0.214833 | 0.007487 | 0.459967 | 0.707922 | 0.373013 | 0.158677 | 0.483083 |
| kmer_k4 | Exploratory post-C1 held_out | 0.282847 | 0.273513 | 0.089282 | 0.320746 | 0.254318 | 0.206293 | 0.103186 | 0.531884 |
| kmer_k4_5_6 | Exploratory post-C1 held_out | 0.304378 | 0.290607 | 0.090535 | 0.390639 | 0.378653 | 0.298489 | 0.132272 | 0.583548 |
| mfe_feature_rbf | Exploratory post-C1 held_out | 0.039544 | 0.021993 | 0.025037 | 0.119511 | 0.185134 | 0.056406 | 0.016982 | 0.071402 |
| nspdk_mfe_seq_struct | Exploratory post-C1 held_out | 0.283706 | 0.22359 | 0.085582 | 0.337921 | 0.218263 | 0.21388 | 0.09258 | 0.474286 |
| nspdk_ens_seq_struct | Exploratory post-C1 held_out | 0.155453 | 0.098647 | 0.042883 | 0.263176 | 0.290955 | 0.177281 | 0.037839 | 0.319965 |
| nspdk_ens_struct_only | Exploratory post-C1 held_out | 0.220216 | 0.146016 | 0.17443 | 0.195104 | 0.24262 | 0.114168 | 0.030051 | 0.423965 |
| nspdk_ens_covar_struct | Exploratory post-C1 held_out | 0.056025 | 0.027306 | 0.024787 | 0.154006 | 0.192541 | 0.086857 | 0.015853 | 0.174201 |
| boltzmann_shapes_l5_3_1 | Exploratory post-C1 held_out | 0.043979 | 0.012561 | 0.071231 | 0.149383 | 0.233104 | 0.083505 | 0.00956 | 0.145907 |
| struct_kmer_ens | Exploratory post-C1 held_out | 0.173491 | 0.095025 | 0.134325 | 0.173585 | 0.486654 | 0.088461 | 0.047015 | 0.306366 |
| covar_kmer_ens | Exploratory post-C1 held_out | 0.113458 | 0.094556 | 0.047069 | 0.163715 | 0.425216 | 0.075742 | 0.022047 | 0.254334 |
| ncd_zlib_raw_seq | Exploratory post-C1 held_out | 0.015323 | 0.004338 | 0.025407 | 0.227652 | 0.383263 | 0.134406 | 0.006752 | 0.039776 |
| ncd_zlib_structural_tokens | Exploratory post-C1 held_out | 0.040279 | 0.017432 | 0.059129 | 0.200587 | 0.253262 | 0.12799 | 0.012029 | 0.101286 |
| ncd_zlib_covar_tokens | Exploratory post-C1 held_out | 0.051307 | 0.010009 | 0.095693 | 0.297931 | 0.462941 | 0.188564 | 0.012408 | 0.177628 |
| ncd_zstd_covar_tokens | Exploratory post-C1 held_out | 0.094417 | 0.019746 | 0.165713 | 0.351297 | 0.504943 | 0.266316 | 0.016203 | 0.269416 |
| Flat-Struct-Combined | Exploratory post-C1 held_out | 0.233084 | 0.105542 | 0.32006 | 0.439616 | 0.620444 | 0.288081 | 0.052309 | 0.496592 |
| Flat-Full-Combined | Exploratory post-C1 held_out | 0.332997 | 0.310532 | 0.117582 | 0.398961 | 0.322857 | 0.267066 | 0.17169 | 0.582437 |
| G1_raw_sequitur | Exploratory post-C1 held_out | 0.096926 | 0.073548 | 0.033273 | 0.195346 | 0.362787 | 0.149942 | 0.031257 | 0.199109 |
| G1_raw_repair | Exploratory post-C1 held_out | 0.054984 | 0.036966 | 0.023537 | 0.136515 | 0.233079 | 0.064838 | 0.018678 | 0.118307 |
| G1b_seq_paired_boltz3 | Exploratory post-C1 held_out | 0.217666 | 0.220815 | 0.071928 | 0.218806 | 0.142578 | 0.125174 | 0.063748 | 0.429983 |
| G1b_seq_ctx_boltz5 | Exploratory post-C1 held_out | 0.270144 | 0.268374 | 0.103237 | 0.322374 | 0.208315 | 0.233152 | 0.117371 | 0.482408 |
| G2_struct_repair_boltz | Exploratory post-C1 held_out | 0.170907 | 0.113124 | 0.113097 | 0.17914 | 0.330964 | 0.097682 | 0.037957 | 0.307182 |
| G2b_shape_repair | Exploratory post-C1 held_out | 0.038842 | 0.022725 | 0.029446 | 0.087975 | 0.114739 | 0.033824 | 0.01592 | 0.074956 |
| G3_tree_dag_ens | Exploratory post-C1 held_out | 0.067982 | 0.035811 | 0.055027 | 0.105351 | 0.411943 | 0.057043 | 0.030693 | 0.113283 |
| G3_tree_repair_ens | Exploratory post-C1 held_out | 0.141084 | 0.066795 | 0.136687 | 0.170023 | 0.51405 | 0.093056 | 0.048849 | 0.264636 |
| G3_tree_edit_ens | Exploratory post-C1 held_out | 0.27853 | 0.148683 | 0.290173 | 0.367152 | 0.655234 | 0.263475 | 0.105 | 0.459187 |
| G4_edit_struct_boltz | Exploratory post-C1 held_out | 0.159088 | 0.143136 | 0.075709 | 0.222609 | 0.298639 | 0.139711 | 0.032199 | 0.324081 |
| G4_edit_both_boltz | Exploratory post-C1 held_out | 0.132268 | 0.120574 | 0.049075 | 0.253556 | 0.26924 | 0.175866 | 0.028191 | 0.269363 |
| G5_covar_repair_boltz | Exploratory post-C1 held_out | 0.152653 | 0.136848 | 0.05504 | 0.204536 | 0.313181 | 0.130427 | 0.03305 | 0.320251 |
| VirDec-Struct | Exploratory post-C1 held_out | 0.310643 | 0.233843 | 0.247232 | 0.373745 | 0.538748 | 0.27672 | 0.135016 | 0.457416 |
| VirDec-Full | Exploratory post-C1 held_out | 0.273521 | 0.268655 | 0.110574 | 0.385922 | 0.306331 | 0.284102 | 0.12727 | 0.49215 |
| BLASTn+Flat-Struct | Exploratory post-C1 held_out | 0.492308 | 0.285783 | 0.194765 | 0.645812 | 0.83039 | 0.427928 | 0.345704 | 0.624016 |
| BLASTn+VirDec-Struct | Exploratory post-C1 held_out | 0.384019 | 0.282356 | 0.043571 | 0.570767 | 0.782953 | 0.390961 | 0.241502 | 0.553958 |
| length_only | Exploratory post-C1 held_out | 0.150505 | 0.073743 | 0.117649 | 0.419024 | — | 0.27635 | 0.080265 | 0.313953 |
| length_plus_gc | Exploratory post-C1 held_out | 0.151993 | 0.083367 | 0.115564 | 0.446056 | — | 0.293817 | 0.069614 | 0.31422 |
