# A107 · BLOCKED exploratory observation and calibration controls

**BLOCKED EXPLORATORY OBSERVATION — NOT CONFIRMED H2 DISCOVERY, NOT RFAM-READY**

Coordinates refer to each alignment separately. Support depends on the supplied reference. The fresh noLP structures supplied no pairs. Flag exclusions are descriptive only. Alignment vetoes were not rerun. Controls provide limited calibration.

## A107 · Supplied pairs

| id | subset | left | right | d | E | score | p | substitutions | power | nseff | nseff pct | canonical pct | sensitivity | frames |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A107 | clean_fixed | 45 | 97 | 52 | 0.0167872 | 79.773 | 1.91242e-06 | 67 | 0.91 | 136.49 | 92.9 | 85.7 | False | {"-:-": 1, "3:-": 1, "3:1": 145} |
| A107 | clean_fixed | 51 | 91 | 40 | 1.04797e-09 | 176.186 | 1.19386e-13 | 77 | 0.93 | 139.29 | 94.8 | 91.1 | True | {"-:-": 2, "3:-": 1, "3:1": 143, "3:2": 1} |
| A107 | clean_fixed | 54 | 87 | 33 | 4.66058e-05 | 114.136 | 5.30939e-09 | 66 | 0.91 | 132.49 | 90.1 | 89.8 | True | {"-:-": 2, "3:1": 145} |
| A107 | clean_fixed | 55 | 86 | 31 | 1.79758e-10 | 186.352 | 2.04783e-14 | 80 | 0.94 | 130.25 | 88.6 | 85.9 | True | {"-:-": 2, "1:3": 145} |
| A107 | clean_non_seed_denovo | 49 | 62 | 13 | 1.33541e-08 | 122.919 | 1.52131e-12 | 74 | 0.92 | 110.72 | 91.5 | 83.7 | True | {"3:1": 121} |
| A107 | clean_non_seed_denovo | 52 | 59 | 7 | 0.0160031 | 66.2999 | 1.82309e-06 | 58 | 0.89 | 113.58 | 93.9 | 88.1 | False | {"3:1": 121} |
| A107 | clean_non_seed_denovo | 53 | 58 | 5 | 1.22464e-10 | 141.668 | 1.39513e-14 | 75 | 0.93 | 114.46 | 94.6 | 84.7 | True | {"1:3": 121} |

## A107 · Exploratory exclusions

| exclusion | subset | n | expected cov | qualifying | min E | pairs (left, right, E) |
| --- | --- | --- | --- | --- | --- | --- |
| union | clean_fixed | 125 | 6.1 | 4 | 7.40762e-11 | [[45, 97, 0.00823593], [51, 91, 1.43769e-08], [54, 87, 0.000463171], [55, 86, 7.40762e-11]] |
| union | clean_denovo | 125 | 6.4 | 2 | 7.28575e-07 | [[51, 64, 2.28125e-05], [55, 60, 7.28575e-07]] |
| union | clean_non_seed_denovo | 102 | 6.1 | 2 | 1.99887e-08 | [[49, 62, 8.54597e-06], [53, 58, 1.99887e-08]] |
| adapters_only | full_fixed | 158 | 6.6 | 4 | 3.72668e-13 | [[45, 98, 0.000444929], [51, 92, 2.08452e-12], [54, 88, 3.48915e-06], [55, 87, 3.72668e-13]] |
| adapters_only | clean_fixed | 145 | 6.4 | 4 | 8.56589e-14 | [[45, 97, 0.00117904], [51, 91, 5.92874e-13], [54, 87, 1.31428e-06], [55, 86, 8.56589e-14]] |
| adapters_only | clean_denovo | 145 | 6.6 | 4 | 3.63359e-09 | [[45, 70, 0.0180683], [51, 64, 2.30077e-08], [54, 61, 0.00102418], [55, 60, 3.63359e-09]] |
| adapters_only | clean_non_seed_denovo | 119 | 6.4 | 3 | 1.0659e-08 | [[49, 62, 3.32209e-07], [52, 59, 0.0348574], [53, 58, 1.0659e-08]] |

## Known-Fremin positive controls

| id | subset | left | right | d | E | score | p | substitutions | power | nseff | nseff pct | canonical pct | sensitivity | frames |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A144 | clean_fixed | 218 | 244 | 26 | 2.11817e-09 | 183.17 | 2.05727e-13 | 45 | 0.85 | 112.26 | 90.5 | 100 | True | {"-:-": 2, "2:1": 1, "3:2": 121} |
| A144 | clean_fixed | 219 | 243 | 24 | 6.24708e-08 | 160.696 | 6.06748e-12 | 47 | 0.86 | 110.82 | 89.4 | 92.1 | True | {"-:-": 2, "1:1": 121, "3:3": 1} |
| A144 | clean_fixed | 220 | 242 | 22 | 1.28707e-07 | 155.888 | 1.25006e-11 | 73 | 0.92 | 110.75 | 89.3 | 83.4 | True | {"-:-": 2, "1:2": 1, "2:3": 121} |
| A144 | clean_non_seed_denovo | 108 | 119 | 11 | 2.27738e-10 | 145.304 | 2.06547e-14 | 44 | 0.85 | 101.62 | 92.4 | 95 | True | {"3:2": 110} |
| A144 | clean_non_seed_denovo | 109 | 118 | 9 | 5.38684e-08 | 121.868 | 4.88558e-12 | 41 | 0.84 | 98.68 | 89.7 | 86.3 | True | {"1:1": 110} |
| A144 | clean_non_seed_denovo | 110 | 117 | 7 | 7.29133e-08 | 120.58 | 6.61285e-12 | 69 | 0.91 | 101.73 | 92.5 | 79.4 | True | {"2:3": 110} |
| A152 | clean_fixed | 59 | 90 | 31 | 9.52232e-06 | 110.577 | 1.10136e-09 | 33 | 0.79 | 136.88 | 91.3 | 95.8 | True | {"3:-": 2, "3:1": 147, "3:2": 1} |
| A152 | clean_fixed | 61 | 88 | 27 | 0.00309971 | 82.816 | 3.58514e-07 | 28 | 0.74 | 133.77 | 89.2 | 81.1 | False | {"2:-": 1, "2:2": 146, "2:3": 3} |
| A152 | clean_non_seed_denovo | 52 | 80 | 28 | 0.000166242 | 105.706 | 1.92276e-08 | 31 | 0.77 | 122.46 | 85.6 | 96.2 | True | {"3:1": 143} |
| A152 | clean_non_seed_denovo | 54 | 78 | 24 | 0.0425117 | 72.2257 | 4.91692e-06 | 32 | 0.78 | 115.3 | 80.6 | 78.6 | False | {"2:2": 143} |
