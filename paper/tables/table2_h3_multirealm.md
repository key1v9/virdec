# H3 · Observational paired-window profile

250 accessions across 4 realms. Differences average real minus dinucleotide shuffle within accession for retained 120-nt windows. BH q values accompany each contrast. Partial Spearman ρ uses ranked accession means on primary windows. Matched accessions compare UTR/intergenic with ORF. Classification is pooled across strata with viral families held out. Annotations include reverse-only overlaps.

## Accession means and composition-adjusted coupling

| stratum | accessions | primary | retained | delta mfe z | mfe q | delta bits node | tree q | partial rho | matched accessions | known union | reverse only |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Leviviricetes | 50 | 1000 | 991 | -2.3482 | 2.36848e-14 | 0.317056 | 1.65793e-13 | -0.625809 | 23 | 105 | 43 |
| Euk +ssRNA | 50 | 983 | 958 | -0.680862 | 1.41163e-09 | 0.0717343 | 0.00264599 | -0.60335 | 42 | 71 | 4 |
| Small DNA phage | 50 | 1000 | 922 | -0.533604 | 4.03344e-10 | 0.0482016 | 0.0402569 | -0.593378 | 46 | 1 | 0 |
| dsRNA | 50 | 696 | 676 | -0.267639 | 0.0666338 | 0.062951 | 0.0397563 | -0.600713 | 16 | 6 | 4 |
| −ssRNA | 50 | 930 | 897 | -0.0676016 | 0.48346 | 0.000470608 | 0.833278 | -0.545472 | 34 | 3 | 0 |

## Known-window classification across all strata

| method | n windows | n positive | auroc | auprc | delta auroc q bh | delta auprc q bh |
| --- | --- | --- | --- | --- | --- | --- |
| covariates_mfe_cv | 4609 | 186 | 0.835711 | 0.146567 | — | — |
| covariates_mfe_grammar_cv | 4609 | 186 | 0.832653 | 0.144212 | 0.0899101 | 0.266733 |
