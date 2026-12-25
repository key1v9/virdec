# Experiments

Every experiment run gets its own immutable directory:

```
experiments/<YYYYMMDD>-<short-slug>/
├── config.json      # exact parameters, dataset manifest hash, random seed
├── command.txt      # exact CLI invocation + git commit SHA
├── metrics.json     # machine-readable primary metrics
├── notes.md         # short factual summary (measured vs inferred)
└── outputs/         # derived tables, alignments, plots (no gigabyte raw dumps)
```

**Rule:** Never overwrite or mutate a completed run directory. If you fix a bug or change a parameter, start a new run folder and reference the prior run.
