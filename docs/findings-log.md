# Findings Log

Append-only record of **measured** facts, dataset counts, tool benchmarks, and verified literature claims.  
Mirror important entries in the swarm ledger via `./scripts/swarm finding "<text>" --kind measured|claimed|inferred --source <path>`.

Format:
`- **YYYY-MM-DD** [measured|claimed|inferred] (<task-id>, <source>): <statement with exact numbers>`

---

## Log

- **2026-12-24** [measured] (setup, local environment): Local compute verified as Apple M5 (10 CPU cores, 16 GB RAM), `uv` (`.venv` on CPython 3.13.12), `cargo`, `brew`, and `conda` available. Bioinformatics binaries (`RNAfold`, `cmsearch`, `r-scape`) are not yet installed and must be provisioned & verified in Phase 1 (`explore`).
