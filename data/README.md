# Data & Manifests

- **Raw downloads** go into `data/raw/` (gitignored).
- **Fetch scripts** live in `data/fetch_*.py` or `data/fetch_*.sh` and must be deterministic/idempotent.
- **Manifests & checksums** live in `data/manifests/` (committed to git) recording source URL, download date, release version (e.g., Rfam 15.x, RefSeq Viral release date), sequence counts, and SHA-256 hashes.
- **Locked benchmark splits** (`data/splits/rfam_viral_split.json`) are committed and frozen **before** algorithm tuning in Phase 2 (`benchmark`). Never tune on `held_out`.
