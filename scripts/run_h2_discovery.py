"""Run H2 in immutable stages. See --help for the order."""

import argparse
import json
import shlex
import subprocess
import sys
from pathlib import Path

from virdec.discover import masking as m
from virdec.tools import REPO_ROOT, tool_version


def check_config(original, current, *, continuation=False):
    """Keep every scientific parameter and input digest locked across stages."""
    allowed = {"cpu", "commit"} if continuation else set()
    changed = original.keys() ^ current.keys()
    changed |= {k for k in original.keys() & current.keys() if original[k] != current[k]}
    if changed - allowed:
        raise ValueError(f"Changed parameters or input snapshots: {sorted(changed - allowed)}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "stage", choices=["mask", "scan", "cluster", "screen", "control", "report", "verify"]
    )
    parser.add_argument("--cpu", type=int, default=6, choices=range(1, 9))
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Permit a worker-count or checkout change after scan. Save stage-specific config.",
    )
    parser.add_argument(
        "--run", type=Path, default=Path("experiments/20261226-h2-discover-candidates")
    )
    args = parser.parse_args()
    if args.resume and args.stage in {"mask", "scan"}:
        parser.error("--resume requires a completed scan")
    run = args.run.resolve()
    out = run / "outputs"
    config = {
        "seed": 42,
        "cpu": args.cpu,
        "width": 120,
        "step": 40,
        "entropy_width": 24,
        "entropy_bits": 1.2,
        "mfe_per_nt": -0.25,
        "paired_fraction": 0.45,
        "shuffles": [10, 30],
        "z": -2.0,
        "boltzmann": 20,
        "min_cluster": 8,
        "min_tree_savings_exclusive": 0.0,
        "min_string_gain_exclusive": 0.0,
        "distance_quantile": 0.10,
        "refine": "cmbuild --refine",
        "family_overlap": 0.5,
        "nr95_exclusive": 0.95,
        "nr98_inclusive": 0.98,
        "commit": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        "cm_E": 0.01,
        "recruit_E": 1e-4,
        "strict_E": 1e-6,
        "min_nr98": 10,
        "min_strict": 3,
        "rscape_E": 0.05,
        "min_consensus_pairs": 4,
        "max_gap_fraction": 0.7,
        "calibration_mb": 0.05,
        "inputs": {
            str(p.relative_to(REPO_ROOT)): m.digest(p)
            for p in (m.INDEX, m.BED, m.GENOMES, m.RFAM, m.VIRAL, m.RNA_CM, m.FREMIN)
        },
    }
    if args.stage == "mask":
        run.mkdir()
        out.mkdir()
        m.write_json(run / "config.json", config)
        m.write_json(
            out / "versions.json",
            {t: tool_version(t) for t in ("cmsearch", "blastn", "RNAalifold", "R-scape", "mafft")},
        )
    else:
        original = json.loads((run / "config.json").read_text())
        # A sibling can commit unrelated results while a chained command is running.
        # Compare shared dependencies and retain the actual HEAD in each stage snapshot.
        current = config.copy()
        if args.stage != "verify" and original["commit"] != config["commit"]:
            subprocess.run(
                [
                    "git",
                    "diff",
                    "--exit-code",
                    "--quiet",
                    original["commit"],
                    "--",
                    "pyproject.toml",
                    "uv.lock",
                    "src/virdec",
                    ":(exclude)src/virdec/discover/window_scanner.py",
                    ":(exclude)src/virdec/discover/decompiler_pipeline.py",
                    ":(exclude)src/virdec/discover/masking.py",
                    ":(exclude)src/virdec/tools.py",
                ],
                check=True,
            )
            current["commit"] = original["commit"]
        check_config(original, current, continuation=args.resume or args.stage == "verify")
        if args.stage == "verify":
            from virdec.discover.decompiler_pipeline import verify

            verify(out, config)
            return
        previous = {
            "scan": "mask",
            "cluster": "scan",
            "screen": "cluster",
            "report": "screen",
            "control": "screen",
        }
        if not (out / (previous[args.stage] + ".json")).is_file():
            raise ValueError(f"Missing prerequisite {previous[args.stage]}")
        if args.resume:
            for tool, version in json.loads((out / "versions.json").read_text()).items():
                if tool_version(tool) != version:
                    raise ValueError(f"Changed tool version: {tool}")
    if (run / "metrics.json").exists():
        raise FileExistsError("Completed run")
    files = [Path(__file__).resolve(), Path(m.__file__)]
    if args.stage != "mask":
        from virdec.discover import decompiler_pipeline as pipeline

        files.append(Path(pipeline.__file__))
        if args.stage == "cluster":
            pipeline.verify_scan(out, config)
    snapshot = run / "source" / args.stage
    if args.stage == "screen" and args.resume and snapshot.exists():
        if (out / "screen.json").exists():
            raise FileExistsError("Screen already completed")
        snapshot = snapshot.with_name(f"screen-{len(list(snapshot.parent.glob('screen*')))}")
    snapshot.mkdir(parents=True)
    m.write_json(snapshot / "config.json", config)
    if args.resume:
        m.write_json(
            snapshot / "prerequisites.json",
            {str(p.relative_to(out)): m.digest(p) for p in sorted(out.rglob("*")) if p.is_file()},
        )
    for p in files:
        (snapshot / p.name).write_bytes(p.read_bytes())
    with (run / "command.txt").open("a") as f:
        print(
            "# HEAD",
            subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
            file=f,
        )
        for p in files:
            print("#", m.digest(p), p.relative_to(REPO_ROOT), file=f)
        print("uv run python", shlex.join(sys.argv), file=f)
    if args.stage == "mask":
        m.mask_known(out, args.cpu)
    elif args.stage == "screen":
        pipeline.screen(out, config, resume=args.resume)
    else:
        getattr(pipeline, args.stage)(out, config)


if __name__ == "__main__":
    main()
