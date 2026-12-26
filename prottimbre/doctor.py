"""Check installations and optionally run a fresh end-to-end test."""

import importlib.metadata
import os
import subprocess
from pathlib import Path

from .common import ENDPOINTS, TOOLS, require
from .inputs import configure
from .verify import check_results


def add_command(sub):
    p = sub.add_parser("doctor", help="Check installed packages, paths and local model files")
    p.add_argument("--config", type=Path)
    p.add_argument(
        "--smoke-test",
        type=Path,
        metavar="DIR",
        help="Run configured tools on two artificial sequences in a new or empty directory",
    )
    p.add_argument(
        "--require-all", action="store_true", help="Require all five prediction endpoints"
    )
    p.set_defaults(func=doctor, only=None, ph=7.0)


def net_files(c):
    directory = Path(c["models"])
    yield directory / "ESM12_alphabet.pkl"
    for task in ("Solubility", "Usability"):
        if c["model"] == "Distilled":
            yield directory / f"{task}_ESM1b_distilled_quantized.onnx"
        else:
            versions = ["ESM12", "ESM1b"] if c["model"] == "Both" else [c["model"]]
            for m in versions:
                for i in range(5):
                    yield directory / f"{task}_{m}_{i}_quantized.onnx"


def check(name, c):
    if name in ("aggrescan", "descriptors"):
        package, expected = ("protpy", "1.6.0") if name == "aggrescan" else ("biopython", "1.87")
        actual = importlib.metadata.version(package)
        if actual != expected:
            yield f"{package} {actual}, expected {expected}"
        return
    exe = c.get("python") or c.get("executable")
    if not Path(exe).is_file() or not os.access(exe, os.X_OK):
        yield "missing executable"
    elif name != "stoic":
        packages = (
            ["torch", "pandas", "numpy", "onnxruntime", "esm"]
            if name == "netsolp"
            else [
                "Bio",
                "torch",
                "pandas",
                "pytorch_lightning",
                "fastapi",
                "transformers",
                "sentencepiece",
            ]
        )
        script = (
            "import importlib.util as u\nfor p in "
            + repr(packages)
            + ":\n if u.find_spec(p) is None: print(p)"
        )
        result = subprocess.run([exe, "-c", script], capture_output=True, text=True, timeout=30)
        if result.returncode:
            yield "could not run Python dependency check"
        elif result.stdout:
            missing = ["esm (fair-esm)" if s == "esm" else s for s in result.stdout.split()]
            yield "missing packages " + " ".join(missing)
    if name == "netsolp":
        files = [Path(c["server"]) / f for f in ("predict.py", "data.py")] + list(net_files(c))
    elif name == "deepstabp":
        files = [
            Path(c["api_dir"]) / p
            for p in (
                "app/routers/version1.py",
                "app/predictor.py",
                "trained_model/b25_sampled_10k_tuned_2_d01/checkpoints/epoch=1-step=2316.ckpt",
            )
        ]
    else:
        model = c["model"]
        if os.path.isabs(model) and not Path(model).is_dir():
            yield "local model directory unavailable"
        return
    for f in files:
        if not f.is_file() or f.stat().st_size == 0:
            yield f"absent or empty file {f.name}"


def smoke_test(args, config):
    """Use normal assessment and verification paths without reusing cached predictions."""
    from .cli import main

    destination = args.smoke_test.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    require(not any(destination.iterdir()), "Use a new or empty directory for --smoke-test")
    fasta = destination / "artificial.fasta"
    with fasta.open("x", encoding="ascii") as fp:
        fp.write(
            ">probe_a\nACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY\n"
            ">probe_b\nQKADSESYNVTTGRPALYEDEQKSQGNSDPTYAGLKEEAS\n"
        )
    # Fixed metadata exercises both conditional adapters.
    command = [
        "assess",
        "--refresh",
        "--fasta",
        str(fasta),
        "-o",
        str(destination),
        "--host",
        "ecoli",
        "--protein-class",
        "soluble",
        "--growth-c",
        "37",
        "--mode",
        "Lysate",
    ]
    if args.config:
        command += ["--config", str(args.config)]
    if args.require_all:
        command.append("--require-all")
    print("Running configured predictors on two artificial sequences.", flush=True)
    status = main(command)
    if status:
        return status
    coverage = check_results(destination)["coverage"]
    require(coverage["rows"] == 2, "Smoke test did not preserve both records")
    for prop, (name, *_) in ENDPOINTS.items():
        if name in config and coverage["by_property"][prop]["statuses"] != {"computed": 2}:
            print(f"Smoke test incomplete for {prop}. Inspect {destination / 'properties.tsv'}")
            return 2
    print("Smoke test passed. Fresh predictions and saved evidence agree.")
    return 0


def doctor(args):
    config = configure(args)
    ok = True
    for name in TOOLS:
        if name not in config:
            print(name, "disabled")
            continue
        try:
            problems = list(check(name, config[name]))
        except (ImportError, OSError, subprocess.TimeoutExpired) as e:
            problems = [str(e)]
        if problems:
            ok = False
        print(name, " | ".join(problems) if problems else "OK")
    if not ok:
        return 2
    if args.require_all and set(TOOLS) != set(config):
        print("Incomplete configuration. All five endpoints are required.")
        return 3
    if args.smoke_test:
        return smoke_test(args, config)
    print(
        "Static checks only. Hub caches, accelerator support and inference still require a smoke test."
    )
    return 0
