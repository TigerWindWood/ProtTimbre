"""Report missing dependencies without launching a predictor or downloading data."""

import importlib.metadata
import os
import subprocess
from pathlib import Path

from .common import TOOLS
from .inputs import configure


def add_command(sub):
    p = sub.add_parser("doctor", help="Check installed packages, paths and local model files")
    p.add_argument("--config", type=Path)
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
            ["torch", "pandas", "numpy", "onnxruntime"]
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
            yield "missing packages " + " ".join(result.stdout.split())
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
    print(
        "Static checks only. Hub caches, accelerator support and inference still require a smoke test."
    )
    return 0 if ok else 2
