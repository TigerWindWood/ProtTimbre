"""Use native model entry points in separate, user-controlled environments."""

import csv
import importlib.metadata
import math
import subprocess

from .common import FIELDS, canonical, read_json, require


def descriptors(batch, ph):
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    for key, sequence in batch.items():
        protein = ProteinAnalysis(sequence)
        reduced, oxidized = protein.molar_extinction_coefficient()
        yield (
            key,
            dict(
                MW_Da=protein.molecular_weight(),
                pI=protein.isoelectric_point(),
                charge=protein.charge_at_pH(ph),
                GRAVY=protein.gravy(),
                aromatic_fraction=protein.aromaticity(),
                epsilon280_reduced=reduced,
                epsilon280_oxidized=oxidized,
            ),
        )


def num(value, prob=False):
    v = float(value)
    require(math.isfinite(v) and (not prob or 0 <= v <= 1), "Invalid numerical result")
    return v


def aggregate(batch):
    require(importlib.metadata.version("protpy") == "1.6.0", "Use protpy==1.6.0")
    import protpy

    for key, seq in batch.items():
        r = protpy.aggrescan(seq, window="psico", full=True).iloc[0]
        yield (
            key,
            {"Na4vSS": num(r["AGG_Na4vSS"]), "NnHS": num(r["AGG_NnHS"]), "nHS": int(r["AGG_nHS"])},
        )


def external(command, work, logfile):
    with logfile.open("a", encoding="utf-8") as out:
        subprocess.run(
            command,
            cwd=work,
            check=True,
            stdout=out,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
        )


def netsolp(batch, c, tmp, log):
    fasta = tmp / "input.fa"
    fasta.write_text("".join(f">{k}\n{s}\n" for k, s in batch.items()))
    result = tmp / "predictions.csv"
    external(
        [
            c["python"],
            "predict.py",
            "--FASTA_PATH",
            str(fasta),
            "--OUTPUT_PATH",
            str(result),
            "--MODELS_PATH",
            c["models"],
            "--MODEL_TYPE",
            c["model"],
            "--PREDICTION_TYPE",
            "SU",
            "--NUM_THREADS",
            str(c.get("threads", 4)),
        ],
        c["server"],
        log,
    )
    with result.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            key = row["sid"]
            require(
                row["fasta"] == batch[key], "NetSolP returned a different or truncated sequence"
            )
            yield (
                key,
                {
                    "solubility": num(row["predicted_solubility"], True),
                    "usability": num(row["predicted_usability"], True),
                },
            )


def deepstabp(batch, c, tmp, log):
    request = tmp / "in.json"
    response = tmp / "out.json"
    request.write_text(
        canonical(
            {
                "growth_temp": c["growth_c"],
                "mt_mode": c["mode"],
                "fasta": [{"header": k, "sequence": " ".join(seq)} for k, seq in batch.items()],
            }
        )
    )
    # Call the official local v1 code under its own interpreter, without an HTTP service.
    worker = (
        "import json,sys,torch\n"
        "from app.routers import version1 as api\n"
        "data=api.PredictorInfo(**json.load(open(sys.argv[1])))\n"
        "with torch.no_grad():\n"
        "    frame=api.predict(data)['Prediction']\n"
        "frame.to_json(sys.argv[2],orient='records',double_precision=13)\n"
    )
    external([c["python"], "-c", worker, str(request), str(response)], c["api_dir"], log)
    for row in read_json(response):
        yield row["Protein"], {"Tm_C": num(row["Tm"])}


def stoic(batch, c, tmp, log):
    folder = tmp / "in"
    folder.mkdir()
    target = tmp / "out"
    # Stoic treats each FASTA as a complex. Never send a multi-candidate FASTA here.
    for key, sequence in batch.items():
        (folder / f"{key}.fa").write_text(f">{key}\n{sequence}\n")
    command = [
        c["executable"],
        "--input-path",
        str(folder),
        "--output-dir",
        str(target),
        "--top-n",
        "3",
        "--model",
        c["model"],
        "--max-inference-seq-len",
        "1024",
    ]
    if c.get("device", "auto") != "auto":
        command.extend(["--device", c["device"]])
    external(command, tmp, log)
    for key, sequence in batch.items():
        data = read_json(target / f"{key}.json")
        require(isinstance(data, list) and 1 <= len(data) <= 3, "Unexpected Stoic output")
        options = []
        for entry in data:
            require(set(entry) == {"rank", "probability", sequence}, "Wrong chain in Stoic results")
            n = num(entry[sequence])
            require(n >= 1 and n.is_integer(), "Invalid copy number")
            options.append((int(n), num(entry["probability"], True)))
        require(len(set(n for n, p in options)) == len(options), "Duplicate candidate state")
        yield (
            key,
            {
                "copies": options[0][0],
                "top1_score": options[0][1],
                "top3": ",".join(f"{n}x={p:.7g}" for n, p in options),
            },
        )


ADAPTERS = {"netsolp": netsolp, "deepstabp": deepstabp, "stoic": stoic}


def validate(tool, rec):
    require(set(rec) == set(FIELDS[tool]), "Incomplete model output")
    for field, v in rec.items():
        if field == "top3":
            require(isinstance(v, str) and v and v.isprintable(), "Invalid stoichiometry list")
        else:
            num(v, field in {"solubility", "usability", "top1_score"})
    if tool == "stoic":
        require(type(rec["copies"]) is int and rec["copies"] >= 1, "Invalid stoichiometry")
    return rec
