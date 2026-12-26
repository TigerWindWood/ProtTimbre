"""Use native model entry points in separate, user-controlled environments."""

import csv
import importlib.metadata
import json
import math
import subprocess
from functools import partial
from pathlib import Path

from .common import FIELDS, canonical, require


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
    require(not isinstance(value, bool), "Expected a number, got a boolean")
    try:
        v = float(value)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError("Invalid numerical result") from error
    require(math.isfinite(v) and (not prob or 0 <= v <= 1), "Invalid numerical result")
    return v


def _prediction_json(path):
    # The standard decoder silently keeps the last value of a repeated field.
    def unique_fields(pairs):
        fields = dict(pairs)
        require(len(fields) == len(pairs), "Duplicate field in prediction JSON")
        return fields

    with path.open(encoding="utf-8-sig") as f:
        return json.load(f, object_pairs_hook=unique_fields)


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
        try:
            reader = csv.DictReader(f, strict=True)
            fields = reader.fieldnames or []
            required = {"sid", "fasta", "predicted_solubility", "predicted_usability"}
            require(
                len(set(fields)) == len(fields) and required <= set(fields),
                "Missing or duplicate NetSolP CSV columns",
            )
            for row in reader:
                require(None not in row and None not in row.values(), "Ragged NetSolP CSV row")
                key = row["sid"]
                require(key in batch, "Unknown NetSolP sequence ID")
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
        except csv.Error as error:
            raise ValueError(f"Malformed NetSolP CSV: {error}") from error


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
    rows = _prediction_json(response)
    require(isinstance(rows, list), "Expected a list of DeepSTABp results")
    for row in rows:
        require(isinstance(row, dict) and {"Protein", "Tm"} <= row.keys(), "Bad DeepSTABp row")
        key = row["Protein"]
        require(isinstance(key, str) and key in batch, "Unknown DeepSTABp protein ID")
        yield key, {"Tm_C": num(row["Tm"])}


def stoic(batch, c, tmp, log):
    folder = tmp / "in"
    folder.mkdir()
    target = tmp / "out"
    # Stoic treats each FASTA as a complex. Use one FASTA record per file.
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
        data = _prediction_json(target / f"{key}.json")
        require(isinstance(data, list) and 1 <= len(data) <= 3, "Unexpected Stoic output")
        ranked = []
        for entry in data:
            require(
                isinstance(entry, dict) and set(entry) == {"rank", "probability", sequence},
                "Missing field or wrong chain in Stoic results",
            )
            n = num(entry[sequence])
            require(n >= 1 and n.is_integer(), "Invalid copy number")
            ranked.append((num(entry["rank"]), int(n), num(entry["probability"], True)))
        # Stoic sums per-chain ranks. Our one-chain inputs have ranks 1.0, 2.0, ...
        ranked.sort()
        require(
            all(rank == i for i, (rank, _, _) in enumerate(ranked, 1)),
            "Expected unique consecutive Stoic ranks starting at 1",
        )
        options = [(n, p) for _, n, p in ranked]
        require(len({n for n, _ in options}) == len(options), "Duplicate oligomeric state")
        scores = [p for _, p in options]
        require(scores == sorted(scores, reverse=True), "Stoic ranks conflict with probabilities")
        # Top-k probabilities can omit mass. Allow float32 roundoff at unity.
        require(sum(scores) <= 1 + 1e-6, "Stoic probabilities sum to more than one")
        yield (
            key,
            {
                "copies": options[0][0],
                "top1_score": options[0][1],
                "top3": ",".join(f"{n}x={p:.7g}" for n, p in options),
            },
        )


def solubility_head(name, batch, c, tmp, log):
    fasta = tmp / "input.fa"
    result = tmp / "scores.tsv"
    fasta.write_text("".join(f">{sid}\n{seq}\n" for sid, seq in batch.items()), encoding="ascii")
    external(
        [
            c["python"],
            str(Path(__file__).with_name("solubility_worker.py")),
            name,
            "--assets",
            c["assets"],
            "--backbone",
            c["backbone"],
            "--device",
            c["device"],
            "--fasta",
            str(fasta),
            "--output",
            str(result),
        ],
        tmp,
        log,
    )
    with result.open(encoding="ascii", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", strict=True)
        require(next(rows, None) == ["id", "score"], "Invalid score header")
        seen = set()
        for sid, raw in rows:
            require(sid in batch and sid not in seen, "Unknown or duplicate solubility ID")
            seen.add(sid)
            yield sid, {name + "_sol": num(raw, prob=True)}
        require(seen == batch.keys(), "Missing solubility predictions")


ADAPTERS = {
    "netsolp": netsolp,
    "deepstabp": deepstabp,
    "stoic": stoic,
    "oracle_sol": partial(solubility_head, "oracle"),
    "plm_sol": partial(solubility_head, "plm"),
}


def check_stoic_candidates(record):
    candidates = record["top3"].split(",")
    require(1 <= len(candidates) <= 3, "Invalid candidate count")
    seen = set()
    previous = 1.0
    mass = 0.0
    for i, item in enumerate(candidates):
        copies, separator, value = item.partition("x=")
        require(separator and copies.isdecimal(), "Invalid candidate format")
        n = int(copies)
        score = num(value, prob=True)
        require(n > 0 and n not in seen and score <= previous, "Invalid candidate ranking")
        if i == 0:
            # The top3 field is written at seven significant digits.
            expected = float(format(float(record["top1_score"]), ".7g"))
            require(n == record["copies"] and score == expected, "Top candidate mismatch")
        seen.add(n)
        previous = score
        mass += score
    # Include rounding of up to three scores in addition to the adapter tolerance.
    require(mass <= 1 + 1.2e-6, "Invalid probability sum")


def validate(tool, rec):
    require(set(rec) == set(FIELDS[tool]), "Incomplete model output")
    for field, v in rec.items():
        if field == "top3":
            require(isinstance(v, str) and v and v.isprintable(), "Invalid stoichiometry list")
        else:
            num(
                v,
                field
                in {
                    "solubility",
                    "usability",
                    "top1_score",
                    "protein_sol",
                    "oracle_sol",
                    "plm_sol",
                },
            )
    if tool == "stoic":
        require(type(rec["copies"]) is int and rec["copies"] >= 1, "Invalid stoichiometry")
        check_stoic_candidates(rec)
    if tool == "aggrescan":
        require(type(rec["nHS"]) is int and rec["nHS"] >= 0, "Invalid hotspot count")
    return rec
