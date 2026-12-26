"""Evaluate one prespecified task and assay cohort at a time."""

import csv
import json
import sys
from pathlib import Path

from .adapters import num
from .common import require
from .reports import atomic_text


def add_command(sub):
    parser = sub.add_parser(
        "benchmark", help="Compare one prediction column with independent experimental labels"
    )
    parser.add_argument(
        "--predictions",
        type=Path,
        required=True,
        help="TSV with job, chain and a prediction column",
    )
    parser.add_argument(
        "--labels", type=Path, required=True, help="TSV with job, chain and a label column"
    )
    parser.add_argument("--score", required=True)
    parser.add_argument("--label", default="label")
    parser.add_argument(
        "--baseline", help="Compare a second column on the exact same labeled records"
    )
    parser.add_argument(
        "--baseline-threshold", type=float, help="Prespecified binary cutoff for the baseline"
    )
    parser.add_argument(
        "--task", choices=("binary", "multiclass", "regression", "association"), required=True
    )
    parser.add_argument(
        "--threshold", type=float, help="Prespecified cutoff for binary MCC and accuracy"
    )
    parser.add_argument(
        "--lower-is-positive",
        action="store_true",
        help="For binary tasks, rank lower scores first and call values <= the cutoff positive",
    )
    parser.add_argument(
        "--baseline-lower-is-positive",
        action="store_true",
        help="Apply the lower-is-positive convention to the binary baseline",
    )
    parser.add_argument(
        "--include-partial-structures",
        action="store_true",
        help="Use available scores from incomplete chains or assemblies for descriptive analysis",
    )
    parser.add_argument("-o", "--out", type=Path, required=True, help="Output JSON")
    parser.set_defaults(func=benchmark)


def indexed(path, key, *, incomplete=None):
    """Index one column and optionally collect IDs flagged by the available status columns."""
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp, delimiter="\t", strict=True)
        fields = reader.fieldnames or []
        require(
            len(fields) == len(set(fields)) and {"job", "chain", key} <= set(fields),
            f"Missing or duplicate columns in {path.name}",
        )
        for r in reader:
            require(None not in r and None not in r.values(), "Ragged benchmark row")
            tag = r["job"].strip(), r["chain"].strip()
            require(all(tag) and tag not in result, f"Empty or repeated identifier {tag}")
            result[tag] = r[key].strip()
            if incomplete is not None and any(
                r.get(field, "ok").strip() != "ok"
                for field in ("structure_status", "assembly_status")
            ):
                incomplete.add(tag)
    return result


def metrics(y, pred, task, threshold=None, *, lower_is_positive=False):
    try:
        from scipy.stats import pearsonr, spearmanr
        from sklearn import metrics as sk
    except ImportError as error:
        raise ImportError(
            "Install the benchmark extra with python -m pip install '.[benchmark]'"
        ) from error
    require(len(y) == len(pred) and len(y) >= 2, "Need at least two matched observations")
    require(task == "binary" or threshold is None, "--threshold only applies to binary tasks")
    require(task == "binary" or not lower_is_positive, "Score direction requires a binary task")
    if task == "multiclass":
        require(len(set(y)) >= 2, "Need two or more observed classes")
        return dict(
            accuracy=sk.accuracy_score(y, pred),
            macro_f1=sk.f1_score(y, pred, average="macro", zero_division=0),
            mcc=sk.matthews_corrcoef(y, pred),
        )
    y = list(map(num, y))
    pred = list(map(num, pred))
    if task == "binary":
        require(set(y) == {0, 1}, "Labels must include both 0 and 1")
        # Rank and threshold in the same direction, preserving ties at the cutoff.
        if lower_is_positive:
            pred = [-v for v in pred]
        m = dict(
            auroc=sk.roc_auc_score(y, pred),
            average_precision=sk.average_precision_score(y, pred),
            positive_fraction=sum(y) / len(y),
        )
        if threshold is not None:
            cutoff = -num(threshold) if lower_is_positive else num(threshold)
            calls = [int(v >= cutoff) for v in pred]
            specificity, sensitivity = sk.recall_score(y, calls, labels=[0, 1], average=None)
            m.update(
                mcc=sk.matthews_corrcoef(y, calls),
                accuracy=sk.accuracy_score(y, calls),
                specificity=specificity,
                sensitivity=sensitivity,
                balanced_accuracy=(specificity + sensitivity) / 2,
            )
        return m
    m = dict(pearson=None, spearman=None)
    if len(set(y)) >= 2 and len(set(pred)) >= 2:
        m.update(pearson=pearsonr(y, pred).statistic, spearman=spearmanr(y, pred).statistic)
    if task == "regression":
        m.update(mae=sk.mean_absolute_error(y, pred), rmse=sk.root_mean_squared_error(y, pred))
    return m


def benchmark(args):
    from .structure import STRUCTURE_SCORES

    require(
        args.out.resolve() not in {args.labels.resolve(), args.predictions.resolve()},
        "Would overwrite input",
    )
    require(
        args.baseline or not args.baseline_lower_is_positive,
        "--baseline-lower-is-positive requires --baseline",
    )
    require(
        not {args.label, args.score, args.baseline}.intersection({"job", "chain"}),
        "Matching identifiers cannot serve as labels or scores",
    )
    require(
        args.label not in (args.score, args.baseline) or not args.labels.samefile(args.predictions),
        "The same column in one file cannot serve as both label and prediction",
    )
    structural = args.score in STRUCTURE_SCORES or args.baseline in STRUCTURE_SCORES
    incomplete = set() if structural else None
    predictions = indexed(args.predictions, args.score, incomplete=incomplete)
    labels = indexed(args.labels, args.label)
    require(
        args.baseline or args.baseline_threshold is None, "--baseline-threshold requires --baseline"
    )
    reference = indexed(args.predictions, args.baseline) if args.baseline else None
    used = []
    misses = {"no_label": 0, "unmatched_id": 0, "no_score": 0}
    if reference is not None:
        misses["no_baseline"] = 0
    if structural:
        misses["incomplete_structure"] = 0
    for tag, y in labels.items():
        if not y:
            misses["no_label"] += 1
        elif tag not in predictions:
            misses["unmatched_id"] += 1
        elif structural and not args.include_partial_structures and tag in incomplete:
            misses["incomplete_structure"] += 1
        elif not predictions[tag]:
            misses["no_score"] += 1
        elif reference is not None and not reference[tag]:
            misses["no_baseline"] += 1
        else:
            used.append(tag)
    truth = [labels[tag] for tag in used]
    raw = metrics(
        truth,
        [predictions[tag] for tag in used],
        args.task,
        args.threshold,
        lower_is_positive=args.lower_is_positive,
    )
    info = dict(
        task=args.task,
        score=args.score,
        label=args.label,
        n_labels=len(labels),
        n_used=len(used),
        excluded=misses,
        threshold=args.threshold,
        metrics={k: float(v) if v is not None else None for k, v in raw.items()},
    )
    if args.task == "binary":
        info["lower_is_positive"] = args.lower_is_positive
    if structural:
        info["include_partial_structures"] = args.include_partial_structures
        info["n_incomplete_structures_used"] = len(incomplete.intersection(used))
    if reference is not None:
        ref = metrics(
            truth,
            [reference[tag] for tag in used],
            args.task,
            args.baseline_threshold,
            lower_is_positive=args.baseline_lower_is_positive,
        )
        info["baseline"] = args.baseline
        info["baseline_threshold"] = args.baseline_threshold
        if args.task == "binary":
            info["baseline_lower_is_positive"] = args.baseline_lower_is_positive
        info["baseline_metrics"] = {k: float(v) if v is not None else None for k, v in ref.items()}
        info["score_minus_baseline"] = {
            k: float(v - ref[k])
            for k, v in raw.items()
            if k != "positive_fraction" and v is not None and ref.get(k) is not None
        }
    result = json.dumps(info, indent=2, allow_nan=False) + "\n"
    atomic_text(args.out, result)
    sys.stdout.write(result)
    return 0
