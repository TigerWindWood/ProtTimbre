"""Summarize coverage per input chain, independently of experimental replicates."""

from collections import Counter

from .common import ENDPOINTS, require


def summarize(records, measured):
    """Count a zero score as a prediction. Count every recorded measurement separately."""
    observations = Counter(row["property"] for row in measured)
    endpoints = {}
    complete = 0
    for row in records:
        n = sum(row.get(field) not in (None, "") for _, field, _, _ in ENDPOINTS.values())
        require(str(n) == str(row["n_predicted"]), "Inconsistent n_predicted in properties.tsv")
        complete += n == len(ENDPOINTS)
    for prop, (tool, field, _, _) in ENDPOINTS.items():
        statuses = Counter()
        for row in records:
            status = row[tool + "_status"]
            present = row.get(field) not in (None, "")
            require(
                status and present == (status in {"computed", "cached"}),
                f"Inconsistent {tool} status and {field} value in properties.tsv",
            )
            statuses[status] += 1
        endpoints[prop] = {
            "predicted": statuses["computed"] + statuses["cached"],
            "measurements": observations[prop],
            "statuses": dict(sorted(statuses.items())),
        }
    return {
        "rows": len(records),
        "complete_rows": complete,
        "predicted": sum(item["predicted"] for item in endpoints.values()),
        "possible": len(records) * len(ENDPOINTS),
        "by_property": endpoints,
    }


def print_coverage(coverage):
    rows = coverage["rows"]
    complete = coverage["complete_rows"]
    state = "complete" if complete == rows else "partial" if coverage["predicted"] else "none"
    print(
        f"Prediction coverage {coverage['predicted']}/{coverage['possible']} ({state}). "
        f"Rows with all endpoints {complete}/{rows}."
    )
    print("  Property              Predicted   Measurements   Model status by row")
    for prop, data in coverage["by_property"].items():
        counts = " ".join(f"{k}={v}" for k, v in data["statuses"].items())
        fraction = f"{data['predicted']}/{rows}"
        print(f"  {prop:21} {fraction:11} {data['measurements']:<14} {counts}")
