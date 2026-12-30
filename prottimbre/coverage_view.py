"""Offline, aggregate views of the counts returned by the archive verifier."""

from html import escape

LABELS = {
    "solubility": "Solubility",
    "soluble_expression": "Soluble expression",
    "aggregation": "Aggregation",
    "thermal_stability": "Thermal stability",
    "oligomeric_state": "Oligomeric state",
}
PALETTE = {
    "computed": "#087e76",
    "cached": "#4563ae",
    "disabled": "#d9e3eb",
    "failed": "#bd5737",
    "other": "#d8a13b",
}


def coverage_svg(coverage, rows):
    """Draw one stacked bar per endpoint with a common denominator."""
    total = coverage["rows"]
    height = 219 + 55 * len(rows)
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="{height}" '
        f'viewBox="0 0 1080 {height}" role="img" aria-labelledby="title description">',
        '<title id="title">ProtTimbre property coverage</title>',
        f'<desc id="description">{coverage["predicted"]} of {coverage["possible"]} '
        f"predictions available across {total} input rows. Measurements count separately.</desc>",
        '<rect width="100%" height="100%" rx="16" fill="#fff"/>',
        '<g font-family="Inter,Segoe UI,Arial,Liberation Sans,sans-serif" fill="#18374d">',
    ]

    def label(x, y, text, size=18, bold=False, right=False, color="#18374d"):
        lines.append(
            f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" '
            f'font-weight="{700 if bold else 400}" text-anchor="{"end" if right else "start"}">'
            f"{escape(str(text))}</text>"
        )

    def rule(y):
        lines.append(f'<path d="M30 {y}H1050" fill="none" stroke="#e1e8ec"/>')

    label(30, 45, "Property coverage", 29, bold=True)
    label(1050, 44, "ProtTimbre", 22, bold=True, right=True, color="#087e76")
    label(
        30,
        78,
        f"{coverage['predicted']:,} of {coverage['possible']:,} predictions available"
        f"   ·   {coverage['complete_rows']:,} of {total:,} rows complete",
        color="#435f72",
    )
    for i, (name, color) in enumerate(PALETTE.items()):
        x = 31 + 150 * i
        lines.append(f'<rect x="{x}" y="104" width="15" height="15" rx="3" fill="{color}"/>')
        label(x + 23, 117, name.title(), 16)
    rule(139)
    for x, header in (
        (30, "Property"),
        (277, "Share of input rows"),
        (880, "Predicted"),
        (1050, "Measurements"),
    ):
        label(x, 168, header, 16, bold=True, right=x > 700, color="#476478")

    for index, row in enumerate(rows):
        y = 204 + index * 55
        label(30, y + 6, LABELS[row["property"]], bold=True)
        start = 0
        for status, color in PALETTE.items():
            count = row[status]
            if not count:
                continue
            x = 277 + 389 * start / total
            width = 389 * count / total
            lines.append(
                f'<rect x="{x:.4f}" y="{y - 11}" width="{width:.4f}" height="22" fill="{color}">'
                f"<title>{status.title()} · {count:,} of {total:,}</title></rect>"
            )
            start += count
        label(880, y + 6, f"{row['predicted']:,} / {total:,}", 17, right=True)
        label(1050, y + 6, f"{row['measurements']:,}", 17, right=True)
        rule(y + 27)
    label(
        30,
        height - 19,
        "Measurements include replicates. Coverage describes availability and does not estimate accuracy.",
        16,
        color="#476478",
    )
    lines.append("</g></svg>")
    return "\n".join(lines) + "\n"


STYLE = """
*{box-sizing:border-box}
body{background:#f1f6f8;color:#18374d;font:16px/1.5 system-ui,sans-serif;margin:0}
main{max-width:1130px;margin:auto;padding:30px 24px}
header,footer,nav{display:flex;align-items:center;gap:16px;flex-wrap:wrap}
header,footer{justify-content:space-between}
h1,h2,p{margin:0}h1{font-size:24px}h2{font-size:20px}
.verified{font-weight:600;color:#076a60;background:#d9f1eb;border-radius:6px;padding:5px 12px}
section{border:1px solid #d9e4ea;border-radius:16px;background:white;margin:18px 0;overflow:auto}
svg{display:block;width:100%;min-width:760px;height:auto}
.detail{padding:20px 28px}
table{border-collapse:collapse;width:100%;font-size:15px;font-variant-numeric:tabular-nums}
th,td{padding:10px 8px;text-align:right;border-bottom:1px solid #e2eaef;white-space:nowrap}
th:first-child{text-align:left;padding-left:0}
thead{color:#476478}
p,footer{font-size:14px;color:#476478}
p{margin:10px 0 0}
.warning{background:#fff0e6;padding:12px 16px;border-left:4px solid #bd5737;color:#853b25}
a{color:#155e85;text-underline-offset:3px}
@media(max-width:650px){main,.detail{padding:14px}h1{font-size:20px}}
@media print{body{background:white}main{padding:0}nav{display:none}svg{min-width:0}
section{break-inside:avoid}table{font-size:11px}th,td{padding:6px 3px}}
"""


def _assessment_table(result):
    """Keep source numbering aligned with the command line and sources.tsv."""
    records = []
    for item in result["sources"]:
        failures = ", ".join(escape(name) for name in item["failed_tools"]) or "—"
        records.append(
            f'<tr><th scope="row">{item["source"]}</th><td>{escape(item["status"])}</td>'
            f"<td>{item['complete_rows']:,} / {item['rows']:,}</td>"
            f"<td>{item['predicted']:,} / {item['possible']:,}</td>"
            f"<td>{item['measurements']:,}</td><td>{failures}</td></tr>"
        )
    return f"""<section class="detail"><h2 id="sources">Verified assessments</h2>
<p>ProtTimbre {escape(result["version"])} · Sources appear in input order.
Download sources.tsv for the checksums of the original tables.</p>
<table aria-labelledby="sources"><thead><tr><th scope="col">Source</th>
<th scope="col">Status</th><th scope="col">Complete rows</th><th scope="col">Predictions</th>
<th scope="col">Measurements</th><th scope="col">Failed tools</th></tr></thead>
<tbody>{"".join(records)}</tbody></table></section>"""


def coverage_html(result, rows, svg):
    """Embed the graphic so the HTML remains readable when copied on its own."""
    headings = ("predicted", "measurements", *PALETTE)
    cells = "".join(f'<th scope="col">{name.title()}</th>' for name in headings)
    records = []
    for row in rows:
        numbers = "".join(f"<td>{row[name]:,}</td>" for name in headings)
        records.append(f'<tr><th scope="row">{LABELS[row["property"]]}</th>{numbers}</tr>')
    if "sources" in result:
        note = ""
        assessments = "\n" + _assessment_table(result)
        download = '<a href="sources.tsv" download>Sources (TSV)</a>\n'
        subject = "One or more assessments"
    else:
        files = ", ".join(escape(item) for item in result["verified_files"])
        note = f"<p>The saved manifest matches these files — {files}.</p>"
        assessments = ""
        download = ""
        subject = "The original assessment"
    failed = ", ".join(escape(item) for item in result["failed_tools"])
    warning = f'<p class="warning">{subject} recorded failures for {failed}.</p>' if failed else ""
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>ProtTimbre · Verification report</title><style>{STYLE}</style></head>
<body><main>
<header><h1>ProtTimbre verification report</h1><span class="verified">Files verified</span></header>
{warning}
<section aria-label="Property coverage">{svg}</section>
<section class="detail"><h2 id="counts">Counts by property</h2>
<table aria-labelledby="counts"><thead><tr><th scope="col">Property</th>{cells}</tr></thead>
<tbody>{"".join(records)}</tbody></table>
<p>Other includes skipped records. The JSON summary lists the original status names.</p>
{note}</section>{assessments}
<footer><strong>Report files</strong><nav aria-label="Downloads">
<a href="coverage.svg" download>Figure (SVG)</a><a href="coverage.tsv" download>Table (TSV)</a>
{download}<a href="summary.json" download>Summary (JSON)</a><a href="SHA256SUMS" download>Checksums</a>
</nav></footer></main></body></html>
"""
