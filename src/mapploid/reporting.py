"""Offline, self-contained reports; no changes to ploidy decisions."""
from __future__ import annotations
import csv
import html
import io
import math
import re
import textwrap
from pathlib import Path
import uuid

OUTPUT_SCHEMA = 5
RESULT_FIELDS = ("sample", "predicted_ploidy", "status", "selected_sites", "delta_bic",
                 "analyzed_region_mb")
PRIMARY_WARNINGS = {
    "LOW_BOOTSTRAP_SUPPORT", "INSUFFICIENT_CHROMOSOME_EVIDENCE",
    "CHROMOSOME_HETEROGENEITY",
}
MESSAGES = {
    "LOW_SITE_COUNT": "Too few fitting SNPs. Check coverage, retained-site counts and usable reference regions.",
    "LOW_DELTA_BIC": "The best two models are insufficiently separated. Inspect the frequency distribution and regional consistency.",
    "MODEL_NOT_CONVERGED": "At least one main model did not converge. Inspect model diagnostics before interpreting the candidate.",
    "NO_COVERAGE": "No valid A/C/G/T observations in the analysis regions. Check the BAM, reference and coverage.",
    "NO_VALID_SITES": "Coverage was present, but no sites passed the filters. Inspect the actual depth and allele filters.",
    "NO_ELIGIBLE_REGIONS": "No eligible analysis regions. Check reference preparation and excluded regions.",
    "LOW_BOOTSTRAP_SUPPORT": "The global candidate was not consistently selected across block-bootstrap replicates.",
    "INSUFFICIENT_CHROMOSOME_EVIDENCE": "Fewer than three reference sequences provided informative chromosome-level fits.",
    "CHROMOSOME_HETEROGENEITY": "Fewer than 70% of informative reference sequences supported the global candidate.",
    "TOO_FEW_BLOCKS": "Fewer than five occupied genomic blocks are available for resampling.",
    "RHO_AT_BOUNDARY": "The fitted dispersion parameter is close to an allowed boundary.",
    "A_AT_BOUNDARY": "The tetraploid outer-peak weight is close to its lower bound.",
    "A_AT_UPPER_BOUNDARY": "The tetraploid central-peak weight is close to zero.",
    "MODEL_ASSUMPTION_SENSITIVE": "Relaxing the tetraploid outer-peak constraint changes the best candidate.",
}
STYLE = """
:root{color-scheme:light;--ink:#18313d;--muted:#526873;--line:#dae3e7;--accent:#007c83}
*{box-sizing:border-box}body{margin:0;background:#f4f7f8;color:var(--ink);font:15px/1.6 system-ui,sans-serif}
main{max-width:1160px;margin:32px auto;padding:0 24px 40px}header{margin:24px 0}
h1{font-size:30px;margin:4px 0}h2{font-size:20px;margin:0 0 14px}h3{font-size:16px}
.eyebrow,.muted{color:var(--muted)}.eyebrow{letter-spacing:.08em;font-size:12px}
section,.hero{background:white;border:1px solid var(--line);border-radius:12px;padding:22px;margin:18px 0}
.hero{border-left:5px solid var(--accent)}.result{font-size:34px;font-weight:700}
.metrics{display:flex;flex-wrap:wrap;gap:14px 32px}.metric strong{display:block;font-size:21px}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
th,td{padding:11px 12px;text-align:left;border-bottom:1px solid var(--line);vertical-align:top}
th{background:#f2f6f7;font-size:13px}td{overflow-wrap:anywhere}
.scroll{overflow-x:auto}code{font-size:12px;overflow-wrap:anywhere}
.PASS,.CALLED{color:#00664b}.FAIL,.FAILED{color:#b13e12}.WARNING,.UNCERTAIN{color:#916400}
.badge{font-weight:700}details{margin:12px 0}summary{cursor:pointer;font-weight:600}
svg{width:100%;height:auto}a{color:#006e8c}input,select{font:inherit;padding:8px;border:1px solid #aabcc5;border-radius:5px}
.filters{display:flex;gap:12px;flex-wrap:wrap;margin:12px 0}.notice{background:#fff7e5;padding:12px 16px;border-radius:6px}
footer{font-size:12px;color:var(--muted)}@media(max-width:650px){main{padding:0 12px}.hero,section{padding:15px}h1{font-size:24px}}
"""
def esc(value):
    return html.escape(str(value), quote=True)

def finite(value):
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False

def num(value, digits=2):
    if not finite(value):
        return "Not calculated"
    if isinstance(value, int):
        return f"{value:,}"
    return f"{float(value):,.{digits}f}"

def flags(value):
    return [v for v in str(value or "").split(";") if v not in ("", "NONE", "NA")]

def clean_json(value):
    if isinstance(value, dict):
        return {str(k): clean_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean_json(v) for v in value]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value

def atomic_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(path)

def page(title, body):
    return ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>{esc(title)}</title><style>{STYLE}</style></head><body><main>'
            + body + '</main></body></html>')

def table(headers, rows):
    return '<div class="scroll"><table><thead><tr>' + ''.join(f'<th>{esc(x)}</th>' for x in headers) +            '</tr></thead><tbody>' + ''.join('<tr>' + ''.join(f'<td>{esc(v)}</td>' for v in r) + '</tr>' for r in rows) + '</tbody></table></div>'

def diagnostics(stage, settings):
    e = stage.get("evidence", {})
    fits = stage.get("model", {}).get("fits", {})
    computed = all(str(p) in fits for p in (2, 3, 4))
    sites = e.get("selected_sites", 0)
    delta = e.get("delta_bic")
    minimum = settings.get("min_sites", 25000)
    separation = settings.get("delta_bic", 10)
    convergence = [f"{p}x: {'yes' if fits[str(p)].get('converged') else 'no'}" for p in (2, 3, 4)] if computed else []
    gates = [
        ["Fitting SNPs", num(sites), f"At least {minimum:,}", "PASS" if sites >= minimum else "FAIL"],
        ["BIC separation", num(delta), f"At least {separation:g}",
         ("PASS" if float(delta) >= separation else "FAIL") if finite(delta) else "NOT_CALCULATED"],
        ["Main-model convergence", "; ".join(convergence) or "Not calculated", "All three models",
         ("PASS" if all(fits[str(p)].get("converged") for p in (2, 3, 4)) else "FAIL") if computed else "NOT_CALCULATED"],
    ]
    planned = e.get("bootstrap_planned")
    support = e.get("bootstrap_support")
    boot = f"{float(support):.1%}" if planned and finite(support) else "Not calculated"
    boot_context = f"Agreement at least {settings.get('bootstrap_support', 0.85):.0%}; all planned replicates"
    chromosomes = e.get("informative_chromosomes", 0)
    agreement = e.get("chromosome_agreement")
    chrom = f"{float(agreement):.1%}" if chromosomes and finite(agreement) else "Not assessable"
    w = set(flags(e.get("warnings")))
    rows = [
        ["Bootstrap stability", boot, boot_context, "WARNING" if "LOW_BOOTSTRAP_SUPPORT" in w else ("CONSISTENT" if planned and finite(support) else "NOT_CALCULATED")],
        ["Chromosome consistency", f"{chromosomes} informative; {chrom}", "At least 3 informative; agreement at least 70%",
         "WARNING" if w & {"INSUFFICIENT_CHROMOSOME_EVIDENCE", "CHROMOSOME_HETEROGENEITY"} else ("CONSISTENT" if computed and chromosomes and finite(agreement) else "NOT_ASSESSABLE")],
    ]
    return gates, rows

def evidence_figure(stage, export_dir=None, sample=None):
    """Three model-fit panels, identical in standalone exports and offline HTML."""
    model = stage.get("model", {})
    profile = model.get("frequency_profile", {})
    if not profile.get("edges") or not profile.get("fitted_models"):
        return "", []
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator
    import numpy as np

    edges = np.asarray(profile['edges'], dtype=float)
    observed = np.asarray(profile['observed'], dtype=float) * 100
    curves = {k: np.asarray(v, dtype=float) * 100 for k, v in profile['fitted_models'].items()}
    bics = {k: float(v["bic"]) for k, v in model.get("fits", {}).items() if finite(v.get("bic"))}
    best = min(bics, key=bics.get) if bics else None
    colors = {'2': '#587F9B', '3': '#C38E61', '4': '#6D9279'}
    font = font_manager.FontProperties(fname=font_manager.findfont(
        font_manager.FontProperties(family=['Arial', 'Liberation Sans', 'DejaVu Sans']))).get_name()
    settings = {'font.family': font, 'font.size': 9, 'axes.labelsize': 10,
                'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
                'axes.linewidth': .65, 'xtick.major.width': .65, 'ytick.major.width': .65,
                'xtick.major.size': 3, 'ytick.major.size': 3,
                'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'svg.hashsalt': 'MapPloid',
                'figure.facecolor': 'white', 'axes.facecolor': 'white'}
    with mpl.rc_context(settings):
        fig = Figure(figsize=(150 / 25.4, 185 / 25.4), layout='constrained')
        FigureCanvasAgg(fig)
        fig.get_layout_engine().set(h_pad=.10, w_pad=.06, hspace=.06)
        axes = fig.subplots(3, 1, sharex=True, sharey=True)
        fig.suptitle(sample or 'Observed and model-fitted distributions', fontsize=11, fontweight='bold')
        peak = max(observed.max(), *[v.max() for v in curves.values()])
        for i, (ax, key) in enumerate(zip(axes, ('2', '3', '4'))):
            ax.set_axisbelow(True)
            ax.grid(True, linestyle=':', linewidth=.5, color='#CDCDCD')
            ax.stairs(observed, edges, fill=True, facecolor='#D5D5D5', edgecolor='#ADADAD', linewidth=.4)
            if key in curves:
                ax.stairs(curves[key], edges, color=colors[key], linewidth=1.35)
            ax.set_xlim(edges[0], edges[-1])
            ax.set_ylim(0, max(peak * 1.20, 1))
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
            ax.set_title('abc'[i], loc='left', fontsize=12, fontweight='bold', pad=8)
            ax.text(.055, 1.035, f'{key}x model', transform=ax.transAxes,
                    fontsize=10, va='bottom')
            delta = bics[key] - bics[best] if key in bics and best is not None else None
            note = f'ΔBIC = {delta:,.1f}' if delta is not None else 'ΔBIC = NA'
            if key == best:
                note += '  ·  Best fit'
            if not model.get('fits', {}).get(key, {}).get('converged'):
                note += '  ·  Not converged'
            ax.set_title(note, loc='right', fontsize=8.5, pad=8)
            ax.legend(handles=[Patch(facecolor='#D5D5D5', edgecolor='#ADADAD', linewidth=.4, label='Observed'),
                               Line2D([], [], color=colors[key], linewidth=1.35, label='Fitted model')],
                      loc='upper left', fontsize=8, frameon=True, fancybox=False,
                      facecolor='white', edgecolor='#C5C5C5', framealpha=.95,
                      borderpad=.4, labelspacing=.3, handlelength=1.7)
        ticks = [edges[0], .25, 1/3, .4, .5]
        ticks = sorted(set(x for x in ticks if edges[0] <= x <= edges[-1]))
        labels = {edges[0]: f'{edges[0]:.2f}', .25: '1/4', 1/3: '1/3', .4: '0.40', .5: '1/2'}
        axes[-1].set_xticks(ticks, [labels[x] for x in ticks])
        axes[-1].set_xlabel('Minor allele fraction')
        fig.supylabel('Sites per bin (%)', fontsize=10)
        return save_report_figure(fig, export_dir, "evidence")


def chromosome_rows(stage):
    """Natural reference-sequence ordering for tables and optional legacy plots."""
    def natural_key(row):
        return [(1, int(part)) if part.isdigit() else (0, part.casefold())
                for part in re.split(r"(\d+)", str(row.get("chrom", "")))]
    return sorted(stage.get("chromosomes", []), key=natural_key)


def matrix_labels(rows, columns=None):
    width = min(12, max(4, 60 // max(1, columns or len(rows))))
    return [textwrap.fill(str(row.get("chrom", "NA")), width=width) for row in rows]


def draw_chromosome_matrix(ax, rows, columns=None):
    """Columns are sequences; rows are models. No vote is invented for unresolved fits."""
    from matplotlib.patches import Rectangle
    colors = {"2x": "#597181", "3x": "#d79246", "4x": "#82475f"}
    columns = max(len(rows), columns or len(rows))
    ax.set_facecolor("#f8fafb")
    if len(rows) < columns:
        # Reserve the full row's scale, leaving unused columns blank.
        ax.set_facecolor("none")
        ax.axvspan(0, len(rows), facecolor="#f8fafb", zorder=0)
        ax.spines["right"].set_position(("data", len(rows)))
        for side in ("top", "bottom"):
            ax.spines[side].set_bounds(0, len(rows))
    for column, row in enumerate(rows):
        candidate, status = row.get("best_hypothesis"), row.get("status")
        if status in ("PASS", "LOW_DELTA_BIC") and candidate in colors:
            model_row = ("2x", "3x", "4x").index(candidate)
            cell = Rectangle((column + .035, model_row + .055), .93, .89,
                             facecolor=colors[candidate] if status == "PASS" else "none",
                             edgecolor=colors[candidate], linewidth=.8,
                             hatch=None if status == "PASS" else "////")
        else:
            cell = Rectangle((column, 0), 1, 3, facecolor="#e5e9ec", edgecolor="none")
            ax.text(column + .5, 1.5, "NA", ha="center", va="center", fontsize=8, color="#65747d")
        ax.add_patch(cell)
    ax.set_xlim(0, columns)
    ax.set_ylim(3, 0)
    ax.set_xticks([i + .5 for i in range(len(rows))], matrix_labels(rows, columns))
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=6, labelsize=8)
    for label in ax.get_xticklabels():
        label.set_fontfamily("DejaVu Sans Mono")
    ax.set_yticks([.5, 1.5, 2.5], ["2x", "3x", "4x"])
    ax.tick_params(axis="y", length=0, pad=8, labelsize=9)
    for label, color in zip(ax.get_yticklabels(), colors.values()):
        label.set_color(color)
    ax.vlines(range(1, len(rows)), 0, 3, color="#c5cfd5", linewidth=.65)
    ax.hlines([1, 2], 0, len(rows), color="#c5cfd5", linewidth=.65)
    for spine in ax.spines.values():
        spine.set_color("#9baab3")
        spine.set_linewidth(.75)


def chromosome_matrix_height(rows, columns=None):
    columns = columns or min(12, len(rows))
    groups = [rows[i:i + 12] for i in range(0, len(rows), 12)]
    return .8 + sum(1.0 + .12 * max(len(label.splitlines()) for label in matrix_labels(group, columns))
                    for group in groups)


def chromosome_matrix_panel(figure, rows, page_index=0, pages=1, columns=None):
    columns = columns or min(12, len(rows))
    groups = [rows[i:i + 12] for i in range(0, len(rows), 12)]
    axes = figure.subplots(len(groups), 1, squeeze=False).ravel()
    title = "Chromosome model support"
    if pages > 1:
        title += f" ({page_index + 1}/{pages})"
    figure.suptitle(title, fontsize=11, fontweight="bold")
    for ax, group in zip(axes, groups):
        draw_chromosome_matrix(ax, group, columns)
    chromosome_matrix_legend(figure)


def chromosome_matrix_legend(figure):
    from matplotlib.patches import Patch
    figure.legend(handles=[Patch(facecolor="#657b88", label="Supported"),
                           Patch(facecolor="none", edgecolor="#657b88", hatch="////", label="Low separation"),
                           Patch(facecolor="#e5e9ec", label="NA: insufficient / unresolved")],
                  loc="outside lower center", ncol=3, frameon=False, fontsize=7,
                  handlelength=1.5, columnspacing=1.3)


def chromosome_support_figures(stage, export_dir=None):
    """Optional standalone export of the same compact matrix used below the distributions."""
    rows = chromosome_rows(stage)
    if not rows:
        return [], []
    import matplotlib as mpl
    from matplotlib.figure import Figure
    images, files = [], []
    pages = (len(rows) + 23) // 24
    columns = min(12, len(rows))
    with mpl.rc_context({"font.size": 9, "svg.fonttype": "none", "svg.hashsalt": "MapPloid-chromosomes",
                         "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"}):
        for page_index in range(pages):
            subset = rows[page_index * 24:(page_index + 1) * 24]
            fig = Figure(figsize=(6.2, chromosome_matrix_height(subset, columns)), layout="constrained")
            chromosome_matrix_panel(fig, subset, page_index, pages, columns)
            image, paths = save_report_figure(fig, export_dir,
                "chromosome_support" + (f"_{page_index + 1:03d}" if pages > 1 else ""))
            images.append(image)
            files.extend(paths)
    return images, files


def save_report_figure(fig, export_dir, stem):
    svg = io.StringIO()
    fig.savefig(svg, format="svg", metadata={"Date": None})
    content = svg.getvalue()
    files = []
    if export_dir:
        destination = Path(export_dir)
        destination.mkdir(parents=True, exist_ok=True)
        for fmt in ("pdf", "png"):
            path = destination / f"{stem}.{fmt}"
            temporary = path.with_name(path.name + ".tmp")
            fig.savefig(temporary, format=fmt, dpi=600,
                        metadata={"CreationDate": None} if fmt == "pdf" else None)
            temporary.replace(path)
            files.append(path)
    return content[content.index("<svg"):], files


CHROMOSOME_FIELDS = ("sample", "chrom", "sites", "best_model", "best_hypothesis",
                     "delta_bic", "bic_2x", "bic_3x", "bic_4x", "status")


def write_chromosome_table(root, record):
    stage = record.get("stages", [])[-1] if record.get("stages") else {}
    rows = chromosome_rows(stage) if record["result"]["status"] != "FAILED" else []
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=CHROMOSOME_FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        values = {key: row.get(key, "NA") for key in CHROMOSOME_FIELDS}
        values["sample"] = record["result"]["sample"]
        writer.writerow(values)
    path = Path(root) / "chromosome_support.tsv"
    atomic_text(path, buffer.getvalue())
    return path


def write_sample_report(root, record, export_figures=True):
    root = Path(root)
    row = record["result"]
    stage = record.get("stages", [{}])[-1] if record.get("stages") else {}
    evidence = stage.get("evidence", {})
    state = row["status"]
    reasons, warnings = flags(row.get("reason")), flags(row.get("warnings"))
    settings = record.get("model_settings", {})
    gates, diagnostic_rows = diagnostics(stage, settings)
    body = f'<header><div class="eyebrow">MAPPLOID {esc(record["version"])} · SAMPLE REPORT</div></header>'
    body += '<section>' + table(
        ["Sample", "Ploidy", "Status", "Analyzed region (Mb)", "Available qualifying SNPs", "Fitting SNPs"],
        [[row["sample"], row["predicted_ploidy"], state, num(row.get("analyzed_region_mb")),
          num(evidence.get("available_sites")), num(row.get("selected_sites"))]])
    if state == "UNCERTAIN" and evidence.get("best_hypothesis"):
        body += f'<p>Best candidate: {esc(evidence["best_hypothesis"])}. No definitive ploidy call.</p>'
    if record.get("state") == "INTERRUPTED":
        body += '<p>Run interrupted. Rerun the same command to resume.</p>'
    if state in ("UNCERTAIN", "FAILED"):
        body += f'<p>{esc(record.get("error") or row.get("reason", ""))}. See <a href="run.log">run.log</a> for details.</p>'
    body += '</section>'
    if state != "FAILED":
        body += '<section><h2>Decision requirements and supporting diagnostics</h2>'
        combined = [[*gate, "Requirement"] for gate in gates]
        combined += [[*diagnostic, "Diagnostic"] for diagnostic in diagnostic_rows]
        body += table(["Item", "Observed", "Criterion or context", "Result", "Role"], combined) + '</section>'
        svg, files = evidence_figure(stage, root, sample=row["sample"])
        if svg:
            body += '<section>' + svg + '</section>'
    else:
        files = []
    technical = [code for code in reasons + warnings if code != "A_AT_UPPER_BOUNDARY"]
    body += '<section><details><summary>Detailed diagnostics</summary>'
    body += ''.join(f'<p><code>{esc(c)}</code>: {esc(MESSAGES.get(c, c))}</p>' for c in technical) or '<p>No additional displayed warnings.</p>'
    chromosomes = chromosome_rows(stage) if state != "FAILED" else []
    if chromosomes:
        body += '<h3>Reference-sequence fits</h3>' + table(["Sequence", "SNPs", "Candidate", "Delta BIC", "Status"],
            [[c.get("chrom"), c.get("sites"), c.get("best_hypothesis"), c.get("delta_bic"), c.get("status")] for c in chromosomes])
    body += '</details></section>'
    body += f'<footer>Output schema {OUTPUT_SCHEMA} · <a href="result.tsv">Result table</a> · <a href="run.log">Run log</a> · <a href="chromosome_support.tsv">Chromosome support</a>'
    if (root / "regions.bed").exists():
        body += ' · <a href="regions.bed">Analysis regions</a>'
    if files:
        body += ' · <a href="evidence.pdf">Evidence PDF</a> · <a href="evidence.png">Evidence PNG</a>'
    body += '</footer>'
    p = root / "report.html"
    atomic_text(p, page(f'MapPloid — {row["sample"]}', body))
    return [p, *files]

def write_batch_report(root, rows, total, state, version):
    from collections import Counter
    root = Path(root)
    counts = Counter(r["status"] for r in rows)
    ploidies = Counter(r["predicted_ploidy"] for r in rows if r["status"] == "CALLED")
    body = f'<header><div class="eyebrow">MAPPLOID {esc(version)} · BATCH REPORT</div><h1>Sample overview</h1></header>'
    body += f'<div class="hero"><strong>{esc(state)}</strong><p>{len(rows)} / {total} samples processed · {counts["CALLED"]} called · {counts["UNCERTAIN"]} uncertain · {counts["FAILED"]} failed</p>'
    body += '<p>Called ploidies: ' + ' · '.join(f'{p}: {ploidies[p]}' for p in ("2x", "3x", "4x")) + '</p></div>'
    body += '<section><h2>Results</h2><div class="filters"><input id="search" aria-label="Search sample" placeholder="Search sample"><select id="status" aria-label="Filter status"><option value="">All statuses</option><option>CALLED</option><option>UNCERTAIN</option><option>FAILED</option></select></div>'
    body += '<div class="scroll"><table id="samples"><thead><tr>' + ''.join(f'<th>{esc(x)}</th>' for x in ("Sample", "Ploidy", "Status", "Fitting SNPs", "Delta BIC")) + '</tr></thead><tbody>'
    for r in rows:
        name = r["sample"]
        path = root / "samples" / name / "report.html"
        label = f'<a href="samples/{esc(name)}/report.html">{esc(name)}</a>' if path.is_file() else esc(name)
        body += f'<tr data-sample="{esc(name.lower())}" data-status="{esc(r["status"])}"><td>{label}</td>'
        for x in [r["predicted_ploidy"], r["status"], num(r["selected_sites"], 0), num(r["delta_bic"])]:
            body += f'<td>{esc(x)}</td>'
        body += '</tr>'
    body += '</tbody></table></div></section><footer><a href="result.tsv">Download result table</a> · <a href="run.log">Run log</a>. Ploidy distributions are predictions, not accuracy estimates.</footer>'
    body += """<script>
const q=document.getElementById('search'),s=document.getElementById('status');
function filter(){for(const r of document.querySelectorAll('#samples tbody tr')){
r.hidden=!(r.dataset.sample.includes(q.value.toLowerCase())&&(!s.value||r.dataset.status===s.value));}}
q.addEventListener('input',filter);s.addEventListener('change',filter);
</script>"""
    atomic_text(root / "report.html", page("MapPloid — batch results", body))
