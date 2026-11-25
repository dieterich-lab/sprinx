"""plot_sprinx.py - cloverleaf plots of a Sprinx TSV, laid out by R2R

input:   a sprinzl_mapping.tsv from `sprinx --out ...`
output:  one PNG, SVG or PDF with one panel per tRNA
usage:   pixi run -e viz python scripts/plot_sprinx.py sprinzl_mapping.tsv plot.png
env:     pixi viz or conda environment (matplotlib, Sprinx, r2r)
notes:   --mark POS[=SYMBOL] rings a base and can replace its letter; a
         RECORD@ prefix limits it to headers containing RECORD. --compare plots
         RNAfold-patched records three times. --model-names TSV (columns model,
         name) labels covariance models that the script has no name for
"""
import argparse
import math
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from itertools import pairwise
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import pandas as pd
from Bio.Data.IUPACData import protein_letters_1to3 as AA

from sprinx.common import header_to_aa, header_to_anticodon, header_to_taxon

ARM = {"D": -90, "C": 0, "V": 45, "T": 90}  # junction angle of each arm, degrees from the anticodon arm
PALETTE = ["#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#D55E00"]
INK, GREY, PINK, RED = "#222222", "#8a8a8a", "#f8d3cc", "#c0392b"
SHOWN = {"10", "20", "30", "40", "50", "60", "70", "34", "36"}
CALLS = {"CANONICAL": "all arms present", "UPSTREAM": "D-arm missing",
         "T_OR_VAR": "T-arm missing", "BOTH": "D- and T-arm missing"}
DOMAIN = {"euk": "Eukaryotic", "arch": "Archaeal", "bact": "Bacterial"}
GONE = {"d": "D-arm", "t": "T-arm", "d_and_t": "D- and T-arm"}
MODELS = [  # covariance model name -> display name
    (r"Metazoa_(\w)(\d?)", lambda m: f"Metazoan mitochondrial {AA.get(m[1], m[1])}{m[2]} model"),
    (r"armless_trn(\w)(\d?)_wo_(d|t|d_and_t)",
     lambda m: f"Armless {AA.get(m[1], m[1])}{m[2]} model, no {GONE[m[3]]}"),
    (r"TRNAinf-(euk|arch|bact)", lambda m: f"{DOMAIN[m[1]]} tRNAscan-SE model"),
    (r"(euk|arch|bact)-(\w+)", lambda m: f"{DOMAIN[m[1]]} {m[2]} model (tRNAscan-SE)"),
]
COLUMNS = {"seq_id", "seq_index", "nucleotide", "structure", "region", "sprinzl_position",
           "arm_loss_call", "cm_used", "cm_only_structure", "rnafold_only_structure"}
WEIGHTS = ["3", "0.97", "0.9", "0.75", "4", "0.97", "0.9", "0.75", "0.5", "0.1"]  # R2R consensus weights


def model_name(cm, names, unknown):
    """Display name of a covariance model. Returns the name written in the TSV
    and adds it to unknown when neither names nor MODELS has a rule for it."""
    key = cm.removesuffix(".cm")
    if key in names:
        return names[key]
    for pattern, fmt in MODELS:
        if m := re.fullmatch(pattern, key):
            return fmt(m)
    unknown.add(cm)
    return key


def heading(header, cm):
    """(tRNA name, organism) of a record. A record is mitochondrial when its
    model is not one of the cytosolic per-isotype models."""
    aa, ac = header_to_aa(header), header_to_anticodon(header)
    m = re.match(r"(.+?)_(?:mt-)?tRNA-", header)
    taxon = header_to_taxon(header) or (m[1] if m else "")
    name = f"{aa}-{ac}" if aa and ac else header.split()[0]
    mito = "" if re.match(r"(euk|arch|bact)-", cm) else " (mito)"
    return name + mito, " ".join(taxon.replace("_", " ").split()[:2])


def pairs(ss):
    """Base pairs (5' index, 3' index) of a dot-bracket string."""
    stack, out = [], []
    for i, c in enumerate(ss):
        if c == "(":
            stack.append(i)
        elif c == ")" and stack:
            out.append((stack.pop(), i))
    return out


def spacing(xy):
    return statistics.median(math.dist(p, q) for p, q in pairwise(xy))


def crowding(xy):
    """Count of non-adjacent base pairs closer than 0.75 spacings."""
    u = spacing(xy)
    return sum(math.dist(p, q) < 0.75 * u for i, p in enumerate(xy) for q in xy[i + 2:])


def trim(p, q, gap):
    """Segment from p to q, shortened by gap at both ends."""
    k = gap / (math.dist(p, q) or 1)
    return ([p[0] + (q[0] - p[0]) * k, q[0] + (p[0] - q[0]) * k],
            [p[1] + (q[1] - p[1]) * k, q[1] + (p[1] - q[1]) * k])


def run_r2r(r2r, work, seq, ss, extra):
    """Base positions from one R2R run, or None when R2R fails or reorders the bases."""
    Path(work, "a.sto").write_text("\n".join([
        "# STOCKHOLM 1.0", f"s {seq}", "#=GC SS_cons " + ss.replace("(", "<").replace(")", ">"),
        "#=GF R2R set_dir pos0 270",
        "#=GF R2R SetDrawingParam internucleotideLen 0.3in pairLinkDist 0.4in", *extra, "//"]) + "\n")
    try:
        for args in (["--GSC-weighted-consensus", "a.sto", "b.sto", *WEIGHTS],
                     ["--disable-usage-warning", "b.sto", "b.svg"]):
            subprocess.run([r2r, *args], cwd=work, check=True, capture_output=True)
    except subprocess.CalledProcessError:
        return None
    text = re.findall(r'<text x="([-\d.]+)" y="([-\d.]+)"[^>]*>\s*<tspan[^>]*>([^<]*)',
                      Path(work, "b.svg").read_text())[1:len(seq) + 1]
    # x, y are the glyph baseline; y is kept pointing up, which turns R2R's
    # upside-down cloverleaf into the usual orientation
    return [(float(x) + 2.8, float(y) - 2.6) for x, y, _ in text] if "".join(t[2] for t in text) == seq else None


def layout(seq, ss, reg, r2r, work):
    """(x, y) of every base with the acceptor on top, or None if R2R fails. Each
    arm is turned to its angle in ARM; R2R's default junction layout is used
    when that overlaps bases or fails."""
    inner = dict(pairs(ss))
    acc = max(i for i in inner if reg[i] == "acceptor_5")
    stems, k = [], acc + 1
    while k < inner[acc]:
        if k in inner:
            stems.append(k)
            k = inner[k]
        k += 1
    label = "#=GC R2R_LABEL " + "".join("M" if i == acc else "." for i in range(len(seq)))
    compass = "#=GF R2R multistem_junction_circular M " + " ".join(
        f"s{n} {ARM.get(reg[i][0], 0)} m" for n, i in enumerate(stems))
    best = None
    for extra in ([[label, compass]] if len(stems) > 1 else []) + [[]]:
        xy = run_r2r(r2r, work, seq, ss, extra)
        if xy and (best is None or crowding(xy) < crowding(best)):
            best = xy
        if best and not crowding(best):
            break
    return best


def points_per_unit(ax):
    ax.apply_aspect()
    x0, x1 = ax.get_xlim()
    return ax.get_window_extent().width * 72 / ax.figure.dpi / (x1 - x0)


def draw_structure(ax, rec, xy, mine, style):
    """Backbone, base pairs and bases, with marked bases ringed or replaced by a symbol."""
    seq, lab, u = rec["seq"], rec["lab"], spacing(xy)
    r, circles = 0.4 * u, style == "circles"
    for p, q in pairwise(xy):
        ax.plot(*trim(p, q, r), color="#9a9a9a", lw=1.3, zorder=1)
    for i, j in pairs(rec["ss"]):
        if {seq[i], seq[j]} == {"G", "U"}:
            ax.plot(*[(xy[i][k] + xy[j][k]) / 2 for k in (0, 1)], "o", color="#666", ms=2.4)
        else:
            ax.plot(*trim(xy[i], xy[j], r), color="#555", lw=1.1, zorder=1)
    for i, (x, y) in enumerate(xy):
        sym, col = mine.get(lab[i], (None, None))
        anti = lab[i] in ("34", "35", "36")
        if circles or col:
            ax.add_patch(plt.Circle((x, y), r, ec=col or GREY, lw=1.8 if col else 0.8, zorder=2,
                                    fc=PINK if anti and circles else "white"))
        ax.text(x, y, sym or seq[i], ha="center", va="center_baseline", zorder=3,
                fontsize=0.4 * u * points_per_unit(ax), color=col or (RED if anti and not circles else INK),
                fontweight="bold" if col or (anti and not circles) else "normal")


def draw_labels(ax, rec, xy, mine):
    """Sprinzl labels beside their bases on short leaders, the 5' and 3' ends, kept clear of bases and each other."""
    lab, u = rec["lab"], spacing(xy)
    r, pt = 0.4 * u, points_per_unit(ax)
    mate = {**dict(pairs(rec["ss"])), **{j: i for i, j in pairs(rec["ss"])}}
    placed = []
    for i, (x, y) in enumerate(xy):
        if not (lab[i] in SHOWN or lab[i] in mine or re.fullmatch(r"\d+[a-zA-Z]+", lab[i])):
            continue
        near = xy[max(0, i - 3):i + 4]
        dx, dy = (x - xy[mate[i]][0], y - xy[mate[i]][1]) if i in mate else (
            x - sum(p[0] for p in near) / len(near), y - sum(p[1] for p in near) / len(near))
        a0, n = math.atan2(dy, dx), len(lab[i])
        spots = ((x + d * u * math.cos(a0 + t), y + d * u * math.sin(a0 + t)) for d in (1.05, 1.3, 1.6, 2)
                 for t in (0, .35, -.35, .7, -.7, 1.1, -1.1, 1.5, -1.5))
        spot = next((s for s in spots
                     if all(math.dist(s, p) > (0.62 + 0.13 * n) * u for p in xy[:i] + xy[i + 1:])
                     and all(math.dist(s, p) > (0.75 + 0.1 * n) * u for p in placed)),
                    (x + 1.05 * u * math.cos(a0), y + 1.05 * u * math.sin(a0)))
        placed.append(spot)
        if math.dist((x, y), spot) > r + (0.28 + 0.07 * n) * u:
            ax.plot(*trim((x, y), spot, r), color="#aaa", lw=0.7, zorder=1)
        ax.text(*spot, lab[i], ha="center", va="center", fontsize=0.24 * u * pt + 2.5, color="#444",
                zorder=4, path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])
    for (x, y), tag, side in ((xy[0], "5'", -1), (xy[-1], "3'", 1)):
        ax.text(x + side * (r + 0.15 * u), y, tag, ha="right" if side < 0 else "left", va="center",
                fontsize=0.36 * u * pt, fontweight="bold", color=INK)


def draw_header(ax, rec, names, unknown):
    """Name, organism, arm-loss call, covariance model and structure source above a panel."""
    name, organism = heading(rec["id"], rec["cm"])
    call = next((v for k, v in CALLS.items() if rec["call"].startswith(k)), "")
    grey = [t for t in (call, model_name(rec["cm"], names, unknown), rec["note"]) if t]
    top = 2 + 10.5 * len(grey)

    def put(text, off, **style):
        ax.annotate(text, (0.5, 1), xytext=(0, off), textcoords="offset points",
                    xycoords="axes fraction", ha="center", va="bottom", **style)

    put("\n".join(grey), 2, fontsize=7.5, color="#666", linespacing=1.4)
    put(organism, top + 4, fontsize=9, style="italic", color=INK)
    put(name, top + (18 if organism else 4), fontsize=11.5, fontweight="bold", color=INK)


def records(df):
    """One dict per tRNA of a Sprinx TSV. patched names the arms RNAfold changed."""
    out = []
    for sid, g in df.groupby("seq_id", sort=False):
        g = g.sort_values("seq_index")
        ss, cm_only = "".join(g.structure), "".join(g.cm_only_structure)
        arms = sorted({r[0] for r, x, y in zip(g.region, ss, cm_only) if x != y and r[1:2] == "_"})
        patched = " and ".join(f"{k}-arm" for k in arms)
        out.append({"id": sid, "seq": "".join(g.nucleotide), "ss": ss, "reg": list(g.region),
                    "lab": list(g.sprinzl_position), "call": g.arm_loss_call.iloc[0],
                    "cm": g.cm_used.iloc[0], "cm_only": cm_only, "rf_only": "".join(g.rnafold_only_structure),
                    "patched": patched, "note": f"{patched} structure from RNAfold" if patched else ""})
    return out


def load(a):
    """Records to draw and the model-name overrides, or exit with a message."""
    df = pd.read_csv(a.tsv, sep="\t", keep_default_na=False)
    if missing := sorted(COLUMNS - set(df.columns)):
        sys.exit(f"{a.tsv} is not a Sprinx TSV, missing: {', '.join(missing)}. Write one with `sprinx --out ...`.")
    names = {}
    if a.model_names:
        try:
            lines = Path(a.model_names).read_text().splitlines()
        except OSError as e:
            sys.exit(f"cannot read {a.model_names}: {e.strerror}")
        names = {k.removesuffix(".cm"): v for k, _, v in (ln.partition("\t") for ln in lines) if v and k != "model"}
    recs = records(df)
    if a.compare:
        recs = [v for r in recs if r["patched"] for v in (
            {**r, "note": f"final: {r['patched']} from RNAfold"},
            {**r, "ss": r["cm_only"], "note": "model alignment alone, before the patch"},
            {**r, "ss": r["rf_only"], "note": "RNAfold on the whole sequence"})]
        if not recs:
            sys.exit("no RNAfold-patched record in the TSV")
    return recs, names


def figure(recs, coords, marks, names, a):
    """One panel per record in a grid, with a legend of the marks, saved to a.out."""
    half = [max((max(p[k] for p in c) - min(p[k] for p in c)) / 2 for c in coords) + 40 for k in (0, 1)]
    ncols = min(a.ncols, len(recs))
    nrows = math.ceil(len(recs) / ncols)
    panel_h = 4 * half[1] / half[0]  # inches; 1.1 in of header above each row, 0.6 in of legend below
    fig_h = nrows * (panel_h + 1.1) + 0.6
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.01, right=0.99, top=1 - 1.1 / fig_h, bottom=0.6 / fig_h,
                        wspace=0.02, hspace=1.1 / panel_h)
    unknown = set()
    for ax in axes.flat:
        ax.axis("off")
    for ax, rec, xy in zip(axes.flat, recs, coords):
        cx, cy = [(min(p[k] for p in xy) + max(p[k] for p in xy)) / 2 for k in (0, 1)]
        ax.set(xlim=(cx - half[0], cx + half[0]), ylim=(cy - half[1], cy + half[1]), aspect="equal")
        mine = {pos: (sym, col) for who, pos, sym, col in marks if who in rec["id"]}
        draw_structure(ax, rec, xy, mine, a.style)
        draw_labels(ax, rec, xy, mine)
        draw_header(ax, rec, names, unknown)
    if unknown:
        print(f"no display name for covariance model(s): {', '.join(sorted(unknown))}. They are shown as "
              "written in the TSV. To name them, pass --model-names names.tsv with one line per model, "
              "the model and its name separated by a tab.", file=sys.stderr)
    red = a.style == "letters"
    handles = [plt.Line2D([], [], marker="o", ls="", mfc=RED if red else PINK, mec=RED if red else GREY,
                          ms=8, label="Anticodon")]
    handles += [plt.Line2D([], [], marker="o", ls="", mfc="white", mec=c, mew=1.8, ms=8,
                           label=f"{s or 'base'} at {p}") for _, p, s, c in marks]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=8)
    fig.savefig(a.out, dpi=150, facecolor="white")


def parse_marks(tokens):
    """[(record substring, Sprinzl label, symbol or None, colour)] from POS[=SYMBOL] arguments."""
    marks = []
    for n, tok in enumerate(tokens):
        who, _, rest = tok.rpartition("@")
        pos, _, sym = rest.partition("=")
        marks.append((who, pos, sym.replace("Y", "Ψ") or None, PALETTE[n % len(PALETTE)]))
    return marks


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tsv", help="Sprinx output TSV")
    ap.add_argument("out", help="figure file: .png, .svg or .pdf")
    ap.add_argument("--style", choices=["circles", "letters"], default="circles")
    ap.add_argument("--mark", nargs="*", default=[], metavar="POS[=SYMBOL]")
    ap.add_argument("--compare", action="store_true",
                    help="plot only RNAfold-patched records: final, model alone, RNAfold alone")
    ap.add_argument("--model-names", metavar="TSV", help="tab-separated model and display name")
    ap.add_argument("--ncols", type=int, default=4)
    ap.add_argument("--r2r", default="r2r", help="r2r executable")
    a = ap.parse_args()
    if not shutil.which(a.r2r):
        sys.exit("r2r not found. Install it with `pixi install -e viz` or `conda install -c bioconda r2r`, "
                 "or give its path with --r2r.")
    recs, names = load(a)
    with tempfile.TemporaryDirectory() as work:
        coords = [layout(r["seq"], r["ss"], r["reg"], a.r2r, work) for r in recs]
    if failed := [r["id"] for r, c in zip(recs, coords) if c is None]:
        print(f"R2R could not lay out {len(failed)} record(s), left out: {'; '.join(failed)}", file=sys.stderr)
    drawn = [(r, c) for r, c in zip(recs, coords) if c]
    if not drawn:
        sys.exit(1)
    figure(*zip(*drawn), parse_marks(a.mark), names, a)


if __name__ == "__main__":
    main()
