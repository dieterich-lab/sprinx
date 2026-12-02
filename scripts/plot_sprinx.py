"""plot_sprinx.py - cloverleaf plots of a Sprinx TSV, laid out by R2R

input:   a sprinzl_mapping.tsv written by `sprinx --out ...`
output:  one PNG, SVG or PDF with one panel per tRNA
usage:   pixi run -e viz plot sprinzl_mapping.tsv plot.png --mark 34 --mark 37
env:     pixi viz environment, or conda with r2r and matplotlib installed
notes:   --mark POS[=SYMBOL][:COLOUR] outlines a base, can replace its letter
         and takes a matplotlib colour. A RECORD@ prefix limits it to headers
         containing RECORD. --plot-rnafold-patch draws each patched record
         three times. --model-names TSV (columns model, name) names models
         without a display-name rule. The organism is the taxon field of an
         id|aa|anticodon|taxon header. --fold-intron is experimental (see -h)
"""
import argparse
import math
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from itertools import chain, pairwise
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import pandas as pd
import RNA
from Bio.Data.IUPACData import protein_letters_1to3 as AA
from matplotlib.colors import is_color_like

from sprinx.common import header_to_aa, header_to_anticodon, header_to_taxon

# junction angle of each arm, degrees from the anticodon arm
ARM_ANGLE = {"D": -90, "C": 0, "V": 45, "T": 90}
PALETTE = ["#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#D55E00"]
INK, GREY, PINK = "#222222", "#8a8a8a", "#f8d3cc"
ANTICODON = ("34", "35", "36")
SHOWN = {"10", "20", "30", "40", "50", "60", "70", "34", "36"}
CALLS = {"CANONICAL": "All arms present", "UPSTREAM": "D-arm missing",
         "T_OR_VAR": "T-arm missing", "BOTH": "D- and T-arm missing"}
DOMAIN = {"euk": "Eukaryotic", "arch": "Archaeal", "bact": "Bacterial"}
GONE = {"d": "D-arm", "t": "T-arm", "d_and_t": "D- and T-arm"}
MODELS = [  # covariance model pattern -> display name
    (r"Metazoa_(\w)(\d?)",
     lambda m: f"Metazoan mitochondrial {AA.get(m[1], m[1])}{m[2]} model"),
    (r"armless_trn(\w)(\d?)_wo_(d|t|d_and_t)",
     lambda m: f"Armless {AA.get(m[1], m[1])}{m[2]} model, no {GONE[m[3]]}"),
    (r"TRNAinf-(euk|arch|bact)", lambda m: f"{DOMAIN[m[1]]} tRNAscan-SE model"),
    (r"(euk|arch|bact)-(\w+)",
     lambda m: f"{DOMAIN[m[1]]} {m[2]} model (tRNAscan-SE)"),
]
COLUMNS = {"seq_id", "seq_index", "nucleotide", "structure", "region",
           "sprinzl_position", "arm_loss_call", "cm_used", "cm_only_structure",
           "rnafold_only_structure"}
# arguments of R2R's consensus step; R2R fails on the drawing step without it
WEIGHTS = ["3", "0.97", "0.9", "0.75", "4", "0.97", "0.9", "0.75", "0.5", "0.1"]
GLYPH = re.compile(r'<text x="([-\d.]+)" y="([-\d.]+)"[^>]*>\s*<tspan[^>]*>([^<]*)')
PANEL_IN, HEADER_IN, LEGEND_IN = 4, 1.1, 0.6  # inches
# overlap limits in spacings: circles of radius 0.4 touch at 0.8. Relaxation
# keeps unpaired bases CLEARANCE beyond them
OVERLAP = {"base": 0.75, "line": 0.45}
CLEARANCE = 0.1
MARGIN = 40  # R2R units around the bases, for Sprinzl labels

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
    """(tRNA name, organism) of a record. The name carries the gene numbers of
    a GtRNAdb-style tRNA-AA-ANT-n-m header, so isodecoders stay apart. A record
    is mitochondrial when its model is not a cytosolic per-isotype model."""
    aa, ac = header_to_aa(header), header_to_anticodon(header)
    m = re.match(r"(.+?)_(?:mt-)?tRNA-", header)
    taxon = header_to_taxon(header) or (m[1] if m else "")
    gene = re.search(r"tRNA-\w+-[ACGTU]{3}((?:-\d+)+)", header)
    name = f"{aa}-{ac}{gene[1] if gene else ''}" if aa and ac else header.split()[0]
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
    """Median distance between consecutive bases."""
    return statistics.median(math.dist(p, q) for p, q in pairwise(xy))


def segment_gap(point, a, b):
    """(distance, nearest point) from point to the segment a-b."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    t = ((point[0] - a[0]) * dx + (point[1] - a[1]) * dy) / (dx * dx + dy * dy or 1)
    t = max(0.0, min(1.0, t))
    near = (a[0] + t * dx, a[1] + t * dy)
    return math.dist(point, near), near


def neighbours(xy, k, ss):
    """(kind, gap, nearest point) of base k against each base and each line.
    Bases within one position of k are skipped, and so are the lines that end
    at k. The lines are the backbone and the pairs of ss."""
    for j, other in enumerate(xy):
        if abs(j - k) > 1:
            yield "base", math.dist(xy[k], other), other
    for a, b in [(i, i + 1) for i in range(len(xy) - 1)] + pairs(ss):
        if k not in (a, b):
            gap, near = segment_gap(xy[k], xy[a], xy[b])
            yield "line", gap, near


def crowding(xy, ss):
    """Number of overlaps. A base overlaps a base or a line closer than its
    OVERLAP limit, and two overlapping bases count once from each side."""
    u = spacing(xy)
    return sum(gap < OVERLAP[kind] * u for k in range(len(xy))
               for kind, gap, _ in neighbours(xy, k, ss))


def relax(xy, ss, rounds=200):
    """Positions with the unpaired bases of ss pushed CLEARANCE beyond their
    overlap limits. Paired bases stay where R2R put them. The stems keep
    their shape."""
    u = spacing(xy)
    fixed = {i for pair in pairs(ss) for i in pair}
    xy = [list(point) for point in xy]
    for _ in range(rounds):
        moves = {}
        for k in (k for k in range(len(xy)) if k not in fixed):
            dx = dy = 0.0
            for kind, gap, (px, py) in neighbours(xy, k, ss):
                limit = (OVERLAP[kind] + CLEARANCE) * u
                if gap < limit:
                    push = (limit - gap) / (gap or 1e-6)
                    dx += (xy[k][0] - px) * push
                    dy += (xy[k][1] - py) * push
            moves[k] = (dx, dy)
        for k, (dx, dy) in moves.items():
            xy[k][0] += 0.3 * dx  # damped: the pushes settle
            xy[k][1] += 0.3 * dy
    return [tuple(point) for point in xy]


def place_free_ends(xy, ss, minimum=4):
    """Positions with each free end of at least minimum bases, before the
    first paired base or after the last, laid on a ray from it that points
    away from the centre of the paired span."""
    paired = [i for pair in pairs(ss) for i in pair]
    if not paired:
        return xy
    first, last = min(paired), max(paired)
    span = xy[first:last + 1]
    cx = sum(x for x, _ in span) / len(span)
    cy = sum(y for _, y in span) / len(span)
    u, out = spacing(xy), list(xy)
    for anchor, run in ((first, range(first - 1, -1, -1)),
                        (last, range(last + 1, len(xy)))):
        ax, ay = xy[anchor]
        length = math.hypot(ax - cx, ay - cy) or 1
        for step, k in enumerate(run if len(run) >= minimum else (), 1):
            out[k] = (ax + (ax - cx) * step * u / length,
                      ay + (ay - cy) * step * u / length)
    return out


def trim(p, q, gap):
    """Segment from p to q, shortened by gap at both ends."""
    k = gap / (math.dist(p, q) or 1)
    return ([p[0] + (q[0] - p[0]) * k, q[0] + (p[0] - q[0]) * k],
            [p[1] + (q[1] - p[1]) * k, q[1] + (p[1] - q[1]) * k])


def run_r2r(work, seq, ss, extra):
    """Base positions from one R2R run in the directory work, or None when R2R
    fails or returns bases that differ from seq. extra holds R2R commands."""
    Path(work, "a.sto").write_text("\n".join([
        "# STOCKHOLM 1.0", f"s {seq}",
        "#=GC SS_cons " + ss.replace("(", "<").replace(")", ">"),
        "#=GF R2R set_dir pos0 270",
        "#=GF R2R SetDrawingParam internucleotideLen 0.3in pairLinkDist 0.4in",
        *extra, "//"]) + "\n")
    steps = (["--GSC-weighted-consensus", "a.sto", "b.sto", *WEIGHTS],
             ["--disable-usage-warning", "b.sto", "b.svg"])
    try:
        for args in steps:
            subprocess.run(["r2r", *args], cwd=work, check=True, capture_output=True)
    except subprocess.CalledProcessError:
        return None
    # the first text element is not a base; the sequence check below rejects
    # a slice that is off
    glyphs = GLYPH.findall(Path(work, "b.svg").read_text())[1:len(seq) + 1]
    if "".join(g[2] for g in glyphs) != seq:
        return None
    # x, y are the glyph baseline; the offsets move to its centre. y stays
    # pointing up, which turns R2R's upside-down cloverleaf around
    return [(float(x) + 2.8, float(y) - 2.6) for x, y, _ in glyphs]


def stems_inside(inner, acc):
    """5' index of every stem between the acceptor stem at acc and its mate."""
    stems, k = [], acc + 1
    while k < inner[acc]:
        if k in inner:
            stems.append(k)
            k = inner[k]
        k += 1
    return stems


def layout(seq, ss, reg, work):
    """(x, y) of every base with the acceptor on top, or None if R2R fails or
    the record lacks an acceptor stem. Each arm is turned to its angle in
    ARM_ANGLE; R2R's default junction layout is used when that overlaps bases
    or fails. A layout that still overlaps is relaxed, then its free 3' end is
    placed on a ray, and the least crowded of the three is kept."""
    inner = dict(pairs(ss))
    acc = max((i for i in inner if reg[i] == "acceptor_5"), default=None)
    if acc is None:
        return None
    stems = stems_inside(inner, acc)
    marker = "".join("M" if i == acc else "." for i in range(len(seq)))
    label = "#=GC R2R_LABEL " + marker
    angles = " ".join(f"s{n} {ARM_ANGLE.get(reg[i][0], 0)} m"
                      for n, i in enumerate(stems))
    compass = f"#=GF R2R multistem_junction_circular M {angles}"
    attempts = [[label, compass]] if len(stems) > 1 else []
    best, best_crowd = None, 0
    for extra in [*attempts, []]:
        xy = run_r2r(work, seq, ss, extra)
        if xy is None:
            continue
        crowd = crowding(xy, ss)
        if best is None or crowd < best_crowd:
            best, best_crowd = xy, crowd
        if not best_crowd:
            break
    if best and best_crowd:
        candidates = [best, relax(best, ss)]
        candidates.append(place_free_ends(candidates[1], ss))
        best = min(candidates, key=lambda xy: crowding(xy, ss))
    return best


def points_per_unit(ax):
    """Font points per data unit along x, after the aspect ratio is applied."""
    ax.apply_aspect()
    x0, x1 = ax.get_xlim()
    return ax.get_window_extent().width * 72 / ax.figure.dpi / (x1 - x0)


def draw_structure(ax, rec, xy, marks_here):
    """Backbone, base pairs and one circle per base. A marked base has an
    outline in its colour and can show a symbol in place of the letter."""
    seq, lab, u = rec["seq"], rec["lab"], spacing(xy)
    r = 0.4 * u
    size = r * points_per_unit(ax)
    for p, q in pairwise(xy):
        ax.plot(*trim(p, q, r), color="#9a9a9a", lw=1.3, zorder=1)
    for i, j in pairs(rec["ss"]):
        if {seq[i], seq[j]} == {"G", "U"}:  # a wobble pair is drawn as a dot
            mid = [(xy[i][k] + xy[j][k]) / 2 for k in (0, 1)]
            ax.plot(*mid, "o", color="#666", ms=2.4)
        else:
            ax.plot(*trim(xy[i], xy[j], r), color="#555", lw=1.1, zorder=1)
    for i, (x, y) in enumerate(xy):
        symbol, colour = marks_here.get(lab[i], (None, None))
        fill = PINK if lab[i] in ANTICODON else "white"
        ax.add_patch(plt.Circle((x, y), r, fc=fill, ec=colour or GREY,
                                lw=1.8 if colour else 0.8, zorder=2))
        ax.text(x, y, symbol or seq[i], ha="center", va="center_baseline",
                zorder=3, fontsize=size, color=colour or INK,
                fontweight="bold" if colour else "normal")


def away_from(xy, i, mate):
    """Anchor for placing the label of base i on the opposite side. The anchor
    is the partner if base i is paired, else the centre of its six nearest
    neighbours along the chain."""
    if i in mate:
        return xy[mate[i]]
    near = xy[max(0, i - 3):i + 4]
    return (sum(p[0] for p in near) / len(near),
            sum(p[1] for p in near) / len(near))


def label_spot(xy, i, ref, placed, n):
    """Position for an n-character label of base i, pointing away from ref.
    Returns the first candidate clear of all bases and of the spots in
    placed, else the one straight out."""
    u = spacing(xy)
    x, y = xy[i]
    angle = math.atan2(y - ref[1], x - ref[0])
    others = xy[:i] + xy[i + 1:]
    # a wider label needs more clearance, in spacings
    from_bases, from_labels = 0.62 + 0.13 * n, 0.75 + 0.1 * n
    first = None
    for dist in (1.05, 1.3, 1.6, 2):
        for turn in (0, .35, -.35, .7, -.7, 1.1, -1.1, 1.5, -1.5):
            spot = (x + dist * u * math.cos(angle + turn),
                    y + dist * u * math.sin(angle + turn))
            first = first or spot
            if (all(math.dist(spot, p) > from_bases * u for p in others)
                    and all(math.dist(spot, p) > from_labels * u for p in placed)):
                return spot
    return first


def draw_labels(ax, rec, xy, marks_here):
    """Label bases with their Sprinzl position, on short leaders. Labelled are
    every tenth position, 34, 36, insertions and marked bases. The 5' and 3'
    ends get a tag."""
    lab, u = rec["lab"], spacing(xy)
    r, pt = 0.4 * u, points_per_unit(ax)
    found = pairs(rec["ss"])
    mate = {**dict(found), **{j: i for i, j in found}}
    placed = []
    for i, (x, y) in enumerate(xy):
        n = len(lab[i])
        if not (lab[i] in SHOWN or lab[i] in marks_here
                or re.fullmatch(r"\d+[a-zA-Z]+", lab[i])):
            continue
        spot = label_spot(xy, i, away_from(xy, i, mate), placed, n)
        placed.append(spot)
        if math.dist((x, y), spot) > r + (0.28 + 0.07 * n) * u:  # not adjacent
            ax.plot(*trim((x, y), spot, r), color="#aaa", lw=0.7, zorder=1)
        ax.text(*spot, lab[i], ha="center", va="center", zorder=4, color="#444",
                fontsize=0.24 * u * pt + 2.5,
                path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])
    for (x, y), tag, side in ((xy[0], "5'", -1), (xy[-1], "3'", 1)):
        ax.text(x + side * (r + 0.15 * u), y, tag, va="center", color=INK,
                ha="right" if side < 0 else "left", fontweight="bold",
                fontsize=0.36 * u * pt)


def draw_header(ax, rec, names, unknown):
    """Name, organism, arm-loss call, covariance model and structure source
    above a panel."""
    name, organism = heading(rec["id"], rec["cm"])
    call = next((v for k, v in CALLS.items() if rec["call"].startswith(k)), "")
    grey = [t for t in (call, model_name(rec["cm"], names, unknown), rec["note"]) if t]
    top = 2 + 10.5 * len(grey)  # points; 10.5 per line of grey text

    def put(text, offset, **style):
        ax.annotate(text, (0.5, 1), xytext=(0, offset), textcoords="offset points",
                    xycoords="axes fraction", ha="center", va="bottom", **style)

    put("\n".join(grey), 2, fontsize=7.5, color="#666", linespacing=1.4)
    put(organism, top + 4, fontsize=9, style="italic", color=INK)
    put(name, top + (18 if organism else 4), fontsize=11.5, fontweight="bold",
        color=INK)


def records(df):
    """One dict per tRNA of a Sprinx TSV. patched names the arms that
    RNAfold changed. note is the text for the panel header."""
    out = []
    for sid, g in df.groupby("seq_id", sort=False):
        g = g.sort_values("seq_index", key=lambda s: s.astype(int))
        ss, cm_only = "".join(g.structure), "".join(g.cm_only_structure)
        arms = sorted({r[0] for r, a, b in zip(g.region, ss, cm_only)
                       if a != b and r[1:2] == "_"})
        patched = " and ".join(f"{k}-arm" for k in arms)
        out.append({
            "id": sid, "seq": "".join(g.nucleotide), "ss": ss,
            "reg": list(g.region), "lab": list(g.sprinzl_position),
            "call": g.arm_loss_call.iloc[0], "cm": g.cm_used.iloc[0],
            "cm_only": cm_only, "rf_only": "".join(g.rnafold_only_structure),
            "patched": patched,
            "note": f"Covariance model + {patched} from RNAfold" if patched else ""})
    return out


def fold_intron(rec):
    """rec with its anticodon arm, 27 to 43, refolded by RNAfold with the
    stem and the pair of 32 with intron position -3 held. Returns rec as
    given when fewer than 3 bases are intron."""
    intron = [i for i, r in enumerate(rec["reg"]) if r == "intron"]
    if len(intron) < 3:
        return rec
    a, b = rec["lab"].index("27"), rec["lab"].index("43") + 1
    con = [c if c in "()" else "." for c in rec["ss"][a:b]]
    con[rec["lab"].index("32") - a], con[intron[-3] - a] = "(", ")"
    fc = RNA.fold_compound(rec["seq"][a:b])
    fc.hc_add_from_db("".join(con), RNA.CONSTRAINT_DB_DEFAULT | RNA.CONSTRAINT_DB_ENFORCE_BP)
    ss = rec["ss"][:a] + fc.mfe()[0] + rec["ss"][b:]
    return {**rec, "ss": ss, "note": "Intron arm folded by RNAfold (experimental)"}


def patch_views(rec):
    """The three structures of an RNAfold-patched record: final, model alone,
    RNAfold alone."""
    return [rec,
            {**rec, "ss": rec["cm_only"], "note": "Covariance model alone"},
            {**rec, "ss": rec["rf_only"], "note": "RNAfold on the whole sequence"}]


def read_model_names(path):
    """{model: display name} from a tab-separated file with a model and name
    column. Exits with a message when the file cannot be read."""
    try:
        lines = Path(path).read_text().splitlines()
    except OSError as e:
        sys.exit(f"cannot read {path}: {e.strerror}")
    rows = (ln.partition("\t") for ln in lines)
    return {k.removesuffix(".cm"): v for k, _, v in rows if v and k != "model"}


def load(args):
    """Records to draw and the model-name overrides. Exits with a message when
    the TSV lacks Sprinx columns, or holds no patched record to compare."""
    # strings throughout: a TSV with no insertion letter would otherwise load
    # its Sprinzl labels as integers
    df = pd.read_csv(args.tsv, sep="\t", keep_default_na=False, dtype=str)
    if missing := sorted(COLUMNS - set(df.columns)):
        sys.exit(f"{args.tsv} is not a Sprinx TSV, missing: {', '.join(missing)}. "
                 "Write one with `sprinx --out ...`.")
    names = read_model_names(args.model_names) if args.model_names else {}
    recs = records(df)
    if args.plot_rnafold_patch:
        patched = [r for r in recs if r["patched"]]
        if not patched:
            sys.exit("no RNAfold-patched record in the TSV")
        recs = list(chain.from_iterable(map(patch_views, patched)))
    return recs, names


def bounds(coords):
    """Half-width and half-height shared by all panels, in R2R units."""
    out = []
    for k in (0, 1):
        spans = [max(p[k] for p in c) - min(p[k] for p in c) for c in coords]
        out.append(max(spans) / 2 + MARGIN)
    return out


def draw_legend(fig, marks):
    """Legend of the anticodon fill and of every mark."""
    dot = {"marker": "o", "ls": "", "ms": 8}
    handles = [plt.Line2D([], [], mfc=PINK, mec=GREY, label="Anticodon", **dot)]
    handles += [plt.Line2D([], [], mfc="white", mec=colour, mew=1.8,
                           label=f"{symbol or 'Base'} at {pos}", **dot)
                for _, pos, symbol, colour in marks]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles),
               frameon=False, fontsize=8)


def figure(recs, coords, marks, names, args):
    """One panel per record in a grid with a legend of the marks, saved to
    args.out."""
    half_w, half_h = bounds(coords)
    ncols = min(args.ncols, len(recs))
    nrows = math.ceil(len(recs) / ncols)
    panel_h = PANEL_IN * half_h / half_w
    fig_h = nrows * (panel_h + HEADER_IN) + LEGEND_IN
    fig, axes = plt.subplots(nrows, ncols, figsize=(PANEL_IN * ncols, fig_h),
                             squeeze=False)
    fig.subplots_adjust(left=0.01, right=0.99, top=1 - HEADER_IN / fig_h,
                        bottom=LEGEND_IN / fig_h, wspace=0.02,
                        hspace=HEADER_IN / panel_h)
    for ax in axes.flat:
        ax.axis("off")
    unknown = set()
    for ax, rec, xy in zip(axes.flat, recs, coords):
        cx = (min(p[0] for p in xy) + max(p[0] for p in xy)) / 2
        cy = (min(p[1] for p in xy) + max(p[1] for p in xy)) / 2
        ax.set(xlim=(cx - half_w, cx + half_w), ylim=(cy - half_h, cy + half_h),
               aspect="equal")
        marks_here = {pos: (symbol, colour)
                      for who, pos, symbol, colour in marks if who in rec["id"]}
        draw_structure(ax, rec, xy, marks_here)
        draw_labels(ax, rec, xy, marks_here)
        draw_header(ax, rec, names, unknown)
    if unknown:
        print(f"no display name for covariance model(s): {', '.join(sorted(unknown))}."
              " They are shown as written in the TSV. To name them, pass"
              " --model-names names.tsv with one line per model, the model and"
              " its name separated by a tab.", file=sys.stderr)
    draw_legend(fig, marks)
    fig.savefig(args.out, dpi=150, facecolor="white")


def parse_marks(tokens):
    """[(record substring, Sprinzl label, symbol or None, colour)] from
    [RECORD@]POS[=SYMBOL][:COLOUR] arguments. A mark without a colour takes
    the next palette colour. Exits with a message for an unknown colour."""
    marks = []
    for n, token in enumerate(tokens):
        # the record is split off first: a header can hold ":"
        who, _, rest = token.rpartition("@")
        spec, _, colour = rest.partition(":")
        pos, _, symbol = spec.partition("=")
        if colour and not is_color_like(colour):
            sys.exit(f"--mark {token}: {colour!r} is not a matplotlib colour")
        marks.append((who, pos, symbol or None,
                      colour or PALETTE[n % len(PALETTE)]))
    return marks


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tsv", help="Sprinx output TSV")
    ap.add_argument("out", help="figure file: .png, .svg or .pdf")
    ap.add_argument("--mark", action="append", default=[],
                    metavar="[RECORD@]POS[=SYMBOL][:COLOUR]",
                    help="outline a Sprinzl position, for example "
                    "Phe@37=X:tab:red; repeat for several")
    ap.add_argument("--plot-rnafold-patch", action="store_true",
                    help="plot only RNAfold-patched records: final, model "
                    "alone, RNAfold alone")
    ap.add_argument("--fold-intron", action="store_true",
                    help="experimental: draw the anticodon arm of intron records "
                    "as folded by RNAfold, with the anticodon stem and the A-I "
                    "pair (32 with intron -3, doi:10.1016/j.jbc.2023.105138) held")
    ap.add_argument("--model-names", metavar="TSV",
                    help="tab-separated model and display name")
    ap.add_argument("--ncols", type=int, default=4)
    args = ap.parse_args()
    if not shutil.which("r2r"):
        sys.exit("r2r not found. Install it with `pixi install -e viz` or "
                 "`conda install -c bioconda r2r`.")
    recs, names = load(args)
    if args.fold_intron:
        recs = [fold_intron(r) for r in recs]
    with tempfile.TemporaryDirectory() as work:
        coords = [layout(r["seq"], r["ss"], r["reg"], work) for r in recs]
    failed = [r["id"] for r, c in zip(recs, coords) if c is None]
    if failed:
        print(f"R2R could not lay out {len(failed)} record(s), left out: "
              f"{'; '.join(failed)}", file=sys.stderr)
    drawn = [(r, c) for r, c in zip(recs, coords) if c]
    if not drawn:
        sys.exit("no record could be laid out")
    figure(*zip(*drawn), parse_marks(args.mark), names, args)


if __name__ == "__main__":
    main()
