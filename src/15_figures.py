"""Render the four figures from the released tables, with text and marks kept editable.

The SVG is a 183 mm two-column figure. The PNG is a separately typeset screen
preview. Both are drawn from the same numbers, axes, annotations and coordinates.
"""

import base64
import io
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from xml.sax.saxutils import escape

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from fontTools import subset
from fontTools.ttLib import TTFont
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import StrMethodFormatter

from common import FIG, OUT, read, require

BLUE = "#0072B2"
ORANGE = "#D55E00"
NEUTRAL = "#576672"
RULE = "#737D85"
HEAD = "#DCEEFF"
PAPER = "#FFFFFF"
INK = "#000000"
WIDTH = 620
PRINT_WIDTH = 183 * 72 / 25.4
FONT_HOME = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
COHORT = len(read(OUT / "sample_qc.tsv"))
# Prefer the same face in both formats. Only the portable fallback is redistributed.
FACES = ("Arial", "Helvetica", "Liberation Sans", "Arial Unicode MS", "DejaVu Sans")
AVAILABLE = {face.name for face in fontManager.ttflist}
FACE = next(name for name in FACES if name in AVAILABLE and name != "Arial Unicode MS")
# The installed Arial lacks the two Unicode subscript digits on the histogram axis.
DIGITS = "Arial Unicode MS" if "Arial Unicode MS" in AVAILABLE else "DejaVu Sans"
plt.rcParams.update(
    {
        "font.family": FACE,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.major.pad": 3,
        "ytick.major.pad": 3,
        "axes.labelpad": 5,
        "axes.grid": False,
        "axes.facecolor": PAPER,
        "figure.facecolor": PAPER,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "tcga-brca-figures-1",
    }
)


def fonts(characters):
    """Embed just the glyphs used in the plot from Matplotlib's bundled TrueType faces."""
    css = []
    for suffix, weight, style in (
        ("", "400", "normal"),
        ("-Bold", "700", "normal"),
        ("-Oblique", "400", "italic"),
    ):
        face = TTFont(FONT_HOME / f"DejaVuSans{suffix}.ttf", recalcTimestamp=False)
        options = subset.Options()
        options.drop_tables += ["FFTM"]
        options.recalc_timestamp = False
        options.name_IDs += [13, 14]
        keep = subset.Subsetter(options=options)
        keep.populate(text=characters)
        keep.subset(face)
        buffer = io.BytesIO()
        face.save(buffer)
        content = base64.b64encode(buffer.getvalue()).decode("ascii")
        css.append(
            "@font-face{font-family:'DejaVu Sans';"
            f"font-style:{style};font-weight:{weight};"
            f"src:url(data:font/ttf;base64,{content}) format('truetype');"
            "}"
        )
    return "\n".join(css)


def vector(fig, path, title, description):
    stream = io.StringIO()
    fig.savefig(stream, format="svg", metadata={"Date": None, "Creator": "Matplotlib"})
    raw = stream.getvalue()
    # Do not require an external DTD, a network connection or a system font.
    raw = re.sub(r"<!DOCTYPE[^>]*>\s*", "", raw)
    family = ", ".join(f"'{name}'" for name in FACES) + ", sans-serif"
    raw = re.sub(r'font-family: [^;"]+', "font-family: " + family, raw)
    root = ET.fromstring(raw)
    strings = ["".join(e.itertext()) for e in root.iter("{http://www.w3.org/2000/svg}text")]
    css = fonts("".join(sorted(set(" ".join(strings)))))
    licence = (FONT_HOME / "LICENSE_DEJAVU").read_text(encoding="utf-8")
    opening = re.search(r"<svg\b[^>]*>", raw).group()
    tagged = (
        opening[:-1]
        + ' role="img" aria-labelledby="fig-title" aria-describedby="fig-desc">\n'
        + f' <title id="fig-title">{escape(title)}</title>\n'
        + f' <desc id="fig-desc">{escape(description)}</desc>\n'
        + f' <metadata id="font-license">{escape(licence)}</metadata>\n'
        + f' <defs><style type="text/css">{css}</style></defs>'
    )
    raw = raw.replace(opening, tagged, 1)
    ET.fromstring(raw)
    path.write_text(raw, encoding="utf-8")


class Figure:
    """Use a top-left layout grid. Text sizes are points in the final output."""

    def __init__(self, vector_output, height, number, title, subtitle):
        self.vector = vector_output
        self.scale = PRINT_WIDTH / WIDTH if self.vector else 1
        self.height = height
        self.title = f"Figure {number}. {title}"
        self.subtitle = " ".join(subtitle)
        self.body = 7 if self.vector else 10
        self.axis = 7 if self.vector else 12
        self.heading = 7 if self.vector else 12
        self.letter = 8 if self.vector else 12
        plt.rcParams.update(
            {
                "font.size": self.body,
                "axes.labelsize": self.axis,
                "xtick.labelsize": self.body,
                "ytick.labelsize": self.body,
            }
        )
        size = (WIDTH * self.scale / 72, height * self.scale / 72)
        self.f = plt.figure(figsize=size, dpi=144)
        self.text(10, 15, self.title, size=7 if self.vector else 14, bold=True)
        for i, line in enumerate(subtitle):
            self.text(10, 37 + i * 14, line)

    def text(self, x, y, value, *, size=None, align="left", bold=False, **kwargs):
        return self.f.text(
            x / WIDTH,
            1 - y / self.height,
            value,
            va="center",
            ha=align,
            fontsize=size or self.body,
            weight="bold" if bold else "normal",
            **kwargs,
        )

    def panel(self, x, y, letter, heading):
        self.text(x, y, letter, size=self.letter, bold=True)
        self.text(x + 15, y, heading, size=self.heading, bold=True)

    def axes(self, x, top, width, height):
        return self.f.add_axes(
            [x / WIDTH, 1 - (top + height) / self.height, width / WIDTH, height / self.height]
        )

    def rect(self, x, top, w, h, fill):
        self.f.add_artist(
            Rectangle(
                (x / WIDTH, 1 - (top + h) / self.height),
                w / WIDTH,
                h / self.height,
                transform=self.f.transFigure,
                ec="none",
                fc=fill,
                zorder=-1,
            )
        )

    def rule(self, x, y, x2, y2):
        self.f.add_artist(
            Line2D(
                [x / WIDTH, x2 / WIDTH],
                [1 - y / self.height, 1 - y2 / self.height],
                transform=self.f.transFigure,
                lw=0.5,
                color=RULE,
                solid_capstyle="butt",
            )
        )

    def key(self, x, y, mutant, label):
        self.f.add_artist(
            Line2D(
                [x / WIDTH],
                [1 - y / self.height],
                transform=self.f.transFigure,
                linestyle="none",
                **self.marker(mutant),
            )
        )
        self.text(x + 9, y, label)

    def marker(self, mutant):
        return dict(
            marker="o" if mutant else "D",
            markersize=self.scale * (6.5 if mutant else 5.5),
            markerfacecolor=BLUE if mutant else PAPER,
            markeredgecolor=BLUE if mutant else ORANGE,
            markeredgewidth=self.scale * (0.5 if mutant else 1.4),
        )

    def save(self, name, detail):
        description = f"{self.subtitle} {detail}"
        self.f.canvas.draw()
        bounds = self.f.bbox
        texts = [
            t for t in self.f.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text()
        ]
        for t in texts:
            b = t.get_window_extent()
            require(
                bounds.contains(b.x0, b.y0) and bounds.contains(b.x1, b.y1),
                f"Clipped label in {name}: {t.get_text()}",
            )
        if self.vector:
            require(self.height * self.scale <= 170 * 72 / 25.4, "Print figure too tall")
            vector(self.f, FIG / f"{name}.svg", self.title, description)
        else:
            self.f.savefig(
                FIG / f"{name}.png",
                dpi=300,
                metadata={
                    "Title": self.title,
                    "Description": description,
                    "Software": "Matplotlib",
                },
            )
        plt.close(self.f)


def gene_ranks(svg):
    a = read(OUT / "frequent_genes.tsv")
    b = read(OUT / "high_expression_genes.tsv")
    n = len(read(OUT / "gene_summary.tsv.gz"))
    require(set(a.GeneID).isdisjoint(b.GeneID), "Unexpected overlap")
    p = Figure(
        svg,
        334,
        1,
        "Mutation Frequency and RNA Abundance Identify Different Genes",
        [
            f"TCGA-BRCA · Primary breast tumours with paired DNA and RNA (n = {COHORT:,}).",
            f"Each panel ranks the same {n:,} mutated genes.",
        ],
    )
    notes = []
    for data, key, panel, x, x0, limit, ticks, title, unit in (
        (
            a,
            "Carriers",
            "a",
            10,
            68,
            380,
            [0, 100, 200, 300],
            "Most Frequently Mutated",
            "Tumours with a retained missense call",
        ),
        (
            b,
            "GeneLevelTPM",
            "b",
            319,
            380,
            8000,
            [0, 2000, 4000, 6000],
            "Highest Median Expression",
            "Cohort median expression (TPM)",
        ),
    ):
        p.panel(x, 76, panel, title)
        ax = p.axes(x0, 91, 227, 166)
        bars = ax.barh(range(len(data)), data[key], height=0.56, color=BLUE)
        ax.set_xlim(0, limit)
        ax.set_ylim(len(data) - 0.5, -0.5)
        ax.set_yticks(range(len(data)), data.GeneName, fontstyle="italic")
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.set_xlabel(unit)
        labels = []
        for j, (gene, value, bar) in enumerate(
            zip(data.GeneName, data[key], bars, strict=True)
        ):
            bar.set_gid(f"gene-{panel}-{j}")
            ax.text(value + limit * 0.018, j, f"{value:,.0f}", va="center", ha="left")
            labels.append(f"{gene} {value:,.0f}")
        notes.append(f"{panel}. {unit}. " + ", ".join(labels) + ".")
    caption = [
        "Each tumour counts once per gene. Expression includes non-carriers and zeros.",
        "The two top-ten lists have no genes in common.",
    ]
    for i, line in enumerate(caption):
        p.text(10, 306 + 14 * i, line)
    p.save("gene_rankings", " ".join(notes + caption))


def expression(svg):
    g = read(OUT / "gene_summary.tsv.gz")
    cross = read(OUT / "expression_agreement.tsv").query("Set=='all'")
    table = (
        cross.pivot(index="CohortGE1", columns="CarrierMedianGE1", values="Variants")
        .loc[[0, 1], [0, 1]]
        .to_numpy()
    )
    mismatch = table[0, 1] + table[1, 0]
    t = g.GeneLevelTPM
    p = Figure(
        svg,
        338,
        2,
        "Expression Depends on Which Tumours Enter the Median",
        [
            "TCGA-BRCA · The left panel counts each mutated gene once.",
            "The right panel counts each genomic variant once, including variants seen in a single tumour.",
        ],
    )
    p.panel(10, 76, "a", "Cohort Expression by Gene")
    ax = p.axes(64, 96, 228, 162)
    values, edges, bars = ax.hist(
        np.log10(1 + t), bins=np.arange(0, 4.01, 0.1), color=BLUE, edgecolor=PAPER, lw=0.35
    )
    require(int(values.sum()) == len(t), "Histogram excludes observations")
    for j, bar in enumerate(bars):
        bar.set_gid(f"hist-{j}")
    ax.set_xlim(0, 4)
    ax.set_ylim(0, 3100)
    ax.set_xticks([0, 1, 2, 3, 4])
    ax.set_yticks([0, 1000, 2000, 3000])
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.set_xlabel(
        "log₁₀ (1 + cohort median TPM)", fontfamily=list(dict.fromkeys((FACE, DIGITS)))
    )
    ax.set_ylabel("Mutated genes (count)")
    median = np.log10(1 + t.median())
    for color, width in ((PAPER, 2.7), (INK, 1.15)):
        line = ax.axvline(
            median, ls=(0, (4, 2)) if color == INK else "-", color=color, lw=width
        )
    line.set_gid("median-ref")
    median_note = f"Median {t.median():.2f} TPM"
    zero_note = f"{t.eq(0).sum():,} genes at zero"
    ax.text(median + 0.16, 2790, median_note, ha="left", va="center")
    ax.text(median + 0.16, 2470, zero_note, ha="left", va="center")

    p.panel(320, 76, "b", "Agreement at 1 TPM by Variant")
    x = [320, 418, 514, 610]
    y = [96, 121, 148, 203, 258]
    p.rect(x[0], y[0], x[-1] - x[0], y[2] - y[0], HEAD)
    for edge in (y[0], *y[2:]):
        p.rule(x[0], edge, x[-1], edge)
    p.rule(x[1], y[1], x[-1], y[1])
    for j, edge in enumerate(x):
        p.rule(edge, y[1] if j == 2 else y[0], edge, y[-1])
    p.text((x[0] + x[1]) / 2, (y[0] + y[2]) / 2, "Cohort median", align="center", bold=True)
    p.text(
        (x[1] + x[3]) / 2, (y[0] + y[1]) / 2, "Median among carriers", align="center", bold=True
    )
    levels = ["< 1 TPM", "≥ 1 TPM"]
    cells = []
    for j, label in enumerate(levels):
        mid = (y[j + 2] + y[j + 3]) / 2
        p.text((x[j + 1] + x[j + 2]) / 2, (y[1] + y[2]) / 2, label, align="center", bold=True)
        p.text(x[0] + 10, mid, label)
        for m in range(2):
            value = table[j, m]
            pct = value / table.sum()
            p.text(x[m + 2] - 11, mid - 8, f"{value:,}", align="right", bold=True)
            p.text(x[m + 2] - 11, mid + 8, f"{pct:.1%}", align="right")
            cells.append(f"Cohort {label}, carriers {levels[m]}: {value:,} ({pct:.1%}).")
    caption = [
        f"Carrier and cohort medians fall on opposite sides of 1 TPM for {mismatch:,} of {table.sum():,} variants ({mismatch / table.sum():.2%}).",
        "Gene-level TPM does not resolve alleles.",
    ]
    for i, line in enumerate(caption):
        p.text(10, 310 + 14 * i, line)
    p.save(
        "expression",
        f"a. Histogram of log10(1 + cohort median TPM). {median_note}. {zero_note}. "
        "Gene counts in successive 0.1-wide bins from 0 to 4: "
        + ", ".join(str(int(n)) for n in values)
        + ". b. "
        + " ".join(cells + caption),
    )


def contrast(svg):
    d = read(OUT / "candidate_evidence.tsv").drop_duplicates(["Class", "VariantID"])
    checks = read(OUT / "literature_checks.tsv").query("SharedScreen==0").copy()
    checks["ProteinChange"] = checks.VariantID.map(
        read(OUT / "integrated_variants.tsv.gz").set_index("VariantID").HGVSp_Short
    )
    groups = [
        ("Class I · 9 Residues", d[d.Class == "I"]),
        ("Class II · 15 Residues", d[d.Class == "II"]),
        ("Class I · Published Examples That Did Not Pass", checks),
    ]
    p = Figure(
        svg,
        527,
        3,
        "Predicted Presentation of Mutant and Wild-Type Peptides",
        [
            "TCGA-BRCA · One qualifying pair per variant, ordered by mutant rank within each class.",
            "The two published examples below did not meet the primary criteria.",
        ],
    )
    p.key(14, 74, True, "Mutant (MT)")
    p.key(104, 74, False, "Wild type (WT)")
    p.text(205, 74, "Lower ranks are more favourable. Carriers have the DNA variant.")
    cols = [10, 110, 185, 241, 502, 556, 610]
    top = 90
    header = 22
    pitches = [16.5, 16.5, 22]
    band = 19
    p.rect(10, top, 600, header, HEAD)
    p.rule(10, top, 610, top)
    for edge in cols:
        p.rule(edge, top, edge, top + header)
    labels = [
        "Substitution",
        "HLA",
        "Carriers",
        "Presentation rank (%) · log scale",
        "MT (%)",
        "WT (%)",
    ]
    for i, label in enumerate(labels):
        align = ["left", "left", "right", "center", "right", "right"][i]
        loc = {
            "left": cols[i] + 5,
            "right": cols[i + 1] - 5,
            "center": (cols[i] + cols[i + 1]) / 2,
        }
        p.text(loc[align], top + header / 2, label, bold=True, align=align)

    y = top + header
    height = sum(
        len(data) * pitch + band for (_, data), pitch in zip(groups, pitches, strict=True)
    )
    plot = p.axes(254, y, 235, height)
    plot.set_facecolor("none")
    plot.set_xscale("log")
    plot.set_xlim(0.03, 22)
    ticks = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20]
    plot.set_xticks(ticks, [str(n) for n in ticks])
    plot.minorticks_off()
    plot.spines["left"].set_visible(False)
    plot.set_yticks([])
    plot.set_ylim(y + height, y)
    n = 0
    descriptions = [
        "Rank on a logarithmic axis. Each row gives substitution, HLA, DNA carriers, mutant rank and wild-type rank."
    ]
    for (label, rows), pitch in zip(groups, pitches, strict=True):
        p.rule(10, y, 610, y)
        for edge in (cols[0], cols[-1]):
            p.rule(edge, y, edge, y + band)
        p.text(15, y + band / 2, label, bold=True)
        descriptions.append(label + ".")
        y += band
        p.rule(10, y, 610, y)
        for edge in cols:
            p.rule(edge, y, edge, y + pitch * len(rows))
        for row in rows.itertuples():
            middle = y + pitch / 2
            # Separate close symbols vertically, preserving both x coordinates.
            points = abs(np.log(row.WTRank / row.MTRank)) * 235 / np.log(22 / 0.03)
            offset = 4.3 if points < 10 else 0
            plot.plot(
                [row.MTRank, row.WTRank],
                [middle - offset, middle + offset],
                color=NEUTRAL,
                lw=1.1,
                snap=False,
                zorder=2,
            )
            for mutant, value, shift, kind in (
                (True, row.MTRank, -offset, "mt"),
                (False, row.WTRank, offset, "wt"),
            ):
                (marker,) = plot.plot(
                    value, middle + shift, linestyle="none", zorder=4, **p.marker(mutant)
                )
                marker.set_gid(f"{kind}-{n}")
            change = row.GeneName + " " + row.ProteinChange.removeprefix("p.")
            p.text(cols[0] + 5, middle, change)
            p.text(cols[1] + 5, middle, row.HLA.removeprefix("HLA-"))
            p.text(cols[3] - 5, middle, str(row.Carriers), align="right")
            p.text(cols[5] - 5, middle, f"{row.MTRank:.3f}", align="right")
            p.text(cols[6] - 5, middle, f"{row.WTRank:.3f}", align="right")
            descriptions.append(
                f"{change}, {row.HLA}, {row.Carriers}, {row.MTRank:.3f}%, {row.WTRank:.3f}%."
            )
            n += 1
            y += pitch
            p.rule(10, y, 241, y)
            p.rule(502, y, 610, y)
    p.rule(241, y, 254, y)
    p.rule(489, y, 502, y)
    caption = [
        "MixMHCpred 3.0 for class I and MixMHC2pred 2.0.2 for class II.",
        "The models have different reference distributions. Patient HLA genotypes were not used.",
    ]
    for i, line in enumerate(caption):
        p.text(10, 497 + i * 14, line)
    p.save(
        "paired_ranks", "Lower ranks are more favourable. " + " ".join(descriptions + caption)
    )


def sensitivity(svg):
    options = [
        ("primary", "Primary rules"),
        ("stronger_rank", "Halve the mutant rank cutoff"),
        ("weaker_rank", "Double the mutant rank cutoff"),
        ("omit_WT_rank", "Remove the wild-type rank rule"),
        ("positive_rank_gain", "Replace WT cutoff with rank gain¹"),
        ("two_at_5_TPM", "Raise the RNA threshold to 5 TPM"),
        ("three_carriers", "Require three DNA carriers"),
        ("two_with_DNA_support", "Require stronger DNA support"),
        ("two_with_three_callers", "Require three callers"),
        ("two_outside_top_burden", "Require support outside the top ten²"),
        ("canonical", "Require the MAF canonical flag"),
    ]
    p = Figure(
        svg,
        373,
        4,
        "Removing the Wild-Type Rank Cutoff Expands Both Shortlists",
        [
            "TCGA-BRCA · Each row below the primary rules changes one decision in the recurrent screen.",
            "Counts refer to distinct genomic variants, regardless of overlapping windows.",
        ],
    )
    captions = []
    for panel, label, x in [("a", "I", 210), ("b", "II", 421)]:
        d = read(OUT / f"sensitivity_{label}.tsv").set_index("Setting")
        values = d.loc[[k for k, _ in options], "Variants"].to_numpy()
        ax = p.axes(x, 91, 187, 193)
        ax.set_xlim(0, 30)
        ax.set_ylim(len(values) - 0.5, -0.5)
        ax.set_xticks([0, 5, 10, 15, 20, 25, 30])
        ax.set_yticks(range(len(values)), [])
        ax.set_xlabel("Distinct genomic variants")
        ax.axvline(values[0], lw=0.9, ls=(0, (3, 3)), color=INK, zorder=1)
        p.panel(x, 75, panel, f"Class {label} · {values[0]} at Baseline")
        names = []
        for j, (_, name) in enumerate(options):
            if panel == "a":
                ax.text(
                    -2,
                    j,
                    name,
                    va="center",
                    ha="right",
                    clip_on=False,
                    fontweight="bold" if j == 0 else "normal",
                )
            color = BLUE if j == 0 else NEUTRAL
            (line,) = ax.plot(
                [0, values[j]],
                [j, j],
                lw=3.2 * p.scale,
                solid_capstyle="butt",
                color=color,
                gid=f"sens-{panel}-{j}",
            )
            ax.plot(
                values[j],
                j,
                marker="o",
                mfc=color,
                mec=color,
                ms=5.3 * p.scale,
                linestyle="none",
                zorder=4,
                clip_on=False,
            )
            ax.text(
                values[0] + 0.8 if 0 < values[0] - values[j] <= 2 else values[j] + 1.1,
                j,
                str(values[j]),
                fontweight="bold" if j == 0 else "normal",
                va="center",
                ha="left",
                bbox=dict(fc=PAPER, ec="none", pad=0.25),
            )
            names.append(f"{name}: {values[j]}.")
        captions.append(f"{panel}. Class {label}. " + " ".join(names))
    foot = [
        "¹ Requires WT rank > MT rank in place of the WT cutoff. Class I retains the WT/MT predicted IC50 ratio ≥2 rule.",
        "² Requires at least two carriers at ≥1 TPM outside the ten tumours with the most calls. The original medians apply.",
    ]
    for i, line in enumerate(foot):
        p.text(10, 340 + i * 16, line)
    p.save("sensitivity", " ".join(captions + foot))


if __name__ == "__main__":
    print(
        f"Rendering charts in {FACE}. SVGs request Arial first and include a portable fallback."
    )
    for render in (gene_ranks, expression, contrast, sensitivity):
        for vector_output in (True, False):
            render(vector_output)
