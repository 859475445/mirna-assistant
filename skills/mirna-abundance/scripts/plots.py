import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.backends.backend_pdf import PdfPages
from abundance import *

ink = "#153449"
e = "#007e78"
t = "#ce542f"
gray = "#637884"
white = "#ffffff"
pal = [e, t, "#6575ac", "#edbe62", "#b3c4ce"]
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#bbcbd0",
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.axisbelow": True,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "sRNA",
        "legend.frameon": False,
    }
)


def legend(ax, n=2):
    ax.legend(
        ncol=n,
        fontsize=9,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.005),
        borderaxespad=0,
        handlelength=1.2,
        columnspacing=1.1,
        handletextpad=0.4,
    )


def stack(ax, vals, labels, names, colors, wide=0.7):
    b = np.zeros(len(vals))
    for i, key in enumerate(names):
        ax.bar(
            range(len(vals)),
            vals[:, i],
            width=wide,
            bottom=b,
            color=colors[i],
            label=key,
        )
        b += vals[:, i]
    ax.set_xticks(range(len(vals)), labels)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Share (%)")
    legend(ax, len(names))


def two(x):
    return np.stack([x[:3].mean(0), x[3:].mean(0)])


def render(d, p, out):
    a = d["rpm"]
    avg = two(a)
    idx = order(d, p)
    names = np.array(d["names"])
    g = ["Experimental", "Control"]
    c = [e, t]

    def draw(ax, k):
        if k in (0, 1, 8):
            if k == 1:
                z = d["log"][:, idx].T
                ax.imshow(z, cmap="GnBu", aspect="auto", vmin=11, vmax=18)
                ax.set_xticks(range(6), SAMPLES)
                ax.set_yticks(range(len(idx)), names[idx], fontsize=9)
                for (i, j), v in np.ndenumerate(z):
                    ax.text(
                        j,
                        i,
                        f"{v:.1f}",
                        ha="center",
                        va="center",
                        fontsize=8,
                        color=white if v > 15.4 else ink,
                    )
                ax.axvline(2.5, color="white", lw=3)
                ax.set_xlabel("log₂(RPM + 1)   ·   no row scaling")
                return
            mat = a[:, idx] / 1000 if k == 0 else d["families"]
            x = two(mat)
            y = np.arange(x.shape[1])
            labs = (
                names[idx]
                if k == 0
                else [f"{m}   (n={v})" for m, v in zip(d["family"], d["members"])]
            )
            ax.hlines(y, x[0], x[1], color="#cad7de", lw=1.8)
            for i in range(2):
                for v in mat[i * 3 : i * 3 + 3]:
                    ax.scatter(
                        v, y, s=15, facecolors="none", edgecolors=c[i], alpha=0.65
                    )
                ax.scatter(
                    x[i],
                    y,
                    s=39,
                    color=c[i],
                    edgecolors="white",
                    linewidth=0.5,
                    label=g[i],
                    zorder=4,
                )
            ax.set_yticks(y, labs, fontsize=9)
            ax.invert_yaxis()
            ax.set_xlim(left=0)
            legend(ax)
            ax.grid(axis="x", alpha=0.18)
            ax.set_xlabel(
                "Mean RPM (× 1,000)   ·   open dots = libraries"
                if k == 0
                else "Share of miRNA reads (%)   ·   n = member IDs"
            )
        if k == 2:
            vals = overlap(d["counts"], p["reads"], p["rep"])
            ax.axis("off")
            ax.set_aspect("equal")
            ax.set_xlim(-2, 2)
            ax.set_ylim(-1.4, 1.48)
            for i, v in enumerate([-0.58, 0.58]):
                ax.add_patch(
                    Circle(
                        (v, 0),
                        1,
                        facecolor=mpl.colors.to_rgba(c[i], 0.15),
                        edgecolor=c[i],
                        lw=1.6,
                    )
                )
                ax.text(v * 1.58, 1.12, g[i], ha="center", color=c[i], weight="bold")
            for j, v in enumerate(vals[:3]):
                ax.text(
                    (j - 1) * 0.98,
                    0,
                    str(v),
                    ha="center",
                    va="center",
                    fontsize=24,
                    weight="bold",
                )
            ax.text(
                0,
                -1.29,
                f"≥ {p['reads']} read(s) in ≥ {p['rep']}/3 libraries   ·   neither: {vals[3]}",
                ha="center",
                fontsize=9,
            )
        if k == 3:
            rr = sorted({1, 5, 10, 20, p["reads"]})
            z = np.array([overlap(d["counts"], r, p["rep"]) for r in rr])
            u = np.arange(len(rr))
            b = np.zeros(len(rr))
            for i, n in enumerate(["E only", "Shared", "T only", "Neither"]):
                ax.barh(
                    u,
                    z[:, i],
                    left=b,
                    color=[e, "#53698b", t, "#adc0c8"][i],
                    height=0.6,
                    label=n,
                )
                for j, v in enumerate(z[:, i]):
                    if v:
                        ax.text(
                            b[j] + v / 2,
                            j,
                            str(v),
                            color=white,
                            ha="center",
                            va="center",
                            weight="bold",
                        )
                b += z[:, i]
            ax.set_yticks(u, [f"≥ {v} reads" for v in rr])
            ax.invert_yaxis()
            legend(ax, 4)
            ax.set_xlim(0, 16)
            ax.set_xticks(range(0, 17, 4))
            ax.set_xlabel(
                f"miRNA IDs meeting each rule   ·   ≥ {p['rep']}/3 libraries per group"
            )
        if k == 4:
            x = np.arange(18, 31)
            for i in range(2):
                z = d["lengths"][i * 3 : i * 3 + 3]
                ax.bar(
                    x + (i - 0.5) * 0.38,
                    z.mean(0),
                    width=0.37,
                    color=c[i],
                    label=g[i],
                    yerr=z.std(0, ddof=1),
                    error_kw=dict(elinewidth=1, capsize=2),
                )
            ax.set_xticks(x)
            ax.set_xlabel("Clean read length (nt)")
            ax.set_ylabel("Mean share ± SD (%)")
            legend(ax)
        if k == 5:
            stack(
                ax,
                d["bins"],
                SAMPLES,
                ["18–19 nt", "20–22 nt", "23–30 nt"],
                ["#9cbbce", e, "#d8e2e9"],
            )
            for i, v in enumerate(d["bins"][:, 1]):
                ax.text(i, v / 2, f"{v:.1f}%", ha="center", color=white, weight="bold")
        if k == 6:
            stack(
                ax,
                np.vstack(two(d["first"])),
                [f"{j} • {s}" for j in ["E", "T"] for s in d["lens"]],
                BASES,
                pal,
            )
            ax.set_xlabel("Group • mature miRNA length (nt)")
            ax.axvline(3.5, color=ink, lw=0.6)
        if k == 7:
            stack(ax, d["types"], SAMPLES, TYPES, pal)
            for i, v in enumerate(d["types"][:, 0]):
                ax.text(i, v / 2, f"{v:.1f}%", ha="center", color=white)
        if k in (9, 10):
            i = k - 9
            stack(ax, two(d["position"])[i], range(1, 24), BASES, pal, 0.95)
            ax.set_xlabel("Position from 5′ end   ·   covering reads only")
        if k == 11:
            for i in range(2):
                z = d["curve"][i * 3 : i * 3 + 3]
                x = np.arange(1, 17)
                for row in z:
                    ax.plot(x, row, color=c[i], lw=0.7, alpha=0.35)
                ax.plot(
                    x,
                    z.mean(0),
                    marker=["o", "s"][i],
                    ms=4,
                    color=c[i],
                    label=g[i],
                    ls=["-", "--"][i],
                )
            ax.set_xticks([1, 3, 5, 8, 10, 12, 16])
            ax.set_ylim(0, 105)
            legend(ax)
            ax.grid(axis="y", alpha=0.2)
            ax.set_xlabel("Number of top-ranked IDs per library")
            ax.set_ylabel("Cumulative miRNA reads (%)")
        if k == 12:
            ax.imshow(d["corr"], vmin=-1, vmax=1, cmap="BrBG", aspect="auto")
            ax.set_xticks(range(6), SAMPLES)
            ax.set_yticks(range(6), SAMPLES)
            for (i, j), v in np.ndenumerate(d["corr"]):
                ax.text(
                    j,
                    i,
                    f"{v:.2f}",
                    ha="center",
                    va="center",
                    color=white if abs(v) > 0.65 else ink,
                )
        if k == 13:
            x, y = d["pc"][:, :2].T
            for i, s in enumerate(SAMPLES):
                ax.scatter(x[i], y[i], color=c[i // 3], s=55)
                ax.annotate(
                    s,
                    (x[i], y[i]),
                    xytext=[(-23, 6), (6, 4), (6, -7), (6, -13), (6, 6), (-23, 6)][i],
                    textcoords="offset points",
                )
            ax.margins(0.15, 0.18)
            ax.grid(alpha=0.18)
            ax.set_xlabel(f"PC1 ({d['var'][0]:.2f}%)")
            ax.set_ylabel(f"PC2 ({d['var'][1]:.2f}%)")
        if k == 14:
            x, y = avg[[1, 0]] / 1000
            ax.plot([0, 195], [0, 195], ls="--", color="#95a7b1")
            ax.scatter(x, y, c=np.where(y > x, e, t), s=46)
            for i in np.where(np.maximum(x, y) > 80)[0]:
                ax.annotate(
                    names[i],
                    (x[i], y[i]),
                    xytext=((-14, 11 if i % 2 else 29) if x[i] > 75 else (6, 1)),
                    textcoords="offset points",
                    fontsize=8,
                )
            ax.set_xlim(0, 215)
            ax.set_ylim(0, 205)
            ax.set_xlabel("Control mean RPM (× 1,000)")
            ax.set_ylabel("Experimental mean RPM (× 1,000)")
        if k == 15:
            z = d["counts"][:, idx].T
            ax.imshow(z, aspect="auto", cmap="Blues", vmin=0, vmax=z.max())
            ax.set_xticks(range(6), SAMPLES)
            ax.set_yticks(range(len(idx)), names[idx], fontsize=9)
            for (i, j), v in np.ndenumerate(z):
                ax.text(
                    j,
                    i,
                    v,
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=white if v > 65 else ink,
                )
            ax.axvline(2.5, color=white, lw=3)
            ax.set_xlabel("Raw assigned read counts")

    titles = [
        f"Top {p['top']} requested · {len(idx)} displayed",
        "Abundance by library",
        "Detection overlap · schematic",
        "Sensitivity to detection threshold",
        "Small RNA length distribution",
        "Length composition by library",
        "5′ base by mature miRNA length",
        "Read classes · synthetic reference",
        "Illustrative families · mock assignments",
        "Experimental · positional composition",
        "Control · positional composition",
        "Concentration of abundance",
        "Spearman correlation · all IDs",
        "PCA · log₂(RPM + 1)",
        "Group means · identity line",
        "Counts underlying the ranking",
    ]
    pages = [
        "Abundance and detection",
        "Length and composition",
        "Families and sequence profiles",
        "Between-library structure",
    ]
    with PdfPages(out / "Atlas.pdf", metadata={"CreationDate": None}) as pdf:
        for page, head in enumerate(pages):
            f = plt.figure(figsize=(14, 10.8))
            f.text(
                0.08, 0.955, f"0{page + 1}    /    {head}", fontsize=21, weight="bold"
            )
            f.text(
                0.08,
                0.923,
                f"miRNA Intelligence    •    Synthetic QC hold    /    E: experimental    T: control    /    3 libraries each    /    Rank: {p['rank']}",
                color=gray,
                fontsize=11,
            )
            f.text(0.92, 0.956, "DESCRIPTIVE ONLY", ha="right", color=e, weight="bold")
            for j in range(4):
                k = page * 4 + j
                left = 0.08 + 0.465 * (j % 2)
                bottom = 0.548 - 0.459 * (j // 2)
                ax = f.add_axes([left, bottom, 0.389, 0.305])
                f.text(
                    left,
                    bottom + 0.349,
                    chr(65 + j) + "    " + titles[k],
                    fontsize=13,
                    weight="bold",
                )
                draw(ax, k)
            f.text(
                0.08,
                0.015,
                "SYNTHETIC   /   Not biological evidence.     •     All proportions are read-weighted within each library.     •     Frozen reference v0.1",
                fontsize=9,
                color=gray,
            )
            pdf.savefig(f)
            for ext in ["png", "svg"]:
                f.savefig(
                    out / f"Fig{page + 1}.{ext}",
                    dpi=300,
                    metadata={"Date": None} if ext == "svg" else {},
                )
            plt.close(f)
    panels = out / "panels"
    panels.mkdir()
    for k, title in enumerate(titles):
        f = plt.figure(figsize=(7.6, 5.8))
        ax = f.add_axes([0.15, 0.16, 0.81, 0.66])
        f.text(0.06, 0.92, title, weight="bold", fontsize=15)
        f.text(
            0.06,
            0.022,
            "SIMULATION  /  QC hold     •     E: experimental    T: control     •     3 libraries per group",
            fontsize=9,
            color=gray,
        )
        draw(ax, k)
        for ext in ["png", "svg"]:
            f.savefig(
                panels / f"Fig{k // 4 + 1}{chr(65 + k % 4)}.{ext}",
                dpi=300,
                metadata={"Date": None} if ext == "svg" else {},
            )
        plt.close(f)
