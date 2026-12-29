"""One look for every figure of the evidence package: colours, sizes, names, saving. `python style.py` prints the check of the colours (colour-blind readers and grey print).

One colour for one meaning in all figures. Marks differ in shape and fill too, so no figure needs its colours to be read."""

from pathlib import Path

ORDERS, NOORD, ORDINARY, BASE = "#1f6fd6", "#e8a317", "#191919", "#a3a39d"        # PROP with orders; the same days without orders; ordinary days only; SB
WRONG = "#c92a2a"                                                               # a missing or false line, a customer at the wrong junction
GRAY, PALE = "#5f5f5c", "#c4c4bf"                                               # secondary text; service cables and grid
METHODS = {"PROP": dict(color=ORDERS, marker="o", label="PROP, days with orders"), "NOORD": dict(color=NOORD, marker="D", label="NOORD, the same days without orders"),
           "ordinary": dict(color=ORDINARY, marker="s", label="PROP, ordinary days only"), "SB": dict(color=BASE, marker="v", label="SB, ordinary days only")}
WIDTH = 7.16                                                                    # inches: a page of two columns
LETTERS = "ABCDEFGHIJ"


def begin():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .6, "axes.edgecolor": GRAY, "axes.axisbelow": True, "grid.color": "#e4e4e0", "grid.linewidth": .5, "xtick.major.size": 2, "ytick.major.size": 0,
                         "text.color": ORDINARY, "axes.labelcolor": ORDINARY, "xtick.color": GRAY, "ytick.color": GRAY, "pdf.fonttype": 42, "svg.hashsalt": "evidence"})
    return plt


def title(ax, tag, text):
    ax.set_title(f"({tag}) {text}", loc="left", fontsize=8, fontweight="bold", pad=4)


def save(fig, folder, name):
    """name.pdf (vector) and name.png (300 dpi), the same bytes at every run."""
    out = Path(folder)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out/f"{name}.pdf", metadata={"CreationDate": None})
    fig.savefig(out/f"{name}.png", dpi=300, metadata={"Software": None})


# ------------------------------------------------------------------ the check of the colours
CVD = dict(normal=((1, 0, 0), (0, 1, 0), (0, 0, 1)), protan=((.152286, 1.052583, -.204868), (.114503, .786281, .099216), (-.003882, -.048116, 1.051998)),        # Machado et al. 2009, full severity
           deutan=((.367322, .860646, -.227968), (.280085, .672501, .047413), (-.011820, .042940, .968881)), tritan=((1.255528, -.076749, -.178779), (-.078411, .930809, .147602), (.004733, .691367, .303900)))


def linear(c):
    return [v/12.92 if v <= .04045 else ((v+.055)/1.055)**2.4 for v in (int(c[i:i+2], 16)/255 for i in (1, 3, 5))]


def oklab(rgb):
    dot = lambda M, v: [sum(a*b for a, b in zip(r, v)) for r in M]
    lms = [max(v, 0)**(1/3) for v in dot(((.4122214708, .5363325363, .0514459929), (.2119034982, .6806995451, .1073969566), (.0883024619, .2817188376, .6299787005)), rgb)]
    return dot(((.2104542553, .7936177850, -.0040720468), (1.9779984951, -2.4285922050, .4505937099), (.0259040371, .7827717662, -.8086757660)), lms)


def check():
    """The smallest distance (OKLab x 100) between two of the colours for each kind of sight, and the lightness of each in grey."""
    C, out = dict(orders=ORDERS, noord=NOORD, ordinary=ORDINARY, sb=BASE, wrong=WRONG), {}
    for k, M in CVD.items():
        L = {n: oklab([min(max(sum(a*b for a, b in zip(r, linear(c))), 0), 1) for r in M]) for n, c in C.items()}
        out[k] = min((round(100*sum((x-y)**2 for x, y in zip(L[a], L[b]))**.5, 1), a, b) for i, a in enumerate(L) for b in list(L)[i+1:])
    grey = {n: round(100*oklab([sum(w*v for w, v in zip((.2126, .7152, .0722), linear(c)))]*3)[0]) for n, c in C.items()}
    contrast = {n: round(1.05/(sum(w*v for w, v in zip((.2126, .7152, .0722), linear(c)))+.05), 1) for n, c in C.items()}
    return out, grey, contrast


if __name__ == "__main__":
    d, g, c = check()
    print("smallest distance between two colours:", d)
    print("lightness in grey:", g)
    print("contrast with white:", c)
    assert min(v[0] for v in d.values()) >= 8 and min(c.values()) >= 2
