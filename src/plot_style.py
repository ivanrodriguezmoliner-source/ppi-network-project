"""Common look of all figures."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from config import FIGURES

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
GREY, LIGHT, INK = "#8a8984", "#d9d8d3", "#0b0b0b"
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": GREY, "axes.grid": True,
    "grid.color": "#ecebe7", "axes.axisbelow": True, "legend.frameon": False,
    "svg.hashsalt": "ppi", "pdf.fonttype": 42})


def save(fig, name):
    fig.savefig(FIGURES / f"{name}.png", dpi=200, bbox_inches="tight")
    fig.savefig(FIGURES / f"{name}.pdf", bbox_inches="tight",
                metadata={"CreationDate": None})
    plt.close(fig)


def annotate(ax, x, y, text, dx=5, dy=4, **kw):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                fontsize=8, color=INK, **kw)
