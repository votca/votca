"""Colours shared by the plots and the 3D view."""

SERIES = ["#2a6fbb", "#d1603d", "#2e8b6b", "#8a5bb0", "#b8860b", "#4f5d75"]
POSITIVE, NEGATIVE = "#2a6fbb", "#d1603d"
INK, MUTED, GRID = "#22262b", "#6b7280", "#e3e6ea"


def clean_axes(ax) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#9aa1ab")
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
