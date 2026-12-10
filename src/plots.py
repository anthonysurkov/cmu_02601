"""Plot the trade-off between catalytic efficiency and sequence retention."""
"""LLM-generated"""

from math import inf, isfinite

import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.axes import Axes
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.ticker import PercentFormatter


def plot_pareto_frontier(
    scan: dict[float, tuple[float, float, int]],
    *,
    ax: Axes | None = None,
) -> Axes:
    """Plot scan_tau results, maximizing efficiency shift and retention.

    Color indicates tau. The line and rings mark nondominated points.
    Nonfinite entries are omitted. Return the axes for display or saving.
    """
    points = [
        (shift, retained, tau)
        for tau, (shift, retained, _) in scan.items()
        if isfinite(tau) and isfinite(shift) and isfinite(retained)
    ]

    # At equal shift, check the highest retention first to handle ties.
    frontier = []
    best_retained = -inf
    for shift, retained, _ in sorted(points, reverse=True):
        if retained > best_retained:
            frontier.append((shift, retained))
            best_retained = retained

    with sns.axes_style("ticks"):
        if ax is None:
            _, ax = plt.subplots(figsize=(6, 4), layout="constrained")
        if points:
            shift, retained, tau = zip(*points)
            tau_norm = Normalize(0, 1)
            sns.scatterplot(
                x=shift, y=retained, hue=tau, hue_norm=tau_norm,
                palette="viridis", legend=False, ax=ax,
            )
            ax.plot(
                *zip(*frontier), color="0.25", linewidth=1,
                marker="o", markersize=9, markerfacecolor="none",
            )
            ax.figure.colorbar(
                ScalarMappable(norm=tau_norm, cmap="viridis"),
                ax=ax, label="Tau",
            )
        ax.set(
            xlabel="Mean catalytic efficiency shift",
            ylabel="Sequence space retained",
        )
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        sns.despine(ax=ax)
    return ax
