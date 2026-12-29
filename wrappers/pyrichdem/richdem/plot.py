"""Plotting. Requires matplotlib."""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence, Tuple

import numpy as np


def show(
    grid: np.ndarray,
    nodata: Optional[float] = None,
    ignore: Sequence[float] = (),
    cmap: str = "gray",
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
    zoom: Optional[Tuple[float, float, float, float]] = None,
    zoom_colour: str = "red",
    zoom_loc: str = "upper right",
    axes: bool = True,
    figsize: Tuple[float, float] = (4, 4),
    block: bool = True,
) -> Dict[str, float]:
    """Plot a grid along with a colour bar.

    Args:
        grid: Two-dimensional array to plot
        nodata: Value of cells to leave blank. NaN cells are always blank.
        ignore: Values of any other cells to leave blank
        cmap: Name of a matplotlib colour map
        vmin: Value at the bottom of the colour map. If None, this is the 2nd
            percentile of the grid.
        vmax: Value at the top of the colour map. If None, this is the 98th
            percentile of the grid.
        zoom: Region to magnify in an inset plot: ``(xmin, xmax, ymin, ymax)``
        zoom_colour: Colour of the inset's border
        zoom_loc: Location of the inset, as for a matplotlib legend
        axes: Whether to draw the axes
        figsize: Width and height of the figure in inches
        block: Whether to display the figure immediately

    Returns:
        The ``vmin`` and ``vmax`` used. Pass these to another call so that two
        plots can be compared.
    """
    try:
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
        from mpl_toolkits.axes_grid1.inset_locator import inset_axes
    except ImportError as err:
        raise ImportError("Plotting requires matplotlib!") from err

    display = np.array(grid, dtype=np.float64)
    if display.ndim != 2:
        raise ValueError("The grid must have two dimensions!")
    for value in (*ignore, *(() if nodata is None else (nodata,))):
        display[np.asarray(grid) == value] = np.nan

    if vmin is None:
        vmin = float(np.nanpercentile(display, 2))
    if vmax is None:
        vmax = float(np.nanpercentile(display, 98))

    style: Dict[str, Any] = dict(vmin=vmin, vmax=vmax, cmap=cmap)
    fig, (ax, cax) = plt.subplots(
        ncols=2, figsize=figsize, gridspec_kw={"width_ratios": [1, 0.05]}
    )
    image = ax.imshow(display, **style)
    fig.colorbar(image, cax=cax)
    fig.tight_layout()

    if zoom is not None:
        xmin, xmax, ymin, ymax = zoom
        ax.add_patch(
            Rectangle(
                (xmin, ymin),
                xmax - xmin,
                ymax - ymin,
                facecolor="none",
                edgecolor=zoom_colour,
                lw=2,
            )
        )
        inset = inset_axes(ax, width="35%", height="35%", loc=zoom_loc, borderpad=0)
        inset.imshow(display, **style)
        inset.set_xlim(xmin, xmax)
        inset.set_ylim(ymax, ymin)
        inset.set_xticks([])
        inset.set_yticks([])
        for spine in inset.spines.values():
            spine.set(color=zoom_colour, lw=2)

    if not axes:
        ax.axis("off")
    if block:
        plt.show()
    return {"vmin": vmin, "vmax": vmax}
