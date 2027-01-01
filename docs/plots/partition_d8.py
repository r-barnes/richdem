import numpy as np
import richdem as rd

# Three tributaries meet along the bottom row.
flow = np.array(
    [[6, 7, 8, 8, 6, 7, 8, 6, 6, 7, 8]] * 5
    + [
        [5, 6, 8, 8, 6, 7, 8, 6, 6, 8, 1],
        [5, 5, 6, 8, 6, 7, 8, 6, 8, 1, 1],
        [5, 5, 5, 6, 6, 7, 8, 8, 1, 1, 1],
        [5, 5, 5, 5, 5, 0, 1, 1, 1, 1, 1],
    ],
    dtype=np.uint8,
)
basin = rd.min_max_partition_from_d8(flow, 3, return_labels=True)
gauge = (7, 3)
branch = rd.min_max_partition_from_d8(flow, 2, root=gauge, return_labels=True)
print(basin.partition_weights, branch.partition_weights)

# Draw the maps
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

ink = "#173853"
colors = ListedColormap(["#edf1f5", "#8bd8c8", "#f8c473", "#a7bdf8"])
offsets = [(0, 0), (0, -1), (-1, -1), (-1, 0), (-1, 1),
           (0, 1), (1, 1), (1, 0), (1, -1)]
fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), layout="constrained")
for ax, result, outlet, title in zip(
    axes, [basin, branch], [(8, 5), gauge], ["Whole basin", "Upstream of (7, 3)"]
):
    labels = result.labels
    ax.imshow(np.maximum(labels, 0), cmap=colors, vmin=0, vmax=3)
    for row, col in np.ndindex(flow.shape):
        if (row, col) == outlet:
            ax.scatter(col, row, s=125, color=ink, edgecolor="white", zorder=4)
            continue
        dy, dx = offsets[flow[row, col]]
        if not (dx or dy):
            continue
        color = ink if labels[row, col] > 0 else "#b7c3cd"
        ax.arrow(col - .23*dx, row - .23*dy, .46*dx, .46*dy,
                 width=.035, head_width=.19, head_length=.17,
                 color=color, length_includes_head=True)
    for u, v in result.cut_edges:
        y, x = np.unravel_index([u, v], flow.shape)
        dx, dy = np.diff(x)[0], np.diff(y)[0]
        for color, width in [("white", 7), ("#be3046", 4)]:
            ax.plot(x.mean() + np.array([-.3, .3])*dy,
                    y.mean() - np.array([-.3, .3])*dx,
                    color=color, lw=width, solid_capstyle="round")
    ax.set_title(title, loc="left", color=ink, weight="bold", fontsize=15, pad=12)
    ax.set_xticks(range(flow.shape[1]))
    ax.set_yticks(range(flow.shape[0]))
    ax.tick_params(length=0, colors=ink, labelsize=9)
    ax.spines[:].set_visible(False)
    ax.set_xlabel("Cells per part    " + "  /  ".join(map(str, result.partition_weights)),
                  color=ink, labelpad=10, weight="bold")
