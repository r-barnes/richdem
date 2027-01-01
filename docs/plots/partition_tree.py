import networkx as nx
from richdem import networkx as rdn

tree = nx.balanced_tree(2, 3)
nx.set_node_attributes(tree, {7: 6, 8: 5, 14: 3}, "load")
by_count = rdn.min_max_tree_partition(tree, 3)
by_load = rdn.min_max_tree_partition(tree, 3, node_weight="load")

def loads(parts):
    return sorted(sum(tree.nodes[v].get("load", 1) for v in p) for p in parts)

print(loads(by_count), loads(by_load))

# Draw the trees
import matplotlib.pyplot as plt

ink = "#173853"
colors = ["#8bd8c8", "#f8c473", "#a7bdf8"]
pos = {v: (v - 7, 0) for v in range(7, 15)}
for v in reversed(range(7)):
    x, y = pos[2*v + 1]
    pos[v] = ((x + pos[2*v + 2][0]) / 2, y + 1)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.7), layout="constrained")
for ax, parts, title in zip(axes, [by_count, by_load], ["Balance node count", "Balance load"]):
    group = {v: i for i, part in enumerate(parts) for v in part}
    for u, v in tree.edges:
        cut = group[u] != group[v]
        ax.plot(*zip(pos[u], pos[v]), color="#be3046" if cut else ink,
                lw=2, ls="--" if cut else "-", zorder=1)
    for v, (x, y) in pos.items():
        ax.scatter(x, y, s=540, color=colors[group[v]], edgecolor=ink, zorder=2)
        ax.text(x, y, str(tree.nodes[v].get("load", 1)), ha="center", va="center",
                color=ink, weight="bold", fontsize=12)
    ax.set_title(title, loc="left", weight="bold", color=ink, fontsize=15)
    ax.set(xlim=(-.5, 7.5), ylim=(-.95, 3.5))
    ax.text(3.5, -.75, "Peak load   " + str(max(loads(parts))),
            weight="bold", ha="center", color=ink, fontsize=12)
    ax.axis("off")
