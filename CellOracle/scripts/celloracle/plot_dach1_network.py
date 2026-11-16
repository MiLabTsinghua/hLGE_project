from __future__ import annotations

import argparse
import pickle
import zlib
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch


CENTER = "DACH1"
MAX_HOPS = 3
DEG_CUTOFF = 0.05
LINK_P_CUTOFF = 0.001
MAX_EDGES_PER_STATE = 10_000
TOP_K_PER_DIRECTION_PER_HOP = 5

UP_COLOR = "#23865F"
DOWN_COLOR = "#347EAA"
CONNECTOR_COLOR = "#D8DEE2"
NODE_EDGE = "#697780"
EDGE_COLOR = "#66727A"
CENTER_COLOR = "#E31A1C"


def load_link_dict(path: Path) -> dict[str, pd.DataFrame]:
    # This is the project's own CellOracle HDF5 output, encoded with zlib+pickle.
    with h5py.File(path, "r") as h5:
        return pickle.loads(zlib.decompress(h5["&links_dict"][:].tobytes()))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--links", type=Path, required=True)
    parser.add_argument("--effect-table", type=Path, required=True)
    parser.add_argument("--overlap-table", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    links_by_state = load_link_dict(args.links)
    per_state = []
    for state, df in links_by_state.items():
        keep = df.loc[df["p"].lt(LINK_P_CUTOFF)].sort_values("coef_abs", ascending=False).head(MAX_EDGES_PER_STATE).copy()
        keep["state"] = state
        per_state.append(keep[["source", "target", "coef_mean", "coef_abs", "p", "state"]])
    link_rows = pd.concat(per_state, ignore_index=True)
    edges = (
        link_rows.groupby(["source", "target"], as_index=False)
        .agg(
            support_n=("state", "nunique"),
            supporting_states=("state", lambda x: "|".join(sorted(set(x)))),
            mean_abs_coef=("coef_abs", "mean"),
            mean_coef=("coef_mean", "mean"),
            min_p=("p", "min"),
        )
    )

    overlap = pd.read_csv(args.overlap_table, sep="\t")
    overlap = overlap.loc[overlap["DEG_p_adj_cutoff"].eq(DEG_CUTOFF)].copy()
    overlap["ko_direction"] = overlap["KO_direction"].map({
        "Upregulated after DACH1 KO": "Up",
        "Downregulated after DACH1 KO": "Down",
    })
    overlap["deg_direction"] = overlap["pooled_DEG_direction"].map({
        "Striosome-enriched DEG": "Striosome-high",
        "Matrix-enriched DEG": "Matrix-high",
    })
    if overlap[["ko_direction", "deg_direction"]].isna().any().any():
        raise ValueError("Unexpected labels in the final overlap table")
    overlap["expected_S_to_M"] = (
        ((overlap["ko_direction"] == "Up") & (overlap["deg_direction"] == "Matrix-high"))
        | ((overlap["ko_direction"] == "Down") & (overlap["deg_direction"] == "Striosome-high"))
    )
    # The selected main-analysis intersections should assign each gene to one category.
    if overlap["gene"].duplicated().any():
        dup = overlap.loc[overlap["gene"].duplicated(False), "gene"].tolist()
        raise ValueError(f"Genes occur in multiple main-analysis intersection classes: {dup[:10]}")

    effects = pd.read_csv(args.effect_table, sep="\t", usecols=["gene", "mean_delta"])
    overlap = overlap.merge(effects, on="gene", how="left", validate="one_to_one")

    graph = nx.DiGraph()
    graph.add_edges_from(edges[["source", "target"]].itertuples(index=False, name=None))
    if CENTER not in graph:
        raise ValueError("DACH1 is absent from the filtered CellOracle GRN")
    distances = nx.single_source_shortest_path_length(graph, CENTER, cutoff=MAX_HOPS)

    overlap["hop"] = overlap["gene"].map(distances)
    overlap["reachable_within_3_hops"] = overlap["hop"].between(1, MAX_HOPS)
    overlap["mean_delta_matches_direction"] = (
        ((overlap["ko_direction"] == "Up") & overlap["mean_delta"].gt(0))
        | ((overlap["ko_direction"] == "Down") & overlap["mean_delta"].lt(0))
    )
    overlap["selected_for_plot"] = False
    overlap["selection_rank"] = pd.NA
    for hop in range(1, MAX_HOPS + 1):
        for direction in ("Up", "Down"):
            candidates = overlap.loc[
                overlap["hop"].eq(hop)
                & overlap["ko_direction"].eq(direction)
                & overlap["mean_delta_matches_direction"]
                & overlap["mean_delta"].notna()
            ].sort_values("mean_delta", ascending=(direction == "Down"))
            chosen = candidates.head(TOP_K_PER_DIRECTION_PER_HOP)
            overlap.loc[chosen.index, "selected_for_plot"] = True
            overlap.loc[chosen.index, "selection_rank"] = range(1, len(chosen) + 1)

    selected_overlap = overlap.loc[overlap["selected_for_plot"]].copy()
    reachable = selected_overlap.set_index("gene").to_dict("index")
    unreachable = overlap.loc[~overlap["reachable_within_3_hops"]].copy()
    overlap.to_csv(output_dir / "DACH1_overlap_network_top5_per_hop_selection_audit.tsv", sep="\t", index=False)
    selected_overlap.to_csv(output_dir / "DACH1_overlap_network_top5_per_hop_selected_targets.tsv", sep="\t", index=False)
    unreachable.to_csv(output_dir / "DACH1_overlap_network_targets_not_reachable_within_3_hops.tsv", sep="\t", index=False)

    # Keep one deterministic shortest path to each reachable overlap target.
    selected_edges: set[tuple[str, str]] = set()
    selected_nodes = {CENTER}
    for target in sorted(reachable):
        path = nx.shortest_path(graph, CENTER, target)
        selected_nodes.update(path)
        selected_edges.update(zip(path[:-1], path[1:]))

    # Preserve all filtered, outward-facing links among the selected path/target nodes.
    for row in edges.itertuples(index=False):
        if (
            row.source in selected_nodes
            and row.target in selected_nodes
            and distances.get(row.target) == distances.get(row.source, -10) + 1
            and distances.get(row.target, MAX_HOPS + 1) <= MAX_HOPS
        ):
            selected_edges.add((row.source, row.target))

    selected_edge_df = edges.set_index(["source", "target"]).loc[sorted(selected_edges)].reset_index()
    selected_edge_df["source_hop"] = selected_edge_df["source"].map(distances)
    selected_edge_df["target_hop"] = selected_edge_df["target"].map(distances)
    node_rows = []
    for gene in sorted(selected_nodes, key=lambda g: (distances.get(g, 99), g)):
        row = {
            "gene": gene,
            "hop": distances[gene],
            "node_role": "overlap_target" if gene in reachable else ("DACH1_center" if gene == CENTER else "connector"),
            "ko_direction": "",
            "deg_direction": "",
            "expected_S_to_M": "",
        }
        if gene in reachable:
            meta = reachable[gene]
            row.update({
                "ko_direction": meta["ko_direction"],
                "deg_direction": meta["deg_direction"],
                "expected_S_to_M": bool(meta["expected_S_to_M"]),
            })
        node_rows.append(row)
    node_df = pd.DataFrame(node_rows)
    node_df.to_csv(output_dir / "DACH1_overlap_network_top5_per_hop_nodes.tsv", sep="\t", index=False)
    selected_edge_df.to_csv(output_dir / "DACH1_overlap_network_top5_per_hop_edges.tsv", sep="\t", index=False)

    # Give each gene a stable shortest-path parent, then distribute each hop
    # around a compact concentric layout as in the provided reference figure.
    parent = {}
    queue = [CENTER]
    seen = {CENTER}
    while queue:
        u = queue.pop(0)
        for v in sorted(graph.successors(u)):
            if v in selected_nodes and v not in seen and distances.get(v) == distances[u] + 1:
                parent[v] = u
                seen.add(v)
                queue.append(v)

    group_rank = {("Up", "Striosome-high"): 0, ("Up", "Matrix-high"): 1,
                  ("Down", "Striosome-high"): 2, ("Down", "Matrix-high"): 3}
    angle_by_node = {CENTER: -np.pi / 2}
    pos = {CENTER: (0.0, 0.0)}
    radii = {1: 2.0, 2: 4.0, 3: 6.0}
    for hop in range(1, MAX_HOPS + 1):
        layer = [g for g in selected_nodes if distances.get(g) == hop]
        def sort_key(g: str):
            p = parent.get(g, CENTER)
            meta = reachable.get(g, {})
            return (angle_by_node.get(p, -np.pi / 2),
                    group_rank.get((meta.get("ko_direction"), meta.get("deg_direction")), 4), g)
        layer.sort(key=sort_key)
        for i, gene in enumerate(layer):
            angle = -np.pi / 2 + 2 * np.pi * i / max(1, len(layer))
            angle_by_node[gene] = angle
            pos[gene] = (radii[hop] * np.cos(angle), radii[hop] * np.sin(angle))

    if set(reachable) - set(node_df.loc[node_df["node_role"].eq("overlap_target"), "gene"]):
        raise AssertionError("Some reachable overlap targets were omitted from the graph")
    if not selected_edges or any(u not in selected_nodes or v not in selected_nodes for u, v in selected_edges):
        raise AssertionError("Selected edges are not contained in the plotted node set")

    fig, ax = plt.subplots(figsize=(13, 15.5))
    for hop in range(1, MAX_HOPS + 1):
        ax.add_patch(Circle((0, 0), radii[hop], fill=False, lw=0.8,
                            ls=(0, (1.5, 3.5)), color="#D9E1E6", zorder=0))

    edge_meta = selected_edge_df.set_index(["source", "target"]).to_dict("index")
    for source, target in sorted(selected_edges):
        data = edge_meta[(source, target)]
        reciprocal = (target, source) in selected_edges
        rad = (0.11 if source < target else -0.11) if reciprocal else 0.0
        support = data["support_n"]
        patch = FancyArrowPatch(
            pos[source], pos[target], arrowstyle="-|>", mutation_scale=16.0,
            linewidth=0.85 + 0.21 * support, color=EDGE_COLOR,
            alpha=0.30 + 0.045 * support,
            connectionstyle=f"arc3,rad={rad}", shrinkA=11, shrinkB=12, zorder=1,
        )
        ax.add_patch(patch)

    for gene in sorted(selected_nodes):
        x, y = pos[gene]
        if gene == CENTER:
            ax.scatter([x], [y], s=2500, c=CENTER_COLOR, edgecolors="#A90F16", linewidths=1.8, zorder=4)
            ax.text(x, y, gene, color="white", fontsize=16, fontweight="bold", ha="center", va="center", zorder=5)
            continue
        if gene not in reachable:
            fill = CONNECTOR_COLOR
            size = 360
            label_color = "#34424A"
        else:
            meta = reachable[gene]
            fill = UP_COLOR if meta["ko_direction"] == "Up" else DOWN_COLOR
            size = 500
            label_color = "#34424A"
        ax.scatter([x], [y], s=size, c=fill, edgecolors=NODE_EDGE, linewidths=1.3, zorder=3)
        # Horizontal labels, offset away from the network center like the reference.
        ha = "left" if x >= 0 else "right"
        va = "bottom" if y >= 0 else "top"
        ax.annotate(
            gene, xy=(x, y), xytext=(13 if x >= 0 else -13, 7 if y >= 0 else -7),
            textcoords="offset points", ha=ha, va=va, fontsize=9.5,
            color=label_color, zorder=5,
        )

    legend = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=CENTER_COLOR,
               markeredgecolor="#A90F16", markersize=9, label="DACH1 virtual KO"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=UP_COLOR,
               markeredgecolor=NODE_EDGE, markersize=8, label="Predicted up"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=DOWN_COLOR,
               markeredgecolor=NODE_EDGE, markersize=8, label="Predicted down"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=CONNECTOR_COLOR,
               markeredgecolor=NODE_EDGE, markersize=8, label="Path connector"),
        Line2D([0, 1], [0, 0], color=EDGE_COLOR, linewidth=1.8,
               marker=">", markevery=[1], markersize=8, label="Directed GRN edge"),
    ]
    expected_n = int(selected_overlap["expected_S_to_M"].sum())
    opposite_n = len(selected_overlap) - expected_n
    by_hop = selected_overlap.groupby(["hop", "ko_direction"]).size().to_dict()
    hop_counts = ", ".join(
        f"{h}-hop U{by_hop.get((h, 'Up'), 0)}/D{by_hop.get((h, 'Down'), 0)}"
        for h in range(1, MAX_HOPS + 1)
    )
    fig.suptitle("DACH1 perturbation network: three-hop view", y=0.975,
                 fontsize=22, fontweight="bold")
    fig.text(0.5, 0.938,
             "All selected links shown • edge width/opacity reflect support across 8 MSN-state GRNs",
             ha="center", va="center", fontsize=12.5, color="#59666F")
    ax.set_xlim(-7.0, 7.0)
    ax.set_ylim(-7.0, 7.0)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_position([0.04, 0.12, 0.92, 0.78])
    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.5, 0.065),
               frameon=False, fontsize=10.5, ncol=5, columnspacing=1.5,
               handlelength=2.3, handletextpad=0.5)
    fig.text(0.5, 0.022,
             "ALL MSN, nprop=3 • node colors show sign of mean predicted delta, not statistical significance",
             ha="center", va="center", fontsize=10.5, color="#59666F")
    png = output_dir / "DACH1_significant_KO_DEG_overlap_network_top5_per_direction_per_hop.png"
    pdf = output_dir / "DACH1_significant_KO_DEG_overlap_network_top5_per_direction_per_hop.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    summary = (
        f"DEG p_adj cutoff: {DEG_CUTOFF}\n"
        f"CellOracle significant direction sets: ALL-MSN nprop=3; significant sign-test q<0.05 (as recorded in final overlap input).\n"
        f"Pooled DEG definition: merged D1/D2 MSN striosome vs matrix; positive log2FC = striosome-enriched; full DEG sets, no top-200 truncation.\n"
        f"Overlap target records: {len(overlap)}; reachable within <=3 hops: {int(overlap['reachable_within_3_hops'].sum())}; not reachable within <=3 hops: {len(unreachable)}.\n"
        f"Plot selection: up to top {TOP_K_PER_DIRECTION_PER_HOP} direction-consistent mean_delta targets per KO direction per hop; selected targets: {len(selected_overlap)}.\n"
        f"Direction-consistent intersections: {expected_n}; opposite-direction intersections: {opposite_n}.\n"
        f"Plotted nodes: {len(node_df)} (including DACH1 and connector genes); plotted directed edges: {len(selected_edge_df)}.\n"
        f"GRN filter: p<{LINK_P_CUTOFF}; top {MAX_EDGES_PER_STATE} coef_abs links/state; union of {len(links_by_state)} MSN states.\n"
        "Figure style follows the provided three-hop reference: KO-up targets green, KO-down targets blue, path connectors gray, and edges gray with width/opacity indicating support across states.\n"
        f"Selected targets per hop/direction (U=up, D=down): {hop_counts}; {expected_n} expected / {opposite_n} opposite-direction intersections are retained in the accompanying tables, not encoded by extra plot markers.\n"
        "The graph is a pooled network-level summary; combined paths need not all occur end-to-end within one individual state.\n"
    )
    (output_dir / "README_top5_per_hop.txt").write_text(summary, encoding="utf-8")
    print(summary)
    print(f"PNG: {png}\nPDF: {pdf}")


if __name__ == "__main__":
    main()
