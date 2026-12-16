import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import os
import seaborn as sns
import math
import matplotlib.cm as cm
import random
from collections import defaultdict
from matplotlib.patches import Patch

# medians from all generations, limit displayed graph
DISPLAY_MAX_GENERATION = 151


def rearrange_adjacent(sorted_arr):
    n = len(sorted_arr)
    result = [None] * n
    mid = n // 2
    result[::2] = sorted_arr[:mid]
    result[1::2] = sorted_arr[mid:]
    return result


def mHstr(motif_holder):
    m_h = []
    for motif in motif_holder:
        motif_id = f"{motif}_{motif_holder[motif]}"
        m_h.append(motif_id)
    return m_h


# Create graph and add edges with weights

allowed_motifs = set(
    [
        "BACH2",
        "NFE2",
        "SOX2",
        "FOXC1",
        "RFX6",
        "FOXD3",
        "FOXA2",
        "SOX10",
        "MAFB",
        "RFX3",
        "ZIC3",
        "PO2F2",
        "MAFK",
        "ZBT17",
        "PO5F1",
        "NANOG",
        "LEF1",
        "PO3F1",
        "SOX3",
        "MAFG",
        "NF2L2",
        "SOX9",
        "BACH1",
        "PO2F1",
        "RFX2",
        "ZIC2",
        "RFX1",
        "NR5A2",
        "SOX4",
        "MAFF",
        "CTCF",
        "CTCFL",
        "None",
    ]
)

allowed_motifs = set(["SOX2", "POU5F1", "NANOG", "BACH2", "CTCF", "ZIC3", "LEF1", "POU2F2", "POU3F1", "POU2F1", "None"])


def net_x(graphing_obj, node_scores, motif_sizes, generations, motif_appears_in_replicates):
    unique_motifs = set()
    G = nx.Graph()
    G.add_nodes_from(node for node in node_scores if 0 <= generations[node] <= DISPLAY_MAX_GENERATION)
    if not G:
        raise ValueError("No motif nodes have a full-data median generation within the display range.")

    # Add edges based on the graphing object
    for new_motif in graphing_obj:
        for old_motif in graphing_obj[new_motif]:
            if new_motif not in G or old_motif not in G:
                continue
            if node_scores[new_motif] < 1500000 and node_scores[old_motif] < 15000000:
                # graphing_obj[new_motif][old_motif] > 40 or
                # if graphing_obj[new_motif][old_motif] > 40:
                if new_motif.split(" ")[0] in allowed_motifs and old_motif.split(" ")[0] in allowed_motifs:
                    unique_motifs.add(old_motif.split("_")[0])
                    unique_motifs.add(new_motif.split("_")[0])
                    G.add_edge(
                        new_motif,
                        old_motif,
                        # Keep edge weights as distinct replicates across both directions/survivors.
                        weight=len(
                            graphing_obj[new_motif][old_motif] | graphing_obj.get(old_motif, {}).get(new_motif, set())
                        ),
                    )
    print(unique_motifs)
    # Extract weights for normalization
    weights = [d["weight"] for (u, v, d) in G.edges(data=True)]
    # weights = np.sqrt(weights)

    min_alpha, max_alpha = 0.1, 1.0
    # sys.exit()
    norm_weights = [(weight) / (40) * (max_alpha - min_alpha) + min_alpha for weight in weights]

    # Extract node scores for normalization
    scores = [node_scores[node] for node in G.nodes()]
    score_norm = plt.Normalize(vmin=0, vmax=180)  # Same fixed odds-ratio scale as Figure 3B.
    norm_scores = score_norm(scores)

    # Generate colors based on normalized scores
    motif_cmap = sns.color_palette() + [(0, 0, 0, 0.9)]
    cmap = cm.get_cmap("Spectral_r")
    colors = cmap(norm_scores)

    list_unique = ["SOX2", "POU5F1", "NANOG", "BACH2", "CTCF", "ZIC3", "LEF1", "POU2F2", "POU3F1", "POU2F1", "None"]
    palette_big = sns.color_palette("hls", 24)
    palette_small = sns.color_palette("hls", 7)
    motif_color_map = {
        "POU5F1": palette_big[0],
        "SOX2": palette_big[1],
        "NANOG": palette_big[2],
        "BACH2": palette_big[18],
        "LEF1": palette_big[16],
        "ZIC3": palette_small[2],
        "CTCF": palette_small[4],
        "POU2F2": palette_big[11],
        "POU3F1": palette_big[12],
        "POU2F1": palette_big[13],
        "None": (0, 0, 0, 0.9),
    }

    motif_node_colors = []
    # print(colors)
    # sys.exit()
    for node in G.nodes():
        motif_node_colors.append(motif_color_map[node.split(" ")[0]])
    # Determine node sizes based on motif sizes
    sizes = [motif_appears_in_replicates[node] for node in G.nodes()]
    min_size, max_size = 100, 1000  # You can adjust these values as needed

    # Fixed 1-40 replicate scale keeps the graph and legend comparable.
    def replicate_node_size(count):
        return min_size + (count - 1) / 39 * (max_size - min_size)

    norm_sizes = [replicate_node_size(size) for size in sizes]
    print(norm_sizes)
    # Map nodes to their colors for edge coloring
    node_color_map = {node: motif_color_map[node.split(" ")[0]] for i, node in enumerate(G.nodes())}
    # node_color_map = {node: colors[i] for i, node in enumerate(G.nodes())}
    # Draw the graph
    pos = nx.spring_layout(G, seed=7)  # positions for all nodes - seed for reproducibility

    # Adjust positions based on generations
    gen_values = [generations[node] for node in G.nodes()]
    print(min(gen_values), max(gen_values))
    norm_gens = np.array(gen_values) - min([0])
    print(len(pos))
    node_pos = {
        "SOX2": 1 - 0.5,
        "POU5F1": 2,
        "NANOG": 3 + 0.5,
        "CTCF": -3,
        "ZIC3": -2,
        "LEF1": -1,
        "POU2F2": 5,
        "POU3F1": 6,
        "POU2F1": 7,
        "BACH2": 8,
        "None": 5,
    }

    counts = defaultdict(int)

    spacing = 0  # controls how far apart duplicates are

    for node in pos:
        node_select = node.split(" ")[0]

        base = node_pos.get(node_select, 0) * 5

        # increment count for this TF
        counts[node_select] += 1
        idx = counts[node_select] - 1

        # center duplicates around base (instead of drifting upward)
        offset = (idx - (counts[node_select] - 1) / 2) * spacing

        ord_num = base + offset

        pos[node][1] = ord_num
        pos[node][0] = norm_gens[list(G.nodes()).index(node)]

    min_dist = 15  # minimum allowed distance between nodes
    iterations = 100

    nodes = list(pos.keys())

    for _ in range(iterations):
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                n1, n2 = nodes[i], nodes[j]

                x1, y1 = pos[n1]
                x2, y2 = pos[n2]

                dx = x2 - x1
                dy = y2 - y1
                dist = math.sqrt(dx * dx + dy * dy)

                if dist < min_dist and dist > 0:
                    # push apart
                    push = (min_dist - dist) / 2

                    # dx_norm = dx / dist
                    dy_norm = dy / dist

                    pos[n1][1] -= dy_norm * push
                    pos[n2][1] += dy_norm * push

    sorted_nodes = sorted(G.nodes(), key=lambda node: pos[node][0])
    # for sorted_nodes
    print(motif_node_colors)
    nx.draw_networkx_nodes(
        G, pos, node_size=norm_sizes, node_color=colors, edgecolors=motif_node_colors, linewidths=3, cmap="viridis"
    )
    for (u, v, d), alpha in zip(G.edges(data=True), norm_weights):
        mixed_color = (np.array(node_color_map[u])[:3] + np.array(node_color_map[v])[:3]) / 2
        if node_color_map[u][0] == 0:
            mixed_color = (0, 0, 0)
        print(alpha)
        nx.draw_networkx_edges(
            G, pos, edgelist=[(u, v)], width=int(alpha * 10), alpha=min([0.8, alpha]), edge_color=[mixed_color]
        )

    labels = {node: "None" if node.split(" ")[0] == "None" else node.split(" ")[1].strip("()") for node in G.nodes()}

    label_artists = nx.draw_networkx_labels(G, pos, labels=labels, font_size=13, font_family="sans-serif")
    for node, label in label_artists.items():
        if node.split(" ")[0] == "None":
            label.set_fontsize(9)

    # Draw edge labels
    edge_labels = nx.get_edge_attributes(G, "weight")
    # nx.draw_networkx_edge_labels(G, pos, edge_labels, font_size=4)
    sm = plt.cm.ScalarMappable(cmap="Spectral_r", norm=score_norm)
    sm.set_array([])  # Only needed for ScalarMappable
    plt.colorbar(sm, ax=plt.gca(), label="Odds Ratio")
    # Display the plot
    ax = plt.gca()
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines["bottom"].set_linewidth(1.5)
    ax.spines["left"].set_linewidth(1.5)
    ax.tick_params(axis="both", width=2, bottom=True, labelbottom=True)
    ax.margins(0.08)
    # Pad the frame for complete node circles; node medians are filtered to the display limit above.
    x_padding = 0.08 * DISPLAY_MAX_GENERATION
    plt.xlim(-x_padding, DISPLAY_MAX_GENERATION + x_padding)
    plt.xticks(np.arange(0, DISPLAY_MAX_GENERATION + 1, 25))
    plt.xlabel("Generation Number")
    # plt.axis("off")
    # Reserve a separate legend column so none of the keys cover the network.
    fig = plt.gcf()
    fig.set_size_inches(10, 7, forward=True)
    plt.tight_layout(rect=(0.24, 0, 1, 1))
    legend_ax = fig.add_axes([0.02, 0.10, 0.20, 0.84])
    legend_ax.set_axis_off()
    visible_motifs = {node.split(" ")[0] for node in G.nodes()}
    legend_order = ["SOX2", "POU5F1", "NANOG", "POU2F1", "ZIC3", "CTCF", "LEF1", "BACH2", "POU2F2", "POU3F1", "None"]
    legend_order = [motif for motif in legend_order if motif in visible_motifs]
    legend_ax.legend(
        handles=[Patch(facecolor=motif_color_map[motif], label=motif) for motif in legend_order],
        title="Motifs",
        loc="upper left",
        fontsize=9,
        title_fontsize=10,
        frameon=True,
        borderaxespad=0,
        handlelength=1.4,
        labelspacing=0.35,
    )
    replicate_heading_y = 0.80 - 0.035 * len(legend_order)
    legend_ax.text(0.0, replicate_heading_y, "Replicates", va="center", fontsize=11, transform=legend_ax.transAxes)
    for count, offset in zip([40, 20, 10], [0.12, 0.25, 0.38]):
        y = replicate_heading_y - offset
        alpha = count / 40 * (max_alpha - min_alpha) + min_alpha
        legend_ax.plot(
            [0.15, 0.60],
            [y, y],
            color="black",
            linewidth=int(alpha * 10),
            alpha=min(0.8, alpha),
            solid_capstyle="butt",
            transform=legend_ax.transAxes,
        )
        legend_ax.scatter(
            [0.15],
            [y],
            s=replicate_node_size(count),
            facecolors="black",
            edgecolors="black",
            linewidths=1.5,
            transform=legend_ax.transAxes,
            zorder=3,
            clip_on=False,
        )
        legend_ax.text(0.73, y, str(count), va="center", fontsize=10, transform=legend_ax.transAxes)
    plt.sca(ax)
    plt.savefig("../figures/S7A_networkx.svg", format="svg")
    plt.show()


bed_lines = []
gen_add = 0
survivors = 4
line_seq_holder = {}


tsv_lines = []
# INSIDE_256_g117.out
with open("../data/INSIDE_jun13.txt") as file:
    current_stat = 0
    gen_tracker = {}
    replicates_mean = {}
    itr = -1
    first_lines = True
    for line in file:
        line = line.strip()
        if "NEW_FILE" in line:
            gen_add += 1

        if "" not in line:
            continue

        if "Gen:" not in line:
            continue
        itr += 1
        surv_num = (itr % survivors) + 1
        cell = line.split("\t")
        cell[0] = "G" + str(int(cell[0].split("Gen:")[-1]) + gen_add)
        current_stat += float(cell[3])
        cell[1] += "_" + str(surv_num)
        if cell[1] not in line_seq_holder:
            line_seq_holder[cell[1]] = {}
        if cell[0] not in line_seq_holder[cell[1]]:
            line_seq_holder[cell[1]][cell[0]] = []
        line_seq_holder[cell[1]][cell[0]].append((cell[2], cell[3]))
# print(line_seq_holder)
with open("../data/INSIDE_40_definitive/fimo.tsv") as file:
    for line in file:
        cell = line.split("\t")
        if cell[0] != "motif_id" and len(cell) > 5:
            i_line, gen, surv_rep, score = cell[2].split("_")
            # chr_n = ord(i_line[-1]) - ord("a") + 1
            chr_n = i_line.split("rep")[-1]
            chrom = f"chr{chr_n}"
            gen_n = int(gen.split("G")[-1])
            # print(cell)
            if float(cell[-3]) < 10**-6:
                # print(cell[0].split("_")[0])
                cell[0] = cell[0].split("_")[0] + "_" + score
                motif, score = cell[0].split("_")
                b_line = "\t".join([chrom, cell[3], cell[4], cell[0], "1", cell[5]]) + "\n"
                line_name = i_line + "_" + surv_rep
                m_pos = int((int(cell[3]) + int(cell[4])) / 2)
                # print(motif)

                if motif.replace("PO", "POU") in allowed_motifs:
                    line_seq_holder[line_name][gen].append((motif, m_pos))
                # print(line_seq_holder[line_name][gen])
                # bed_lines.append(b_line)

violin_dict = {}
color_motif = {}
clrs = sns.color_palette("deep", 10) + sns.color_palette("husl", 191)
clr_i = 0
graphing_obj = {}
node_scores = {}
generations = {}
motif_appears_in_replicates = {}
for line in line_seq_holder:
    if line.split("_")[-1] in {"1", "2", "3", "4"}:  # Same survivor pool as Figure 3B.
        old_motifs = set()
        for gen in line_seq_holder[line]:
            gen_num = int(gen.replace("G", ""))
            last_gen = f"G{gen_num-1}"
            if gen_num > 1:
                try:
                    # print(gen)
                    score = math.sqrt(float(line_seq_holder[line][gen][0][1]))
                    last_score = math.sqrt(float(line_seq_holder[line][last_gen][0][1]))
                    seq = line_seq_holder[line][gen][0][0]
                    # Figure 3B: unique positional hits, and events for factors with a new hit.
                    motifs = set(line_seq_holder[line][gen][1:])
                    last_motifs = set(line_seq_holder[line][last_gen][1:])
                    good_new_motifs = {motif.replace("PO", "POU") for motif, m_pos in motifs - last_motifs}

                    # print(gen, score, motifs)
                    motif_holder = {}
                    # print(motifs)
                    if len(motifs) == 0:
                        motifs.add(("None", 0))
                        if "None (1)" not in old_motifs:
                            good_new_motifs.add("None")  # Preserve the graph's no-motif state.
                    # print(gen, len(motifs), motifs)
                    for motif, m_pos in motifs:
                        motif = motif.replace("PO", "POU")
                        if motif not in motif_holder:
                            motif_holder[motif] = 0
                        motif_holder[motif] += 1
                    motifs = set()
                    for motif in motif_holder:
                        motif_id = f"{motif} ({motif_holder[motif]})"
                        if motif_id not in motif_appears_in_replicates:
                            motif_appears_in_replicates[motif_id] = set()
                        motif_appears_in_replicates[motif_id].add(
                            line.rsplit("_", 1)[0]
                        )  # Distinct samples across survivors.

                        """
                        if motif_id not in node_scores:
                            node_scores[motif_id] = []
                        node_scores[motif_id].append(score)
                        """
                        motifs.add(motif_id)
                    if motifs:
                        new_motifs = {motif for motif in motifs if motif.split(" (")[0] in good_new_motifs}
                        if len(new_motifs) != 0:
                            # for motif in new_motifs:
                            for motif in new_motifs:
                                # print(motif)
                                if motif not in node_scores:
                                    node_scores[motif] = []
                                node_scores[motif].append(score)
                                if motif not in generations:
                                    generations[motif] = []
                                generations[motif].append(gen_num)
                                if motif not in graphing_obj:
                                    graphing_obj[motif] = {}
                                for o_motif in old_motifs:
                                    if o_motif == motif:
                                        continue  # A new position at the same count is not a graph self-edge.
                                    if o_motif not in graphing_obj[motif]:
                                        graphing_obj[motif][o_motif] = set()
                                    graphing_obj[motif][o_motif].add(line.rsplit("_", 1)[0])
                            # print(gen, old_motifs, motifs)

                    old_motifs = motifs
                except Exception as exc:
                    raise RuntimeError(f"Could not process {line}, {gen}") from exc
print(graphing_obj)

motif_sizes = {}
for node in node_scores:
    if node not in generations:
        generations[node] = -1
    generations[node] = np.median(generations[node])
    node_scores[node] = np.median(node_scores[node])
    motif_sizes[node] = (int(node.split("(")[-1].split(")")[0]) * 100) ** 3
    # print(node, len(motif_appears_in_replicates[node]))
    motif_appears_in_replicates[node] = len(motif_appears_in_replicates[node])

net_x(graphing_obj, node_scores, motif_sizes, generations, motif_appears_in_replicates)
