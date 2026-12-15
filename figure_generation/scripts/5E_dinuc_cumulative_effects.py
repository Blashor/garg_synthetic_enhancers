# Nodal/Qk single-mutation score sums (not full sequence effects)
# verify coordinate alignment and input channel order before running

import os
from glob import glob
import csv
import numpy as np
import h5py
import matplotlib.pyplot as plt

root = "../data"
out = "../figures"
samples = {
    "Nodal": [
        ("g1", f"{root}/g1_Nodal_rep11.0"),
        ("g25", f"{root}/g25_Nodal_rep11.0"),
        ("g50", f"{root}/g50_Nodal_rep11.0"),
    ],
    "Qk": [
        ("g1", f"{root}/g1_qk_1_rep1"),
        ("g25", f"{root}/g25_qk_1_rep1"),
        ("g50", f"{root}/g50_qk_1_rep1"),
    ],
}
track = 1  # last dimension of (1, L, 4, 6)
seq_key = "seqs"
score_key = "sum"
seq_onehot_channels = "ACGT"
alt_channels = "ACGT"
higher_score_is_better = True
max_snapshot_divergence = 0.30
min_pool = 5
match_3mer_first = True
N_PERMS = 2500
seed = 20261015
show_plots = True
max_draw_batches = 160
batch_size = 512

bases = "ACGT"
b2i = {b: i for i, b in enumerate(bases)}
dins = [a + b for a in bases for b in bases]
d2i = {d: i for i, d in enumerate(dins)}
translate = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(translate)[::-1]


classes = sorted({min(d, rc(d)) for d in dins})
c2i = {d: i for i, d in enumerate(classes)}
d_to_rc = np.array([c2i[min(d, rc(d))] for d in dins], dtype=int)


def save_tsv(name, columns, rows):
    with open(f"{out}/{name}", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(columns)
        w.writerows(rows)


def bh_fdr(p):
    p = np.asarray(p, dtype=float)
    q = np.full(len(p), np.nan)
    ok = np.flatnonzero(np.isfinite(p))
    n = len(ok)
    if n:
        order = ok[np.argsort(p[ok])]
        z = p[order] * n / np.arange(1, n + 1)
        q[order] = np.clip(np.minimum.accumulate(z[::-1])[::-1], 0, 1)
    return q


def resolve(path):
    if os.path.isdir(path):
        if os.path.isfile(f"{path}/scores.h5"):
            return f"{path}/scores.h5"
        files = glob(f"{path}/*.h5") + glob(f"{path}/*.hdf5")
        if files:
            (file,) = files
            return file
    for ext in ["", ".h5", ".hdf5"]:
        if os.path.isfile(path + ext):
            return path + ext
    raise FileNotFoundError(path)


def decode_sequence(a):
    a = np.asarray(a)
    if a.dtype.kind in ("S", "U", "O"):
        seq = "".join(z.decode("ascii") if isinstance(z, bytes) else str(z) for z in a.ravel())
        seq = seq.upper().replace(" ", "").replace("\n", "")
    else:
        if a.ndim == 3 and a.shape[0] == 1:
            a = a[0]
        if not (
            a.ndim == 2
            and a.shape[1] == 4
            and np.all(np.isfinite(a))
            and np.allclose(a.sum(axis=1), 1)
            and np.allclose(a.max(axis=1), 1)
            and np.allclose(a.min(axis=1), 0)
        ):
            raise ValueError("one-hot sequence")
        seq = "".join(seq_onehot_channels[i] for i in np.argmax(a, axis=1))
    return seq


def load(path):
    path = resolve(path)
    with h5py.File(path, "r") as f:
        seq = decode_sequence(f[seq_key][()])
        d = f[score_key]
        shape = d.shape
        if d.ndim == 4 and d.shape[0] == 1 and d.shape[2] == 4:
            m = d[0, :, :, track]
        elif d.ndim == 3 and d.shape[1] == 4:
            m = d[:, :, track]
        elif d.ndim == 2 and d.shape[1] == 4:
            m = d[()]
        else:
            raise ValueError(shape)
    m = np.asarray(m, dtype=np.float64)
    if not seq or m.shape != (len(seq), 4) or not np.isfinite(m).all():
        raise ValueError(path)
    m = m[:, [alt_channels.index(b) for b in bases]]
    chars = np.fromiter((b2i[c] for c in seq), dtype=np.int8, count=len(seq))
    effect = m - m[np.arange(len(chars)), chars, None]
    if not higher_score_is_better:
        effect = -effect
    return {"seq": seq, "chars": chars, "effect": effect, "shape": shape, "path": str(path)}


def mutation_event(x, pos, alt):
    dd = np.zeros(16, dtype=np.int8)
    L = len(x)
    for start in (pos - 1, pos):
        if 0 <= start < L - 1:
            old = 4 * int(x[start]) + int(x[start + 1])
            a = int(alt) if start == pos else int(x[start])
            b = int(alt) if start + 1 == pos else int(x[start + 1])
            new = 4 * a + b
            if old != new:
                dd[old] -= 1
                dd[new] += 1
    return np.bincount(d_to_rc, weights=dd, minlength=len(classes)).astype(np.int8)


def all_mutations(ref):
    x = ref["chars"]
    L = len(x)
    sub = []
    pos = []
    alt = []
    effect = []
    change = []
    lookup = np.full((L, 4), -1, dtype=np.int32)
    for i in range(L):
        w = int(x[i])
        for a in range(4):
            if a == w:
                continue
            lookup[i, a] = len(sub)
            sub.append(4 * w + a)
            pos.append(i)
            alt.append(a)
            effect.append(ref["effect"][i, a])
            change.append(mutation_event(x, i, a))
    ch = np.asarray(change, dtype=np.int8)
    return {
        "sub": np.asarray(sub, dtype=np.int8),
        "pos": np.asarray(pos, dtype=np.int32),
        "alt": np.asarray(alt, dtype=np.int8),
        "effect": np.asarray(effect, dtype=float),
        "change": ch,
        "ix": lookup,
    }


def check_alignment(a, b, label):
    if len(a["seq"]) != len(b["seq"]) or np.mean(a["chars"] != b["chars"]) > max_snapshot_divergence:
        print(label, "alignment")
        return False
    return True


def reference_counts(x):
    idx = 4 * x[:-1] + x[1:]
    return np.bincount(d_to_rc, weights=np.bincount(idx, minlength=16), minlength=len(classes)).astype(int)


def pool_for_event(ref, mut, idx, tag, ci):
    sub = mut["sub"][idx]
    motif = mut["change"][:, ci] > 0 if tag == "gain" else mut["change"][:, ci] < 0
    pool = np.flatnonzero((mut["sub"] == sub) & motif)
    if len(pool) < min_pool:
        return np.empty(0, np.int32), "insufficient_event+sub"
    if match_3mer_first:
        p = int(mut["pos"][idx])
        x = ref["chars"]
        L = len(x)
        if 0 < p < L - 1:
            pp = mut["pos"][pool]
            good = (pp > 0) & (pp < L - 1)
            pp1 = pp[good]
            ii = pool[good]
            exact = (x[pp1 - 1] == x[p - 1]) & (x[pp1 + 1] == x[p + 1])
            matching = ii[exact]
            if len(matching) >= min_pool:
                return matching, "exact3mer+event+sub"
    return pool, "event+sub"


def draw_joint_null(mut, pools, rng, n_perms=None):
    if n_perms is None:
        n_perms = N_PERMS
    if not pools:
        return np.empty(0)
    effects = mut["effect"]
    positions = mut["pos"]
    n = len(pools)
    sums = []
    accepted = 0
    for batch in range(max_draw_batches):
        picks = np.column_stack([p[rng.integers(0, len(p), batch_size)] for p in pools])
        if n > 1:
            ps = np.sort(positions[picks], axis=1)
            keep = np.all(ps[:, 1:] != ps[:, :-1], axis=1)
            picks = picks[keep]
        if len(picks):
            sums.extend(np.sum(effects[picks], axis=1).tolist())
            accepted += len(picks)
            if accepted >= n_perms:
                break
    if accepted < n_perms:
        return np.empty(0)
    return np.asarray(sums[:n_perms], dtype=np.float64)


def one_group(ref, mut, observed, indices, label, cls, kind, rng):
    ids = [observed[k] for k in indices]
    v = mut["effect"][ids] if ids else np.empty(0)
    n = len(ids)
    total = float(v.sum()) if n else 0.0
    avg = float(v.mean()) if n else np.nan
    pools = []
    matched = []
    details = []
    tiers = []
    for k in ids:
        if kind == "ALL":
            p = np.flatnonzero(mut["sub"] == mut["sub"][k])
            tier = "sub_only"
        else:
            p, tier = pool_for_event(ref, mut, k, kind, c2i[cls])
        if len(p) < min_pool:
            details.append(
                [
                    label,
                    cls,
                    kind,
                    int(mut["pos"][k]),
                    bases[mut["sub"][k] // 4] + ">" + bases[mut["alt"][k]],
                    float(mut["effect"][k]),
                    tier,
                    len(p),
                    np.nan,
                    np.nan,
                ]
            )
            continue
        pools.append(p)
        matched.append(k)
        tiers.append(tier)
        baseline = float(np.mean(mut["effect"][p]))
        details.append(
            [
                label,
                cls,
                kind,
                int(mut["pos"][k]),
                bases[mut["sub"][k] // 4] + ">" + bases[mut["alt"][k]],
                float(mut["effect"][k]),
                tier,
                len(p),
                baseline,
                float(mut["effect"][k] - baseline),
            ]
        )
    nm = len(matched)
    actual_matched_sum = float(np.sum(mut["effect"][matched])) if nm else np.nan
    expected_independent = float(sum(mut["effect"][p].mean() for p in pools)) if nm else np.nan
    sim = draw_joint_null(mut, pools, rng) if nm else np.empty(0)
    if len(sim):
        baseline = float(sim.mean())
        excess = actual_matched_sum - baseline
        sd = float(sim.std(ddof=1))
        z = excess / sd if sd > 1e-12 else np.nan
        p_high = (1 + np.sum(sim >= actual_matched_sum)) / (len(sim) + 1)
        p_two = (1 + np.sum(np.abs(sim - baseline) >= abs(excess))) / (len(sim) + 1)
        lo, hi = np.percentile(sim, [2.5, 97.5])
        status = "OK"
    elif nm:
        baseline = excess = sd = z = p_high = p_two = lo = hi = np.nan
        status = "JOINT_NULL_RESTRICTED" if nm else "NO_MATCH"
    else:
        baseline = excess = sd = z = p_high = p_two = lo = hi = np.nan
        status = "NO_MATCH" if n else "NO_EVENTS"
    if n > 0 and nm < n and status == "OK":
        status = "PARTIAL_MATCH"
    row = [
        label,
        cls,
        kind,
        n,
        nm,
        int(n - nm),
        total,
        avg,
        actual_matched_sum,
        expected_independent,
        baseline,
        excess,
        excess / nm if nm and np.isfinite(excess) else np.nan,
        sd,
        z,
        lo,
        hi,
        p_high,
        p_two,
        status,
        len(sim),
        ",".join(sorted(set(tiers))),
    ]
    return row, details


def endpoint_tallies(x, y):
    old = 4 * x[:-1] + x[1:]
    new = 4 * y[:-1] + y[1:]
    before = d_to_rc[old]
    after = d_to_rc[new]
    counts = np.zeros((len(classes), 2), dtype=int)
    for o, n in zip(before, after):
        if o != n:
            counts[o, 1] += 1
            counts[n, 0] += 1
    return counts


def make_heatmaps(rows):
    labels = list(dict.fromkeys(r[0] for r in rows))
    c = classes
    fig, axs = plt.subplots(2, 2, figsize=(15, 8.5), constrained_layout=True)
    panels = [
        ("gain", 6, "Observed cumulative ALT−WT score"),
        ("loss", 6, "Observed cumulative ALT−WT score"),
        ("gain", 11, "Excess cumulative score vs matched-site null"),
        ("loss", 11, "Excess cumulative score vs matched-site null"),
    ]
    for ax, (kind, col, caption) in zip(axs.flat, panels):
        a = np.full((len(labels), len(c)), np.nan)
        for r in rows:
            if r[2] == kind and r[3]:
                a[labels.index(r[0]), c2i[r[1]]] = r[col]
        fin = a[np.isfinite(a)]
        extent = max(1.0, np.nanmax(np.abs(fin))) if len(fin) else 1.0
        im = ax.imshow(a, cmap="RdBu_r", vmin=-extent, vmax=extent, aspect="auto")
        ax.set_title(("Gain" if kind == "gain" else "Loss") + " — " + caption, fontsize=11)
        ax.set_xticks(range(len(c)), c, rotation=90)
        ax.set_yticks(range(len(labels)), labels)
        for i in range(len(labels)):
            for j in range(len(c)):
                v = a[i, j]
                if np.isfinite(v):
                    color = "white" if abs(v) > extent * 0.68 else "black"
                    ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8, color=color)
        fig.colorbar(im, ax=ax, shrink=0.75, pad=0.01)
    fig.suptitle(
        "Dinucleotide gains and losses: cumulative H5 mutation effects\n"
        "Each event assigned using ancestral single-mutant contexts",
        fontsize=15,
    )
    fig.savefig(f"{out}/cumulative_effects_10RC.png", dpi=220, bbox_inches="tight")
    return fig


def plot_cg(rows):
    rr = [r for r in rows if r[1] == "CG" and r[2] in ("gain", "loss")]
    if not rr:
        return None
    labels = [r[0] + " " + r[2] + " (n=" + str(r[3]) + ")" for r in rr]
    yy = np.arange(len(rr))
    observed = np.array([r[8] for r in rr], float)
    null = np.array([r[10] for r in rr], float)
    err = np.array(
        [[max(0.0, r[10] - r[15]), max(0.0, r[16] - r[10])] if np.isfinite(r[10]) else [0.0, 0.0] for r in rr]
    ).T
    fig, ax = plt.subplots(figsize=(12, max(4, 0.5 * len(rr) + 2)))
    ax.axvline(0, color="gray", lw=0.8)
    mask = np.isfinite(null)
    ax.barh(yy[mask] - 0.17, observed[mask], height=0.33, label="Observed matched sum", color="#2e849b")
    ax.barh(yy[mask] + 0.17, null[mask], height=0.33, label="Matched-null mean sum", color="#d59051")
    if np.any(mask):
        ax.errorbar(null[mask], yy[mask] + 0.17, xerr=err[:, mask], fmt="none", ecolor="#8e582c", capsize=3, lw=1)
    ax.set_yticks(yy, labels)
    ax.invert_yaxis()
    ax.set_xlabel("Summed predicted ALT − WT mutation score (same matched events)")
    ax.set_title(
        "CG evolutionary gains/losses — actual vs conditional placement null\n"
        "Error bars: 95% permutation null interval"
    )
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{out}/CG_cumulative_vs_null.png", dpi=230, bbox_inches="tight")
    return fig


def pool_across_transitions(rows):
    pooled = []
    for group in samples:
        for cls in ["ALL"] + classes:
            for kind in (["ALL"] if cls == "ALL" else ["gain", "loss"]):
                matches = [r for r in rows if r[0].startswith(group + " ") and r[1] == cls and r[2] == kind]
                if not matches:
                    continue
                n = sum(r[3] for r in matches)
                nm = sum(r[4] for r in matches)
                rawsum = sum(r[6] for r in matches)
                meaningful = [r for r in matches if r[3]]
                all_matched = bool(meaningful) and all(r[4] == r[3] and np.isfinite(r[11]) for r in meaningful)
                excess = sum(r[11] for r in meaningful) if all_matched else np.nan
                baseline = sum(r[10] for r in meaningful) if all_matched else np.nan
                pooled.append(
                    [
                        group,
                        cls,
                        kind,
                        len(matches),
                        n,
                        nm,
                        rawsum,
                        rawsum / n if n else np.nan,
                        baseline,
                        excess,
                        "COMPLETE" if all_matched else "MISSING_OR_PARTIAL",
                        "No pooled p-value: sequential steps and dependent mutations",
                    ]
                )
    return pooled


def main():
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(seed)
    all_rows = []
    all_details = []
    totals = []
    endpoints = []
    for group, series in samples.items():
        loaded = []
        for gen, path in series:
            try:
                d = load(path)
            except FileNotFoundError:
                print(group, gen, path)
                continue
            loaded.append((gen, d))
        for (ga, a), (gb, b) in zip(loaded[:-1], loaded[1:]):
            label = f"{group} {ga}->{gb}"
            if not check_alignment(a, b, label):
                continue
            before = a["chars"]
            after = b["chars"]
            changed = np.flatnonzero(before != after)
            if not len(changed):
                continue
            mut = all_mutations(a)
            ids = [int(mut["ix"][p, int(after[p])]) for p in changed]
            loc = {}
            for kind in ("gain", "loss"):
                for cls, ci in c2i.items():
                    test = (mut["change"][ids, ci] > 0) if kind == "gain" else (mut["change"][ids, ci] < 0)
                    loc[(cls, kind)] = np.flatnonzero(test)
            row, detail = one_group(a, mut, ids, list(range(len(ids))), label, "ALL", "ALL", rng)
            all_rows.append(row)
            all_details.extend(detail)
            for cls in classes:
                for kind in ("gain", "loss"):
                    row, detail = one_group(a, mut, ids, loc[(cls, kind)], label, cls, kind, rng)
                    all_rows.append(row)
                    all_details.extend(detail)
            starts = reference_counts(before)
            ends = reference_counts(after)
            ends_by_class = endpoint_tallies(before, after)
            single = np.array([mut["change"][k] for k in ids])
            predicted_net = single.sum(axis=0)
            adjacent = int(np.count_nonzero(np.diff(changed) == 1))
            for cls, ci in c2i.items():
                endpoints.append(
                    [
                        label,
                        cls,
                        int(starts[ci]),
                        int(ends[ci]),
                        int(ends[ci] - starts[ci]),
                        int(ends_by_class[ci, 0]),
                        int(ends_by_class[ci, 1]),
                        int(np.sum(single[:, ci] > 0)),
                        int(np.sum(single[:, ci] < 0)),
                        int(predicted_net[ci]),
                        int(predicted_net[ci] != (ends[ci] - starts[ci])),
                        adjacent,
                    ]
                )
            gain = [r for r in all_rows if r[0] == label and r[2] == "gain"]
            loss = [r for r in all_rows if r[0] == label and r[2] == "loss"]
            for cls in classes:
                g = next(r for r in gain if r[1] == cls)
                l = next(r for r in loss if r[1] == cls)
                totals.append(
                    [
                        label,
                        cls,
                        g[3],
                        l[3],
                        g[6],
                        l[6],
                        g[6] - l[6],
                        g[11],
                        l[11],
                        g[11] - l[11] if np.isfinite(g[11]) and np.isfinite(l[11]) else np.nan,
                    ]
                )
    qhigh = bh_fdr([r[17] for r in all_rows])
    qtwo = bh_fdr([r[18] for r in all_rows])
    for r, qh, qt in zip(all_rows, qhigh, qtwo):
        r.extend([float(qh), float(qt)])
    pooled = pool_across_transitions(all_rows)
    save_tsv(
        "pooled_by_protein_g1_to_g50.tsv",
        [
            "protein",
            "RC_class",
            "event",
            "n_transitions",
            "n_observed",
            "n_matched",
            "observed_score_sum_both_steps",
            "observed_score_mean_both_steps",
            "matched_null_sum_both_steps_if_complete",
            "matched_excess_sum_both_steps_if_complete",
            "matched_coverage_status",
            "caution",
        ],
        pooled,
    )
    save_tsv(
        "cumulative_by_dinuc.tsv",
        [
            "transition",
            "RC_class",
            "event",
            "n_observed",
            "n_matched",
            "n_unmatched",
            "observed_score_sum_ALL_events",
            "observed_score_mean_ALL_events",
            "observed_score_sum_MATCHED",
            "mean_pool_sum_independent",
            "matched_joint_null_mean_sum",
            "matched_excess_sum",
            "mean_excess_per_matched_event",
            "null_SD_sum",
            "excess_z",
            "joint_null_p2.5_sum",
            "joint_null_p97.5_sum",
            "p_high_sum",
            "p_two_sided_sum",
            "null_status",
            "n_null_draws",
            "matching_tiers",
            "q_BH_high_all_tests",
            "q_BH_two_sided_all_tests",
        ],
        all_rows,
    )
    save_tsv(
        "mutation_event_details.tsv",
        [
            "transition",
            "RC_class",
            "event",
            "position_0based",
            "ref_to_alt",
            "observed_score",
            "pool_type",
            "n_pool",
            "pool_expected_score",
            "event_excess_vs_pool",
        ],
        all_details,
    )
    save_tsv(
        "class_net_contrasts.tsv",
        [
            "transition",
            "RC_class",
            "n_gain",
            "n_loss",
            "score_sum_gains",
            "score_sum_losses",
            "directional_gain_minus_loss_score_NOT_total_function",
            "excess_sum_gains",
            "excess_sum_losses",
            "directional_gain_minus_loss_excess",
        ],
        totals,
    )
    save_tsv(
        "endpoint_vs_single_mutation_events.tsv",
        [
            "transition",
            "RC_class",
            "start_count",
            "end_count",
            "endpoint_net_change",
            "endpoint_gains",
            "endpoint_losses",
            "ancestral_single_SNP_gains",
            "ancestral_single_SNP_losses",
            "additive_single_SNP_net_count_change",
            "disagree_flag",
            "adjacent_changed_pairs",
        ],
        endpoints,
    )
    figs = []
    if all_rows:
        figs.append(make_heatmaps(all_rows))
        cgfig = plot_cg(all_rows)
        if cgfig is not None:
            figs.append(cgfig)
    if show_plots and figs:
        plt.show()
    for f in figs:
        plt.close(f)


main()
