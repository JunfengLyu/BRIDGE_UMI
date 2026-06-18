#!/usr/bin/env python3
import argparse
import csv
import math
import os
import random
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


BASES = "ACGT"
INF = 1e12


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def choose_diverse_umis(candidates, n, min_dist):
    selected = []
    for umi in candidates:
        if all(hamming(umi, prev) >= min_dist for prev in selected):
            selected.append(umi)
            if len(selected) == n:
                return selected
    raise RuntimeError(
        f"Only selected {len(selected)} UMIs with min Hamming distance {min_dist}; "
        "increase the candidate pool."
    )


def read_fasta(path):
    records = []
    name = None
    seq_chunks = []
    with open(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq_chunks)))
                name = line[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line)
    if name is not None:
        records.append((name, "".join(seq_chunks)))
    return records


def write_fasta(path, records):
    with open(path, "w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{seq}\n")


def run_calib_pcr(repo_dir, out_dir, num_roots, umi_length, seed, cycles, dup_rate, error_rate):
    out_dir.mkdir(parents=True, exist_ok=True)
    barcodes_path = out_dir / "official_calib_barcodes.txt"
    roots_path = out_dir / "true_root_umis.fa"
    amplified_path = out_dir / "amplified_umis.fa"

    env = os.environ.copy()
    env["PYTHONHASHSEED"] = "0"

    subprocess.run(
        [
            "python3",
            str(repo_dir / "simulating" / "generate_barcodes.py"),
            "--num-of-barcodes",
            str(max(4000, num_roots * 12)),
            "--len-of-one-end-barcode",
            str(umi_length),
            "--random-seed",
            str(seed),
            "--output-barcodes",
            str(barcodes_path),
        ],
        check=True,
        env=env,
    )

    candidates = sorted(line.strip() for line in open(barcodes_path) if line.strip())
    roots = choose_diverse_umis(candidates, num_roots, min_dist=4)
    write_fasta(roots_path, [(f"root_{idx}", umi) for idx, umi in enumerate(roots)])

    subprocess.run(
        [
            "python3",
            str(repo_dir / "simulating" / "pcr_duplication.py"),
            "--molecules",
            str(roots_path),
            "--number-of-cycles",
            str(cycles),
            "--duplication-rate-per-cycle",
            str(dup_rate),
            "--error-rate",
            str(error_rate),
            "--random-seed",
            str(seed),
            "--pcr-product",
            str(amplified_path),
        ],
        check=True,
        env=env,
    )
    return roots_path, amplified_path


def build_tables(roots_path, amplified_path, out_dir, umi_length):
    roots = dict(read_fasta(roots_path))
    records = read_fasta(amplified_path)

    read_truth_rows = []
    observed_counts = Counter()
    observed_root_counts = defaultdict(Counter)
    mut_by_pos = np.zeros(umi_length, dtype=np.int64)
    total_by_pos = np.zeros(umi_length, dtype=np.int64)

    for read_idx, (name, observed) in enumerate(records):
        root_id = name.split(":", 1)[0]
        true_seq = roots[root_id]
        if len(observed) != umi_length:
            continue
        observed_counts[observed] += 1
        observed_root_counts[observed][root_id] += 1
        for pos, (truth_base, obs_base) in enumerate(zip(true_seq, observed)):
            total_by_pos[pos] += 1
            mut_by_pos[pos] += truth_base != obs_base
        read_truth_rows.append(
            {
                "read_id": read_idx,
                "root_id": root_id,
                "true_umi": true_seq,
                "observed_umi": observed,
                "edit_distance_to_truth": hamming(true_seq, observed),
            }
        )

    bridge_rows = []
    unique_truth_rows = []
    for observed, count in sorted(observed_counts.items()):
        root_counter = observed_root_counts[observed]
        majority_root, majority_count = root_counter.most_common(1)[0]
        bridge_rows.append(
            {
                "Sequence": observed,
                "Count": count,
                "Quality": "I" * umi_length,
            }
        )
        unique_truth_rows.append(
            {
                "observed_umi": observed,
                "count": count,
                "truth_root": majority_root,
                "truth_root_count": majority_count,
                "ambiguous_root_count": len(root_counter),
            }
        )

    pos_rows = []
    for pos in range(umi_length):
        denom = int(total_by_pos[pos])
        prob = float(mut_by_pos[pos] / denom) if denom else 0.0
        pos_rows.append(
            {
                "position": pos + 1,
                "mutations": int(mut_by_pos[pos]),
                "observations": denom,
                "mutation_probability": prob,
            }
        )

    pd.DataFrame(read_truth_rows).to_csv(out_dir / "read_level_truth.tsv", sep="\t", index=False)
    pd.DataFrame(unique_truth_rows).to_csv(out_dir / "unique_umi_truth.tsv", sep="\t", index=False)
    pd.DataFrame(pos_rows).to_csv(out_dir / "position_mutation_probability.tsv", sep="\t", index=False)
    pd.DataFrame(bridge_rows).to_csv(out_dir / "bridge_input.tsv", sep="\t", index=False)
    return pd.DataFrame(unique_truth_rows), pd.DataFrame(pos_rows)


def dsu_find(parent, i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


def dsu_union_to_parent(parent, child, root):
    child_root = dsu_find(parent, child)
    parent_root = dsu_find(parent, root)
    if child_root != parent_root:
        parent[child_root] = parent_root


def cluster_labels(parent):
    return [dsu_find(parent, i) for i in range(len(parent))]


def umi_tools_directional(umis, counts):
    n = len(umis)
    parent = list(range(n))
    order = sorted(range(n), key=lambda i: (-counts[i], umis[i]))

    for child in reversed(order):
        best = None
        for candidate in order:
            if candidate == child:
                continue
            if counts[candidate] < 2 * counts[child] - 1:
                continue
            if counts[candidate] < counts[child]:
                continue
            if hamming(umis[candidate], umis[child]) <= 1:
                if best is None or (counts[candidate], -candidate) > (counts[best], -best):
                    best = candidate
        if best is not None:
            dsu_union_to_parent(parent, child, best)
    return cluster_labels(parent)


def write_umicollapse_fastq(umis, counts, output_path):
    with open(output_path, "w") as handle:
        read_id = 0
        for idx, (umi, count) in enumerate(zip(umis, counts)):
            for _ in range(count):
                handle.write(f"@umi{idx}_read{read_id}\n")
                handle.write(f"{umi}\n")
                handle.write("+\n")
                handle.write(f"{'I' * len(umi)}\n")
                read_id += 1


def parse_umicollapse_fastq(output_path, umis):
    observed_to_cluster_counts = {umi: Counter() for umi in umis}
    with open(output_path) as handle:
        while True:
            header = handle.readline().strip()
            seq = handle.readline().strip()
            plus = handle.readline()
            qual = handle.readline()
            if not header:
                break
            cluster_id = None
            for part in header.split():
                if part.startswith("cluster_id="):
                    cluster_id = part.split("=", 1)[1]
                    break
            if cluster_id is not None and seq in observed_to_cluster_counts:
                observed_to_cluster_counts[seq][cluster_id] += 1

    labels = []
    for idx, umi in enumerate(umis):
        if observed_to_cluster_counts[umi]:
            labels.append(observed_to_cluster_counts[umi].most_common(1)[0][0])
        else:
            labels.append(f"singleton_{idx}")
    return labels


def run_umicollapse(umis, counts, out_dir, jar_path, max_edits):
    input_fastq = out_dir / "umicollapse_input.fastq"
    output_fastq = out_dir / "umicollapse_tagged.fastq"
    write_umicollapse_fastq(umis, counts, input_fastq)
    subprocess.run(
        [
            "java",
            "-jar",
            str(jar_path),
            "fastq",
            "-i",
            str(input_fastq),
            "-o",
            str(output_fastq),
            "-k",
            str(max_edits),
            "--algo",
            "dir",
            "--data",
            "ngrambktree",
            "--tag",
        ],
        check=True,
    )
    return parse_umicollapse_fastq(output_fastq, umis)


def build_kmer_candidates(umis, counts, k):
    index = defaultdict(set)
    for idx, seq in enumerate(umis):
        for start in range(0, len(seq) - k + 1):
            index[seq[start : start + k]].add(idx)

    candidates = defaultdict(set)
    for idx, seq in enumerate(umis):
        for start in range(0, len(seq) - k + 1):
            for target in index[seq[start : start + k]]:
                if target == idx:
                    continue
                if counts[target] > counts[idx] or (
                    counts[target] == counts[idx] and umis[target] < umis[idx]
                ):
                    candidates[idx].add(target)
    return candidates


def naive_global_penalty(umis, counts, global_mutation_probability, alpha, max_edits, k):
    n = len(umis)
    parent = list(range(n))
    candidates = build_kmer_candidates(umis, counts, k)
    penalty = -math.log(max(float(global_mutation_probability), 1e-6))

    for child in sorted(range(n), key=lambda i: (counts[i], umis[i])):
        best = None
        best_score = INF
        for target in candidates[child]:
            edits = [pos for pos, (a, b) in enumerate(zip(umis[child], umis[target])) if a != b]
            if not edits or len(edits) > max_edits:
                continue
            distance = penalty * len(edits)
            score = distance - alpha * math.log10(max(counts[target], 1))
            if score < best_score:
                best_score = score
                best = target
        if best is not None:
            dsu_union_to_parent(parent, child, best)
    return cluster_labels(parent)


def log_add(a, b):
    if a == -INF:
        return b
    if b == -INF:
        return a
    if a < b:
        a, b = b, a
    return a + math.log1p(math.exp(b - a))


def posterior_gamma(log_alpha, pi, length):
    pi = min(max(pi, 1e-12), 1.0 - 1e-12)
    log_beta = -float(length) * math.log(4.0)
    a = math.log(pi) + log_alpha
    b = math.log1p(-pi) + log_beta
    return math.exp(a - log_add(a, b))


def end_distance(pos, length):
    return min(pos, length - 1 - pos)


def bayes_penalties(umis, counts, width=2, t_assign=20):
    n = len(umis)
    length = len(umis[0])
    bins = (length + 1) // 2
    sorted_ids = sorted(range(n), key=lambda i: (-counts[i], umis[i]))
    high_count = int(math.ceil(math.sqrt(n)))
    low_ids = [idx for idx in sorted_ids[high_count:] if counts[idx] <= 2]

    r_sub, r_ins, r_del = 199.0, 499.0, 499.0
    theta_sub = 1.0 / (1.0 + r_sub)
    theta_ins = 1.0 / (1.0 + r_ins)
    theta_del = 1.0 / (1.0 + r_del)
    p_match = 1.0 - theta_sub - theta_ins - theta_del

    n_sub = np.zeros(bins)
    n_ins = np.zeros(bins)
    n_del = np.zeros(bins)
    total = np.zeros(bins)

    if low_ids:
        for h in range(high_count):
            high_idx = sorted_ids[h]
            for t in range(t_assign):
                low_idx = low_ids[(h * t_assign + t) % len(low_ids)]
                high = umis[high_idx]
                low = umis[low_idx]
                log_like = 0.0
                events = []
                for pos, (low_base, high_base) in enumerate(zip(low, high)):
                    if low_base == high_base:
                        log_like += math.log(p_match)
                    else:
                        log_like += math.log(theta_sub)
                        events.append(("sub", pos))
                pi = counts[high_idx] / (counts[high_idx] + counts[low_idx])
                gamma = posterior_gamma(log_like, pi, length)
                for _, pos in events:
                    d = end_distance(pos, length)
                    n_sub[d] += gamma
                for pos in range(length):
                    total[end_distance(pos, length)] += gamma

    penalties = {
        "sub": np.zeros(bins),
        "ins": np.zeros(bins),
        "del": np.zeros(bins),
    }
    for d in range(bins):
        th_sub = (1.0 + n_sub[d]) / (1.0 + r_sub + total[d])
        th_ins = (1.0 + n_ins[d]) / (1.0 + r_ins + total[d])
        th_del = (1.0 + n_del[d]) / (1.0 + r_del + total[d])
        penalties["sub"][d] = -math.log(max(1e-4, th_sub))
        penalties["ins"][d] = -math.log(max(1e-4, th_ins))
        penalties["del"][d] = -math.log(max(1e-4, th_del))
    return penalties


def weighted_edit_distance(a, b, penalties, bandwidth=2):
    length = len(a)
    dp = np.full((length + 1, length + 1), INF, dtype=float)
    dp[0, 0] = 0.0
    for i in range(length + 1):
        lo = max(0, i - bandwidth)
        hi = min(length, i + bandwidth)
        for j in range(lo, hi + 1):
            if i == 0 and j == 0:
                continue
            best = INF
            if i > 0 and j > 0:
                d = end_distance(i - 1, length)
                cost = 0.0 if a[i - 1] == b[j - 1] else penalties["sub"][d]
                best = min(best, dp[i - 1, j - 1] + cost)
            if i > 0:
                d = end_distance(i - 1, length)
                best = min(best, dp[i - 1, j] + penalties["del"][d])
            if j > 0:
                d = end_distance(j - 1, length)
                best = min(best, dp[i, j - 1] + penalties["ins"][d])
            dp[i, j] = best
    return float(dp[length, length])


def bayes_full_alignment(umis, counts, alpha, max_unweighted_edits, k):
    n = len(umis)
    parent = list(range(n))
    candidates = build_kmer_candidates(umis, counts, k)
    penalties = bayes_penalties(umis, counts)

    for child in sorted(range(n), key=lambda i: (counts[i], umis[i])):
        best = None
        best_score = INF
        for target in candidates[child]:
            if hamming(umis[child], umis[target]) > max_unweighted_edits:
                continue
            distance = weighted_edit_distance(umis[child], umis[target], penalties, bandwidth=2)
            score = distance - alpha * math.log10(max(counts[target], 1))
            if score < best_score:
                best_score = score
                best = target
        if best is not None:
            dsu_union_to_parent(parent, child, best)
    return cluster_labels(parent)


def pairwise_metrics(true_labels, pred_labels):
    tp = fp = tn = fn = 0
    n = len(true_labels)
    for i in range(n):
        for j in range(i + 1, n):
            true_same = true_labels[i] == true_labels[j]
            pred_same = pred_labels[i] == pred_labels[j]
            if true_same and pred_same:
                tp += 1
            elif (not true_same) and pred_same:
                fp += 1
            elif true_same and not pred_same:
                fn += 1
            else:
                tn += 1
    accuracy = (tp + tn) / max(tp + fp + tn + fn, 1)
    recall = tp / max(tp + fn, 1)
    precision = tp / max(tp + fp, 1)
    return accuracy, recall, precision, tp, fp, fn, tn


def plot_metrics(metrics_df, output_path):
    method_order = ["UMI-tools directional", "UMICollapse directional", "Our works"]
    metric_order = ["accuracy", "recall"]
    method_index = {
        "UMI-tools directional": "1",
        "UMICollapse directional": "2",
        "Our works": "3",
    }
    colors = plt.get_cmap("twilight")(np.linspace(0.15, 0.85, len(method_order)))

    x = np.arange(len(metric_order)) * 1.2
    width = 0.22
    fig, ax = plt.subplots(figsize=(7.2, 4.8), dpi=180)
    for offset, method in enumerate(method_order):
        values = [
            float(metrics_df[(metrics_df["method"] == method)][metric].iloc[0])
            for metric in metric_order
        ]
        bars = ax.bar(
            x + (offset - 1) * width,
            values,
            width,
            label=method,
            color=colors[offset],
            edgecolor="none",
        )
        ax.bar_label(
            bars,
            labels=[f"{value:.3g}" for value in values],
            padding=2,
            fontsize=6,
            rotation=0,
        )
        for bar in bars:
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                -0.035,
                method_index[method],
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="top",
                fontsize=7,
                clip_on=False,
            )

    ax.set_xticks(x)
    ax.set_xticklabels([])
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Score", fontsize=8)
    ax.set_title("UMI correction benchmark", fontsize=9)
    ax.tick_params(axis="y", labelsize=7, length=3, width=0.8)
    ax.tick_params(axis="x", length=0)
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)
    for center, label in zip(x, ["Accuracy", "Recall"]):
        left = center - 1.55 * width
        right = center + 1.55 * width
        y = -0.085
        ax.plot([left, right], [y, y], transform=ax.get_xaxis_transform(), color="black", lw=0.8, clip_on=False)
        ax.plot([left, left], [y, y + 0.018], transform=ax.get_xaxis_transform(), color="black", lw=0.8, clip_on=False)
        ax.plot([right, right], [y, y + 0.018], transform=ax.get_xaxis_transform(), color="black", lw=0.8, clip_on=False)
        ax.text(center, y - 0.03, label, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8)
    legend_items = [
        ("1", "UMI-tools directional", colors[0]),
        ("2", "UMICollapse directional", colors[1]),
        ("3", "Our works", colors[2]),
    ]
    legend_x = [0.12, 0.43, 0.75]
    for x_pos, (idx, label, color) in zip(legend_x, legend_items):
        ax.add_patch(
            plt.Rectangle(
                (x_pos, -0.225),
                0.025,
                0.025,
                transform=ax.transAxes,
                facecolor=color,
                edgecolor="none",
                clip_on=False,
            )
        )
        ax.text(
            x_pos + 0.035,
            -0.212,
            f"{idx} {label}",
            transform=ax.transAxes,
            ha="left",
            va="center",
            fontsize=7,
        )
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.28)
    fig.savefig(output_path)
    plt.close(fig)


def main():
    benchmark_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-dir", type=Path, default=benchmark_dir / "tools" / "calib")
    parser.add_argument(
        "--umicollapse-jar",
        type=Path,
        default=benchmark_dir / "tools" / "umicollapse" / "umicollapse.jar",
    )
    parser.add_argument("--out-dir", type=Path, default=benchmark_dir / "results")
    parser.add_argument("--num-roots", type=int, default=400)
    parser.add_argument("--umi-length", type=int, default=16)
    parser.add_argument("--seed", type=int, default=20260617)
    parser.add_argument("--cycles", type=int, default=7)
    parser.add_argument("--dup-rate", type=float, default=0.65)
    parser.add_argument("--error-rate", type=float, default=0.003)
    parser.add_argument("--alpha", type=float, default=10.0)
    parser.add_argument("--max-edits", type=int, default=2)
    parser.add_argument("--kmer-size", type=int, default=6)
    args = parser.parse_args()

    random.seed(args.seed)
    np.random.seed(args.seed)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    roots_path, amplified_path = run_calib_pcr(
        args.repo_dir,
        args.out_dir,
        args.num_roots,
        args.umi_length,
        args.seed,
        args.cycles,
        args.dup_rate,
        args.error_rate,
    )
    truth_df, pos_df = build_tables(roots_path, amplified_path, args.out_dir, args.umi_length)

    umis = truth_df["observed_umi"].tolist()
    counts = truth_df["count"].astype(int).tolist()
    true_labels = truth_df["truth_root"].tolist()

    methods = {
        "UMI-tools directional": umi_tools_directional(umis, counts),
        "UMICollapse directional": run_umicollapse(
            umis, counts, args.out_dir, args.umicollapse_jar, args.max_edits
        ),
        "Our works": bayes_full_alignment(
            umis,
            counts,
            alpha=args.alpha,
            max_unweighted_edits=args.max_edits,
            k=args.kmer_size,
        ),
    }

    rows = []
    assignments = []
    for method, labels in methods.items():
        accuracy, recall, precision, tp, fp, fn, tn = pairwise_metrics(true_labels, labels)
        rows.append(
            {
                "method": method,
                "accuracy": accuracy,
                "recall": recall,
                "precision": precision,
                "TP": tp,
                "FP": fp,
                "FN": fn,
                "TN": tn,
            }
        )
        for umi, count, truth, pred in zip(umis, counts, true_labels, labels):
            assignments.append(
                {
                    "method": method,
                    "observed_umi": umi,
                    "count": count,
                    "truth_root": truth,
                    "predicted_cluster": pred,
                }
            )

    metrics_df = pd.DataFrame(rows)
    metrics_df.to_csv(args.out_dir / "method_metrics.tsv", sep="\t", index=False)
    pd.DataFrame(assignments).to_csv(args.out_dir / "method_assignments.tsv", sep="\t", index=False)
    plot_metrics(metrics_df, args.out_dir / "method_metric_bars.png")

    summary = {
        "calib_repo": str(args.repo_dir),
        "num_true_roots": args.num_roots,
        "unique_observed_umis": len(umis),
        "total_reads_after_pcr": int(sum(counts)),
        "ambiguous_unique_umis": int((truth_df["ambiguous_root_count"] > 1).sum()),
        "umi_length": args.umi_length,
        "pcr_cycles": args.cycles,
        "pcr_duplication_rate": args.dup_rate,
        "pcr_error_rate": args.error_rate,
        "seed": args.seed,
    }
    with open(args.out_dir / "benchmark_summary.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["key", "value"])
        for key, value in summary.items():
            writer.writerow([key, value])

    print(metrics_df.to_string(index=False))
    print(f"\nWrote benchmark files to {args.out_dir}")


if __name__ == "__main__":
    main()
