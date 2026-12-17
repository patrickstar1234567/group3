import argparse
import gzip
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


CHROM = "chr3R"
START = 16_649_278
END = 17_024_278


def read_wig(path):
    values = {}
    step = None
    span = 1
    position = None

    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("track") or line.startswith("browser"):
                continue
            parts = line.split()
            if len(parts) == 4 and parts[0] in (CHROM, "3R"):
                start = int(parts[1])
                end = int(parts[2])
                score = float(parts[3])
                left = max(start, START)
                right = min(end, END)
                for pos in range(left, right):
                    values[pos] = score
                continue
            if line.startswith("fixedStep"):
                fields = dict(
                    item.split("=", 1)
                    for item in line.split()[1:]
                    if "=" in item
                )
                if fields.get("chrom") not in (CHROM, "3R"):
                    step = None
                    continue
                step = "fixed"
                position = int(fields["start"])
                span = int(fields.get("span", 1))
                continue
            if line.startswith("variableStep"):
                fields = dict(
                    item.split("=", 1)
                    for item in line.split()[1:]
                    if "=" in item
                )
                if fields.get("chrom") not in (CHROM, "3R"):
                    step = None
                    continue
                step = "variable"
                span = int(fields.get("span", 1))
                continue
            if step is None:
                continue
            parts = line.split()
            if step == "fixed":
                score = float(parts[0])
                for pos in range(position, position + span):
                    if START <= pos < END:
                        values[pos] = score
                position += span
            else:
                pos = int(parts[0])
                score = float(parts[1])
                for offset in range(span):
                    absolute = pos + offset
                    if START <= absolute < END:
                        values[absolute] = score
    return values


def read_bedgraph(path):
    values = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.split()
            if len(parts) < 4:
                continue
            if parts[0] not in (CHROM, "3R"):
                continue
            chrom_start = int(parts[1])
            chrom_end = int(parts[2])
            score = float(parts[3])
            left = max(chrom_start, START)
            right = min(chrom_end, END)
            for pos in range(left, right):
                values[pos] = score
    return values


def read_rna_bed(path):
    values = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for raw in handle:
            parts = raw.strip().split()
            if len(parts) < 4 or parts[0] not in (CHROM, "3R"):
                continue
            chrom_start = int(parts[1])
            chrom_end = int(parts[2])
            score = float(parts[3])
            left = max(chrom_start, START)
            right = min(chrom_end, END)
            for pos in range(left, right):
                values[pos] = score
    return values


def average_maps(maps):
    length = END - START
    result = np.zeros(length, dtype=float)
    for values in maps:
        for pos, score in values.items():
            index = pos - START
            if 0 <= index < length:
                result[index] += score
    result /= len(maps)
    return result


def bin_values(values, bin_size=500):
    centers = []
    bins = []
    for left in range(START, END, bin_size):
        right = min(left + bin_size, END)
        indexes = np.arange(left - START, right - START)
        segment = values[indexes]
        centers.append((left + right) / 2)
        bins.append(float(np.mean(segment)))
    return np.asarray(centers), np.asarray(bins)


def add_track(ax, x, y, title, color, ymax, fill=True):
    ax.fill_between(x, y, 0, color=color, linewidth=0) if fill else ax.plot(
        x, y, color=color, linewidth=0.8
    )
    ax.axhline(0, color="black", linewidth=0.35)
    ax.set_xlim(START, END)
    ax.set_xticks([])
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    ax.text(
        END + (END - START) * 0.015,
        0.95,
        title,
        transform=ax.get_xaxis_transform(),
        ha="left",
        va="top",
        fontsize=11,
    )
    ax.set_ylim(0, ymax)


def plot_annotations(ax):
    genes = [
        (16_649_278, 16_724_278, "Ubx"),
        (16_799_278, 16_874_278, "abd-A"),
        (16_949_278, 17_024_278, "Abd-B"),
    ]
    for left, right, name in genes:
        ax.plot([left, right], [0.35, 0.35], color="black", linewidth=6)
        ax.text(right, 0.35, name, va="center", fontsize=9)

    domains = [
        (16_649_278, 16_680_000, "abx/bx"),
        (16_680_000, 16_720_000, "bxd/pbx"),
        (16_800_000, 16_820_000, "iab-2"),
        (16_820_000, 16_840_000, "iab-3"),
        (16_840_000, 16_860_000, "iab-4"),
        (16_890_000, 16_910_000, "iab-5"),
        (16_910_000, 16_930_000, "iab-6"),
        (16_930_000, 16_950_000, "iab-7"),
        (16_950_000, 17_024_278, "iab-8"),
    ]
    colors = ["magenta", "orange", "yellow", "yellowgreen", "green",
              "cyan", "dodgerblue", "blue", "royalblue"]
    for (left, right, name), color in zip(domains, colors):
        ax.fill_between([left, right], [0.0, 0.0], [0.55, 0.55], color=color)
        ax.text((left + right) / 2, 0.28, name, ha="center", va="center", fontsize=7)

    insulators = [
        (16_680_000, "Fub"),
        (16_890_000, "Mcp"),
        (16_950_000, "Fab-6"),
        (16_970_000, "Fab-7"),
        (17_000_000, "Fab-8"),
    ]
    for position, name in insulators:
        ax.fill_between([position - 500, position + 500], [0.55, 0.55],
                        [0.0, 0.0], color="green")
        ax.text(position + 700, 0.18, name, fontsize=8)

    ax.set_xlim(START, END)
    ax.set_ylim(-0.05, 0.65)
    ax.set_xticks(
        [START, 16_724_278, 16_734_278, 16_799_278, 16_874_278,
         16_949_278, 17_024_278]
    )
    ax.set_xticklabels([f"{value:,}" for value in ax.get_xticks()])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_yticks([])
    ax.text(
        END + (END - START) * 0.015,
        0.95,
        "Annotations",
        transform=ax.get_xaxis_transform(),
        ha="left",
        va="top",
        fontsize=11,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path,
                        default=Path(__file__).resolve().parents[2] / "data" / "fig2a")
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).resolve().parents[2] / "results" / "fig2a"
                        / "Fig2A_complete_dm6.png")
    args = parser.parse_args()

    ctcf_files = [
        args.data_dir / "GSM5956436_Ras13_CTCF_q30_x180_norm_seq_depth-dm6.wig.gz",
        args.data_dir / "GSM5956442_Ras14_CTCF_q30_x180_norm_seq_depth-dm6.wig.gz",
    ]
    cp190_files = [
        args.data_dir / "GSM5956439_Ras13_Cp190_q30_x180_norm_seq_depth-dm6.wig.gz",
        args.data_dir / "GSM5956445_Ras14_Cp190_q30_x180_norm_seq_depth-dm6.wig.gz",
    ]
    plus_files = [
        args.data_dir / "GSM5956408_Ras3_rep1_str1_dm6.bed.gz",
        args.data_dir / "GSM5956409_Ras3_rep2_str1_dm6.bed.gz",
    ]
    minus_files = [
        args.data_dir / "GSM5956408_Ras3_rep1_str2_dm6.bed.gz",
        args.data_dir / "GSM5956409_Ras3_rep2_str2_dm6.bed.gz",
    ]
    h3_file = args.data_dir / "GSE20780_repset.4162470.smoothedM.bedgraph.gz"

    required = ctcf_files + cp190_files + plus_files + minus_files + [h3_file]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise SystemExit("Missing input files:\n" + "\n".join(missing))

    h3 = read_bedgraph(h3_file)
    ctcf = average_maps([read_wig(path) for path in ctcf_files])
    cp190 = average_maps([read_wig(path) for path in cp190_files])
    rna_plus = average_maps([read_rna_bed(path) for path in plus_files])
    rna_minus = average_maps([read_rna_bed(path) for path in minus_files])

    h3_array = average_maps([h3])

    fig, axes = plt.subplots(
        6, 1, figsize=(12, 8.5), sharex=True,
        gridspec_kw={"height_ratios": [1.5, 1.0, 1.0, 1.0, 1.0, 1.5]}
    )

    x, h3b = bin_values(h3_array, 100)
    x, ctcfb = bin_values(ctcf, 100)
    x, cp190b = bin_values(cp190, 100)
    x, plusb = bin_values(rna_plus, 100)
    x, minusb = bin_values(rna_minus, 100)

    add_track(axes[0], x, h3b, "H3K27me3 (BG3)", "blue", 10)
    add_track(axes[1], x, ctcfb, "CTCF", "green", 1200)
    add_track(axes[2], x, cp190b, "Cp190", "red", 600)
    add_track(axes[3], x, plusb, "RNA plus", "black", 30)
    add_track(axes[4], x, minusb, "RNA minus", "black", 10)
    plot_annotations(axes[5])

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.subplots_adjust(left=0.06, right=0.88, top=0.97, bottom=0.07, hspace=0.08)
    fig.savefig(args.output, dpi=300, bbox_inches="tight")
    print(args.output)


if __name__ == "__main__":
    main()
