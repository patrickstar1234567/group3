"""Recompute Fig. 6B from the six GEO 5-kb contact maps."""
import argparse
import gzip
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "fig6_data"
RESULTS = ROOT / "results" / "fig6b"
BIN_SIZE = 5000
OFFSETS = np.arange(1, 61)
SAMPLES = (
    (6402, "RAS3_rep1"), (6403, "RAS3_rep2"),
    (6406, "CTCF_rep1"), (6407, "CTCF_rep2"),
    (6404, "CPR6_rep1"), (6405, "CPR6_rep2"),
)


def read_contact_bands(folder, assembly):
    bands = {}
    usable_bins = {}
    for sample_index, (accession, label) in enumerate(SAMPLES):
        maps = list(DATA.glob(f"GSM595{accession}_*_05k_{assembly}.gcmap.gz"))
        if len(maps) != 1:
            raise FileNotFoundError(f"Expected one GEO map for GSM595{accession} ({assembly})")
        archive = maps[0]
        print(f"Reading {archive.name}", flush=True)
        unpacked = folder / f"{label}.gcmap"
        with gzip.open(archive, "rb") as source, unpacked.open("wb") as dest:
            shutil.copyfileobj(source, dest, 8 * 1024 * 1024)
        with h5py.File(unpacked) as contact_map:
            for chrom, group in contact_map.items():
                matrix = group["5kb"]
                size = matrix.shape[0]
                # Include complete progressive pools around every plotted separation.
                max_separation = min(size - 1, 136) if size > 500 else size - 1
                if chrom not in bands:
                    bands[chrom] = np.zeros((size, max_separation + 1, len(SAMPLES)), np.float32)
                    usable_bins[chrom] = np.ones(size, dtype=bool)
                usable_bins[chrom] &= ~group["5kb-bNoData"][:].astype(bool)
                separation = np.arange(max_separation + 1)
                for first in range(0, size, 145):
                    limit = min(first + 145, size)
                    left = np.arange(first, limit)
                    end = min(limit + max_separation, size)
                    block = matrix[first:limit, first:end]
                    columns = left[:, None] - first + separation
                    valid = columns < block.shape[1]
                    values = block[np.arange(len(left))[:, None], np.minimum(columns, block.shape[1] - 1)]
                    bands[chrom][first:limit, :, sample_index] = np.where(valid, values, 0)
        unpacked.unlink()
    return bands, usable_bins


def table_sites(assembly):
    coordinate_column = {"dm3": 0, "dm6": 1}[assembly]
    with (DATA / "ade0090_Table_S3.xlsx").open("rb") as source:
        book = load_workbook(source, read_only=True, data_only=True)
        rows = list(book["insulators"].iter_rows(min_row=6, values_only=True))
        book.close()
    sites = []
    excluded = set()
    for row in rows:
        coordinates = row[coordinate_column]
        if not isinstance(coordinates, str) or ":" not in coordinates:
            continue
        arm, span = coordinates.split(":")
        start, end = map(int, span.split("-"))
        chrom = f"chr{arm}"
        midpoint = (start + end) // 2
        excluded.update((chrom, index) for index in range(start // BIN_SIZE, end // BIN_SIZE + 1))
        if row[3] is True:
            sites.append((chrom, midpoint))
    return sites, excluded


def sample_controls(usable_bins, excluded):
    candidates = [
        (chrom, index * BIN_SIZE + BIN_SIZE // 2)
        for chrom in sorted(usable_bins)
        for index in np.flatnonzero(usable_bins[chrom])
        if OFFSETS[-1] <= index < len(usable_bins[chrom]) - OFFSETS[-1]
        and (chrom, index) not in excluded
    ]
    rng = np.random.default_rng(2023)
    indices = rng.choice(len(candidates), size=344, replace=False)
    return sorted(candidates[index] for index in indices)


def progressive_pools(distances, counts, truncated):
    # multiHiCcompare pools successive distances in groups of 1, 2, 3, ...
    # At 70% of the arm's observed distances, it puts all remaining bins together.
    pools = []
    start = 0
    width = 1
    cap = int(np.ceil(0.7 * len(distances))) - 1
    while start < len(distances):
        stop = min(start + width, len(distances))
        if not truncated and start <= cap < stop:
            stop = len(distances)
        pools.append(distances[start:stop])
        start = stop
        width += 1
    index = 0
    while index < len(pools) - 1:
        if counts[pools[index]].sum() >= 500:
            index += 1
            continue
        if index == 0:
            pools[0] = np.concatenate((pools[0], pools.pop(1)))
        else:
            pools[index - 1] = np.concatenate((pools[index - 1], pools.pop(index)))
    return pools


def normalize_crossings(bands, sites, rscript, folder):
    manifest = []
    values = np.full((len(sites), len(OFFSETS), 2), np.nan)
    total_pools = 0
    for chrom, band in bands.items():
        centers = [(i, pos // BIN_SIZE) for i, (arm, pos) in enumerate(sites) if arm == chrom]
        if not centers:
            continue
        site_indices, center_bins = np.array(centers).T
        left = center_bins[:, None] - OFFSETS
        distance = np.broadcast_to(2 * OFFSETS, left.shape)
        valid = (left >= 0) & (left + distance < band.shape[0])
        site_grid = np.broadcast_to(site_indices[:, None], left.shape)
        off_grid = np.broadcast_to(np.arange(len(OFFSETS)), left.shape)
        present = np.any(band != 0, axis=2)
        good_sites = valid & present[np.clip(left, 0, band.shape[0] - 1), distance]
        # In the sparse union, pairs absent in every sample have zero difference.
        values[site_grid[valid & ~good_sites], off_grid[valid & ~good_sites]] = 0
        counts = present.sum(axis=0)
        distances = np.flatnonzero(counts)
        for pool in progressive_pools(distances, counts, band.shape[1] < band.shape[0]):
            targets = good_sites & np.isin(distance, pool)
            if not targets.any():
                continue
            rows, offsets = np.nonzero(present[:, pool])
            offsets = pool[offsets]
            keys = rows * band.shape[1] + offsets
            target_rows = np.searchsorted(keys, left[targets] * band.shape[1] + distance[targets])
            if not np.array_equal(keys[target_rows], left[targets] * band.shape[1] + distance[targets]):
                raise RuntimeError(f"Unmatched contact pairs in {chrom}")
            prefix = f"pool_{total_pools}"
            band[rows, offsets].astype("<f8").tofile(folder / f"{prefix}.bin")
            manifest.append((prefix, len(rows)))
            np.savez(folder / f"{prefix}_indices.npz", site=site_grid[targets], offset=off_grid[targets], row=target_rows)
            total_pools += 1
    manifest_path = folder / "manifest.csv"
    pd.DataFrame(manifest, columns=["prefix", "rows"]).to_csv(manifest_path, index=False)
    if not total_pools:
        raise RuntimeError("No chromosome contact pools matched the supplied sites")
    normalizer = Path(__file__).with_name("fig6b_fastlo.R")
    subprocess.run([rscript, str(normalizer), str(folder)], check=True)
    for prefix, row_count in manifest:
        diffs = np.fromfile(folder / f"{prefix}_difference.bin", dtype="<f8").reshape(row_count, 2)
        with np.load(folder / f"{prefix}_indices.npz") as idx:
            values[idx["site"], idx["offset"]] = diffs[idx["row"]]
    return values


def write_outputs(values, sites, num_insulators, assembly):
    RESULTS.mkdir(parents=True, exist_ok=True)
    distance = OFFSETS * BIN_SIZE // 1000
    output = {"distance_kb": distance}
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    groups = (
        ("Insulators (5% FDR)", values[:num_insulators], "insulator", True),
        ("Control regions", values[num_insulators:], "control", False),
    )
    for label, group, key, filled in groups:
        for rep, color in enumerate(("#d62728", "#2447be"), 1):
            per_site = group[:, :, rep - 1]
            count = np.isfinite(per_site).sum(axis=0)
            average = np.nanmean(per_site, axis=0)
            sem = np.nanstd(per_site, axis=0, ddof=1) / np.sqrt(count)
            output[f"{key}_rep{rep}_mean"] = average
            output[f"{key}_rep{rep}_sem"] = sem
            output[f"{key}_rep{rep}_n"] = count
            ax.errorbar(distance, average, yerr=sem, fmt="o-", ms=3, lw=0.85,
                        elinewidth=0.55, color=color, markeredgewidth=0.7,
                        mfc=color if filled else "white", label=f"{label}, rep. {rep}")
            print(f"{key} rep {rep}: n={count.min()}-{count.max()}, peak={np.nanmax(average):.2f}", flush=True)
    ax.axhline(0, color="0.75", linewidth=0.6, zorder=0)
    ax.set(xlabel=r"Distance to $b_0$ (kb)", ylabel="Contact crossing difference (mutant − control)",
           title="Cp190-KO", xlim=(0, 305))
    ax.set_xticks([5, *range(25, 301, 25)])
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="best", frameon=False, fontsize=8)
    fig.tight_layout()
    output_name = f"Fig6B_Cp190_5pct_fastlo_{assembly}"
    fig.savefig(RESULTS / f"{output_name}.png", dpi=240)
    plt.close(fig)
    pd.DataFrame(output).to_csv(RESULTS / f"{output_name}.csv", index=False)
    pd.DataFrame(sites[num_insulators:], columns=["chrom", "midpoint"]).to_csv(
        RESULTS / f"Fig6B_control_sites_{assembly}.csv", index=False
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--assembly", choices=("dm3", "dm6"), default="dm3")
    parser.add_argument("--control-sites", type=Path, help="CSV with chrom and midpoint in the selected assembly")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="fig6b-") as temp_dir:
        folder = Path(temp_dir)
        bands, usable_bins = read_contact_bands(folder, args.assembly)
        insulators, excluded = table_sites(args.assembly)
        if args.control_sites:
            sites_table = pd.read_csv(args.control_sites, dtype={"chrom": str, "midpoint": int})
            controls = list(sites_table[["chrom", "midpoint"]].itertuples(index=False, name=None))
            if not controls or any(
                arm not in bands or not 0 <= midpoint < BIN_SIZE * len(bands[arm])
                for arm, midpoint in controls
            ):
                raise ValueError("Control CSV must contain valid chrom and midpoint values for the selected assembly")
        else:
            controls = sample_controls(usable_bins, excluded)
        sites = insulators + controls
        values = normalize_crossings(bands, sites, args.rscript, folder)
        write_outputs(values, sites, len(insulators), args.assembly)


if __name__ == "__main__":
    main()
