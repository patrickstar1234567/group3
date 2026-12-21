#!/usr/bin/env python3
"""
make_track.py — 把一個或多個 coverage 檔（WIG / bedGraph / 4 欄 BED，可為 .gz）
裁成指定區域、處理重疊區間、把重複樣本取平均，輸出一個乾淨的 bedGraph。

為什麼不用 `bedtools merge -c 4 -o mean`？
  bedtools merge 預設會把「首尾相接」(book-ended) 的區間也合併，
  coverage track 幾乎每一段都首尾相接，結果整條連續訊號會被壓成一個平均值的方塊，
  峰的形狀就不見了。這支程式只在真的重疊的地方切開，再取平均。

用法：
  python make_track.py --region chr3R:16400000-17300000 \
      --out CTCF_ctrl.bedGraph rep1.wig.gz rep2.wig.gz

支援的輸入格式：
  - bedGraph / 4 欄 BED：chrom  start  end  value（tab 或空白分隔）
  - WIG variableStep / fixedStep
  - 開頭是 track / browser / # 的行會被略過
"""
import argparse
import gzip
import sys
from collections import defaultdict


def open_any(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_region(text):
    chrom, rng = text.split(":")
    start, end = rng.replace(",", "").split("-")
    return chrom, int(start), int(end)


def read_intervals(path, region, skip_header_lines=0):
    """讀一個檔案，回傳區域內的 (start, end, value) list（0-based, half-open）。"""
    chrom_r, start_r, end_r = region
    out = []
    mode = None  # None / 'variable' / 'fixed'
    w_chrom = w_start = w_step = None
    w_span = 1
    n_skipped_bad = 0
    with open_any(path) as fh:
        for i, line in enumerate(fh):
            if i < skip_header_lines:
                continue
            if not line.strip() or line.startswith(("track", "browser", "#")):
                continue
            if line.startswith("variableStep") or line.startswith("fixedStep"):
                opts = dict(kv.split("=") for kv in line.split()[1:])
                w_chrom = opts["chrom"]
                w_span = int(opts.get("span", 1))
                if line.startswith("variableStep"):
                    mode = "variable"
                else:
                    mode = "fixed"
                    w_start = int(opts["start"]) - 1  # WIG 是 1-based
                    w_step = int(opts.get("step", 1))
                continue
            f = line.split()
            if mode == "variable":
                if w_chrom != chrom_r:
                    continue
                s = int(f[0]) - 1
                e, v = s + w_span, float(f[1])
            elif mode == "fixed":
                s = w_start
                w_start += w_step
                if w_chrom != chrom_r:
                    continue
                e, v = s + w_span, float(f[0])
            else:  # bedGraph-like
                if len(f) < 4 or f[0] != chrom_r:
                    continue
                try:
                    s, e, v = int(f[1]), int(f[2]), float(f[3])
                except ValueError:
                    n_skipped_bad += 1
                    continue
            if e <= s:
                n_skipped_bad += 1
                continue
            if e <= start_r or s >= end_r:
                continue
            out.append((max(s, start_r), min(e, end_r), v))
    if n_skipped_bad:
        print(f"  [{path}] 略過 {n_skipped_bad} 行（格式錯誤或 start>=end）", file=sys.stderr)
    return out


def flatten(intervals):
    """把可能重疊的區間切成不重疊的小段；同一段被多個區間蓋到就取平均。"""
    events = defaultdict(lambda: [0.0, 0])  # pos -> [sum change, count change]
    for s, e, v in intervals:
        events[s][0] += v
        events[s][1] += 1
        events[e][0] -= v
        events[e][1] -= 1
    segs = []
    cur_sum, cur_n, prev = 0.0, 0, None
    for pos in sorted(events):
        if prev is not None and cur_n > 0 and pos > prev:
            segs.append((prev, pos, cur_sum / cur_n))
        cur_sum += events[pos][0]
        cur_n += events[pos][1]
        prev = pos
    return segs


def average_replicates(per_file_segs):
    """多個重複樣本：在所有斷點切開，每段取各檔的值（沒資料當 0）再平均。"""
    k = len(per_file_segs)
    events = defaultdict(float)
    for segs in per_file_segs:
        for s, e, v in segs:
            events[s] += v
            events[e] -= v
    out, cur, prev = [], 0.0, None
    for pos in sorted(events):
        if prev is not None and pos > prev and abs(cur) > 1e-12:
            out.append((prev, pos, cur / k))
        cur += events[pos]
        prev = pos
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="一個或多個重複樣本檔")
    ap.add_argument("--region", required=True, help="例如 chr3R:16400000-17300000")
    ap.add_argument("--out", required=True, help="輸出 bedGraph")
    ap.add_argument("--min-value", type=float, default=None,
                    help="（選用）小於這個值的段落丟掉，例如 RNA-seq 背景雜訊")
    ap.add_argument("--skip-header-lines", type=int, default=0,
                    help="檔頭要略過幾行（H3K27me3 的 Mvalues 檔第一行是欄名，設 1）")
    a = ap.parse_args()

    region = parse_region(a.region)
    per_file = []
    for p in a.inputs:
        iv = read_intervals(p, region, a.skip_header_lines)
        segs = flatten(iv)
        print(f"  {p}: 區域內 {len(iv)} 個區間 → {len(segs)} 段不重疊", file=sys.stderr)
        per_file.append(segs)
    merged = per_file[0] if len(per_file) == 1 else average_replicates(per_file)
    if a.min_value is not None:
        merged = [x for x in merged if x[2] >= a.min_value]
    with open(a.out, "w") as fo:
        for s, e, v in merged:
            fo.write(f"{region[0]}\t{s}\t{e}\t{v:.4f}\n")
    print(f"  → {a.out}: {len(merged)} 段", file=sys.stderr)
    if not merged:
        print("  警告：輸出是空的，檢查染色體名稱（chr3R vs 3R）和區域是否正確", file=sys.stderr)


if __name__ == "__main__":
    main()
