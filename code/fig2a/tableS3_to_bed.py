#!/usr/bin/env python3
"""
tableS3_to_bed.py — 把論文 Table S3（745 個 Cp190/CTCF-dependent insulator）轉成 dm6 BED 檔，
給 pyGenomeTracks 畫 insulator 那一軌用，取代手動估的座標。

用法：
  python tableS3_to_bed.py data/annotation/ade0090_Table_S3.xlsx data/annotation/insulators_tableS3.dm6.bed

輸出欄位：chrom  start  end  name  score  strand  （name = 依賴的蛋白 + 最嚴格的 FDR，
有已知名字的會加上，例如 "Fub|Cp190 5%"）
"""
import re
import sys

import openpyxl


def strictest(flags, label):
    for fdr, ok in zip(("5%", "10%", "15%"), flags):
        if ok:
            return f"{label} {fdr}"
    return None


def main(xlsx, out_bed):
    ws = openpyxl.load_workbook(xlsx, read_only=True, data_only=True).worksheets[0]
    rows = []
    for r in ws.iter_rows(min_row=6, values_only=True):
        if not r[1] or ":" not in str(r[1]):
            continue
        chrom, rng = str(r[1]).split(":")
        start, end = (int(x) for x in rng.split("-"))
        tags = [t for t in (strictest(r[3:6], "Cp190"), strictest(r[6:9], "CTCF")) if t]
        comment = r[14] or ""
        m = re.search(r"[Cc]orresponds to (\S+)", comment)
        name = "+".join(tags)
        if m:
            name = f"{m.group(1)}|{name}"
        rows.append((f"chr{chrom}", start - 1, end, name.replace(" ", "_")))
    rows.sort(key=lambda x: (x[0], x[1]))
    with open(out_bed, "w") as fo:
        for c, s, e, n in rows:
            fo.write(f"{c}\t{s}\t{e}\t{n}\t0\t.\n")
    print(f"寫出 {len(rows)} 個 insulator → {out_bed}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
