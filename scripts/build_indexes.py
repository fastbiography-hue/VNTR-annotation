#!/usr/bin/env python3
# =============================================================================
# build_indexes.py — 从 VNTR_annotation.tsv 生成多维索引
#
# 输出:
#   output/by_region/VNTR_{exon,promoter,intron,intergenic}.tsv  按区域拆分
#   output/by_gene/VNTR_per_gene.tsv       每个基因一行, 含 VNTR 分布统计
#   output/by_disease/VNTR_OMIM_positive.tsv  有 OMIM 疾病关联的子集
#   output/by_disease/VNTR_disease_index.tsv  疾病名 → VNTR + 基因 映射
#   output/VNTR_annotation_summary.tsv      区域统计 (更新)
#
# 用法: python3 scripts/build_indexes.py
# =============================================================================

import os
from collections import defaultdict

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANNOTATION = os.path.join(BASE_DIR, "output", "VNTR_annotation.tsv")
OUT_DIR    = os.path.join(BASE_DIR, "output")

REGION_TYPES = ["exon", "promoter", "intron", "intergenic"]


def main():
    # ── 读取完整注释 ──────────────────────────────────────────────────────
    print("[1/5] Reading full annotation...")
    with open(ANNOTATION) as f:
        header = f.readline().rstrip("\n")
        lines = [l.rstrip("\n") for l in f]

    cols = header.split("\t")
    # 列索引
    idx = {c: i for i, c in enumerate(cols)}
    print(f"  {len(lines):,} VNTR records, {len(cols)} columns")

    # ── 按 region_type 拆分 ──────────────────────────────────────────────
    print("[2/5] Splitting by region_type...")
    by_region_dir = os.path.join(OUT_DIR, "by_region")
    os.makedirs(by_region_dir, exist_ok=True)

    region_lines = defaultdict(list)
    for line in lines:
        fields = line.split("\t")
        rt = fields[idx["region_type"]]
        region_lines[rt].append(line)

    region_counts = {}
    for rt in REGION_TYPES:
        fpath = os.path.join(by_region_dir, f"VNTR_{rt}.tsv")
        with open(fpath, "w") as f:
            f.write(header + "\n")
            for l in region_lines.get(rt, []):
                f.write(l + "\n")
        region_counts[rt] = len(region_lines.get(rt, []))
        print(f"  {rt:>12}: {region_counts[rt]:,} → {fpath}")

    # ── 按基因汇总 ──────────────────────────────────────────────────────
    print("[3/5] Building per-gene index...")
    by_gene_dir = os.path.join(OUT_DIR, "by_gene")
    os.makedirs(by_gene_dir, exist_ok=True)

    # gene → { exon: n, intron: n, promoter: n, total: n, chrom, strand, genes... }
    gene_info = defaultdict(lambda: {
        "chroms": set(),
        "gene_ids": set(),
        "exon": 0, "intron": 0, "promoter": 0, "intergenic": 0,
        "vntr_ids": [],
        "omim_diseases": set(),
    })

    for line in lines:
        fields = line.split("\t")
        rt = fields[idx["region_type"]]
        gene_name = fields[idx["gene_name"]]
        gene_id   = fields[idx["gene_id"]]
        chrom     = fields[idx["chrom"]]
        vntr_id   = fields[idx["VNTR_ID"]]
        disease   = fields[idx.get("omim_disease", 14)]

        if gene_name == "." or gene_name == "":
            continue  # intergenic 跳过, 不计入基因汇总

        # 一个 VNTR 可能命中多个基因 (分号分隔)
        gnames = gene_name.split(";")
        gids   = gene_id.split(";")

        for gn in gnames:
            if not gn or gn == ".":
                continue
            info = gene_info[gn]
            info["chroms"].add(chrom)
            info["vntr_ids"].append(vntr_id)
            info["exon"] += 1 if rt == "exon" else 0
            info["intron"] += 1 if rt == "intron" else 0
            info["promoter"] += 1 if rt == "promoter" else 0
            info["intergenic"] += 1 if rt == "intergenic" else 0
            if disease and disease != ".":
                for d in disease.split(";"):
                    d = d.strip()
                    if d:
                        info["omim_diseases"].add(d)

    # 写 per-gene TSV
    per_gene_path = os.path.join(by_gene_dir, "VNTR_per_gene.tsv")
    gene_header = [
        "gene_name", "chrom", "total_vntr",
        "exon", "intron", "promoter", "intergenic",
        "omim_diseases", "vntr_ids"
    ]
    with open(per_gene_path, "w") as f:
        f.write("\t".join(gene_header) + "\n")
        for gname in sorted(gene_info.keys()):
            info = gene_info[gname]
            total = info["exon"] + info["intron"] + info["promoter"] + info["intergenic"]
            chrom_str = ",".join(sorted(info["chroms"]))
            diseases  = ";".join(sorted(info["omim_diseases"])) if info["omim_diseases"] else "."
            vids      = ";".join(info["vntr_ids"])
            f.write("\t".join([
                gname, chrom_str, str(total),
                str(info["exon"]), str(info["intron"]),
                str(info["promoter"]), str(info["intergenic"]),
                diseases, vids
            ]) + "\n")

    print(f"  {len(gene_info):,} genes indexed → {per_gene_path}")

    # ── 疾病索引 ──────────────────────────────────────────────────────────
    print("[4/5] Building disease index...")
    by_disease_dir = os.path.join(OUT_DIR, "by_disease")
    os.makedirs(by_disease_dir, exist_ok=True)

    # OMIM-positive 子集
    omim_positive_path = os.path.join(by_disease_dir, "VNTR_OMIM_positive.tsv")
    omim_pos_count = 0
    with open(omim_positive_path, "w") as f:
        f.write(header + "\n")
        for line in lines:
            fields = line.split("\t")
            disease = fields[idx.get("omim_disease", 14)]
            if disease and disease != ".":
                f.write(line + "\n")
                omim_pos_count += 1
    print(f"  OMIM-positive VNTRs: {omim_pos_count:,} → {omim_positive_path}")

    # disease → VNTR 映射
    disease_index_path = os.path.join(by_disease_dir, "VNTR_disease_index.tsv")
    disease_map = defaultdict(list)  # disease → [(vntr_id, gene_name, chrom, start, end)]

    for line in lines:
        fields = line.split("\t")
        disease = fields[idx.get("omim_disease", 14)]
        if not disease or disease == ".":
            continue
        vntr_id   = fields[idx["VNTR_ID"]]
        gene_name = fields[idx["gene_name"]]
        chrom     = fields[idx["chrom"]]
        start     = fields[idx["start"]]
        end       = fields[idx["end"]]
        for d in disease.split(";"):
            d = d.strip()
            if d and not d.startswith("-"):
                disease_map[d].append((vntr_id, gene_name, chrom, start, end))

    with open(disease_index_path, "w") as f:
        f.write("disease\tvntr_id\tgene_name\tchrom\tstart\tend\n")
        for dname in sorted(disease_map.keys()):
            for vntr_id, gene_name, chrom, start, end in disease_map[dname]:
                f.write(f"{dname}\t{vntr_id}\t{gene_name}\t{chrom}\t{start}\t{end}\n")

    print(f"  {len(disease_map)} unique diseases → {disease_index_path}")

    # ── 更新统计摘要 ──────────────────────────────────────────────────────
    print("[5/5] Updating summary...")
    total = len(lines)
    summary_path = os.path.join(OUT_DIR, "VNTR_annotation_summary.tsv")
    with open(summary_path, "w") as f:
        f.write("region_type\tcount\tpercent\n")
        for rt in REGION_TYPES:
            cnt = region_counts.get(rt, 0)
            f.write(f"{rt}\t{cnt}\t{cnt/total*100:.1f}%\n")

    print(f"\n====== Region Type Summary (n={total:,}) ======")
    for rt in REGION_TYPES:
        cnt = region_counts.get(rt, 0)
        print(f"  {rt:>12}: {cnt:>8,}  ({cnt/total*100:5.1f}%)")
    print(f"\n  OMIM-positive: {omim_pos_count:,}")
    print(f"  Genes with VNTR: {len(gene_info):,}")
    print(f"  Done.")


if __name__ == "__main__":
    main()
