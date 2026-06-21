#!/usr/bin/env bash
# =============================================================================
# VNTR Motif Annotation Pipeline v3
# 新增：40线程并行 + 具体 exon/intron 编号（exon_2, intron_3 等）
# 依赖：bedtools >= 2.27, python3, GNU parallel 或 xargs
# =============================================================================

set -euo pipefail

THREADS=40

# ── 路径配置：基于项目根目录 ──────────────────────────────────────────────
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"

INPUT_TSV="${BASE_DIR}/data/TR_90W_motif.tsv"
GTF="/home/ngs/Documents/project/zhao/RefSeq/gencode.v49.chr_patch_hapl_scaff.annotation.gtf"
OUTDIR="${BASE_DIR}/output"
TMPDIR="${BASE_DIR}/tmp"

mkdir -p "${OUTDIR}" "${TMPDIR}"

echo "[$(date '+%H:%M:%S')] ====== VNTR Annotation Pipeline v3 (threads=${THREADS}) ======"

# ── Step 1: 生成 VNTR BED ─────────────────────────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 1: Generating VNTR BED file..."

VNTR_BED="${OUTDIR}/VNTR_regions.bed"

awk 'NR>1 {print $1}' "${INPUT_TSV}" \
  | sort -u \
  | awk -F'_' '{
      n = split($0, a, "_")
      if (n >= 3) {
          end_val   = a[n]
          start_val = a[n-1]
          chrom = a[1]
          for(i=2; i<=n-2; i++) chrom = chrom "_" a[i]
          printf "%s\t%d\t%d\t%s\n", chrom, start_val+0-1, end_val+0, $0
      }
  }' \
  | sort -k1,1 -k2,2n > "${VNTR_BED}"

echo "    → $(wc -l < ${VNTR_BED}) unique VNTR regions written to ${VNTR_BED}"

# ── Step 2: Python 解析 GTF，生成带编号的 exon/intron BED ────────────────────
# 【核心】按每个转录本对 exon/intron 编号，正链从小到大，负链从大到小
echo "[$(date '+%H:%M:%S')] Step 2: Parsing GTF and numbering exons/introns per transcript..."

export GTF TMPDIR THREADS
python3 << 'PYEOF'
import sys, re, os
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

GTF_FILE   = os.environ["GTF"]
TMPDIR     = os.environ["TMPDIR"]
THREADS    = 40

ATTR = re.compile(r'(\w+)\s+"([^"]+)"')

def parse_attrs(s):
    return dict(ATTR.findall(s))

# ── 第一遍：收集 transcript -> exon 列表，gene -> 信息 ──────────────────────
print("  Pass 1: Reading GTF...", flush=True)

# 数据结构
# transcripts[tx_id] = {chrom, strand, gene_id_short, gene_name, exons: [(s0,e)]}
# genes[gene_id]     = {chrom, start0, end, strand, gene_id_short, gene_name}
transcripts = {}
genes       = {}

with open(GTF_FILE) as f:
    for line in f:
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9:
            continue
        chrom, _, feat, start, end, _, strand, _, attrs = cols
        s0 = int(start) - 1
        e  = int(end)
        a  = parse_attrs(attrs)
        gid       = a.get("gene_id",        ".")
        gname     = a.get("gene_name",      ".")
        tid       = a.get("transcript_id",  ".")
        gid_short = gid.split(".")[0]

        if feat == "gene":
            genes[gid] = dict(chrom=chrom, s0=s0, e=e, strand=strand,
                               gid_short=gid_short, gname=gname)

        elif feat == "transcript":
            transcripts[tid] = dict(chrom=chrom, strand=strand,
                                     gid_short=gid_short, gname=gname,
                                     s0=s0, e=e, exons=[])

        elif feat == "exon":
            if tid in transcripts:
                transcripts[tid]["exons"].append((s0, e))

print(f"  Transcripts: {len(transcripts):,}  Genes: {len(genes):,}", flush=True)

# ── 第二遍：按转录本对 exon 编号，推断 intron 并编号 ─────────────────────────
# 分块后并行写文件
print("  Pass 2: Numbering exons/introns (parallel)...", flush=True)

def process_chunk(items):
    """
    items: list of (tid, tx_dict)
    返回 (exon_lines, intron_lines, promoter_lines)
    """
    exon_lines     = []
    intron_lines   = []
    promoter_lines = []

    for tid, tx in items:
        chrom     = tx["chrom"]
        strand    = tx["strand"]
        gid_short = tx["gid_short"]
        gname     = tx["gname"]
        exon_list = sorted(tx["exons"])  # 按坐标升序

        if not exon_list:
            continue

        n_exons = len(exon_list)

        # 正链：exon 1 最小坐标；负链：exon 1 最大坐标（编号反转）
        for i, (es, ee) in enumerate(exon_list):
            if strand == "+":
                exon_num = i + 1
            else:
                exon_num = n_exons - i
            exon_lines.append(
                f"{chrom}\t{es}\t{ee}\t{gid_short}\t{gname}\texon_{exon_num}\t{strand}\t{tid}\n"
            )

        # intron: 相邻 exon 之间的区域
        n_introns = n_exons - 1
        for i in range(n_introns):
            is_ = exon_list[i][1]    # 上一 exon 结束
            ie  = exon_list[i+1][0]  # 下一 exon 开始
            if ie <= is_:
                continue             # 跳过重叠/相邻（不应出现）
            if strand == "+":
                intron_num = i + 1
            else:
                intron_num = n_introns - i
            intron_lines.append(
                f"{chrom}\t{is_}\t{ie}\t{gid_short}\t{gname}\tintron_{intron_num}\t{strand}\t{tid}\n"
            )

        # promoter: TSS ± 2000/200
        if strand == "+":
            tss = tx["s0"]
            ps, pe = tss - 2000, tss + 200
        else:
            tss = tx["e"]
            ps, pe = tss - 200, tss + 2000
        if ps < 0:
            ps = 0
        promoter_lines.append(
            f"{chrom}\t{ps}\t{pe}\t{gid_short}\t{gname}\tpromoter\t{strand}\t{tid}\n"
        )

    return exon_lines, intron_lines, promoter_lines

# 分块
tx_items = list(transcripts.items())
chunk_size = max(1, len(tx_items) // THREADS)
chunks = [tx_items[i:i+chunk_size] for i in range(0, len(tx_items), chunk_size)]

exon_all     = []
intron_all   = []
promoter_all = []

with ProcessPoolExecutor(max_workers=THREADS) as executor:
    futures = [executor.submit(process_chunk, chunk) for chunk in chunks]
    done = 0
    for fut in as_completed(futures):
        ex, intr, prom = fut.result()
        exon_all.extend(ex)
        intron_all.extend(intr)
        promoter_all.extend(prom)
        done += 1
        if done % 5 == 0 or done == len(chunks):
            print(f"  [{done}/{len(chunks)} chunks done]", flush=True)

print(f"  Writing BED files...", flush=True)
with open(f"{TMPDIR}/exons.bed",    "w") as f: f.writelines(exon_all)
with open(f"{TMPDIR}/introns.bed",  "w") as f: f.writelines(intron_all)
with open(f"{TMPDIR}/promoters.bed","w") as f: f.writelines(promoter_all)

print(f"  Exons:     {len(exon_all):,}")
print(f"  Introns:   {len(intron_all):,}")
print(f"  Promoters: {len(promoter_all):,}")
print("  Done.", flush=True)
PYEOF

echo "    → Exons:     $(wc -l < ${TMPDIR}/exons.bed)"
echo "    → Introns:   $(wc -l < ${TMPDIR}/introns.bed)"
echo "    → Promoters: $(wc -l < ${TMPDIR}/promoters.bed)"

# ── Step 3: 排序（并行）────────────────────────────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 3: Sorting BED files in parallel..."

sort_bed() {
    local f="$1"
    sort --parallel="${THREADS}" -k1,1 -k2,2n "${TMPDIR}/${f}.bed" \
        > "${TMPDIR}/${f}_sorted.bed"
    echo "    → sorted: ${f}.bed"
}
export -f sort_bed
export THREADS TMPDIR

# 并行排序三个文件
for f in exons introns promoters; do
    sort_bed "${f}" &
done
wait
echo "    → All sorted."

# ── Step 4: Bedtools Intersect（并行）────────────────────────────────────────
# 将 VNTR BED 按染色体拆分，每条染色体并行 intersect，最后合并
echo "[$(date '+%H:%M:%S')] Step 4: Intersecting VNTR with annotations (parallel by chrom)..."

CHROMS=$(awk '{print $1}' "${VNTR_BED}" | sort -u)
NCHROM=$(echo "${CHROMS}" | wc -l)
echo "    → ${NCHROM} chromosomes, running intersect in parallel..."

mkdir -p "${TMPDIR}/by_chrom"

run_intersect_chrom() {
    local chrom="$1"
    local VNTR_BED="$2"
    local TMPDIR="$3"

    local vntr_c="${TMPDIR}/by_chrom/${chrom}_vntr.bed"
    local ex_c="${TMPDIR}/by_chrom/${chrom}_exon.bed"
    local pr_c="${TMPDIR}/by_chrom/${chrom}_promoter.bed"
    local in_c="${TMPDIR}/by_chrom/${chrom}_intron.bed"

    grep -P "^${chrom}\t" "${VNTR_BED}"                       > "${vntr_c}"      2>/dev/null || true
    grep -P "^${chrom}\t" "${TMPDIR}/exons_sorted.bed"        > "${ex_c}"        2>/dev/null || true
    grep -P "^${chrom}\t" "${TMPDIR}/promoters_sorted.bed"    > "${pr_c}"        2>/dev/null || true
    grep -P "^${chrom}\t" "${TMPDIR}/introns_sorted.bed"      > "${in_c}"        2>/dev/null || true

    if [ ! -s "${vntr_c}" ]; then return; fi

    for type in exon promoter intron; do
        local annot_c="${TMPDIR}/by_chrom/${chrom}_${type}.bed"
        local out_c="${TMPDIR}/by_chrom/${chrom}_hit_${type}.bed"
        if [ -s "${annot_c}" ]; then
            bedtools intersect -a "${vntr_c}" -b "${annot_c}" -wao > "${out_c}" 2>/dev/null || true
        else
            # 无注释，生成空文件占位
            awk '{print $0"\t.\t.\t.\t.\t.\t.\t.\t.\t0"}' "${vntr_c}" > "${out_c}"
        fi
    done
}
export -f run_intersect_chrom

# 用 xargs 并行（兼容无 GNU parallel 的环境）
echo "${CHROMS}" \
  | xargs -P "${THREADS}" -I{} bash -c 'run_intersect_chrom "$@"' _ {} "${VNTR_BED}" "${TMPDIR}"

# 合并各染色体结果
for type in exon promoter intron; do
    cat "${TMPDIR}"/by_chrom/*_hit_${type}.bed 2>/dev/null \
        | sort -k1,1 -k2,2n > "${TMPDIR}/hit_${type}.bed"
    echo "    → hit_${type}.bed: $(wc -l < ${TMPDIR}/hit_${type}.bed) lines"
done

# ── Step 5: 整合注释，输出带编号结果 ─────────────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 5: Merging by priority, outputting exon/intron numbers..."

OUTFILE="${OUTDIR}/VNTR_annotation.tsv"
export TMPDIR VNTR_BED OUTFILE
python3 << 'PYEOF'
import os
from collections import defaultdict

TMPDIR   = os.environ["TMPDIR"]
VNTR_BED = os.environ["VNTR_BED"]
OUTFILE  = os.environ["OUTFILE"]

PRIORITY = {"exon": 1, "promoter": 2, "intron": 3, "intergenic": 4}

def region_priority(region_type_field):
    """从 'exon_3' / 'intron_2' / 'promoter' 提取优先级基类"""
    base = region_type_field.split("_")[0]
    return PRIORITY.get(base, 4)

def parse_wao(filepath):
    """
    解析 bedtools intersect -wao 输出。
    注释 BED 列格式（8列）: chrom start end gene_id gene_name region_num strand tx_id
    VNTR BED 4列 + 注释BED 8列 + overlap = 13列
    返回 dict: vntr_name -> list of (gene_id, gene_name, region_label, tx_id)
    """
    results = defaultdict(list)
    with open(filepath) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 13:
                continue
            overlap = int(cols[-1])
            if overlap == 0:
                continue
            vntr_name  = cols[3]
            gene_id    = cols[7]
            gene_name  = cols[8]
            region_lbl = cols[9]   # e.g. exon_3 / intron_2 / promoter
            strand     = cols[10]
            tx_id      = cols[11]
            if gene_id in (".", ""):
                continue
            results[vntr_name].append((gene_id, gene_name, region_lbl, tx_id, strand))
    return results

print("  Reading intersection results...", flush=True)
hit_exon     = parse_wao(f"{TMPDIR}/hit_exon.bed")
hit_promoter = parse_wao(f"{TMPDIR}/hit_promoter.bed")
hit_intron   = parse_wao(f"{TMPDIR}/hit_intron.bed")

# 读取所有 VNTR
all_vntrs   = []
vntr_coords = {}
with open(VNTR_BED) as f:
    for line in f:
        c = line.rstrip().split("\t")
        name = c[3]
        all_vntrs.append(name)
        vntr_coords[name] = (c[0], c[1], c[2])

print(f"  Writing annotation for {len(all_vntrs):,} VNTRs...", flush=True)

with open(OUTFILE, "w") as out:
    out.write("VNTR_ID\tchrom\tstart\tend\t"
              "gene_id\tgene_name\tregion_type\tregion_detail\ttranscript_id\tstrand\n")

    for vntr in all_vntrs:
        chrom, start, end = vntr_coords[vntr]

        # 收集所有命中
        candidates = []
        for hd in [hit_exon, hit_promoter, hit_intron]:
            candidates.extend(hd.get(vntr, []))

        if not candidates:
            out.write(f"{vntr}\t{chrom}\t{start}\t{end}\t"
                      f".\t.\tintergenic\tintergenic\t.\t.\n")
            continue

        # 按优先级排序
        candidates.sort(key=lambda x: region_priority(x[2]))
        best_p = region_priority(candidates[0][2])
        best   = [c for c in candidates if region_priority(c[2]) == best_p]

        # 去重（同基因可能来自多个转录本，保留所有不同编号）
        seen_key = set()
        unique = []
        for c in best:
            k = (c[0], c[2])  # gene_id + region_label
            if k not in seen_key:
                seen_key.add(k)
                unique.append(c)

        # 合并多个基因 / 多个 exon 编号（用分号）
        gene_ids    = ";".join(dict.fromkeys(u[0] for u in unique))
        gene_names  = ";".join(dict.fromkeys(u[1] for u in unique))
        region_base = unique[0][2].split("_")[0]           # exon / intron / promoter
        region_det  = ";".join(dict.fromkeys(u[2] for u in unique))  # exon_2;exon_3
        tx_ids      = ";".join(dict.fromkeys(u[3] for u in unique))
        strand      = unique[0][4]

        out.write(f"{vntr}\t{chrom}\t{start}\t{end}\t"
                  f"{gene_ids}\t{gene_names}\t{region_base}\t{region_det}\t{tx_ids}\t{strand}\n")

print(f"  Done → {OUTFILE}", flush=True)
PYEOF

# ── Step 6: 统计摘要 ──────────────────────────────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 6: Summary..."

SUMMARY="${OUTDIR}/VNTR_annotation_summary.tsv"
OUTFILE="${OUTDIR}/VNTR_annotation.tsv"
TOTAL=$(awk 'NR>1' "${OUTFILE}" | wc -l)

echo -e "region_type\tcount\tpercent" > "${SUMMARY}"
awk 'NR>1 {print $7}' "${OUTFILE}" \
  | sort | uniq -c | sort -rn \
  | awk -v tot="${TOTAL}" '{printf "%s\t%d\t%.1f%%\n", $2, $1, $1/tot*100}' >> "${SUMMARY}"

echo ""
echo "====== Region Type Summary (n=${TOTAL}) ======"
column -t "${SUMMARY}"
echo ""

# 展示前几行结果样例
echo "====== Output preview (first 5 data lines) ======"
head -6 "${OUTFILE}" | column -t
echo ""

echo "[$(date '+%H:%M:%S')] ====== Pipeline Finished ======"
echo "  Annotation : ${OUTFILE}"
echo "  Summary    : ${SUMMARY}"
echo "  Tmp files  : ${TMPDIR}/ (rm -rf ${TMPDIR})"
