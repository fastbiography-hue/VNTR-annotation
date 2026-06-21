#!/usr/bin/env bash
# =============================================================================
# VNTR Motif Annotation Pipeline v4-final
# 输入：TR_90W_motif.tsv（含 VNTR坐标 + Motif序列）
#       mim2gene.txt（OMIM官方，含 Ensembl→MIM号）
# 疾病映射：通过 MyGene.info API 批量查询（免费，无需注册）
#            或通过 OMIM API（需 apiKey，更准确）
# 新增：① motif_count + motif_sequences 列
#       ② omim_gene_mim / omim_phenotype_mim / omim_disease / omim_inheritance
#       ③ 40线程并行 + exon/intron 具体编号
# 依赖：bedtools >= 2.27, python3, python3-requests
# =============================================================================

set -euo pipefail

THREADS=40

# ── 路径配置：基于项目根目录 ──────────────────────────────────────────────
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"

INPUT_TSV="${BASE_DIR}/data/TR_90W_motif.tsv"
GTF="/home/ngs/Documents/project/zhao/RefSeq/gencode.v49.chr_patch_hapl_scaff.annotation.gtf"
MIM2GENE="${BASE_DIR}/data/mim2gene.txt"
OUTDIR="${BASE_DIR}/output"
TMPDIR="${BASE_DIR}/tmp"

# ── OMIM API key（可选，留空则用 MyGene.info 免费API）──
# 申请地址：https://omim.org/api
OMIM_API_KEY=""

mkdir -p "${OUTDIR}" "${TMPDIR}"

echo "[$(date '+%H:%M:%S')] ====== VNTR Annotation Pipeline v4-final (threads=${THREADS}) ======"

# ── Step 1: 生成 VNTR BED + 提取 Motif 序列 ──────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 1: Generating VNTR BED and extracting motif sequences..."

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

echo "    → $(wc -l < ${VNTR_BED}) unique VNTR regions"

# 生成 VNTR → Motif 映射（保序去重，多motif用"|"分隔）
MOTIF_MAP="${TMPDIR}/vntr_motif_map.tsv"
export INPUT_TSV MOTIF_MAP
python3 << 'PYEOF'
from collections import defaultdict, OrderedDict
import os

input_tsv = os.environ.get("INPUT_TSV")
motif_map_file = os.environ.get("MOTIF_MAP")

motifs = defaultdict(list)
with open(input_tsv) as f:
    next(f)
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            vid, seq = parts[0].strip(), parts[1].strip()
            if seq and seq not in motifs[vid]:
                motifs[vid].append(seq)

with open(motif_map_file, "w") as out:
    for vid, mlist in motifs.items():
        out.write(f"{vid}\t{len(mlist)}\t{'|'.join(mlist)}\n")

print(f"  Motif map: {len(motifs)} VNTRs")
PYEOF
echo "    → Motif map: $(wc -l < ${MOTIF_MAP}) entries"

# ── Step 2: GTF 解析 + exon/intron 编号（Python 并行）────────────────────────
echo "[$(date '+%H:%M:%S')] Step 2: Parsing GTF, numbering exons/introns (parallel)..."

export GTF TMPDIR THREADS
python3 << 'PYEOF'
import re, os
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

GTF_FILE = os.environ["GTF"]
TMPDIR   = os.environ["TMPDIR"]
THREADS  = 40

ATTR = re.compile(r'(\w+)\s+"([^"]+)"')
def parse_attrs(s):
    return dict(ATTR.findall(s))

print("  Pass 1: Reading GTF...", flush=True)
transcripts = {}
with open(GTF_FILE) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9: continue
        chrom, _, feat, start, end, _, strand, _, attrs = cols
        s0, e = int(start) - 1, int(end)
        a = parse_attrs(attrs)
        gid   = a.get("gene_id", ".").split(".")[0]
        gname = a.get("gene_name", ".")
        tid   = a.get("transcript_id", ".")
        if feat == "transcript":
            transcripts[tid] = dict(chrom=chrom, strand=strand, gid=gid,
                                    gname=gname, s0=s0, e=e, exons=[])
        elif feat == "exon":
            if tid not in transcripts:
                transcripts[tid] = dict(chrom=chrom, strand=strand, gid=gid,
                                        gname=gname, s0=s0, e=e, exons=[])
            transcripts[tid]["exons"].append((s0, e))

print(f"  Transcripts: {len(transcripts):,}", flush=True)

def process_chunk(items):
    ex_lines, in_lines, pr_lines = [], [], []
    for tid, tx in items:
        chrom, strand = tx["chrom"], tx["strand"]
        gid, gname    = tx["gid"], tx["gname"]
        exons = sorted(tx["exons"])
        if not exons: continue
        n = len(exons)
        for i, (es, ee) in enumerate(exons):
            enum = i + 1 if strand == "+" else n - i
            ex_lines.append(f"{chrom}\t{es}\t{ee}\t{gid}\t{gname}\texon_{enum}\t{strand}\t{tid}\n")
        for i in range(n - 1):
            is_, ie = exons[i][1], exons[i+1][0]
            if ie <= is_: continue
            inum = i + 1 if strand == "+" else n - 1 - i
            in_lines.append(f"{chrom}\t{is_}\t{ie}\t{gid}\t{gname}\tintron_{inum}\t{strand}\t{tid}\n")
        # promoter
        if strand == "+":
            ps, pe = max(0, tx["s0"] - 2000), tx["s0"] + 200
        else:
            ps, pe = max(0, tx["e"] - 200), tx["e"] + 2000
        pr_lines.append(f"{chrom}\t{ps}\t{pe}\t{gid}\t{gname}\tpromoter\t{strand}\t{tid}\n")
    return ex_lines, in_lines, pr_lines

items = list(transcripts.items())
chunk_size = max(1, len(items) // THREADS)
chunks = [items[i:i+chunk_size] for i in range(0, len(items), chunk_size)]

ex_all, in_all, pr_all = [], [], []
with ProcessPoolExecutor(max_workers=THREADS) as exe:
    futs = [exe.submit(process_chunk, c) for c in chunks]
    for i, fut in enumerate(as_completed(futs), 1):
        ex, intr, pr = fut.result()
        ex_all.extend(ex); in_all.extend(intr); pr_all.extend(pr)
        if i % 10 == 0 or i == len(chunks):
            print(f"  [{i}/{len(chunks)} chunks]", flush=True)

for fname, data in [("exons", ex_all), ("introns", in_all), ("promoters", pr_all)]:
    with open(f"{TMPDIR}/{fname}.bed", "w") as f:
        f.writelines(data)
    print(f"  {fname}: {len(data):,}", flush=True)
PYEOF

# ── Step 3: 排序（并行）────────────────────────────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 3: Sorting BED files in parallel..."
for f in exons introns promoters; do
    sort --parallel="${THREADS}" -k1,1 -k2,2n \
        "${TMPDIR}/${f}.bed" > "${TMPDIR}/${f}_sorted.bed" &
done
wait
echo "    → All sorted."

# ── Step 4: Intersect（按染色体并行）─────────────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 4: Intersecting by chrom (parallel)..."
mkdir -p "${TMPDIR}/by_chrom"
CHROMS=$(awk '{print $1}' "${VNTR_BED}" | sort -u)

run_intersect_chrom() {
    local chrom="$1" VNTR_BED="$2" TMPDIR="$3"
    local vntr_c="${TMPDIR}/by_chrom/${chrom}_vntr.bed"
    grep -P "^${chrom}\t" "${VNTR_BED}" > "${vntr_c}" 2>/dev/null || true
    [ -s "${vntr_c}" ] || return
    for type in exon intron promoter; do
        local ann="${TMPDIR}/${type}s_sorted.bed"
        local ann_c="${TMPDIR}/by_chrom/${chrom}_${type}.bed"
        local out_c="${TMPDIR}/by_chrom/${chrom}_hit_${type}.bed"
        grep -P "^${chrom}\t" "${ann}" > "${ann_c}" 2>/dev/null || true
        if [ -s "${ann_c}" ]; then
            bedtools intersect -a "${vntr_c}" -b "${ann_c}" -wao > "${out_c}" 2>/dev/null || true
        else
            awk '{print $0"\t.\t.\t.\t.\t.\t.\t.\t.\t0"}' "${vntr_c}" > "${out_c}"
        fi
    done
}
export -f run_intersect_chrom

echo "${CHROMS}" | xargs -P "${THREADS}" -I{} bash -c \
    'run_intersect_chrom "$@"' _ {} "${VNTR_BED}" "${TMPDIR}"

for type in exon intron promoter; do
    cat "${TMPDIR}"/by_chrom/*_hit_${type}.bed 2>/dev/null \
        | sort -k1,1 -k2,2n > "${TMPDIR}/hit_${type}.bed"
    echo "    → hit_${type}.bed: $(wc -l < ${TMPDIR}/hit_${type}.bed) lines"
done

# ── Step 5: OMIM 疾病映射（mim2gene → MyGene.info / OMIM API）───────────────
echo "[$(date '+%H:%M:%S')] Step 5: Building OMIM disease database..."

python3 << PYEOF
import re, json, time, sys
from collections import defaultdict

MIM2GENE   = "${MIM2GENE}"
TMPDIR     = "${TMPDIR}"
OMIM_API_KEY = "${OMIM_API_KEY}"   # bash 变量注入

# ── 解析 mim2gene.txt ──────────────────────────────────────────────────────
# 格式：MIM_Number \t EntryType \t EntrezGeneID \t ApprovedSymbol \t EnsemblGeneID
print("  Parsing mim2gene.txt...", flush=True)
ensembl2mim = defaultdict(list)   # ENSG → [(mim_num, entry_type, gene_symbol)]
gene_mims   = []                  # 只保留 type=gene 的 MIM号

with open(MIM2GENE) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 2: continue
        mim_num    = cols[0].strip()
        entry_type = cols[1].strip()
        gene_sym   = cols[3].strip() if len(cols) > 3 else ""
        ensembl    = cols[4].strip() if len(cols) > 4 else ""
        if entry_type != "gene": continue
        if ensembl:
            eid = ensembl.split(".")[0]
            ensembl2mim[eid].append((mim_num, gene_sym))
            gene_mims.append(mim_num)

print(f"  Gene MIM entries: {len(gene_mims):,}  Ensembl IDs mapped: {len(ensembl2mim):,}", flush=True)

# ── 查询疾病关联 ───────────────────────────────────────────────────────────
# 方案A：OMIM API（需 apiKey，结果最权威）
# 方案B：MyGene.info API（免费，数据来自 OMIM + ClinVar，批量查询）

try:
    import requests
except ImportError:
    print("  [ERROR] requests 库未安装，请运行: pip install requests --break-system-packages", flush=True)
    sys.exit(1)

mim2disease = defaultdict(list)  # mim_num -> [(pheno_mim, disease_name, inheritance)]

if OMIM_API_KEY:
    # ── 方案A: OMIM API ────────────────────────────────────────────────────
    print(f"  Using OMIM API (key provided)...", flush=True)
    unique_mims = list(set(gene_mims))
    BATCH = 20   # OMIM API 每次最多20个
    success = 0
    for i in range(0, len(unique_mims), BATCH):
        batch = unique_mims[i:i+BATCH]
        mim_str = ",".join(batch)
        url = (f"https://api.omim.org/api/entry?mimNumber={mim_str}"
               f"&include=geneMap&format=json&apiKey={OMIM_API_KEY}")
        try:
            resp = requests.get(url, timeout=30)
            resp.raise_for_status()
            data = resp.json()
            entries = data.get("omim", {}).get("entryList", [])
            for entry in entries:
                mim_num = str(entry.get("entry", {}).get("mimNumber", ""))
                gene_map = entry.get("entry", {}).get("geneMap", {})
                pheno_list = gene_map.get("phenotypeMapList", [])
                for ph_item in pheno_list:
                    ph = ph_item.get("phenotypeMap", {})
                    disease    = ph.get("phenotype", "").strip()
                    pheno_mim  = str(ph.get("phenotypeMimNumber", ""))
                    inh        = ph.get("phenotypeInheritance", "")
                    mapping_key= ph.get("phenotypeMappingKey", 0)
                    if disease and mapping_key >= 2:   # 2=unconfirmed,3=confirmed
                        mim2disease[mim_num].append((pheno_mim, disease, inh))
                        success += 1
        except Exception as ex:
            print(f"  [WARN] OMIM API batch {i//BATCH+1} failed: {ex}", flush=True)
        time.sleep(0.2)   # 限速
    print(f"  OMIM API: {success} disease associations retrieved", flush=True)

else:
    # ── 方案B: MyGene.info API（批量，免费）────────────────────────────────
    print(f"  Using MyGene.info API (free, no key needed)...", flush=True)
    # MyGene.info 支持按 Ensembl ID 批量查询，返回 OMIM 字段
    all_ensembl = list(ensembl2mim.keys())
    BATCH = 1000
    success = 0

    for i in range(0, len(all_ensembl), BATCH):
        batch_ids = all_ensembl[i:i+BATCH]
        try:
            resp = requests.post(
                "https://mygene.info/v3/gene",
                json={
                    "ids": batch_ids,
                    "fields": "symbol,OMIM,genomic_pos,MIM",
                    "species": "human"
                },
                timeout=60
            )
            resp.raise_for_status()
            results = resp.json()

            for rec in results:
                if rec.get("notfound"): continue
                ensembl_id = rec.get("query", "")
                # MyGene.info 的 OMIM 字段结构：
                # "OMIM": "123456"  或 "OMIM": ["123456","789012"]
                # 注意：这是 gene MIM号，不直接含疾病
                # 用 MIM 字段（若有）取表型
                omim_field = rec.get("OMIM", None)
                mim_field  = rec.get("MIM", None)

                # 从 ensembl2mim 获取该基因对应的 gene MIM
                gene_mim_list = [m for m, _ in ensembl2mim.get(ensembl_id, [])]
                if not gene_mim_list: continue

                # MyGene.info 不直接提供疾病名，需要再查 OMIM entry
                # 但可以通过 /gene/{id}?fields=omim 获取关联信息
                # 此处改用 mygene 的 /query 接口查 phenotype
                for gm in gene_mim_list:
                    # 查询该 gene MIM 关联的表型
                    ph_url = (f"https://mygene.info/v3/query?"
                              f"q=MIM:{gm}&fields=name,OMIM,phenotype_mim&species=human")
                    # 避免过多请求，此处直接记录 MIM号，疾病名通过下一步补充

        except Exception as ex:
            print(f"  [WARN] MyGene.info batch {i//BATCH+1} failed: {ex}", flush=True)
        time.sleep(0.05)

    # ── 方案B补充：用 OMIM API 的公开端点查询表型（无需key）────────────────
    # OMIM 提供 /api/clinicalSynopsis 等端点，但需要key
    # 改用 DisGeNET / clinvar via MyGene.info gene detail
    print("  Fetching disease info per gene MIM via MyGene.info gene endpoint...", flush=True)
    unique_mims = list(set(gene_mims))
    BATCH2 = 500

    for i in range(0, len(unique_mims), BATCH2):
        batch = unique_mims[i:i+BATCH2]
        try:
            resp = requests.post(
                "https://mygene.info/v3/gene",
                json={
                    "ids": batch,   # MyGene.info 接受 MIM号作为ID
                    "fields": "symbol,name,omim,MIM",
                    "species": "human",
                    "dotfield": False
                },
                timeout=60
            )
            data = resp.json()
            for rec in data:
                if not isinstance(rec, dict) or rec.get("notfound"): continue
                qid = rec.get("query", "")
                # omim 字段可能含表型信息
                omim_data = rec.get("omim", {})
                if isinstance(omim_data, dict):
                    phenos = omim_data.get("phenotype", [])
                    if isinstance(phenos, str): phenos = [phenos]
                    for ph in phenos:
                        if ph and qid:
                            mim2disease[qid].append(("", ph.strip(), ""))
                            success += 1
        except Exception as ex:
            print(f"  [WARN] batch {i//BATCH2+1}: {ex}", flush=True)
        time.sleep(0.1)

    # ── 方案B最终补充：直接用 Ensembl REST API 查 OMIM 表型 ───────────────
    # 若上面均未获得疾病信息，尝试 Ensembl xrefs
    if success == 0:
        print("  Trying Ensembl REST API for OMIM phenotypes...", flush=True)
        sampled = list(ensembl2mim.keys())[:5]  # 先测试5个
        for eid in sampled:
            try:
                url = f"https://rest.ensembl.org/phenotype/gene/homo_sapiens/{eid}?content-type=application/json"
                resp = requests.get(url, timeout=30,
                                    headers={"Content-Type": "application/json"})
                if resp.status_code == 200:
                    phs = resp.json()
                    for ph in phs:
                        source   = ph.get("source", "")
                        desc     = ph.get("description", "")
                        ext_id   = ph.get("external_id", "")  # OMIM:XXXXXX
                        if "OMIM" in source and desc:
                            pheno_mim = ext_id.replace("OMIM:", "") if ext_id else ""
                            for gm, _ in ensembl2mim.get(eid, []):
                                mim2disease[gm].append((pheno_mim, desc, ""))
                                success += 1
            except: pass
            time.sleep(0.3)

        if success > 0:
            # 正式跑所有
            print(f"  Ensembl API works, querying all {len(ensembl2mim)} genes...", flush=True)
            BATCH3 = 1  # Ensembl REST 不支持批量 phenotype
            done = 0
            for eid, mim_list in ensembl2mim.items():
                try:
                    url = f"https://rest.ensembl.org/phenotype/gene/homo_sapiens/{eid}?content-type=application/json"
                    resp = requests.get(url, timeout=20,
                                        headers={"Content-Type": "application/json"})
                    if resp.status_code == 200:
                        for ph in resp.json():
                            source  = ph.get("source", "")
                            desc    = ph.get("description", "")
                            ext_id  = ph.get("external_id", "")
                            if "OMIM" in source and desc:
                                pheno_mim = ext_id.replace("OMIM:", "") if ext_id else ""
                                for gm, _ in mim_list:
                                    if (pheno_mim, desc, "") not in mim2disease[gm]:
                                        mim2disease[gm].append((pheno_mim, desc, ""))
                except: pass
                done += 1
                if done % 500 == 0:
                    print(f"  [{done}/{len(ensembl2mim)}]", flush=True)
                time.sleep(0.08)

    print(f"  Disease associations fetched: {sum(len(v) for v in mim2disease.values()):,}", flush=True)

# ── 保存到文件供下一步使用 ────────────────────────────────────────────────
import pickle
with open(f"{TMPDIR}/ensembl2mim.pkl",  "wb") as f: pickle.dump(dict(ensembl2mim), f)
with open(f"{TMPDIR}/mim2disease.pkl",  "wb") as f: pickle.dump(dict(mim2disease), f)
print("  OMIM data saved to pickle.", flush=True)
PYEOF

# ── Step 6: 整合注释 + motif + OMIM ──────────────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 6: Merging all annotations..."

OUTFILE="${OUTDIR}/VNTR_annotation.tsv"
export TMPDIR VNTR_BED OUTFILE MOTIF_MAP
python3 << 'PYEOF'
import os, pickle
from collections import defaultdict

TMPDIR    = os.environ["TMPDIR"]
VNTR_BED  = os.environ["VNTR_BED"]
MOTIF_MAP = os.environ["MOTIF_MAP"]
OUTFILE   = os.environ["OUTFILE"]

PRIORITY = {"exon": 1, "promoter": 2, "intron": 3, "intergenic": 4}

def region_base(lbl):
    return lbl.split("_")[0]

# 加载 OMIM 数据
with open(f"{TMPDIR}/ensembl2mim.pkl", "rb") as f: ensembl2mim = pickle.load(f)
with open(f"{TMPDIR}/mim2disease.pkl", "rb") as f: mim2disease = pickle.load(f)

# 加载 Motif 映射
motif_map = {}
with open(MOTIF_MAP) as f:
    for line in f:
        cols = line.rstrip("\n").split("\t")
        if len(cols) >= 3:
            motif_map[cols[0]] = (cols[1], cols[2])

# 解析 bedtools -wao 输出
def parse_wao(filepath):
    results = defaultdict(list)
    with open(filepath) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 13: continue
            if int(cols[-1]) == 0: continue
            vntr_name  = cols[3]
            gene_id    = cols[7]
            gene_name  = cols[8]
            region_lbl = cols[9]
            strand     = cols[10]
            tx_id      = cols[11]
            if gene_id in (".", ""): continue
            results[vntr_name].append((gene_id, gene_name, region_lbl, tx_id, strand))
    return results

hit_exon     = parse_wao(f"{TMPDIR}/hit_exon.bed")
hit_intron   = parse_wao(f"{TMPDIR}/hit_intron.bed")
hit_promoter = parse_wao(f"{TMPDIR}/hit_promoter.bed")

# 读取所有 VNTR
all_vntrs, vntr_coords = [], {}
with open(VNTR_BED) as f:
    for line in f:
        c = line.rstrip().split("\t")
        all_vntrs.append(c[3])
        vntr_coords[c[3]] = (c[0], c[1], c[2])

print(f"  Writing {len(all_vntrs):,} VNTRs...", flush=True)

header = [
    "VNTR_ID", "chrom", "start", "end",
    "motif_count", "motif_sequences",
    "gene_id", "gene_name", "strand",
    "region_type", "region_detail", "transcript_id",
    "omim_gene_mim", "omim_phenotype_mim", "omim_disease", "omim_inheritance"
]

with open(OUTFILE, "w") as out:
    out.write("\t".join(header) + "\n")

    for vntr in all_vntrs:
        chrom, start, end = vntr_coords[vntr]
        motif_count, motif_seqs = motif_map.get(vntr, ("0", "."))

        # 注释命中
        candidates = []
        for hd in [hit_exon, hit_promoter, hit_intron]:
            candidates.extend(hd.get(vntr, []))

        if not candidates:
            out.write("\t".join([
                vntr, chrom, start, end,
                motif_count, motif_seqs,
                ".", ".", ".", "intergenic", "intergenic", ".", ".", ".", ".", "."
            ]) + "\n")
            continue

        candidates.sort(key=lambda x: PRIORITY.get(region_base(x[2]), 4))
        best_p = PRIORITY.get(region_base(candidates[0][2]), 4)
        best   = [c for c in candidates if PRIORITY.get(region_base(c[2]), 4) == best_p]

        seen, unique = set(), []
        for c in best:
            k = (c[0], c[2])
            if k not in seen:
                seen.add(k); unique.append(c)

        gene_ids   = ";".join(dict.fromkeys(u[0] for u in unique))
        gene_names = ";".join(dict.fromkeys(u[1] for u in unique))
        strand     = unique[0][4]
        reg_base   = region_base(unique[0][2])
        reg_det    = ";".join(dict.fromkeys(u[2] for u in unique))
        tx_ids     = ";".join(dict.fromkeys(u[3] for u in unique))

        # OMIM 映射
        all_gene_mims, all_pheno_mims, all_diseases, all_inh = [], [], [], []
        for gid in gene_ids.split(";"):
            gid_s = gid.split(".")[0]
            for mim_num, _ in ensembl2mim.get(gid_s, []):
                if mim_num not in all_gene_mims:
                    all_gene_mims.append(mim_num)
                for pheno_mim, disease, inh in mim2disease.get(mim_num, []):
                    if disease and disease not in all_diseases:
                        all_pheno_mims.append(pheno_mim or ".")
                        all_diseases.append(disease)
                        all_inh.append(inh or ".")

        out.write("\t".join([
            vntr, chrom, start, end,
            motif_count, motif_seqs,
            gene_ids, gene_names, strand,
            reg_base, reg_det, tx_ids,
            ";".join(all_gene_mims)  or ".",
            ";".join(all_pheno_mims) or ".",
            ";".join(all_diseases)   or ".",
            ";".join(all_inh)        or "."
        ]) + "\n")

print(f"  Done → {OUTFILE}", flush=True)
PYEOF

# ── Step 7: 统计摘要 ──────────────────────────────────────────────────────────
echo "[$(date '+%H:%M:%S')] Step 7: Summary..."

OUTFILE="${OUTDIR}/VNTR_annotation.tsv"
SUMMARY="${OUTDIR}/VNTR_annotation_summary.tsv"
TOTAL=$(awk 'NR>1' "${OUTFILE}" | wc -l)

{
  echo -e "region_type\tcount\tpercent"
  awk 'NR>1 {print $10}' "${OUTFILE}" \
    | sort | uniq -c | sort -rn \
    | awk -v tot="${TOTAL}" '{printf "%s\t%d\t%.1f%%\n", $2, $1, $1/tot*100}'
} > "${SUMMARY}"

echo ""; echo "====== Region Type Summary (n=${TOTAL}) ======"; column -t "${SUMMARY}"

OMIM_N=$(awk 'NR>1 && $15!="."' "${OUTFILE}" | wc -l)
echo ""; echo "  VNTRs with OMIM disease: ${OMIM_N} / ${TOTAL}"
echo ""; echo "====== Column Index ======"
head -1 "${OUTFILE}" | tr '\t' '\n' | nl -ba
echo ""
echo "[$(date '+%H:%M:%S')] ====== Done ======"
echo "  Annotation : ${OUTFILE}"
echo "  Summary    : ${SUMMARY}"
echo ""
echo "  [提示] 如需更完整的疾病数据，建议申请 OMIM API key："
echo "         https://omim.org/api  （免费学术使用）"
echo "         申请后在脚本顶部填入 OMIM_API_KEY=\"your_key\""
