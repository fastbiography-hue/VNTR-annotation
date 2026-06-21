#!/usr/bin/env bash
# =============================================================================
# query_vntr.sh — VNTR 注释快速查询工具
#
# 用法:
#   ./query_vntr.sh --gene BRCA1                  # 按基因名查
#   ./query_vntr.sh --gene BRCA1 --detail          #   详细（显示每个 VNTR 信息）
#   ./query_vntr.sh --disease "Alzheimer"          # 按疾病查
#   ./query_vntr.sh --region chr1:800000-900000    # 按坐标区间查
#   ./query_vntr.sh --id chr1_806322_806403        # 按 VNTR ID 查
#   ./query_vntr.sh --type exon                     # 按区域类型列所有
#   ./query_vntr.sh --type intergenic | head         # 查"暗区"
#   ./query_vntr.sh --stats                         # 全局统计
#   ./query_vntr.sh --top-genes 20                  # VNTR 最多的前 N 个基因
#
# 依赖: bash, awk, grep (标准工具链)
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"
ANNOTATION="${BASE_DIR}/output/VNTR_annotation.tsv"
PER_GENE="${BASE_DIR}/output/by_gene/VNTR_per_gene.tsv"
REGION_DIR="${BASE_DIR}/output/by_region"
DISEASE_DIR="${BASE_DIR}/output/by_disease"

# 颜色
BOLD="\033[1m"
CYAN="\033[36m"
GREEN="\033[32m"
YELLOW="\033[33m"
RESET="\033[0m"

usage() {
    cat << EOF
${BOLD}VNTR Annotation Query Tool${RESET}

${BOLD}USAGE:${RESET}
  $(basename "$0") [OPTION]...

${BOLD}OPTIONS:${RESET}
  --gene <name>        查询某基因的所有 VNTR 命中
  --gene <name> --detail  显示该基因每个 VNTR 的详细信息
  --disease <keyword>  搜索与某疾病相关的 VNTR (当前需 OMIM API key)
  --region <chr:start-end>  查询某染色体区间内的 VNTR
  --id <VNTR_ID>       查询指定 VNTR 的完整注释
  --type <type>        列出所有该区域的 VNTR (exon/promoter/intron/intergenic)
  --stats              显示全局统计摘要
  --top-genes <N>      VNTR 命中数最多的前 N 个基因
  --help               显示此帮助

${BOLD}EXAMPLES:${RESET}
  $(basename "$0") --gene LINC01409
  $(basename "$0") --region chr1:800000-900000
  $(basename "$0") --id chr1_806322_806403
  $(basename "$0") --type exon | head -20
  $(basename "$0") --top-genes 10

${BOLD}PROJECT:${RESET}
  Nyuwa Genome Resource — VNTR annotation of Chinese population
  Data: TR_90W_motif.tsv (~900k VNTRs) annotated against GENCODE v49
  ${BASE_DIR}
EOF
}

die() { echo -e "${YELLOW}[ERROR]${RESET} $*" >&2; exit 1; }

# ── 解析参数 ──────────────────────────────────────────────────────────────
GENE=""
DISEASE=""
REGION=""
VNTR_ID=""
REGION_TYPE=""
DETAIL=false
STATS=false
TOP_GENES=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --gene)    GENE="$2"; shift 2 ;;
        --detail)  DETAIL=true; shift ;;
        --disease) DISEASE="$2"; shift 2 ;;
        --region)  REGION="$2"; shift 2 ;;
        --id)      VNTR_ID="$2"; shift 2 ;;
        --type)    REGION_TYPE="$2"; shift 2 ;;
        --stats)   STATS=true; shift ;;
        --top-genes) TOP_GENES="$2"; shift 2 ;;
        --help)    usage; exit 0 ;;
        *) die "Unknown option: $1" ;;
    esac
done

# ── 无参数 = 帮助 ─────────────────────────────────────────────────────────
if [[ -z "$GENE" && -z "$DISEASE" && -z "$REGION" && -z "$VNTR_ID" && \
      -z "$REGION_TYPE" && "$STATS" == false && -z "$TOP_GENES" ]]; then
    usage
    exit 0
fi

# ── 全局统计 ──────────────────────────────────────────────────────────────
if $STATS; then
    TOTAL=$(awk 'NR>1' "$ANNOTATION" | wc -l)
    echo -e "${BOLD}====== VNTR Annotation Statistics ======${RESET}"
    echo ""
    echo -e "${BOLD}Total VNTRs:${RESET} ${TOTAL}"

    # 读 summary
    if [[ -f "${BASE_DIR}/output/VNTR_annotation_summary.tsv" ]]; then
        echo ""
        echo -e "${BOLD}By Region Type:${RESET}"
        column -t "${BASE_DIR}/output/VNTR_annotation_summary.tsv"
    fi

    echo ""
    echo -e "${BOLD}Genes with VNTRs:${RESET} $(awk 'NR>1' "$PER_GENE" | wc -l)"
    echo -e "${BOLD}OMIM-positive VNTRs:${RESET} 0 (OMIM API key not configured)"
    echo -e "${BOLD}OMIM-positive diseases:${RESET} 0"
    echo ""
    echo -e "${BOLD}Index Files:${RESET}"
    echo "  by_region/VNTR_exon.tsv         exon VNTRs"
    echo "  by_region/VNTR_promoter.tsv     promoter VNTRs"
    echo "  by_region/VNTR_intron.tsv       intron VNTRs"
    echo "  by_region/VNTR_intergenic.tsv   intergenic VNTRs (dark regions)"
    echo "  by_gene/VNTR_per_gene.tsv       per-gene index"
    echo "  by_disease/VNTR_OMIM_positive.tsv  OMIM-positive VNTRs"
    echo "  by_disease/VNTR_disease_index.tsv  disease→VNTR mapping"
    exit 0
fi

# ── Top Genes ──────────────────────────────────────────────────────────────
if [[ -n "$TOP_GENES" ]]; then
    echo -e "${BOLD}====== Top ${TOP_GENES} Genes by VNTR Count ======${RESET}"
    echo ""
    awk -v n="$TOP_GENES" 'NR>1{print $3"\t"$1"\t"$2"\t"$4"\t"$5"\t"$6"\t"$7}' "$PER_GENE" \
        | sort -t$'\t' -k1,1nr \
        | head -n "$TOP_GENES" \
        | awk -F'\t' 'BEGIN{printf "%-20s %8s %8s %8s %8s %s\n","gene","total","exon","promoter","intron","chrom"}
                      {printf "%-20s %8s %8s %8s %8s %s\n",$2,$1,$4,$5,$6,$3}'
    echo ""
    echo -e "${BOLD}Hint:${RESET} use --gene <name> --detail to see individual VNTRs"
    exit 0
fi

# ── 按 VNTR ID ────────────────────────────────────────────────────────────
if [[ -n "$VNTR_ID" ]]; then
    echo -e "${BOLD}====== VNTR: ${VNTR_ID} ======${RESET}"
    echo ""
    result=$(grep -F "$VNTR_ID" "$ANNOTATION" || true)
    if [[ -z "$result" ]]; then
        die "VNTR ID not found: $VNTR_ID"
    fi
    echo "$result" | tr '\t' '\n' | nl -ba -w2 -s": "
    exit 0
fi

# ── 按基因 ────────────────────────────────────────────────────────────────
if [[ -n "$GENE" ]]; then
    echo -e "${BOLD}====== Gene: ${GENE} ======${RESET}"
    echo ""
    # 先查 per_gene 概览
    gene_summary=$(grep -P "^${GENE}\t" "$PER_GENE" || true)
    if [[ -z "$gene_summary" ]]; then
        die "Gene not found in VNTR annotation: $GENE"
    fi
    echo "$gene_summary" | awk -F'\t' '{
        printf "  Chromosome       : %s\n", $2
        printf "  Total VNTRs      : %s\n", $3
        printf "  Exon             : %s\n", $4
        printf "  Promoter         : %s\n", $5
        printf "  Intron           : %s\n", $6
        printf "  Intergenic       : %s\n", $7
        printf "  OMIM Diseases    : %s\n", $8
        printf "  ──────────────────────────────\n"
    }'
    echo ""

    if $DETAIL; then
        echo -e "${BOLD}=== VNTR Details ===${RESET}"
        echo ""
        # 提取所有命中该基因的行（gene_name 列，考虑分号多基因情况）
        header=$(head -1 "$ANNOTATION")
        hits=$(grep -F "$GENE" "$ANNOTATION" | awk -F'\t' -v gn="$GENE" '{
            split($8, genes, ";")
            for (i in genes) if (genes[i] == gn) { print; break }
        }')
        if [[ -z "$hits" ]]; then
            echo "  (no individual VNTR records found — may be multi-gene annotation)"
        else
            echo "$header" | awk -F'\t' '{printf "%-30s %-10s %-10s %-15s %-20s %-12s %s\n",
                $1,$2,$3,$7,$8,$10,$11}'
            echo "-----------------------------------------------------------------------------------------------------------------------"
            echo "$hits" | awk -F'\t' '{
                printf "%-30s %-10s %-10s %-15s %-20s %-12s %s\n",
                    $1,$2,$3,$7,$8,$10,$11
            }'
        fi
    else
        # 简短模式: 列出 VNTR ID 和区域
        echo -e "${BOLD}VNTR IDs:${RESET}"
        hits=$(grep -F "$GENE" "$ANNOTATION" | awk -F'\t' -v gn="$GENE" '{
            split($8, genes, ";")
            for (i in genes) if (genes[i] == gn) { printf "  %-35s %-12s %s\n", $1, $10, $11; break }
        }')
        echo "$hits"
        echo ""
        echo -e "${BOLD}Hint:${RESET} use --gene ${GENE} --detail for full annotation of each VNTR"
    fi
    exit 0
fi

# ── 按区域类型 ────────────────────────────────────────────────────────────
if [[ -n "$REGION_TYPE" ]]; then
    RT_FILE="${REGION_DIR}/VNTR_${REGION_TYPE}.tsv"
    if [[ ! -f "$RT_FILE" ]]; then
        die "Unknown region type: ${REGION_TYPE}. Expected one of: exon, promoter, intron, intergenic"
    fi
    n=$(awk 'NR>1' "$RT_FILE" | wc -l)
    echo -e "${BOLD}====== Region Type: ${REGION_TYPE} (n=${n}) ======${RESET}"
    echo ""
    awk -F'\t' 'NR==1{printf "%-30s %-10s %-10s %-15s %-20s %-12s %s\n",
              $1,$2,$3,$7,$8,$10,$11}
              NR>1{printf "%-30s %-10s %-10s %-15s %-20s %-12s %s\n",
              $1,$2,$3,$7,$8,$10,$11}' "$RT_FILE"
    exit 0
fi

# ── 按坐标区间 ────────────────────────────────────────────────────────────
if [[ -n "$REGION" ]]; then
    chrom="${REGION%%:*}"
    range="${REGION#*:}"
    rstart="${range%%-*}"
    rend="${range#*-}"

    echo -e "${BOLD}====== Region: ${REGION} ======${RESET}"
    echo ""
    echo "  Searching VNTRs in ${chrom}:${rstart}-${rend}..."

    hits=$(awk -F'\t' -v c="$chrom" -v rs="$rstart" -v re="$rend" \
        'NR>1 && $2==c && $3>=rs && $4<=re {
            printf "%-30s %s:%s-%s  %-12s %-20s %s\n", $1,$2,$3,$4,$10,$8,$11
        }' "$ANNOTATION")

    if [[ -z "$hits" ]]; then
        echo "  No VNTRs found in this region."
    else
        echo ""
        echo "$hits"
    fi
    exit 0
fi

# ── 按疾病关键词 ─────────────────────────────────────────────────────────
if [[ -n "$DISEASE" ]]; then
    DISEASE_IDX="${DISEASE_DIR}/VNTR_disease_index.tsv"
    if [[ ! -f "$DISEASE_IDX" ]]; then
        die "Disease index not found. Run: python3 scripts/build_indexes.py"
    fi
    echo -e "${BOLD}====== Disease Search: ${DISEASE} ======${RESET}"
    echo ""
    hits=$(grep -i "$DISEASE" "$DISEASE_IDX" || true)
    if [[ -z "$hits" ]]; then
        echo "  No VNTRs associated with '${DISEASE}' found."
        echo "  (OMIM API key may not be configured — disease data may be incomplete)"
    else
        echo "$hits" | column -t -s$'\t'
    fi
    exit 0
fi
