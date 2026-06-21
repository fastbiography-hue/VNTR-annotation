# VNTR Annotation — Chinese Population (Nyuwa Genome Resource)

**Variable Number Tandem Repeat (VNTR) annotation pipeline** for the Chinese population, based on the Nyuwa Genome Resource TR motif atlas. ~900k VNTR loci annotated against GENCODE v49 for genomic region classification (exon / promoter / intron / intergenic), with optional OMIM disease mapping.

## Overview

| Item | Value |
|---|---|
| **Data Source** | Nyuwa Genome Resource — TR_90W_motif.tsv |
| **VNTR Loci** | ~900,000 raw → 37,160 unique regions |
| **Annotation Reference** | GENCODE v49 (comprehensive gene annotation) |
| **Annotation Priority** | exon > promoter > intron > intergenic |

### Region Distribution

| Region Type | Count | Percent |
|---|---|---|
| Intron | 20,954 | 56.4% |
| Intergenic ("dark regions") | 9,171 | 24.7% |
| Promoter (TSS ± 2kb) | 3,849 | 10.4% |
| Exon | 3,186 | 8.6% |

## Directory Structure

```
VNTR/
├── README.md
│
├── data/                          # Raw input data (read-only)
│   ├── TR_90W_motif.tsv           #   Nyuwa VNTR motif atlas (~900k entries)
│   └── mim2gene.txt               #   OMIM gene-to-MIM mapping
│
├── scripts/                       # Analysis scripts
│   ├── vntr_annotate.sh           #   v3: basic exon/intron/promoter annotation
│   ├── vntr_annotate_v2.sh        #   v4-final: +motif sequences +OMIM disease mapping
│   ├── build_indexes.py           #   Generate multi-dimensional lookup indexes
│   └── query_vntr.sh              #   Quick query tool for VNTR lookup
│
├── ref/                            # Reusable reference data (parsed from GTF)
│   ├── exons_sorted.bed           #   Exon regions numbered per transcript
│   ├── introns_sorted.bed         #   Intron regions numbered per transcript
│   └── promoters_sorted.bed       #   Promoter regions (TSS ± 2kb)
│
├── output/                         # Final annotation results
│   ├── VNTR_annotation.tsv        #   Full annotation (37,160 records, 16 columns)
│   ├── VNTR_annotation_summary.tsv#   Statistical summary
│   ├── VNTR_regions.bed           #   BED file for IGV visualization
│   │
│   ├── by_region/                 #   Split by genomic region type
│   │   ├── VNTR_exon.tsv
│   │   ├── VNTR_promoter.tsv
│   │   ├── VNTR_intron.tsv
│   │   └── VNTR_intergenic.tsv    #   "Dark regions" — intergenic VNTRs
│   │
│   ├── by_gene/                   #   Gene-centric index
│   │   └── VNTR_per_gene.tsv      #   One row per gene with VNTR distribution
│   │
│   └── by_disease/                #   Disease-centric index (OMIM API key required)
│       ├── VNTR_OMIM_positive.tsv #   VNTRs with known disease associations
│       └── VNTR_disease_index.tsv #   disease → VNTR lookup table
│
└── tmp/                            # Intermediate files (safe to delete)
```

## Quick Start

### Quick Lookup

```bash
# Search by gene name
./scripts/query_vntr.sh --gene BRCA1
./scripts/query_vntr.sh --gene LINC01409 --detail

# Search by genomic region
./scripts/query_vntr.sh --region chr1:800000-900000

# Look up a specific VNTR ID
./scripts/query_vntr.sh --id chr1_806322_806403

# Browse by region type
./scripts/query_vntr.sh --type exon | head -20
./scripts/query_vntr.sh --type intergenic | head -20   # "dark regions"

# Global statistics
./scripts/query_vntr.sh --stats

# Top genes with most VNTRs
./scripts/query_vntr.sh --top-genes 20
```

### IGV Visualization

Load `output/VNTR_regions.bed` into IGV (or UCSC Genome Browser) to visualize VNTR loci across the genome.

### Regenerate Indexes

After updating the annotation file, rebuild all indexes:

```bash
python3 scripts/build_indexes.py
```

## Annotation File Columns

`output/VNTR_annotation.tsv` (tab-separated):

| # | Column | Description |
|---|---|---|
| 1 | VNTR_ID | Unique VNTR identifier (chr_start_end) |
| 2 | chrom | Chromosome |
| 3 | start | 0-based start coordinate |
| 4 | end | End coordinate |
| 5 | motif_count | Number of distinct motifs at this locus |
| 6 | motif_sequences | Motif sequences (pipe-separated) |
| 7 | gene_id | Ensembl gene ID(s) |
| 8 | gene_name | Gene symbol(s) |
| 9 | strand | Strand (+/-) |
| 10 | region_type | exon / promoter / intron / intergenic |
| 11 | region_detail | Specific exon/intron numbers (e.g., exon_2;exon_3) |
| 12 | transcript_id | Ensembl transcript ID(s) |
| 13 | omim_gene_mim | OMIM gene MIM number(s) |
| 14 | omim_phenotype_mim | OMIM phenotype MIM number(s) |
| 15 | omim_disease | Associated disease name(s) |
| 16 | omim_inheritance | Inheritance pattern |

> **Note:** Columns 13–16 require an OMIM API key. Apply at https://omim.org/api (free for academic use), then set `OMIM_API_KEY` in `scripts/vntr_annotate_v2.sh` and re-run.

## Annotation Pipeline

### Prerequisites

- `bedtools` >= 2.27
- `python3` with `requests` (for OMIM/MyGene.info API)
- GENCODE GTF file (e.g., `gencode.v49.chr_patch_hapl_scaff.annotation.gtf`)

### Pipeline Steps

1. **Generate VNTR BED** — Extract unique regions from raw motif data
2. **Parse GTF** — Number exons/introns per transcript (40-thread parallel)
3. **Sort BED files** — Sort annotation and VNTR BED files
4. **Bedtools Intersect** — Per-chromosome parallel intersection
5. **OMIM Mapping** — Query MyGene.info / OMIM API for disease associations
6. **Merge** — Combine annotations with priority: exon > promoter > intron > intergenic
7. **Summary** — Generate statistics

### Re-running

```bash
cd scripts/
bash vntr_annotate_v2.sh
```

> **Note:** Update `GTF` path in the script to point to your local GENCODE GTF file.

## Citation

- **VNTR Data:** Nyuwa Genome Resource (TR motif atlas — Chinese population)
- **Gene Annotation:** GENCODE v49
- **OMIM:** Online Mendelian Inheritance in Man (https://omim.org)

## License

This project is open-source. Data from Nyuwa Genome Resource and OMIM are subject to their respective terms of use.
