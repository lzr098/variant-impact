# GRCh38 Variant Functional Impact Analyzer &nbsp;·&nbsp; GRCh38 变异功能影响分析器

[![version](https://img.shields.io/badge/version-2.2.0-blue)](https://github.com/lzr098/variant-impact)
[![python](https://img.shields.io/badge/python-3.10%2B-green)](https://www.python.org/)
[![license](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)

> **ACMG evidence-weighted classification for single GRCh38 variants.** Aggregates data from 10+ sources — local annotations (VEP Docker, ClinVar VCF, OMIM, ClinGen, UniProt) and public APIs (gnomAD, EVE, Europe PMC) — to produce an evidence-based variant report with automatic ACMG-AMP 2015 classification.

> **基于 ACMG 证据权重的单个 GRCh38 变异分类引擎。** 整合 10+ 数据源（本地 VEP Docker、ClinVar VCF、OMIM、ClinGen、UniProt + 公共 API），自动生成 ACMG-AMP 2015 分级报告。

---

## What It Does

- Accepts one variant in any of **5 input formats** (chr:pos:ref:alt, HGVS, rsID, NM_:c., VCF tab)
- Annotates with **Ensembl VEP** (SIFT, PolyPhen, AlphaMissense, CADD, REVEL, SpliceAI, GTEx)
- Queries **gnomAD v4.1** for population frequencies & constraint metrics (pLI / LOEUF)
- Checks **ClinVar** (local VCF first, NCBI API fallback) for existing classifications
- Looks up **OMIM** gene-phenotype associations (local SQLite)
- Integrates **ClinGen** dosage sensitivity (haploinsufficiency/triplosensitivity) and gene-disease validity
- Fetches **UniProt** protein domain & structural features (GPA offline fallback for 1400+ genes)
- Scores with **EVE** (evolutionary model) for missense variants
- Searches **Europe PMC** for variant-specific literature
- Applies **quantitative ACMG evidence engine** (PVS1 / PS1 / PM2 / PM3 / PP3 / PP4 / PP5 / BA1 / BS1 / BP4)
- Outputs structured JSON + Markdown + PDF report

## 做了什么

- 接受 **5 种输入格式**（chr:pos:ref:alt、HGVS、rsID、NM_:c.、VCF 制表符分隔）
- 通过 **Ensembl VEP** 进行功能注释（SIFT、PolyPhen、AlphaMissense、CADD、REVEL、SpliceAI、GTEx）
- 查询 **gnomAD v4.1** 获取人群频率和约束指标（pLI / LOEUF）
- 查阅 **ClinVar**（本地 VCF 优先，NCBI API 备选）已有分类
- 检索 **OMIM** 基因-表型关联（本地 SQLite）
- 整合 **ClinGen** 剂量敏感性（单倍剂量不足/三倍剂量敏感）和基因-疾病有效性
- 获取 **UniProt** 蛋白结构域和功能注释（GPA 离线回退覆盖 1400+ 基因）
- 使用 **EVE** 进化模型评估错义变异
- 搜索 **Europe PMC** 获取变异特异性文献
- 应用 **量化 ACMG 证据引擎**（PVS1 / PS1 / PM2 / PM3 / PP3 / PP4 / PP5 / BA1 / BS1 / BP4）
- 输出 JSON + Markdown + PDF 三格式报告

---

## Quick Start · 快速开始

```bash
# REST API mode (requires network)
python scripts/analyze_variant.py \
  --variant "chr2:21007456:G:C" \
  --omim-db ~/.workbuddy/data/omim/omim.db \
  --output-dir ./report

# VEP Docker offline mode (no network needed, fast)
python scripts/analyze_variant.py \
  --variant "chr11:111911581:G:T" \
  --vep-docker \
  --omim-db ~/.workbuddy/data/omim/omim.db \
  --output-dir ./report

# With VCF-style QC metrics
python scripts/analyze_variant.py \
  --variant "chr11	111911581	.	G	T	DP=17	VAF=0.118	GT=0/1	GQ=60	AD=15,2"
```

---

## Input Formats · 输入格式

| Format | Example |
|--------|---------|
| **Chrom:Pos:Ref:Alt** | `chr2:21007456:G:C` or `2:21007456:G:C` |
| **HGVS genomic** | `2:g.21007456G>C` |
| **dbSNP rsID** | `rs755753065` |
| **HGVS coding** | `NM_000384.3:c.9412C>G` |
| **VCF tab-separated** | `chr2\t21007456\t.\tG\tA\tDP=50\tVAF=0.45\tGT=0/1\tGQ=99\tAD=30,20` |

---

## Data Architecture · 数据架构

```
grch38-variant-impact
├── scripts/
│   └── analyze_variant.py          # Main engine (single-file, ~1800 lines)
├── SKILL.md                         # WorkBuddy skill definition
└── README.md                        # This file
```

### Shared local data · 共享本地数据

| Asset | Path | Size | Source |
|-------|------|------|--------|
| ClinVar VCF | `~/.workbuddy/data/clinvar/clinvar.vcf.gz` | 183 MB | NCBI FTP |
| OMIM SQLite | `~/.workbuddy/data/omim/omim.db` | 311 MB | OMIM (pre-built) |
| ClinGen Dosage | `~/.workbuddy/data/clingen/ClinGen_gene_curation_list_GRCh38.tsv` | 245 KB | ClinGen FTP |
| ClinGen Validity | `~/.workbuddy/data/clingen/ClinGen_gene_validity_curations.tsv` | 1.1 MB | ClinGen Portal |
| GPA UniProt Cache | `~/.workbuddy/skills/dgra-genomic-risk/references/offline_data/` | ~50 MB | Pre-built from UniProt/Swiss-Prot |
| VEP Docker Cache | `/opt/vep/.vep/homo_sapiens/115_GRCh38/` | Varies | Ensembl VEP Docker |

### API dependencies · API 依赖

| Source | Endpoint | Rate Limit |
|--------|----------|------------|
| Ensembl VEP REST | `rest.ensembl.org/vep/human/hgvs` | 15 req/s |
| gnomAD v4.1 | `gnomad.broadinstitute.org/api` (GraphQL) | 0.5 req/s |
| NCBI ClinVar | `eutils.ncbi.nlm.nih.gov` | 3 req/s |
| UniProt REST | `rest.uniprot.org/uniprotkb` | — |
| Europe PMC | `ebi.ac.uk/europepmc/webservices/rest` | 5 req/s |
| EVE | `evemodel.org` | — |

---

## ACMG Evidence Engine · ACMG 证据引擎

| Rule | Strength / 强度 | Trigger / 触发条件 |
|------|:---:|------|
| **PVS1** | Very Strong | LOF + ClinGen HI=3 *or* pLI > 0.9 |
| PVS1_Strong | Strong | LOF + ClinGen HI=2 *or* LOEUF < 0.35 |
| PVS1_Moderate | Moderate | LOF + ClinGen HI=1 *or* no constraint data |
| **PP4** | Strong | ClinGen gene-disease validity = Definitive |
| PP4_Moderate | Moderate | ClinGen validity = Strong |
| PP4_Supporting | Supporting | ClinGen validity = Moderate |
| **PS1** | Strong | ClinVar Pathogenic ★★★+ |
| PP5_Strong | Strong | ClinVar Pathogenic ★★ |
| **PM3_Strong** | Strong | Second pathogenic variant in trans (`--second-variant-pathogenic`) |
| **PM2** | Moderate | gnomAD AF < 1e-5 |
| **PP3** | Supporting | REVEL > 0.75 / CADD ≥ 25 / EVE > 0.7 / SpliceAI ≥ 0.2 |
| **BA1** | Stand-alone | gnomAD AF > 5% (common polymorphism) |
| **BS1** | Strong | gnomAD AF > 1% (too common for rare disease) |
| **BP4** | Supporting | Multiple in-silico tools predict benign |

### Classification thresholds · 分类阈值

| Score | Classification |
|:---:|------|
| Pathogenic ≥ 10 | **Pathogenic · 致病** |
| 6–9 | **Likely Pathogenic · 可能致病** |
| 2–5 | **VUS (favor pathogenic) · 意义未明（偏致病）** |
| 0–1 | **VUS · 意义未明** |
| Benign ≥ 2 | **VUS (favor benign) · 意义未明（偏良性）** |
| Benign ≥ 4 | **Likely Benign · 可能良性** |
| Benign ≥ 8 | **Benign · 良性** |

---

## CLI Options · 命令行选项

| Flag | Description |
|------|-------------|
| `--variant` | Variant input (required) |
| `--format {json,md,both}` | Output format (default: both) |
| `--output-dir` | Output directory |
| `--vep-docker` | Use local VEP Docker container |
| `--vep-docker-container NAME` | Docker container name (default: `vep_local`) |
| `--offline` | Skip all external HTTP calls |
| `--second-variant-pathogenic` | Signal trans pathogenic variant (for recessive disorders) |
| `--no-gnomad` | Skip gnomAD queries |
| `--no-clinvar` | Skip ClinVar queries |
| `--no-omim` | Skip OMIM query |
| `--no-clingen` | Skip ClinGen dosage/validity query |
| `--no-literature` | Skip literature search |
| `--no-eve` | Skip EVE query |
| `--proxy` | HTTPS proxy URL |

---

## Report Sections · 报告结构

1. **Sample QC Metrics** (DP / VAF / GT / GQ / AD — if provided)
2. **Functional Predictions** (SIFT, PolyPhen, AlphaMissense, CADD, REVEL, SpliceAI, EVE)
3. **Population Frequencies** (gnomAD exome / genome / EAS)
4. **GTEx Tissue Expression** (mRNA TPM)
5. **ClinVar Annotation** (local VCF + NCBI, review status + star rating)
6. **ClinGen Dosage & Validity** (HI/TS scores, gene-disease classification)
7. **OMIM Gene-Phenotype Associations**
8. **UniProt Protein Domains & Features**
9. **Literature Search** (Europe PMC, variant-specific)
10. **ACMG Evidence-Weighted Classification**
11. **Interpretation Summary**

---

## Version History · 版本历史

### v2.2.0 (2026-06-18)
- **ClinGen integration**: Dosage sensitivity (HI/TS) + gene-disease validity (Definitive/Strong/Moderate/Limited/Disputed)
- PVS1 enhancement: ClinGen HI score > pLI/LOEUF for LOF variants
- PP4 enhancement: gene-disease validity as phenotype specificity evidence
- `--no-clingen` flag

### v2.1.0 (2026-06-18)
- VEP Docker offline mode (`--vep-docker`)
- Transcript selection fix (CRYAB/HSPB2 edge case)

### v2.0.0 (2026-06-16)
- Quantitative ACMG evidence engine
- VCF-style input with QC metrics
- Local ClinVar VCF query
- GTEx tissue expression
- gnomAD constraint (pLI/LOEUF)
- REVEL via VEP
- GPA offline UniProt fallback
- EVE evolutionary model
- `--offline` mode

---

## Requirements · 运行环境

- Python 3.10+
- `requests` (for REST API mode)
- Docker (for `--vep-docker` mode; `ensemblorg/ensembl-vep:latest` image)
- ~1.5 GB disk for local data (ClinVar + OMIM + ClinGen + VEP cache)

---

## License

MIT
