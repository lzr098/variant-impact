---
name: grch38-variant-impact
description: Analyze the functional impact of a single GRCh38 variant with ACMG evidence-weighted classification. Queries Ensembl VEP via local Docker (offline, cached) or REST API, gnomAD v4.1 (AF + constraint pLI/LOEUF), ClinVar (local VCF + NCBI), local OMIM, UniProt (with GPA offline fallback), EVE, and Europe PMC. Supports VCF-style input with QC metrics.
agent_created: true
version: 2.2.0
---

# GRCh38 Variant Functional Impact Analyzer v2.0

## Overview

Comprehensive variant annotation with **ACMG evidence-weighted interpretation**. Aggregates evidence from 8 data sources (5 local, 3 API) and classifies variants using a quantitative ACMG scoring engine.

## New in v2.0

- **ACMG evidence engine**: Automatic classification (Pathogenic/Likely Pathogenic/VUS/Likely Benign/Benign) with weighted evidence items (PVS1/PS1/PM2/PM3/PP3/PP5/BA1/BS1/BP4)
- **VCF-style input**: Paste VCF lines with DP/VAF/GT/GQ/AD QC metrics
- **Local ClinVar VCF**: Query `~/.workbuddy/data/clinvar/clinvar.vcf.gz` directly, no internet needed
- **GTEx tissue expression**: Display top expressing tissues from VEP (Section 3)
- **gnomAD constraint**: pLI/LOEUF metrics for LOF intolerance assessment (PVS1 evidence)
- **REVEL**: Missense-specific meta-predictor via VEP (PP3 evidence)
- **GPA offline UniProt fallback**: 1400+ genes pre-cached
- **EVE**: Evolutionary model of variant effect (PP3 evidence)
- **`--offline` mode**: Full analysis using only local data
- **`--second-variant-pathogenic`**: Signal trans-position pathogenic variant for recessive disorders (PM3_Strong)

## New in v2.1

- **VEP Docker offline mode**: `--vep-docker` flag uses local VEP Docker container (cache at `/opt/vep/.vep`), no network needed. Auto-starts container if not running. Correctly picks CRYAB over HSPB2 for overlapping gene regions.
- **Transcript selection fix**: Priority: HIGH-consequence gene → MANE Select → canonical → most severe consequence (fixes CRYAB/HSPB2 edge case)

## New in v2.2

- **ClinGen integration**: Local dosage sensitivity (HI/TS) and gene-disease validity (Definitive/Strong/Moderate/Limited/Disputed) from ClinGen FTP. ~1.3MB combined, shared at `~/.workbuddy/data/clingen/` for reuse by all skills.
- **PVS1 ClinGen enhancement**: HI score (haploinsufficiency evidence) takes precedence over pLI/LOEUF for LOF variants. HI=3 → PVS1 Very Strong, HI=2 → Strong, HI=1 → Moderate.
- **PP4 ClinGen enhancement**: Gene-disease validity classification drives phenotype specificity evidence. Definitive → PP4 Strong, Strong → PP4 Moderate, Moderate → Supporting.
- **`--no-clingen` flag**: Skip ClinGen lookup (same pattern as other `--no-*` flags).

## Supported Input Formats

1. **Chrom:Pos:Ref:Alt** — `chr2:21007456:G:C` or `2:21007456:G:C`
2. **HGVS genomic** — `2:g.21007456G>C`
3. **dbSNP rsID** — `rs755753065`
4. **HGVS coding** — `NM_000384.3:c.9412C>G`
5. **VCF tab-separated** — `chr2\t21007456\t.\tG\tA\tDP=50\tVAF=0.45\tGT=0/1\tGQ=99\tAD=30,20`

## Main Script

```bash
python ~/.workbuddy/skills/grch38-variant-impact/scripts/analyze_variant.py \
  --variant "chr2:21007456:G:C" \
  --omim-db ~/.workbuddy/data/omim/omim.db \
  --output-dir ./variant_report
```

### VEP Docker (offline, fast)

Requires: `vep_local` Docker container with cache at `/opt/vep/.vep` (auto-started if not running).

```bash
python ~/.workbuddy/skills/grch38-variant-impact/scripts/analyze_variant.py \
  --variant "chr11:111911581:G:T" \
  --vep-docker \
  --vep-docker-container vep_local \
  --omim-db ~/.workbuddy/data/omim/omim.db \
  --output-dir ./cryab_report
```

### Key Options

| Flag | Description |
|------|-------------|
| `--format {json,md,both}` | Output format (default: both) |
| `--vep-docker` | Use local VEP Docker (offline, fast, no network) |
| `--vep-docker-container NAME` | Docker container name (default: `vep_local`) |
| `--offline` | Use only local data sources |
| `--second-variant-pathogenic` | Signal trans pathogenic variant for recessive disorders |
| `--no-gnomad` | Skip gnomAD queries |
| `--no-clinvar` | Skip ClinVar queries |
| `--no-literature` | Skip literature search |
| `--no-omim` | Skip OMIM query |
| `--no-eve` | Skip EVE query |
| `--no-clingen` | Skip ClinGen dosage/validity query |

## ClinGen Integration (v2.2)

**Data sources** (shared at `~/.workbuddy/data/clingen/`, usable by all skills):
- `ClinGen_gene_curation_list_GRCh38.tsv` (245KB) — Dosage Sensitivity: HI/TS
- `ClinGen_gene_validity_curations.tsv` (1.1MB) — Gene-Disease Validity: Definitive/Strong/Moderate/Limited/Disputed

**PVS1 enhancement**: ClinGen HI score takes precedence over pLI/LOEUF for LOF variants.
- HI=3 (sufficient haploinsufficiency) → PVS1 Very Strong
- HI=2 (some evidence) → PVS1 Strong
- HI=1 (little evidence) → PVS1 Moderate
- HI=30 (AR phenotype) → fallback to pLI/LOEUF
- No HI data → existing pLI/LOEUF logic

**PP4 enhancement**: Gene-disease validity from ClinGen.
- Definitive → PP4 Strong
- Strong → PP4 Moderate
- Moderate → PP4 Supporting
- Disputed/Refuted → PP4 (informational, no weight)

## ACMG Evidence Rules

| Rule | Strength | Trigger |
|------|----------|---------|
| PVS1 | Very Strong | LOF variant + pLI > 0.9 |
| PVS1_Strong | Strong | LOF + LOEUF < 0.35 |
| PVS1_Moderate | Moderate | LOF without constraint data |
| PS1 | Strong | ClinVar Pathogenic ★★★+ |
| PP5_Strong | Strong | ClinVar Pathogenic ★★ |
| PM3_Strong | Strong | Second pathogenic variant in trans |
| PM2 | Moderate | gnomAD AF < 1e-5 |
| PP3 | Supporting | REVEL > 0.75 / CADD ≥ 25 / EVE > 0.7 / SpliceAI ≥ 0.2 |
| BA1 | Stand-alone | gnomAD AF > 5% |
| BS1 | Strong | gnomAD AF > 1% |
| BP4 | Supporting | Multiple in-silico benign |

## Data Sources

| Source | Type | When Used |
|--------|------|-----------|
| ClinVar VCF | Local | Always tried first |
| ClinVar NCBI E-utilities | API | Fallback |
| OMIM SQLite | Local | Always |
| GPA offline JSON | Local | UniProt fallback |
| Ensembl VEP | API | Online mode |
| gnomAD GraphQL | API | Online mode |
| UniProt REST | API | Online mode (GPA fallback) |
| Europe PMC | API | Online mode |
| EVE | API | Online mode (missense only) |

## Report Sections

1. Sample QC Metrics (if provided)
2. Functional Predictions (VEP: SIFT, PolyPhen, AlphaMissense, CADD, REVEL, SpliceAI, EVE, gnomAD constraint)
3. Population Frequencies (gnomAD exome/genome/EAS)
4. GTEx Tissue Expression (mRNA TPM)
5. ClinVar Annotation (local + NCBI)
6. OMIM Gene-Phenotype Associations
7. UniProt Protein Information
8. Literature Search (Europe PMC)
9. ACMG Evidence-Weighted Classification
10. Interpretation Summary
