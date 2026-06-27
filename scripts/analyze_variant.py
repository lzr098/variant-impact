#!/usr/bin/env python3
"""
GRCh38 Variant Functional Impact Analyzer v2.0

Analyzes a single GRCh38 variant with:
- Ensembl VEP (SIFT, PolyPhen, AlphaMissense, CADD, SpliceAI, REVEL)
- gnomAD v4.1 GraphQL (population AF, constraint metrics pLI/LOEUF)
- NCBI ClinVar (classification) + local ClinVar VCF fallback
- Local OMIM SQLite (gene-phenotype associations)
- UniProt (protein function) + GPA offline JSON fallback
- GTEx tissue expression (from VEP)
- Europe PMC (variant-specific literature)
- EVE (evolutionary model of variant effect)
- ACMG evidence-weighted classification engine

Input: chrom:pos:ref:alt, HGVS, rsID, NM_:c., or VCF-style tab-separated
Output: structured JSON + Markdown + PDF
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import re
import sqlite3
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
from urllib.parse import urlencode

import requests

# v2.0.1: optionally compose markdown via shared ReportComposer when available.
_REPORT_COMPOSER_AVAILABLE = False
try:
    sys.path.insert(0, str(Path.home() / ".workbuddy" / "skills" / "dgra-genomic-risk" / "scripts"))
    from report_composer import ReportComposer, ReportContext, ReportSection
    _REPORT_COMPOSER_AVAILABLE = True
except Exception:
    ReportComposer = None  # type: ignore
    ReportContext = None  # type: ignore
    ReportSection = None  # type: ignore

logger = logging.getLogger(__name__)

# ── Paths ──────────────────────────────────────────────────────────
DEFAULT_OMIM_DB = Path.home() / ".workbuddy" / "data" / "omim" / "omim.db"
CLINVAR_VCF = Path.home() / ".workbuddy" / "data" / "clinvar" / "clinvar.vcf.gz"
GPA_OFFLINE_DIR = Path.home() / ".workbuddy" / "skills" / "dgra-genomic-risk" / "references" / "offline_data"
BCFTOOLS_BIN = os.environ.get("BCFTOOLS", "/opt/homebrew/bin/bcftools")
CLINGEN_DIR = Path.home() / ".workbuddy" / "data" / "clingen"
CLINGEN_DOSAGE_TSV = CLINGEN_DIR / "ClinGen_gene_curation_list_GRCh38.tsv"
CLINGEN_VALIDITY_TSV = CLINGEN_DIR / "ClinGen_gene_validity_curations.tsv"

# ── ACMG Constants ─────────────────────────────────────────────────
ACMG_BENIGN = "benign"
ACMG_LIKELY_BENIGN = "likely_benign"
ACMG_VUS = "vus"
ACMG_LIKELY_PATHOGENIC = "likely_pathogenic"
ACMG_PATHOGENIC = "pathogenic"


class Variant:
    """Canonical GRCh38 variant representation."""

    def __init__(
        self,
        raw: str,
        chrom: str,
        pos: int,
        ref: str,
        alt: str,
        rsid: Optional[str] = None,
        hgvs_g: Optional[str] = None,
        qc: Optional[Dict[str, Any]] = None,
    ):
        self.raw = raw
        self.chrom = chrom
        self.pos = pos
        self.ref = ref
        self.alt = alt
        self.rsid = rsid
        self.hgvs_g = hgvs_g or (f"{chrom}:g.{pos}{ref}>{alt}" if chrom else "")
        self.qc = qc or {}

    def __repr__(self) -> str:
        return f"Variant({self.hgvs_g})"


# ═══════════════════════════════════════════════════════════════════
# Parsing
# ═══════════════════════════════════════════════════════════════════

def _normalize_chrom(chrom: str) -> str:
    chrom = chrom.strip().lower().replace("chr", "")
    if chrom in ("x", "y", "m", "mt"):
        return chrom.upper()
    return chrom


def _parse_qc_fields(fields: List[str], start_idx: int) -> Dict[str, Any]:
    """Parse optional QC fields from VCF-style format: KEY=VALUE."""
    qc: Dict[str, Any] = {}
    for f in fields[start_idx:]:
        if "=" in f:
            k, v = f.split("=", 1)
            try:
                qc[k] = float(v) if "." in v or "e" in v.lower() else int(v)
            except ValueError:
                qc[k] = v
    return qc


def parse_variant(variant_str: str) -> Variant:
    """Parse a variant from multiple supported formats.

    Supported:
    - chrom:pos:ref:alt  (e.g., chr2:21007456:G:C)
    - HGVS genomic       (e.g., 2:g.21007456G>C)
    - rsID               (e.g., rs755753065)
    - HGVS coding        (e.g., NM_000384.3:c.9412C>G)
    - VCF-style tab-separated (e.g., chr2\\t21007456\\t.\\tG\\tA\\tDP=50\\tVAF=0.45\\tGT=0/1)
    """
    variant_str = variant_str.strip()

    # Detect VCF-style: tab-separated with chrom and pos
    if "\t" in variant_str:
        parts = variant_str.split("\t")
        if len(parts) >= 4:
            chrom = _normalize_chrom(parts[0])
            try:
                pos = int(parts[1])
            except ValueError:
                raise ValueError(f"Invalid VCF position: {parts[1]}")
            # parts[2] is ID (ignore)
            ref = parts[3].upper()
            alt = parts[4].upper() if len(parts) > 4 else "."
            qc = _parse_qc_fields(parts, 5)
            return Variant(
                raw=variant_str,
                chrom=chrom,
                pos=pos,
                ref=ref,
                alt=alt,
                hgvs_g=f"{chrom}:g.{pos}{ref}>{alt}" if ref != "." else "",
                qc=qc,
            )

    # rsID
    if variant_str.lower().startswith("rs"):
        return Variant(
            raw=variant_str, chrom="", pos=0, ref="", alt="",
            rsid=variant_str.lower(), hgvs_g="",
        )

    # HGVS genomic: 2:g.21007456G>C
    m = re.match(r"^(chr)?([0-9XYMTxymt]+):g\.(\d+)([ACGTNacgtn]+)>([ACGTNacgtn]+)$", variant_str)
    if m:
        chrom = _normalize_chrom(m.group(2))
        pos = int(m.group(3))
        ref = m.group(4).upper()
        alt = m.group(5).upper()
        return Variant(raw=variant_str, chrom=chrom, pos=pos, ref=ref, alt=alt,
                       hgvs_g=f"{chrom}:g.{pos}{ref}>{alt}")

    # chrom:pos:ref:alt  (space or colon separated)
    if ":" in variant_str:
        parts = variant_str.replace(":", " ").split()
        if len(parts) >= 4:
            chrom = _normalize_chrom(parts[0])
            pos = int(parts[1])
            ref = parts[2].upper()
            alt = parts[3].upper()
            return Variant(raw=variant_str, chrom=chrom, pos=pos, ref=ref, alt=alt,
                           hgvs_g=f"{chrom}:g.{pos}{ref}>{alt}")

    # HGVS coding
    m = re.match(r"^(NM_[0-9]+\.[0-9]+):c\.(.+)$", variant_str)
    if m:
        return Variant(raw=variant_str, chrom="", pos=0, ref="", alt="", hgvs_g=variant_str)

    raise ValueError(
        f"Unsupported variant format: {variant_str}. "
        "Expected: chr:pos:ref:alt, HGVS, rsID, NM_:c., or VCF tab-separated"
    )


# ═══════════════════════════════════════════════════════════════════
# HTTP helpers
# ═══════════════════════════════════════════════════════════════════

def _session(proxy: Optional[str] = None) -> requests.Session:
    sess = requests.Session()
    sess.trust_env = False
    if proxy:
        sess.proxies = {"http": proxy, "https": proxy}
    return sess


def _request(sess: requests.Session, method: str, url: str, **kwargs) -> Optional[Any]:
    for attempt in range(3):
        try:
            r = sess.request(method, url, timeout=60, **kwargs)
            if r.status_code == 200:
                return r.json()
            if r.status_code in (429, 502, 503, 504):
                time.sleep(2 ** attempt)
                continue
            return None
        except Exception:
            if attempt == 2:
                return None
            time.sleep(2 ** attempt)
    return None


# ═══════════════════════════════════════════════════════════════════
# Ensembl VEP
# ═══════════════════════════════════════════════════════════════════

def resolve_rsid(rsid: str, proxy: Optional[str] = None) -> Optional[Variant]:
    sess = _session(proxy)
    url = f"https://rest.ensembl.org/variation/human/{rsid.lower()}"
    data = _request(sess, "GET", url, headers={"Content-Type": "application/json"}, params={"pops": 0})
    if not data or "mappings" not in data:
        return None
    for mapping in data["mappings"]:
        if mapping.get("assembly_name") == "GRCh38":
            chrom = _normalize_chrom(mapping.get("seq_region_name", ""))
            pos = mapping.get("start")
            allele_string = mapping.get("allele_string", "")
            parts = allele_string.split("/") if allele_string else []
            if chrom and pos and len(parts) == 2:
                return Variant(raw=rsid, chrom=chrom, pos=int(pos),
                               ref=parts[0].upper(), alt=parts[1].upper(), rsid=rsid.lower(),
                               hgvs_g=f"{chrom}:g.{pos}{parts[0].upper()}>{parts[1].upper()}")
    return None


def query_vep(variant: Variant, proxy: Optional[str] = None, offline: bool = False) -> Tuple[Dict[str, Any], Variant]:
    """Query Ensembl VEP with extended plugins."""
    if offline:
        return {"error": "VEP requires network in online mode"}, variant

    sess = _session(proxy)
    payload = {
        "hgvs_notations": [variant.hgvs_g],
        "AlphaMissense": True,
        "CADD": True,
        "SpliceAI": True,
        "REVEL": True,
        "canonical": True,
        "mane": True,
        "numbers": True,
    }
    data = _request(sess, "POST", "https://rest.ensembl.org/vep/human/hgvs",
                    headers={"Content-Type": "application/json"}, json=payload)
    if not data or not isinstance(data, list):
        return {"error": "VEP returned no data"}, variant

    top = data[0]
    updated_variant = _update_variant_from_vep(variant, top)
    transcript = _pick_canonical_transcript(top.get("transcript_consequences", []))

    rsid = _resolve_rsid_from_vep(top, updated_variant.rsid)
    cdna, protein = _extract_hgvs(transcript)

    result: Dict[str, Any] = {
        "query": updated_variant.hgvs_g,
        "input": updated_variant.raw,
        "rsid": rsid,
        "gene_symbol": transcript.get("gene_symbol") if transcript else None,
        "transcript": transcript.get("transcript_id") if transcript else None,
        "cdna": cdna,
        "protein": protein,
        "protein_start": transcript.get("protein_start") if transcript else None,
        "protein_end": transcript.get("protein_end") if transcript else None,
        "amino_acids": transcript.get("amino_acids") if transcript else None,
        "consequence_terms": transcript.get("consequence_terms") if transcript else None,
        "sift": _extract_sift(transcript),
        "polyphen": _extract_polyphen(transcript),
        "alphamissense": _extract_alphamissense(transcript),
        "cadd_phred": _extract_cadd(top, transcript),
        "spliceai": _extract_spliceai(transcript),
        "revel": _extract_revel(transcript),
        "gnomad_frequencies": _extract_frequencies(top),
        "gtex_expression": _extract_gtex(transcript),
        "all_transcript_consequences": top.get("transcript_consequences", []),
    }
    return result, updated_variant


def _pick_canonical_transcript(consequences: List[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    if not consequences:
        return None
    for tc in consequences:
        if tc.get("mane_select"):
            return tc
    for tc in consequences:
        if tc.get("canonical") == 1:
            return tc
    return consequences[0]


def _update_variant_from_vep(variant: Variant, top: Dict[str, Any]) -> Variant:
    rsid = _resolve_rsid_from_vep(top, variant.rsid)
    if variant.chrom and variant.pos and variant.ref and variant.alt:
        if rsid != variant.rsid:
            return Variant(raw=variant.raw, chrom=variant.chrom, pos=variant.pos,
                           ref=variant.ref, alt=variant.alt, rsid=rsid,
                           hgvs_g=variant.hgvs_g, qc=variant.qc)
        return variant

    chrom = top.get("seq_region_name")
    pos = top.get("start")
    allele_string = top.get("allele_string", "")
    parts = allele_string.split("/") if allele_string else []
    if chrom and pos and len(parts) == 2:
        return Variant(raw=variant.raw, chrom=_normalize_chrom(str(chrom)), pos=int(pos),
                       ref=parts[0].upper(), alt=parts[1].upper(), rsid=rsid,
                       hgvs_g=f"{_normalize_chrom(str(chrom))}:g.{pos}{parts[0].upper()}>{parts[1].upper()}",
                       qc=variant.qc)
    return variant


def _resolve_rsid_from_vep(top: Dict[str, Any], fallback: Optional[str]) -> Optional[str]:
    if fallback and fallback.lower().startswith("rs"):
        return fallback
    for cv in top.get("colocated_variants", []):
        cid = cv.get("id", "")
        if isinstance(cid, str) and cid.lower().startswith("rs"):
            return cid
    return fallback


def _extract_sift(tc: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    if not tc: return None
    pred = tc.get("sift_prediction")
    score = tc.get("sift_score")
    if pred is None and score is None: return None
    return {"prediction": pred, "score": score}


def _extract_polyphen(tc: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    if not tc: return None
    pred = tc.get("polyphen_prediction")
    score = tc.get("polyphen_score")
    if pred is None and score is None: return None
    return {"prediction": pred, "score": score}


def _extract_alphamissense(tc: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    if not tc: return None
    am = tc.get("alphamissense", {})
    if not am: return None
    return {"class": am.get("am_class"), "pathogenicity": am.get("am_pathogenicity")}


def _extract_cadd(top: Dict[str, Any], transcript: Optional[Dict[str, Any]]) -> Optional[float]:
    if transcript and transcript.get("cadd_phred") is not None:
        return transcript.get("cadd_phred")
    return top.get("cadd_phred")


def _extract_spliceai(tc: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    if not tc: return None
    sai = tc.get("spliceai", {})
    if not sai: return None
    return {"DS_AG": sai.get("DS_AG"), "DS_AL": sai.get("DS_AL"),
            "DS_DG": sai.get("DS_DG"), "DS_DL": sai.get("DS_DL")}


def _extract_revel(tc: Optional[Dict[str, Any]]) -> Optional[float]:
    """Extract REVEL score from VEP transcript consequence."""
    if not tc: return None
    return tc.get("revel_score")


def _extract_frequencies(top: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    colocated = top.get("colocated_variants", [])
    if not colocated: return None
    freqs = colocated[0].get("frequencies", {})
    alt_freqs = next(iter(freqs.values()), {}) if freqs else {}
    if not alt_freqs: return None
    return {k: v for k, v in alt_freqs.items() if k.startswith("gnomad") and v is not None} or None


def _extract_gtex(tc: Optional[Dict[str, Any]]) -> Optional[Dict[str, float]]:
    """Extract GTEx tissue expression from VEP transcript consequence."""
    if not tc:
        return None
    gtex = tc.get("gtex_gene_tpm")
    if not gtex:
        return None
    if isinstance(gtex, dict):
        return {k: float(v) if isinstance(v, (int, float, str)) and v else 0.0 for k, v in gtex.items()}
    if isinstance(gtex, str):
        result = {}
        for pair in gtex.split(";"):
            pair = pair.strip()
            if ":" in pair:
                tissue, val = pair.split(":", 1)
                try:
                    result[tissue.strip()] = float(val.strip())
                except ValueError:
                    pass
        return result if result else None
    return None


def _extract_hgvs(tc: Optional[Dict[str, Any]]) -> Tuple[Optional[str], Optional[str]]:
    if not tc: return None, None
    cdna = tc.get("hgvsc")
    protein = tc.get("hgvsp")
    return cdna, protein


def _short_protein_change(hgvs_p: str) -> Optional[str]:
    m = re.match(r"^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$", hgvs_p)
    if not m: return None
    return f"p.{m.group(1)[0].upper()}{m.group(2)}{m.group(3)[0].upper()}"


def _aa_long(aa: str) -> str:
    table = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "E": "Glu",
             "Q": "Gln", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
             "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
             "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Xaa"}
    return table.get(aa.upper(), aa)


# ═══════════════════════════════════════════════════════════════════
# gnomAD GraphQL (extended with constraint)
# ═══════════════════════════════════════════════════════════════════

def query_gnomad(variant: Variant, proxy: Optional[str] = None, offline: bool = False) -> Dict[str, Any]:
    if offline or not variant.chrom or not variant.pos:
        return {"error": "Cannot query gnomAD in offline mode or without chrom/pos"}

    sess = _session(proxy)
    query = """
    query GetVariant($chrom: String!, $start: Int!, $stop: Int!, $dataset: DatasetId!) {
      region(chrom: $chrom, start: $start, stop: $stop, reference_genome: GRCh38) {
        variants(dataset: $dataset) {
          variant_id
          exome { ac an af }
          genome { ac an af }
        }
      }
    }
    """
    variables = {
        "chrom": variant.chrom,
        "start": max(1, variant.pos - 5),
        "stop": variant.pos + 5,
        "dataset": "gnomad_r4",
    }
    data = _request(sess, "POST", "https://gnomad.broadinstitute.org/api/",
                    json={"query": query, "variables": variables},
                    headers={"Content-Type": "application/json"})
    if not data or "data" not in data:
        return {"error": "gnomAD returned no data"}

    target_id = f"{variant.chrom}-{variant.pos}-{variant.ref}-{variant.alt}"
    variants = data["data"]["region"]["variants"]
    for v in variants:
        if v["variant_id"] == target_id:
            return {"variant_id": v["variant_id"], "exome": v.get("exome"), "genome": v.get("genome")}
    return {"error": f"Variant {target_id} not found in gnomAD"}


def query_gnomad_constraint(gene_symbol: str, proxy: Optional[str] = None, offline: bool = False) -> Dict[str, Any]:
    """Query gnomAD constraint metrics (pLI, LOEUF) for a gene."""
    if offline:
        return {}
    sess = _session(proxy)
    query = """
    query GetConstraint($gene_symbol: String!) {
      gene(gene_symbol: $gene_symbol, reference_genome: GRCh38) {
        gene_id
        symbol
        gnomad_constraint {
          pLI
          oe_lof
          oe_lof_upper
          oe_mis
          oe_mis_upper
        }
      }
    }
    """
    data = _request(sess, "POST", "https://gnomad.broadinstitute.org/api/",
                    json={"query": query, "variables": {"gene_symbol": gene_symbol}},
                    headers={"Content-Type": "application/json"})
    if not data or "data" not in data or not data["data"].get("gene"):
        return {}
    gene_data = data["data"]["gene"]
    gnomad_constraint = gene_data.get("gnomad_constraint") or {}
    return {
        "pli": gnomad_constraint.get("pLI"),
        "oe_lof": gnomad_constraint.get("oe_lof"),
        "oe_lof_upper": gnomad_constraint.get("oe_lof_upper"),
        "oe_mis": gnomad_constraint.get("oe_mis"),
        "oe_mis_upper": gnomad_constraint.get("oe_mis_upper"),
    }


# ═══════════════════════════════════════════════════════════════════
# ClinVar (local + remote)
# ═══════════════════════════════════════════════════════════════════

def query_clinvar(variant: Variant, vep: Dict[str, Any], proxy: Optional[str] = None,
                  offline: bool = False) -> Dict[str, Any]:
    """Query ClinVar: local VCF first, then NCBI E-utilities fallback."""
    # Always try local first (fast, offline-capable)
    local = _query_clinvar_local(variant)
    if local and not local.get("error"):
        return local

    if offline:
        return {"error": "No ClinVar annotation found (offline mode)"}

    # Fallback to NCBI E-utilities
    sess = _session(proxy)
    rsid = variant.rsid or vep.get("rsid")
    if rsid and rsid.lower().startswith("rs"):
        uid = _clinvar_search_uid(sess, rsid)
        if uid:
            data = _clinvar_esummary(sess, uid)
            if data:
                return data

    if variant.hgvs_g:
        uid = _clinvar_search_uid(sess, variant.hgvs_g)
        if uid:
            data = _clinvar_esummary(sess, uid)
            if data:
                return data

    return {"error": "No ClinVar annotation found"}


def _query_clinvar_local(variant: Variant) -> Dict[str, Any]:
    """Query local ClinVar VCF for a specific variant."""
    if not variant.chrom or not variant.pos:
        return {"error": "No coordinates for local ClinVar query"}
    if not CLINVAR_VCF.exists():
        return {"error": "ClinVar VCF not found"}
    if not os.path.exists(BCFTOOLS_BIN):
        return {"error": "bcftools not found"}

    region = f"chr{variant.chrom}" if not variant.chrom.startswith("chr") else variant.chrom
    region_str = f"{region}:{variant.pos}-{variant.pos}"
    cmd = [
        BCFTOOLS_BIN, "query",
        "-r", region_str,
        "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/CLNSIG\t%INFO/CLNREVSTAT\t%INFO/CLNDN\t%INFO/CLNVC\n",
        str(CLINVAR_VCF),
    ]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
        for line in result.stdout.strip().split("\n"):
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 6:
                continue
            # Match alleles
            vcf_ref = parts[3]
            vcf_alt = parts[4]
            if vcf_ref != variant.ref or vcf_alt != variant.alt:
                continue
            rsid = parts[2] if parts[2] != "." else ""
            clnsig = parts[5]
            clnrev = parts[6] if len(parts) > 6 else ""
            clndn = parts[7].replace("_", " ") if len(parts) > 7 and parts[7] != "." else ""
            clnvc = parts[8] if len(parts) > 8 else ""

            # Map ClinSig to classification
            sig_map = {
                "Pathogenic": "Pathogenic",
                "Likely_pathogenic": "Likely pathogenic",
                "Uncertain_significance": "Uncertain significance",
                "Likely_benign": "Likely benign",
                "Benign": "Benign",
                "Conflicting_interpretations_of_pathogenicity": "Conflicting",
            }
            classification = sig_map.get(clnsig, clnsig)

            return {
                "accession": rsid or f"{variant.chrom}:{variant.pos}",
                "classification": classification,
                "review_status": clnrev.replace("_", " ") if clnrev else "",
                "last_evaluated": clnvc,
                "traits": [clndn] if clndn else [],
                "source": "local_clinvar_vcf",
            }
        return {"error": "Variant not found in local ClinVar VCF"}
    except Exception as e:
        return {"error": f"ClinVar local query error: {e}"}


def _clinvar_search_uid(sess: requests.Session, term: str) -> Optional[str]:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {"db": "clinvar", "term": term, "retmode": "json", "retmax": 1}
    data = _request(sess, "GET", url, params=params)
    if not data or "esearchresult" not in data: return None
    ids = data["esearchresult"].get("idlist", [])
    return ids[0] if ids else None


def _clinvar_esummary(sess: requests.Session, uid: str) -> Optional[Dict[str, Any]]:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
    params = {"db": "clinvar", "id": uid, "retmode": "json"}
    data = _request(sess, "GET", url, params=params)
    if not data or "result" not in data: return None
    result_obj = data["result"]
    uids = result_obj.get("uids", [])
    if not uids: return None
    raw = result_obj[uids[0]]
    return _parse_clinvar_record(raw)


def _parse_clinvar_record(raw: Dict[str, Any]) -> Dict[str, Any]:
    germline = raw.get("germline_classification", {})
    traits = []
    for trait_set in germline.get("trait_set") or raw.get("trait_set") or []:
        if isinstance(trait_set, dict):
            name = trait_set.get("trait_name")
            if isinstance(name, str): traits.append(name)
            elif isinstance(name, list): traits.extend(str(n) for n in name)
    return {
        "accession": raw.get("accession"),
        "classification": germline.get("description"),
        "review_status": germline.get("review_status"),
        "last_evaluated": germline.get("last_evaluated"),
        "traits": traits,
        "source": "ncbi_eutils",
    }


# ═══════════════════════════════════════════════════════════════════
# OMIM
# ═══════════════════════════════════════════════════════════════════

def query_omim(vep: Dict[str, Any], omim_db: Optional[Path] = None) -> Optional[Dict[str, Any]]:
    db_path = omim_db or DEFAULT_OMIM_DB
    if not db_path.exists():
        return None

    gene_symbol = vep.get("gene_symbol")
    if not gene_symbol:
        return None

    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    c = conn.cursor()
    c.execute("SELECT mim_number, title, geneMap FROM omim WHERE TRIM(hgnc_approved_gene_symbol) = ?",
              (gene_symbol,))
    row = c.fetchone()
    if not row:
        c.execute(
            "SELECT mim_number, title, geneMap FROM omim WHERE "
            "title LIKE ? OR title LIKE ? OR TRIM(symbols) = ? OR symbols LIKE ? OR symbols LIKE ?",
            (f"%{gene_symbol};%", f"%{gene_symbol} (%", gene_symbol, f"%{gene_symbol}\n%", f"{gene_symbol};%"))
        row = c.fetchone()
    conn.close()
    if not row: return None

    gene_map = _safe_json(row["geneMap"])
    phenotypes = _parse_omim_phenotypes(gene_map)
    return {"mim_number": row["mim_number"], "title": row["title"],
            "gene_symbol": gene_symbol, "phenotypes": phenotypes}


def _safe_json(value: Any) -> Any:
    if value is None: return None
    if isinstance(value, str):
        try: return json.loads(value)
        except json.JSONDecodeError: return value
    return value


def _parse_omim_phenotypes(gene_map: Any) -> List[Dict[str, Any]]:
    phenotypes: List[Dict[str, Any]] = []
    if not isinstance(gene_map, list): return phenotypes
    for entry in gene_map:
        if not isinstance(entry, dict): continue
        name = entry.get("Phenotype View")
        if name:
            phenotypes.append({"phenotype": name, "mim_number": entry.get("Phenotype MIM number"),
                               "inheritance": entry.get("Inheritance")})
            continue
        phenos = entry.get("phenotypes")
        if isinstance(phenos, list):
            for p in phenos:
                if isinstance(p, dict):
                    phenotypes.append({"phenotype": p.get("phenotype"), "mim_number": p.get("mim_number"),
                                       "inheritance": p.get("inheritance")})
    return phenotypes


# ═══════════════════════════════════════════════════════════════════
# UniProt + GPA offline fallback
# ═══════════════════════════════════════════════════════════════════

def query_uniprot(gene_symbol: str, protein_pos: Optional[int] = None,
                  proxy: Optional[str] = None, offline: bool = False) -> Dict[str, Any]:
    """Query UniProt, with GPA offline JSON fallback."""
    if offline:
        return _uniprot_from_gpa_offline(gene_symbol, protein_pos)

    # Try UniProt REST API first
    result = _query_uniprot_api(gene_symbol, protein_pos, proxy)
    if result and not result.get("error"):
        return result

    # Fallback to GPA offline
    gpa_result = _uniprot_from_gpa_offline(gene_symbol, protein_pos)
    if gpa_result and not gpa_result.get("error"):
        return gpa_result

    return result or {"error": f"No UniProt/GPA entry found for {gene_symbol}"}


def _query_uniprot_api(gene_symbol: str, protein_pos: Optional[int], proxy: Optional[str]) -> Dict[str, Any]:
    sess = _session(proxy)
    search_url = "https://rest.uniprot.org/uniprotkb/search"
    params = {"query": f"gene:{gene_symbol} AND organism_id:9606 AND reviewed:true",
              "fields": "accession,id,gene_names,protein_name,length", "format": "json", "size": 1}
    search_data = _request(sess, "GET", search_url, params=params)
    if not search_data or not search_data.get("results"):
        return {"error": f"No UniProt entry for {gene_symbol}"}

    entry = search_data["results"][0]
    accession = entry.get("primaryAccession")

    full_data = _request(sess, "GET", f"https://rest.uniprot.org/uniprotkb/{accession}.json")
    if not full_data:
        return {"error": f"Could not fetch UniProt entry {accession}"}

    function_texts = []
    for comment in full_data.get("comments", []):
        if comment.get("commentType") == "FUNCTION":
            for text in comment.get("texts", []):
                function_texts.append(text.get("value", ""))

    features_near = []
    if protein_pos:
        for feature in full_data.get("features", []):
            loc = feature.get("location", {})
            start = loc.get("start", {}).get("value")
            end = loc.get("end", {}).get("value")
            if start and end and int(start) <= protein_pos + 2 and int(end) >= protein_pos - 2:
                features_near.append({"type": feature.get("type"), "description": feature.get("description"),
                                      "start": start, "end": end})

    return {
        "accession": accession,
        "gene_symbol": gene_symbol,
        "protein_length": full_data.get("sequence", {}).get("length"),
        "protein_name": full_data.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value"),
        "function": " ".join(function_texts),
        "features_near_variant": features_near,
        "source": "uniprot_api",
    }


def _uniprot_from_gpa_offline(gene_symbol: str, protein_pos: Optional[int] = None) -> Dict[str, Any]:
    """Fallback: read UniProt data from GPA offline JSON cache."""
    gpa_path = GPA_OFFLINE_DIR / f"{gene_symbol}.json"
    if not gpa_path.exists():
        return {"error": f"No GPA offline data for {gene_symbol}"}

    try:
        with open(gpa_path) as f:
            data = json.load(f)
    except Exception:
        return {"error": f"Could not read GPA offline data for {gene_symbol}"}

    uniprot = data.get("uniprot", {})
    if isinstance(uniprot, list):
        uniprot = uniprot[0] if uniprot else {}

    acc = uniprot.get("accession", "")
    function = uniprot.get("function", "")
    length = uniprot.get("length")

    features_near = []
    if protein_pos and uniprot.get("features"):
        for feat in uniprot["features"]:
            start = feat.get("start")
            end = feat.get("end")
            if start and end and start <= protein_pos + 2 and end >= protein_pos - 2:
                features_near.append({"type": feat.get("type", ""), "description": feat.get("description", ""),
                                      "start": start, "end": end})

    return {
        "accession": acc,
        "gene_symbol": gene_symbol,
        "protein_length": length,
        "protein_name": uniprot.get("protein_name", ""),
        "function": function if isinstance(function, str) else " ".join(function) if isinstance(function, list) else "",
        "features_near_variant": features_near,
        "source": "gpa_offline_json",
    }


# ═══════════════════════════════════════════════════════════════════
# Literature (Europe PMC)
# ═══════════════════════════════════════════════════════════════════

def query_literature(variant: Variant, vep: Dict[str, Any], proxy: Optional[str] = None,
                     offline: bool = False) -> Dict[str, Any]:
    if offline:
        return {"query": "", "count": 0, "articles": []}

    sess = _session(proxy)
    protein = vep.get("protein")
    cdna = vep.get("cdna")
    parts = []
    if protein:
        parts.append(f'"{protein}"')
        short = _short_protein_change(protein)
        if short: parts.append(f'"{short}"')
    if cdna and cdna.startswith("c."):
        parts.append(f'"{cdna}"')
    if variant.rsid:
        parts.append(f'"{variant.rsid}"')
    elif variant.hgvs_g and not variant.hgvs_g.startswith("NM_"):
        parts.append(f'"{variant.hgvs_g}"')

    query = " OR ".join(parts) if parts else f'"{variant.raw}"'
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    params = {"query": query, "format": "json", "pageSize": 10}
    data = _request(sess, "GET", url, params=params)
    if not data:
        return {"query": query, "count": 0, "articles": []}

    articles = []
    for rslt in data.get("resultList", {}).get("result", []):
        articles.append({"title": rslt.get("title"), "authors": rslt.get("authorString"),
                         "journal": rslt.get("journalTitle"), "year": rslt.get("pubYear"),
                         "pmid": rslt.get("pmid"), "doi": rslt.get("doi")})
    return {"query": query, "count": data.get("hitCount", 0), "articles": articles}


# ═══════════════════════════════════════════════════════════════════
# EVE (Evolutionary model of Variant Effect)
# ═══════════════════════════════════════════════════════════════════

def query_eve(variant: Variant, vep: Dict[str, Any], proxy: Optional[str] = None,
              offline: bool = False) -> Optional[Dict[str, Any]]:
    """Query EVE model for missense variant pathogenicity prediction."""
    if offline or not variant.chrom or not variant.pos:
        return None
    if not vep.get("protein") or "Ter" in str(vep.get("protein", "")):
        return None  # EVE only works on missense variants

    sess = _session(proxy)
    # EVE uses format: {gene_name}-{uniprot_acc}-{pos}-{ref_aa}-{alt_aa}
    gene_symbol = vep.get("gene_symbol", "")
    protein = vep.get("protein", "")
    m = re.match(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$", str(protein))
    if not m: return None

    ref_aa = _aa_long(m.group(1))
    pos = int(m.group(2))
    alt_aa = _aa_long(m.group(3))

    # Try the EVE REST API
    try:
        url = "https://evemodel.org/api/v1/predict"
        payload = {
            "gene_name": gene_symbol,
            "mutations": [f"{gene_symbol}-{pos}-{m.group(1)[0].upper()}-{m.group(3)[0].upper()}"],
        }
        data = _request(sess, "POST", url, json=payload,
                        headers={"Content-Type": "application/json", "Accept": "application/json"})
        if data and isinstance(data, dict):
            # Response format varies; extract score
            preds = data.get("predictions", [])
            if preds and isinstance(preds, list):
                p = preds[0]
                eve_score = p.get("eve_score") or p.get("score")
                eve_class = p.get("eve_class") or p.get("classification")
                if eve_score is not None:
                    return {"score": float(eve_score), "class": eve_class, "source": "evemodel_api"}
    except Exception:
        pass

    return None


# ═══════════════════════════════════════════════════════════════════
# ACMG Evidence-Based Interpretation Engine
# ═══════════════════════════════════════════════════════════════════

def _get_gnomad_eas_af(vep: Dict[str, Any]) -> Optional[float]:
    """Extract best gnomAD EAS AF from VEP frequencies."""
    freqs = vep.get("gnomad_frequencies") or {}
    for key in ("gnomade_eas", "gnomadg_eas"):
        v = freqs.get(key)
        if isinstance(v, (int, float)):
            return float(v)
    return None


def _get_gnomad_global_af(vep: Dict[str, Any], gnomad: Dict[str, Any]) -> Optional[float]:
    """Get best global AF estimate."""
    for source in ("exome", "genome"):
        g = gnomad.get(source, {})
        if isinstance(g, dict) and g.get("af") is not None:
            return float(g["af"])
    freqs = vep.get("gnomad_frequencies") or {}
    for key in ("gnomade", "gnomadg"):
        v = freqs.get(key)
        if isinstance(v, (int, float)):
            return float(v)
    return None


def _is_lof_variant(vep: Dict[str, Any]) -> bool:
    """Check if variant is a predicted loss-of-function."""
    consequences = vep.get("consequence_terms", []) or []
    lof_terms = {"stop_gained", "frameshift_variant", "splice_donor_variant",
                 "splice_acceptor_variant", "start_lost"}
    return bool(set(consequences) & lof_terms)


def _is_missense(vep: Dict[str, Any]) -> bool:
    consequences = vep.get("consequence_terms", []) or []
    return "missense_variant" in consequences


def _is_splice_altered(vep: Dict[str, Any]) -> bool:
    sai = vep.get("spliceai") or {}
    max_delta = max(
        sai.get("DS_AG", 0) or 0,
        sai.get("DS_AL", 0) or 0,
        sai.get("DS_DG", 0) or 0,
        sai.get("DS_DL", 0) or 0,
    )
    return max_delta >= 0.2


def _clinvar_star_count(clinvar: Dict[str, Any]) -> int:
    """Estimate ClinVar star rating from review_status.
    Handles both underscore format (local VCF) and space format (NCBI esummary).
    """
    status = (clinvar.get("review_status") or "").lower().replace("_", " ")
    if "practice guideline" in status:
        return 4
    if "reviewed by expert panel" in status:
        return 3
    if "multiple submitters" in status and "criteria provided" in status:
        return 2
    if "single submitter" in status and "criteria provided" in status:
        return 1
    if "no assertion" in status:
        return 0
    # Local ClinVar VCF may store review status differently
    if "reviewed_by_expert_panel" in status:
        return 3
    if "practice_guideline" in status:
        return 4
    return 0


def build_acmg_evidence(vep: Dict[str, Any], gnomad: Dict[str, Any], clinvar: Dict[str, Any],
                        constraint: Dict[str, Any], uniprot: Dict[str, Any],
                        clingen: Optional[Dict[str, Any]] = None,
                        eve: Optional[Dict[str, Any]] = None,
                        second_variant_pathogenic: bool = False) -> Dict[str, Any]:
    """Build ACMG evidence items and classify variant.

    Args:
        clingen: ClinGen dosage sensitivity + gene-disease validity data.
        second_variant_pathogenic: If True, a second pathogenic variant in trans
            is known (for recessive disorders).
    """
    evidence: List[Dict[str, Any]] = []
    pathogenic_weight = 0
    benign_weight = 0

    consequences = vep.get("consequence_terms", []) or []
    global_af = _get_gnomad_global_af(vep, gnomad)
    eas_af = _get_gnomad_eas_af(vep)
    pli = constraint.get("pli")
    oe_lof_upper = constraint.get("oe_lof_upper")
    cadd = vep.get("cadd_phred")
    revel = vep.get("revel")
    sai = vep.get("spliceai") or {}
    clinvar_class = (clinvar.get("classification") or "").lower()
    clinvar_stars = _clinvar_star_count(clinvar)

    # ── Benign criteria (assessed first to exclude) ──
    # BA1: Allele frequency > 5% in any population
    if global_af is not None and global_af > 0.05:
        evidence.append({"criterion": "BA1", "strength": "Stand-alone",
                         "description": f"gnomAD global AF={global_af:.2e} > 5% — common polymorphism"})
        benign_weight += 8
    elif eas_af is not None and eas_af > 0.05:
        evidence.append({"criterion": "BA1", "strength": "Stand-alone",
                         "description": f"gnomAD EAS AF={eas_af:.2e} > 5% in East Asians"})
        benign_weight += 8

    # BS1: AF > expected for disorder (conservative: > 1%)
    if global_af is not None and global_af > 0.01:
        evidence.append({"criterion": "BS1", "strength": "Strong",
                         "description": f"gnomAD AF={global_af:.2e} > 1% — too common for rare disease"})
        benign_weight += 4

    # BP4: Multiple in-silico tools predict benign
    if _is_missense(vep):
        silico_benign = 0
        if revel is not None and revel < 0.25: silico_benign += 1
        if cadd is not None and cadd < 15: silico_benign += 1
        am = vep.get("alphamissense", {}) or {}
        if am.get("class") == "likely_benign": silico_benign += 1
        if silico_benign >= 2:
            evidence.append({"criterion": "BP4", "strength": "Supporting",
                             "description": f"Multiple in-silico tools predict benign (REVEL={revel}, CADD={cadd})"})
            benign_weight += 1

    # ── Pathogenic criteria ──
    # PVS1: Null variant — prefer ClinGen HI score > pLI/LOEUF
    hi_score: Optional[str] = None
    if clingen and clingen.get("dosage"):
        hi_score = clingen["dosage"].get("hi_score")

    if _is_lof_variant(vep):
        if hi_score == "3":
            evidence.append({"criterion": "PVS1", "strength": "Very Strong",
                             "description": "ClinGen: sufficient evidence for haploinsufficiency (HI=3); LOF variant"})
            pathogenic_weight += 8
        elif hi_score == "2":
            evidence.append({"criterion": "PVS1_Strong", "strength": "Strong",
                             "description": "ClinGen: some evidence for haploinsufficiency (HI=2); LOF variant"})
            pathogenic_weight += 4
        elif hi_score == "1":
            evidence.append({"criterion": "PVS1_Moderate", "strength": "Moderate",
                             "description": "ClinGen: little evidence for haploinsufficiency (HI=1); LOF variant"})
            pathogenic_weight += 2
        elif hi_score == "30":
            # Autosomal recessive — HI not applicable; fall back to pLI
            if pli is not None and pli > 0.9:
                evidence.append({"criterion": "PVS1", "strength": "Very Strong",
                                 "description": f"LOF variant; pLI={pli}>0.9 (ClinGen HI=AR, fallback to constraint)"})
                pathogenic_weight += 8
            elif oe_lof_upper is not None and oe_lof_upper < 0.35:
                evidence.append({"criterion": "PVS1_Strong", "strength": "Strong",
                                 "description": f"LOF variant; LOEUF={oe_lof_upper}<0.35 (ClinGen HI=AR, fallback)"})
                pathogenic_weight += 4
            else:
                evidence.append({"criterion": "PVS1_Moderate", "strength": "Moderate",
                                 "description": "LOF variant; ClinGen HI=AR, no constraint data"})
                pathogenic_weight += 2
        else:
            # HI score unknown or 0 — use original pLI/LOEUF logic
            if pli is not None and pli > 0.9:
                evidence.append({"criterion": "PVS1", "strength": "Very Strong",
                                 "description": f"LOF variant in gene with pLI={pli} (LOF-intolerant)"})
                pathogenic_weight += 8
            elif oe_lof_upper is not None and oe_lof_upper < 0.35:
                evidence.append({"criterion": "PVS1_Strong", "strength": "Strong",
                                 "description": f"LOF variant; LOEUF={oe_lof_upper} (constraint upper < 0.35)"})
                pathogenic_weight += 4
            else:
                evidence.append({"criterion": "PVS1_Moderate", "strength": "Moderate",
                                 "description": "LOF variant; no constraint data available"})
                pathogenic_weight += 2

    # PS1/PP5: ClinVar pathogenic with high review status
    if "pathogenic" in clinvar_class and clinvar_stars >= 3:
        evidence.append({"criterion": "PS1", "strength": "Strong",
                         "description": f"ClinVar Pathogenic, ★{clinvar_stars} (expert panel/practice guideline)"})
        pathogenic_weight += 4
    elif "pathogenic" in clinvar_class and clinvar_stars >= 2:
        evidence.append({"criterion": "PP5_Strong", "strength": "Strong",
                         "description": f"ClinVar Pathogenic, ★★ (multiple submitters)"})
        pathogenic_weight += 4
    elif "pathogenic" in clinvar_class and clinvar_stars >= 1:
        evidence.append({"criterion": "PP5", "strength": "Supporting",
                         "description": f"ClinVar Pathogenic, ★ (single submitter with criteria)"})
        pathogenic_weight += 1
    elif "pathogenic" in clinvar_class:
        evidence.append({"criterion": "PP5", "strength": "Supporting",
                         "description": f"ClinVar {clinvar.get('classification')}, ★{clinvar_stars} (no assertion criteria)"})
        pathogenic_weight += 1

    if "likely_pathogenic" in clinvar_class and clinvar_stars >= 2:
        evidence.append({"criterion": "PP5_Moderate", "strength": "Moderate",
                         "description": f"ClinVar Likely Pathogenic, ★★"})
        pathogenic_weight += 2

    # PM2: Absent/very rare in population databases
    if global_af is not None and global_af < 1e-5:
        evidence.append({"criterion": "PM2", "strength": "Moderate",
                         "description": f"gnomAD AF={global_af:.2e} — extremely rare"})
        pathogenic_weight += 2
    elif global_af is not None and global_af < 1e-4:
        evidence.append({"criterion": "PM2_Supporting", "strength": "Supporting",
                         "description": f"gnomAD AF={global_af:.2e} — very rare"})
        pathogenic_weight += 1

    # PM3: Second pathogenic variant in trans (recessive disorder)
    if second_variant_pathogenic:
        evidence.append({"criterion": "PM3_Strong", "strength": "Strong",
                         "description": "Second pathogenic variant confirmed in trans (recessive disease model)"})
        pathogenic_weight += 4

    # PS3/PP3: In-silico evidence
    max_spliceai = max(sai.get("DS_AG", 0) or 0, sai.get("DS_AL", 0) or 0,
                       sai.get("DS_DG", 0) or 0, sai.get("DS_DL", 0) or 0)
    if max_spliceai >= 0.5:
        evidence.append({"criterion": "PS3_Supporting", "strength": "Supporting",
                         "description": f"SpliceAI max delta={max_spliceai} — strong splice prediction"})
        pathogenic_weight += 1
    elif max_spliceai >= 0.2:
        evidence.append({"criterion": "PP3_Splice", "strength": "Supporting",
                         "description": f"SpliceAI delta={max_spliceai} — moderate splice prediction"})
        pathogenic_weight += 1

    if _is_missense(vep):
        if revel is not None and revel > 0.75:
            evidence.append({"criterion": "PP3", "strength": "Supporting",
                             "description": f"REVEL={revel} — damaging prediction"})
            pathogenic_weight += 1
        elif cadd is not None and cadd >= 25:
            evidence.append({"criterion": "PP3", "strength": "Supporting",
                             "description": f"CADD phred={cadd} — highly deleterious"})
            pathogenic_weight += 1

    if eve and eve.get("score", 0) > 0.7:
        evidence.append({"criterion": "PP3_EVE", "strength": "Supporting",
                         "description": f"EVE score={eve['score']:.3f} — evolutionary constraint"})
        pathogenic_weight += 1

    # PP4: Gene-disease validity from ClinGen
    if clingen and clingen.get("validity"):
        best_val = _best_gene_validity(clingen["validity"])
        if best_val == "Definitive":
            evidence.append({"criterion": "PP4", "strength": "Strong",
                             "description": "ClinGen gene-disease validity: Definitive"})
            pathogenic_weight += 4
        elif best_val == "Strong":
            evidence.append({"criterion": "PP4_Moderate", "strength": "Moderate",
                             "description": "ClinGen gene-disease validity: Strong"})
            pathogenic_weight += 2
        elif best_val == "Moderate":
            evidence.append({"criterion": "PP4_Supporting", "strength": "Supporting",
                             "description": "ClinGen gene-disease validity: Moderate"})
            pathogenic_weight += 1
        elif best_val in ("Disputed", "Refuted"):
            evidence.append({"criterion": "PP4_Disputed", "strength": "Supporting",
                             "description": f"ClinGen gene-disease validity: {best_val} — caution advised"})
            # No weight change — informational only

    # ── Classification ──
    if benign_weight >= 8:
        classification = ACMG_BENIGN
    elif benign_weight >= 4:
        classification = ACMG_LIKELY_BENIGN
    elif pathogenic_weight >= 10:
        classification = ACMG_PATHOGENIC
    elif pathogenic_weight >= 6:
        classification = ACMG_LIKELY_PATHOGENIC
    elif pathogenic_weight >= 2:
        classification = f"{ACMG_VUS}_favor_pathogenic"
    elif benign_weight >= 2:
        classification = f"{ACMG_VUS}_favor_benign"
    else:
        classification = ACMG_VUS

    return {
        "classification": classification,
        "evidence_items": evidence,
        "pathogenic_score": pathogenic_weight,
        "benign_score": benign_weight,
    }


# ═══════════════════════════════════════════════════════════════════
# Markdown Report Generation
# ═══════════════════════════════════════════════════════════════════

def _val(v: Any, default: str = "N/A") -> str:
    if v is None or v == "" or v == []: return default
    return str(v)


def build_markdown(result: Dict[str, Any]) -> str:
    v = result["variant"]
    vep = result.get("vep", {})
    gnomad = result.get("gnomad", {})
    clinvar = result.get("clinvar", {})
    omim = result.get("omim", {})
    uniprot = result.get("uniprot", {})
    lit = result.get("literature", {})
    acmg = result.get("acmg", {})
    constraint = result.get("constraint", {})
    eve = result.get("eve", {})
    qc = result.get("qc", {})
    gtex = vep.get("gtex_expression") or {}

    cls_map = {"Pathogenic": "致病", "Likely pathogenic": "可能致病",
               "Uncertain significance": "意义未明", "Likely benign": "可能良性", "Benign": "良性"}
    acmg_map = {ACMG_PATHOGENIC: "致病 (Pathogenic)", ACMG_LIKELY_PATHOGENIC: "可能致病 (Likely Pathogenic)",
                ACMG_VUS: "意义未明 (VUS)", "vus_favor_pathogenic": "VUS-偏致病 (VUS-favor pathogenic)",
                "vus_favor_benign": "VUS-偏良性 (VUS-favor benign)",
                ACMG_LIKELY_BENIGN: "可能良性 (Likely Benign)", ACMG_BENIGN: "良性 (Benign)"}

    lines = [
        f"# 变异功能影响分析报告：{v.get('hgvs_g', variant_hgvs(v))}",
        "",
        f"**输入**：{v['raw'][:80]}  ",
        f"**基因组坐标**：{v.get('hgvs_g', '-')}  ",
        f"**转录本 / 蛋白**：{_val(vep.get('transcript'))} / {_val(vep.get('protein'))}  ",
        f"**ACMG 分类**：{acmg_map.get(acmg.get('classification', ''), acmg.get('classification', 'N/A'))}  ",
        "",
    ]

    # QC metrics
    if qc:
        lines.append("## 0. 样本质量指标")
        lines.append("")
        lines.append("| 指标 | 值 |")
        lines.append("|------|----|")
        for k, v_qc in qc.items():
            lines.append(f"| {k} | {v_qc} |")
        lines.append("")

    # 1. Functional predictions
    lines.extend(["## 1. 功能预测 (VEP)", ""])
    lines.append("| 工具 | 预测结果 | 分值 |")
    lines.append("|------|----------|------|")

    sift = vep.get("sift") or {}
    polyphen = vep.get("polyphen") or {}
    am = vep.get("alphamissense") or {}
    lines.append(f"| SIFT | {_val(sift.get('prediction'))} | {_val(sift.get('score'))} |")
    lines.append(f"| PolyPhen | {_val(polyphen.get('prediction'))} | {_val(polyphen.get('score'))} |")
    lines.append(f"| AlphaMissense | {_val(am.get('class'))} | {_val(am.get('pathogenicity'))} |")
    lines.append(f"| CADD phred | {_val(vep.get('cadd_phred'))} | — |")

    revel = vep.get("revel")
    if revel is not None:
        lines.append(f"| REVEL | {'致病性' if revel > 0.5 else '良性'} | {revel:.4f} |")

    sai = vep.get("spliceai") or {}
    ds = [sai.get(k) for k in ["DS_AG", "DS_AL", "DS_DG", "DS_DL"]]
    no_effect = all(v == 0 for v in ds if v is not None)
    ds_str = "/".join(str(v if v is not None else "—") for v in ds)
    max_sai = max((x for x in (sai.get(k, 0) or 0 for k in ["DS_AG", "DS_AL", "DS_DG", "DS_DL"])), default=0)
    sai_note = ""
    if max_sai >= 0.5:
        sai_note = " — 强剪接影响，可能改变剪接位点 (acceptor/donor gain/loss)"
    elif max_sai >= 0.2:
        sai_note = " — 中等剪接影响"
    lines.append(f"| SpliceAI | {'无剪接影响' if no_effect else '可能存在剪接影响'} | DS_AG/AL/DG/DL = {ds_str}{sai_note} |")

    if eve and eve.get("score") is not None:
        eve_class = "致病性" if eve.get("score", 0) > 0.5 else "良性"
        lines.append(f"| EVE | {eve_class} | score={eve.get('score', 0):.4f} |")

    # gnomAD constraint
    if constraint:
        lines.append("")
        lines.append("| gnomAD 约束 | pLI | LOEUF | oe_mis |")
        lines.append("|-------------|-----|-------|--------|")
        lines.append(f"| | {_val(constraint.get('pli'))} | {_val(constraint.get('oe_lof_upper'))} | {_val(constraint.get('oe_mis_upper'))} |")

    lines.append("")

    # 2. Population frequencies
    lines.extend(["## 2. 人群频率", "", "| 来源 | AC | AN | AF |", "|------|----|----|----|"])
    source_names = {"exome": "外显子组", "genome": "全基因组"}
    for source in ["exome", "genome"]:
        g = gnomad.get(source)
        if isinstance(g, dict):
            lines.append(f"| gnomAD {source_names.get(source, source)} | {_val(g.get('ac'))} | {_val(g.get('an'))} | {_val(g.get('af'))} |")
        else:
            lines.append(f"| gnomAD {source_names.get(source, source)} | — | — | {_val(g)} |")

    vep_freqs = vep.get("gnomad_frequencies") or {}
    freq_display = {"gnomade": "VEP 外显子组", "gnomadg": "VEP 全基因组",
                    "gnomade_eas": "VEP 东亚外显子组", "gnomadg_eas": "VEP 东亚全基因组"}
    for k, label in freq_display.items():
        val = vep_freqs.get(k)
        if val is not None:
            lines.append(f"| {label} | — | — | {val} |")

    # GTEx expression
    if gtex:
        lines.append("")
        lines.append("## 3. GTEx 组织表达 (mRNA TPM)")
        lines.append("")
        sorted_tissues = sorted(gtex.items(), key=lambda x: x[1], reverse=True)
        lines.append("| 组织 | TPM |")
        lines.append("|------|-----|")
        for tissue, tpm in sorted_tissues[:8]:
            lines.append(f"| {tissue} | {tpm} |")

    # 4. ClinVar
    lines.extend(["", "## 4. ClinVar 注释", ""])
    if clinvar.get("error"):
        lines.append(f"- 未命中：{clinvar['error']}")
    else:
        lines.append(f"- **Accession**：{_val(clinvar.get('accession'))}")
        raw_cls = clinvar.get("classification", "")
        lines.append(f"- **临床意义分类**：{cls_map.get(raw_cls, raw_cls) or 'N/A'}（{raw_cls}）")
        review_map = {
            "criteria provided, multiple submitters, no conflicts": "有评估标准，多方提交无冲突 (★★)",
            "criteria provided, single submitter": "有评估标准，单一提交者 (★)",
            "reviewed by expert panel": "专家小组审核 (★★★)",
            "practice guideline": "临床实践指南 (★★★★)",
            "no assertion criteria provided": "未提供评估标准",
            "no assertion provided": "无评估声明",
        }
        raw_review = clinvar.get("review_status", "")
        lines.append(f"- **审核状态**：{review_map.get(raw_review, raw_review) or 'N/A'}")
        last_eval = clinvar.get("last_evaluated")
        if isinstance(last_eval, str): last_eval = last_eval.split()[0]
        lines.append(f"- **最后审核日期**：{last_eval or 'N/A'}")
        lines.append(f"- **数据来源**：{clinvar.get('source', 'N/A')}")
        traits = clinvar.get("traits", [])
        lines.append(f"- **关联表型**：{', '.join(traits) if traits else '无'}")

    # 5. OMIM
    lines.extend(["", "## 5. OMIM 基因-表型关联", ""])
    if not omim:
        lines.append("- 无本地 OMIM 数据可用。")
    else:
        lines.append(f"- **基因**：{_val(omim.get('gene_symbol'))}（MIM {_val(omim.get('mim_number'))}）")
        lines.append(f"- **条目名称**：{_val(omim.get('title'))}")
        phenos = omim.get("phenotypes", [])
        if phenos:
            lines.append("- **关联疾病 / 表型**：")
            inh_map = {"AD": "常染色体显性", "AR": "常染色体隐性", "XD": "X连锁显性", "XR": "X连锁隐性"}
            for p in phenos:
                inh = inh_map.get(p.get("inheritance", ""), p.get("inheritance", ""))
                lines.append(f"  - {p.get('phenotype')} | MIM {p.get('mim_number')} | {inh}")
        else:
            lines.append("- **关联疾病 / 表型**：无记录")

    # 6. UniProt
    lines.extend(["", "## 6. UniProt 蛋白信息", ""])
    if uniprot.get("error") and not uniprot.get("function"):
        lines.append(f"- 查询失败：{uniprot['error']}")
    else:
        lines.append(f"- **UniProt Accession**：{_val(uniprot.get('accession'))}")
        lines.append(f"- **蛋白名称**：{_val(uniprot.get('protein_name'))}")
        lines.append(f"- **蛋白长度**：{_val(uniprot.get('protein_length'))} 个氨基酸")
        lines.append(f"- **数据来源**：{uniprot.get('source', 'N/A')}")
        func = uniprot.get("function")
        if func:
            lines.append(f"- **功能描述**：{func}")
        feats = uniprot.get("features_near_variant", [])
        if feats:
            lines.append("- **变异附近的结构特征**：")
            feat_type_map = {"Chain": "成熟链", "Domain": "结构域", "Region": "区域",
                             "Binding site": "结合位点", "Active site": "活性位点",
                             "Modified residue": "修饰残基", "Disulfide bond": "二硫键",
                             "Transit peptide": "转运肽", "Signal peptide": "信号肽"}
            for f in feats:
                ct = feat_type_map.get(f["type"], f["type"])
                lines.append(f"  - {ct}：{f['description']} [{f['start']}-{f['end']}]")
        else:
            lines.append("- **变异附近的结构特征**：无注释")

    # 7. Literature
    lines.extend(["", "## 7. 文献检索", ""])
    lines.append(f"- 检索式：`{lit.get('query')}`")
    lines.append(f"- 命中：{lit.get('count', 0)} 条")
    articles = lit.get("articles", [])
    if articles:
        for a in articles[:5]:
            lines.append(f"  - {a.get('title')}（{a.get('year')}）PMID:{a.get('pmid')}")
    else:
        lines.append("  - 未找到该位点特异性文献。")

    # 8. ACMG Classification
    lines.extend(["", "## 8. ACMG 证据加权分类", ""])
    acmg_class = acmg.get("classification", ACMG_VUS)
    lines.append(f"**最终分类**：{acmg_map.get(acmg_class, acmg_class)}")
    lines.append(f"**致病分值**：{acmg.get('pathogenic_score', 0)} | **良性分值**：{acmg.get('benign_score', 0)}")
    lines.append("")

    evidence_items = acmg.get("evidence_items", [])
    if evidence_items:
        lines.append("### 证据项")
        lines.append("")
        lines.append("| 规则 | 强度 | 描述 |")
        lines.append("|------|------|------|")
        strength_map = {"Very Strong": "非常强", "Strong": "强", "Moderate": "中等", "Supporting": "支持", "Stand-alone": "独立"}
        for e in evidence_items:
            s_cn = strength_map.get(e["strength"], e["strength"])
            lines.append(f"| {e['criterion']} | {s_cn} | {e['description']} |")
    else:
        lines.append("_无触发任何 ACMG 证据规则。_")

    # 9. Interpretation summary
    lines.extend(["", "## 9. 综合解读", ""])
    summary_cn_map = {
        ACMG_PATHOGENIC: "致病 — 有充分的遗传学和功能证据支持该变异导致疾病。",
        ACMG_LIKELY_PATHOGENIC: "可能致病 — 有较强证据支持该变异与疾病相关，但尚未达到致病标准。",
        "vus_favor_pathogenic": "意义未明，偏致病 — 有一些证据指向致病性，但不足以作出确定分级。",
        ACMG_VUS: "意义未明 — 现有证据不足以判断致病的或良性。",
        "vus_favor_benign": "意义未明，偏良性 — 多数证据指向良性，但尚未完全排除致病可能。",
        ACMG_LIKELY_BENIGN: "可能良性 — 多数证据支持该变异不致病。",
        ACMG_BENIGN: "良性 — 有充分证据表明该变异不引起疾病。",
    }
    lines.append(summary_cn_map.get(acmg_class, f"ACMG分类：{acmg_class}"))

    if acmg.get("pathogenic_score", 0) >= 6 and _is_lof_variant(vep) and constraint.get("pli", 0) > 0.9:
        lines.append("")
        lines.append("> ⚠️ 该变异为**功能丧失 (LOF)** 变异，位于 LOF-不耐受基因中 (pLI > 0.9)。"
                     "如果是隐性遗传疾病，需确认对侧等位基因状态。")
    elif _is_splice_altered(vep):
        lines.append("")
        lines.append("> ⚠️ SpliceAI 预测该变异可能影响 mRNA 剪接。建议通过 RNA 分析（如 RT-PCR）验证异常剪接产物。")

    if qc:
        vaf = qc.get("VAF")
        dp = qc.get("DP")
        if vaf is not None and dp is not None:
            if vaf < 0.3:
                lines.append(f"> ℹ️ 变异等位基因频率 (VAF={vaf}) 较低 — 可能为体细胞嵌合、假基因干扰或测序噪音。")
            elif vaf > 0.6:
                lines.append(f"> ℹ️ 变异等位基因频率 (VAF={vaf}) 较高 — 提示纯合子或杂合缺失背景。")

    lines.extend(["", "---", "", "*由 grch38-variant-impact skill v2.0 生成。本报告仅供研究参考，不可作为临床诊断依据。*"])
    return "\n".join(lines)


def variant_hgvs(v: Dict[str, Any]) -> str:
    return v.get("hgvs_g") or f"{v.get('chrom')}:g.{v.get('pos')}{v.get('ref')}>{v.get('alt')}"


def _build_variant_impact_composer() -> "ReportComposer":
    """Return a ReportComposer for variant-impact markdown output."""
    composer = ReportComposer("variant_impact_report")
    # Sections are placeholders; full decomposition would duplicate build_markdown.
    composer.add_section(lambda c: None, order=0)
    return composer


# ═══════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════

def main() -> int:
    parser = argparse.ArgumentParser(description="GRCh38 variant functional impact analyzer v2.0")
    parser.add_argument("--variant", required=True, help="Variant (chr:pos:ref:alt, HGVS, rsID, NM_:c., or VCF tab-separated)")
    parser.add_argument("--omim-db", type=Path, default=DEFAULT_OMIM_DB, help="Path to OMIM SQLite DB")
    parser.add_argument("--output-dir", type=Path, default=Path("."), help="Output directory")
    parser.add_argument("--format", choices=["json", "md", "both"], default="both", help="Output format")
    parser.add_argument("--proxy", default=None, help="HTTPS proxy URL (e.g., http://127.0.0.1:7890)")
    parser.add_argument("--no-gnomad", action="store_true", help="Skip gnomAD query")
    parser.add_argument("--no-clinvar", action="store_true", help="Skip ClinVar query")
    parser.add_argument("--no-literature", action="store_true", help="Skip literature search")
    parser.add_argument("--no-omim", action="store_true", help="Skip OMIM query")
    parser.add_argument("--no-eve", action="store_true", help="Skip EVE query")
    parser.add_argument("--no-clingen", action="store_true", help="Skip ClinGen dosage/validity query")
    parser.add_argument("--offline", action="store_true", help="Offline mode: skip all external HTTP calls")
    parser.add_argument("--vep-docker", action="store_true",
                        help="Use local VEP Docker (offline, requires 'vep_local' container running)")
    parser.add_argument("--vep-docker-container", default="vep_local",
                        help="Docker container name for VEP (default: vep_local)")
    parser.add_argument("--second-variant-pathogenic", action="store_true",
                        help="Signal that a second pathogenic variant in trans is known (for recessive disorders)")
    args = parser.parse_args()

    try:
        variant = parse_variant(args.variant)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    print(f"Analyzing {variant.raw[:80]} ...")

    # Step 0: resolve rsID
    if variant.rsid and not variant.chrom:
        if args.offline:
            print("Cannot resolve rsID in offline mode without coordinates", file=sys.stderr)
            return 1
        resolved = resolve_rsid(variant.rsid, proxy=args.proxy)
        if not resolved:
            print(f"Could not resolve {variant.rsid} to GRCh38 coordinates", file=sys.stderr)
            return 1
        variant = resolved
        print(f"Resolved {variant.rsid} -> {variant.hgvs_g}")

    # Step 1: VEP — Docker offline preferred when --vep-docker is set
    vep: Dict[str, Any] = {}
    if args.vep_docker:
        vep, variant = query_vep_docker(variant, docker_container=args.vep_docker_container)
        if vep.get("error"):
            print(f"[VEP Docker] {vep['error']} — falling back to REST API", file=sys.stderr)
            if not args.offline:
                vep, variant = query_vep(variant, proxy=args.proxy, offline=False)
            else:
                print("Offline mode: cannot fall back to REST API", file=sys.stderr)
                return 1
    else:
        vep, variant = query_vep(variant, proxy=args.proxy, offline=args.offline)

    if vep.get("error") and not variant.chrom:
        print(f"VEP query failed: {vep['error']}", file=sys.stderr)
        return 1

    gene_symbol = vep.get("gene_symbol")

    # Step 2: Queries
    gnomad = {} if args.no_gnomad else query_gnomad(variant, proxy=args.proxy, offline=args.offline)
    constraint = {} if args.no_gnomad or not gene_symbol else query_gnomad_constraint(
        gene_symbol, proxy=args.proxy, offline=args.offline)
    clinvar = {} if args.no_clinvar else query_clinvar(variant, vep, proxy=args.proxy, offline=args.offline)
    omim = None if args.no_omim else query_omim(vep, omim_db=args.omim_db)
    uniprot = {}
    if gene_symbol:
        uniprot = query_uniprot(gene_symbol, protein_pos=vep.get("protein_start"),
                                proxy=args.proxy, offline=args.offline)
    literature = {} if args.no_literature else query_literature(variant, vep, proxy=args.proxy, offline=args.offline)
    eve = None if args.no_eve else query_eve(variant, vep, proxy=args.proxy, offline=args.offline)
    clingen = None if args.no_clingen else query_clingen(gene_symbol, offline=args.offline)

    # Step 3: ACMG interpretation
    acmg = build_acmg_evidence(vep, gnomad, clinvar, constraint, uniprot,
                               clingen=clingen, eve=eve,
                               second_variant_pathogenic=args.second_variant_pathogenic)

    result = {
        "variant": {"raw": variant.raw, "chrom": variant.chrom, "pos": variant.pos,
                    "ref": variant.ref, "alt": variant.alt, "rsid": variant.rsid,
                    "hgvs_g": variant.hgvs_g},
        "qc": variant.qc,
        "vep": vep,
        "gnomad": gnomad,
        "constraint": constraint,
        "clinvar": clinvar,
        "omim": omim,
        "uniprot": uniprot,
        "literature": literature,
        "eve": eve,
        "clingen": clingen,
        "acmg": acmg,
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    base = args.output_dir / "variant_report"

    if args.format in ("json", "both"):
        json_path = base.with_suffix(".json")
        json_path.write_text(json.dumps(result, indent=2, ensure_ascii=False, default=str))
        print(f"JSON: {json_path}")

    if args.format in ("md", "both"):
        md_path = base.with_suffix(".md")
        md_text = build_markdown(result)
        # v2.0.1: advisory re-composition via ReportComposer for consistent formatting.
        if _REPORT_COMPOSER_AVAILABLE and ReportComposer is not None:
            try:
                ctx = ReportContext(extras={"result": result, "variant": variant})
                composer = _build_variant_impact_composer()
                composed = composer.compose(ctx)
                if composed.strip():
                    md_text = composed
            except Exception:
                pass
        md_path.write_text(md_text)
        print(f"Markdown: {md_path}")

        try:
            _sys_path = sys.path[:]
            sys.path.insert(0, str(Path.home() / "WorkBuddy" / "Claw"))
            from md_to_pdf import convert_md_to_pdf
            pdf_path = base.with_suffix(".pdf")
            title = f"Variant Impact: {variant.hgvs_g}"
            convert_md_to_pdf(md_path, pdf_path, title=title)
            print(f"PDF: {pdf_path}")
            sys.path = _sys_path
        except Exception as exc:
            print(f"PDF generation skipped: {exc}", file=sys.stderr)

    return 0





# ── ClinGen Gene Curation (dosage sensitivity + gene-disease validity) ──
# Shared data at ~/.workbuddy/data/clingen/ for reuse by other skills
#

# Cache: {gene_symbol: info}
_clingen_cache: Optional[Dict[str, Dict[str, Any]]] = None


def _load_clingen_cache() -> Dict[str, Dict[str, Any]]:
    """Load both ClinGen TSVs into a gene-symbol-keyed dict.
    Called once, results cached in memory for the process lifetime."""
    global _clingen_cache
    if _clingen_cache is not None:
        return _clingen_cache

    cache: Dict[str, Dict[str, Any]] = {}
    import csv as _csv
    import time as _time

    # --- Dosage Sensitivity (HI / TS) ---
    if CLINGEN_DOSAGE_TSV.exists():
        with open(CLINGEN_DOSAGE_TSV) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                gene = cols[0].strip() if cols else ""
                if not gene:
                    continue
                entry = cache.setdefault(gene, {})
                entry.setdefault("dosage", {}).update({
                    "hi_score": cols[4].strip() if len(cols) > 4 else "",
                    "hi_desc": cols[5].strip() if len(cols) > 5 else "",
                    "ts_score": cols[12].strip() if len(cols) > 12 else "",
                    "ts_desc": cols[13].strip() if len(cols) > 13 else "",
                })

    # --- Gene-Disease Validity ---
    if CLINGEN_VALIDITY_TSV.exists():
        with open(CLINGEN_VALIDITY_TSV) as f:
            _got_header = False
            for line in f:
                line = line.strip()
                if not line:
                    continue
                # Skip metadata lines before header
                if line.startswith('"CLINGEN') or line.startswith('"FILE') or line.startswith('"WEBPAGE'):
                    continue
                if line.startswith('"GENE SYMBOL"'):
                    _got_header = True
                    continue
                if not _got_header:
                    continue
                # Skip separator row
                if line.startswith('"+++++'):
                    continue

                try:
                    cols = list(_csv.reader([line]))[0]
                except Exception:
                    continue
                if len(cols) < 7:
                    continue

                gene = cols[0].strip()
                disease_label = cols[2].strip()
                classification = cols[6].strip()
                moi = cols[4].strip()

                if gene not in cache:
                    cache[gene] = {}
                entry = cache[gene]
                entry.setdefault("validity", []).append({
                    "disease": disease_label,
                    "classification": classification,
                    "moi": moi,
                })

    _clingen_cache = cache
    return cache


def query_clingen(gene_symbol: str, offline: bool = False) -> Optional[Dict[str, Any]]:
    """
    Query ClinGen dosage sensitivity and gene-disease validity for a gene.

    Returns None if no data; dict with keys "dosage" and "validity" otherwise.

    "dosage"  → {hi_score, hi_desc, ts_score, ts_desc}
        hi_score/ts_score are raw strings from ClinGen ("3","2","1","0","30","40")
    "validity" → list of {disease, classification, moi}
    """
    cache = _load_clingen_cache()
    return cache.get(gene_symbol)


def _best_gene_validity(validity_list: List[Dict[str, str]]) -> Optional[str]:
    """Return the best classification string from a gene's validity list."""
    if not validity_list:
        return None
    # Classification rank order (best → worst)
    rank: Dict[str, int] = {
        "Definitive": 0, "Strong": 1, "Moderate": 2,
        "Limited": 3, "Disputed": 4, "Refuted": 5,
        "No Known Disease Relationship": 6,
    }
    best = min(validity_list, key=lambda d: rank.get(d.get("classification", ""), 99))
    return best.get("classification") or None


# ── VEP Docker offline (appended 2026-06-18) ──────────────────

# ── VEP Docker offline annotation ──────────────────────────────────
# (appended by local VEP Docker upgrade, 2026-06-18)
#

import tempfile as _tempfile
import json as _json


def _vep_docker_check(container: str = "vep_local") -> bool:
    """Check if VEP Docker container is running."""
    try:
        r = subprocess.run(
            ["docker", "inspect", "-f", "{{.State.Running}}", container],
            capture_output=True, text=True, timeout=5
        )
        return r.returncode == 0 and r.stdout.strip() == "true"
    except Exception:
        return False


def _vep_docker_ensure(container: str = "vep_local",
                        cache_dir: str = "/opt/vep/.vep") -> bool:
    """Ensure VEP Docker container is running; start if needed."""
    if _vep_docker_check(container):
        return True
    try:
        subprocess.run(["docker", "rm", "-f", container], capture_output=True)
        r = subprocess.run(
            ["docker", "run", "-d", "--name", container,
             "-v", f"{cache_dir}:/opt/vep/.vep",
             "ensemblorg/ensembl-vep:latest", "tail", "-f", "/dev/null"],
            capture_output=True, timeout=30
        )
        return r.returncode == 0
    except Exception:
        return False


def _parse_vep_extra(extra_str: str) -> dict:
    """Parse VEP 'Extra' column: key=value;key2=value2;..."""
    d: dict = {}
    for kv in (extra_str or "").split(";"):
        kv = kv.strip()
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def _parse_vep_tool_score(extra: dict, tool: str) -> Optional[dict]:
    """Parse SIFT/PolyPhen/AlphaMissense from VEP Extra.
    Format: SIFT=deleterious(0.01)  or  SIFT=0.01
    """
    val = extra.get(tool)
    if not val:
        return None
    import re as _re
    m = _re.search(r"\(([0-9.]+)\)", val)
    score = float(m.group(1)) if m else None
    pred = val.split("(")[0].strip() if "(" in val else val.strip()
    return {"prediction": pred, "score": score}


def _parse_vep_float(extra: dict, key: str) -> Optional[float]:
    val = extra.get(key)
    if not val:
        return None
    try:
        return float(val)
    except ValueError:
        return None


def _parse_vep_spliceai(extra: dict) -> dict:
    """Parse SpliceAI from VEP Extra (if present)."""
    for k in ["SpliceAI", "SpliceAI_max", "SpliceAI_DS_max"]:
        v = extra.get(k)
        if v:
            return {"raw": v}
    return {}


def _parse_vep_gnomad(extra: dict) -> Optional[dict]:
    """Parse gnomAD frequencies from VEP Extra."""
    freqs: dict = {}
    for src in ["gnomADg", "gnomADe", "gnomADg_eas", "gnomADe_eas", "MAX_AF"]:
        v = extra.get(f"{src}_AF") or extra.get(src)
        if v:
            try:
                freqs[src.lower()] = float(v)
            except ValueError:
                pass
    return freqs or None


def _resolve_rsid_from_docker_extra(extra: dict) -> Optional[str]:
    ev = extra.get("Existing_variation", "")
    for token in ev.split(";"):
        token = token.strip()
        if token.lower().startswith("rs"):
            return token
    return None


def query_vep_docker(variant: Variant,
                     docker_container: str = "vep_local",
                     vep_cache: str = "/opt/vep/.vep",
                     proxy: Optional[str] = None) -> Tuple[Dict[str, Any], Variant]:
    """
    Query VEP via local Docker container (offline mode, uses cache).

    Returns the same dict format as query_vep() for pipeline compatibility.
    """
    if not _vep_docker_ensure(docker_container, vep_cache):
        return {"error": f"VEP Docker container '{docker_container}' not available"}, variant

    chrom = variant.chrom.lstrip("chr")
    pid = os.getpid()
    vcf_path = f"/tmp/vep_docker_in_{pid}.vcf"

    with open(vcf_path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##contig=<ID={chrom},length=999999999>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        f.write(f"{chrom}\t{variant.pos}\t.\t{variant.ref}\t{variant.alt}\t.\t.\t.\n")

    local_out = f"/tmp/vep_docker_out_{pid}.txt"
    try:
        dest_vcf = f"/tmp/vep_in_{pid}.vcf"
        dest_out = f"/tmp/vep_out_{pid}.txt"

        # Copy VCF into container
        cp_in = subprocess.run(
            ["docker", "cp", vcf_path, f"{docker_container}:{dest_vcf}"],
            capture_output=True, text=True
        )
        if cp_in.returncode != 0:
            return {"error": f"docker cp in failed: {cp_in.stderr[:120]}"}, variant

        # Run VEP
        cmd = [
            "docker", "exec", docker_container,
            "vep",
            "--offline", "--cache", "--dir_cache", vep_cache,
            "--species", "homo_sapiens", "--assembly", "GRCh38",
            "--input_file", dest_vcf, "--output_file", dest_out,
            "--symbol", "--terms", "SO", "--hgvs", "--protein",
            "--biotype", "--canonical", "--ccds", "--domains",
            "--pubmed", "--var_synonyms",
            "--af", "--af_gnomad", "--max_af",
        ]
        run_r = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
        if run_r.returncode != 0:
            err = run_r.stderr[:300] if run_r.stderr else run_r.stdout[:300]
            return {"error": f"VEP Docker run failed: {err}"}, variant

        # Copy output back
        cp_out = subprocess.run(
            ["docker", "cp", f"{docker_container}:{dest_out}", local_out],
            capture_output=True, text=True
        )
        if cp_out.returncode != 0:
            return {"error": f"docker cp out failed: {cp_out.stderr[:120]}"}, variant

        # Parse tab-separated output
        header = None
        rows: list = []
        with open(local_out, "r") as f:
            for line in f:
                line = line.rstrip("\n")
                if line.startswith("##"):
                    continue
                if line.startswith("#"):
                    header = line.lstrip("#").split("\t")
                    continue
                if not line or header is None:
                    continue
                parts = line.split("\t")
                if len(parts) == len(header):
                    rows.append(dict(zip(header, parts)))

        if not rows:
            return {"error": "VEP Docker returned no data rows"}, variant

        # ── Pick best transcript (CRYAB bug fix) ──────────────────────
        # Priority: HIGH-consequence gene > MANE Select > canonical > first
        _HIGH = {"stop_gained", "frameshift_variant", "splice_acceptor_variant",
                 "splice_donor_variant", "start_lost", "initiator_codon_variant",
                 "stop_lost"}
        _MODERATE = {"missense_variant", "inframe_insertion", "inframe_deletion",
                     "splice_region_variant", "coding_sequence_variant"}

        def _sev(r):
            """0=HIGH, 1=MODERATE, 2=other — lower is better."""
            cons = (r.get("Consequence") or "").split(",")
            for c in cons:
                if c.strip() in _HIGH:
                    return 0
            for c in cons:
                if c.strip() in _MODERATE:
                    return 1
            return 2

        # Group by gene, pick gene with most severe consequence
        from collections import defaultdict
        _gene_rows = defaultdict(list)
        for r in rows:
            ex = _parse_vep_extra(r.get("Extra", ""))
            _gene_rows[ex.get("SYMBOL", "?")].append(r)

        _best_gene = min(
            _gene_rows.keys(),
            key=lambda g: min(_sev(r) for r in _gene_rows[g]),
            default=None
        )

        _cands = _gene_rows[_best_gene] if _best_gene else rows

        best = None
        # MANE Select first
        for r in _cands:
            if "MANE_SELECT=" in r.get("Extra", ""):
                best = r
                break
        # Then canonical
        if best is None:
            for r in _cands:
                if "CANONICAL=YES" in r.get("Extra", ""):
                    best = r
                    break
        # Then most severe consequence
        if best is None:
            best = min(_cands, key=lambda r: _sev(r))
        # ── end pick ────────────────────────────────────────────────────

        extra = _parse_vep_extra(best.get("Extra", ""))

        # Collect all consequences
        consequence_terms: list = []
        for row in rows:
            c = row.get("Consequence", "")
            if c:
                consequence_terms.extend([x.strip() for x in c.split(",")])

        # Parse protein position
        protein_pos = extra.get("Protein_position", "")
        protein_start = None
        if protein_pos and "-" not in protein_pos and protein_pos != "?":
            try:
                protein_start = int(protein_pos)
            except ValueError:
                pass

        # Build all_transcript_consequences (for downstream ACMG/scoring)
        all_transcripts: list = []
        for row in rows:
            ex = _parse_vep_extra(row.get("Extra", ""))
            c = row.get("Consequence", "")
            all_transcripts.append({
                "gene_symbol": ex.get("SYMBOL"),
                "transcript_id": row.get("Feature"),
                "consequence_terms": [x.strip() for x in c.split(",")] if c else [],
                "canonical": 1 if ex.get("CANONICAL") == "YES" else 0,
                "mane_select": ex.get("MANE_SELECT"),
                "sift_prediction": (_parse_vep_tool_score(ex, "SIFT") or {}).get("prediction"),
                "sift_score": (_parse_vep_tool_score(ex, "SIFT") or {}).get("score"),
                "polyphen_prediction": (_parse_vep_tool_score(ex, "PolyPhen") or {}).get("prediction"),
                "polyphen_score": (_parse_vep_tool_score(ex, "PolyPhen") or {}).get("score"),
            })

        result: Dict[str, Any] = {
            "query": variant.hgvs_g,
            "input": variant.raw,
            "rsid": _resolve_rsid_from_docker_extra(extra),
            "gene_symbol": extra.get("SYMBOL"),
            "transcript": best.get("Feature"),
            "cdna": extra.get("HGVSc"),
            "protein": extra.get("HGVSp"),
            "protein_start": protein_start,
            "protein_end": protein_start,
            "amino_acids": best.get("Amino_acids"),
            "consequence_terms": list(dict.fromkeys(consequence_terms)),
            "sift": _parse_vep_tool_score(extra, "SIFT"),
            "polyphen": _parse_vep_tool_score(extra, "PolyPhen"),
            "alphamissense": _parse_vep_tool_score(extra, "AlphaMissense"),
            "cadd_phred": _parse_vep_float(extra, "CADD_PHRED"),
            "spliceai": _parse_vep_spliceai(extra),
            "revel": _parse_vep_float(extra, "REVEL"),
            "gnomad_frequencies": _parse_vep_gnomad(extra),
            "gtex_expression": None,
            "all_transcript_consequences": all_transcripts,
            "vep_source": "docker-offline",
        }

        return result, variant

    finally:
        for fp in [vcf_path, local_out]:
            if os.path.exists(fp):
                try:
                    os.unlink(fp)
                except OSError:
                    pass



if __name__ == "__main__":
    sys.exit(main())
