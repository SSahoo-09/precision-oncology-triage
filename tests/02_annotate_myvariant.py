#!/usr/bin/env python3
"""Annotate parsed variants with MyVariant.info (hg19), with a local SQLite cache.

Input : results/tables/{cohort}_variants_parsed.tsv   (from 01_parse_cbioportal.py)
Output: results/tables/{cohort}_annotations_hg19.tsv  (PLAN.md 3.4, one row per unique hgvs_g_hg19)
Cache : data/cache/myvariant_hg19.sqlite              (PLAN.md 3.3)

What is queried
---------------
The unique, non-NA ``hgvs_g_hg19`` among SOMATIC_SNV_INDEL rows with
``is_nonsynonymous == True``. QC-filtered variants are still annotated, so
changing QC thresholds never requires a refetch.

API contract
------------
POST https://myvariant.info/v1/variant with form fields ``ids`` (comma-joined,
at most 500 per request), ``assembly=hg19`` (always explicit) and a fixed
``fields`` list. No API key is used or stored. Requests retry with exponential
backoff on HTTP 429/5xx and on network errors.

Cache and determinism
---------------------
Every queried ID is cached, including "not found" results. ``--offline`` reads
only the cache and fails, listing the missing IDs, on any miss. Wall-clock
times live only inside the cache (``fetched_at_utc``) and never reach a result
table, so reruns are byte-identical. ``cache_meta`` is a key/value table holding
``schema_version``, ``api_base`` and ``client_version``.

Genome-build guard (PLAN.md 3.5)
--------------------------------
For each hit, the returned ``vcf`` position/ref/alt is compared with the
alleles in the parsed table (``_id`` equality is the fallback when the VCF
representation cannot be checked). Mismatches are ``REF_MISMATCH`` or
``ID_MISMATCH``. If more than 1% of the queried IDs mismatch, the script stops
with a "likely wrong genome build" error (exit code 3) and writes no table.
``NOT_FOUND`` does not count as a mismatch. For rows that mismatch but stay
under the limit, annotation columns are set to NA, because the record returned
describes a different allele.

Extraction notes (tolerant of list/dict/scalar shapes)
------------------------------------------------------
* dbsnp_rsid            dbsnp.rsid
* clinvar_variation_id  clinvar.variant_id (fallback clinvar.variation_id)
* clinvar_clinsig       distinct clinvar.rcv[].clinical_significance (fallback clinvar.clinical_significance)
* clinvar_review_status distinct clinvar.rcv[].review_status (fallback clinvar.review_status)
* civic_evidence_*      civic.evidence_items[] or civic.molecularProfiles[].evidenceItems[]
                        -> {drug, disease, evidence_level, evidence_direction, clinical_significance}
* cosmic_id             cosmic.cosmic_id
* cadd_phred            cadd.phred (maximum if several)
* gnomad_af             gnomad_exome.af.af, else gnomad_genome.af.af
* sift_pred             dbnsfp.sift.pred (distinct values)
* polyphen2_pred        dbnsfp.polyphen2.hdiv.pred, else hvar.pred
The response field paths are best-effort until confirmed live: run once with
``--probe`` to query EGFR L858R and KRAS G12C, print the response paths seen
and log them to DECISIONS.md.

Exit codes: 0 ok, 1 error, 3 genome-build guard tripped.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sqlite3
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path
from typing import Callable, Dict, Iterable, List, NamedTuple, Optional, Sequence, Tuple

import tier_rules as tr

PROJECT_ROOT = Path(__file__).resolve().parents[1]
NA = "NA"
COHORTS = ("toy", "luad_mskimpact_2021", "hybrid")

API_BASE = "https://myvariant.info/v1"
ASSEMBLY = "hg19"
BATCH_SIZE = 500
CLIENT_VERSION = "02_annotate_myvariant/1.0"
CACHE_SCHEMA_VERSION = "1"
CACHE_FILENAME = "myvariant_hg19.sqlite"
MISMATCH_LIMIT = Fraction(1, 100)  # stop when mismatches / queried > 1%
RETRYABLE_HTTP = frozenset({429, 500, 502, 503, 504})

# Top-level groups are requested whole where the sub-structure varies, so that a
# wrong guess about a nested path cannot silently produce empty columns.
FIELDS: Tuple[str, ...] = (
    "_id",
    "vcf",
    "dbsnp.rsid",
    "clinvar",
    "civic",
    "cosmic",
    "cadd.phred",
    "gnomad_exome.af",
    "gnomad_genome.af",
    "dbnsfp.sift",
    "dbnsfp.polyphen2",
)
FIELDS_PARAM = ",".join(FIELDS)

ANNOTATION_COLUMNS: List[str] = [
    "hgvs_g_hg19",
    "query_assembly",
    "mv_found",
    "mv_id",
    "build_check",
    "dbsnp_rsid",
    "clinvar_variation_id",
    "clinvar_clinsig",
    "clinvar_review_status",
    "civic_evidence_n",
    "civic_evidence_json",
    "cosmic_id",
    "cadd_phred",
    "gnomad_af",
    "sift_pred",
    "polyphen2_pred",
]
INPUT_REQUIRED = (
    "record_type",
    "is_nonsynonymous",
    "hgvs_g_hg19",
    "start",
    "ref",
    "alt",
    "variant_type",
    "ncbi_build",
)
ANNOTATION_VALUE_COLUMNS = (
    "dbsnp_rsid",
    "clinvar_variation_id",
    "clinvar_clinsig",
    "clinvar_review_status",
    "cosmic_id",
    "cadd_phred",
    "gnomad_af",
    "sift_pred",
    "polyphen2_pred",
)

_MULTI_BASE_TYPES = frozenset({"DNP", "TNP", "ONP"})
_BUILD_MISMATCHES = frozenset({"REF_MISMATCH", "ID_MISMATCH"})


class AnnotatorError(Exception):
    """Fatal problem (missing input, offline cache miss, API failure, ...)."""


class GenomeBuildError(AnnotatorError):
    """More than 1% of queried variants mismatch hg19: likely wrong genome build."""


class QueryVariant(NamedTuple):
    hgvs: str
    start: int
    ref: str
    alt: str
    variant_type: str


PROBE_VARIANTS = (
    ("EGFR L858R", QueryVariant("chr7:g.55259515T>G", 55259515, "T", "G", "SNP")),
    ("KRAS G12C", QueryVariant("chr12:g.25398285C>A", 25398285, "C", "A", "SNP")),
)

PostFn = Callable[[List[str], str, str, str], List[dict]]


# --------------------------------------------------------------------------- #
# HTTP
# --------------------------------------------------------------------------- #
def myvariant_post(
    ids: List[str],
    fields: str,
    assembly: str,
    api_base: str,
    *,
    timeout: int = 60,
    retries: int = 4,
    sleep: Callable[[float], None] = time.sleep,
    opener: Optional[Callable] = None,
) -> List[dict]:
    """POST one batch of IDs; returns the JSON list MyVariant.info sends back."""
    if not ids:
        return []
    if len(ids) > BATCH_SIZE:
        raise AnnotatorError(f"batch of {len(ids)} IDs exceeds the limit of {BATCH_SIZE}")
    body = urllib.parse.urlencode({"ids": ",".join(ids), "fields": fields, "assembly": assembly}).encode("utf-8")
    last_error: Optional[Exception] = None
    for attempt in range(retries):
        request = urllib.request.Request(
            f"{api_base}/variant",
            data=body,
            method="POST",
            headers={
                "Content-Type": "application/x-www-form-urlencoded",
                "Accept": "application/json",
                "User-Agent": CLIENT_VERSION,
            },
        )
        try:
            open_url = opener or urllib.request.urlopen
            with open_url(request, timeout=timeout) as response:
                payload = json.loads(response.read().decode("utf-8"))
            if not isinstance(payload, list):
                raise AnnotatorError(f"unexpected MyVariant.info response type: {type(payload).__name__}")
            return payload
        except urllib.error.HTTPError as error:
            if error.code not in RETRYABLE_HTTP:
                raise AnnotatorError(f"MyVariant.info returned HTTP {error.code} for a batch of {len(ids)} IDs") from None
            last_error = error
        except (urllib.error.URLError, TimeoutError, ValueError) as error:
            last_error = error
        if attempt < retries - 1:
            sleep(min(2**attempt, 30))
    raise AnnotatorError(f"MyVariant.info request failed after {retries} attempts: {last_error}")


# --------------------------------------------------------------------------- #
# Cache
# --------------------------------------------------------------------------- #
def cache_key(hgvs_id: str, assembly: str, fields: str, api_base: str) -> str:
    return hashlib.sha256(f"{hgvs_id}|{assembly}|{fields}|{api_base}".encode("utf-8")).hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


CacheEntry = Tuple[bool, Optional[dict]]  # (notfound, hit)


class Cache:
    """SQLite cache of MyVariant.info responses (PLAN.md 3.3)."""

    def __init__(self, conn: Optional[sqlite3.Connection], readonly: bool):
        self.conn = conn
        self.readonly = readonly

    @classmethod
    def open(cls, path: Path, readonly: bool = False) -> "Cache":
        path = Path(path)
        if readonly:
            if not path.is_file():
                return cls(None, True)  # empty cache; never create a file in offline mode
            conn = sqlite3.connect(f"file:{urllib.parse.quote(path.as_posix())}?mode=ro", uri=True)
            cache = cls(conn, True)
            cache._check_schema()
            return cache
        path.parent.mkdir(parents=True, exist_ok=True)
        conn = sqlite3.connect(str(path))
        conn.execute(
            "CREATE TABLE IF NOT EXISTS myvariant_cache ("
            "cache_key TEXT PRIMARY KEY, hgvs_id TEXT NOT NULL, assembly TEXT NOT NULL, "
            "fields TEXT NOT NULL, http_status INTEGER NOT NULL, notfound INTEGER NOT NULL, "
            "response_json TEXT NOT NULL, fetched_at_utc TEXT NOT NULL)"
        )
        conn.execute("CREATE TABLE IF NOT EXISTS cache_meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        conn.execute(
            "INSERT OR IGNORE INTO cache_meta(key, value) VALUES ('schema_version', ?)", (CACHE_SCHEMA_VERSION,)
        )
        conn.execute("INSERT OR IGNORE INTO cache_meta(key, value) VALUES ('api_base', ?)", (API_BASE,))
        conn.execute("INSERT OR REPLACE INTO cache_meta(key, value) VALUES ('client_version', ?)", (CLIENT_VERSION,))
        conn.commit()
        cache = cls(conn, False)
        cache._check_schema()
        return cache

    def _check_schema(self) -> None:
        try:
            row = self.conn.execute("SELECT value FROM cache_meta WHERE key = 'schema_version'").fetchone()
        except sqlite3.DatabaseError as error:
            raise AnnotatorError(f"cache file is not a MyVariant cache: {error}") from None
        if row is None or row[0] != CACHE_SCHEMA_VERSION:
            raise AnnotatorError(
                f"cache schema_version {row[0] if row else None!r} does not match expected {CACHE_SCHEMA_VERSION!r}"
            )

    def get_many(self, ids: Sequence[str], fields: Optional[str] = None) -> Dict[str, CacheEntry]:
        fields = FIELDS_PARAM if fields is None else fields  # resolved at call time, like the writers
        found: Dict[str, CacheEntry] = {}
        if self.conn is None or not ids:
            return found
        by_key = {cache_key(i, ASSEMBLY, fields, API_BASE): i for i in ids}
        keys = list(by_key)
        for start in range(0, len(keys), 400):
            chunk = keys[start : start + 400]
            marks = ",".join("?" * len(chunk))
            query = f"SELECT cache_key, notfound, response_json FROM myvariant_cache WHERE cache_key IN ({marks})"
            for key, notfound, response_json in self.conn.execute(query, chunk):
                found[by_key[key]] = (bool(notfound), None if notfound else json.loads(response_json))
        return found

    def put_many(self, entries: Dict[str, CacheEntry], fields: str, fetched_at: str) -> None:
        if self.conn is None or self.readonly:
            raise AnnotatorError("cache is read-only")
        rows = []
        for hgvs_id, (notfound, hit) in sorted(entries.items()):
            payload = {"query": hgvs_id, "notfound": True} if notfound else hit
            rows.append(
                (
                    cache_key(hgvs_id, ASSEMBLY, fields, API_BASE),
                    hgvs_id,
                    ASSEMBLY,
                    fields,
                    200,
                    1 if notfound else 0,
                    json.dumps(payload, sort_keys=True),
                    fetched_at,
                )
            )
        self.conn.executemany("INSERT OR REPLACE INTO myvariant_cache VALUES (?,?,?,?,?,?,?,?)", rows)
        self.conn.commit()

    def close(self) -> None:
        if self.conn is not None:
            self.conn.close()
            self.conn = None

    def __enter__(self) -> "Cache":
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()


def fetch_into_cache(
    cache: Cache,
    ids: Sequence[str],
    post: PostFn,
    clock: Callable[[], str] = utc_now,
) -> Dict[str, CacheEntry]:
    """Fetch IDs in batches of at most BATCH_SIZE, caching each batch as it arrives."""
    fetched: Dict[str, CacheEntry] = {}
    ids = list(ids)
    for start in range(0, len(ids), BATCH_SIZE):
        chunk = ids[start : start + BATCH_SIZE]
        payload = post(chunk, FIELDS_PARAM, ASSEMBLY, API_BASE)
        by_query: Dict[str, dict] = {}
        for item in payload:
            if not isinstance(item, dict):
                continue
            key = item.get("query", item.get("_id"))
            if isinstance(key, str):
                by_query.setdefault(key, item)
        absent = [i for i in chunk if i not in by_query]
        if absent:
            raise AnnotatorError(
                f"MyVariant.info returned no entry for {len(absent)} queried ID(s), e.g. {', '.join(absent[:3])}"
            )
        batch: Dict[str, CacheEntry] = {}
        for hgvs_id in chunk:
            item = by_query[hgvs_id]
            if item.get("notfound"):
                batch[hgvs_id] = (True, None)
            else:
                batch[hgvs_id] = (False, {k: v for k, v in item.items() if k != "_score"})
        cache.put_many(batch, FIELDS_PARAM, clock())
        fetched.update(batch)
    return fetched


# --------------------------------------------------------------------------- #
# Input
# --------------------------------------------------------------------------- #
def load_query_variants(path: Path) -> Tuple[Dict[str, QueryVariant], int]:
    """Unique queryable variants keyed by hgvs_g_hg19, plus the number of source rows."""
    path = Path(path)
    if not path.is_file():
        raise AnnotatorError(f"{path.name}: not found; run 01_parse_cbioportal.py for this cohort first")
    variants: Dict[str, QueryVariant] = {}
    n_rows = 0
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = reader.fieldnames or []
        missing = [c for c in INPUT_REQUIRED if c not in header]
        if missing:
            raise AnnotatorError(f"{path.name}: missing required column(s): {', '.join(missing)}")
        for line_no, row in enumerate(reader, start=2):
            if row["record_type"] != tr.RECORD_SNV_INDEL or row["is_nonsynonymous"] != "True":
                continue
            hgvs = (row["hgvs_g_hg19"] or "").strip()
            if tr.is_missing(hgvs):
                continue
            where = f"{path.name} line {line_no}"
            try:
                tr.normalize_build(row["ncbi_build"])
            except ValueError as error:
                raise AnnotatorError(f"{where}: {error}") from None
            start = tr.to_int(row["start"])
            if start is None:
                raise AnnotatorError(f"{where}: invalid start {row['start']!r}")
            candidate = QueryVariant(hgvs, start, row["ref"].strip().upper(), row["alt"].strip().upper(),
                                     row["variant_type"].strip())
            previous = variants.get(hgvs)
            if previous is None:
                variants[hgvs] = candidate
            elif previous != candidate:
                raise AnnotatorError(f"{where}: {hgvs} appears with conflicting alleles ({previous} vs {candidate})")
            n_rows += 1
    return variants, n_rows


# --------------------------------------------------------------------------- #
# Build check
# --------------------------------------------------------------------------- #
def _vcf_matches(variant: QueryVariant, vcf: dict) -> Optional[bool]:
    """True/False when the VCF record can be compared with the expected alleles, else None."""
    position = str(vcf.get("position", ""))
    ref = str(vcf.get("ref", "")).upper()
    alt = str(vcf.get("alt", "")).upper()
    if not position or not ref or not alt:
        return None
    vtype = variant.variant_type.upper()
    if vtype == "SNP":
        return position == str(variant.start) and ref == variant.ref and alt == variant.alt
    if vtype == "DEL":  # VCF: anchor base + deleted sequence -> anchor base
        return position == str(variant.start - 1) and len(ref) >= 2 and ref[1:] == variant.ref and alt == ref[:1]
    if vtype == "INS":  # VCF: anchor base -> anchor base + inserted sequence
        return position == str(variant.start) and len(ref) == 1 and alt[:1] == ref and alt[1:] == variant.alt
    return None  # multi-base substitutions may be re-normalized by the service


def build_check(variant: QueryVariant, hit: Optional[dict]) -> str:
    """OK, REF_MISMATCH, ID_MISMATCH or NOT_FOUND (PLAN.md 3.5)."""
    if hit is None:
        return "NOT_FOUND"
    vcf = hit.get("vcf")
    verdict = _vcf_matches(variant, vcf) if isinstance(vcf, dict) else None
    if verdict is True:
        return "OK"
    if verdict is False:
        return "REF_MISMATCH"
    return "OK" if hit.get("_id") == variant.hgvs else "ID_MISMATCH"


# --------------------------------------------------------------------------- #
# Extraction
# --------------------------------------------------------------------------- #
def _iter_values(obj, path: Tuple[str, ...]):
    """Yield values at a dotted path, flattening lists at every level."""
    if isinstance(obj, list):
        for item in obj:
            yield from _iter_values(item, path)
    elif not path:
        yield obj
    elif isinstance(obj, dict):
        child = obj.get(path[0])
        if child is not None:
            yield from _iter_values(child, path[1:])


def _scalar(value) -> Optional[str]:
    if value is None or isinstance(value, (dict, list, bool)):
        return None
    text = str(value).strip()
    return text if text and text.lower() not in ("none", "nan", "null") else None


def _strings(hit: dict, paths: Sequence[str]) -> List[str]:
    """Scalar strings from the first path that yields any."""
    for path in paths:
        values = [s for s in (_scalar(v) for v in _iter_values(hit, tuple(path.split(".")))) if s]
        if values:
            return values
    return []


def _floats(hit: dict, paths: Sequence[str]) -> List[float]:
    for path in paths:
        values: List[float] = []
        for raw in _iter_values(hit, tuple(path.split("."))):
            if isinstance(raw, (dict, list, bool)) or raw is None:
                continue
            try:
                number = float(raw)
            except (TypeError, ValueError):
                continue
            if math.isfinite(number):
                values.append(number)
        if values:
            return values
    return []


def _joined(values: Iterable[str]) -> str:
    distinct = sorted(set(values))
    return ";".join(distinct) if distinct else NA


def _dicts(value) -> List[dict]:
    if isinstance(value, dict):
        return [value]
    if isinstance(value, list):
        return [v for v in value if isinstance(v, dict)]
    return []


def _names(value) -> List[str]:
    items = value if isinstance(value, list) else [value]
    names = []
    for item in items:
        text = _scalar(item.get("name") if isinstance(item, dict) else item)
        if text:
            names.append(text)
    return sorted(set(names))


_EVIDENCE_KEYS = ("evidence_items", "evidenceItems", "evidence")
_PROFILE_KEYS = ("molecularProfiles", "molecular_profiles")
_LEVEL_KEYS = ("evidence_level", "evidenceLevel")
_DIRECTION_KEYS = ("evidence_direction", "evidenceDirection")
_SIGNIFICANCE_KEYS = ("clinical_significance", "clinicalSignificance", "significance")
_DRUG_KEYS = ("drugs", "drug", "therapies", "therapy")


def _records(value) -> List[dict]:
    """A dict or list of dicts, unwrapping GraphQL-style {'nodes': [...]} / {'edges': [{'node': ...}]}."""
    if isinstance(value, dict):
        if isinstance(value.get("nodes"), list):
            return _dicts(value["nodes"])
        if isinstance(value.get("edges"), list):
            return [e["node"] for e in value["edges"] if isinstance(e, dict) and isinstance(e.get("node"), dict)]
    return _dicts(value)


def _first_scalar(entry: dict, keys: Sequence[str]) -> Optional[str]:
    for key in keys:
        text = _scalar(entry.get(key))
        if text is not None:
            return text
    return None


def _evidence_entries(container: dict) -> List[dict]:
    entries: List[dict] = []
    for key in _EVIDENCE_KEYS:
        if key in container:
            entries.extend(_records(container[key]))
    return entries


def civic_evidence(hit: dict) -> List[dict]:
    """CIViC evidence items as {drug, disease, evidence_level, evidence_direction, clinical_significance}.

    Two MyVariant.info layouts are read, and may appear together:
      * civic.evidence_items[]                                  (snake_case keys)
      * civic.molecularProfiles[].evidenceItems[]               (camelCase keys: evidenceLevel,
        evidenceDirection, significance / clinicalSignificance, therapies[] / drugs[])
    An item with an ``id`` is counted once even if several molecular profiles list it.
    """
    items: List[dict] = []
    seen_ids: set = set()
    for civic in _records(hit.get("civic")):
        entries = _evidence_entries(civic)
        for profile_key in _PROFILE_KEYS:
            for profile in _records(civic.get(profile_key)):
                entries.extend(_evidence_entries(profile))
        for entry in entries:
            identifier = _scalar(entry.get("id"))
            if identifier is not None:
                if identifier in seen_ids:
                    continue
                seen_ids.add(identifier)
            drugs: List[str] = []
            for key in _DRUG_KEYS:
                drugs = _names(entry.get(key))
                if drugs:
                    break
            disease = entry.get("disease")
            items.append(
                {
                    "drug": ";".join(drugs) if drugs else None,
                    "disease": _scalar(disease.get("name") if isinstance(disease, dict) else disease),
                    "evidence_level": _first_scalar(entry, _LEVEL_KEYS),
                    "evidence_direction": _first_scalar(entry, _DIRECTION_KEYS),
                    "clinical_significance": _first_scalar(entry, _SIGNIFICANCE_KEYS),
                }
            )
    return sorted(items, key=lambda item: json.dumps(item, sort_keys=True, ensure_ascii=False))


def annotation_row(variant: QueryVariant, hit: Optional[dict]) -> Dict[str, str]:
    check = build_check(variant, hit)
    row = {column: NA for column in ANNOTATION_COLUMNS}
    row.update(
        {
            "hgvs_g_hg19": variant.hgvs,
            "query_assembly": ASSEMBLY,
            "mv_found": str(hit is not None),
            "mv_id": NA if hit is None else (_scalar(hit.get("_id")) or NA),
            "build_check": check,
            "civic_evidence_n": "0",
            "civic_evidence_json": "[]",
        }
    )
    if hit is None or check != "OK":
        return row  # a mismatching record describes another allele: leave annotations NA

    row["dbsnp_rsid"] = _joined(_strings(hit, ["dbsnp.rsid"]))
    row["clinvar_variation_id"] = _joined(_strings(hit, ["clinvar.variant_id", "clinvar.variation_id"]))
    row["clinvar_clinsig"] = _joined(_strings(hit, ["clinvar.rcv.clinical_significance", "clinvar.clinical_significance"]))
    row["clinvar_review_status"] = _joined(_strings(hit, ["clinvar.rcv.review_status", "clinvar.review_status"]))
    evidence = civic_evidence(hit)
    row["civic_evidence_n"] = str(len(evidence))
    row["civic_evidence_json"] = json.dumps(evidence, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    row["cosmic_id"] = _joined(_strings(hit, ["cosmic.cosmic_id"]))
    cadd = _floats(hit, ["cadd.phred"])
    row["cadd_phred"] = repr(max(cadd)) if cadd else NA
    gnomad = _floats(hit, ["gnomad_exome.af.af", "gnomad_exome.af"]) or _floats(
        hit, ["gnomad_genome.af.af", "gnomad_genome.af"]
    )
    row["gnomad_af"] = repr(max(gnomad)) if gnomad else NA
    row["sift_pred"] = _joined(_strings(hit, ["dbnsfp.sift.pred"]))
    row["polyphen2_pred"] = _joined(_strings(hit, ["dbnsfp.polyphen2.hdiv.pred", "dbnsfp.polyphen2.hvar.pred"]))
    return row


def flatten_paths(obj, max_depth: int = 3) -> List[str]:
    """Dotted key paths in a response (lists collapsed), truncated at max_depth."""
    found: set = set()

    def walk(node, prefix: str) -> None:
        if isinstance(node, list):
            for item in node:
                walk(item, prefix)
        elif isinstance(node, dict):
            for key, value in node.items():
                path = f"{prefix}.{key}" if prefix else key
                if path.count(".") + 1 >= max_depth or not isinstance(value, (dict, list)):
                    found.add(path)
                else:
                    walk(value, path)

    walk(obj, "")
    return sorted(found)


# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #
class AnnotationResult(NamedTuple):
    rows: List[Dict[str, str]]
    n_source_rows: int
    cache_hits: int
    fetched: int
    decisions: List[Tuple[str, str]]


def _fmt_counter(counter: Counter) -> str:
    return ", ".join(f"{key}={value}" for key, value in sorted(counter.items()))


def check_build_guard(rows: List[Dict[str, str]]) -> int:
    """Return the mismatch count; raise GenomeBuildError if it exceeds 1% of queried IDs."""
    mismatches = [r for r in rows if r["build_check"] in _BUILD_MISMATCHES]
    if rows and Fraction(len(mismatches), len(rows)) > MISMATCH_LIMIT:
        examples = ", ".join(r["hgvs_g_hg19"] for r in mismatches[:3])
        raise GenomeBuildError(
            f"likely wrong genome build: {len(mismatches)} of {len(rows)} queried variants "
            f"({len(mismatches) / len(rows):.1%}) do not match hg19 (limit 1%), e.g. {examples}"
        )
    return len(mismatches)


def build_decisions(
    cohort: str,
    rows: List[Dict[str, str]],
    n_source_rows: int,
    observed_keys: Counter,
    mismatches: int,
) -> List[Tuple[str, str]]:
    prefix = f"02-{cohort}-"
    entries: List[Tuple[str, str]] = []
    entries.append(
        (
            prefix + "field-schema",
            f"{cohort}: MyVariant.info schema used: POST {API_BASE}/variant, assembly={ASSEMBLY}, "
            f"batches of at most {BATCH_SIZE}, fields={FIELDS_PARAM}. Extraction: dbsnp.rsid; "
            "clinvar.variant_id (fallback variation_id); clinvar.rcv[].clinical_significance and review_status "
            "(fallback clinvar.*); civic.evidence_items[] or civic.molecularProfiles[].evidenceItems[] (camelCase "
            "evidenceLevel/evidenceDirection/significance, therapies[]/drugs[], de-duplicated by evidence id) -> "
            "{drug, disease, evidence_level, evidence_direction, clinical_significance}; cosmic.cosmic_id; cadd.phred (max if several); gnomad_af = "
            "gnomad_exome.af.af else gnomad_genome.af.af; sift_pred = dbnsfp.sift.pred; polyphen2_pred = "
            "dbnsfp.polyphen2.hdiv.pred else hvar.pred. Annotation columns are NA for REF/ID mismatches.",
        )
    )
    n = len(rows)
    if n == 0:
        entries.append((prefix + "annotation-summary", f"{cohort}: no nonsynonymous somatic SNV/indel variants "
                        "with hgvs_g_hg19 to annotate; annotation table is empty."))
        return entries

    found = sum(1 for r in rows if r["mv_found"] == "True")
    populated = {c: sum(1 for r in rows if r[c] != NA) for c in ANNOTATION_VALUE_COLUMNS}
    civic_with = sum(1 for r in rows if int(r["civic_evidence_n"]) > 0)
    civic_items = sum(int(r["civic_evidence_n"]) for r in rows)
    clinvar_any = sum(1 for r in rows if r["clinvar_variation_id"] != NA or r["clinvar_clinsig"] != NA)
    keys_text = _fmt_counter(Counter({k: v for k, v in observed_keys.items()}))
    entries.append(
        (
            prefix + "annotation-summary",
            f"{cohort}: {n_source_rows} nonsynonymous somatic SNV/indel row(s) -> {n} unique hgvs_g_hg19 queried "
            f"(QC-filtered variants included); found={found}, not_found={n - found}; "
            f"build_check: {_fmt_counter(Counter(r['build_check'] for r in rows))}; populated: "
            f"dbsnp_rsid={populated['dbsnp_rsid']}, clinvar={clinvar_any}, "
            f"civic={civic_with} ({civic_items} evidence items), cosmic_id={populated['cosmic_id']}, "
            f"cadd_phred={populated['cadd_phred']}, gnomad_af={populated['gnomad_af']}, "
            f"sift_pred={populated['sift_pred']}, polyphen2_pred={populated['polyphen2_pred']}; "
            f"observed top-level keys across {found} hit(s): {keys_text or 'none'}.",
        )
    )
    entries.append(
        (
            prefix + "build-guard",
            f"{cohort}: genome-build guard passed: {mismatches} REF/ID mismatch(es) among {n} queried IDs "
            "(stop limit: more than 1%)."
            + (" Annotation columns were set to NA for those variants." if mismatches else ""),
        )
    )
    return entries


def annotate(
    cohort: str,
    tables_dir: Path,
    cache_dir: Path,
    offline: bool = False,
    post: Optional[PostFn] = None,
    clock: Callable[[], str] = utc_now,
) -> AnnotationResult:
    variants, n_source_rows = load_query_variants(Path(tables_dir) / f"{cohort}_variants_parsed.tsv")
    ids = sorted(variants)
    cache_path = Path(cache_dir) / CACHE_FILENAME

    with Cache.open(cache_path, readonly=offline) as cache:
        entries = cache.get_many(ids)
        cache_hits = len(entries)
        missing = [i for i in ids if i not in entries]
        fetched = 0
        if missing:
            if offline:
                shown = ", ".join(missing[:20]) + (f", ... (+{len(missing) - 20} more)" if len(missing) > 20 else "")
                raise AnnotatorError(
                    f"--offline: {len(missing)} queried ID(s) are not in the cache {cache_path.name}: {shown}"
                )
            if post is None:
                raise AnnotatorError("no network client available")
            new_entries = fetch_into_cache(cache, missing, post, clock)
            entries.update(new_entries)
            fetched = len(new_entries)

    rows = []
    observed_keys: Counter = Counter()
    for hgvs in ids:
        notfound, hit = entries[hgvs]
        hit = None if notfound else hit
        if hit is not None:
            observed_keys.update(k for k in hit if k not in ("query", "_id", "_version", "vcf"))
        rows.append(annotation_row(variants[hgvs], hit))

    mismatches = check_build_guard(rows)
    decisions = build_decisions(cohort, rows, n_source_rows, observed_keys, mismatches)
    return AnnotationResult(rows, n_source_rows, cache_hits, fetched, decisions)


def run_probe(cache_dir: Path, post: PostFn, clock: Callable[[], str] = utc_now) -> List[Tuple[str, str]]:
    """Query EGFR L858R and KRAS G12C live, print what came back, return a DECISIONS entry."""
    ids = [variant.hgvs for _label, variant in PROBE_VARIANTS]
    with Cache.open(Path(cache_dir) / CACHE_FILENAME) as cache:
        entries = cache.get_many(ids)
        missing = [i for i in ids if i not in entries]
        if missing:
            entries.update(fetch_into_cache(cache, missing, post, clock))

    parts = []
    all_paths: set = set()
    for label, variant in PROBE_VARIANTS:
        notfound, hit = entries[variant.hgvs]
        hit = None if notfound else hit
        row = annotation_row(variant, hit)
        paths = flatten_paths(hit) if hit else []
        all_paths.update(paths)
        filled = [c for c in ANNOTATION_VALUE_COLUMNS if row[c] != NA] + (
            ["civic_evidence"] if int(row["civic_evidence_n"]) else []
        )
        print(f"probe {label} {variant.hgvs}: found={row['mv_found']} build_check={row['build_check']}")
        print(f"  response paths: {', '.join(paths) or 'none'}")
        print(f"  output columns populated: {', '.join(filled) or 'none'}")
        parts.append(f"{label} {variant.hgvs}: found={row['mv_found']}, build_check={row['build_check']}, "
                     f"populated={','.join(filled) or 'none'}")
    text = (
        f"probe: live MyVariant.info hg19 probe: {'; '.join(parts)}. Response paths seen (depth<=3): "
        f"{', '.join(sorted(all_paths)) or 'none'}."
    )
    return [("02-probe", text)]


# --------------------------------------------------------------------------- #
# Output and audit trail
# --------------------------------------------------------------------------- #
def render_tsv(columns: List[str], rows: List[Dict[str, str]]) -> str:
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(str(row[c]).replace("\r", " ").replace("\n", " ").replace("\t", " ") for c in columns))
    return "\n".join(lines) + "\n"


_DECISIONS_HEADER = (
    "# DECISIONS.md\n\n"
    "Human-in-the-loop audit trail of assumptions (missing values, deduplication, "
    "transcript selection, survival censoring).\n\n"
)


def append_decisions(path: Path, entries: List[Tuple[str, str]]) -> int:
    """Append entries whose exact line is not already present; return the number appended."""
    path = Path(path)
    existing = path.read_text(encoding="utf-8") if path.exists() else ""
    new_lines: List[str] = []
    for key, text in entries:
        line = f"- [{key}] (02_annotate_myvariant.py) {text}\n"
        if line not in existing and line not in new_lines:
            new_lines.append(line)
    if not new_lines:
        return 0
    if not existing:
        existing = _DECISIONS_HEADER
    elif not existing.endswith("\n"):
        existing += "\n"
    path.write_text(existing + "".join(new_lines), encoding="utf-8")
    return len(new_lines)


def _resolve(path_arg: str) -> Path:
    path = Path(path_arg)
    return path if path.is_absolute() else PROJECT_ROOT / path


def main(argv: Optional[List[str]] = None, *, post: Optional[PostFn] = None) -> int:
    parser = argparse.ArgumentParser(description="Annotate parsed variants with MyVariant.info (hg19).")
    parser.add_argument("--cohort", required=True, choices=COHORTS)
    parser.add_argument("--tables-dir", default="results/tables", help="Directory with parsed tables (project-relative).")
    parser.add_argument("--cache-dir", default="data/cache", help="Cache directory (project-relative).")
    parser.add_argument("--offline", action="store_true", help="Use the cache only; a miss is a hard error.")
    parser.add_argument("--probe", action="store_true", help="Also run the one-time live probe (EGFR L858R, KRAS G12C).")
    parser.add_argument("--decisions", default="DECISIONS.md", help="Audit-trail file (project-relative).")
    parser.add_argument("--no-decisions", action="store_true", help="Do not touch DECISIONS.md.")
    args = parser.parse_args(argv)
    if args.offline and args.probe:
        parser.error("--probe needs network access and cannot be combined with --offline")

    tables_dir, cache_dir = _resolve(args.tables_dir), _resolve(args.cache_dir)
    client = post or myvariant_post
    try:
        decisions: List[Tuple[str, str]] = []
        if args.probe:
            decisions += run_probe(cache_dir, client)
        result = annotate(args.cohort, tables_dir, cache_dir, offline=args.offline, post=client)
    except GenomeBuildError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 3
    except AnnotatorError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    output_path = tables_dir / f"{args.cohort}_annotations_hg19.tsv"
    output_path.write_bytes(render_tsv(ANNOTATION_COLUMNS, result.rows).encode("utf-8"))
    print(f"wrote {output_path} ({len(result.rows)} variants; {result.cache_hits} from cache, {result.fetched} fetched)")
    if not args.no_decisions:
        appended = append_decisions(_resolve(args.decisions), decisions + result.decisions)
        print(f"DECISIONS.md: {appended} new entr{'y' if appended == 1 else 'ies'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
