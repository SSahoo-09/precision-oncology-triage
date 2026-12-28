"""Tests for scripts/02_annotate_myvariant.py (PLAN.md section 3).

No test touches the network: urllib's urlopen is replaced with a function that
fails, and all API traffic goes through a FakeServer or a fake opener.
"""

from __future__ import annotations

import csv
import importlib.util
import io
import json
import sqlite3
import sys
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import tier_rules as tr  # noqa: E402


def _load_script(module_name: str, filename: str):
    spec = importlib.util.spec_from_file_location(module_name, SCRIPTS / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


gen = _load_script("make_toy_data", "00_make_toy_data.py")
P = _load_script("parse_cbioportal", "01_parse_cbioportal.py")
A = _load_script("annotate_myvariant", "02_annotate_myvariant.py")


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    def blocked(*args, **kwargs):
        raise AssertionError("network access attempted in a test")

    monkeypatch.setattr(urllib.request, "urlopen", blocked)


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
L858R = "chr7:g.55259515T>G"
G12C = "chr12:g.25398285C>A"
EX19 = "chr7:g.55242465_55242479del"

L858R_ANNOTATIONS = {
    "dbsnp": {"rsid": "rs121434568"},
    "clinvar": {
        "variant_id": 16609,
        "rcv": [
            {"clinical_significance": "Pathogenic", "review_status": "criteria provided, single submitter"},
            {"clinical_significance": "Likely pathogenic", "review_status": "no assertion criteria provided"},
            {"clinical_significance": "Pathogenic", "review_status": "criteria provided, single submitter"},
        ],
    },
    "civic": {
        "evidence_items": [
            {
                "drugs": [{"name": "Gefitinib"}, {"name": "Erlotinib"}],
                "disease": {"name": "Lung Non-small Cell Carcinoma"},
                "evidence_level": "A",
                "evidence_direction": "Supports",
                "clinical_significance": "Sensitivity/Response",
            },
            {
                "drugs": [{"name": "Osimertinib"}],
                "disease": {"name": "Lung Non-small Cell Carcinoma"},
                "evidence_level": "B",
                "evidence_direction": "Supports",
                "clinical_significance": "Sensitivity/Response",
            },
        ]
    },
    "cosmic": {"cosmic_id": "COSM6224"},
    "cadd": {"phred": 25.1},
    "gnomad_exome": {"af": {"af": 4.0e-06}},
    "gnomad_genome": {"af": {"af": 1e-05}},
    "dbnsfp": {"sift": {"pred": ["D", "D"]}, "polyphen2": {"hdiv": {"pred": ["D", "P"]}, "hvar": {"pred": "B"}}},
}


def vcf_for(v):
    vtype = v.variant_type.upper()
    if vtype == "DEL":
        return {"position": str(v.start - 1), "ref": "A" + v.ref, "alt": "A"}
    if vtype == "INS":
        return {"position": str(v.start), "ref": "A", "alt": "A" + v.alt}
    return {"position": str(v.start), "ref": v.ref, "alt": v.alt}


class FakeServer:
    """Stands in for MyVariant.info: a consistent hit for every known variant."""

    def __init__(self, variants, notfound=(), overrides=None, annotations=None, omit=()):
        self.variants = variants
        self.notfound = set(notfound)
        self.overrides = overrides or {}
        self.annotations = annotations or {}
        self.omit = set(omit)
        self.calls = []

    def post(self, ids, fields, assembly, api_base):
        assert assembly == "hg19" and api_base == A.API_BASE and fields == A.FIELDS_PARAM
        assert len(ids) <= 500
        self.calls.append(list(ids))
        out = []
        for hgvs in ids:
            if hgvs in self.omit:
                continue
            if hgvs in self.notfound:
                out.append({"query": hgvs, "notfound": True})
                continue
            hit = {"query": hgvs, "_id": hgvs, "_score": 1.0, "vcf": vcf_for(self.variants[hgvs])}
            hit.update(self.annotations.get(hgvs, {}))
            hit.update(self.overrides.get(hgvs, {}))
            out.append(hit)
        return out

    @property
    def n_ids(self):
        return sum(len(c) for c in self.calls)


def parsed_row(**overrides):
    row = {c: "NA" for c in P.VARIANT_COLUMNS}
    row.update(
        cohort="x", data_origin="REAL", patient_id="P1", sample_id="S1", record_type="SOMATIC_SNV_INDEL",
        gene="EGFR", chrom="7", start="55259515", end="55259515", ref="T", alt="G", variant_type="SNP",
        variant_classification="Missense_Mutation", ncbi_build="GRCh37", is_nonsynonymous="True",
        hgvs_g_hg19=L858R,
    )
    row.update(overrides)
    return row


def snv_rows(n, start_at=1000):
    return [
        parsed_row(start=str(start_at + i), end=str(start_at + i), chrom="1", hgvs_g_hg19=f"chr1:g.{start_at + i}A>C",
                   ref="A", alt="C", sample_id=f"S{i}")
        for i in range(n)
    ]


def write_parsed(tables, cohort, rows):
    tables = Path(tables)
    tables.mkdir(parents=True, exist_ok=True)
    (tables / f"{cohort}_variants_parsed.tsv").write_bytes(P.render_tsv(P.VARIANT_COLUMNS, rows).encode("utf-8"))


def variants_of(tables, cohort):
    return A.load_query_variants(Path(tables) / f"{cohort}_variants_parsed.tsv")[0]


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames), list(reader)


@pytest.fixture(scope="module")
def toy_tables(tmp_path_factory):
    base = tmp_path_factory.mktemp("toy_annot")
    gen.write_fixture(base / "toy")
    tables = base / "tables"
    P.write_outputs(P.parse_cohort("toy", base / "toy"), "toy", tables)
    return tables


def run_main(tables, cache, cohort="toy", server=None, extra=(), decisions=None):
    args = ["--cohort", cohort, "--tables-dir", str(tables), "--cache-dir", str(cache)]
    args += ["--decisions", str(decisions)] if decisions else ["--no-decisions"]
    args += list(extra)
    return A.main(args, post=server.post if server else None)


# --------------------------------------------------------------------------- #
# Input selection
# --------------------------------------------------------------------------- #
def test_selects_unique_nonsynonymous_somatic_snv_indel_ids(toy_tables):
    variants, n_rows = A.load_query_variants(toy_tables / "toy_variants_parsed.tsv")
    assert len(variants) == 10  # silent EGFR Q787Q, fusions and PGx rows excluded
    assert set(variants) >= {L858R, G12C, EX19, "chr7:g.55249071C>T", "chr7:g.55249092G>C", "chr12:g.25398284C>T",
                             "chr7:g.140453136A>T", "chr17:g.7578406C>T", "chr17:g.7577538C>T"}
    assert "chr7:g.55249063G>A" not in variants  # silent
    assert n_rows == 24  # 25 SNV/indel rows minus 1 silent
    assert variants[EX19] == A.QueryVariant(EX19, 55242465, "GGAATTAAGAGAAGC", "-", "DEL")


def test_qc_filtered_variants_are_still_annotated(tmp_path):
    rows = [parsed_row(t_ref_count="4980", t_alt_count="20", t_depth="5000", vaf="0.004")]  # VAF < 0.005
    write_parsed(tmp_path, "hybrid", rows)
    assert set(variants_of(tmp_path, "hybrid")) == {L858R}


def test_non_target_rows_are_ignored(tmp_path):
    rows = [
        parsed_row(record_type="SOMATIC_FUSION", hgvs_g_hg19="NA", is_nonsynonymous="True"),
        parsed_row(record_type="GERMLINE_PGX", hgvs_g_hg19="NA", is_nonsynonymous="False"),
        parsed_row(is_nonsynonymous="False"),
        parsed_row(hgvs_g_hg19="NA"),
        parsed_row(start="5", hgvs_g_hg19="chr7:g.5T>G"),
    ]
    write_parsed(tmp_path, "hybrid", rows)
    assert set(variants_of(tmp_path, "hybrid")) == {"chr7:g.5T>G"}


def test_input_errors(tmp_path):
    with pytest.raises(A.AnnotatorError, match="run 01_parse_cbioportal.py"):
        A.load_query_variants(tmp_path / "nope.tsv")
    path = tmp_path / "hybrid_variants_parsed.tsv"
    path.write_text("record_type\tstart\n", encoding="utf-8")
    with pytest.raises(A.AnnotatorError, match=r"missing required column\(s\): is_nonsynonymous"):
        A.load_query_variants(path)
    write_parsed(tmp_path, "y", [parsed_row(ncbi_build="GRCh38")])
    with pytest.raises(A.AnnotatorError, match=r"y_variants_parsed\.tsv line 2.*GRCh38"):
        A.load_query_variants(tmp_path / "y_variants_parsed.tsv")
    write_parsed(tmp_path, "z", [parsed_row(), parsed_row(ref="C", alt="A")])
    with pytest.raises(A.AnnotatorError, match="conflicting alleles"):
        A.load_query_variants(tmp_path / "z_variants_parsed.tsv")
    write_parsed(tmp_path, "w", [parsed_row(start="abc")])
    with pytest.raises(A.AnnotatorError, match="invalid start"):
        A.load_query_variants(tmp_path / "w_variants_parsed.tsv")


# --------------------------------------------------------------------------- #
# HTTP client
# --------------------------------------------------------------------------- #
class FakeResponse(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def http_error(code):
    return urllib.error.HTTPError("https://myvariant.info/v1/variant", code, "err", {}, io.BytesIO(b""))


def test_post_request_shape():
    seen = {}

    def opener(request, timeout):
        seen["url"], seen["method"], seen["timeout"] = request.full_url, request.get_method(), timeout
        seen["body"] = urllib.parse.parse_qs(request.data.decode("utf-8"))
        seen["headers"] = {k.lower(): v for k, v in request.header_items()}
        return FakeResponse(json.dumps([{"query": L858R, "_id": L858R}]).encode("utf-8"))

    out = A.myvariant_post([L858R, G12C], A.FIELDS_PARAM, "hg19", A.API_BASE, opener=opener)
    assert out == [{"query": L858R, "_id": L858R}]
    assert seen["url"] == "https://myvariant.info/v1/variant" and seen["method"] == "POST"
    assert seen["body"] == {"ids": [f"{L858R},{G12C}"], "fields": [A.FIELDS_PARAM], "assembly": ["hg19"]}
    assert seen["headers"]["content-type"] == "application/x-www-form-urlencoded"
    assert "key" not in json.dumps(seen["headers"]).lower().replace("content-type", "")


def test_post_retries_with_backoff_then_succeeds():
    attempts, sleeps = [], []

    def opener(request, timeout):
        attempts.append(1)
        if len(attempts) == 1:
            raise http_error(503)
        if len(attempts) == 2:
            raise urllib.error.URLError("boom")
        if len(attempts) == 3:
            raise http_error(429)
        return FakeResponse(b"[]")

    assert A.myvariant_post([L858R], "f", "hg19", A.API_BASE, opener=opener, sleep=sleeps.append) == []
    assert len(attempts) == 4 and sleeps == [1, 2, 4]


def test_post_gives_up_and_does_not_retry_client_errors():
    sleeps = []

    def always_503(request, timeout):
        raise http_error(503)

    with pytest.raises(A.AnnotatorError, match="failed after 4 attempts"):
        A.myvariant_post([L858R], "f", "hg19", A.API_BASE, opener=always_503, sleep=sleeps.append)
    assert len(sleeps) == 3

    calls = []

    def bad_request(request, timeout):
        calls.append(1)
        raise http_error(400)

    with pytest.raises(A.AnnotatorError, match="HTTP 400"):
        A.myvariant_post([L858R], "f", "hg19", A.API_BASE, opener=bad_request, sleep=lambda s: None)
    assert len(calls) == 1


def test_post_rejects_bad_payload_oversize_and_empty():
    with pytest.raises(A.AnnotatorError, match="unexpected MyVariant.info response"):
        A.myvariant_post([L858R], "f", "hg19", A.API_BASE, opener=lambda r, timeout: FakeResponse(b'{"a":1}'))
    with pytest.raises(A.AnnotatorError, match="exceeds the limit of 500"):
        A.myvariant_post([f"id{i}" for i in range(501)], "f", "hg19", A.API_BASE, opener=lambda r, timeout: None)
    assert A.myvariant_post([], "f", "hg19", A.API_BASE) == []  # no request, no network


def test_post_invalid_json_is_retried_as_error():
    with pytest.raises(A.AnnotatorError, match="failed after 2 attempts"):
        A.myvariant_post([L858R], "f", "hg19", A.API_BASE, retries=2, sleep=lambda s: None,
                         opener=lambda r, timeout: FakeResponse(b"<html>"))


# --------------------------------------------------------------------------- #
# Batching
# --------------------------------------------------------------------------- #
def test_batches_never_exceed_500(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(1201))
    server = FakeServer(variants_of(tmp_path / "t", "hybrid"))
    result = A.annotate("hybrid", tmp_path / "t", tmp_path / "cache", post=server.post)
    assert [len(c) for c in server.calls] == [500, 500, 201]
    assert len(result.rows) == 1201 and result.fetched == 1201 and result.cache_hits == 0
    assert all(r["build_check"] == "OK" for r in result.rows)


def test_exactly_500_ids_is_one_batch_and_501_is_two(tmp_path):
    for n, expected in ((500, [500]), (501, [500, 1])):
        tables = tmp_path / f"t{n}"
        write_parsed(tables, "hybrid", snv_rows(n))
        server = FakeServer(variants_of(tables, "hybrid"))
        A.annotate("hybrid", tables, tmp_path / f"c{n}", post=server.post)
        assert [len(c) for c in server.calls] == expected


def test_duplicate_variants_are_queried_once(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", [parsed_row(sample_id="S1"), parsed_row(sample_id="S2"), parsed_row(sample_id="S3")])
    server = FakeServer(variants_of(tmp_path / "t", "hybrid"))
    result = A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=server.post)
    assert server.calls == [[L858R]] and len(result.rows) == 1 and result.n_source_rows == 3


def test_response_missing_a_queried_id_is_an_error_and_not_cached(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(3))
    variants = variants_of(tmp_path / "t", "hybrid")
    server = FakeServer(variants, omit=["chr1:g.1001A>C"])
    with pytest.raises(A.AnnotatorError, match="returned no entry for 1 queried ID"):
        A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=server.post)
    with A.Cache.open(tmp_path / "c" / A.CACHE_FILENAME, readonly=True) as cache:
        assert cache.get_many(sorted(variants)) == {}


def test_hit_is_matched_by_id_when_query_key_is_absent(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", [parsed_row()])
    variants = variants_of(tmp_path / "t", "hybrid")

    def post(ids, fields, assembly, api_base):
        return [{"_id": L858R, "vcf": vcf_for(variants[L858R])}]

    result = A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=post)
    assert result.rows[0]["build_check"] == "OK"


# --------------------------------------------------------------------------- #
# Cache
# --------------------------------------------------------------------------- #
def test_cache_schema_matches_plan(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", [parsed_row()])
    A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=FakeServer(variants_of(tmp_path / "t", "hybrid")).post)
    path = tmp_path / "c" / "myvariant_hg19.sqlite"
    assert path.is_file()
    conn = sqlite3.connect(path)
    cols = [r[1] for r in conn.execute("PRAGMA table_info(myvariant_cache)")]
    assert cols == ["cache_key", "hgvs_id", "assembly", "fields", "http_status", "notfound", "response_json",
                    "fetched_at_utc"]
    pk = [r[1] for r in conn.execute("PRAGMA table_info(myvariant_cache)") if r[5]]
    assert pk == ["cache_key"]
    meta = dict(conn.execute("SELECT key, value FROM cache_meta"))
    assert set(meta) == {"schema_version", "api_base", "client_version"}
    assert meta["api_base"] == "https://myvariant.info/v1" and meta["schema_version"] == "1"
    (row,) = conn.execute("SELECT * FROM myvariant_cache").fetchall()
    assert row[0] == A.cache_key(L858R, "hg19", A.FIELDS_PARAM, A.API_BASE) and len(row[0]) == 64
    assert row[1:6] == (L858R, "hg19", A.FIELDS_PARAM, 200, 0)
    assert json.loads(row[6])["_id"] == L858R and "_score" not in json.loads(row[6])
    assert row[6] == json.dumps(json.loads(row[6]), sort_keys=True)
    assert row[7]  # fetched_at_utc present


def test_cache_key_depends_on_every_component():
    base = A.cache_key(L858R, "hg19", "a,b", "https://x")
    assert len({base, A.cache_key(G12C, "hg19", "a,b", "https://x"), A.cache_key(L858R, "hg38", "a,b", "https://x"),
                A.cache_key(L858R, "hg19", "a", "https://x"), A.cache_key(L858R, "hg19", "a,b", "https://y")}) == 5


def test_second_run_makes_zero_network_calls_and_output_is_identical(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(5))
    server = FakeServer(variants_of(tmp_path / "t", "hybrid"), notfound=["chr1:g.1002A>C"],
                        annotations={"chr1:g.1000A>C": L858R_ANNOTATIONS})
    clock_values = iter(["2026-01-01T00:00:00+00:00", "2030-12-31T23:59:59+00:00"])
    assert run_main(tmp_path / "t", tmp_path / "c", "hybrid", server) == 0
    first = (tmp_path / "t" / "hybrid_annotations_hg19.tsv").read_bytes()
    n_calls = len(server.calls)
    assert run_main(tmp_path / "t", tmp_path / "c", "hybrid", server) == 0
    assert len(server.calls) == n_calls  # no new requests: negatives are cached too
    assert (tmp_path / "t" / "hybrid_annotations_hg19.tsv").read_bytes() == first
    # a different clock cannot change result tables
    A.annotate("hybrid", tmp_path / "t", tmp_path / "c2", post=server.post, clock=lambda: next(clock_values))
    assert run_main(tmp_path / "t", tmp_path / "c3", "hybrid", server) == 0
    assert (tmp_path / "t" / "hybrid_annotations_hg19.tsv").read_bytes() == first
    conn = sqlite3.connect(tmp_path / "c" / A.CACHE_FILENAME)
    assert conn.execute("SELECT COUNT(*), SUM(notfound) FROM myvariant_cache").fetchone() == (5, 1)


def test_only_new_ids_are_fetched_when_cache_is_partial(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(3))
    server = FakeServer(variants_of(tmp_path / "t", "hybrid"))
    A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=server.post)
    write_parsed(tmp_path / "t", "hybrid", snv_rows(5))
    server2 = FakeServer(variants_of(tmp_path / "t", "hybrid"))
    result = A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=server2.post)
    assert server2.calls == [["chr1:g.1003A>C", "chr1:g.1004A>C"]]
    assert (result.cache_hits, result.fetched) == (3, 2)


def test_changed_fields_list_invalidates_cache(tmp_path, monkeypatch):
    write_parsed(tmp_path / "t", "hybrid", [parsed_row()])
    variants = variants_of(tmp_path / "t", "hybrid")
    A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=FakeServer(variants).post)
    monkeypatch.setattr(A, "FIELDS_PARAM", A.FIELDS_PARAM + ",extra")
    server = FakeServer(variants)
    A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=server.post)
    assert server.n_ids == 1


def test_offline_with_warm_cache_makes_no_calls(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(4))
    server = FakeServer(variants_of(tmp_path / "t", "hybrid"))
    assert run_main(tmp_path / "t", tmp_path / "c", "hybrid", server) == 0
    online = (tmp_path / "t" / "hybrid_annotations_hg19.tsv").read_bytes()
    calls = len(server.calls)
    (tmp_path / "t" / "hybrid_annotations_hg19.tsv").unlink()
    assert run_main(tmp_path / "t", tmp_path / "c", "hybrid", None, extra=["--offline"]) == 0  # no client at all
    assert len(server.calls) == calls
    assert (tmp_path / "t" / "hybrid_annotations_hg19.tsv").read_bytes() == online


def test_offline_cache_miss_lists_ids_and_creates_nothing(tmp_path, capsys):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(25))
    code = run_main(tmp_path / "t", tmp_path / "c", "hybrid", None, extra=["--offline"])
    err = capsys.readouterr().err
    assert code == 1
    assert "--offline: 25 queried ID(s) are not in the cache" in err and "chr1:g.1000A>C" in err
    assert "+5 more" in err
    assert not (tmp_path / "c").exists()
    assert not (tmp_path / "t" / "hybrid_annotations_hg19.tsv").exists()


def test_offline_partial_cache_reports_only_missing_ids(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(2))
    A.annotate("hybrid", tmp_path / "t", tmp_path / "c", post=FakeServer(variants_of(tmp_path / "t", "hybrid")).post)
    write_parsed(tmp_path / "t", "hybrid", snv_rows(3))
    with pytest.raises(A.AnnotatorError) as info:
        A.annotate("hybrid", tmp_path / "t", tmp_path / "c", offline=True)
    assert "1 queried ID(s)" in str(info.value) and "chr1:g.1002A>C" in str(info.value)


def test_cache_schema_version_mismatch_and_garbage_file(tmp_path):
    cache_dir = tmp_path / "c"
    A.Cache.open(cache_dir / A.CACHE_FILENAME).close()
    conn = sqlite3.connect(cache_dir / A.CACHE_FILENAME)
    conn.execute("UPDATE cache_meta SET value = '999' WHERE key = 'schema_version'")
    conn.commit()
    conn.close()
    with pytest.raises(A.AnnotatorError, match="schema_version '999'"):
        A.Cache.open(cache_dir / A.CACHE_FILENAME)
    with pytest.raises(A.AnnotatorError, match="schema_version '999'"):
        A.Cache.open(cache_dir / A.CACHE_FILENAME, readonly=True)
    bad = tmp_path / "bad.sqlite"
    bad.write_bytes(b"this is not sqlite" * 100)
    with pytest.raises(A.AnnotatorError, match="not a MyVariant cache"):
        A.Cache.open(bad, readonly=True)


def test_readonly_cache_cannot_be_written(tmp_path):
    A.Cache.open(tmp_path / A.CACHE_FILENAME).close()
    with A.Cache.open(tmp_path / A.CACHE_FILENAME, readonly=True) as cache:
        with pytest.raises(A.AnnotatorError, match="read-only"):
            cache.put_many({L858R: (True, None)}, A.FIELDS_PARAM, "t")
    with A.Cache.open(tmp_path / "missing.sqlite", readonly=True) as empty:
        assert empty.get_many([L858R]) == {}
        with pytest.raises(A.AnnotatorError, match="read-only"):
            empty.put_many({}, A.FIELDS_PARAM, "t")


# --------------------------------------------------------------------------- #
# Extraction
# --------------------------------------------------------------------------- #
L858R_VARIANT = A.QueryVariant(L858R, 55259515, "T", "G", "SNP")


def hit_with(**extra):
    hit = {"query": L858R, "_id": L858R, "vcf": {"position": "55259515", "ref": "T", "alt": "G"}}
    hit.update(extra)
    return hit


def test_full_extraction_from_a_rich_hit():
    row = A.annotation_row(L858R_VARIANT, hit_with(**L858R_ANNOTATIONS))
    assert row["hgvs_g_hg19"] == L858R and row["query_assembly"] == "hg19"
    assert (row["mv_found"], row["mv_id"], row["build_check"]) == ("True", L858R, "OK")
    assert row["dbsnp_rsid"] == "rs121434568"
    assert row["clinvar_variation_id"] == "16609"
    assert row["clinvar_clinsig"] == "Likely pathogenic;Pathogenic"
    assert row["clinvar_review_status"] == "criteria provided, single submitter;no assertion criteria provided"
    assert row["cosmic_id"] == "COSM6224"
    assert row["cadd_phred"] == "25.1"
    assert row["gnomad_af"] == "4e-06"  # exome preferred over genome
    assert row["sift_pred"] == "D" and row["polyphen2_pred"] == "D;P"
    assert row["civic_evidence_n"] == "2"
    items = json.loads(row["civic_evidence_json"])
    assert items == [
        {"clinical_significance": "Sensitivity/Response", "disease": "Lung Non-small Cell Carcinoma",
         "drug": "Erlotinib;Gefitinib", "evidence_direction": "Supports", "evidence_level": "A"},
        {"clinical_significance": "Sensitivity/Response", "disease": "Lung Non-small Cell Carcinoma",
         "drug": "Osimertinib", "evidence_direction": "Supports", "evidence_level": "B"},
    ]
    assert row["civic_evidence_json"].startswith('[{"clinical_significance":')  # compact, sorted keys


def test_civic_json_is_independent_of_input_order():
    items = L858R_ANNOTATIONS["civic"]["evidence_items"]
    a = A.annotation_row(L858R_VARIANT, hit_with(civic={"evidence_items": items}))
    b = A.annotation_row(L858R_VARIANT, hit_with(civic={"evidence_items": list(reversed(items))}))
    assert a["civic_evidence_json"] == b["civic_evidence_json"]


def test_extraction_with_sparse_hit_yields_na_and_zero_civic():
    row = A.annotation_row(L858R_VARIANT, hit_with())
    assert row["build_check"] == "OK" and row["civic_evidence_n"] == "0" and row["civic_evidence_json"] == "[]"
    for column in A.ANNOTATION_VALUE_COLUMNS:
        assert row[column] == "NA", column


def test_extraction_tolerates_alternate_shapes():
    hit = hit_with(
        dbsnp={"rsid": ["rs2", "rs1"]},
        clinvar={"variation_id": 5, "rcv": {"clinical_significance": "Benign", "review_status": "reviewed by expert panel"}},
        civic=[
            {"evidence_items": [{"drugs": "Cetuximab", "disease": "Colorectal Cancer", "evidence_level": "B",
                                 "evidence_direction": "Does Not Support", "clinical_significance": "Resistance"}]},
            {"evidence_items": {"drug": [{"name": "X"}, "Y"], "disease": {"name": None}, "evidence_level": 3}},
        ],
        cosmic={"cosmic_id": ["COSM2", "COSM1"]},
        cadd={"phred": [10.0, 30.5]},
        gnomad_exome={"af": 0.002},
        dbnsfp={"sift": {"pred": "T"}, "polyphen2": {"hvar": {"pred": ["P", "P"]}}},
    )
    row = A.annotation_row(L858R_VARIANT, hit)
    assert row["dbsnp_rsid"] == "rs1;rs2" and row["clinvar_variation_id"] == "5"
    assert row["clinvar_clinsig"] == "Benign" and row["clinvar_review_status"] == "reviewed by expert panel"
    assert row["cosmic_id"] == "COSM1;COSM2" and row["cadd_phred"] == "30.5"
    assert row["gnomad_af"] == "0.002"
    assert row["sift_pred"] == "T" and row["polyphen2_pred"] == "P"
    assert row["civic_evidence_n"] == "2"
    items = json.loads(row["civic_evidence_json"])
    assert {"clinical_significance": "Resistance", "disease": "Colorectal Cancer", "drug": "Cetuximab",
            "evidence_direction": "Does Not Support", "evidence_level": "B"} in items
    assert {"clinical_significance": None, "disease": None, "drug": "X;Y", "evidence_direction": None,
            "evidence_level": "3"} in items


def test_gnomad_falls_back_to_genome_and_clinvar_flat_fields():
    hit = hit_with(gnomad_genome={"af": {"af": 0.01}}, clinvar={"variant_id": 7, "clinical_significance": "Pathogenic",
                                                                  "review_status": "single"})
    row = A.annotation_row(L858R_VARIANT, hit)
    assert row["gnomad_af"] == "0.01" and row["clinvar_clinsig"] == "Pathogenic" and row["clinvar_review_status"] == "single"


@pytest.mark.parametrize("value", [None, "", "NaN", "none", float("nan"), {"x": 1}, True])
def test_junk_values_are_treated_as_missing(value):
    row = A.annotation_row(L858R_VARIANT, hit_with(dbsnp={"rsid": value}, cadd={"phred": value},
                                                   cosmic={"cosmic_id": value}))
    assert (row["dbsnp_rsid"], row["cadd_phred"], row["cosmic_id"]) == ("NA", "NA", "NA")


def test_not_found_row():
    row = A.annotation_row(L858R_VARIANT, None)
    assert (row["mv_found"], row["mv_id"], row["build_check"]) == ("False", "NA", "NOT_FOUND")
    assert row["civic_evidence_n"] == "0" and row["civic_evidence_json"] == "[]"
    assert all(row[c] == "NA" for c in A.ANNOTATION_VALUE_COLUMNS)


# --------------------------------------------------------------------------- #
# CIViC: MyVariant.info v2 layout (civic.molecularProfiles[].evidenceItems[])
# --------------------------------------------------------------------------- #
V2_CIVIC = {
    "molecularProfiles": [
        {
            "name": "EGFR L858R",
            "evidenceItems": [
                {"id": 1, "evidenceLevel": "A", "evidenceDirection": "SUPPORTS", "significance": "SENSITIVITYRESPONSE",
                 "therapies": [{"name": "Gefitinib"}, {"name": "Erlotinib"}],
                 "disease": {"name": "Lung Non-small Cell Carcinoma"}},
                {"id": 2, "evidenceLevel": "B", "evidenceDirection": "SUPPORTS", "clinicalSignificance": "SENSITIVITYRESPONSE",
                 "drugs": [{"name": "Osimertinib"}], "disease": {"name": "Lung Non-small Cell Carcinoma"}},
            ],
        },
        {
            "name": "EGFR L858R AND EGFR T790M",
            "evidenceItems": [
                {"id": 2, "evidenceLevel": "B", "evidenceDirection": "SUPPORTS", "clinicalSignificance": "SENSITIVITYRESPONSE",
                 "drugs": [{"name": "Osimertinib"}], "disease": {"name": "Lung Non-small Cell Carcinoma"}},
                {"id": 3, "evidenceLevel": "C", "evidenceDirection": "DOES_NOT_SUPPORT", "significance": "RESISTANCE",
                 "therapies": [{"name": "Gefitinib"}], "disease": "Lung Cancer"},
            ],
        },
    ]
}


def test_civic_v2_molecular_profiles_layout():
    row = A.annotation_row(L858R_VARIANT, hit_with(civic=V2_CIVIC))
    assert row["civic_evidence_n"] == "3"  # id 2 appears under two profiles and is counted once
    assert json.loads(row["civic_evidence_json"]) == [
        {"clinical_significance": "RESISTANCE", "disease": "Lung Cancer", "drug": "Gefitinib",
         "evidence_direction": "DOES_NOT_SUPPORT", "evidence_level": "C"},
        {"clinical_significance": "SENSITIVITYRESPONSE", "disease": "Lung Non-small Cell Carcinoma",
         "drug": "Erlotinib;Gefitinib", "evidence_direction": "SUPPORTS", "evidence_level": "A"},
        {"clinical_significance": "SENSITIVITYRESPONSE", "disease": "Lung Non-small Cell Carcinoma",
         "drug": "Osimertinib", "evidence_direction": "SUPPORTS", "evidence_level": "B"},
    ]
    assert row["civic_evidence_json"].startswith('[{"clinical_significance":"RESISTANCE"')  # compact, sorted keys


def test_civic_v2_profile_order_does_not_change_output():
    reversed_civic = {"molecularProfiles": [
        {"evidenceItems": list(reversed(p["evidenceItems"]))} for p in reversed(V2_CIVIC["molecularProfiles"])]}
    a = A.annotation_row(L858R_VARIANT, hit_with(civic=V2_CIVIC))
    b = A.annotation_row(L858R_VARIANT, hit_with(civic=reversed_civic))
    assert (a["civic_evidence_n"], a["civic_evidence_json"]) == (b["civic_evidence_n"], b["civic_evidence_json"])


def test_civic_old_and_new_layouts_together_and_graphql_wrappers():
    civic = {
        "evidence_items": [{"id": 10, "evidence_level": "A", "evidence_direction": "Supports",
                            "clinical_significance": "Sensitivity/Response", "drugs": [{"name": "X"}],
                            "disease": {"name": "D"}}],
        "molecularProfiles": {"nodes": [{"evidenceItems": {"nodes": [
            {"id": 11, "evidenceLevel": "B", "therapies": [{"name": "Y"}], "disease": {"name": "E"}}]}}]},
    }
    row = A.annotation_row(L858R_VARIANT, hit_with(civic=civic))
    assert row["civic_evidence_n"] == "2"
    assert {i["drug"] for i in json.loads(row["civic_evidence_json"])} == {"X", "Y"}
    edges = {"molecularProfiles": [{"evidenceItems": {"edges": [{"node": {"id": 5, "evidenceLevel": "A"}}]}}]}
    row = A.annotation_row(L858R_VARIANT, hit_with(civic=edges))
    assert row["civic_evidence_n"] == "1"
    assert json.loads(row["civic_evidence_json"]) == [
        {"clinical_significance": None, "disease": None, "drug": None, "evidence_direction": None,
         "evidence_level": "A"}]


def test_civic_items_without_ids_are_not_deduplicated_and_empty_profiles_are_harmless():
    item = {"evidence_level": "A", "drugs": [{"name": "X"}]}
    row = A.annotation_row(L858R_VARIANT, hit_with(civic={"evidence_items": [item, dict(item)]}))
    assert row["civic_evidence_n"] == "2"
    for civic in ({"molecularProfiles": []}, {"molecularProfiles": [{"name": "p"}]}, {"molecularProfiles": None}, {}):
        row = A.annotation_row(L858R_VARIANT, hit_with(civic=civic))
        assert (row["civic_evidence_n"], row["civic_evidence_json"]) == ("0", "[]")


def test_offline_rerun_repopulates_civic_from_cached_v2_responses(tmp_path):
    write_parsed(tmp_path / "t", "toy", [parsed_row()])
    variants = variants_of(tmp_path / "t", "toy")
    server = FakeServer(variants, annotations={L858R: {"civic": V2_CIVIC}})
    with A.Cache.open(tmp_path / "c" / A.CACHE_FILENAME) as cache:
        A.fetch_into_cache(cache, [L858R], server.post)  # raw v2 response lands in the cache
    calls = len(server.calls)
    assert A.main(["--cohort", "toy", "--tables-dir", str(tmp_path / "t"), "--cache-dir", str(tmp_path / "c"),
                   "--offline", "--no-decisions"]) == 0
    assert len(server.calls) == calls  # cache only, no client
    _cols, rows = read_tsv(tmp_path / "t" / "toy_annotations_hg19.tsv")
    assert rows[0]["civic_evidence_n"] == "3" and "Osimertinib" in rows[0]["civic_evidence_json"]


def test_field_schema_decision_mentions_both_civic_layouts(tmp_path):
    write_parsed(tmp_path / "t", "toy", [parsed_row()])
    result = A.annotate("toy", tmp_path / "t", tmp_path / "c", post=FakeServer(variants_of(tmp_path / "t", "toy")).post)
    text = dict(result.decisions)["02-toy-field-schema"]
    assert "civic.evidence_items[]" in text and "civic.molecularProfiles[].evidenceItems[]" in text


# --------------------------------------------------------------------------- #
# Build check
# --------------------------------------------------------------------------- #
DEL = A.QueryVariant(EX19, 55242465, "GGAATTAAGAGAAGC", "-", "DEL")
INS = A.QueryVariant("chr7:g.100_101insAC", 100, "-", "AC", "INS")
DNP = A.QueryVariant("chr1:g.100_101delinsTG", 100, "AC", "TG", "DNP")


@pytest.mark.parametrize(
    "variant, hit, expected",
    [
        (L858R_VARIANT, None, "NOT_FOUND"),
        (L858R_VARIANT, hit_with(), "OK"),
        (L858R_VARIANT, hit_with(vcf={"position": "55259515", "ref": "A", "alt": "G"}), "REF_MISMATCH"),
        (L858R_VARIANT, hit_with(vcf={"position": "55259515", "ref": "T", "alt": "C"}), "REF_MISMATCH"),
        (L858R_VARIANT, hit_with(vcf={"position": "55259516", "ref": "T", "alt": "G"}), "REF_MISMATCH"),
        (L858R_VARIANT, {"_id": "chr7:g.1A>T"}, "ID_MISMATCH"),  # no vcf, id differs
        (L858R_VARIANT, {"_id": L858R}, "OK"),  # no vcf, id equal
        (L858R_VARIANT, {"_id": "chr7:g.1A>T", "vcf": {"position": "55259515", "ref": "T", "alt": "G"}}, "OK"),
        (L858R_VARIANT, {"_id": L858R, "vcf": {"position": "55259515", "ref": "A", "alt": "G"}}, "REF_MISMATCH"),
        (L858R_VARIANT, {"_id": L858R, "vcf": "garbage"}, "OK"),
        (DEL, {"_id": EX19, "vcf": {"position": "55242464", "ref": "AGGAATTAAGAGAAGC", "alt": "A"}}, "OK"),
        (DEL, {"_id": EX19, "vcf": {"position": "55242464", "ref": "AGGAATTAAGAGAAGT", "alt": "A"}}, "REF_MISMATCH"),
        (DEL, {"_id": EX19, "vcf": {"position": "55242465", "ref": "AGGAATTAAGAGAAGC", "alt": "A"}}, "REF_MISMATCH"),
        (INS, {"_id": INS.hgvs, "vcf": {"position": "100", "ref": "G", "alt": "GAC"}}, "OK"),
        (INS, {"_id": INS.hgvs, "vcf": {"position": "100", "ref": "G", "alt": "GTT"}}, "REF_MISMATCH"),
        (DNP, {"_id": DNP.hgvs, "vcf": {"position": "101", "ref": "C", "alt": "G"}}, "OK"),  # unchecked: _id decides
        (DNP, {"_id": "other", "vcf": {"position": "101", "ref": "C", "alt": "G"}}, "ID_MISMATCH"),
    ],
)
def test_build_check(variant, hit, expected):
    assert A.build_check(variant, hit) == expected


def test_toy_vcf_representation_matches_generator_expectations(toy_tables):
    # The VCF shape assumed here is the one 00_make_toy_data.py verified live.
    variants = variants_of(toy_tables, "toy")
    server = FakeServer(variants)
    result = A.annotate("toy", toy_tables, toy_tables.parent / "cache_vcf", post=server.post)
    assert {r["build_check"] for r in result.rows} == {"OK"}


# --------------------------------------------------------------------------- #
# Genome-build guard
# --------------------------------------------------------------------------- #
def wrong_ref_overrides(variants, ids):
    return {i: {"vcf": {"position": str(variants[i].start), "ref": "G", "alt": "T"}} for i in ids}


def test_guard_boundary_exactly_one_percent_passes_and_two_trips(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(100))
    variants = variants_of(tmp_path / "t", "hybrid")
    ids = sorted(variants)
    one = FakeServer(variants, overrides=wrong_ref_overrides(variants, ids[:1]))
    result = A.annotate("hybrid", tmp_path / "t", tmp_path / "c1", post=one.post)
    bad = [r for r in result.rows if r["build_check"] == "REF_MISMATCH"]
    assert len(bad) == 1
    assert all(bad[0][c] == "NA" for c in A.ANNOTATION_VALUE_COLUMNS) and bad[0]["mv_id"] != "NA"
    assert "set to NA for those variants" in dict(result.decisions)["02-hybrid-build-guard"]

    two = FakeServer(variants, overrides=wrong_ref_overrides(variants, ids[:2]))
    with pytest.raises(A.GenomeBuildError, match=r"likely wrong genome build: 2 of 100 queried variants \(2\.0%\)"):
        A.annotate("hybrid", tmp_path / "t", tmp_path / "c2", post=two.post)


def test_guard_counts_id_mismatches_and_ignores_not_found(tmp_path):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(10))
    variants = variants_of(tmp_path / "t", "hybrid")
    ids = sorted(variants)
    everything_missing = FakeServer(variants, notfound=ids)
    result = A.annotate("hybrid", tmp_path / "t", tmp_path / "c1", post=everything_missing.post)
    assert {r["build_check"] for r in result.rows} == {"NOT_FOUND"}  # not a build problem

    no_vcf = FakeServer(variants, overrides={ids[0]: {"vcf": None, "_id": "chr1:g.999A>C"}})
    # vcf=None means nothing to compare, and the changed _id then marks an ID mismatch
    with pytest.raises(A.GenomeBuildError, match="1 of 10"):
        A.annotate("hybrid", tmp_path / "t", tmp_path / "c2", post=no_vcf.post)


def test_guard_cli_exit_code_writes_no_table_but_keeps_cache(tmp_path, capsys):
    write_parsed(tmp_path / "t", "hybrid", snv_rows(10))
    variants = variants_of(tmp_path / "t", "hybrid")
    server = FakeServer(variants, overrides=wrong_ref_overrides(variants, sorted(variants)[:5]))
    decisions = tmp_path / "DECISIONS.md"
    code = run_main(tmp_path / "t", tmp_path / "c", "hybrid", server, decisions=decisions)
    assert code == 3 and "likely wrong genome build" in capsys.readouterr().err
    assert not (tmp_path / "t" / "hybrid_annotations_hg19.tsv").exists() and not decisions.exists()
    conn = sqlite3.connect(tmp_path / "c" / A.CACHE_FILENAME)
    assert conn.execute("SELECT COUNT(*) FROM myvariant_cache").fetchone()[0] == 10  # fetched data is kept


def test_check_build_guard_unit():
    rows = [{"build_check": "OK"}] * 99 + [{"build_check": "ID_MISMATCH"}]
    assert A.check_build_guard(rows) == 1
    assert A.check_build_guard([]) == 0
    with pytest.raises(A.GenomeBuildError):
        A.check_build_guard([{"build_check": "REF_MISMATCH", "hgvs_g_hg19": "a"}] * 2 + [{"build_check": "OK"}] * 98)


# --------------------------------------------------------------------------- #
# End to end on the toy cohort
# --------------------------------------------------------------------------- #
def test_toy_end_to_end_output(toy_tables, tmp_path):
    variants = variants_of(toy_tables, "toy")
    server = FakeServer(variants, annotations={L858R: L858R_ANNOTATIONS}, notfound=["chr19:g.1207020C>T"])
    tables = tmp_path / "tables"
    tables.mkdir()
    (tables / "toy_variants_parsed.tsv").write_bytes((toy_tables / "toy_variants_parsed.tsv").read_bytes())
    decisions = tmp_path / "DECISIONS.md"
    assert run_main(tables, tmp_path / "cache", "toy", server, decisions=decisions) == 0

    raw = (tables / "toy_annotations_hg19.tsv").read_bytes()
    assert b"\r" not in raw and raw.endswith(b"\n") and not raw.endswith(b"\n\n")
    cols, rows = read_tsv(tables / "toy_annotations_hg19.tsv")
    assert cols == A.ANNOTATION_COLUMNS and len(cols) == 16
    assert len(rows) == 10 and server.n_ids == 10 and len(server.calls) == 1
    assert [r["hgvs_g_hg19"] for r in rows] == sorted(r["hgvs_g_hg19"] for r in rows)
    by_id = {r["hgvs_g_hg19"]: r for r in rows}
    assert by_id["chr19:g.1207020C>T"]["build_check"] == "NOT_FOUND" and by_id["chr19:g.1207020C>T"]["mv_found"] == "False"
    assert by_id[L858R]["clinvar_clinsig"] == "Likely pathogenic;Pathogenic" and by_id[L858R]["civic_evidence_n"] == "2"
    assert by_id[G12C]["build_check"] == "OK" and by_id[G12C]["dbsnp_rsid"] == "NA"
    assert all(v != "" for r in rows for v in r.values())

    text = decisions.read_text(encoding="utf-8")
    assert "[02-toy-field-schema]" in text and A.FIELDS_PARAM in text and "api_base" not in text
    summary = next(l for l in text.splitlines() if "[02-toy-annotation-summary]" in l)
    assert "24 nonsynonymous somatic SNV/indel row(s) -> 10 unique hgvs_g_hg19" in summary
    assert "found=9, not_found=1" in summary and "build_check: NOT_FOUND=1, OK=9" in summary
    assert "civic=1 (2 evidence items)" in summary and "clinvar=1" in summary and "cosmic_id=1" in summary
    assert ("observed top-level keys across 9 hit(s): cadd=1, civic=1, clinvar=1, cosmic=1, dbnsfp=1, "
            "dbsnp=1, gnomad_exome=1, gnomad_genome=1") in summary
    assert "[02-toy-build-guard]" in text and "0 REF/ID mismatch(es) among 10" in text

    # idempotent audit trail
    before = text
    assert run_main(tables, tmp_path / "cache", "toy", server, decisions=decisions) == 0
    assert decisions.read_text(encoding="utf-8") == before


def test_decisions_are_appended_not_clobbered(toy_tables, tmp_path):
    tables = tmp_path / "tables"
    tables.mkdir()
    (tables / "toy_variants_parsed.tsv").write_bytes((toy_tables / "toy_variants_parsed.tsv").read_bytes())
    decisions = tmp_path / "DECISIONS.md"
    decisions.write_text("# DECISIONS.md\n\n- [01-toy-genome-build] (01_parse_cbioportal.py) kept", encoding="utf-8")
    server = FakeServer(variants_of(tables, "toy"))
    assert run_main(tables, tmp_path / "cache", "toy", server, decisions=decisions) == 0
    text = decisions.read_text(encoding="utf-8")
    assert "kept\n- [02-toy-field-schema]" in text


def test_empty_selection_writes_header_only_and_never_calls_api(tmp_path):
    write_parsed(tmp_path / "t", "toy", [parsed_row(is_nonsynonymous="False"),
                                         parsed_row(record_type="GERMLINE_PGX", hgvs_g_hg19="NA")])

    def explode(*args, **kwargs):
        raise AssertionError("API must not be called for an empty query set")

    decisions = tmp_path / "D.md"
    assert A.main(["--cohort", "toy", "--tables-dir", str(tmp_path / "t"), "--cache-dir", str(tmp_path / "c"),
                   "--decisions", str(decisions)], post=explode) == 0
    cols, rows = read_tsv(tmp_path / "t" / "toy_annotations_hg19.tsv")
    assert cols == A.ANNOTATION_COLUMNS and rows == []
    assert "no nonsynonymous somatic SNV/indel variants" in decisions.read_text(encoding="utf-8")


def test_offline_with_empty_selection_succeeds(tmp_path):
    write_parsed(tmp_path / "t", "toy", [parsed_row(is_nonsynonymous="False")])
    assert A.main(["--cohort", "toy", "--tables-dir", str(tmp_path / "t"), "--cache-dir", str(tmp_path / "c"),
                   "--offline", "--no-decisions"]) == 0


# --------------------------------------------------------------------------- #
# Probe
# --------------------------------------------------------------------------- #
def test_flatten_paths():
    hit = {"_id": "x", "vcf": {"ref": "A"}, "civic": {"evidence_items": [{"drugs": [{"name": "a"}], "disease": {"name": "d"}}]},
           "clinvar": {"rcv": [{"clinical_significance": "P"}], "variant_id": 1}, "cadd": {"phred": 1.0}}
    assert A.flatten_paths(hit) == ["_id", "cadd.phred", "civic.evidence_items.disease", "civic.evidence_items.drugs",
                                    "clinvar.rcv.clinical_significance", "clinvar.variant_id", "vcf.ref"]
    assert A.flatten_paths({"a": {"b": {"c": {"d": 1}}}}, max_depth=2) == ["a.b"]
    assert A.flatten_paths(None) == []


def test_probe_logs_paths_and_uses_cache(tmp_path, capsys):
    write_parsed(tmp_path / "t", "toy", [parsed_row()])
    variants = {v.hgvs: v for _l, v in A.PROBE_VARIANTS}
    server = FakeServer(variants, annotations={L858R: L858R_ANNOTATIONS})
    variants.update(variants_of(tmp_path / "t", "toy"))
    decisions = tmp_path / "DECISIONS.md"
    code = A.main(["--cohort", "toy", "--tables-dir", str(tmp_path / "t"), "--cache-dir", str(tmp_path / "c"),
                   "--decisions", str(decisions), "--probe"], post=server.post)
    out = capsys.readouterr().out
    assert code == 0
    assert "probe EGFR L858R chr7:g.55259515T>G: found=True build_check=OK" in out
    assert "probe KRAS G12C chr12:g.25398285C>A: found=True" in out
    text = decisions.read_text(encoding="utf-8")
    probe = next(l for l in text.splitlines() if "[02-probe]" in l)
    assert "clinvar.rcv.clinical_significance" in probe and "civic.evidence_items.drugs" in probe
    assert "populated=dbsnp_rsid,clinvar_variation_id" in probe
    assert server.n_ids == 2  # probe IDs; L858R is shared with the annotation run and served from cache
    assert "[02-toy-annotation-summary]" in text


def test_probe_not_allowed_offline():
    with pytest.raises(SystemExit):
        A.main(["--cohort", "toy", "--offline", "--probe"])


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def test_cli_requires_valid_cohort():
    with pytest.raises(SystemExit):
        A.main([])
    with pytest.raises(SystemExit):
        A.main(["--cohort", "bogus"])


def test_cli_missing_parsed_table_returns_1(tmp_path, capsys):
    assert A.main(["--cohort", "toy", "--tables-dir", str(tmp_path), "--cache-dir", str(tmp_path / "c"),
                   "--no-decisions"]) == 1
    assert "toy_variants_parsed.tsv: not found" in capsys.readouterr().err


def test_cli_api_failure_returns_1_without_output(tmp_path, capsys):
    write_parsed(tmp_path / "t", "toy", [parsed_row()])

    def failing(ids, fields, assembly, api_base):
        raise A.AnnotatorError("MyVariant.info request failed after 4 attempts: boom")

    assert A.main(["--cohort", "toy", "--tables-dir", str(tmp_path / "t"), "--cache-dir", str(tmp_path / "c"),
                   "--no-decisions"], post=failing) == 1
    assert "boom" in capsys.readouterr().err
    assert not (tmp_path / "t" / "toy_annotations_hg19.tsv").exists()


def test_cli_defaults_are_project_relative():
    assert A.PROJECT_ROOT == ROOT
    parser_defaults = {"tables": "results/tables", "cache": "data/cache"}
    assert (A._resolve(parser_defaults["tables"]), A._resolve(parser_defaults["cache"])) == (
        ROOT / "results" / "tables", ROOT / "data" / "cache")
    assert A.CACHE_FILENAME == "myvariant_hg19.sqlite"


def test_source_has_no_hardcoded_absolute_paths_or_keys():
    source = (SCRIPTS / "02_annotate_myvariant.py").read_text(encoding="utf-8")
    for needle in ("/home/", "/Users/", "C:\\", "api_key", "API_KEY", "Authorization"):
        assert needle not in source, needle
