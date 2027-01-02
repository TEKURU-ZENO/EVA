"""The ingestion layer, exercised without touching the network.

The rest of the data tests read committed files, which is right -- a test
suite that fetched from GTEx on every run would be slow, flaky and rude --
but it leaves the clients themselves unexercised, and one of their
behaviours is the most important in WP-11: **GTEx answers a GENCODE version
its release does not carry with zero rows and an HTTP 200**, and a client
that returned that as "no expression" would corrupt everything downstream.
That refusal is tested here, with the payload injected rather than fetched.
"""

from __future__ import annotations

import json
from typing import Any

import pytest

from backend.data.ingestion import client, gtex, uniprot
from backend.data.preprocessing.records import expression_records, protein_record
from backend.data.provenance.manifest import source

# -- the payload shapes, taken from the committed data so they stay real ---

UNIPROT_PAYLOAD: dict[str, Any] = {
    "primaryAccession": "P01308",
    "uniProtkbId": "INS_HUMAN",
    "genes": [{"geneName": {"value": "INS"}}],
    "proteinDescription": {"recommendedName": {"fullName": {"value": "Insulin"}}},
    "sequence": {"length": 110, "molWeight": 11981},
    "uniProtKBCrossReferences": [
        {
            "database": "Ensembl",
            "id": "ENST00000250971.7",
            "properties": [
                {"key": "ProteinId", "value": "ENSP00000250971.3"},
                {"key": "GeneId", "value": "ENSG00000254647.7"},
            ],
        },
        {
            "database": "Ensembl",
            "id": "ENST00000381330.5",
            "properties": [{"key": "GeneId", "value": "ENSG00000254647.7"}],
        },
        {"database": "PDB", "id": "1A7F", "properties": []},
    ],
}


# -- preprocessing: pure, so tested directly -------------------------------


def test_a_protein_record_flattens_the_cross_reference_properties() -> None:
    found = protein_record("INS", UNIPROT_PAYLOAD)
    assert found["accession"] == "P01308"
    assert found["entry_name"] == "INS_HUMAN"
    assert found["protein_name"] == "Insulin"
    assert found["length"] == 110
    # One gene, named twice across two transcripts, and the PDB reference
    # ignored: the Ensembl gene lives in a property list, not in the `id`.
    assert found["ensembl_genes"] == ["ENSG00000254647.7"]


def test_a_protein_record_keeps_two_genes_when_there_are_two() -> None:
    payload = json.loads(json.dumps(UNIPROT_PAYLOAD))
    payload["uniProtKBCrossReferences"].append(
        {
            "database": "Ensembl",
            "id": "ENST00000999999.1",
            "properties": [{"key": "GeneId", "value": "ENSG00000288174.1"}],
        }
    )
    assert protein_record("INS", payload)["ensembl_genes"] == [
        "ENSG00000254647.7",
        "ENSG00000288174.1",
    ]


def test_expression_records_sort_by_tissue_so_the_digest_is_stable() -> None:
    rows = [
        {"tissueSiteDetailId": "Pancreas", "median": 2898.83, "unit": "TPM"},
        {"tissueSiteDetailId": "Adrenal_Gland", "median": 0.554988, "unit": "TPM"},
    ]
    found = expression_records("INS", "ENSG00000254647.7", rows)
    assert [record["tissue"] for record in found] == ["Adrenal_Gland", "Pancreas"]
    assert found[1]["median"] == 2898.83
    assert all(record["gencode_id"] == "ENSG00000254647.7" for record in found)


def test_a_missing_unit_defaults_rather_than_raising() -> None:
    rows = [{"tissueSiteDetailId": "Pancreas", "median": 1.0}]
    assert expression_records("INS", "X", rows)[0]["unit"] == "TPM"


# -- the clients, with the payload injected --------------------------------


def test_uniprot_matches_the_primary_gene_name_exactly(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # `gene_exact` still returns entries that merely list the symbol among
    # several names; the client must pick the one whose gene name IS the
    # symbol, not the first hit.
    other = json.loads(json.dumps(UNIPROT_PAYLOAD))
    other["primaryAccession"] = "P99999"
    other["genes"] = [{"geneName": {"value": "INSR"}}]
    monkeypatch.setattr(
        uniprot, "fetch_json", lambda *a, **k: {"results": [other, UNIPROT_PAYLOAD]}
    )
    assert uniprot.fetch_protein("INS")["primaryAccession"] == "P01308"


def test_uniprot_refuses_when_no_reviewed_entry_matches(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(uniprot, "fetch_json", lambda *a, **k: {"results": []})
    with pytest.raises(LookupError, match="no reviewed human entry"):
        uniprot.fetch_protein("NOTAGENE")


def test_gtex_resolves_the_symbol_it_was_asked_for(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        gtex,
        "fetch_json",
        lambda *a, **k: {
            "data": [
                {"geneSymbol": "INS-IGF2", "gencodeId": "ENSG00000129965.1"},
                {"geneSymbol": "INS", "gencodeId": "ENSG00000254647.7"},
            ]
        },
    )
    assert gtex.resolve_gencode_id("INS") == "ENSG00000254647.7"


def test_gtex_refuses_a_symbol_the_release_does_not_carry(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(gtex, "fetch_json", lambda *a, **k: {"data": []})
    with pytest.raises(LookupError, match="no gene named"):
        gtex.resolve_gencode_id("NOTAGENE")


def test_zero_rows_is_refused_rather_than_reported_as_silence(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # THE test of this module. GTEx answers a GENCODE version its release
    # does not carry with an empty result and an HTTP 200 -- not an error.
    # A client that passed that through would report a gene expressed at
    # 2898 TPM in pancreas as expressed nowhere at all.
    monkeypatch.setattr(gtex, "fetch_json", lambda *a, **k: {"data": []})
    with pytest.raises(LookupError, match="version mismatch"):
        gtex.fetch_median_expression("ENSG00000254647.6")


def test_rows_are_returned_when_the_version_matches(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        gtex,
        "fetch_json",
        lambda *a, **k: {
            "data": [
                {"tissueSiteDetailId": "Pancreas", "median": 2898.83, "unit": "TPM"}
            ]
        },
    )
    rows = gtex.fetch_median_expression("ENSG00000254647.7")
    assert rows[0]["median"] == 2898.83


def test_the_pinned_release_is_the_one_the_client_asks_for() -> None:
    # The manifest and the client must not drift apart: the committed data
    # was fetched from gtex_v10 and the client must still request it, or a
    # refetch would silently compare two different releases.
    assert source("gtex_median_expression").dataset == gtex.DATASET


# -- the transport ---------------------------------------------------------


def test_a_non_https_endpoint_is_refused() -> None:
    with pytest.raises(ValueError, match="non-https"):
        client.fetch_json("http://gtexportal.org/api/v2/x", {})


def test_the_user_agent_names_the_client_and_nothing_about_the_user() -> None:
    # A contact address in a header would publish a personal detail to an
    # external service on every single request.
    assert client.USER_AGENT == "EVA-research-client/1.0"
    assert "@" not in client.USER_AGENT


def test_a_failed_request_is_retried_and_then_raises(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls: list[int] = []

    def always_fail(*args: Any, **kwargs: Any) -> Any:
        calls.append(1)
        raise TimeoutError("no answer")

    monkeypatch.setattr(client.urllib.request, "urlopen", always_fail)
    monkeypatch.setattr(client.time, "sleep", lambda _: None)
    with pytest.raises(RuntimeError, match="failed after 3 attempts"):
        client.fetch_json("https://example.org/x", {"a": "b"}, attempts=3)
    assert len(calls) == 3


def test_a_request_that_succeeds_after_a_failure_returns(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    class Response:
        def __enter__(self) -> Response:
            return self

        def __exit__(self, *exc: object) -> None:
            return None

        def read(self) -> bytes:
            return b'{"ok": true}'

    attempts: list[int] = []

    def flaky(*args: Any, **kwargs: Any) -> Response:
        attempts.append(1)
        if len(attempts) == 1:
            raise TimeoutError("first one times out")
        return Response()

    monkeypatch.setattr(client.urllib.request, "urlopen", flaky)
    monkeypatch.setattr(client.time, "sleep", lambda _: None)
    assert client.fetch_json("https://example.org/x", {}) == {"ok": True}
    assert len(attempts) == 2


def test_a_repeated_query_parameter_is_sent_once_per_value(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # GTEx batches by repeating a parameter: geneId=A&geneId=B. Without
    # that, every gene costs its own request, and a 231-gene matrix costs
    # 231 of them.
    seen: list[str] = []

    class Response:
        def __enter__(self) -> Response:
            return self

        def __exit__(self, *exc: object) -> None:
            return None

        def read(self) -> bytes:
            return b"{}"

    def capture(request: Any, *args: Any, **kwargs: Any) -> Response:
        seen.append(request.full_url)
        return Response()

    monkeypatch.setattr(client.urllib.request, "urlopen", capture)
    client.fetch_json("https://example.org/x", {"geneId": ["A", "B"], "n": 1})
    assert "geneId=A&geneId=B" in seen[0]
    assert "n=1" in seen[0]


def test_a_string_parameter_is_not_split_into_characters(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The hazard of encoding sequences: a plain string is a sequence too.
    seen: list[str] = []

    class Response:
        def __enter__(self) -> Response:
            return self

        def __exit__(self, *exc: object) -> None:
            return None

        def read(self) -> bytes:
            return b"{}"

    def capture(request: Any, *args: Any, **kwargs: Any) -> Response:
        seen.append(request.full_url)
        return Response()

    monkeypatch.setattr(client.urllib.request, "urlopen", capture)
    client.fetch_json("https://example.org/x", {"datasetId": "gtex_v10"})
    assert "datasetId=gtex_v10" in seen[0]


def test_batched_resolution_maps_bare_accessions_to_versioned_ones(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The hazard WP-11 measured, now at batch scale: Reactome hands back
    # bare accessions and GTEx needs versioned ones.
    def answer(endpoint: str, query: Any, **kwargs: Any) -> Any:
        return {
            "data": [
                {"gencodeId": "ENSG00000254647.7", "geneSymbol": "INS"},
                {"gencodeId": "ENSG00000106633.18", "geneSymbol": "GCK"},
            ]
        }

    monkeypatch.setattr(gtex, "fetch_json", answer)
    found = gtex.resolve_many(["ENSG00000254647", "ENSG00000106633"])
    assert found == {
        "ENSG00000254647": "ENSG00000254647.7",
        "ENSG00000106633": "ENSG00000106633.18",
    }


def test_a_gene_the_release_dropped_is_absent_rather_than_fatal(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # One retired gene must not fail a batch of several hundred; the
    # caller reports it instead. The matrix fetch found exactly one.
    monkeypatch.setattr(
        gtex,
        "fetch_json",
        lambda *a, **k: {"data": [{"gencodeId": "ENSG00000254647.7"}]},
    )
    found = gtex.resolve_many(["ENSG00000254647", "ENSG99999999999"])
    assert set(found) == {"ENSG00000254647"}


def test_resolving_nothing_asks_nothing(monkeypatch: pytest.MonkeyPatch) -> None:
    def explode(*args: Any, **kwargs: Any) -> Any:
        raise AssertionError("an empty batch must not reach the network")

    monkeypatch.setattr(gtex, "fetch_json", explode)
    assert gtex.resolve_many([]) == {}
    assert gtex.fetch_medians_many([]) == []


def test_a_batch_of_medians_returns_every_row(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    rows = [
        {"gencodeId": "A.1", "tissueSiteDetailId": "Liver", "median": 1.0},
        {"gencodeId": "B.2", "tissueSiteDetailId": "Liver", "median": 2.0},
    ]
    monkeypatch.setattr(gtex, "fetch_json", lambda *a, **k: {"data": rows})
    assert len(gtex.fetch_medians_many(["A.1", "B.2"])) == 2


def test_a_batch_that_matches_nothing_is_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The same silent-zero-rows hazard as the single-gene path: GTEx
    # answers a version mismatch with HTTP 200 and no rows, which must not
    # be read as "these genes are silent in every tissue".
    monkeypatch.setattr(gtex, "fetch_json", lambda *a, **k: {"data": []})
    with pytest.raises(LookupError, match="no rows"):
        gtex.fetch_medians_many(["ENSG00000254647.999"])
