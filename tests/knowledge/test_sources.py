"""The Reactome client, and the two ways "nothing found" arrives."""

from __future__ import annotations

import urllib.error
from typing import Any

import pytest

from backend.data.ingestion import client
from backend.knowledge.ontology import Confidence
from backend.knowledge.sources import reactome


def _http_error(code: int) -> urllib.error.HTTPError:
    return urllib.error.HTTPError(
        url="https://reactome.org/x", code=code, msg="no", hdrs=None, fp=None
    )


def test_a_protein_in_no_complex_is_an_empty_list_not_a_failure(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Reactome answers "this protein is in no complex" with HTTP 404 on the
    # complexes endpoint, while answering the same condition with an empty
    # list on the pathways and reactions endpoints. Its own endpoints
    # disagree, so the client must know which is which: a 404 here is an
    # ordinary negative result and not a broken request.
    def refuse(*args: Any, **kwargs: Any) -> Any:
        raise _http_error(404)

    monkeypatch.setattr(reactome, "fetch_json", refuse)
    assert reactome.fetch_complexes("P35575") == []


def test_a_real_failure_on_the_complexes_endpoint_still_raises(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def refuse(*args: Any, **kwargs: Any) -> Any:
        raise _http_error(500)

    monkeypatch.setattr(reactome, "fetch_json", refuse)
    with pytest.raises(urllib.error.HTTPError):
        reactome.fetch_complexes("P35575")


def test_confidence_follows_reactome_s_own_inferred_flag() -> None:
    assert reactome.confidence_of({"isInferred": False}) is Confidence.CURATED
    assert reactome.confidence_of({"isInferred": True}) is Confidence.INFERRED
    assert reactome.confidence_of({}) is Confidence.CURATED


def test_a_not_found_is_not_retried(monkeypatch: pytest.MonkeyPatch) -> None:
    # Retrying a 404 four times with widening backoff wastes about seven
    # seconds per protein to learn what the first answer already said.
    calls: list[int] = []

    def refuse(*args: Any, **kwargs: Any) -> Any:
        calls.append(1)
        raise _http_error(404)

    monkeypatch.setattr(client.urllib.request, "urlopen", refuse)
    monkeypatch.setattr(client.time, "sleep", lambda _: None)
    with pytest.raises(urllib.error.HTTPError):
        client.fetch_json("https://example.org/x", {}, attempts=4)
    assert len(calls) == 1, "a 404 is not transient and must not be retried"


def test_a_rate_limit_is_retried(monkeypatch: pytest.MonkeyPatch) -> None:
    # 429 is the one 4xx worth waiting out.
    calls: list[int] = []

    def refuse(*args: Any, **kwargs: Any) -> Any:
        calls.append(1)
        raise _http_error(429)

    monkeypatch.setattr(client.urllib.request, "urlopen", refuse)
    monkeypatch.setattr(client.time, "sleep", lambda _: None)
    with pytest.raises(RuntimeError, match="failed after 3 attempts"):
        client.fetch_json("https://example.org/x", {}, attempts=3)
    assert len(calls) == 3


def test_a_server_error_is_retried(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[int] = []

    def refuse(*args: Any, **kwargs: Any) -> Any:
        calls.append(1)
        raise _http_error(503)

    monkeypatch.setattr(client.urllib.request, "urlopen", refuse)
    monkeypatch.setattr(client.time, "sleep", lambda _: None)
    with pytest.raises(RuntimeError):
        client.fetch_json("https://example.org/x", {}, attempts=2)
    assert len(calls) == 2


def test_every_mapping_endpoint_says_nothing_found_with_a_404(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Not just the complexes endpoint: pathways and reactions do it too.
    # MYH7 is the real case -- beta myosin heavy chain is in no Reactome
    # pathway, and both of its mapping endpoints answer 404.
    def refuse(*args: Any, **kwargs: Any) -> Any:
        raise _http_error(404)

    monkeypatch.setattr(reactome, "fetch_json", refuse)
    assert reactome.fetch_pathways("P12883") == []
    assert reactome.fetch_reactions("P12883") == []


def test_the_two_databases_disagree_about_how_to_say_nothing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The shape of both WP-11's and WP-12's worst bug, pinned side by side.
    # GTEx answers "no rows" with a 200 and an empty body: silent, and it
    # corrupts a naive pipeline's data. Reactome answers the same condition
    # with a 404: loud, and it breaks a naive pipeline's run. One condition,
    # opposite conventions, and each client must handle its own.
    from backend.data.ingestion import gtex

    # GTEx: a successful request, an empty body, and a refusal built by us.
    monkeypatch.setattr(gtex, "fetch_json", lambda *a, **k: {"data": []})
    with pytest.raises(LookupError, match="version mismatch"):
        gtex.fetch_median_expression("ENSG00000254647.6")

    # Reactome: an unsuccessful request, which means the same thing and
    # must not become an error.
    def refuse(*args: Any, **kwargs: Any) -> Any:
        raise _http_error(reactome.NOT_FOUND)

    monkeypatch.setattr(reactome, "fetch_json", refuse)
    assert reactome.fetch_pathways("P12883") == []


def test_the_shared_manifest_holds_both_work_packages_sources() -> None:
    # WP-11's two modalities, WP-12's four Reactome files and WP-13's two
    # benchmark inputs live in one manifest, written by three scripts that
    # know nothing about each other. The count is pinned so that a merge
    # dropping any side would fail rather than pass quietly.
    from backend.data.provenance.manifest import records

    every = set(records())
    assert {"uniprot_proteins", "gtex_median_expression"} <= every
    assert {
        "reactome_protein_pathways",
        "reactome_protein_reactions",
        "reactome_protein_complexes",
        "reactome_pathway_detail",
    } <= every
    assert {"gtex_pathway_gene_matrix", "reactome_pathway_genes"} <= every
    assert len(every) == 8


def test_a_detail_record_that_is_not_an_object_is_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(reactome, "fetch_json", lambda *a, **k: ["not an object"])
    with pytest.raises(LookupError, match="no record for"):
        reactome.fetch_detail("R-HSA-0")


def test_a_complexes_payload_that_is_not_a_list_yields_nothing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(reactome, "fetch_json", lambda *a, **k: {"unexpected": True})
    assert reactome.fetch_complexes("P01308") == []


def test_complexes_of_another_species_are_dropped(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        reactome,
        "fetch_json",
        lambda *a, **k: [
            {"stId": "R-HSA-1", "displayName": "human", "speciesName": "Homo sapiens"},
            {"stId": "R-MMU-1", "displayName": "mouse", "speciesName": "Mus musculus"},
        ],
    )
    found = reactome.fetch_complexes("P01308")
    assert [one["stId"] for one in found] == ["R-HSA-1"]


def test_a_canonical_module_eva_does_not_build_is_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The mapping from WP-11's organ labels to EVA modules is curation, and
    # curation goes stale. If a module is renamed, this must fail loudly
    # rather than quietly drop the organ out of the graph.
    from backend.knowledge.sources import eva

    monkeypatch.setitem(eva.CANONICAL_MODULE, "pancreas", "no_such_module")
    eva._modules.cache_clear()
    try:
        with pytest.raises(ValueError, match="EVA does not build"):
            eva._modules()
    finally:
        eva._modules.cache_clear()


def test_a_server_error_on_a_mapping_endpoint_is_not_read_as_none(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Only a 404 means "nothing found". A 500 means Reactome is having a
    # bad day, and swallowing it as an empty mapping would silently drop
    # every pathway for that protein out of the graph.
    def refuse(*args: Any, **kwargs: Any) -> Any:
        raise _http_error(500)

    monkeypatch.setattr(reactome, "fetch_json", refuse)
    with pytest.raises(urllib.error.HTTPError):
        reactome.fetch_pathways("P01308")


def test_a_detail_record_comes_back_as_a_plain_dict(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        reactome,
        "fetch_json",
        lambda *a, **k: {"stId": "R-HSA-1", "isInferred": False},
    )
    found = reactome.fetch_detail("R-HSA-1")
    assert found["stId"] == "R-HSA-1"
    assert isinstance(found, dict)


def test_pathway_participants_are_read_as_ensembl_genes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A pathway's gene membership comes straight from its participants'
    # reference entities, with no round trip through UniProt.
    payload = [
        {
            "refEntities": [
                {"identifier": "ENSG00000106633", "displayName": "ENSEMBL:... GCK"},
                {"identifier": "P35557", "displayName": "UniProt:P35557"},
            ]
        },
        {"refEntities": [{"identifier": "ENSG00000254647"}]},
        {"refEntities": []},
    ]
    monkeypatch.setattr(reactome, "fetch_json", lambda *a, **k: payload)
    assert reactome.fetch_participants("R-HSA-210745") == [
        "ENSG00000106633",
        "ENSG00000254647",
    ]


def test_a_pathway_with_no_participants_answers_with_a_404(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Reactome's convention throughout: absence is an HTTP 404, not an
    # empty list. The same mistake cost two fetch attempts in WP-12.
    def refuse(*args: object, **kwargs: object) -> object:
        raise urllib.error.HTTPError("u", 404, "Not Found", None, None)  # type: ignore[arg-type]

    monkeypatch.setattr(reactome, "fetch_json", refuse)
    assert reactome.fetch_participants("R-HSA-0") == []


def test_another_error_from_participants_is_not_swallowed(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def refuse(*args: object, **kwargs: object) -> object:
        raise urllib.error.HTTPError("u", 500, "Server Error", None, None)  # type: ignore[arg-type]

    monkeypatch.setattr(reactome, "fetch_json", refuse)
    with pytest.raises(urllib.error.HTTPError):
        reactome.fetch_participants("R-HSA-210745")


def test_participants_that_are_not_a_list_give_nothing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(reactome, "fetch_json", lambda *a, **k: {"unexpected": True})
    assert reactome.fetch_participants("R-HSA-210745") == []
