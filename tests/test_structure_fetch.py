"""Tests for util/structure_fetch.py: identifier validation and the download
flow, with the network replaced by a fake (no real HTTP)."""
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from util import structure_fetch as sf  # noqa: E402


@pytest.mark.parametrize("text, expected", [("1akl", "1AKL"), (" 7RSA ", "7RSA"), ("2lzm", "2LZM")])
def test_pdb_ids_are_normalised(text, expected):
    assert sf.parse_pdb_id(text) == expected


@pytest.mark.parametrize("text", ["", "abc", "AKLX", "12345", "1AK!"])
def test_bad_pdb_ids_are_rejected(text):
    with pytest.raises(sf.FetchError):
        sf.parse_pdb_id(text)


@pytest.mark.parametrize("text, expected", [("p69905", "P69905"), ("Q8N158", "Q8N158"),
                                             ("A0A024R161", "A0A024R161")])
def test_uniprot_accessions_are_normalised(text, expected):
    assert sf.parse_uniprot_id(text) == expected


@pytest.mark.parametrize("text", ["", "1AKI", "P6990", "ZZZZZZ"])
def test_bad_uniprot_accessions_are_rejected(text):
    with pytest.raises(sf.FetchError):
        sf.parse_uniprot_id(text)


def test_urls():
    assert sf.pdb_url("1akl") == "https://files.rcsb.org/download/1AKL.pdb"
    assert sf.alphafold_api_url("p69905") == "https://alphafold.ebi.ac.uk/api/prediction/P69905"


def test_fetch_pdb_writes_file(tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(sf, "_read_url", lambda url: (seen.append(url), b"ATOM      1  N\n")[1])
    path = sf.fetch_pdb("1akl", dest_dir=str(tmp_path))
    assert seen == ["https://files.rcsb.org/download/1AKL.pdb"]
    assert os.path.basename(path) == "1AKL.pdb"
    assert open(path, "rb").read() == b"ATOM      1  N\n"


def test_fetch_alphafold_follows_api_pdb_url(tmp_path, monkeypatch):
    model_url = "https://alphafold.ebi.ac.uk/files/AF-P69905-F1-model_v4.pdb"
    api = json.dumps([{"entryId": "AF-P69905-F1", "pdbUrl": model_url}]).encode()

    def fake(url):
        return api if "api/prediction" in url else b"ATOM model\n"

    monkeypatch.setattr(sf, "_read_url", fake)
    path = sf.fetch_alphafold("P69905", dest_dir=str(tmp_path))
    assert os.path.basename(path) == "AF-P69905-F1.pdb"
    assert open(path, "rb").read() == b"ATOM model\n"


def test_fetch_alphafold_without_model_is_an_error(tmp_path, monkeypatch):
    monkeypatch.setattr(sf, "_read_url", lambda url: b"[]")
    with pytest.raises(sf.FetchError):
        sf.fetch_alphafold("P69905", dest_dir=str(tmp_path))


def test_empty_pdb_is_an_error(tmp_path, monkeypatch):
    monkeypatch.setattr(sf, "_read_url", lambda url: b"  \n")
    with pytest.raises(sf.FetchError):
        sf.fetch_pdb("1akl", dest_dir=str(tmp_path))


def test_unknown_source(tmp_path):
    with pytest.raises(sf.FetchError):
        sf.fetch("genbank", "1AKL", dest_dir=str(tmp_path))
