#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#
#  Download a structure by identifier: PDB (RCSB) or AlphaFold DB (via its UniProt
#  accession). No GTK import: used by the File > Fetch Structure dialog and by the
#  automation API (fetch_structure). Only the public identifier is sent, with a
#  generic User-Agent.
import json
import os
import re
import urllib.error
import urllib.request

FETCH_DIR = os.path.join(os.path.expanduser("~"), ".easyhybrid", "fetched")

USER_AGENT = "EasyHybrid-structure-fetch"
TIMEOUT_S = 60

# PDB ids: one digit followed by three letters/digits (e.g. 1AKI, 7RSA).
_PDB_ID = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
# UniProt accessions (6 or 10 characters, the two official layouts).
_UNIPROT = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")


class FetchError(Exception):
    """A structure could not be fetched (bad identifier, not found, no network...)."""


def parse_pdb_id(text):
    """Normalised PDB id ('1akl' -> '1AKL'), or FetchError."""
    value = str(text or "").strip().upper()
    if not _PDB_ID.match(value):
        raise FetchError("'{}' is not a PDB id (4 characters, e.g. 1AKI).".format(text))
    return value


def parse_uniprot_id(text):
    """Normalised UniProt accession ('p69905' -> 'P69905'), or FetchError."""
    value = str(text or "").strip().upper()
    if not _UNIPROT.match(value):
        raise FetchError("'{}' is not a UniProt accession (e.g. P69905).".format(text))
    return value


def pdb_url(pdb_id):
    return "https://files.rcsb.org/download/{}.pdb".format(parse_pdb_id(pdb_id))


def alphafold_api_url(uniprot_id):
    return "https://alphafold.ebi.ac.uk/api/prediction/{}".format(parse_uniprot_id(uniprot_id))


def _read_url(url):
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT_S) as response:
            return response.read()
    except urllib.error.HTTPError as error:
        if error.code == 404:
            raise FetchError("Not found on the server: {}".format(url))
        raise FetchError("Server error {} for {}".format(error.code, url))
    except (urllib.error.URLError, OSError) as error:
        raise FetchError("Could not reach the server ({}).".format(error))


def _write(data, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as handle:
        handle.write(data)
    return path


def fetch_pdb(pdb_id, dest_dir=FETCH_DIR):
    """Downloads the PDB entry; returns the local .pdb path."""
    pdb_id = parse_pdb_id(pdb_id)
    data = _read_url(pdb_url(pdb_id))
    if not data.strip():
        raise FetchError("The PDB returned an empty file for {}.".format(pdb_id))
    return _write(data, os.path.join(dest_dir, "{}.pdb".format(pdb_id)))


def fetch_alphafold(uniprot_id, dest_dir=FETCH_DIR):
    """Downloads the AlphaFold DB model (first fragment) of a UniProt accession;
    returns the local .pdb path."""
    uniprot_id = parse_uniprot_id(uniprot_id)
    entries = json.loads(_read_url(alphafold_api_url(uniprot_id)).decode("utf-8"))
    if not entries or not entries[0].get("pdbUrl"):
        raise FetchError("AlphaFold DB has no model for {}.".format(uniprot_id))
    entry = entries[0]
    data = _read_url(entry["pdbUrl"])
    name = "{}.pdb".format(entry.get("entryId") or "AF-{}".format(uniprot_id))
    return _write(data, os.path.join(dest_dir, name))


def fetch(source, identifier, dest_dir=FETCH_DIR):
    """source: 'pdb' or 'alphafold'. Returns the local path."""
    if source == "pdb":
        return fetch_pdb(identifier, dest_dir)
    if source == "alphafold":
        return fetch_alphafold(identifier, dest_dir)
    raise FetchError("Unknown source '{}' (use 'pdb' or 'alphafold').".format(source))
