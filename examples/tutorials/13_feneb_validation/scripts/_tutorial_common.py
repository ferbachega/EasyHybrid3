"""Shared helpers of the FENEB validation tutorial scripts."""
import json
import os
from pathlib import Path

import numpy

import pBabel                                     # . before pMolecule (circular import)
from pBabel import ImportSystem, ImportTrajectory
from pCore  import Clone, Unpickle

TUTORIAL = Path(__file__).resolve().parents[1]
INPUTS   = TUTORIAL / "inputs"
KCAL     = 4.184


def OutputFolder(name):
    """$PDYNAMO3_SCRATCH/feneb_validation_tutorial/<name>, or <tutorial>/output/<name>."""
    root = os.getenv("PDYNAMO3_SCRATCH")
    base = Path(root) / "feneb_validation_tutorial" if root else TUTORIAL / "output"
    folder = base / name
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def LoadSystem(relativePath):
    return ImportSystem(str(INPUTS / relativePath), log=None)


def LoadCoordinates(relativePath):
    return Unpickle(str(INPUTS / relativePath))


def LoadFrames(relativePath, system):
    trajectory = ImportTrajectory(str(INPUTS / relativePath), system, log=None)
    frames = []
    for i in range(len(trajectory)):
        frame = trajectory.ReadFrame(frame=i)
        frames.append(Clone(frame[0] if isinstance(frame, tuple) else frame))
    return frames


def _plain(value):
    if isinstance(value, numpy.ndarray): return value.tolist()
    if isinstance(value, (numpy.floating, numpy.integer, numpy.bool_)): return value.item()
    if isinstance(value, dict): return { str(k): _plain(v) for k, v in value.items() }
    if isinstance(value, (list, tuple)): return [ _plain(v) for v in value ]
    return value


def WriteHistory(path, report, extra=None):
    """Per-iteration data used by make_figures.py: forces, noise, band length,
    the free-energy profile of every iteration and the final averaged profile."""
    keys = ("iteration", "rmsForce", "averagedForce", "noise", "bandLength", "arcLength", "freeEnergies",
            "paperStep", "alignment", "displacement", "fireTimeSteps", "spacing")
    history = [ { k: _plain(h[k]) for k in keys if k in h } for h in report["history"] ]
    for h, full in zip(history, report["history"]):
        h["imageForces"] = { str(i): _plain(f) for i, f in full.get("imageForces", {}).items() }
        h["means"] = { str(i): { label: _plain(data["mean"]) for label, data in image["sampled"].items() }
                       for i, image in full.get("images", {}).items() }
    data = { "history": history, "profile": _plain(report["profile"]), "converged": report["converged"],
             "convergedBy": report.get("convergedBy"), "seed": str(report.get("seed")),
             "forceMetric": report.get("forceMetric") }
    if extra: data.update(_plain(extra))
    with open(path, "w") as handle:
        json.dump(data, handle)
