"""Metadynamics on the distance between atoms 1 and 4 of cyclohexane."""
from metad_common import run

run("distance", [1, 4], sigma=0.08)
