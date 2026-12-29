"""Metadynamics on the distance between the centres of mass of two groups of atoms."""
from metad_common import run

run("com_distance", [[0, 1], [3, 4]], sigma=0.1)
