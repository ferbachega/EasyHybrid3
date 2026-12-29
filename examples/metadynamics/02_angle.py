"""Metadynamics on the angle 0-1-2 (the vertex is atom 1), in degrees."""
from metad_common import run

run("angle", [0, 1, 2], sigma=3.0)
