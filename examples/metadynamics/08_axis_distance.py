"""Metadynamics on the projection of the distance 2 -> 7 on the z axis, in A."""
from metad_common import run

run("axis_distance", [2, 7], sigma=0.1, axis="z")
