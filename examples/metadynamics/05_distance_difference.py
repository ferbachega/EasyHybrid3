"""Metadynamics on d(0,1) - d(3,7): a difference of two distances (bond breaking or forming)."""
from metad_common import run

run("distance_difference", [0, 1, 3, 7], sigma=0.08)
