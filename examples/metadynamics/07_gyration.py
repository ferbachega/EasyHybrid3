"""Metadynamics on the radius of gyration of the ring carbons 0-5, in A."""
from metad_common import run

run("gyration", [[0, 1, 2, 3, 4, 5]], sigma=0.05)
