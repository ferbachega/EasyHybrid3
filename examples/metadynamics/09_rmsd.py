"""Metadynamics on the RMSD of the ring carbons 0-5 to their positions at the start, in A."""
from metad_common import run

run("rmsd", [[0, 1, 2, 3, 4, 5]], sigma=0.05)
