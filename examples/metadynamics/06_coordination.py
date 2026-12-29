"""Metadynamics on the coordination number between the groups {0, 1} and {3, 4} (switching distance 2.5 A)."""
from metad_common import run

run("coordination", [[0, 1], [3, 4]], sigma=0.1, r0=2.5, n=6, m=12)
