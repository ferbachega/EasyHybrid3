"""Metadynamics on the dihedral 0-1-2-3, in degrees (periodic: the hills wrap around -180/180)."""
from metad_common import run

run("dihedral", [0, 1, 2, 3], sigma=10.0)
