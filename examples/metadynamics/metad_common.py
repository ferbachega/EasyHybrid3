"""
Shared helper of the metadynamics examples: one short metadynamics run on cyclohexane (DYFF),
then a summary of the hills and of the free-energy profile. Each example script calls run().
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))

from pBabel import ImportSystem                                    # noqa: E402
from ehbackend.p_methods.metadynamics import MetadynamicsRun       # noqa: E402

SYSTEM = os.path.join(HERE, "..", "tutorials", "13_feneb_validation", "inputs", "cyclohexane", "cyclohexane_DYFF.pkl")
RESULTS = os.path.join(HERE, "results")


def run(cv, atoms, sigma, height=0.5, pace=50, steps=5000, bias_factor=None, **options):
    """ Runs metadynamics on the collective variable `cv` (see the manual, chapter 33) and prints a summary.

    atoms: the atoms of the variable (0-based); groups as lists, e.g. [[0, 1, 2], [9, 10]]
    sigma: hill width, in the units of the variable
    options: r0, n, m (coordination) and axis (axis_distance)
    """
    os.makedirs(RESULTS, exist_ok=True)
    system = ImportSystem(SYSTEM, log=None)
    system.e_id, system.e_tag, system.e_step_counter = 0, "m", 0
    params = {"system": system, "folder": RESULTS, "trajectory_name": cv,
              "trajectory_format": ".ptGeo", "trajectory_frequency": 100,
              "logfile": os.path.join(RESULTS, cv + ".log"), "steps": steps, "timeStep": 0.001,
              "temperature": 300.0, "temperatureStart": 300.0, "collisionFrequency": 25.0,
              "logFrequency": 500, "seed": 2024, "integrator": "Langevin",
              "bias_cv": cv, "bias_atoms": _tuples(atoms), "bias_sigma": sigma, "bias_height": height,
              "bias_pace": pace, "bias_factor": bias_factor,
              "bias_cv_options": {"r0": options.get("r0", 3.0), "n": options.get("n", 6),
                                  "m": options.get("m", 12), "axis": options.get("axis", "z")}}
    bias = MetadynamicsRun().run(params)

    fes = np.loadtxt(os.path.join(RESULTS, cv, "fes.dat"), comments="#")
    low = fes[np.argmin(fes[:, 1])]
    print("Collective variable: %s" % cv)
    print("Hills deposited:      %d" % len(bias.hills))
    print("First / last hill:    %.3f / %.3f (%s)" % (bias.hills[0][1] / bias.cv.scale,
                                                     bias.hills[-1][1] / bias.cv.scale, bias.cv.unit or "-"))
    print("Free-energy minimum:  at %.3f %s" % (low[0], bias.cv.unit))
    print("Free-energy range:    %.2f kJ/mol" % fes[:, 1].max())
    print("Output:               %s" % os.path.join(RESULTS, cv))
    return bias


def _tuples(atoms):
    """ Atoms as the tuples the job expects (flat, or one tuple per group). """
    if atoms and isinstance(atoms[0], (list, tuple)):
        return tuple(tuple(g) for g in atoms)
    return tuple(atoms)
