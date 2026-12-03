#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Case 1 (ALAD in vacuo): C7eq -> C7ax conformational change, FENEB.

Reproduces Semelak et al. 2023, section 3.1 ("Alanine dipeptide in vacuo"):
a free-energy band in the (phi, psi) plane, connecting the two local minima
of isolated alanine dipeptide, optimized with FENEB's "uncoupled" scheme
(section 2.2.4 of the paper).

Paper's own reported numbers to compare against (barrier, kcal/mol, read off
the converged free energy profile):
  - 7.9 (200 ps MD/image/iteration) / 8.0 (10 ps) after 100 optimization steps
  - 8.5 / 8.6 after only 10 optimization steps (their point: already close)

What matches the paper exactly here: the reaction coordinate (phi, psi,
scalar Ramachandran dihedrals -- the paper's own RCS for this case IS already
scalar, so no approximation needed), the production MD length per iteration
(10 ps), and the temperature (300 K).

What does NOT match the paper's literal numbers (and why that's fine): the
paper's own FENEB formalism biases the *Cartesian coordinates* of every RCS
atom with a force constant in kcal/(mol A^2); EasyHybrid's FENEBCoordinate
instead biases the *dihedral angle itself* (degrees) -- the same convention
already used by this project's Umbrella Sampling/scan tools. The two are not
numerically comparable, so force_constant/springForceConstant/forceTolerance
below are chosen fresh, at a scale appropriate for degree-valued coordinates
(not copied from the paper).

The two extremes (C7eq, C7ax) were NOT taken from the paper's cited literature
values -- they were located directly on this project's own OPLS surface by a
2D relaxed scan (00_locate_extremes_scan.py), to avoid any force-field- or
convention-dependent mismatch. Measured here: C7eq at (phi, psi) = (-90, 70)
(the global minimum), C7ax at (70, -70) (a secondary, ~13 kJ/mol higher
basin) -- in good qualitative agreement with the literature values the paper
itself cites (C7eq ~ (-86, 77), C7ax ~ (55, -79)).

THE INITIAL BAND (important -- see the live debugging session this script
grew out of): the first version of this script started every one of the 25
images from the SAME single C7eq structure (input_type=0, "From
Coordinates"), only varying each image's restraint REFERENCE value along a
straight line in (phi, psi). For images far from C7eq (roughly half the
band), 2000 equilibration steps were not enough to actually relax the whole
structure (not just phi/psi, but every other degree of freedom too) to a
genuine local minimum near that image's own target before production
started -- so several images "escaped" into an unrelated nearby basin
during production (sampled standard deviation of ~100 degrees instead of
~1 degree) instead of tracking their own target. This was NOT a bug in
FENEB's sampling/optimization code (confirmed: the exact same restraint
sampled in total isolation, or the exact same band run fully serially
with no parallel worker pool, both reproduced the identical failure
pattern, ruling out a concurrency bug) -- it was this script's own choice
of initial band. The fix: build the initial band with pDynamo3's own
`GrowingStringInitialPath` (src/pdynamo3-eh/pSimulation/GrowingStringPath.py,
already used elsewhere in this project for NEB/CPR workflows, wired into
FENEB itself as input_type=3, "Reactant / Product") -- a proper, already-
minimized geometric interpolation between the two endpoints, not a crude
per-coordinate linear schedule from one shared structure. With it, all 25
images sampled cleanly (std ~1.1-1.2 degrees throughout) on the first try,
and stayed that way for both 5 and 20 outer iterations.

(Separately, while debugging the above, a real periodicity bug was found
and fixed in src/pdynamo3-eh/addOns/pyFENEB/Band.py: the band's own
tangent/spring-force bookkeeping did raw, non-periodic subtraction between
images, which corrupts a dihedral-type band if an image's reference value
is ever pushed across its own +/-180 degree wrap boundary. That fix is real
and covered by new tests in tests/test_feneb_band.py, but it was NOT the
cause of the instability described above -- both bugs were found in the
same debugging session, which is worth being explicit about.)

RESULT (rerun 2026-11-25, after the pyFENEB fixes -- force/spring signs,
scalar Dedv against each image's live target, automatic FIRE settings with
a time-step floor, and the paper's "uncoupled" scheme, bandScheme=
"redistribute"): converged in 68 iterations (force criterion, NEB force
averaged over 10 iterations <= 0.05 kJ/mol/deg; one-iteration sampling
noise ~0.05). Barrier along the band, mean of the last 20 iterations:
33.7 +- 4.1 kJ/mol = 8.05 +- 0.97 kcal/mol (C7ax 2.8 kcal/mol above C7eq);
02_compute_barrier.py on the last iteration alone: 8.17 kcal/mol. Paper:
8.0 (10 ps) / 7.9 (200 ps) after 100 steps.

The earlier "~4.0 kcal/mol, an OPLS-vs-AMBER force-field difference"
conclusion was wrong: 02_compute_barrier.py was integrating half the mean
force (pDynamo3's Harmonic is E = k (xi - z)^2, so dA/dz = -2k (<xi> - z),
not -k (...)) -- the old data integrated correctly gives 8.3 kcal/mol --
and the band itself never moved in those runs (FIRE maximumStep was 0.01
degree per iteration, and the mean-force sign was inverted), so that 8.3
was the barrier along the initial GrowingString path. With the coupled
NEB scheme (bandScheme="coupled") the band does relax but stalls on a
spring-force plateau (~0.6-1.7 kJ/mol/deg, >10x the noise) and does not
converge in 150 iterations, although its barrier is the same (7.9 kcal/mol).

Old outputs kept for reference in examples/scratch/:
feneb_alad_vacuum_old_buggy_2026-11-24, feneb_alad_vacuum_coupled_2026-11-25.

Run from this folder:
    PDYNAMO3_HOME=~/programs/pDynamo3 python3 01_feneb_run.py
"""
import os
import sys
import pickle

_HERE      = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(_HERE))))
_PDYNAMO   = os.environ.get('PDYNAMO3_HOME', os.path.expanduser('~/programs/pDynamo3'))
for _p in (os.path.join(_REPO_ROOT, 'src'), _PDYNAMO):
    if _p not in sys.path:
        sys.path.insert(0, _p)
os.environ.setdefault('PDYNAMO3_PARAMETERS', os.path.join(_PDYNAMO, 'parameters'))
os.environ.setdefault('PDYNAMO3_SCRATCH', os.path.join(_PDYNAMO, 'scratch'))

from pBabel import ImportSystem
from pdynamo.p_methods.feneb import FENEBRun

system = ImportSystem(os.path.join(_REPO_ROOT, 'examples', 'pkl', 'bALA_eq_OPLS.pkl'))

with open(os.path.join(_HERE, 'c7eq_frame.pkl'), 'rb') as handle:
    c7eqCoordinates = pickle.load(handle)
with open(os.path.join(_HERE, 'c7ax_frame.pkl'), 'rb') as handle:
    c7axCoordinates = pickle.load(handle)

phiAtoms = [4, 6, 8, 14]    # . Phi: C-N-CA-C
psiAtoms = [6, 8, 14, 16]   # . Psi: N-CA-C-N

folder   = os.path.join(_HERE, '..', '..', '..', 'scratch')
trajName = 'feneb_alad_vacuum'

parameters = {
    'system': system, 'folder': folder, 'trajectory_name': trajName, 'vobject_name': trajName,

    # . "Reactant / Product": build the initial band with GrowingStringInitialPath
    # . instead of a crude single-structure linear schedule -- see the module
    # . docstring's "THE INITIAL BAND" section for why this matters.
    'input_type': 3, 'numberOfImages': 25,
    'reac_coordinates': c7eqCoordinates, 'prod_coordinates': c7axCoordinates,

    'RC1': {'ATOMS': phiAtoms, 'ATOM_NAMES': ['C4', 'N6', 'CA8', 'C14'], 'rc_type': 'dihedral',
            'force_constant': 1.0, 'dminimum': 0.0},   # . kJ/mol/deg^2; dminimum unused for input_type=3
    'RC2': {'ATOMS': psiAtoms, 'ATOM_NAMES': ['N6', 'CA8', 'C14', 'N16'], 'rc_type': 'dihedral',
            'force_constant': 1.0, 'dminimum': 0.0},

    'equilibrationSteps': 2000,     # . 2 ps
    'productionSteps'   : 10000,    # . 10 ps -- matches the paper's own main (cheap) protocol
    'timeStep'          : 0.001,
    'temperature'       : 300.0,
    'collisionFrequency': 25.0,
    'maxIterations'     : 150,
    # . Convergence on the NEB force averaged over the last 10 iterations
    # . (kJ/mol/deg), or on stagnation (no image moved > 0.5 deg in 10
    # . iterations); FIRE step settings are automatic (AutomaticFIREOptions).
    'forceTolerance'    : 0.05,
    'convergenceWindow' : 10,
    'displacementTolerance': 0.5,
    'profileAveragingIterations': 20,
    'springForceConstant': 1.0,     # . unused with bandScheme='redistribute'
    'bandScheme': 'redistribute',   # . the paper's uncoupled scheme (now the default)
    'writeTrajectoriesEveryIteration': False,
    'ptResFrequency': 1, 'ptGeoFrequency': 100, 'writeGeometryTrajectory': True,
    'NmaxThreads': 25,
}

FENEBRun().run(parameters)   # . mutates `parameters` (e.g. parameters["warning"]); returns nothing

runFolder = os.path.join(folder, trajName)
print('\nDone --', runFolder)
print('converged:', 'warning' not in parameters, '-', parameters.get('warning', 'no warning logged'))
print('The free-energy profile along the band (mean over the last iterations) is at the end of')
print('output.log; 02_compute_barrier.py recomputes it from the last iteration. Expect ~8.0-8.2')
print('kcal/mol (paper: 8.0 with 10 ps, 7.9 with 200 ps) -- see the module docstring.')
