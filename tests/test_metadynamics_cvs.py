"""
Collective variables of metadynamics beyond distance/angle/dihedral: centre-of-mass distance, distance
difference, coordination number, radius of gyration, axis distance and RMSD.

A numpy-backed stand-in for the pDynamo coordinates (Displacement and RowIterator, returning real
pDynamo Vector3 objects) is used, so every gradient is checked against central finite differences
of the same value, without a system file.
"""
import math
import os

import numpy as np
import pytest

pytest.importorskip("pCore.BooleanBlock", reason="needs a compiled pDynamo3")
from ehbackend.p_methods.metadynamics import make_cv, normalise_cv_atoms, CV_NAMES


class FakeCoords:
    def __init__(self, xyz):
        self.x = np.array(xyz, dtype=float).reshape(-1, 3)

    def Displacement(self, i, j):
        from pScientific.Geometry3 import Vector3
        d = self.x[i] - self.x[j]
        return Vector3.WithValues(float(d[0]), float(d[1]), float(d[2]))

    def RowIterator(self):
        return iter(self.x.ravel().tolist())


def _gradient(cv, x):
    """ Value and the dense gradient (N x 3) from the contributions of the CV. """
    value, contributions = cv.evaluate(FakeCoords(x), True)
    grad = np.zeros((len(x), 3))
    for atom, vector in contributions:
        grad[atom] += np.array(list(vector.iterator), dtype=float)
    return value, grad


def _numerical(cv, x, h=1e-6):
    grad = np.zeros_like(x)
    for i in range(len(x)):
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, k] += h
            xm[i, k] -= h
            grad[i, k] = (cv.evaluate(FakeCoords(xp), False)[0] - cv.evaluate(FakeCoords(xm), False)[0]) / (2 * h)
    return grad


@pytest.fixture
def cloud():
    rng = np.random.default_rng(3)
    return rng.normal(scale=1.5, size=(9, 3))


@pytest.mark.parametrize("name, atoms, kwargs", [
    ("com_distance", [[0, 1, 2], [5, 6]], {}),
    ("com_distance", [[0, 1], [4]], {"masses": [1.0, 4.0, 2.0, 3.0, 5.0, 1.0, 2.0, 1.0, 3.0]}),
    ("distance_difference", [0, 1, 3, 7], {}),
    ("coordination", [[0, 1, 2], [4, 5, 8]], {"r0": 2.5, "n": 6, "m": 12}),
    ("gyration", [0, 1, 2, 3, 6], {}),
    ("gyration", [[0, 2, 4, 6]], {"masses": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]}),
    ("axis_distance", [2, 7], {"axis": "y"}),
    ("rmsd", [[0, 1, 2, 3, 4]], {"coordinates": None}),
])
def test_gradients_match_finite_differences(cloud, name, atoms, kwargs):
    kwargs = dict(kwargs)
    if name == "rmsd":
        # . a reference that is not the current structure (a pure shift would give RMSD 0, where it is not smooth)
        kwargs["coordinates"] = cloud + np.linspace(-0.4, 0.4, cloud.size).reshape(cloud.shape)
    cv = make_cv(name, atoms, **kwargs)
    value, grad = _gradient(cv, cloud)
    assert np.allclose(grad, _numerical(cv, cloud), atol=1e-6), name


def test_com_distance_equals_the_centre_of_mass_difference(cloud):
    masses = np.array([1.0, 4.0, 2.0, 3.0, 5.0, 1.0, 2.0, 1.0, 3.0])
    g1, g2 = [0, 1, 2], [5, 6, 8]
    c1 = np.average(cloud[g1], axis=0, weights=masses[g1])
    c2 = np.average(cloud[g2], axis=0, weights=masses[g2])
    cv = make_cv("com_distance", [g1, g2], masses=masses.tolist())
    assert cv.evaluate(FakeCoords(cloud), False)[0] == pytest.approx(np.linalg.norm(c2 - c1), rel=1e-12)


def test_distance_difference_is_the_difference_of_two_distances(cloud):
    cv = make_cv("distance_difference", [0, 1, 3, 7])
    d = lambda i, j: np.linalg.norm(cloud[i] - cloud[j])
    assert cv.evaluate(FakeCoords(cloud), False)[0] == pytest.approx(d(0, 1) - d(3, 7), rel=1e-12)


def test_coordination_is_one_half_at_r0_and_decays(cloud):
    x = np.zeros((2, 3))
    x[1, 0] = 2.5
    cv = make_cv("coordination", [[0], [1]], r0=2.5, n=6, m=12)
    assert cv.evaluate(FakeCoords(x), False)[0] == pytest.approx(0.5, abs=1e-7)   # n/m at r = r0
    x[1, 0] = 1.0
    near = make_cv("coordination", [[0], [1]], r0=2.5, n=6, m=12).evaluate(FakeCoords(x), False)[0]
    assert near > 0.99
    x[1, 0] = 6.0
    far = make_cv("coordination", [[0], [1]], r0=2.5, n=6, m=12).evaluate(FakeCoords(x), False)[0]
    assert far == pytest.approx(1.0 / (1.0 + 2.4 ** 6), rel=1e-3)   # x = 2.4 (6 / 2.5)


def test_coordination_skips_self_pairs(cloud):
    cv = make_cv("coordination", [[0, 1], [0, 1]], r0=3.0)
    _, contributions = cv.evaluate(FakeCoords(cloud), True)
    assert all(a in (0, 1) for a, _ in contributions)
    assert cv.evaluate(FakeCoords(cloud), False)[0] == pytest.approx(
        make_cv("coordination", [[0], [1]], r0=3.0).evaluate(FakeCoords(cloud), False)[0] * 2, rel=1e-12)


def test_gyration_of_a_pair_is_half_the_distance(cloud):
    x = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
    cv = make_cv("gyration", [0, 1])
    assert cv.evaluate(FakeCoords(x), False)[0] == pytest.approx(1.5, rel=1e-12)


def test_axis_distance_projects_on_the_axis(cloud):
    cv = make_cv("axis_distance", [2, 7], axis="z")
    assert cv.evaluate(FakeCoords(cloud), False)[0] == pytest.approx(cloud[2, 2] - cloud[7, 2], rel=1e-12)


def test_rmsd_is_zero_for_a_rotated_and_translated_copy(cloud):
    theta = 0.7
    R = np.array([[math.cos(theta), -math.sin(theta), 0], [math.sin(theta), math.cos(theta), 0], [0, 0, 1.0]])
    copy = cloud @ R.T + np.array([1.0, -2.0, 3.0])
    cv = make_cv("rmsd", [list(range(9))], coordinates=copy)
    assert cv.evaluate(FakeCoords(cloud), False)[0] == pytest.approx(0.0, abs=1e-9)


def test_rmsd_is_the_best_superposition(cloud):
    """ No rotation of the reference gives a smaller RMSD than the Kabsch value. """
    rng = np.random.default_rng(11)
    ref = cloud + rng.normal(scale=0.2, size=cloud.shape)
    cv = make_cv("rmsd", [list(range(9))], coordinates=ref)
    best = cv.evaluate(FakeCoords(cloud), False)[0]
    from scipy.spatial.transform import Rotation
    for _ in range(300):
        R = Rotation.random(random_state=rng.integers(1 << 30)).as_matrix()
        p = cloud - cloud.mean(axis=0)
        q = (ref - ref.mean(axis=0)) @ R.T
        assert math.sqrt(np.mean(np.sum((p - q) ** 2, axis=1))) >= best - 1e-9


def test_rmsd_needs_the_reference():
    with pytest.raises(ValueError):
        make_cv("rmsd", [0, 1, 2])


def test_atom_counts_are_checked():
    with pytest.raises(ValueError):
        normalise_cv_atoms("distance_difference", [0, 1, 2])
    with pytest.raises(ValueError):
        normalise_cv_atoms("com_distance", [0, 1])                 # . needs two groups
    with pytest.raises(ValueError):
        normalise_cv_atoms("coordination", [[0, 1], [2], [3]])
    with pytest.raises(ValueError):
        normalise_cv_atoms("gyration", [[]])
    with pytest.raises(ValueError):
        normalise_cv_atoms("no_such_cv", [0, 1])


def test_all_names_are_known():
    for name in ("distance", "angle", "dihedral", "com_distance", "distance_difference", "coordination",
                 "gyration", "axis_distance", "rmsd"):
        assert name in CV_NAMES


def test_coordination_rejects_bad_parameters():
    with pytest.raises(ValueError):
        make_cv("coordination", [[0], [1]], r0=2.0, n=6, m=6)


CYCLOHEXANE = os.path.join(os.path.dirname(__file__), "..", "examples", "tutorials", "13_feneb_validation",
                           "inputs", "cyclohexane", "cyclohexane_DYFF.pkl")


@pytest.mark.parametrize("name, atoms, options", [
    ("com_distance", [[0, 1, 2], [9, 10]], {}),
    ("distance_difference", [0, 1, 3, 7], {}),
    ("coordination", [[0, 1], [4, 5, 8]], {"r0": 3.0, "n": 6, "m": 12}),
    ("gyration", [[0, 1, 2, 3, 4, 5]], {}),
    ("axis_distance", [2, 7], {"axis": "z"}),
    ("rmsd", [[0, 1, 2, 3, 4, 5]], {}),
])
def test_new_cvs_run_a_short_md(tmp_path, name, atoms, options):
    """ A real pDynamo MD with each CV: the bias is added, the hills and the FES are written, nothing is NaN. """
    pytest.importorskip("pBabel")
    from pBabel import ImportSystem
    from ehbackend.p_methods.metadynamics import MetadynamicsRun
    system = ImportSystem(CYCLOHEXANE, log=None)
    params = {"system": system, "folder": str(tmp_path), "trajectory_name": name,
              "trajectory_format": ".ptGeo", "trajectory_frequency": 10 ** 6,
              "logfile": str(tmp_path / (name + ".log")), "steps": 200, "timeStep": 0.001,
              "temperature": 300.0, "temperatureStart": 300.0, "collisionFrequency": 25.0,
              "logFrequency": 100, "seed": 7, "integrator": "Langevin",
              "bias_cv": name, "bias_atoms": tuple(tuple(a) if isinstance(a, list) else a for a in atoms),
              "bias_cv_options": options, "bias_sigma": 0.1, "bias_height": 0.5,
              "bias_pace": 20, "bias_factor": None}
    system.e_id, system.e_tag, system.e_step_counter = 0, "m", 0
    bias = MetadynamicsRun().run(params)
    assert len(bias.hills) == 10
    assert all(math.isfinite(h[1]) and math.isfinite(h[3]) for h in bias.hills)
    fes = np.loadtxt(tmp_path / name / "fes.dat", comments="#")
    assert np.all(np.isfinite(fes[:, 1])) and fes[:, 1].min() == pytest.approx(0.0)
