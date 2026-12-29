"""
Metadynamics (src/ehbackend/p_methods/metadynamics.py) with distance, angle and dihedral collective variables.

The CV values and gradients are checked against pDynamo itself on the cyclohexane DYFF system:
  - values against coordinates3.Distance / Angle / Dihedral,
  - the dihedral gradient against pMolecule's RestraintDihedral (same atoms, one constant ratio),
  - the angle gradient against RestraintAngleDotProduct (analytic relation between cos and theta),
  - the distance gradient against RestraintDistance.
Then the hill bookkeeping, the periodic (dihedral) distance, well-tempered weights, the free energy,
and short MD runs for each CV.
"""
import math
import os

import numpy as np
import pytest

INPUT = os.path.join(os.path.dirname(__file__), "..", "examples", "tutorials", "13_feneb_validation",
                     "inputs", "cyclohexane", "cyclohexane_DYFF.pkl")


@pytest.fixture(scope="module")
def system():
    pBabel = pytest.importorskip("pBabel")
    from pBabel import ImportSystem
    return ImportSystem(INPUT, log=None)


def _arr(coordinates_like, n):
    return np.array(list(coordinates_like.RowIterator()), dtype=float).reshape(n, 3)


def _gradient_of(cv, system):
    from pScientific.Geometry3 import Coordinates3
    n = len(system.atoms)
    value, vectors = cv.evaluate(system.coordinates3, True)
    g = Coordinates3.WithExtent(n)
    g.Set(0.0)
    for atom, vector in vectors:
        g.AddScaledRow(atom, 1.0, vector)
    return value, _arr(g, n)


# ----------------------------------------------------------------- CV values and gradients against pDynamo
def test_cv_values_match_pdynamo(system):
    from ehbackend.p_methods.metadynamics import DistanceCV, AngleCV, DihedralCV
    c3 = system.coordinates3
    assert DistanceCV(1, 4).evaluate(c3, False)[0] == pytest.approx(c3.Distance(1, 4), rel=1e-12)
    assert math.degrees(AngleCV(1, 2, 3).evaluate(c3, False)[0]) == pytest.approx(c3.Angle(1, 2, 3), rel=1e-10)
    assert math.degrees(DihedralCV(0, 1, 2, 3).evaluate(c3, False)[0]) == pytest.approx(c3.Dihedral(0, 1, 2, 3), rel=1e-10)


@pytest.mark.parametrize("quad", [(0, 1, 2, 3), (0, 1, 2, 5), (2, 3, 4, 5)])
def test_dihedral_gradient_matches_pdynamo_restraint(system, quad):
    from pScientific.Geometry3 import Coordinates3
    from pMolecule import RestraintEnergyModel, RestraintDihedral
    from ehbackend.p_methods.metadynamics import DihedralCV
    n = len(system.atoms)
    value, ours = _gradient_of(DihedralCV(*quad), system)
    ref = RestraintDihedral.WithOptions(
        energyModel=RestraintEnergyModel.Harmonic(math.degrees(value) + 10.0, 1.0, period=360.0),
        point1=quad[0], point2=quad[1], point3=quad[2], point4=quad[3])
    g = Coordinates3.WithExtent(n)
    g.Set(0.0)
    ref.Energy(system.coordinates3, g)
    pdynamo = _arr(g, n)
    c = float(np.sum(pdynamo * ours) / np.sum(ours * ours))
    # . the restraint's dE/dphi is -20 kJ/mol/deg here, times 180/pi: one constant ratio for every atom
    assert c == pytest.approx(-20.0 * 180.0 / math.pi, rel=1e-8)
    assert np.max(np.abs(pdynamo - c * ours)) < 1e-9 * np.max(np.abs(pdynamo))


@pytest.mark.parametrize("triple", [(0, 1, 2), (1, 2, 3), (0, 5, 4)])
def test_angle_gradient_matches_pdynamo_dot_product_restraint(system, triple):
    from pScientific.Geometry3 import Coordinates3
    from pMolecule import RestraintEnergyModel, RestraintAngleDotProduct
    from ehbackend.p_methods.metadynamics import AngleCV
    n = len(system.atoms)
    theta, ours = _gradient_of(AngleCV(*triple), system)
    model = RestraintEnergyModel.Harmonic(math.cos(theta) + 0.1, 1.0)
    ref = RestraintAngleDotProduct.WithOptions(energyModel=model, point1=triple[0], point2=triple[1], point3=triple[2])
    g = Coordinates3.WithExtent(n)
    g.Set(0.0)
    _, value = ref.Energy(system.coordinates3, g)
    pdynamo = _arr(g, n)
    _, dedcos = model.Energy(value)
    # . d cos / dx = -sin(theta) d theta / dx
    predicted = -dedcos * math.sin(theta)
    assert value == pytest.approx(math.cos(theta), rel=1e-10)
    assert np.max(np.abs(pdynamo - predicted * ours)) < 1e-9 * max(1.0, np.max(np.abs(pdynamo)))


def test_distance_gradient_matches_pdynamo_restraint(system):
    from pScientific.Geometry3 import Coordinates3
    from pMolecule import RestraintEnergyModel, RestraintDistance
    from ehbackend.p_methods.metadynamics import DistanceCV
    n = len(system.atoms)
    r, ours = _gradient_of(DistanceCV(1, 4), system)
    model = RestraintEnergyModel.Harmonic(r + 0.2, 1.0)
    ref = RestraintDistance.WithOptions(energyModel=model, point1=1, point2=4)
    g = Coordinates3.WithExtent(n)
    g.Set(0.0)
    ref.Energy(system.coordinates3, g)
    pdynamo = _arr(g, n)
    _, dedr = model.Energy(r)
    assert np.max(np.abs(pdynamo - dedr * ours)) < 1e-9 * max(1.0, np.max(np.abs(pdynamo)))


def test_make_cv_checks_the_number_of_atoms():
    pytest.importorskip("pCore.BooleanBlock", reason="needs a compiled pDynamo3")
    from ehbackend.p_methods.metadynamics import make_cv
    assert make_cv("distance", [1, 4]).name == "distance"
    assert make_cv("angle", [0, 1, 2]).name == "angle"
    assert make_cv("dihedral", (0, 1, 2, 3)).name == "dihedral"
    with pytest.raises(ValueError):
        make_cv("angle", [0, 1])
    with pytest.raises(ValueError):
        make_cv("torsion", [0, 1, 2, 3])


# ----------------------------------------------------------------- bias bookkeeping (no MD)
def test_hills_deposited_every_pace_steps(system):
    from ehbackend.p_methods.metadynamics import MetadynamicsBias, DistanceCV
    from pScientific.Geometry3 import Coordinates3
    b = MetadynamicsBias(DistanceCV(1, 4), sigma=0.08, height=1.0, pace=5, temperature=300.0)
    g = Coordinates3.WithExtent(len(system.atoms))
    g.Set(0.0)
    for _ in range(21):                          # steps 0..20
        b.Energy(system.coordinates3, g)
    assert [h[0] for h in b.hills] == [5, 10, 15, 20]
    assert all(h[3] == pytest.approx(1.0) for h in b.hills)     # standard: constant height


def test_energy_without_gradients_is_not_a_step(system):
    from ehbackend.p_methods.metadynamics import MetadynamicsBias, DistanceCV
    b = MetadynamicsBias(DistanceCV(1, 4), sigma=0.08, height=1.0, pace=2, temperature=300.0)
    for _ in range(10):
        b.Energy(system.coordinates3, None)      # energy-only calls
    assert b.hills == [] and b.evaluations == 0


def test_well_tempered_hills_shrink_with_the_bias(system):
    from ehbackend.p_methods.metadynamics import MetadynamicsBias, DistanceCV
    b = MetadynamicsBias(DistanceCV(1, 4), sigma=0.2, height=2.0, pace=1, temperature=300.0, bias_factor=10.0)
    b.centres, b.heights = [2.0], [2.0]
    b._deposit(1, 2.0, energy=b.potential(2.0)[0])
    first = b.hills[-1][3]
    b._deposit(2, 2.0, energy=50.0)
    assert b.hills[-1][3] < first < 2.0


def test_free_energy_is_minus_bias_scaled_for_well_tempered(system):
    from ehbackend.p_methods.metadynamics import MetadynamicsBias, DistanceCV
    b = MetadynamicsBias(DistanceCV(1, 4), sigma=0.2, height=1.0, pace=1, temperature=300.0, bias_factor=4.0)
    b.centres, b.heights = [2.0], [1.0]
    grid = np.array([1.5, 2.0, 2.5])
    F = b.free_energy(grid)
    V = np.array([b.potential(s)[0] for s in grid])
    # . F = -(gamma / (gamma - 1)) V up to a constant: 4/3 for gamma = 4
    assert np.allclose(np.diff(F), -(4.0 / 3.0) * np.diff(V), atol=1e-9)


def test_bias_factor_must_exceed_one(system):
    from ehbackend.p_methods.metadynamics import MetadynamicsBias, DistanceCV
    for gamma in (1.0, 0.5):
        with pytest.raises(ValueError):
            MetadynamicsBias(DistanceCV(1, 4), sigma=0.1, height=1.0, pace=1, temperature=300.0,
                             bias_factor=gamma)
    b = MetadynamicsBias(DistanceCV(1, 4), sigma=0.1, height=1.0, pace=1, temperature=300.0, bias_factor=None)
    assert b.gamma is None                       # standard metadynamics still allowed


def test_dihedral_distance_is_periodic(system):
    from ehbackend.p_methods.metadynamics import MetadynamicsBias, DihedralCV
    b = MetadynamicsBias(DihedralCV(0, 1, 2, 3), sigma=0.1, height=1.0, pace=1, temperature=300.0)
    b.centres, b.heights = [math.pi - 0.01], [1.0]
    across = -math.pi + 0.01                 # . 0.02 rad away from the hill, through the boundary
    assert b.potential(across)[0] == pytest.approx(np.exp(-0.02 ** 2 / (2 * 0.1 ** 2)), rel=1e-9)


# ----------------------------------------------------------------- MD runs
def _run(system, tmp_path, name, **kw):
    from ehbackend.p_methods.metadynamics import MetadynamicsRun
    params = {"system": system, "folder": str(tmp_path), "trajectory_name": name,
              "trajectory_format": ".ptGeo", "trajectory_frequency": 10 ** 6,
              "logfile": str(tmp_path / (name + ".log")), "steps": 500, "timeStep": 0.001,
              "temperature": 300.0, "temperatureStart": 300.0, "collisionFrequency": 25.0,
              "logFrequency": 250, "seed": 7, "integrator": "Langevin",
              "bias_cv": "distance", "bias_atoms": (1, 4), "bias_sigma": 0.08, "bias_height": 1.5,
              "bias_pace": 25, "bias_factor": None}
    params.update(kw)
    system.e_id, system.e_tag, system.e_step_counter = 0, "m", 0
    return MetadynamicsRun().run(params), tmp_path / name


def test_metadynamics_widens_the_distance_range_against_plain_md(system, tmp_path):
    plain, _ = _run(system, tmp_path, "plain", steps=6000, bias_height=0.0)
    metad, _ = _run(system, tmp_path, "metad", steps=6000, bias_height=1.5, bias_factor=8.0)
    s_plain = np.array([h[1] for h in plain.hills])
    s_metad = np.array([h[1] for h in metad.hills])
    assert s_metad.std() > 1.5 * s_plain.std()


@pytest.mark.parametrize("cv, atoms, sigma", [("angle", (0, 1, 2), 3.0), ("dihedral", (0, 1, 2, 3), 10.0)])
def test_angle_and_dihedral_runs_write_degrees(system, tmp_path, cv, atoms, sigma):
    bias, folder = _run(system, tmp_path, cv, steps=500, bias_cv=cv, bias_atoms=atoms, bias_sigma=sigma,
                        bias_height=1.0, bias_pace=25)
    assert len(bias.hills) == 20                # . hills at steps 25, 50, ..., 500
    lines = open(folder / "hills.dat").read().splitlines()
    assert "deg" in lines[0]
    values = np.loadtxt(folder / "hills.dat", comments="#")[:, 1]
    assert np.all(np.abs(values) <= 180.0 + 1e-6)
    assert os.path.isfile(folder / "fes.dat")
    fes = np.loadtxt(folder / "fes.dat", comments="#")
    assert fes[:, 1].min() == pytest.approx(0.0)


def test_registration_in_the_remote_runner(system):
    from ehbackend.pDynamo2EasyHybrid.remote_mixin import REMOTE_TYPES
    from remote.runner import _simulation_classes
    assert "Metadynamics" in REMOTE_TYPES
    assert _simulation_classes()["Metadynamics"].__name__ == "MetadynamicsRun"
