#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: metadynamics (Gaussian hills on a collective variable, deposited during a Langevin MD)
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description:
#      Metadynamics on one collective variable (CV). The CVs are:
#
#        distance            two atoms                               (A)
#        angle               angle at the middle of three atoms      (degrees)
#        dihedral            four atoms, periodic                    (degrees)
#        com_distance        distance between the centres of mass of two groups (A)
#        distance_difference d(a,b) - d(c,d)  (bond breaking / forming)  (A)
#        coordination        sum of switching functions between two groups   (dimensionless)
#        gyration            radius of gyration of a group           (A)
#        axis_distance       projection of the distance a->b on x, y or z    (A)
#        rmsd                RMSD of a group to the start of the run, after superposition (A)
#
#      A Gaussian hill is added to the bias every `pace` steps at the current value of the CV.
#      The bias is a restraint term of the system (RestraintModel), so the forces of the hills act
#      in the normal MD. Every CV returns its value and the gradient as a list of (atom, vector):
#      dCV/dx_atom = vector. The bias applies dV/dCV to each of them (chain rule).
#
#      Internally the CV is in its own units (A, radians, or dimensionless). The user gives sigma and
#      reads the output in the units of the CV (see CV.scale and CV.unit).
#
#      Periodic CVs (dihedral): the distance from a hill is taken as the minimum image, in [-pi, pi).
#
#      Well-tempered metadynamics (bias_factor > 1): each new hill is scaled by
#      exp(-V(s)/(kT (gamma - 1))), so the bias grows more slowly where it is already high.
#
#      Outputs in <folder>/<name>/:
#        hills.dat   step, CV (user units), bias at the CV (kJ/mol), hill height (kJ/mol)
#        fes.dat     CV (user units), free energy estimate (kJ/mol), minimum = 0
#        the MD trajectory and output.log (as a Molecular Dynamics run)
#
#      The free energy is -V(s) for standard metadynamics, and -(gamma/(gamma-1)) V(s)
#      for well-tempered metadynamics.
#
import math
import os
import numpy as np

from pCore import Clone
from pMolecule import RestraintModel
from pMolecule.Restraint import Restraint
from pScientific.Geometry3 import Vector3

R_KJ = 0.0083144626
DEG = math.pi / 180.0


def _vector(x, y, z):
    return Vector3.WithValues(float(x), float(y), float(z))


def _weights(group, masses):
    """ Normalised weights of a group: masses (mass weighting) or equal weights. """
    if masses is None:
        return [1.0 / len(group)] * len(group)
    m = [float(masses[i]) for i in group]
    total = sum(m)
    return [x / total for x in m]


def _sum_displacements(coordinates3, atoms, weights, ref):
    """ Sum of w_k (x_k - x_ref) over the atoms, as a vector (an empty list gives None). """
    total = None
    for k, w in zip(atoms, weights):
        term = coordinates3.Displacement(k, ref)
        if total is None:
            term.Scale(w)
            total = term
        else:
            total.Add(term, scale=w)
    return total


class DistanceCV:
    """ Distance between two atoms, in A. """
    name = "distance"
    unit = "A"
    scale = 1.0
    periodic = False
    nonnegative = True

    def __init__(self, atom1, atom2):
        self.points = (int(atom1), int(atom2))

    def evaluate(self, coordinates3, want_gradients=True):
        p1, p2 = self.points
        v12 = coordinates3.Displacement(p1, p2)
        r12 = v12.Norm2()
        if not want_gradients:
            return r12, []
        g1 = Clone(v12); g1.Scale(1.0 / r12)
        g2 = Clone(g1); g2.Scale(-1.0)
        return r12, [(p1, g1), (p2, g2)]


class AngleCV:
    """ Angle at the middle atom (atom 2), in radians. Gradient as in RestraintAngleDotProduct. """
    name = "angle"
    unit = "deg"
    scale = DEG
    periodic = False
    nonnegative = True

    def __init__(self, atom1, atom2, atom3):
        self.points = (int(atom1), int(atom2), int(atom3))

    def evaluate(self, coordinates3, want_gradients=True):
        p1, p2, p3 = self.points
        a = coordinates3.Displacement(p1, p2)                      # x1 - x2
        b = coordinates3.Displacement(p3, p2)                      # x3 - x2
        ra, rb = a.Norm2(), b.Norm2()
        ua = Clone(a); ua.Scale(1.0 / ra)
        ub = Clone(b); ub.Scale(1.0 / rb)
        c = min(1.0, max(-1.0, ua.Dot(ub)))
        theta = math.acos(c)
        if not want_gradients:
            return theta, []
        sn = max(math.sqrt(1.0 - c * c), 1e-10)
        g1 = Clone(ub); g1.Add(ua, scale=-c); g1.Scale(-1.0 / (ra * sn))    # d theta / d x1
        g3 = Clone(ua); g3.Add(ub, scale=-c); g3.Scale(-1.0 / (rb * sn))    # d theta / d x3
        g2 = Clone(g1); g2.Add(g3, scale=1.0); g2.Scale(-1.0)               # d theta / d x2 (translation)
        return theta, [(p1, g1), (p2, g2), (p3, g3)]


class DihedralCV:
    """ Dihedral of four atoms, in radians, in (-pi, pi]. Gradient as in RestraintDihedral. """
    name = "dihedral"
    unit = "deg"
    scale = DEG
    periodic = True
    nonnegative = False

    def __init__(self, atom1, atom2, atom3, atom4):
        self.points = (int(atom1), int(atom2), int(atom3), int(atom4))

    def evaluate(self, coordinates3, want_gradients=True):
        p1, p2, p3, p4 = self.points
        v12 = coordinates3.Displacement(p1, p2)
        v32 = coordinates3.Displacement(p3, p2)
        v34 = coordinates3.Displacement(p3, p4)
        m = Clone(v12); m.Cross(v32)
        n = Clone(v32); n.Cross(v34)
        msize, nsize = m.Norm2(), n.Norm2()
        m.Scale(1.0 / msize)
        n.Scale(1.0 / nsize)
        dot = min(1.0, max(-1.0, m.Dot(n)))
        sgn = -1.0 if v12.Dot(n) < 0.0 else 1.0
        value = sgn * math.acos(dot)
        if not want_gradients:
            return value, []
        r32 = v32.Norm2()
        mS = Clone(m); mS.Scale(r32 / msize)          # d phi / d x1
        nS = Clone(n); nS.Scale(-r32 / nsize)         # d phi / d x4
        fact12 = v12.Dot(v32) / (r32 * r32)
        fact34 = v34.Dot(v32) / (r32 * r32)
        g2 = Clone(mS); g2.Scale(fact12 - 1.0); g2.Add(nS, scale=-fact34)    # d phi / d x2
        g3 = Clone(nS); g3.Scale(fact34 - 1.0); g3.Add(mS, scale=-fact12)    # d phi / d x3
        return value, [(p1, mS), (p2, g2), (p3, g3), (p4, nS)]


class CentreDistanceCV:
    """ Distance between the centres of mass of two groups, in A.

    c2 - c1 = sum_j w_j (x_j - x_r) - sum_i w_i (x_i - x_r) because the weights of each group sum to 1,
    so the reference atom x_r cancels and the vector is built with displacements only.
    """
    name = "com_distance"
    unit = "A"
    scale = 1.0
    periodic = False
    nonnegative = True

    def __init__(self, group1, group2, masses=None):
        self.groups = (list(group1), list(group2))
        self.weights = (_weights(self.groups[0], masses), _weights(self.groups[1], masses))

    def evaluate(self, coordinates3, want_gradients=True):
        (g1, g2), (w1, w2) = self.groups, self.weights
        ref = g1[0]
        d = _sum_displacements(coordinates3, g2, w2, ref)
        for i, w in zip(g1, w1):
            d.Add(coordinates3.Displacement(i, ref), scale=-w)
        s = d.Norm2()
        if not want_gradients or s <= 0.0:
            return s, []
        u = Clone(d); u.Scale(1.0 / s)
        contributions = []
        for j, w in zip(g2, w2):
            v = Clone(u); v.Scale(w); contributions.append((j, v))
        for i, w in zip(g1, w1):
            v = Clone(u); v.Scale(-w); contributions.append((i, v))
        return s, contributions


class DistanceDifferenceCV:
    """ d(a, b) - d(c, d), in A: a bond breaking or forming, or any difference of two distances. """
    name = "distance_difference"
    unit = "A"
    scale = 1.0
    periodic = False
    nonnegative = False

    def __init__(self, a, b, c, d):
        self.first = DistanceCV(a, b)
        self.second = DistanceCV(c, d)

    def evaluate(self, coordinates3, want_gradients=True):
        r1, c1 = self.first.evaluate(coordinates3, want_gradients)
        r2, c2 = self.second.evaluate(coordinates3, want_gradients)
        if not want_gradients:
            return r1 - r2, []
        contributions = list(c1)
        for atom, v in c2:
            neg = Clone(v); neg.Scale(-1.0)
            contributions.append((atom, neg))
        return r1 - r2, contributions


class CoordinationCV:
    """ Coordination number between two groups: sum over the pairs i in group 1, j in group 2 of

        s(r) = (1 - (r/r0)^n) / (1 - (r/r0)^m)

    which is about 1 for close pairs and goes to 0 beyond r0. Dimensionless. Pairs of the same atom are skipped.
    Cost grows with the product of the group sizes; the whole pair list is evaluated at every step.
    """
    name = "coordination"
    unit = ""
    scale = 1.0
    periodic = False
    nonnegative = True

    def __init__(self, group1, group2, r0=3.0, n=6, m=12):
        self.groups = (list(group1), list(group2))
        self.r0, self.n, self.m = float(r0), int(n), int(m)
        if self.r0 <= 0 or self.n < 1 or self.m <= self.n:
            raise ValueError("coordination needs r0 > 0, n >= 1 and m > n.")

    def _switch(self, r):
        x = r / self.r0
        if abs(1.0 - x ** self.m) < 1e-10:           # . x = 1: the limit of the ratio, nudged off the singular point
            x += 1e-8
        xn, xm = x ** self.n, x ** self.m
        f, g = 1.0 - xn, 1.0 - xm
        s = f / g
        ds_dx = (-self.n * x ** (self.n - 1) * g + self.m * x ** (self.m - 1) * f) / (g * g)
        return s, ds_dx / self.r0

    def evaluate(self, coordinates3, want_gradients=True):
        total = 0.0
        contributions = []
        for i in self.groups[0]:
            for j in self.groups[1]:
                if i == j:
                    continue
                d = coordinates3.Displacement(i, j)
                r = d.Norm2()
                if r <= 0.0:
                    continue
                s, ds_dr = self._switch(r)
                total += s
                if want_gradients:
                    u = Clone(d); u.Scale(ds_dr / r)
                    neg = Clone(u); neg.Scale(-1.0)
                    contributions.append((i, u))
                    contributions.append((j, neg))
        return total, contributions


class GyrationCV:
    """ Radius of gyration of a group, in A: Rg^2 = sum_i w_i |x_i - c|^2, c the centre of mass.

    dRg/dx_i = w_i (x_i - c) / Rg (the terms through c vanish because sum_i w_i (x_i - c) = 0).
    """
    name = "gyration"
    unit = "A"
    scale = 1.0
    periodic = False
    nonnegative = True

    def __init__(self, group, masses=None):
        self.group = list(group)
        self.weights = _weights(self.group, masses)

    def evaluate(self, coordinates3, want_gradients=True):
        ref = self.group[0]
        cvec = _sum_displacements(coordinates3, self.group, self.weights, ref)   # c - x_ref
        rg2 = 0.0
        offsets = []
        for i, w in zip(self.group, self.weights):
            a = coordinates3.Displacement(i, ref)
            a.Add(cvec, scale=-1.0)                                          # x_i - c
            offsets.append(a)
            rg2 += w * a.Norm2() ** 2
        rg = math.sqrt(rg2)
        if not want_gradients or rg <= 0.0:
            return rg, []
        contributions = []
        for atom, a, w in zip(self.group, offsets, self.weights):
            v = Clone(a); v.Scale(w / rg)
            contributions.append((atom, v))
        return rg, contributions


class AxisDistanceCV:
    """ Projection of the distance a -> b on an axis (x, y or z), in A. Gradient: +e on a, -e on b. """
    name = "axis_distance"
    unit = "A"
    scale = 1.0
    periodic = False
    nonnegative = False
    AXES = {"x": (1.0, 0.0, 0.0), "y": (0.0, 1.0, 0.0), "z": (0.0, 0.0, 1.0)}

    def __init__(self, atom1, atom2, axis="z"):
        if axis not in self.AXES:
            raise ValueError("axis must be x, y or z.")
        self.points = (int(atom1), int(atom2))
        self.axis = axis
        self.e = self.AXES[axis]

    def evaluate(self, coordinates3, want_gradients=True):
        p1, p2 = self.points
        d = coordinates3.Displacement(p1, p2)
        e = _vector(*self.e)
        s = d.Dot(e)
        if not want_gradients:
            return s, []
        ea = _vector(*self.e)
        eb = _vector(*[-x for x in self.e])
        return s, [(p1, ea), (p2, eb)]


def kabsch_superpose(pc, q):
    """ Optimal rotation R of the centred reference q onto the centred positions pc, and the residuals
    pc - R q (one row per atom). The RMSD is the root mean square of the residuals. """
    U, _, Vt = np.linalg.svd(pc.T @ q)
    d = np.sign(np.linalg.det(U @ Vt)) or 1.0
    R = U @ np.diag([1.0, 1.0, d]) @ Vt
    return R, pc - q @ R.T


class RMSDCV:
    """ RMSD of a group to a reference (the coordinates at the start of the run), after the optimal
    superposition (Kabsch), in A. At the optimum the gradient of the rotation vanishes, so
    dRMSD/dx_i = (p_i - R q_i) / (N RMSD), with p, q centred and R the optimal rotation.
    """
    name = "rmsd"
    unit = "A"
    scale = 1.0
    periodic = False
    nonnegative = True

    def __init__(self, group, reference):
        self.group = list(group)
        ref = np.asarray(reference, dtype=float).reshape(-1, 3)
        if len(ref) != len(self.group):
            raise ValueError("rmsd: the reference has %d positions for %d atoms." % (len(ref), len(self.group)))
        self.ref_centre = ref.mean(axis=0)
        self.q = ref - self.ref_centre

    def evaluate(self, coordinates3, want_gradients=True):
        flat = np.array(list(coordinates3.RowIterator()), dtype=float).reshape(-1, 3)
        p = flat[self.group]
        pc = p - p.mean(axis=0)
        _, diff = kabsch_superpose(pc, self.q)
        n = len(self.group)
        rmsd = math.sqrt(float(np.sum(diff * diff)) / n)
        if not want_gradients or rmsd <= 0.0:
            return rmsd, []
        contributions = [(atom, _vector(*(diff[k] / (n * rmsd)))) for k, atom in enumerate(self.group)]
        return rmsd, contributions


# ---------------------------------------------------------------------------------------- factory
# . name -> (kind, number of atoms or groups, class name); kind: "atoms" (flat list) or "groups" (list of lists)
CV_SPECS = {
    "distance": ("atoms", 2),
    "angle": ("atoms", 3),
    "dihedral": ("atoms", 4),
    "distance_difference": ("atoms", 4),
    "axis_distance": ("atoms", 2),
    "com_distance": ("groups", 2),
    "coordination": ("groups", 2),
    "gyration": ("groups", 1),
    "rmsd": ("groups", 1),
}
CV_NAMES = tuple(CV_SPECS)


def normalise_cv_atoms(name, atoms):
    """ Checks the atoms of a CV and returns them as a flat list (atom CVs) or a list of lists (group CVs).

    A flat list is accepted for a single-group CV (gyration, rmsd): it is that one group.
    """
    if name not in CV_SPECS:
        raise ValueError("Unknown collective variable '%s' (%s)." % (name, ", ".join(CV_NAMES)))
    kind, count = CV_SPECS[name]
    if kind == "atoms":
        flat = [int(a) for a in atoms]
        if len(flat) != count:
            raise ValueError("%s needs %d atoms, got %d." % (name, count, len(flat)))
        return flat
    groups = [[int(a) for a in g] for g in atoms] if atoms and isinstance(atoms[0], (list, tuple)) else [[int(a) for a in atoms]]
    if len(groups) != count:
        raise ValueError("%s needs %d group(s) of atom indices, got %d." % (name, count, len(groups)))
    if any(not g for g in groups):
        raise ValueError("%s: a group has no atoms." % name)
    return groups


def make_cv(name, atoms, masses=None, coordinates=None, r0=3.0, n=6, m=12, axis="z"):
    """ The CV object for a name (CV_NAMES) and its atoms (0-based, see normalise_cv_atoms).

    masses: per-atom masses for the centre of mass CVs (equal weights when None).
    coordinates: N x 3 array of the start of the run, the reference of the rmsd CV.
    """
    atoms = normalise_cv_atoms(name, atoms)
    if name == "distance":
        return DistanceCV(*atoms)
    if name == "angle":
        return AngleCV(*atoms)
    if name == "dihedral":
        return DihedralCV(*atoms)
    if name == "distance_difference":
        return DistanceDifferenceCV(*atoms)
    if name == "axis_distance":
        return AxisDistanceCV(atoms[0], atoms[1], axis)
    if name == "com_distance":
        return CentreDistanceCV(atoms[0], atoms[1], masses)
    if name == "coordination":
        return CoordinationCV(atoms[0], atoms[1], r0, n, m)
    if name == "gyration":
        return GyrationCV(atoms[0], masses)
    if name == "rmsd":
        if coordinates is None:
            raise ValueError("rmsd needs the coordinates of the reference.")
        coords = np.asarray(coordinates, dtype=float).reshape(-1, 3)
        return RMSDCV(atoms[0], coords[atoms[0]])
    raise ValueError("Unknown collective variable '%s'." % name)


class MetadynamicsBias(Restraint):
    """ Sum of Gaussian hills on a collective variable (CV object above). """
    _classLabel = "Metadynamics"

    def __init__(self, cv, sigma, height, pace, temperature, bias_factor=None):
        self.cv = cv
        self.sigma = float(sigma)                 # . internal units of the CV
        self.height = float(height)
        self.pace = int(pace)
        self.kT = R_KJ * float(temperature)
        self.gamma = float(bias_factor) if bias_factor else None
        if self.gamma is not None and self.gamma <= 1.0:
            # . gamma = 1 divides by zero in the well-tempered height; gamma < 1 makes the hills grow.
            raise ValueError("bias_factor (gamma) must be greater than 1, got %g" % self.gamma)
        self.centres = []
        self.heights = []
        self.evaluations = 0          # . gradient evaluations = MD steps + 1
        self.hills = []               # . (step, cv in internal units, bias, height) of each deposited hill

    def _difference(self, s, centres):
        d = s - np.asarray(centres)
        if self.cv.periodic:
            period = 2.0 * math.pi
            d = d - period * np.round(d / period)
        return d

    def potential(self, s):
        """ Bias (kJ/mol) and its derivative with respect to the CV, at value s (internal units). """
        if not self.centres:
            return 0.0, 0.0
        d = self._difference(s, self.centres)
        g = np.asarray(self.heights) * np.exp(-d * d / (2.0 * self.sigma ** 2))
        return float(g.sum()), float(np.sum(-g * d) / self.sigma ** 2)

    def Energy(self, coordinates3, gradients3=None):
        s, vectors = self.cv.evaluate(coordinates3, want_gradients=gradients3 is not None)
        energy, dvds = self.potential(s)
        if gradients3 is not None:
            for atom, vector in vectors:
                gradients3.AddScaledRow(atom, dvds, vector)
            step = self.evaluations
            self.evaluations += 1
            if step > 0 and step % self.pace == 0:
                self._deposit(step, s, energy)
        return (energy, s)

    def _deposit(self, step, s, energy):
        height = self.height
        if self.gamma is not None:
            height *= np.exp(-energy / (self.kT * (self.gamma - 1.0)))
        self.centres.append(float(s))
        self.heights.append(float(height))
        self.hills.append((step, float(s), float(energy), float(height)))

    def free_energy(self, grid):
        """ Free-energy estimate on a grid of CV values (internal units), shifted to a minimum of 0. """
        V = np.array([self.potential(s)[0] for s in grid])
        F = -V if not self.gamma else -(self.gamma / (self.gamma - 1.0)) * V
        return F - F.min()


class MetadynamicsRun:
    """ Runs one Metadynamics job: a Langevin MD with the bias attached. """

    def run(self, parameters):
        from ehbackend.p_methods.molecular_dynamics import MolecularDynamics
        system = parameters["system"]
        name = parameters.get("bias_cv", "distance")
        options = parameters.get("bias_cv_options") or {}
        masses = [float(a.mass) for a in system.atoms]
        coordinates = np.array(list(system.coordinates3.RowIterator()), dtype=float).reshape(-1, 3)
        cv = make_cv(name, parameters["bias_atoms"], masses=masses, coordinates=coordinates,
                     r0=options.get("r0", 3.0), n=options.get("n", 6), m=options.get("m", 12),
                     axis=options.get("axis", "z"))
        sigma = float(parameters["bias_sigma"]) * cv.scale          # . user units -> internal
        bias = MetadynamicsBias(cv, sigma, parameters["bias_height"], parameters["bias_pace"],
                                parameters["temperature"], parameters.get("bias_factor"))
        model = RestraintModel()
        model["metadynamics"] = bias
        system.DefineRestraintModel(model)
        md = dict(parameters, simulation_type="Molecular_Dynamics", integrator="Langevin",
                  temperatureStart=parameters["temperature"], temperatureScaleOption="constant",
                  temperatureScaleFrequency=parameters.get("temperatureScaleFrequency", 10),
                  temperatureStop=None, pressureControl=False, pressure=None, pressureCoupling=None,
                  temperatureCoupling=None, restraints=None)
        try:
            MolecularDynamics().run(md)
        finally:
            system.DefineRestraintModel(None)
        self._write(parameters, bias)
        self._write_run_info(parameters, bias, masses)
        return bias

    @staticmethod
    def _write_run_info(parameters, bias, masses):
        """ run.json: what the analysis needs to read the run later (CV, atoms, units, trajectory, masses). """
        import json
        cv = bias.cv
        folder = os.path.join(parameters["folder"], parameters.get("trajectory_name") or "metadynamics")
        atoms = parameters["bias_atoms"]
        info = {"cv": cv.name, "unit": cv.unit, "scale": cv.scale, "periodic": cv.periodic,
                "nonnegative": cv.nonnegative,
                "atoms": [list(a) for a in atoms] if atoms and isinstance(atoms[0], (list, tuple)) else list(atoms),
                "cv_options": parameters.get("bias_cv_options") or {},
                "sigma": float(parameters["bias_sigma"]), "height": float(parameters["bias_height"]),
                "pace": int(parameters["bias_pace"]), "gamma": bias.gamma,
                "temperature": float(parameters["temperature"]), "time_step": float(parameters["timeStep"]),
                "steps": int(parameters["steps"]), "seed": parameters.get("seed"),
                "trajectory": os.path.join(parameters["folder"], (parameters.get("trajectory_name") or "metadynamics")
                                           + ".ptGeo"),
                "trajectory_frequency": int(parameters.get("trajectory_frequency") or 1),
                "masses": [float(m) for m in masses], "natoms": len(masses)}
        with open(os.path.join(folder, "run.json"), "w") as f:
            json.dump(info, f, indent=1)

    @staticmethod
    def _write(parameters, bias):
        cv = bias.cv
        unit = cv.unit or "-"
        folder = os.path.join(parameters["folder"], parameters.get("trajectory_name") or "metadynamics")
        os.makedirs(folder, exist_ok=True)
        with open(os.path.join(folder, "hills.dat"), "w") as f:
            f.write("# step  %s(%s)  bias(kJ/mol)  hill_height(kJ/mol)\n" % (cv.name, unit))
            for step, s, v, h in bias.hills:
                f.write("{:8d} {:12.5f} {:14.5f} {:14.5f}\n".format(step, s / cv.scale, v, h))
        if bias.hills:
            if cv.periodic:
                grid = np.linspace(-math.pi, math.pi, 360, endpoint=False)
            else:
                centres = [h[1] for h in bias.hills]
                lo = min(centres) - 3.0 * bias.sigma
                hi = max(centres) + 3.0 * bias.sigma
                if cv.nonnegative:
                    lo = max(lo, 0.0)
                grid = np.linspace(lo, hi, 400)
            F = bias.free_energy(grid)
            with open(os.path.join(folder, "fes.dat"), "w") as f:
                f.write("# %s(%s)  free_energy(kJ/mol)\n" % (cv.name, unit))
                for s, e in zip(grid, F):
                    f.write("{:12.5f} {:14.5f}\n".format(s / cv.scale, e))
