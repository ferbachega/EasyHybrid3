#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: FENEB (free-energy nudged elastic band)
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program; if not, write to the Free Software
#  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
#  MA 02110-1301, USA.
#
#  Maintainer:
#      Fernando Bachega <ferbachega@gmail.com> or <easyhybrid3@gmail.com>
#
#  Description:
#      Runs the vanilla-pDynamo3 add-on addOns.pyFENEB (Semelak, Zeida,
#      Foglia & Estrin, JCTC 2023, DOI 10.1021/acs.jctc.3c00366): a band of
#      images relaxed on the FREE-ENERGY surface, each image's driving
#      force coming from a short restrained-MD mean-force sample, instead
#      of an energy gradient as in Nudged_Elastic_Band (chain_of_states.py).
#      RC1/RC2 here are the exact same dicts Umbrella_Sampling and the
#      scan tools already build (from the GUI's ReactionCoordinateBox /
#      AdvancedReactionCoordinateBox, or from AutomationAPI._rc()); this
#      module only translates them into addOns.pyFENEB.FENEBCoordinate
#      objects and an initial band, the same windowing Umbrella_Sampling
#      itself uses (target_i = dminimum + dincre*i).
#
import os
import shutil
import sys

import numpy
from pprint import pprint

from pBabel      import *
from pCore       import *
from pMolecule   import *
from pSimulation import *

from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize, FENEB_OptimizeEndpoint, LoadResume, MalbeccStepRule, PaperStepRule

# . "text": the paper's 5/2.5 kcal/(mol A) step thresholds; "code": the authors' Fortran smartstep.
_STEP_RULES = { "text": PaperStepRule, "code": MalbeccStepRule }
from ehbackend.p_methods._common import get_hamiltonian, qc_worker_scratch_directory

_EXTERNAL_QC_ENGINES = ("DFTB QC Model", "ORCA QC Model", "XTB QC Model", "external")


def _feneb_worker_setup(imageSystem, image):
    """ FENEB_Optimize's generic per-image "workerSetup" hook (see its own
    docstring): isolates an external QC engine's scratch files per image,
    the same way surface_scan.py's own parallel workers already do (see
    qc_worker_scratch_directory's docstring) -- a no-op for systems with no
    QC model, or an internal (non-external-process) one. Must be a
    module-level function: FENEB_Optimize may pass it through
    multiprocessing.Pool, which needs to pickle it by reference. """
    hamiltonian = get_hamiltonian(imageSystem)
    if hamiltonian not in _EXTERNAL_QC_ENGINES:
        return
    workerScratch = qc_worker_scratch_directory(imageSystem, image)
    if workerScratch is None:
        return
    try:
        imageSystem.qcState.DeterminePaths(workerScratch)
    except Exception:
        pass


class FENEBRun:
    """ Class doc """

    def __init__(self):
        """ Class initialiser """
        pass

    def _coordinate(self, label, rc, system=None):
        """ Build one FENEBCoordinate from an RC1/RC2 dict -- the same shape
        Umbrella_Sampling/scan already use, from either the simple
        ReactionCoordinateBox ("rc_type"/"ATOMS") or the advanced
        AdvancedReactionCoordinateBox ("RC": [[name1,idx1,name2,idx2,weight,dist],...]).

        `system` is only needed (and used) for rc_type "cartesian_tether"
        (see below); every other type ignores it. """
        forceConstant = float(rc["force_constant"])
        referenceValue = float(rc["dminimum"])

        # . Advanced box: an explicit weighted-distance list.
        if rc.get("RC"):
            distances = [ (int(a1), int(a2), float(weight)) for (_n1, a1, _n2, a2, weight, _dist) in rc["RC"] ]
            return FENEBCoordinate.MultipleDistance(label, distances, forceConstant, referenceValue=referenceValue)

        rcType = rc.get("rc_type")
        atoms  = rc["ATOMS"]
        if rcType == "simple_distance":
            return FENEBCoordinate.Distance(label, atoms[0], atoms[1], forceConstant, referenceValue=referenceValue)
        elif rcType == "dihedral":
            return FENEBCoordinate.Dihedral(label, atoms[0], atoms[1], atoms[2], atoms[3],
                                             forceConstant, referenceValue=referenceValue)
        elif rcType == "multiple_distance":
            # . sigma_pk1pk3 * d(atom1,atom2) + sigma_pk3pk1 * d(atom2,atom3) -- same
            # . convention as AutomationAPI._rc()/umbrella_sampling.py's own RC1/RC2.
            s13 = float(rc.get("sigma_pk1pk3", 1.0))
            s31 = float(rc.get("sigma_pk3pk1", -1.0))
            distances = [ (atoms[0], atoms[1], s13), (atoms[1], atoms[2], s31) ]
            return FENEBCoordinate.MultipleDistance(label, distances, forceConstant, referenceValue=referenceValue)
        elif rcType == "multiple_distance*4atoms":
            # . d(atom1,atom2) - d(atom3,atom4).
            distances = [ (atoms[0], atoms[1], 1.0), (atoms[2], atoms[3], -1.0) ]
            return FENEBCoordinate.MultipleDistance(label, distances, forceConstant, referenceValue=referenceValue)
        elif rcType == "cartesian_tether":
            # . The paper's (Semelak et al. 2023) own literal RCS: the raw
            # . Cartesian coordinates of `atoms` themselves, not a derived
            # . scalar collective variable -- see FENEBCoordinate.MultipleTether's
            # . own docstring. Only input_type 1 ("From Trajectory") or 3
            # . ("Reactant / Product") make sense with this: both supply a
            # . real per-image starting/target structure for every image
            # . (read via ValueFromCoordinates in _band_from_trajectory
            # . below), unlike input_type 0 ("From Coordinates"), whose
            # . "dminimum + i*dincre" schedule has no meaning for a raw
            # . atomic position. `rc["REFERENCE"]` (optional) is this
            # . coordinate's own TEMPLATE reference structure (see
            # . FENEBCoordinate.Dedv's own docstring for why this template
            # . is never read back, only its force constant) -- defaults to
            # . `system`'s own current coordinates, since the only use of
            # . this template outside Dedv's "ignored" shortcut is to satisfy
            # . RestraintMultipleTether's own constructor; it is not
            # . involved at all in what the band's images actually are.
            reference = rc.get("REFERENCE")
            if reference is None:
                if system is None:
                    raise ValueError("cartesian_tether needs either rc['REFERENCE'] or a system to default it from.")
                reference = system.coordinates3
            return FENEBCoordinate.MultipleTether(label, atoms, forceConstant, reference)
        raise ValueError("Unsupported FENEB reaction-coordinate type: {}".format(rcType))

    def _write_parameters(self, parameters, logfile):
        """ Append a pprint of `parameters` to `logfile` -- the exact same
        mechanism Umbrella_Sampling.write_parameters() uses, so the
        Umbrella Sampling Browser's own read_parameters() (which scans
        output.log for that dict) also works on a FENEB run's output.log:
        it reads temperature and the .ptRes/.ptGeo save frequencies from
        parameters['MD_parm'] -- same keys Umbrella Sampling's own window
        writes there. """
        with open(logfile, "a") as handle:
            sys.stdout = handle
            pprint(parameters)
            sys.stdout = sys.__stdout__

    def _band_from_trajectory(self, coordinates, path, system):
        """ One starting Coordinates3 per frame of an existing ".ptGeo"
        trajectory (a prior scan/NEB output, an imported/picked structure
        set, or one just generated by GrowingStringInitialPath below) ->
        (images, initialCoordinates), each coordinate's reference value
        read directly off that frame's own geometry -- same convention as
        umbrella_sampling.py's "From Trajectory"/"From Multi-frame Object"
        windows ("restrain AT this window's own already-generated value"). """
        # . The folder holds frame<i>.pkl files (the layout of the "ptGeo" trajectory). Its
        # . name does not matter: the format is given, not read from the extension (the
        # . "From Multi-frame Object" folder is "<name>_input_frames", with no ".ptGeo").
        path = str(path).rstrip("/\\")
        if not os.path.isfile(os.path.join(path, "frame0.pkl")):
            raise ValueError("\"{}\" is not a folder of trajectory frames (no frame0.pkl inside).".format(
                os.path.basename(path)))
        trajectory = ImportTrajectory(path, system, format="ptGeo")
        images, initialCoordinates = [], []
        for i in range(len(trajectory)):
            frame = trajectory.ReadFrame(frame=i)
            coords3 = frame[0] if isinstance(frame, tuple) else frame
            # . ValueFromCoordinates always returns a length-`dimension` list
            # . (1 for a scalar coordinate, 3*nAtoms for a MultipleTether one)
            # . -- flatten rather than nesting one list per coordinate.
            images.append([ v for coordinate in coordinates for v in coordinate.ValueFromCoordinates(coords3) ])
            initialCoordinates.append(coords3)
        return images, initialCoordinates

    def _optimize_endpoint(self, parameters, system, label, coordinates3, log):
        """ Free-energy minimization of one band extreme (Semelak et al.
        2023, section 2.2.2) with the same RC definitions but the
        endpoint force constant(s). Returns (mean RCS vector, last MD frame). """
        kEnd = parameters.get("endpoint_force_constant")
        endCoordinates = []
        for name in ("RC1", "RC2"):
            rc = parameters.get(name)
            if not rc:
                continue
            rc = dict(rc)
            if kEnd:
                rc["force_constant"] = float(kEnd)
            if rc.get("rc_type") == "cartesian_tether":
                rc["REFERENCE"] = coordinates3
            endCoordinates.append(self._coordinate(name, rc, system=system))
        start = [ v for c in endCoordinates for v in c.ValueFromCoordinates(coordinates3) ]
        work  = Clone(system)
        work.DefineRestraintModel(None)
        work.coordinates3 = Clone(coordinates3)
        result = FENEB_OptimizeEndpoint(work, endCoordinates, start, startCoordinates=coordinates3,
                    seed=parameters.get("seed"), endpointIndex=int(label == "product"),
                    forceMetric=parameters.get("forceMetric") or "atom_rms",
                    stepRule=_STEP_RULES[parameters.get("stepRule", "text")],
                    maxIterations      = int(parameters.get("endpoint_max_iterations", 50)),
                    equilibrationSteps = int(parameters["equilibrationSteps"]),
                    productionSteps    = int(parameters.get("endpoint_production_steps", parameters["productionSteps"])),
                    timeStep           = float(parameters["timeStep"]),
                    temperature        = float(parameters["temperature"]),
                    collisionFrequency = float(parameters["collisionFrequency"]),
                    **({} if parameters.get("removeRotationTranslation", True) else {"removeRotationTranslation": False}),
                    forceTolerance     = float(parameters.get("endpoint_force_tolerance", 10.46)),
                    log=log)
        log.Paragraph("FENEB extreme {}: converged = {} after {} iteration(s).".format(
            label, result["converged"], len(result["history"])))
        return result["reference"], result["coordinates3"]

    def _band_linear_rcs(self, coordinates, nImages, zR, zP, reactantCoordinates3, zM=None):
        """ The paper's (bandbuilder) initial band: the RCS vector is
        interpolated linearly between the two extremes (two segments through
        an intermediate point placed at image (N+1)//2 when zM is given);
        every image starts from the reactant structure, with the atoms of a
        cartesian_tether coordinate moved to their interpolated positions
        (scalar coordinates leave the structure unchanged -- the restrained
        MD drags it to its target). No alignment. """
        zR, zP = numpy.array(zR, dtype=float), numpy.array(zP, dtype=float)
        periods = numpy.array([ (p if p else 0.0) for c in coordinates for p in [c.period] * c.dimension ])
        def wrap(d):
            m = periods > 0.0
            d = d.copy(); d[m] = (d[m] + 0.5 * periods[m]) % periods[m] - 0.5 * periods[m]
            return d
        anchors = [ (0, zR) ]
        if zM is not None:
            anchors.append(((nImages + 1) // 2 - 1, numpy.array(zM, dtype=float)))
        anchors.append((nImages - 1, zP))
        images = []
        for i in range(nImages):
            for (i0, z0), (i1, z1) in zip(anchors[:-1], anchors[1:]):
                if i0 <= i <= i1:
                    t = (i - i0) / float(i1 - i0)
                    images.append((z0 + t * wrap(z1 - z0)).tolist())
                    break
        initialCoordinates = []
        for z in images:
            c3 = Clone(reactantCoordinates3)
            offset = 0
            for coordinate in coordinates:
                if coordinate.dimension > 1:
                    for j, atom in enumerate(coordinate.atomIndices):
                        for k in range(3):
                            c3[atom, k] = float(z[offset + 3 * j + k])
                offset += coordinate.dimension
            initialCoordinates.append(c3)
        return images, initialCoordinates

    def _resume(self, parameters):
        """ "Continue a previous run": every setting that defines the band (reaction coordinates,
        images, sampling, optimizer) is read from <resume_folder>/feneb.restart; maxIterations
        (additional iterations), forceTolerance, displacementTolerance, the number of processes and
        the trajectory output options come from `parameters`. """
        system    = parameters["system"]
        previous  = parameters["resume_folder"]
        restart   = os.path.join(previous, "feneb.restart")
        if not os.path.isfile(restart):
            raise ValueError("{} has no feneb.restart: there is nothing to continue.".format(previous))
        coordinates, options, info = LoadResume(restart)
        numbers = tuple(a.atomicNumber for a in system.atoms)
        if numbers != info["atomicNumbers"]:
            raise ValueError("The active system ({} atoms) is not the one of the run to continue ({} atoms or other "
                             "elements).".format(len(numbers), len(info["atomicNumbers"])))
        directory = os.path.join(parameters["folder"], parameters["trajectory_name"])
        os.makedirs(directory, exist_ok=True)
        logPath = os.path.join(directory, "output.log")
        if os.path.abspath(directory) == os.path.abspath(previous) and os.path.exists(logPath):
            # . keep the log of the earlier iterations
            k = 1
            while os.path.exists(os.path.join(directory, "output_{}.log".format(k))): k += 1
            os.rename(logPath, os.path.join(directory, "output_{}.log".format(k)))
        # . carry the iteration history along, so the analysis shows the whole run
        history = os.path.join(previous, "feneb_history.jsonl")
        newHistory = os.path.join(directory, "feneb_history.jsonl")
        if os.path.exists(history) and os.path.abspath(history) != os.path.abspath(newHistory):
            shutil.copyfile(history, newHistory)
        parameters["logfile"] = logPath
        log = TextLogFileWriter.WithOptions(path=logPath)
        log.Header()
        system.Summary(log=log)
        log.Paragraph("Continuing the FENEB run of {} after iteration {:d}.".format(previous, info["iteration"]))
        report = FENEB_Optimize(
            system, coordinates, None,
            maxIterations                   = int(parameters["maxIterations"]),
            forceTolerance                  = float(parameters["forceTolerance"]),
            displacementTolerance           = parameters.get("displacementTolerance"),
            resumeFrom                      = restart,
            restartFile                     = os.path.join(directory, "feneb.restart"),
            trajectoryDirectory             = directory,
            writeTrajectoriesEveryIteration = bool(parameters.get("writeTrajectoriesEveryIteration", False)),
            ptResFrequency                  = int(parameters.get("ptResFrequency", 1)),
            ptGeoFrequency                  = int(parameters.get("ptGeoFrequency", 100)),
            writeGeometryTrajectory         = bool(parameters.get("writeGeometryTrajectory", True)),
            numberOfProcesses               = int(parameters.get("NmaxThreads", 1)),
            workerSetup                     = _feneb_worker_setup,
            log                             = log,
            **options)
        if not report["converged"]:
            parameters["warning"] = "FENEB did not converge within the given number of iterations."
        log.Footer()
        log.Close()
        parameters["MD_parm"] = {
            "temperature"                   : float(options["temperature"]),
            "trajectory_frequency_dc_ptRes" : int(parameters.get("ptResFrequency", 1)),
            "trajectory_frequency_dc_ptGeo" : int(parameters.get("ptGeoFrequency", 100)),
        }
        self._write_parameters(parameters, logPath)

    def run(self, parameters):
        """ Function doc """
        if parameters.get("resume_folder"):
            return self._resume(parameters)
        system = parameters["system"]

        trajectoryDirectory = os.path.join(parameters["folder"], parameters["trajectory_name"])
        if not os.path.exists(trajectoryDirectory):
            os.makedirs(trajectoryDirectory)
        logPath = os.path.join(trajectoryDirectory, "output.log")
        parameters["logfile"] = logPath

        log = TextLogFileWriter.WithOptions(path=logPath)
        log.Header()
        system.Summary(log=log)

        # . Exported scripts (Export Script dialog) pass coordinates as .pkl paths.
        for key in ("reac_coordinates", "prod_coordinates", "mid_coordinates"):
            if isinstance(parameters.get(key), str):
                parameters[key] = ImportCoordinates3(parameters[key])
        if getattr(system, "coordinates3", None) is None:
            # . e.g. a system read from a topology file only: the template
            # . reference of a cartesian_tether coordinate needs coordinates.
            for key in ("reac_coordinates", "prod_coordinates"):
                if parameters.get(key) is not None:
                    system.coordinates3 = Clone(parameters[key])
                    break
        coordinates = [ self._coordinate("RC1", parameters["RC1"], system=system) ]
        if parameters.get("RC2"):
            coordinates.append(self._coordinate("RC2", parameters["RC2"], system=system))

        if parameters.get("seed") is None and not parameters.get("resumeFrom"):
            parameters["seed"] = numpy.random.SeedSequence().entropy
        inputType = parameters.get("input_type", 0)
        initialCoordinates = None
        if not parameters.get("resumeFrom") and inputType == 0 and any(c.dimension > 1 for c in coordinates):
            raise ValueError("A Cartesian (cartesian_tether) reaction coordinate space needs real per-image "
                             "structures: use \"From Trajectory\", \"From Multi-frame Object\" or "
                             "\"Reactant / Product\", not \"From Coordinates\".")

        if parameters.get("resumeFrom"):
            images = None
        elif inputType == 1:
            # . "From Trajectory": an existing folder of frames (a prior
            # . scan/NEB output, or one the window wrote from a picked
            # . multi-frame object) -- one image per frame.
            images, initialCoordinates = self._band_from_trajectory(
                coordinates, parameters["source_folder"], system)

        elif inputType == 3:
            # . "Reactant / Product". Optionally free-energy-optimize the two
            # . extremes first (paper section 2.2.2), then build the initial
            # . band either with pDynamo3's growing-string interpolation (all
            # . atoms, as Nudged_Elastic_Band does) or the paper's own linear
            # . interpolation of the RCS only ("linear_rcs").
            nImages     = int(parameters["numberOfImages"])
            reactant    = parameters["reac_coordinates"]
            product     = parameters["prod_coordinates"]
            middle      = parameters.get("mid_coordinates")
            zR = [ v for c in coordinates for v in c.ValueFromCoordinates(reactant) ]
            zP = [ v for c in coordinates for v in c.ValueFromCoordinates(product) ]
            if parameters.get("optimize_endpoints"):
                zR, reactant = self._optimize_endpoint(parameters, system, "reactant", reactant, log)
                zP, product  = self._optimize_endpoint(parameters, system, "product",  product,  log)
            if parameters.get("band_interpolation", "growing_string") == "linear_rcs":
                zM = [ v for c in coordinates for v in c.ValueFromCoordinates(middle) ] if middle is not None else None
                images, initialCoordinates = self._band_linear_rcs(coordinates, nImages, zR, zP, reactant, zM=zM)
                carrier = Clone(system)
                trajectory = ExportTrajectory(os.path.join(trajectoryDirectory, "initial_band.ptGeo"), carrier, log=None)
                trajectory.WriteHeader()
                for c3 in initialCoordinates:
                    trajectory.owner.coordinates3 = c3
                    trajectory.WriteOwnerData()
                trajectory.WriteFooter(); trajectory.Close()
            else:
                initialBandPath = os.path.join(trajectoryDirectory, "initial_band.ptGeo")
                GrowingStringInitialPath(system, nImages, reactant, product, initialBandPath, log=None)
                images, initialCoordinates = self._band_from_trajectory(coordinates, initialBandPath, system)
                if parameters.get("optimize_endpoints"):
                    images[0], images[-1] = list(zR), list(zP)

        else:
            # . "From Coordinates" (default): one structure, a manually
            # . typed dminimum/dincre/nsteps range per coordinate.
            nImages = int(parameters["RC1"]["nsteps"])
            images  = [ [ parameters["RC1"]["dminimum"] + i * parameters["RC1"]["dincre"] ]
                        for i in range(nImages) ]
            if parameters.get("RC2"):
                for i, row in enumerate(images):
                    row.append(parameters["RC2"]["dminimum"] + i * parameters["RC2"]["dincre"])

        report = FENEB_Optimize(
            system, coordinates, images, initialCoordinates=initialCoordinates,
            maxIterations                   = int(parameters["maxIterations"]),
            equilibrationSteps              = int(parameters["equilibrationSteps"]),
            productionSteps                 = int(parameters["productionSteps"]),
            timeStep                        = float(parameters["timeStep"]),
            temperature                     = float(parameters["temperature"]),
            collisionFrequency              = float(parameters["collisionFrequency"]),
            **({} if parameters.get("removeRotationTranslation", True) else {"removeRotationTranslation": False}),
            springForceConstant             = float(parameters["springForceConstant"]),
            forceTolerance                  = float(parameters["forceTolerance"]),
            spacingTolerance                = float(parameters.get("spacingTolerance", 0.0001)),
            spacingIterations               = int(parameters.get("spacingIterations", 1000)),
            seed                            = parameters.get("seed"),
            forceMetric                     = parameters.get("forceMetric"),
            alignImages                     = bool(parameters.get("alignImages", False)),
            projection                      = parameters.get("projection", "full"),
            stepRule                        = _STEP_RULES[parameters.get("stepRule", "text")],
            resumeFrom                      = parameters.get("resumeFrom"),
            restartFile                     = os.path.join(trajectoryDirectory, "feneb.restart"),
            trajectoryDirectory             = trajectoryDirectory,
            writeTrajectoriesEveryIteration = bool(parameters.get("writeTrajectoriesEveryIteration", False)),
            ptResFrequency                  = int(parameters.get("ptResFrequency", 1)),
            ptGeoFrequency                  = int(parameters.get("ptGeoFrequency", 100)),
            writeGeometryTrajectory         = bool(parameters.get("writeGeometryTrajectory", True)),
            numberOfProcesses               = int(parameters.get("NmaxThreads", 1)),
            workerSetup                     = _feneb_worker_setup,
            # . e.g. {"maximumStep": 0.02} (Angstrom, cartesian_tether) or
            # . {"maximumStep": 3.0} (degrees, dihedral) -- see FENEB_Optimize.
            fireOptions                     = parameters.get("fireOptions"),
            tangent                         = parameters.get("tangent"),
            convergenceWindow               = int(parameters.get("convergenceWindow", 1)),
            displacementTolerance           = parameters.get("displacementTolerance"),
            profileAveragingIterations      = int(parameters.get("profileAveragingIterations", 10)),
            bandScheme                      = parameters.get("bandScheme", "redistribute"),
            optimizer                       = parameters.get("optimizer", "fire"),
            log                             = log)

        if not report["converged"]:
            parameters["warning"] = "FENEB did not converge within the given number of iterations."

        log.Footer()
        log.Close()

        # . Umbrella Sampling Browser compatibility (see _write_parameters
        # . above): the same "MD_parm" sub-dict shape its own window writes.
        # . Appended only after log.Footer()/.Close() -- TextLogFileWriter
        # . opens its own file handle "w" and tracks its OWN write position
        # . independently of this append, so writing here any earlier (while
        # . `log` could still write more, e.g. before FENEB_Optimize's own
        # . iteration Paragraph() calls) gets silently overwritten/clobbered
        # . once `log` resumes writing -- found live while testing this.
        parameters["MD_parm"] = {
            "temperature"                   : float(parameters["temperature"]),
            "trajectory_frequency_dc_ptRes" : int(parameters.get("ptResFrequency", 1)),
            "trajectory_frequency_dc_ptGeo" : int(parameters.get("ptGeoFrequency", 100)),
        }
        self._write_parameters(parameters, logPath)
