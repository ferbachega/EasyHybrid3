---
title: "Free-Energy Nudged Elastic Band in pDynamo3 and EasyHybrid: Implementation, Algorithmic Analysis, and QC/MM Case Studies"
journal: Journal of Computational Chemistry
status: revised draft (2026-12-01)
authors:
  - name: José Fernando Bachega
    affiliation: "Department of Pharmacosciences, Universidade Federal de Ciências da Saúde de Porto Alegre, Porto Alegre 90050-170 RS, Brazil"
    email: "ferbachega@ufcspa.edu.br"
    corresponding: true
  - name: Mariana Klein
    affiliation: "Universidade Federal de Ciências da Saúde de Porto Alegre, Porto Alegre 90050-170 RS, Brazil"
  - name: Jonathan A. Semelak
    affiliation: "Universidad de Buenos Aires, Facultad de Ciencias Exactas y Naturales, Departamento de Química Inorgánica, Analítica y Química Física, and CONICET-Universidad de Buenos Aires, Instituto de Química Física de los Materiales, Medio Ambiente y Energía (INQUIMAE), Ciudad Universitaria, Pabellón 2, C1428EHA Buenos Aires, Argentina"
  - name: Darío A. Estrin
    affiliation: "Universidad de Buenos Aires, Facultad de Ciencias Exactas y Naturales, Departamento de Química Inorgánica, Analítica y Química Física, and CONICET-Universidad de Buenos Aires, Instituto de Química Física de los Materiales, Medio Ambiente y Energía (INQUIMAE), Ciudad Universitaria, Pabellón 2, C1428EHA Buenos Aires, Argentina"
  - name: Martin J. Field
    affiliation: "Univ. Grenoble Alpes, CEA, CNRS, IBS, F-38000 Grenoble, France"
keywords: free-energy path; nudged elastic band; FENEB; restrained molecular dynamics; QC/MM; pDynamo3; EasyHybrid
---

# Abstract

The free-energy nudged elastic band (FENEB) method locates minimum free-energy pathways between two stable states of a molecular system at finite temperature. Each image along a discretized chain of states is guided by a thermodynamic mean force estimated from a short restrained molecular dynamics simulation, enabling continuous free-energy profiles to be recovered by line integration without multi-dimensional probability histogramming or explicit overlap matrices. Here, we report a comprehensive, open-source implementation of FENEB (`pyFENEB`) for the pDynamo3 molecular modeling framework, tightly integrated with the EasyHybrid graphical environment. The implementation supports Cartesian and internal-coordinate reaction spaces with periodic minimum-image wrapping, multiple tangent definitions (central, bisector, and Henkelman–Jónsson improved tangents), uncoupled arc-length redistribution and coupled elastic-band dynamics, an adapted Fast Inertial Relaxation Engine (FIRE) alongside the original steepest-descent heuristic rules, automatic Kabsch alignment to suppress rigid-body drift in non-periodic Cartesian bands, deterministic parallel sampling via per-image `SeedSequence` streams, atomic binary checkpointing for bit-for-bit restart, remote cluster execution, and an autocorrelation-corrected moving-block bootstrap analysis suite. Systematic comparison with the original formulation and reference Fortran code clarifies critical algorithmic distinctions—specifically per-atom versus full-space tangent projections, step-size thresholds, and rotational alignment—using cyclohexane ring inversion and alanine dipeptide conformational transitions as benchmarks. We further apply the method to two hybrid quantum-chemical/molecular mechanical (QC/MM) enzymatic transformations: the $S_\mathrm{N}2$ dehalogenation in haloalkane dehalogenase LinB (39-dimensional reaction coordinate space) and the coupled phosphoryl/proton transfer in β-phosphoglucomutase (192-dimensional reaction coordinate space). Finally, we derive practical, noise-aware convergence diagnostics rooted in thermodynamic sampling uncertainty, window-overlap metrics, and barrier stationarity tests for condensed-phase free-energy path calculations.

# 1. Introduction

Elucidating the reaction mechanisms and free-energy landscapes of chemical transformations in solution and within enzyme active sites is a central goal of computational chemistry.[1–4] While minimum energy paths (MEPs) on potential energy surfaces (PES) characterize stationary geometries and intrinsic electronic barriers, finite-temperature thermal fluctuations, vibrational and conformational entropy, and solvent or protein reorganization frequently shift transition-state ensembles, alter reaction topologies, and govern kinetic rates.[5–8]

Chain-of-states algorithms are standard tools for locating reaction pathways on potential energy surfaces.[9] In particular, the nudged elastic band (NEB) method of Jónsson and co-workers[10–12] discretizes a reaction path into a chain of replicated configurations (images) linked by fictitious harmonic springs. By projecting out the parallel component of the potential-energy gradient and the perpendicular component of the spring forces, NEB prevents images from sliding into the reactant and product basins while maintaining even path discretization. Henkelman and Jónsson refined the method with an asymmetric energy-weighted tangent that suppresses corner-cutting and artificial kinks on steep PES ridges,[11] and introduced the climbing-image NEB (CI-NEB) to converge directly onto first-order saddle points.[12] Related curve-evolution methods, notably the string method in Cartesian and collective-variable spaces,[13–15] provide complementary frameworks based on mean-force evolution and arc-length reparametrization.

Extending chain-of-states optimization to free-energy surfaces (FES) has motivated considerable methodological development.[16–18] Conventional enhanced-sampling approaches—such as umbrella sampling (US) coupled with the weighted histogram analysis method (WHAM)[19,20] or umbrella integration,[21,22] metadynamics,[23,24] and adaptive biasing force (ABF) methods[25]—typically rely on one or two predefined collective variables (CVs). When a chemical transformation involves concerted multi-atom rearrangements, coupled proton and heavy-atom transfers, or extensive active-site reorganization, constructing low-dimensional CVs free of hysteresis and orthogonal bottlenecks is challenging.[26,27] Moreover, histogram-based methods require overlapping probability distributions across the CV grid, incurring unfavorable scaling as dimensionality increases.[21,28]

To address these challenges, Semelak, Zeida, Foglia, and Estrin introduced the Free-Energy Nudged Elastic Band (FENEB) method.[29] FENEB retains the chain-of-states architecture of NEB but drives each image with a thermodynamic mean force obtained from short restrained molecular dynamics (MD) simulations in a designated reaction coordinate space (RCS). Because the free-energy profile along the converged band is evaluated by line integration of the mean forces along the one-dimensional path arc length, the method avoids multi-dimensional binning and histogram overlap matrices. Consequently, FENEB operates directly in high-dimensional RCSs—including the Cartesian coordinates of large active-site atom selections—with computational cost governed by per-image sampling rather than the dimensionality of the coordinate space.[29]

In this work, we present `pyFENEB`, an open-source FENEB add-on for the pDynamo3 library[30,31] fully integrated into the EasyHybrid interactive graphical interface.[32] Our implementation combines the original formulation with algorithmic extensions including adaptive FIRE band relaxation,[33] periodic wrapping for dihedral collective variables, automated Kabsch rigid-body alignment, deterministic parallel sampling, fault-tolerant checkpointing, and statistical convergence diagnostics employing Sokal autocorrelation analysis[34] and moving-block bootstrap confidence intervals. We benchmark `pyFENEB` against the reference Fortran implementation[29] and harmonic/analytical references on cyclohexane and alanine dipeptide, demonstrate its application to two full-scale QC/MM enzymatic systems (LinB and β-phosphoglucomutase), and establish noise-aware criteria for assessing convergence in finite-temperature path optimizations.

# 2. Theory and Methods

## 2.1 Reaction Coordinate Space and Image Discretization

Let $\mathbf{x} \in \mathbb{R}^{3N_\mathrm{atoms}}$ denote the full Cartesian coordinate vector of a molecular system comprising $N_\mathrm{atoms}$ atoms (protein, ligands, solvent, and counterions). While macromolecular simulations involve thousands of degrees of freedom, the chemical rearrangement is typically tracked by a smaller subset of $D$ differentiable functions $\boldsymbol{\xi}(\mathbf{x}) = (\xi_1(\mathbf{x}), \dots, \xi_D(\mathbf{x}))$ defining the reaction coordinate space (RCS). Within this formulation, the RCS coordinates are steered along the transition pathway while all remaining unconstrained degrees of freedom thermally relax around each state. The RCS may consist of internal coordinates (distances, angles, dihedrals, or linear combinations of bond distances) or the absolute Cartesian coordinates of a selected subset of $M$ reactive atoms ($D = 3M$).

The transition pathway between reactant and product basins is discretized into an ordered chain of $N$ images, $\mathbf{z}_1, \dots, \mathbf{z}_N$, where each target vector $\mathbf{z}_i \in \mathbb{R}^D$ specifies the reference position of image $i$ in the RCS. The terminal images $\mathbf{z}_1$ and $\mathbf{z}_N$ represent the reactant and product states, respectively, and are either held fixed at pre-optimized minima or relaxed beforehand on the free-energy surface.

During each optimization iteration, every sampled image $i$ is confined near its target configuration $\mathbf{z}_i$ by a harmonic restraint potential in the RCS:

$$
E_i(\mathbf{x}) = k \sum_{d=1}^D (\xi_d(\mathbf{x}) - z_{i,d})^2
\tag{1}
$$

where $k$ is the harmonic force constant (if distinct restraints are combined, each coordinate carries its own force constant $k_d$). Note that pDynamo3 defines harmonic restraints without the factor of $1/2$ used in AMBER and in the original FENEB paper ($E = \frac{1}{2} k_\mathrm{ref} (\Delta \xi)^2$);[29] consequently, the force constants are related by $k = k_\mathrm{ref} / 2$. For Cartesian restraints, an operational force constant of $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$ ($500\text{ kcal mol}^{-1}\text{ Å}^{-2}$, equivalent to $k_\mathrm{ref} = 1000\text{ kcal mol}^{-1}\text{ Å}^{-2}$) or $k = 1000\text{ kJ mol}^{-1}\text{ Å}^{-2}$ is typically sufficient to localize active-site configurations without suppressing local thermal vibrations. For periodic collective variables such as dihedral angles ($\mathrm{period} = 360^\circ$), all inter-image coordinate differences $\mathbf{z}_j - \mathbf{z}_i$ and sampled deviations $\boldsymbol{\xi}(\mathbf{x}) - \mathbf{z}_i$ are evaluated under minimum-image wrapping into $(-P/2, P/2]$.

## 2.2 Thermodynamic Mean Forces and Path Optimization

At each iteration, a restrained Langevin MD simulation (an equilibration phase followed by production sampling of duration $t_\mathrm{sim}$) is executed for image $i$ at temperature $T$. Because the harmonic bias pulls $\boldsymbol{\xi}(\mathbf{x})$ toward $\mathbf{z}_i$ against the underlying free-energy gradient, the time-averaged descent force (the negative gradient of the Helmholtz free energy $A(\mathbf{z}_i)$ in the RCS) is obtained by umbrella integration:[21,29]

$$
\langle \mathbf{F}_i \rangle = -\nabla_{\mathbf{z}} A(\mathbf{z}_i) = -\left\langle \frac{\partial E_i(\mathbf{x})}{\partial \mathbf{z}_i} \right\rangle = 2k \left\langle \boldsymbol{\xi}(\mathbf{x}) - \mathbf{z}_i \right\rangle
\tag{2}
$$

To steer the chain toward the minimum free-energy path (MFEP) without allowing images to slide downhill into the terminal basins, only the force component perpendicular to the local path tangent $\hat{\boldsymbol{\tau}}_i$ is retained for relaxation:

$$
\mathbf{F}_{i,\perp} = \langle \mathbf{F}_i \rangle - \left(\langle \mathbf{F}_i \rangle \cdot \hat{\boldsymbol{\tau}}_i\right) \hat{\boldsymbol{\tau}}_i
\tag{3}
$$

Three tangent definitions are supported for interior images ($1 < i < N$): (i) the central secant ($\mathbf{z}_{i+1} - \mathbf{z}_{i-1}$, normalized), (ii) the equal-weight bisector of the normalized adjacent segments $\hat{\boldsymbol{\tau}}_i^+ = (\mathbf{z}_{i+1} - \mathbf{z}_i)/|\mathbf{z}_{i+1} - \mathbf{z}_i|$ and $\hat{\boldsymbol{\tau}}_i^- = (\mathbf{z}_i - \mathbf{z}_{i-1})/|\mathbf{z}_i - \mathbf{z}_{i-1}|$, and (iii) the Henkelman–Jónsson improved tangent,[11] which weights the segment toward the higher free-energy neighbour using per-image free energies $A_i$ integrated at the current iteration:

$$
\hat{\boldsymbol{\tau}}_i \propto \begin{cases}
\mathbf{z}_{i+1} - \mathbf{z}_i, & \text{if } A_{i+1} > A_i > A_{i-1} \\
\mathbf{z}_i - \mathbf{z}_{i-1}, & \text{if } A_{i+1} < A_i < A_{i-1}
\end{cases}
\tag{4}
$$

and smoothly interpolates between the two segments using $\Delta A_\mathrm{max}$ and $\Delta A_\mathrm{min}$ when image $i$ is a local extremum.[11] Using the improved tangent suppresses artificial kinks and prevents images from draining out of barrier regions on curved landscapes.

Image spacing along the band is maintained using either an uncoupled or a coupled scheme. In the **coupled** elastic-band formulation, harmonic springs act strictly along the tangent:

$$
\mathbf{F}_i^\mathrm{spring} = k_s \left(|\mathbf{z}_{i+1} - \mathbf{z}_i| - |\mathbf{z}_i - \mathbf{z}_{i-1}|\right) \hat{\boldsymbol{\tau}}_i
\tag{5}
$$

yielding the net band force $\mathbf{F}_i^\mathrm{band} = \mathbf{F}_{i,\perp} + \mathbf{F}_i^\mathrm{spring}$. In the **uncoupled (redistribute)** scheme—the default in both the original FENEB protocol[29] and `pyFENEB`—each image is advanced using $\mathbf{F}_{i,\perp}$ alone, followed by reparametrization to equal piecewise-linear arc length along the path (or iterative tangential spring relaxation in the original paper protocol).

Target positions $\mathbf{z}_i$ are updated across iterations either by the heuristic steepest-descent step rules of Semelak et al.[29] (which displace images from their sampled means $\langle \boldsymbol{\xi}_i \rangle$ by discrete step lengths of $0.0001\text{--}0.005\text{ Å}$ selected by force-magnitude thresholds) or by the Fast Inertial Relaxation Engine (FIRE),[33] which propagates fictitious velocities along $\mathbf{F}_i^\mathrm{band}$ or $\mathbf{F}_{i,\perp}$ using a single mean-force evaluation per iteration.

## 2.3 Free-Energy Profile Integration

Because $\langle \mathbf{F}_i \rangle = -\nabla_{\mathbf{z}} A(\mathbf{z}_i)$, the Helmholtz free-energy profile $A(s_i)$ along the cumulative arc length $s_i = \sum_{j=1}^{i-1} |\mathbf{z}_{j+1} - \mathbf{z}_j|$ is recovered directly by trapezoidal line integration of the mean forces along the piecewise-linear chain:

$$
A(s_i) - A(s_1) = -\int_{s_1}^{s_i} \langle \mathbf{F}(\mathbf{z}) \rangle \cdot d\mathbf{z} \approx -\sum_{j=1}^{i-1} \frac{1}{2} \left( \langle \mathbf{F}_j \rangle + \langle \mathbf{F}_{j+1} \rangle \right) \cdot (\mathbf{z}_{j+1} - \mathbf{z}_j)
\tag{6}
$$

(evaluating $\mathbf{z}_{j+1} - \mathbf{z}_j$ with minimum-image wrapping for periodic components). Because eq. 6 integrates solely along the 1D curve parameterized by $s$, no multi-dimensional histogramming or density reweighting is required, allowing FENEB to scale directly to high-dimensional Cartesian spaces.

For a harmonic restraint with force constant $k_d$ at temperature $T$, thermal fluctuations around target $z_{i,d}$ exhibit a Gaussian width $\sigma_{x,d} = \sqrt{k_\mathrm{B}T / (2k_d)}$. To monitor whether adjacent sampling windows maintain continuous coverage along the path—essential if an independent WHAM/MBAR cross-check is desired and helpful for avoiding abrupt jumps across barriers—`pyFENEB` computes the normalized inter-image separation:

$$
r_j = \sqrt{\sum_{d=1}^D \left( \frac{z_{j+1,d} - z_{j,d}}{\sigma_{x,d}} \right)^2}
\tag{7}
$$

Values of $r_j < 2$ indicate comfortable thermal overlap between neighbouring windows, $2 \le r_j \le 4$ denote marginal overlap (acceptable for mean-force integration though insufficient for histogram reweighting), and $r_j > 4$ identify practically disjoint windows where barrier heights or pathway continuity warrant closer inspection.

## 2.4 Error Estimation and Convergence Diagnostics

Because individual restrained MD segments are short (typically $5\text{--}10\text{ ps}$), instantaneous per-iteration free-energy profiles contain substantial thermal noise. Production estimates are therefore obtained by averaging the integrated profiles over a stationary analysis window of the final $W$ iterations (typically $W = 20$).

Successive iterations in a FENEB run are serially correlated because target displacements between consecutive steps are small and each MD trajectory restarts from the final frame of the preceding iteration. Treating $W$ correlated profiles as independent samples severely underestimates statistical errors. To account for serial correlation, `pyFENEB` evaluates the normalized autocorrelation function $\hat{\rho}(t)$ of the barrier height time series $\Delta A^\ddagger(k)$ across the averaging window and computes the statistical inefficiency $g = 2\tau_\mathrm{int}$ using Sokal's adaptive truncation criterion ($M_\mathrm{cut} \ge c\,\tau_\mathrm{int}$, with $c = 5$):[34]

$$
g = 2\tau_\mathrm{int} = 1 + 2\sum_{t=1}^{M_\mathrm{cut}} \hat{\rho}(t), \qquad N_\mathrm{eff} = \frac{W}{g} = \frac{W}{2\tau_\mathrm{int}}
\tag{8}
$$

(floored at $g \ge 1$). The autocorrelation-corrected standard error of a correlated series with sample variance $s^2$ is $\mathrm{SE} = \sqrt{s^2 \, g / W}$. To construct non-parametric 95% confidence intervals for the entire profile $A(s)$, the barrier height, and the reaction free energy $\Delta A = A(s_N) - A(s_1)$ while preserving serial correlation, `pyFENEB` applies a moving-block bootstrap over the $W$ profile vectors using contiguous blocks of length $b = \min(\max(\mathrm{round}(2g), 1), W)$.

Finally, to verify that the averaged free-energy barrier has reached a stationary plateau rather than undergoing systematic drift, the analysis window is split into first and second halves ($\bar{A}_\mathrm{first}$ and $\bar{A}_\mathrm{second}$), and the drift statistic is evaluated:

$$
z_\mathrm{drift} = \frac{|\Delta A_\mathrm{drift}|}{\mathrm{SE}_\mathrm{drift}} = \frac{|\bar{A}_\mathrm{second} - \bar{A}_\mathrm{first}|}{\sqrt{\mathrm{SE}_\mathrm{first}^2 + \mathrm{SE}_\mathrm{second}^2}}
\tag{9}
$$

where $\mathrm{SE}_\mathrm{first}$ and $\mathrm{SE}_\mathrm{second}$ are the autocorrelation-corrected standard errors of each half-window. A value $|z_\mathrm{drift}| < 2$ indicates that no statistically significant barrier drift remains within the averaging window. Complementary per-image MD stationarity checks (half-segment drift and Mann–Kendall trend tests on each image's trajectory) are also recorded during sampling.

# 3. Implementation in pDynamo3 and EasyHybrid

The computational workflow of `pyFENEB` and its integration with EasyHybrid are summarized in **Figure 1**.

![Figure 1](../figures/paper/Fig0_pipeline.png)

**Figure 1.** Computational architecture of FENEB in pDynamo3 and EasyHybrid. (A) Preparation: end-state definition, reaction coordinate space (RCS) setup, initial band generation, and optimization parameters. (B) Iterative optimization loop: parallel restrained Langevin MD sampling across images, thermodynamic mean-force evaluation, tangent and perpendicular force projection, optimizer update (FIRE or heuristic rule), arc-length redistribution or spring coupling, and atomic checkpoint/history logging (`feneb.restart` and `feneb_history.jsonl`). (C) Statistical analysis in EasyHybrid: profile averaging, Sokal autocorrelation correction, moving-block bootstrap confidence intervals, drift tests, and interactive 3D structure inspection.

## 3.1 Architecture of the pyFENEB Add-on

The add-on is organized as a standalone vanilla-pDynamo3 package in `addOns/pyFENEB/` (requiring only `pCore`, `pBabel`, `pMolecule`, `pSimulation`, `pScientific`, and `numpy`, with no GUI dependency), comprising seven functional modules (detailed in **Table S2** of the Supporting Information):

- `FENEBCoordinate`: Wraps pDynamo3 restraint models (`RestraintDistance`, `RestraintDihedral`, `RestraintAngleDotProduct`, `RestraintMultipleDistance`, and `RestraintMultipleTether`) into unified coordinate objects. For `MultipleTether` (Cartesian RCS), `FENEBCoordinate` bypasses pDynamo's aggregate radial distance scalar to expose the full $3M$-dimensional Cartesian components and evaluates exact per-axis derivatives $2k(\xi_d - z_{i,d})$ against each image's live target reference.
- `Band`: Implements `FENEBBand`, supporting periodic minimum-image arithmetic, central/bisector/improved tangents (both full-space and per-atom), coupled spring forces, uncoupled arc-length redistribution (`Redistribute`), iterative spacing relaxation (`RelaxSpacing` and `RelaxSpacingPerAtom`), and trapezoidal free-energy integration (`FreeEnergyProfile`).
- `ImageSampler`: Executes restrained Langevin MD per image (equilibration followed by production) using an in-memory trajectory collector that records every production step without disk overhead, while optionally exporting WHAM-compatible `.ptRes` restraint files and `.ptGeo` coordinate trajectories.
- `FIREOptimizer`: Implements velocity-Verlet FIRE relaxation for noisy thermodynamic forces.
- `FENEBOptimize`: Orchestrates the global optimization loop (`FENEB_Optimize`) and free-energy endpoint minimization (`FENEB_OptimizeEndpoint`), manages process-pool parallelism, computes moving-window averaged forces and displacements, and writes incremental `feneb_history.jsonl` logs and atomic `feneb.restart` checkpoints.
- `MeanForce` and `FENEBAnalysis`: Provide per-trajectory block standard errors and Mann–Kendall trend statistics (`MeanForce`), together with run loading (including live monitoring and legacy log/checkpoint fallback), Sokal autocorrelation time estimation, moving-block bootstrap intervals, barrier drift tests, automated stationary-window suggestion (`SuggestAveragingWindow`), and window-overlap diagnostics (`FENEBAnalysis`).

## 3.2 Optimizers, Stability Safeguards, and Projection Schemes

Because each FENEB force evaluation requires $N$ MD simulations, line-search optimizers (such as conjugate gradient or L-BFGS) are unsuitable, as rejected trial steps would incur prohibitive MD overhead. `pyFENEB` provides two single-evaluation-per-step optimizers: the original heuristic steepest-descent protocol (`optimizer="paper"`)[29] and an adapted FIRE optimizer (`optimizer="fire"`).[33]

Applying standard FIRE to noisy thermodynamic forces requires two essential safeguards implemented in `AutomaticFIREOptions` and `FIREOptimizer`:
1. **Stiffness-scaled time step and minimum floor ($\Delta t_\mathrm{min}$):** For a harmonic restraint $E = k(\xi - z)^2$, the curvature of the tethered free energy $A(z)$ is bounded above by $\lambda_\mathrm{max} \le 2k_\mathrm{max} + 4\max(k_s, 0)$. `AutomaticFIREOptions` sets the stability limit $\Delta t_\mathrm{lim} = 2/\sqrt{\lambda_\mathrm{max}}$, with $\Delta t_\mathrm{max} = 0.7\,\Delta t_\mathrm{lim}$, initial step $\Delta t_0 = 0.35\,\Delta t_\mathrm{lim}$, and a minimum time-step floor $\Delta t_\mathrm{min} = 0.175\,\Delta t_\mathrm{lim}$. When stochastic force fluctuations repeatedly produce negative power ($P = \mathbf{F} \cdot \mathbf{v} \le 0$), unmodified FIRE halves $\Delta t$ geometrically until the band freezes; enforcing $\Delta t_\mathrm{min}$ prevents stagnation.
2. **Per-component step capping:** In multi-dimensional Cartesian spaces ($D = 3M$), capping the step by the RMS norm of the displacement vector dilutes individual atomic step bounds by $\sqrt{D}$, allowing individual atoms to jump excessively and destabilize the band. `FIREOptimizer` therefore caps the *largest single-component displacement* at $\Delta z_\mathrm{max} = 0.5\,\sigma_x$ (half the thermal width of the stiffest restraint), keeping each update within the local sampling envelope of the restraint.

When using `optimizer="paper"` with a Cartesian RCS, `pyFENEB` supports both full $3M$-dimensional projections (`projection="full"`) and per-atom projections (`projection="per_atom"`), as well as both the step thresholds written in the published text (`PaperStepRule`) and those in the authors' Fortran source (`MalbeccStepRule`).

## 3.3 Kabsch Image Alignment

When a non-periodic molecular system is simulated using Cartesian coordinates of selected atoms as the RCS, independent thermal fluctuations in restrained MD introduce small random rigid-body translations and rotations in each image's sampled mean $\langle \boldsymbol{\xi}_i \rangle$. Over successive iterations, unconstrained accumulation of these zero-free-energy rigid-body modes causes the images to drift rotationally relative to one another, artificially elongating the band arc length, inflating perpendicular forces, and biasing the integrated barrier upward.

Enabling `alignImages=True` activates automatic Kabsch superposition onto image 1 before the run and after every band update. The optimal rotation matrix $\mathbf{R}$ and translation vector $\mathbf{t}$ aligning the Cartesian RCS atoms of image $i$ onto those of the reference image are applied consistently to the target vector $\mathbf{z}_i$, the full molecular coordinates, the stored MD velocities, and the FIRE optimizer state vectors. Because rigid-body motions do not alter the internal free energy of an isolated or droplet-restrained non-periodic system, alignment eliminates rotational drift artifacts without distorting reactive deformations.

## 3.4 Parallelization and Exact Reproducibility

Within each FENEB iteration, restrained MD sampling of the $N$ images is embarrassingly parallel. `FENEB_Optimize` initializes a persistent `multiprocessing.Pool` once per run and distributes image sampling across up to $N$ worker processes, returning updated coordinates and velocities to synchronize the persistent per-image systems. External QC engines (such as ORCA, DFTB+, or xTB) are supported via a `workerSetup` hook in EasyHybrid (`src/pdynamo/p_methods/feneb.py`) that isolates per-image scratch directories.

To guarantee deterministic execution independent of worker count or scheduling order, image $i$ at iteration $k$ receives an independent pseudo-random stream derived from NumPy's `SeedSequence(master_seed, spawn_key=(stream, iteration, image))`. Complete simulation state—including band targets, atomic coordinates, MD velocities, FIRE optimizer state, master seed, and recent history—is written atomically via temporary file replacement to `feneb.restart` after every iteration. Resuming from `feneb.restart` reproduces an uninterrupted run bit-for-bit, as verified in the package regression tests.

## 3.5 EasyHybrid Graphical Interface and Remote Dispatch

FENEB is exposed in EasyHybrid through **Simulate → FENEB** (`src/pdynamo/p_methods/feneb.py` and the corresponding GUI dialogs), organized into four setup tabs (**Input Setup**, **Reaction Coordinates**, **Sampling**, and **Band Optimization**) with three progressive disclosure levels (**Basic**, **Advanced**, and **Expert**). Users can initialize bands from coordinate scans, `.ptGeo` trajectories, multi-frame objects, or reactant/product pairs via either linear RCS interpolation or pDynamo's `GrowingStringInitialPath`, with optional free-energy minimization of the endpoints. In **Reaction Coordinates**, selecting a Cartesian RCS automatically displays the restraint thermal width $\sigma_x$ to guide force-constant and image-count selection.

During or after execution, **Analysis → FENEB Analysis** reads `feneb_history.jsonl` (supporting live monitoring of running jobs as well as legacy `output.log`/`feneb.restart` folders) across six tabs (**Summary**, **Convergence**, **Profile**, **Path**, **Images**, and **Compare**). The interface displays plain-language convergence diagnostics, free-energy profiles with 95% moving-block bootstrap confidence bands, thermal-width window-overlap diagnostics, multi-run comparisons, and interactive 3D structure import directly from clicked profile images. Furthermore, FENEB jobs integrate natively with EasyHybrid's remote dispatch architecture to submit runs over SSH/SLURM and synchronize checkpoints automatically. A complete reference of GUI options and Python API usage is provided in **Sections S1–S2** of the Supporting Information.

# 4. Comparison with the Original Formulation

To verify fidelity to the original method, we audited `pyFENEB` against the published equations of Semelak et al.[29] and their publicly available Fortran source code (`MALBECC/feneb`, commit `f1ff54f`), alongside the independent Python implementation in `adaptive_sampling` (Ochsenfeld group).[35] **Table 1** summarizes the algorithmic differences identified across these implementations.

**Table 1.** Algorithmic comparison across FENEB implementations.

| Feature | Paper Text (Semelak et al. 2023)[29] | Original Fortran Code (`MALBECC/feneb`) | `adaptive_sampling`[35] | `pyFENEB` (This Work) |
| :--- | :--- | :--- | :--- | :--- |
| **Tangent** | Central, full $3M$ space | Per-atom; central (pre-2023) or bisector | Full space; bisector or improved | Full space or per-atom; central, bisector, or improved |
| **Projection** | Full $3M$ space | Per-atom | Full space | Full space or per-atom |
| **Step Rule** | Heuristic: 0.005, 0.002, 0.0001 Å for forces $> 5$, $2.5\text{--}5$, $< 2.5\text{ kcal mol}^{-1}\text{ Å}^{-1}$ | Heuristic (`smartstep`): 0.005, 0.002, 0.001, 0.0001 Å for forces $\ge 11.5$, $2.3\text{--}11.5$, $0.23\text{--}2.3$, $< 0.23\text{ kcal mol}^{-1}\text{ Å}^{-1}$ | Heuristic or gradient descent | `PaperStepRule`, `MalbeccStepRule`, or adaptive FIRE |
| **Convergence Metric** | Max RMS of atomic gradients | Max atomic norm over images/atoms (`atom_max`) | Max atomic norm | Selectable: `atom_max`, `atom_rms`, `component_rms` |
| **Image Spacing** | Tangential spring relaxation (gaps $< 10^{-4}\text{ Å}$) | Per-atom springs; convergence checked on last atom | Full-space springs | Full-space arc-length redistribution, coupled springs, or per-atom springs |
| **Image Alignment** | None (Fig. S1 tests reference alignment) | None | None | Optional Kabsch alignment (`alignImages=True`) |
| **Random Seeds** | Random | Single fixed seed (`ig=2022` in tutorial) | External | Deterministic `SeedSequence` per image and iteration |

Two discrepancies between the published equations and the reference Fortran code proved particularly consequential:
1. **Per-atom versus full-space projection:** Whereas the published equations project forces and tangents in the full $3M$-dimensional Cartesian RCS, the Fortran executable computes tangents, perpendicular projections, and spring relaxations *independently for each atom*. Projecting each atom on its own tangent removes more force components than a single $3M$-dimensional projection.
2. **Step-size thresholds:** The numerical thresholds in the Fortran `smartstep` subroutine (`11.5`, `2.3`, and `0.23 kcal mol⁻¹ Å⁻¹`, implemented in `MalbeccStepRule`) differ by factors of $\sim 1.1\text{--}2.3$ from the text values (`5.0` and `2.5 kcal mol⁻¹ Å⁻¹`, implemented in `PaperStepRule`).

**Alanine Dipeptide Benchmark (AMBER, in vacuo).** To quantify how these choices affect observable free energies and convergence behaviour, we simulated the $C_{7\mathrm{eq}} \to C_{7\mathrm{ax}}$ conformational transition of alanine dipeptide in vacuo using the exact AMBER topology and starting structures from the original tutorial (15 images, 5 Ramachandran backbone atoms, $D = 15$, $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$, $100$ iterations of $5\text{ ps}$ equilibration $+ 5\text{ ps}$ production per image, with pre-optimized endpoints at $k_\mathrm{end} = 209.2\text{ kJ mol}^{-1}\text{ Å}^{-2}$ and $200\text{ ps}$ production). Note that the `"reimplemented authors' algorithm"` variant reproduces the Fortran algorithm inside pDynamo3 rather than executing the Fortran binary directly. The results are compiled in **Table 2**.

**Table 2.** Alanine dipeptide barrier, perpendicular force plateau, and band arc length under different formulation choices (mean $\pm$ SD over the final 20 iterations; force plateau over the final 10 iterations).

| Formulation Variant | Free-Energy Barrier ($\text{kcal mol}^{-1}$) | Perpendicular Force Plateau ($\text{kcal mol}^{-1}\text{ Å}^{-1}$) | Band Arc Length (Å) |
| :--- | :--- | :--- | :--- |
| Per-atom, unaligned (authors' algorithm, reimplemented) | $9.58 \pm 1.10$ | $14.3 \pm 6.8$ | 1.77 |
| Per-atom, aligned (authors' algorithm, reimplemented) | $8.12 \pm 0.34$ (seed 1)<br>$7.97 \pm 0.24$ (seed 2) | $4.95 \pm 0.90$<br>$5.07 \pm 1.33$ | 0.90<br>0.92 |
| Full-space, aligned (paper text equations) | $7.83 \pm 0.43$ | $6.13 \pm 1.50$ | 1.41 |
| Original Paper (Semelak et al. 2023)[29] | $8.0$ | $5 \pm 2$ | — |

Both aligned variants reproduce the reference barrier ($8.0\text{ kcal mol}^{-1}$) within statistical uncertainty. However, only the aligned per-atom formulation quantitatively reproduces the characteristic perpendicular force plateau of $\sim 5\text{ kcal mol}^{-1}\text{ Å}^{-1}$ reported in Figure 4 of Semelak et al.,[29] whereas full-space projection levels off higher ($6.13 \pm 1.50\text{ kcal mol}^{-1}\text{ Å}^{-1}$) with a longer, meandering band ($1.41\text{ Å}$). Crucially, without Kabsch alignment, independent per-image random streams cause the unaligned Cartesian band to accumulate rigid-body rotational drift, expanding the band to $1.77\text{ Å}$, inflating the perpendicular force to $14.3 \pm 6.8\text{ kcal mol}^{-1}\text{ Å}^{-1}$, and biasing the barrier upward by $\sim 1.6\text{ kcal mol}^{-1}$ ($9.58 \pm 1.10\text{ kcal mol}^{-1}$, with $\Delta A$ shifted to $+4.14\text{ kcal mol}^{-1}$ instead of $\sim 0$). In the original tutorial, all images shared a single fixed random seed (`ig = 2022`), which kept thermal kicks correlated across images and masked this relative rotational drift. When independent seeds are properly assigned per image, `alignImages=True` is essential for the steepest-descent protocol on non-periodic Cartesian bands. EasyHybrid presets reproducing the original formulation are listed in **Table S1**.

# 5. Case Studies

## 5.1 Cyclohexane Chair-to-Twist-Boat Conformational Transition

As a first validation possessing a tractable analytical reference on the same potential energy surface, we examined the chair $\to$ twist-boat ring inversion of cyclohexane modeled with the DYFF force field in vacuo (**Figure 2**). The RCS consisted of the Cartesian coordinates of the six ring carbon atoms ($D = 18$), discretized into 15 images restrained at $k = 1000\text{ kJ mol}^{-1}\text{ Å}^{-2}$ ($\sigma_x = 0.035\text{ Å}$). Starting from an initial band whose carbons were linearly interpolated between chair and twist-boat (with identical atom-index mapping to avoid hydrogen clashes) and whose hydrogens were energy-minimized at fixed carbon positions, we ran FENEB at $300\text{ K}$ ($1\text{ ps}$ equilibration $+ 10\text{ ps}$ production per image) using FIRE, improved tangents, uncoupled redistribution, and `forceTolerance = 1.5 kJ mol⁻¹ Å⁻¹` (`0.36 kcal mol⁻¹ Å⁻¹`, `convergenceWindow = 10`).

![Figure 2](../figures/paper/Fig4_cyclohexane.png)

**Figure 2.** Cyclohexane chair $\to$ twist-boat isomerization (DYFF, FIRE optimizer, 15 images, $k = 1000\text{ kJ mol}^{-1}\text{ Å}^{-2}$). (a) Averaged free-energy profile (mean $\pm$ SD) compared with the minimum energy path from potential-energy NEB (dashed line). (b) Stationary-point energies for the half-chair transition state and twist-boat intermediate from FENEB, the tethered harmonic reference, and the potential energy surface.

The 10-iteration averaged perpendicular force reached the convergence tolerance in **17 iterations** (~1 min on 15 CPU cores). Averaged over the converged band, FENEB yields a half-chair free-energy barrier of $57.2 \pm 1.2\text{ kJ mol}^{-1}$ ($13.67 \pm 0.29\text{ kcal mol}^{-1}$) and a twist-boat free energy of $29.8 \pm 0.8\text{ kJ mol}^{-1}$ ($7.13\text{ kcal mol}^{-1}$) relative to the chair conformer.

To verify the exactness of the restrained free-energy estimator, we evaluated the classical harmonic free energy of the tethered point in carbon space ($A_\mathrm{tether}(\mathbf{z}) = E(\mathbf{z}) + \frac{1}{2}k_\mathrm{B}T \ln\det(\mathbf{H}(\mathbf{z}) + 2k\,\mathbf{I}_\mathrm{RCS})$, where $\mathbf{H}$ is the Cartesian Hessian at the NEB/Baker saddle and minima) on the identical DYFF surface. This harmonic reference yields $57.4\text{ kJ mol}^{-1}$ for the half-chair and $30.0\text{ kJ mol}^{-1}$ for the twist-boat—agreeing with FENEB within $0.2\text{ kJ mol}^{-1}$—whereas the bare potential-energy barriers are $59.4$ and $30.7\text{ kJ mol}^{-1}$ (and full-basin RRHO free energies with all modes free are $54.6$ and $28.4\text{ kJ mol}^{-1}$). This $0.2\text{ kJ mol}^{-1}$ agreement rigorously validates the sign, $2k$ prefactor, perpendicular projection, redistribution, and trapezoidal integration of `pyFENEB`. We also verified that choosing a sufficient tether stiffness is critical: lowering $k$ to $200\text{ kJ mol}^{-1}\text{ Å}^{-2}$ allows images near the barrier top to flip between chair-like and twist-boat basins during MD, underestimating the barrier by $\sim 12\text{ kJ mol}^{-1}$.

## 5.2 Alanine Dipeptide in Vacuo: Cartesian AMBER vs. Dihedral OPLS-AA

We next evaluated alanine dipeptide ($C_{7\mathrm{eq}} \to C_{7\mathrm{ax}}$) across two distinct RCS representations and force fields. **Figure 3** shows the converged free-energy profiles and perpendicular force histories for the AMBER variants described in Section 4, illustrating how Kabsch alignment stabilizes both the free-energy profile and the $5 \pm 1\text{ kcal mol}^{-1}\text{ Å}^{-1}$ force plateau.

![Figure 3](../figures/paper/Fig5_alad_amber_variants.png)

**Figure 3.** Alanine dipeptide conformational transition (AMBER, 15 images, 100 iterations). (a) Averaged free-energy profiles (shaded regions indicate $\pm$SD over the final 20 iterations). (b) Maximum atomic RMS perpendicular force per iteration. The grey band denotes the reference plateau of $5 \pm 1\text{ kcal mol}^{-1}\text{ Å}^{-1}$ from Semelak et al.;[29] the unaligned variant fails to stabilize due to rotational drift.

To test collective-variable FENEB with periodic degrees of freedom, we simulated the same transition using the OPLS-AA force field with a 2D dihedral RCS $\boldsymbol{\xi} = (\phi, \psi)$ ($k = 1.0\text{ kJ mol}^{-1}\text{ deg}^{-2}$, $\sigma_x \approx 1.1^\circ$), 25 images initialized via `GrowingStringInitialPath`, $2\text{ ps}$ equilibration $+ 10\text{ ps}$ production per iteration, FIRE, and `forceTolerance = 0.05 kJ mol⁻¹ deg⁻¹` (`convergenceWindow = 10`). While the barrier height stabilized within the first $\sim 40$ iterations, the 10-iteration averaged force reached the strict $0.05\text{ kJ mol}^{-1}\text{ deg}^{-1}$ noise-limited threshold at **iteration 101**, yielding a barrier of $7.95 \pm 0.28\text{ kcal mol}^{-1}$ at $(\phi, \psi) \approx (-1^\circ, -47^\circ)$ and $\Delta A = 2.92 \pm 0.35\text{ kcal mol}^{-1}$. **Figure 4** projects the converged bands onto relaxed 2D potential-energy surfaces $E(\phi, \psi)$ for both AMBER and OPLS-AA. Starting from a nearly linear growing-string guess, the OPLS-AA band relaxes around the $\alpha_\mathrm{R}$ region ($\phi \approx -80^\circ$) before crossing $\phi \approx 0^\circ$ at $\psi \approx -45^\circ$ toward $C_{7\mathrm{ax}}$, tracing the physical minimum-energy valley and accurately reflecting each force field's underlying thermodynamics ($\Delta A \approx 0\text{ kcal mol}^{-1}$ for AMBER vs. $2.92\text{ kcal mol}^{-1}$ for OPLS-AA).

![Figure 4](../figures/paper/Fig6_alad_phipsi_band.png)

**Figure 4.** Optimized FENEB bands overlaid on 2D relaxed potential energy surfaces $E(\phi, \psi)$ for alanine dipeptide. (a) AMBER force field (Cartesian RCS, aligned per-atom formulation, seed 1); (b) OPLS-AA force field (dihedral RCS, FIRE optimizer). Contours are spaced every $2\text{ kcal mol}^{-1}$.

## 5.3 Haloalkane Dehalogenase LinB: $S_\mathrm{N}2$ Nucleophilic Attack (AM1/AMBER)

To evaluate `pyFENEB` on a condensed-phase biocatalytic transformation, we modeled the $S_\mathrm{N}2$ carbon–halogen bond cleavage in haloalkane dehalogenase LinB, wherein the carboxylate of Asp108 attacks 1-chlorobutane to form a covalent alkyl-enzyme ester intermediate and release chloride (**Figures 5–7**, **Table 3**).[36] Starting from the solvated non-periodic active-site model derived from PDB ID 1CV2 (4,629 total atoms including crystal waters; 3,851 outer atoms fixed and 778 active-site atoms mobile), the hybrid QC/MM Hamiltonian treated 13 reactive atoms (Asp108 side chain and the reactive moiety of 1-chlorobutane) plus 2 boundary link atoms at the AM1 semi-empirical level (net charge $-1$), embedded in the AMBER force field.

The RCS comprised the Cartesian coordinates of the 13 reactive atoms ($D = 39$ dimensions), tethered with $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$ ($\sigma_x = 0.035\text{ Å}$). Two independent runs were performed at $300\text{ K}$ for 50 iterations ($2\text{ ps}$ equilibration $+ 5\text{ ps}$ production per image/iteration) using linear RCS interpolation, FIRE, improved tangents, uncoupled redistribution, and Kabsch alignment: a 30-image band on a local 32-thread workstation (~2 h wall time) and a 60-image band on a high-performance computing cluster.

Averaged over iterations 30–49, the 30-image and 60-image bands yield free-energy barriers of $15.91 \pm 0.19\text{ kcal mol}^{-1}$ (95% bootstrap CI $[15.84, 16.63]\text{ kcal mol}^{-1}$, image 13) and $16.81 \pm 0.10\text{ kcal mol}^{-1}$ (95% CI $[16.63, 17.02]\text{ kcal mol}^{-1}$, image 25), respectively, with consistent reaction free energies of $\Delta A = -6.25 \pm 0.12$ and $-6.28 \pm 0.08\text{ kcal mol}^{-1}$ (**Figure 6a**). For comparison, an earlier umbrella sampling/WHAM calculation on the identical system along a 1D mass-weighted multiple-distance coordinate $\xi = \sigma_1 d(\mathrm{CL1}-\mathrm{C2}) - \sigma_3 d(\mathrm{C2}-\mathrm{OD1})$ (30 windows, $k = 2000\text{ kJ mol}^{-1}\text{ Å}^{-2}$, $5\text{ ps}$ per window) reported a barrier of $82\text{ kJ mol}^{-1}$ ($19.6\text{ kcal mol}^{-1}$).[32]

Convergence diagnostics (**Figure 5**, **Table 3**) show that both LinB bands satisfy barrier stationarity within iterations 30–49 ($z_\mathrm{drift} < 2$, with barrier drift $+0.11 \pm 0.15\text{ kcal mol}^{-1}$ for 30 images and $-0.16 \pm 0.10\text{ kcal mol}^{-1}$ for 60 images) and maintain continuous window overlap (maximum adjacent spacing $2.8\sigma_x$ and $1.7\sigma_x$, respectively). However, the 10-iteration averaged perpendicular RMS forces ($2.08$ and $1.30\text{ kcal mol}^{-1}\text{ Å}^{-1}$) remain above both the single-iteration sampling noise floor ($\sigma_F \approx 0.48\text{--}0.50\text{ kcal mol}^{-1}\text{ Å}^{-1}$) and the nominal default tolerance ($0.48\text{ kcal mol}^{-1}\text{ Å}^{-1}$), with the 60-image force still decreasing ($-2.3\text{ kcal mol}^{-1}\text{ Å}^{-1}$ per 20 iterations), indicating ongoing relaxation of orthogonal active-site degrees of freedom.

## 5.4 β-Phosphoglucomutase: Coupled Phosphoryl and Proton Transfer

As a high-dimensional stress test, we applied FENEB to β-phosphoglucomutase (β-PGM), which catalyzes phosphoryl transfer from β-D-glucose 1,6-bisphosphate (G16P) to Asp8 coupled with general-acid proton transfer from Asp10 to the leaving O1 oxygen of G16P.[37,38] The QC/MM model comprised 9,395 atoms (2,806 mobile atoms around the active site), with 64 QM atoms (G16P, protonated Asp10, side chains of Asp8, Asp170, and Lys145, the catalytic $\mathrm{Mg}^{2+}$ ion, two coordinating water molecules, and 6 boundary link atoms; net charge $-1$) described with the AM1/d-PhoT Hamiltonian[39,40] inside an AMBER environment.

The RCS encompassed the Cartesian coordinates of all 64 QM atoms ($D = 192$ dimensions), tethered with $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$. A 60-image band generated by linear RCS interpolation was optimized for 50 iterations ($2\text{ ps}$ equilibration $+ 5\text{ ps}$ production per image/iteration) using FIRE, improved tangents, and Kabsch alignment (**Figures 5–7**, **Table 3**).

Over iterations 30–49, the averaged profile yields a barrier of $4.84 \pm 0.95\text{ kcal mol}^{-1}$ (95% CI $[3.37, 7.08]\text{ kcal mol}^{-1}$, image 30), numerically close to the $5.4\text{ kcal mol}^{-1}$ ($22.5\text{ kJ mol}^{-1}$) saddle point obtained from a 300-point relaxed 2D potential-energy scan along the two transfer distances.[32] However, detailed inspection of the profile and window diagnostics reveals an instructive limitation: the FENEB profile reaches a local minimum of $-3.6\text{ kcal mol}^{-1}$ at image 46 before rising to $\Delta A = -1.14 \pm 0.83\text{ kcal mol}^{-1}$ at image 59, rather than matching the 2D scan product energy of $-8.8\text{ kcal mol}^{-1}$ ($-36.9\text{ kJ mol}^{-1}$). Furthermore, `WindowOverlap` flags a separation of $4.8\sigma_x$ between windows 58 and 59 (no histogram overlap at the product terminus). Because the initial 192-dimensional linear Cartesian interpolation spans extensive reorganization of the sugar ring and $\mathrm{Mg}^{2+}$ coordination sphere, 50 iterations were insufficient to relax the product end of the band into the relaxed product basin; consequently, the two paths are not yet directly equivalent at the product terminus despite comparable barrier heights.

![Figure 5](../figures/paper/Fig1_convergence.png)

**Figure 5.** Numerical convergence of FENEB for the QC/MM enzyme simulations. (a) Window-averaged perpendicular force compared against the nominal default tolerance ($0.48\text{ kcal mol}^{-1}\text{ Å}^{-1} = 2.0\text{ kJ mol}^{-1}\text{ Å}^{-1}$, dashed line). (b) Instantaneous RMS perpendicular force per iteration. (c) Free-energy barrier height per iteration. Blue: LinB with 30 images; orange: LinB with 60 images; grey: β-PGM with 60 images.

![Figure 6](../figures/paper/Fig2_profiles.png)

**Figure 6.** Averaged free-energy profiles over iterations 30–49 with 95% moving-block bootstrap confidence intervals (shaded). (a) LinB $S_\mathrm{N}2$ nucleophilic substitution (AM1/AMBER, 30 and 60 images); (b) β-PGM coupled phosphoryl and proton transfer (AM1/d-PhoT/AMBER, 60 images).

![Figure 7](../figures/paper/Fig3_barriers_endpoints.png)

**Figure 7.** Summary of QC/MM free-energy barriers and end-point differences. (a) FENEB barriers with 95% bootstrap confidence intervals compared against reference calculations (LinB 1D umbrella sampling, $19.6\text{ kcal mol}^{-1}$; β-PGM 2D PES scan saddle point, $5.4\text{ kcal mol}^{-1}$). (b) End-point free-energy differences $\Delta A = A(\mathrm{last}) - A(\mathrm{first})$ compared with reference values.

**Table 3.** Summary of QC/MM enzymatic FENEB simulations (averaged over iterations 30–49; 50 total iterations, $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$, $T = 300\text{ K}$, FIRE, improved tangent, aligned).

| System (Hamiltonian) | Images | RCS Dim. ($D$) | Barrier ($\text{kcal mol}^{-1}$) [95% CI] | $\Delta A$ ($\text{kcal mol}^{-1}$) | Last RMS Force / Noise ($\text{kcal mol}^{-1}\text{ Å}^{-1}$) | $g$ / $N_\mathrm{eff}$ | Max Spacing ($\sigma_x$) |
| :--- | :---: | :---: | :--- | :--- | :--- | :---: | :---: |
| **LinB** (AM1/AMBER) | 30 | 39 | $15.91 \pm 0.19$ [15.84, 16.63] | $-6.25 \pm 0.12$ | $3.97$ / $0.48$ | $1.0$ / $20.0$ | $2.8$ |
| **LinB** (AM1/AMBER) | 60 | 39 | $16.81 \pm 0.10$ [16.63, 17.02] | $-6.28 \pm 0.08$ | $4.58$ / $0.50$ | $1.2$ / $16.7$ | $1.7$ |
| **β-PGM** (AM1/d-PhoT/AMBER) | 60 | 192 | $4.84 \pm 0.95$ [3.37, 7.08] | $-1.14 \pm 0.83$ | $1.27$ / $0.37$ | $1.0$ / $20.0$ | $4.8$ |

# 6. Discussion

## 6.1 Convergence Criteria in Finite-Temperature Path Optimization

A fundamental distinction between potential-energy NEB and FENEB lies in the stochastic nature of the driving forces. In PES NEB, deterministic gradients $\nabla V(\mathbf{x})$ vanish smoothly at stationary points, making tight tolerances (e.g., $|\mathbf{F}_\perp| < 0.05\text{ kcal mol}^{-1}\text{ Å}^{-1}$) well-posed. In FENEB, however, mean forces $\langle \mathbf{F}_i \rangle$ estimated from finite MD trajectories of duration $t_\mathrm{sim}$ carry an irreducible statistical sampling error $\sigma_F$. From equipartition, the instantaneous restraint force $F = 2k(\xi - z)$ has variance $\mathrm{Var}(F) = (2k)^2 (k_\mathrm{B}T / 2k) = 2k_\mathrm{B}T k$, yielding a single-iteration mean-force standard error of:

$$
\sigma_F \approx \sqrt{\frac{2 k_\mathrm{B} T k \, \tau_\xi}{t_\mathrm{sim}}}
\tag{10}
$$

where $\tau_\xi$ is the integrated autocorrelation time (statistical inefficiency) of the restrained coordinate trajectory. For typical Cartesian settings ($k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$, $T = 300\text{ K}$, $t_\mathrm{sim} = 5\text{--}10\text{ ps}$, $\tau_\xi \approx 0.02\text{--}0.03\text{ ps}$), $\sigma_F$ lies around $0.35\text{--}1.20\text{ kcal mol}^{-1}\text{ Å}^{-1}$ depending on the local force metric. Consequently, setting a deterministic force tolerance below $\sigma_F$ (such as the default `2.0 kJ mol⁻¹ Å⁻¹` $= 0.48\text{ kcal mol}^{-1}\text{ Å}^{-1}$) cannot be satisfied by iterating indefinitely, because the optimizer chases thermal noise.

**Figure 8** illustrates these diagnostics on the alanine dipeptide Cartesian run (seed 1, 100 iterations). With a measured median trajectory correlation time of $\tau_\xi = 0.024\text{ ps}$ across the 15 windows, eq. 10 predicts an analytic noise floor of $1.20\text{ kcal mol}^{-1}\text{ Å}^{-1}$, in close agreement with the measured block-standard-error median of $1.05\text{ kcal mol}^{-1}\text{ Å}^{-1}$, while the default tolerance ($0.48\text{ kcal mol}^{-1}\text{ Å}^{-1}$) lies well below the noise floor (**Figure 8a**). Meanwhile, the sliding-window drift statistic $|z_\mathrm{drift}| = |\Delta A_\mathrm{drift}|/\mathrm{SE}_\mathrm{drift}$ exceeds 2 in the final 20 iterations (**Figure 8b**), demonstrating that single-run diagnostics detect residual non-stationarity even when the instantaneous force has reached a plateau.

![Figure 8](../figures/paper/Fig8_convergence_diagnostics.png)

**Figure 8.** Convergence diagnostics for the alanine dipeptide EasyHybrid default run (seed 1, 100 iterations). (a) Maximum over images of the RMS perpendicular force (blue) and per-iteration sampling noise $\sigma_F$ from block standard errors (grey). The analytic floor from eq. 10 (orange; median $\tau_\xi = 0.024\text{ ps}$) gives $1.20\text{ kcal mol}^{-1}\text{ Å}^{-1}$ against a measured median of $1.05\text{ kcal mol}^{-1}\text{ Å}^{-1}$, whereas the default tolerance (dotted) lies below the noise. (b) Barrier per iteration (blue) and drift statistic $|\Delta A_\mathrm{drift}|/\mathrm{SE}_\mathrm{drift}$ over 20-iteration sliding windows (orange; dotted line marks threshold 2).

Based on these findings, we recommend three complementary statistical convergence criteria for FENEB:
1. **Signal-to-Noise Floor:** Monitor the moving-window averaged perpendicular force against the measured single-iteration noise $\sigma_F$; force tolerances should be set just above $\sigma_F$ (or paired with a `convergenceWindow` of $W = 10$ iterations, which attenuates random noise by $\sim 1/\sqrt{W}$).
2. **Barrier Stationarity:** Confirm that the barrier shows no statistically significant trend over an averaging window of at least $10\text{--}20$ iterations ($|z_\mathrm{drift}| = |\Delta A_\mathrm{drift}|/\mathrm{SE}_\mathrm{drift} < 2$) and compare independent runs with different master seeds, since run-to-run variance can exceed single-run bootstrap uncertainty.
3. **Displacement and Overlap Checks:** Verify that average image displacements fall below the thermal width ($\mathrm{RMSD}(\Delta \mathbf{z}) < \sigma_x$) and check `WindowOverlap` ($r_j < 4$, ideally $< 2$) to ensure continuous path sampling without unvisited gaps.

## 6.2 Selection of Reaction Coordinate Spaces: Cartesian Tethers vs. Internal Coordinates

The choice of RCS balances setup simplicity against orthogonal conformational relaxation. Cartesian tethers (`MultipleTether`) eliminate the need to devise complex nonlinear collective variables and allow straightforward linear interpolation between reactant and product structures—enabling paths in 39D (LinB) and 192D (β-PGM) spaces. However, Cartesian tethers carry three trade-offs:
- **Rotational sensitivity:** Without periodic boundary conditions, `alignImages=True` is necessary to suppress rigid-body drift when independent random streams are used per image.
- **Orthogonal friction and coupling:** Restraining 13 to 64 atoms in Cartesian space limits local side-chain and solvent mobility on short $5\text{ ps}$ timescales. In LinB, the 39D Cartesian FENEB barrier ($15.9\text{--}16.8\text{ kcal mol}^{-1}$) is $\sim 2.8\text{--}3.7\text{ kcal mol}^{-1}$ lower than the 1D multiple-distance US barrier ($19.6\text{ kcal mol}^{-1}$), reflecting differences in coordinate definition, restraint stiffness, and active-site relaxation.
- **Steric paths in high dimensions:** In multi-step reactions with large heavy-atom and coordination rearrangements such as β-PGM ($D = 192$), linear Cartesian interpolation can place intermediate and terminal images far from the relaxed valley, requiring either more than 50 iterations, a pre-relaxed `GrowingStringInitialPath` initial band, or a reduced Cartesian/internal RCS focusing on the primary bond-forming atoms.

Whenever a transition is faithfully captured by a few internal coordinates (such as $(\phi, \psi)$ in alanine dipeptide or key bond distances), internal-coordinate RCS definitions automatically preserve translational and rotational invariance, avoid artificial clamping of spectator atoms, and exhibit lower statistical noise.

## 6.3 Methodological Comparison: FENEB vs. Umbrella Sampling and Metadynamics

Compared with established free-energy methods, FENEB occupies a distinct niche:
- **Dimensionality scaling:** Standard US/WHAM becomes intractable beyond $D = 2\text{--}3$ due to exponential growth in histogram windows ($\sim M^D$), and metadynamics slows substantially above $3\text{--}4$ CVs as repulsive Gaussians diffuse in high-dimensional volumes. FENEB discretizes only a 1D chain of $N$ images regardless of $D$.
- **Aggregate sampling cost:** Whereas US windows execute concurrently in a single pass, FENEB requires sequential outer iterations of $N$ parallel MD segments. For the 60-image LinB run (50 iterations of $2\text{ ps}$ equilibration $+ 5\text{ ps}$ production), the aggregate MD time is $60 \times 50 \times 7\text{ ps} = 21\text{ ns}$ ($15\text{ ns}$ production), comparable to a production 30-window US simulation at $500\text{ ps}$ per window ($15\text{ ns}$). Thus, FENEB's principal advantage is not necessarily fewer total MD steps on 1D problems, but its ability to discover minimum free-energy paths directly in high-dimensional spaces without guessing a low-dimensional CV beforehand.

## 6.4 Optimizer Dynamics: FIRE vs. Heuristic Step Rules

Although steepest-descent step heuristics (`PaperStepRule` and `MalbeccStepRule`) reliably prevent catastrophic steps, their fixed discrete step lengths tend to oscillate transversely in narrow, curved valleys and advance slowly along gentle slopes. By contrast, FIRE exploits velocity momentum along consistent force directions while damping transverse components, converging cyclohexane in 17 iterations. Incorporating automatic stiffness-based time-step bounds, a minimum time-step floor $\Delta t_\mathrm{min}$, and per-component step capping (`0.5 σ_x`) adapts FIRE robustly to noisy thermodynamic mean forces without manual parameter tuning.

# 7. Conclusions

We have presented `pyFENEB`, an open-source implementation of the Free-Energy Nudged Elastic Band method in pDynamo3 integrated with the EasyHybrid graphical environment. Beyond reproducing the original formulation, `pyFENEB` introduces stiffness-scaled FIRE optimization with a noise-resilient time-step floor, periodic coordinate handling, automatic Kabsch alignment, deterministic per-image `SeedSequence` parallelization, bit-for-bit checkpoint restarts, and autocorrelation-corrected moving-block bootstrap diagnostics.

Systematic comparison with the reference Fortran implementation resolved key discrepancies in per-atom versus full-space projection, step-size thresholds, and rotational drift. Validation on cyclohexane and alanine dipeptide confirmed quantitative accuracy against tethered harmonic references ($< 0.2\text{ kJ mol}^{-1}$) and published benchmarks ($8.0\text{ kcal mol}^{-1}$). Hybrid QC/MM applications to haloalkane dehalogenase LinB (39D) and β-phosphoglucomutase (192D) demonstrated the scalability of Cartesian FENEB to complex enzymatic active sites, while illustrating how statistical noise floors, barrier drift tests, and window-overlap metrics safeguard physical interpretation in condensed-phase free-energy path calculations.

# Data and Code Availability

The `pyFENEB` source code, test suites, and EasyHybrid graphical interface are openly available under the CeCILL / GNU General Public License at `https://github.com/easyhybrid/EasyHybrid3`. Input structures, compilation scripts, and processed benchmark data for cyclohexane, alanine dipeptide, LinB, and β-phosphoglucomutase are available in the repository under `docs/FENEB/paper/data/` and `examples/tutorials/13_feneb_validation/`. The alanine dipeptide AMBER input files in `examples/tutorials/13_feneb_validation/` originate from the public `MALBECC/feneb` repository (`https://github.com/MALBECC/feneb`), which does not specify an explicit software license.

# Acknowledgements

J.F.B. and M.K. acknowledge financial support from FAPERGS (Fundação de Amparo à Pesquisa do Rio Grande do Sul) and CNPq (Conselho Nacional de Desenvolvimento Científico e Tecnológico). J.A.S. and D.A.E. acknowledge support from CONICET, ANPCyT, and the University of Buenos Aires. M.J.F. acknowledges support from the French National Research Agency (ANR) and CEA.

# References

1. Warshel, A.; Levitt, M. Theoretical Studies of Enzymic Reactions: Dielectric, Electrostatic and Steric Stabilization of the Carbonium Ion in the Reaction of Lysozyme. *J. Mol. Biol.* **1976**, 103 (2), 227–249.
2. Garcia-Viloca, M.; Gao, J.; Karplus, M.; Truhlar, D. G. How Enzymes Work: Analysis by Modern Rate Theory and Computer Simulations. *Science* **2004**, 303 (5655), 186–195.
3. Senn, H. M.; Thiel, W. QM/MM Methods for Biomolecular Systems. *Angew. Chem. Int. Ed.* **2009**, 48 (7), 1198–1229.
4. Sousa, S. F.; Fernandes, P. A.; Ramos, M. J. General QM/MM Methodologies: Some Principles and Practice. *Phys. Chem. Chem. Phys.* **2007**, 9 (31), 4009–4028.
5. Warshel, A. *Computer Modeling of Chemical Reactions in Enzymes and Solutions*; John Wiley & Sons: New York, 1991.
6. Hensen, U.; Meyer, T.; Haas, J.; Rex, R.; Heermann, D.; Grubmüller, H.; Schroeder, G. F. Exploring Free Energy Landscapes of Large Conformational Changes by Transition Path Sampling. *PLoS Comput. Biol.* **2012**, 8 (5), e1002511.
7. Bolhuis, P. G.; Chandler, D.; Dellago, C.; Geissler, P. L. Transition Path Sampling: Throwing Ropes over Rough Mountain Passes, in the Dark. *Annu. Rev. Phys. Chem.* **2002**, 53, 291–318.
8. Dellago, C.; Bolhuis, P. G.; Geissler, P. L. Transition Path Sampling. *Adv. Chem. Phys.* **2002**, 123, 1–78.
9. Sheppard, D.; Terrell, R.; Henkelman, G. Optimization Methods for Finding Minimum Energy Paths. *J. Chem. Phys.* **2008**, 128 (13), 134106.
10. Jónsson, H.; Mills, G.; Jacobsen, K. W. Nudged Elastic Band Method for Finding Minimum Energy Paths of Transitions. In *Classical and Quantum Dynamics in Condensed Phase Simulations*; Berne, B. J., Ciccotti, G., Coker, D. F., Eds.; World Scientific: Singapore, 1998; pp 385–404.
11. Henkelman, G.; Jónsson, H. Improved Tangent Estimate in the Nudged Elastic Band Method for Finding Minimum Energy Paths and Saddle Points. *J. Chem. Phys.* **2000**, 113 (22), 9978–9985.
12. Henkelman, G.; Uberuaga, B. P.; Jónsson, H. A Climbing Image Nudged Elastic Band Method for Finding Saddle Points and Minimum Energy Paths. *J. Chem. Phys.* **2000**, 113 (22), 9901–9904.
13. E, W.; Ren, W.; Vanden-Eijnden, E. String Method for the Study of Rare Events. *Phys. Rev. B* **2002**, 66 (5), 052301.
14. E, W.; Ren, W.; Vanden-Eijnden, E. Simplified and Improved String Method for Finding the Minimum Energy Paths in Barrier-Crossing Events. *J. Chem. Phys.* **2007**, 126 (16), 164103.
15. Maragliano, L.; Fischer, A.; Vanden-Eijnden, E.; Ciccotti, G. String Method in Collective Variables: Minimum Free Energy Paths and Transition State Ensemble. *J. Chem. Phys.* **2006**, 125 (2), 024106.
16. Branduardi, D.; Gervasio, F. L.; Parrinello, M. From A to B in Free Energy Space. *J. Chem. Phys.* **2007**, 126 (5), 054103.
17. Vanden-Eijnden, E.; Venturoli, M. Revisiting the Finite Temperature String Method for the Calculation of Free Energy Paths and Transition State Ensembles. *J. Chem. Phys.* **2009**, 130 (19), 194101.
18. Pan, A. C.; Sezer, D.; Roux, B. Finding Transition Pathways Using the String Method with Swarms of Trajectories. *J. Phys. Chem. B* **2008**, 112 (11), 3432–3440.
19. Torrie, G. M.; Valleau, J. P. Nonphysical Sampling Distributions in Monte Carlo Free-Energy Estimation: Umbrella Sampling. *J. Comput. Phys.* **1977**, 23 (2), 187–199.
20. Kumar, S.; Rosenberg, J. M.; Bouzida, D.; Swendsen, R. H.; Kollman, P. A. The Weighted Histogram Analysis Method for Free-Energy Calculations on Biomolecules. I. The Method. *J. Comput. Chem.* **1992**, 13 (8), 1011–1021.
21. Kästner, J.; Thiel, W. Bridging the Gap between Thermodynamic Integration and Umbrella Sampling Provides a Novel Analysis Method: Umbrella Integration. *J. Chem. Phys.* **2005**, 123 (14), 144104.
22. Kästner, J.; Thiel, W. Analysis of the Error of Umbrella Sampling Calculations. *J. Chem. Phys.* **2006**, 124 (23), 234106.
23. Laio, A.; Parrinello, M. Escaping Free-Energy Minima. *Proc. Natl. Acad. Sci. U.S.A.* **2002**, 99 (20), 12562–12566.
24. Barducci, A.; Bussi, G.; Parrinello, M. Well-Tempered Metadynamics: A Smoothly Converging and Tunable Free-Energy Method. *Phys. Rev. Lett.* **2008**, 100 (2), 020603.
25. Darve, E.; Rodríguez-Gómez, D.; Pohorille, A. Calculating Free Energies Using Average Force. *J. Chem. Phys.* **2008**, 128 (14), 144120.
26. Neha; Semelak, J. A.; Estrin, D. A.; Rosta, E. Identifying Multi-Dimensional Reaction Coordinates in Complex Enzymatic Transformations. *Curr. Opin. Struct. Biol.* **2022**, 77, 102470.
27. Pietrucci, F. Strategies for the Exploration of Free Energy Landscapes: Variational Approaches and Beyond. *Rev. Phys.* **2017**, 2, 32–45.
28. Grossfield, A. WHAM: the Weighted Histogram Analysis Method, version 2.0.11; http://membrane.urmc.rochester.edu/wordpress/?page_id=126.
29. Semelak, J. A.; Zeida, A.; Foglia, N. O.; Estrin, D. A. Minimum Free Energy Pathways of Reactive Processes with Nudged Elastic Bands. *J. Chem. Theory Comput.* **2023**, 19 (18), 6273–6293.
30. Field, M. J.; Albe, M.; Bret, C.; Proust-De Martin, F.; Ruiz-López, M. F. The pDynamo Program for Simulation of Molecular Systems Using Hybrid Quantum Chemical and Molecular Mechanical Potentials. *J. Comput. Chem.* **2008**, 29 (4), 520–536.
31. Field, M. J. *A Practical Guide to Molecular Simulation*; Cambridge University Press: Cambridge, U.K., 2007.
32. Bachega, J. F.; Hagen, G.; Sequeiros-Borja, C.; Nikklas, K.; Chahine, J.; Timmers, L. F. M. S.; Field, M. J. EasyHybrid: An Interactive Graphical Environment for Quantum, Classical and Hybrid Simulations with pDynamo3. *J. Chem. Inf. Model.* **2026**, 66 (3), 1286–1292.
33. Bitzek, E.; Koskinen, P.; Gähler, F.; Moseler, M.; Gumbsch, P. Structural Relaxation Made Simple. *Phys. Rev. Lett.* **2006**, 97 (17), 170201.
34. Sokal, A. Monte Carlo Methods in Statistical Mechanics: Foundations and New Algorithms. In *Functional Integration: Basics and Applications*; DeWitt-Morette, C., Cartier, P., Folacci, A., Eds.; NATO ASI Series; Springer: Boston, MA, 1997; pp 131–192.
35. Burger, S.; Kussmann, J.; Ochsenfeld, C. Adaptive Sampling Scheme for Free Energy Landscapes: The `adaptive_sampling` Suite. *J. Chem. Phys.* **2021**, 155 (12), 124105.
36. Wang, Y.; Damborský, J.; Mulholland, A. J. Quantum Mechanics/Molecular Mechanics Modeling of the Reaction Mechanism of Haloalkane Dehalogenase LinB. *Phys. Chem. Chem. Phys.* **2018**, 20 (31), 20540–20551.
37. Tremblay, L. W.; Zhang, G.; Dai, J.; Dunaway-Mariano, D.; Allen, K. N. Chemical Trapping of the Pentacoordinate Phosphorus Intermediate in the Catalytic Cycle of β-Phosphoglucomutase. *J. Am. Chem. Soc.* **2005**, 127 (15), 5298–5299.
38. Dai, J.; Wang, L.; Allen, K. N.; Dunaway-Mariano, D. Mechanistic Investigation of the Phosphoryl Transfer Reaction in β-Phosphoglucomutase. *Biochemistry* **2006**, 45 (25), 7818–7824.
39. Nam, K.; Cui, Q.; Gao, J.; York, D. M. Specific Reaction Parameter Approach for Proton and Phosphoryl Transfer Reactions: AM1/d-PhoT. *J. Chem. Theory Comput.* **2007**, 3 (2), 486–504.
40. Marcos, E.; López, C.; Roca, M.; Moliner, V.; Field, M. J. Pentacoordinated Phosphorus Intermediate in β-Phosphoglucomutase Revisited by High-Level QC/MM Simulations. *Proteins: Struct., Funct., Bioinf.* **2010**, 78 (14), 2898–2910.

---

# Supporting Information

## S1. EasyHybrid Graphical Interface Options and Protocol Presets

The **Simulate → FENEB** window in EasyHybrid exposes parameters across four tabs (**Input Setup**, **Reaction Coordinates**, **Sampling**, and **Band Optimization**), organized into **Basic**, **Advanced**, and **Expert** disclosure tiers. Collapsed sections indicate `modified` in their headers whenever non-default values are active.

- **Initial band (Input Setup):**
  - *From Coordinates*: Generates a uniform grid (`dminimum`, `dincre`, `nsteps`) for 1D or 2D collective-variable spaces (disabled for Cartesian RCS).
  - *From Trajectory / From Multi-frame Object*: Initializes each image directly from frames of an existing `.ptGeo` folder or multi-frame EasyHybrid object (e.g., a scan, NEB, or prior FENEB `band.ptGeo`).
  - *Reactant / Product*: Builds the initial band between two end structures using either *Linear in the RCS, other atoms from the reactant* (the low-cost default for Cartesian RCS, matching Semelak et al.,[29] optionally passing through an intermediate structure) or *Growing string (pDynamo, all atoms, relaxed)* (`GrowingStringInitialPath`, the default for collective-variable RCS). An optional toggle executes free-energy optimization of both endpoints (`FENEB_OptimizeEndpoint`) prior to band generation.
  - *Continue a previous run*: Loads `feneb.restart` and copies `feneb_history.jsonl`, locking fixed band definitions while allowing the user to specify additional iterations, tolerance, and worker count.
- **Reaction coordinate space (Reaction Coordinates):**
  - *Collective variables*: Up to two scalar coordinates (simple distances, mass-weighted or unweighted multiple distances, or dihedrals) with restraint $E = k(\xi - \xi_0)^2$.
  - *Cartesian coordinates of selected atoms*: Three dimensions per selected atom (`MultipleTether`) with $E = k|\mathbf{r} - \mathbf{r}_0|^2$. The interface displays the resulting thermal width $\sigma_x = \sqrt{k_\mathrm{B}T/(2k)}$ and exposes *Remove rigid-body drift* (`alignImages`).
- **Sampling (Sampling):** Configures Langevin equilibration and production step counts, integration time step ($\text{ps}$), temperature ($\text{K}$), collision frequency ($\text{ps}^{-1}$), parallel process count, and `.ptRes`/`.ptGeo` output frequencies.
- **Optimizer and Expert Options (Band Optimization):**
  - *Standard (FIRE)* selects damped-inertia dynamics with automatic stiffness-scaled time steps and component-RMS force metric.
  - *Semelak et al. 2023 protocol* selects steepest descent from the sampled means and applies the preset options summarized in **Table S1**. Note that when calling the Python API `FENEB_Optimize(optimizer="paper")` directly without overriding `tangent` or `forceMetric`, those arguments default to `"bisector"` and `"atom_rms"`, respectively; the EasyHybrid protocol preset explicitly sets `"central"` and `"atom_max"` to match the pre-2023 Fortran tutorial.
  - *Force metric*: *Largest atomic force* (`atom_max`), *RMS over atoms* (`atom_rms`), or *RMS over components* (`component_rms`). Values are only directly comparable within the same metric.
  - *Step rule* (protocol only): *Authors' code* (`MalbeccStepRule`: step lengths `0.005`, `0.002`, `0.001`, and `0.0001 Å` for forces $\ge 11.5$, $2.3\text{--}11.5$, $0.23\text{--}2.3$, and $< 0.23\text{ kcal mol}^{-1}\text{ Å}^{-1}$) or *Paper text* (`PaperStepRule`: `0.005`, `0.002`, and `0.0001 Å` for forces $> 5.0$, $2.5\text{--}5.0$, and $< 2.5\text{ kcal mol}^{-1}\text{ Å}^{-1}$).
  - *Convergence and statistics*: Configures `convergenceWindow` (default 10 iterations), optional `displacementTolerance`, `profileAveragingIterations` (default 20), and `seed` (logged in `output.log` and `feneb_history.jsonl`).

**Table S1.** EasyHybrid settings required to reproduce the original formulation of Semelak et al. (2023).[29] Entries marked "preset" are configured automatically when selecting the *Semelak et al. 2023 protocol* optimizer.

| Setting | Original Formulation (Semelak et al. 2023) | EasyHybrid Setting |
| :--- | :--- | :--- |
| Reaction coordinate space | Cartesian coordinates of selected atoms | Cartesian coordinates of selected atoms |
| Initial band | Linear in the RCS, remaining atoms from reactant | Linear in the RCS, other atoms from the reactant |
| Optimizer | Steepest descent from sampled means | Semelak et al. 2023 protocol |
| Step rule | Discrete thresholds on force norm | Authors' code (`MalbeccStepRule`, preset); Paper text (`PaperStepRule`, optional) |
| Tangent | Central secant (eq. 6 of ref. 29) | Central secant (preset) |
| Projection | Per-atom (authors' Fortran code) | Per-atom (preset) |
| Band scheme | Uncoupled re-spacing | Re-space images evenly (fixed by protocol) |
| Force metric | Largest atomic force norm | Largest atomic force (`atom_max`, preset) |
| Kabsch alignment | Required with independent per-image seeds | *Remove rigid-body drift* (`alignImages=True`, set explicitly) |

The **Analysis → FENEB Analysis** window provides six interactive views: **Summary** (plain-language convergence diagnostics and text report), **Convergence** (force, noise, displacement, and band length traces), **Profile** (averaged profile with 95% moving-block bootstrap band and per-iteration barrier trace), **Path** (thermal-width overlap ratios $r_j$ and 2D RCS projections), **Images** (per-image numerical table), and **Compare** (multi-run barrier comparison). Selected profile points can be imported directly into the 3D molecular viewer from `band.ptGeo` or `data_collection_traj/window<N>.ptGeo`.

## S2. `pyFENEB` Module Reference and Minimal Execution Script

**Table S2** lists the public modules, classes, and entry points of `addOns/pyFENEB/` and its EasyHybrid wrapper.

**Table S2.** Main modules, classes, and functions of `pyFENEB`.

| Module | Role | Main Classes and Functions |
| :--- | :--- | :--- |
| `FENEBCoordinate` | Reaction coordinate space | `Distance`, `Dihedral`, `AngleDotProduct`, `MultipleDistance`, `MultipleTether`; `Value`, `ValueFromCoordinates`, `Dedv`, `SetReference`, `GetReference` |
| `Band` | Chain of states | `FENEBBand`: `Distances`, `Tangent`, `ImprovedTangent`, `PerAtomTangent`, `PerAtomPerpendicular`, `Redistribute`, `RelaxSpacing`, `RelaxSpacingPerAtom`, `FreeEnergyProfile`, `ImageForce` |
| `ImageSampler` | Restrained MD per image | `SampleImage` (mean coordinate, mean force, block SE, drift, optional `.ptRes`/`.ptGeo` output) |
| `FIREOptimizer` | Band relaxation | `FIREOptimizer`, `FIREState` (with $\Delta t_\mathrm{min}$ floor and per-component step cap) |
| `FENEBOptimize` | Optimization loop and checkpoints | `FENEB_Optimize`, `FENEB_OptimizeEndpoint`, `LoadResume`, `AutomaticFIREOptions`, `PaperStepRule`, `MalbeccStepRule` |
| `MeanForce` | MD series statistics | `Mean`, `Std`, `Drift`, `BlockStandardError`, `MannKendall` |
| `FENEBAnalysis` | Post-processing | `LoadRun`, `LoadLegacyRun`, `ProfileStatistics`, `DefaultWindow`, `SuggestAveragingWindow`, `DriftTest`, `WindowOverlap`, `ConvergenceDiagnostics`, `Report`, `CompareRuns`, `AutocorrelationTime`, `BlockBootstrap`, `WriteProfileCSV`, `ImageStructures` |
| `src/pdynamo/p_methods/feneb.py` | EasyHybrid wrapper | `FENEBRun` (GUI-to-`pyFENEB` translation and external QC scratch isolation) |

The script below demonstrates a complete standalone pDynamo3 calculation using a 5-atom Cartesian RCS on AMBER inputs (`kJ mol⁻¹` and `kJ mol⁻¹ Å⁻¹` internal units) and post-processing with `FENEBAnalysis`:

```python
import pBabel, pMolecule                      # import order required by pDynamo3
from pBabel            import AmberTopologyFileReader, AmberCrdFileReader
from pCore             import Clone
from pMolecule.NBModel import NBModelFull
from addOns.pyFENEB    import FENEBCoordinate, FENEB_Optimize
from addOns.pyFENEB    import FENEBAnalysis as FA

RCS = [4, 6, 8, 14, 16]                       # 0-based atom indices defining the RCS
NIMAGES, KCAL = 15, 4.184

reactant = AmberCrdFileReader.PathToCoordinates3("reactant.rst7")
product  = AmberCrdFileReader.PathToCoordinates3("product.rst7")
system   = AmberTopologyFileReader.PathToSystem("reactant.prmtop")
system.DefineNBModel(NBModelFull.WithDefaults())
system.coordinates3 = Clone(reactant)

# . Restraint on Cartesian coordinates of RCS atoms (k = 1046 kJ mol-1 A-2 per component).
tether = FENEBCoordinate.MultipleTether("RCS", RCS, 1046.0, reactant)

# . Initial band: linear interpolation of RCS atoms; remaining atoms copied from reactant.
images, starts = [], []
for i in range(NIMAGES):
    t = i / (NIMAGES - 1.0)
    z = [(1.0 - t) * reactant[a, k] + t * product[a, k] for a in RCS for k in range(3)]
    c = Clone(reactant)
    for j, a in enumerate(RCS):
        for k in range(3):
            c[a, k] = z[3 * j + k]
    images.append(z)
    starts.append(c)

# . Band optimization (EasyHybrid Standard / FIRE defaults).
FENEB_Optimize(
    system, [tether], images, initialCoordinates=starts,
    maxIterations=100, equilibrationSteps=5000, productionSteps=5000,
    timeStep=0.001, temperature=300.0, collisionFrequency=25.0,
    optimizer="fire", bandScheme="redistribute", tangent="improved", projection="full",
    forceMetric="component_rms", forceTolerance=2.0, convergenceWindow=10,
    profileAveragingIterations=20, alignImages=True, numberOfProcesses=NIMAGES,
    trajectoryDirectory="feneb_run", restartFile="feneb_run/feneb.restart"
)

# . Post-processing: averaged barrier and autocorrelation-corrected bootstrap SE.
run = FA.LoadRun("feneb_run")
first, last = FA.DefaultWindow(run)
stats = FA.ProfileStatistics(run, first, last)
print("barrier = {:.2f} +- {:.2f} kcal/mol".format(
    stats["barrier"]["mean"] / KCAL, stats["barrier"]["se"] / KCAL
))
```

To reproduce the pre-2023 Fortran tutorial protocol (`src/pdynamo3-eh/examples/addOns/pyFENEB/FENEBALADVacuumPaper.py`), pre-optimize both endpoints with `FENEB_OptimizeEndpoint` ($k = 209.2\text{ kJ mol}^{-1}\text{ Å}^{-2}$, `forceTolerance=10.46`, `forceMetric="atom_max"`), and pass `optimizer="paper"`, `tangent="central"`, `projection="per_atom"`, `stepRule=MalbeccStepRule`, `forceMetric="atom_max"`, `spacingTolerance=0.001`, `spacingIterations=50000`, and `forceTolerance=-1.0` to `FENEB_Optimize`.

## S3. Detailed Simulation Parameters and Benchmark Data

**Table S3** compiles the complete validation benchmark parameters and outputs (`docs/FENEB/paper/data/tutorial13/summary.csv`), and **Table S4** summarizes the full simulation settings and convergence diagnostics for the LinB and β-PGM QC/MM calculations (`docs/FENEB/paper/data/summary.json` and `docs/FENEB/paper/data/README.md`).

**Table S3.** Complete parameters and results for the small-molecule validation benchmarks ($T = 300\text{ K}$, $\Delta t = 1\text{ fs}$, uncoupled redistribution). All atom indices are 0-based.

| System (Force Field) | RCS Definition ($D$) | $k$ | Images / MD per Iter. | Optimizer / Alignment | Iterations (Converged?) | Barrier ($\text{kcal mol}^{-1}$) | $\Delta A$ ($\text{kcal mol}^{-1}$) | Final Force Plateau |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Cyclohexane (DYFF) | Carbons `0,3,6,9,12,15` (18) | $1000\text{ kJ mol}^{-1}\text{ Å}^{-2}$ | 15 / 1 ps eq + 10 ps prod | FIRE, improved tangent, unaligned | 17 (Yes, `force` $\le 1.5\text{ kJ mol}^{-1}\text{ Å}^{-1}$) | $13.67 \pm 0.29$ ($57.2\text{ kJ mol}^{-1}$) | $7.13$ ($29.8\text{ kJ mol}^{-1}$) | $0.98 \pm 0.39\text{ kcal mol}^{-1}\text{ Å}^{-1}$ (`component_rms`) |
| Alanine dipeptide (AMBER) | Atoms `4,6,8,14,16` (15) | $1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$ | 15 / 5 ps eq + 5 ps prod | Paper (`per_atom`, `MalbeccStepRule`), unaligned, seed 1 | 100 (fixed) | $9.58 \pm 1.10$ | $4.14$ | $14.3 \pm 7.2\text{ kcal mol}^{-1}\text{ Å}^{-1}$ (`atom_max`) |
| Alanine dipeptide (AMBER) | Atoms `4,6,8,14,16` (15) | $1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$ | 15 / 5 ps eq + 5 ps prod | Paper (`per_atom`, `MalbeccStepRule`), aligned, seed 1 | 100 (fixed) | $8.12 \pm 0.34$ | $0.07$ | $4.95 \pm 0.95\text{ kcal mol}^{-1}\text{ Å}^{-1}$ (`atom_max`) |
| Alanine dipeptide (AMBER) | Atoms `4,6,8,14,16` (15) | $1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$ | 15 / 5 ps eq + 5 ps prod | Paper (`per_atom`, `MalbeccStepRule`), aligned, seed 2 | 100 (fixed) | $7.97 \pm 0.24$ | $-0.04$ | $5.07 \pm 1.41\text{ kcal mol}^{-1}\text{ Å}^{-1}$ (`atom_max`) |
| Alanine dipeptide (AMBER) | Atoms `4,6,8,14,16` (15) | $1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$ | 15 / 5 ps eq + 5 ps prod | Paper (`full`, `PaperStepRule`), aligned, seed 1 | 100 (fixed) | $7.83 \pm 0.43$ | $0.99$ | $6.13 \pm 1.58\text{ kcal mol}^{-1}\text{ Å}^{-1}$ (`atom_max`) |
| Alanine dipeptide (OPLS-AA) | Dihedrals $\phi,\psi$ (2) | $1.0\text{ kJ mol}^{-1}\text{ deg}^{-2}$ | 25 / 2 ps eq + 10 ps prod | FIRE, improved tangent | 101 (Yes, `force` $\le 0.05\text{ kJ mol}^{-1}\text{ deg}^{-1}$) | $7.95 \pm 0.28$ | $2.92 \pm 0.35$ | $0.020 \pm 0.004\text{ kcal mol}^{-1}\text{ deg}^{-1}$ (`component_rms`) |

**Table S4.** Detailed setup and convergence diagnostics for the QC/MM enzymatic simulations ($T = 300\text{ K}$, $\Delta t = 1\text{ fs}$, $\gamma = 25.0\text{ ps}^{-1}$, $2\text{ ps}$ equilibration $+ 5\text{ ps}$ production per image/iteration, $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$, 50 iterations, analysis window iterations 30–49).

| Property / Diagnostic | LinB (30 images, local) | LinB (60 images, cluster) | β-PGM (60 images, cluster) |
| :--- | :--- | :--- | :--- |
| Total / mobile / QM atoms | 4,629 / 778 / 13 (+ 2 link) | 4,629 / 778 / 13 (+ 2 link) | 9,395 / 2,806 / 64 (with 6 link) |
| QC / MM Hamiltonian | AM1 / AMBER (charge $-1$) | AM1 / AMBER (charge $-1$) | AM1/d-PhoT / AMBER (charge $-1$) |
| Cartesian RCS atoms ($D$) | 13 atoms ($D = 39$): Asp108 (`CB, HB2, HB3, CG, OD1, OD2`), 1-chlorobutane (`CL1, C2, H3, H4, C5, H6, H7`) | 13 atoms ($D = 39$): same as 30-image run | 64 QM atoms ($D = 192$) |
| Barrier image index | 13 | 25 | 30 |
| Averaged perpendicular force ($\text{kcal mol}^{-1}\text{ Å}^{-1}$) | $2.08$ ($8.69\text{ kJ mol}^{-1}\text{ Å}^{-1}$) | $1.30$ ($5.44\text{ kJ mol}^{-1}\text{ Å}^{-1}$) | $0.80$ ($3.36\text{ kJ mol}^{-1}\text{ Å}^{-1}$) |
| Barrier drift, $\Delta A_\mathrm{drift}$ ($\text{kcal mol}^{-1}$) | $+0.11 \pm 0.15$ | $-0.16 \pm 0.10$ | $-1.49 \pm 1.42$ |
| Largest window separation ($\sigma_x$) | $2.8$ | $1.7$ | $4.8$ (between windows 58–59) |
| Reference comparison | 1D US/WHAM: $19.6\text{ kcal mol}^{-1}$ | 1D US/WHAM: $19.6\text{ kcal mol}^{-1}$ | 2D PES scan: $5.4\text{ kcal mol}^{-1}$ (product $-8.8\text{ kcal mol}^{-1}$) |
