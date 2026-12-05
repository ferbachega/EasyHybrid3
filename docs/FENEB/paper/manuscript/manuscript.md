---
title: "Free-Energy Nudged Elastic Band in pDynamo: Implementation and QC/MM Case Studies"
journal: Journal of Computational Chemistry
status: revised draft (2026-11-30)
authors:
  - name: José Fernando Bachega
    affiliation: "Department of Pharmacosciences, Universidade Federal de Ciências da Saúde de Porto Alegre, Porto Alegre 90050-170 RS, Brazil"
    email: "ferbachega@ufcspa.edu.br"
    corresponding: true
  - name: Mariana Klein
    affiliation: "Universidade Federal de Ciências da Saúde de Porto Alegre, Porto Alegre 90050-170 RS, Brazil"
  - name: Johnathan Semelak
    affiliation: "Universidad de Buenos Aires, Facultad de Ciencias Exactas y Naturales, Departamento de Química Inorgánica, Analítica y Química Física, and CONICET-Universidad de Buenos Aires, Instituto de Química Física de los Materiales, Medio Ambiente y Energía (INQUIMAE), Ciudad Universitaria, Pabellón 2, C1428EHA Buenos Aires, Argentina"
  - name: Dário A. Estrin
    affiliation: "Universidad de Buenos Aires, Facultad de Ciencias Exactas y Naturales, Departamento de Química Inorgánica, Analítica y Química Física, and CONICET-Universidad de Buenos Aires, Instituto de Química Física de los Materiales, Medio Ambiente y Energía (INQUIMAE), Ciudad Universitaria, Pabellón 2, C1428EHA Buenos Aires, Argentina"
  - name: Martin J. Field
    affiliation: "Univ. Grenoble Alpes, CEA, CNRS, IBS, F-38000 Grenoble, France"
keywords: free-energy path; nudged elastic band; FENEB; restrained molecular dynamics; QC/MM; pDynamo; EasyHybrid
---

# Abstract

The free-energy nudged elastic band (FENEB) method identifies the most probable reaction path between two stable states of a molecular system at finite temperature. Each replica (image) of a discretized chain of states is guided by an effective mean force obtained from a short restrained molecular dynamics simulation, allowing the continuous free-energy profile along the transition path to be recovered by line integration without resorting to multi-dimensional histogram overlapping or parametric density approximations. We report a comprehensive, open-source implementation of FENEB within pDynamo, an object-oriented molecular modeling framework, accompanied by an interactive graphical environment in EasyHybrid. Our implementation features multiple tangent definitions (including the Henkelman–Jónsson improved tangent), uncoupled and coupled band dynamics, the Fast Inertial Relaxation Engine (FIRE) alongside the original heuristic step rules, automatic image alignment via Kabsch superposition to suppress unphysical rigid-body drift, deterministic parallel sampling with image-specific random seeds, fault-tolerant checkpoint/restart capabilities, remote high-performance computing dispatch, and an automated statistical analysis module that accounts for autocorrelation times via moving-block bootstrap. We rigorously validate the implementation against the original formulation and its reference Fortran code, reconciling subtle algorithmic differences in tangent projection, step-size criteria, and image alignment on benchmark systems (cyclohexane chair-to-twist-boat isomerization and alanine dipeptide in vacuo). Finally, we demonstrate the utility of FENEB on two challenging hybrid quantum-chemical/molecular mechanical (QC/MM) enzymatic systems: the $S_\mathrm{N}2$ dehalogenation step in haloalkane dehalogenase LinB (39-dimensional reaction coordinate space) and the concerted phosphoryl and proton transfer in β-phosphoglucomutase (192-dimensional reaction coordinate space). We discuss convergence criteria in the presence of thermodynamic sampling noise, computational scaling, the role of collective variable choices, and practical guidelines for free-energy path optimization in condensed-phase and biocatalytic reactions.

# 1. Introduction

Determining the reaction mechanisms and free-energy profiles of chemical transformations in solution and within enzyme active sites is a central objective of computational chemistry.[1–4] While minimum energy paths (MEPs) on potential energy surfaces (PES) provide fundamental insight into reaction coordinate geometries and intrinsic electronic barriers, finite-temperature thermal fluctuations, entropic contributions, and solvent or macromolecular reorganization frequently alter reaction topologies, shift transition-state ensembles, and govern kinetic rates.[5–8]

To explore reaction paths on potential energy surfaces, chain-of-states methods have established themselves as standard tools.[9] Among them, the nudged elastic band (NEB) method of Jónsson and co-workers[10–12] discretizes a path into a chain of replicated configurations (images) connected by fictitious harmonic springs. By projecting out the parallel component of the potential energy gradient and the perpendicular component of the inter-image spring forces, NEB prevents image collapse into energy minima and ensures an equispaced distribution along the path. Henkelman and Jónsson improved the method by introducing an asymmetric energy-weighted tangent definition that prevents corner-cutting and spurious loops on steep PES regions,[11] while the climbing-image NEB (CI-NEB) enables rigorous localization of saddle points.[12] Concurrently, the string method in Cartesian and collective variable spaces proposed by E, Ren, and Vanden-Eijnden offered an elegant alternative based on curve parameterization and redistribution.[13–15]

Transferring chain-of-states concepts to free-energy surfaces (FES) has motivated extensive methodological development.[16–18] Conventional enhanced-sampling techniques for computing free-energy profiles, such as umbrella sampling (US) coupled with the weighted histogram analysis method (WHAM)[19,20] or umbrella integration,[21,22] as well as metadynamics[23,24] and adaptive biasing force (ABF) methods,[25] typically require a predefined, low-dimensional set of collective variables (CVs). When the reaction coordinate involves concerted multi-atom motions, proton transfers, or extensive solvent reorganization—as commonly encountered in enzyme catalysis—identifying optimal one- or two-dimensional CVs without introducing substantial hysteresis or orthogonal bottlenecks is exceptionally challenging.[26,27] Moreover, umbrella sampling requires adequate spatial overlap among neighbouring probability distributions, which scales unfavorably when exploring multi-dimensional reaction coordinate spaces.[21,28]

To overcome these limitations, Semelak, Zeida, Foglia, and Estrin introduced the Free-Energy Nudged Elastic Band (FENEB) method.[29] FENEB retains the intuitive chain-of-states architecture of NEB, but drives each image with a thermodynamic mean force estimated from restrained molecular dynamics (MD) simulations in a designated reaction coordinate space (RCS). Because the free-energy profile along the band is obtained by line integration of the mean restraint forces, the method completely bypasses the need for multi-dimensional histogram overlap or spatial binning. Consequently, FENEB can be applied directly to high-dimensional reaction coordinate spaces, including the Cartesian coordinates of arbitrary active-site atom selections, with a computational cost that scales primarily with image sampling rather than the spatial dimensionality of the collective variables.[29]

Here, we present the implementation of FENEB as an open-source add-on (`pyFENEB`) for the pDynamo3 molecular modeling library,[30,31] seamlessly integrated with the EasyHybrid interactive visual environment.[32] Our implementation encompasses a comprehensive suite of path optimizers (including adaptive FIRE dynamics[33] and the original heuristic step rules), multiple tangent schemes, uncoupled redistribution and coupled elastic band formulations, deterministic parallel sampling, automated Kabsch alignment to eliminate rigid-body drift, and an advanced post-processing framework with moving-block bootstrap uncertainty analysis. 

We systematically compare our implementation with the original formulation and its reference Fortran code,[29] elucidating critical algorithmic nuances regarding full-space versus per-atom projections, convergence metrics, and rotational/translational degrees of freedom. We demonstrate the accuracy and efficiency of the method on canonical benchmarks (cyclohexane isomerization and alanine dipeptide conformational transitions) and showcase its practical performance on two full-scale hybrid QC/MM enzymatic transformations: the $S_\mathrm{N}2$ nucleophilic substitution catalyzed by haloalkane dehalogenase LinB (39-dimensional Cartesian RCS) and the multi-step phosphoryl/proton transfer catalyzed by β-phosphoglucomutase (192-dimensional Cartesian RCS). Finally, we provide in-depth discussions of convergence criteria in the presence of thermal sampling noise, the relative merits of Cartesian tethers versus curated internal collective variables, and computational best practices for free-energy path calculations in condensed phases.

# 2. Theory and Methods

## 2.1 Reaction Coordinate Space and Image Discretization

Let $\mathbf{x} \in \mathbb{R}^{3N_\mathrm{atoms}}$ represent the full Cartesian coordinates of the molecular system (the three-dimensional spatial coordinates $x, y, z$ of all atoms in the simulation, including the protein, ligands, solvent molecules, and counterions). Chemical transformations in macromolecular environments involve thousands of atoms, yet the chemical bond rearrangement or conformational transition itself is typically governed by a much smaller subset of key degrees of freedom. To make the problem tractable, a reaction coordinate space (RCS) is defined by a set of $D$ differentiable functions $\boldsymbol{\xi}(\mathbf{x}) = (\xi_1(\mathbf{x}), \dots, \xi_D(\mathbf{x}))$. The RCS serves as a dimensionality-reduction filter, projecting the immense coordinate space of the entire system onto a manageable set of geometric variables that track the chemical reaction while allowing the remaining unconstrained atoms (such as spectator solvent and protein residues) to thermally relax. The RCS may comprise internal coordinates (such as bond distances, angles, or dihedral angles), multiple-distance combinations (such as antisymmetric differences between forming and breaking bonds), or the absolute Cartesian coordinates of a selected subset of $M$ reactive atoms ($D = 3M$).

In rare-event simulation, observing a barrier-crossing event spontaneously in a standard molecular dynamics trajectory is virtually impossible within practical timescales (nanoseconds to microseconds), because the system spends most of its time trapped inside stable energy basins. Chain-of-states methods circumvent this timescale limitation by discretizing the continuous reaction pathway into an ordered chain of $N$ replicas or "images", denoted $\mathbf{z}_1, \dots, \mathbf{z}_N$, where each vector $\mathbf{z}_i \in \mathbb{R}^D$ represents the target configuration of image $i$ in the RCS. Conceptually, this chain of states resembles the consecutive frames of a film reel connecting the starting reactant to the final product. The terminal images $\mathbf{z}_1$ and $\mathbf{z}_N$ correspond to the reactant and product states, respectively, and are typically held fixed or separately optimized in their respective local minima. 

At finite temperature, an unrestrained simulation starting from a high-energy intermediate configuration would rapidly roll downhill back into the reactant or product wells. To maintain each image at its assigned stage along the transition, each image $i$ is subjected during every iteration to a harmonic restraint potential in the RCS:

$$
E_i(\mathbf{x}) = k \sum_{d=1}^D (\xi_d(\mathbf{x}) - z_{i,d})^2
$$

where $k$ is the harmonic force constant. The restraint acts as a set of virtual parabolic springs (or "tethers") that penalize deviations of the instantaneous coordinates $\boldsymbol{\xi}(\mathbf{x})$ from the assigned target position $\mathbf{z}_i$, effectively holding the system in place near image $i$ so that its local thermal ensemble can be sampled. We note that in pDynamo the harmonic restraint is written as $E = k (\Delta \xi)^2$, whereas the original FENEB formulation[29] employed the convention $E = \frac{1}{2} k_\mathrm{ref} (\Delta \xi)^2$. Thus, the force constants are related by $k = k_\mathrm{ref} / 2$. Throughout this work, an operational force constant of $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$ ($500\text{ kcal mol}^{-1}\text{ Å}^{-2}$, corresponding to $k_\mathrm{ref} = 1000\text{ kcal mol}^{-1}\text{ Å}^{-2}$) is adopted for Cartesian restraints unless specified otherwise, providing a stiff tether that maintains active-site configurations without freezing local bond vibrations.

## 2.2 Thermodynamic Mean Forces and Path Optimization

For each image $i$, a restrained molecular dynamics simulation of duration $t_\mathrm{sim}$ is executed at temperature $T$ using Langevin dynamics (a simulation technique that introduces friction and stochastic random forces to mimic collisions with a virtual thermal bath, ensuring proper temperature control). During this simulation, the reactive atoms thermally jiggle around their target $\mathbf{z}_i$, but also experience systematic net forces from the underlying potential energy surface whenever the target lies on a sloping region of the landscape. The time-averaged restraint force acting on the target vector $\mathbf{z}_i$ is obtained from the production trajectory:

$$
\langle \mathbf{F}_i \rangle = -\left\langle \frac{\partial E_i(\mathbf{x})}{\partial \mathbf{z}_i} \right\rangle = 2k \left\langle \boldsymbol{\xi}(\mathbf{x}) - \mathbf{z}_i \right\rangle
$$

By Newton's third law of action and reaction, the average force exerted by the virtual spring to hold the system at target $\mathbf{z}_i$ is equal and opposite to the average force exerted by the molecular system on the spring. Therefore, $\langle \mathbf{F}_i \rangle$ directly reveals the thermodynamic *mean force* (the negative gradient or slope of the Helmholtz free-energy surface at that point in the RCS). If the system is situated on a steep free-energy hillside, the molecular coordinates $\boldsymbol{\xi}(\mathbf{x})$ will be pulled downhill, causing the spring to stretch; the resulting average displacement $\langle \boldsymbol{\xi} - \mathbf{z}_i \rangle$ quantitatively measures the magnitude and direction of the free-energy slope.

To optimize the pathway, the chain of images must be steered toward the valley of lowest free energy connecting reactant and product (the minimum free-energy path, MFEP). The unit tangent vector $\hat{\boldsymbol{\tau}}_i$ at image $i$ defines the local orientation of the path (the direction pointing forward along the reaction progression). The tangent can be evaluated using central differences (the vector joining the neighbouring images $\mathbf{z}_{i-1}$ and $\mathbf{z}_{i+1}$), the bisector tangent (averaging the two adjacent segment directions), or the Henkelman–Jónsson improved tangent.[11] In simple central differences, when the path traverses steep ridges, the straight segment between neighbours can cut across high-energy terrain, causing the band to artificially "cut corners" or develop spurious kinks and loops. The improved tangent resolves this problem by evaluating the tangent direction preferentially toward the neighbouring image that possesses a higher free energy:

$$
\hat{\boldsymbol{\tau}}_i = \begin{cases} 
\boldsymbol{\tau}_i^+ / |\boldsymbol{\tau}_i^+|, & \text{if } A_{i+1} > A_i > A_{i-1} \\ 
\boldsymbol{\tau}_i^- / |\boldsymbol{\tau}_i^-|, & \text{if } A_{i+1} < A_i < A_{i-1} 
\end{cases}
$$

where $\boldsymbol{\tau}_i^+ = \mathbf{z}_{i+1} - \mathbf{z}_i$ and $\boldsymbol{\tau}_i^- = \mathbf{z}_i - \mathbf{z}_{i-1}$. When image $i$ represents an extremum (such as a transition state or local intermediate), a smooth weighted average based on the adjacent free-energy differences $\Delta A$ is employed.[11]

The central principle of the nudged elastic band approach is the decoupled projection of forces: if the images were simply relaxed along the full mean force $\langle \mathbf{F}_i \rangle$, they would slide downhill along the reaction direction and accumulate inside the reactant and product wells, leaving the critical transition-state region completely unpopulated. To prevent this image collapse while still allowing the band to relax into the reaction valley, the parallel component of the mean force along the tangent, $(\langle \mathbf{F}_i \rangle \cdot \hat{\boldsymbol{\tau}}_i) \hat{\boldsymbol{\tau}}_i$, is subtracted. The effective force $\mathbf{F}_{i,\perp}$ guiding image $i$ is strictly the perpendicular component:

$$
\mathbf{F}_{i,\perp} = \langle \mathbf{F}_i \rangle - (\langle \mathbf{F}_i \rangle \cdot \hat{\boldsymbol{\tau}}_i) \hat{\boldsymbol{\tau}}_i
$$

This perpendicular force acts sideways relative to the path, nudging each image toward the minimum free-energy valley without allowing it to slide down along the reaction progression.

To prevent images from spreading apart or clustering unevenly along the band, a spacing mechanism is required. In the coupled elastic band formulation, fictitious harmonic springs are added along the path tangent:

$$
\mathbf{F}_i^\mathrm{spring} = k_s (|\mathbf{z}_{i+1} - \mathbf{z}_i| - |\mathbf{z}_i - \mathbf{z}_{i-1}|) \hat{\boldsymbol{\tau}}_i
$$

yielding the total band force $\mathbf{F}_i^\mathrm{band} = \mathbf{F}_{i,\perp} + \mathbf{F}_i^\mathrm{spring}$. In this formulation, only the spring force acts along the tangent to maintain equidistant spacing between adjacent snapshots, while only the mean force acts perpendicular to the tangent to find the reaction valley. In the uncoupled (redistribute) formulation—which represents the default scheme in the original FENEB paper[29]—images are advanced solely by the perpendicular force $\mathbf{F}_{i,\perp}$, followed by an explicit geometric interpolation that re-spaces the images at equal arc-length distances along the curve like evenly spaced beads on a string.

Image target positions $\mathbf{z}_i$ are updated across iterations either via the heuristic step-size rule of Semelak et al.[29] (a steepest-descent protocol that adjusts step lengths between $0.0001\text{ Å}$ and $0.005\text{ Å}$ according to predefined force thresholds) or via the Fast Inertial Relaxation Engine (FIRE).[33] FIRE treats each image as a fictitious particle possessing artificial mass and momentum, accelerating along directions of steady force and applying numerical friction (damping) whenever the motion opposes the force, which dramatically accelerates convergence along narrow, curved valleys.

## 2.3 Free-Energy Profile Integration

In conventional potential-energy NEB, the output of the calculation is the potential energy $V(\mathbf{x})$ evaluated at each optimized image geometry. In FENEB, however, the target is the Helmholtz free energy $A$ (the thermodynamic state function that governs spontaneity, chemical equilibrium, and reaction rates at finite temperature, incorporating not only electronic and steric energies but also thermal vibrational entropy and the extensive conformational reorganization of the solvent and protein matrix). 

Because the thermodynamic mean force $\langle \mathbf{F}_i \rangle$ corresponds to the negative gradient of the free energy ($-\nabla_{\mathbf{z}} A$), the relative free energy along the path can be calculated via the fundamental theorem of calculus by integrating the mean force along the reaction path. Once the band achieves convergence, the free energy $A(s_i)$ at image $i$ along the cumulative arc length $s$ is obtained by trapezoidal numerical integration of the projected mean force:

$$
A(s_i) - A(s_1) = \int_{s_1}^{s_i} \left\langle \frac{\partial E}{\partial s} \right\rangle ds \approx \sum_{j=1}^{i-1} \frac{1}{2} \left( \langle \mathbf{F}_j \rangle \cdot \hat{\boldsymbol{\tau}}_j + \langle \mathbf{F}_{j+1} \rangle \cdot \hat{\boldsymbol{\tau}}_{j+1} \right) \Delta s_j
$$

where $\Delta s_j = |\mathbf{z}_{j+1} - \mathbf{z}_j|$ is the chord length of segment $j$. This line integration calculates the total reversible work required to move the system along the chain of states from reactant to product. Crucially, because this integral operates exclusively along the one-dimensional arc length $s$ of the path, the free energy is recovered directly without requiring multi-dimensional probability histograms, spatial binning, or overlap matrices, allowing FENEB to scale naturally to high-dimensional coordinate spaces.

Due to thermal kinetic energy ($k_\mathrm{B}T$), a molecular coordinate held by a harmonic restraint of stiffness $k$ naturally oscillates with a Gaussian spatial dispersion. The characteristic thermal width (standard deviation) of this fluctuation is given by the equipartition theorem:

$$
\sigma_x = \sqrt{\frac{k_\mathrm{B}T}{2k}}
$$

For the numerical trapezoidal integration to remain physically sound, the probability distributions of neighbouring sampling windows must overlap, ensuring that no unvisited "blind spots" exist along the pathway. This condition is preserved whenever the inter-image spacing $\Delta s$ satisfies $\Delta s \le 2\text{--}3 \sigma_x$.

{\color{red}
\textbf{[SUGESTÃO DE NOVA FIGURA 1 — Histogramas de Distribuição e Sobreposição entre Imagens]} 
Sugere-se adicionar aqui um gráfico com os histogramas de amostragem de coordenadas $P(\xi)$ de réplicas consecutivas ao longo do caminho reativo (ex.: para o ciclohexano ou LinB), evidenciando visualmente que a constante de mola utilizada ($k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$) assegura espaçamento entre imagens $\Delta s \le 2\text{--}3\sigma_x$ e uma sobreposição térmica contínua e uniforme entre as janelas, comprovando a solidez matemática e física da integração trapezoidal sem lacunas de amostragem.
}

## 2.4 Error Estimation and Convergence Diagnostics

Because molecular dynamics simulations over short timescales inherently exhibit stochastic thermal noise, reporting the free-energy profile or activation barrier from a single final iteration can be misleading. To obtain statistically sound results, free-energy profiles are averaged over an analysis window of the final $W$ iterations (typically $W = 10\text{--}20$) after the band has stabilized.

However, consecutive iterations in an iterative optimization are not statistically independent: because image targets are shifted by only small increments from one iteration to the next, iteration $k$ strongly resembles iteration $k-1$ (a phenomenon known as serial correlation or statistical memory). Applying standard textbook formulas for standard errors would overestimate the number of independent samples and falsely underestimate the true uncertainty. To correct for serial correlation, the integrated autocorrelation time $\tau_\mathrm{int}$ of the barrier time series (the number of iterations that must elapse before two barrier estimates become statistically uncorrelated) is calculated using Sokal's adaptive truncation estimator with window parameter $c = 5$:[34]

$$
\tau_\mathrm{int} = \frac{1}{2} + \sum_{t=1}^{M_\mathrm{cut}} \hat{\rho}(t)
$$

where $\hat{\rho}(t)$ is the normalized autocorrelation function at lag $t$, and $M_\mathrm{cut}$ is the cutoff lag determined dynamically by Sokal's criterion ($M_\mathrm{cut} \ge c \, \tau_\mathrm{int}$). The true number of independent observations, termed the effective sample size, is then:

$$
N_\mathrm{eff} = \frac{W}{2\tau_\mathrm{int}}
$$

For example, if an analysis window contains $W = 20$ iterations with an autocorrelation time of $\tau_\mathrm{int} = 2.0$, the effective sample size is only $N_\mathrm{eff} \approx 5$, reflecting that the 20 correlated iterations carry the statistical information of only 5 independent simulations.

To evaluate robust confidence intervals (95%) for the continuous free-energy profile $A(s)$ without assuming an idealized Gaussian distribution, we employ a moving-block bootstrap procedure.[34] Standard bootstrap randomly resamples individual data points, which destroys time-series correlation; the moving-block bootstrap instead resamples contiguous blocks of iterations of length $b = \lceil 2\tau_\mathrm{int} \rceil$, thereby preserving the underlying autocorrelation structure within each block while generating an empirical distribution of barrier heights.

Finally, to verify that the path optimization has truly completed rather than experiencing ongoing systematic drift (such as an enzyme active site continuing to slowly deform), a drift metric is computed:

$$
\Delta A_\mathrm{drift} = | \bar{A}_\mathrm{first} - \bar{A}_\mathrm{second} |
$$

which compares the mean activation barrier calculated from the first half of the analysis window ($\bar{A}_\mathrm{first}$) with that of the second half ($\bar{A}_\mathrm{second}$). If the drift $|\Delta A_\mathrm{drift}|$ is strictly smaller than the bootstrap standard error ($\mathrm{SE}$), the profile has reached stationary thermodynamic fluctuations around the minimum free-energy path, confirming numerical convergence.

# 3. Implementation in pDynamo and EasyHybrid

The overall computational workflow is summarized in **Figure 0**.

**Figure 0.** Computational architecture of FENEB in pDynamo and EasyHybrid. (A) System setup, reaction coordinate space (RCS) specification, initial band generation (via linear interpolation or growing string), and protocol definition in EasyHybrid. (B) Iterative optimization loop: parallel image sampling with restrained Langevin dynamics, mean force calculation, band force projection, optimizer step (FIRE or heuristic step rule), arc-length redistribution, and checkpoint logging (`feneb.restart` and `feneb_history.jsonl`). (C) Statistical analysis in EasyHybrid: profile averaging, autocorrelation correction, bootstrap confidence intervals, and 3D image trajectory inspection.

![Figure 0](../figures/paper/Fig0_pipeline.png)

## 3.1 Architecture of the pyFENEB Add-on

The FENEB functionality is implemented as a modular add-on (`pyFENEB`) within the pDynamo3 Python/C framework.[30] The core modules include:

- `FENEBCoordinate`: Manages diverse reaction coordinate spaces, including Cartesian tethers for arbitrary atom selections, multi-distance linear combinations, and dihedral angle spaces.
- `Band`: Represents the chain of states, evaluates tangents (central, bisector, improved), calculates segment arc lengths, and handles image redistribution.
- `ImageSampler`: Executes the restrained Langevin molecular dynamics for individual images, records sampling statistics, and computes the instantaneous and time-averaged restraint forces.
- `FIREOptimizer`: Adapts the Fast Inertial Relaxation Engine[33] for band relaxation, incorporating an essential time-step floor ($\Delta t_\mathrm{min}$) to prevent numerical freeze-out caused by sampling noise.
- `FENEBOptimize`: Drives the global iteration loop, evaluates stopping criteria, records per-iteration JSONL history (`feneb_history.jsonl`), and outputs binary checkpoint files (`feneb.restart`).
- `MeanForce` and `FENEBAnalysis`: Perform trapezoidal integration, calculate Sokal autocorrelation times, execute moving-block bootstrapping, and verify statistical convergence.

## 3.2 Optimizers, Tangent Schemes, and Projections

To facilitate rigorous comparisons, `pyFENEB` supports both the heuristic step-size rule from the original paper[29] and the damped-dynamics FIRE algorithm.[33] In FIRE, fictitious velocities are assigned to the band images and propagated along the net band force. When the power $P = \mathbf{F} \cdot \mathbf{v} > 0$, the time step $\Delta t$ is adaptively increased and velocities are steered towards the force direction; when $P \le 0$, velocities are zeroed and $\Delta t$ is decreased. Because stochastic force noise in short MD runs can cause $P \le 0$ persistently, our implementation enforces a minimum time-step floor, avoiding artificial stagnation.

Tangents can be evaluated in full $3M$-dimensional space or using per-atom projections. Furthermore, the band can be relaxed using coupled springs or uncoupled chord-length redistribution.

## 3.3 Kabsch Image Alignment

When Cartesian coordinates of a selected group of atoms are employed as the RCS without periodic boundary conditions, stochastic fluctuations in restrained MD induce independent rigid-body translation and rotation of each image. Over successive iterations, this causes the chain of states to rotate and drift asymmetrically, creating artificial arc-length elongation, inflating the perpendicular force norm, and biasing the barrier estimate upwards.

To resolve this issue, `pyFENEB` incorporates an automatic Kabsch alignment procedure (`alignImages = True`). At the conclusion of each iteration, every image target $\mathbf{z}_i$ and its corresponding molecular structure are rigidly aligned onto the reference image ($\mathbf{z}_1$), eliminating global translational and rotational variances without distorting internal chemical deformations.

## 3.4 Parallelization and Exact Reproducibility

Image sampling is parallelized across multiple CPU cores using an asynchronous process pool created once per run. To ensure strict numerical reproducibility regardless of the allocated process count, each image $i$ at iteration $k$ receives a dedicated pseudo-random number stream generated via NumPy's `SeedSequence` seeded by a deterministic combination of the master run seed, image index, and iteration number. This eliminates the spurious cross-image noise correlations that occur when integrators rely on system-clock initialization.

Complete simulation state—including band targets, atomic positions, velocities, optimizer parameters, and random seeds—is serialized to `feneb.restart`. A resumed simulation reproduces an uninterrupted execution bit-for-bit, as validated in our test suite (`tests/test_feneb_resume.py`).

## 3.5 EasyHybrid Graphical Interface and Remote Dispatch

FENEB is fully integrated into the EasyHybrid graphical user interface.[32] The setup window is organized in tabs that follow the stages of the method: **Reaction Coordinates** (type of reaction coordinate space and selected atoms), **Initial Band** (number of images, interpolation and optional endpoint optimization) and **Band Optimization** (optimizer, iteration limit, force tolerance, convergence and statistics, and an expert section with band scheme, tangent, projection and step rule). Section 3.6 describes each option.

The built-in analysis window interactively displays the real-time or completed free-energy profile with shaded 95% bootstrap confidence bands, the iteration-dependent force convergence, window overlap diagnostics, and 3D visualization of any selected image along the band. Additionally, EasyHybrid's remote execution architecture allows FENEB calculations to be submitted seamlessly to remote clusters via SLURM or SSH with automated checkpoint synchronization.

{\color{red}
\textbf{[SUGESTÃO DE NOVA FIGURA 2 — Workflow e Interface Gráfica Interativa do EasyHybrid]} 
Sugere-se incluir aqui uma figura com capturas reais da interface gráfica do EasyHybrid para evidenciar a praticidade e a usabilidade do método: \textbf{Painel (a)} Janela de configuração do FENEB exibindo a organização em três níveis de controle (Basic, Advanced, Expert) com a seleção visual dos átomos do RCS no visualizador molecular 3D; \textbf{Painel (b)} Janela de Análise do FENEB exibindo o perfil interativo de energia livre com bandas de confiança bootstrap (95\%), a matriz/heatmap de sobreposição entre janelas adjacentes e a estrutura 3D de qualquer imagem inspecionada diretamente ao clicar no perfil. Isso aumenta significativamente o apelo metodológico e prático para a comunidade de modelagem molecular.
}

## 3.6 Configuration Options in the EasyHybrid Interface

The options below are those exposed in the EasyHybrid FENEB window. Each entry states what the option does and when it is used. Table 3 in Section 4 lists the settings that reproduce the original formulation.

**Initial band.** *Linear in the RCS, other atoms from the reactant* (Semelak et al. 2023) interpolates the reaction coordinate space linearly between reactant and product. The remaining atoms are copied from the reactant without relaxation; the equilibration of each image relaxes them. The option is inexpensive and is the choice of the original paper. *Growing string (pDynamo, all atoms, relaxed)* generates the intermediate images with the growing-string method (`GrowingStringInitialPath`), relaxing all atoms of each image under a tangent constraint. It costs more, but every image starts from a relaxed structure, which helps when reactant and product differ strongly. The default is linear for a Cartesian RCS and growing string otherwise. An optional step relaxes both endpoints to the nearest free-energy minimum before the band is built.

**Reaction coordinate space.** *Collective variables* (distances, multiple distances, dihedrals; one or two scalar coordinates) define a one- or two-dimensional space, with restraint $E = k(\xi - \xi_0)^2$, as in umbrella sampling. *Cartesian coordinates of selected atoms* is the reaction coordinate space of Semelak et al.: three dimensions per selected atom, each atom restrained to its own reference position with $E = k\lvert\mathbf{r} - \mathbf{r}_0\rvert^2$. The selected atoms should define the process, for example the atoms that form and break bonds and their hydrogens. This option needs per-image structures (reactant/product, a trajectory or a multi-frame object).

**Optimizer.** *Standard (FIRE)* is damped dynamics with velocity mixing. Its step is chosen from the stiffness of the restraint, it usually converges in fewer iterations, and it needs no hand-tuned thresholds. *Semelak et al. 2023 protocol* moves each image by steepest descent along the mean perpendicular force, with a step length set by threshold rules on the force magnitude. It reproduces the original formulation, including the force plateau of Figure 4, but the step does not adapt beyond those thresholds and convergence can be slower. Selecting the protocol also sets the tangent, projection, step rule and band scheme (below), so that they match the original formulation.

**Force metric.** Reduces the force on each image to one number for the tolerance and the log. *Largest atomic force* (the metric of the original paper) takes the largest per-atom force norm. *RMS over atoms* takes the root mean square of the per-atom norms, and *RMS over components* the root mean square over all Cartesian or restraint components. Values are comparable only within the same metric, so the metric must be stated whenever force values are reported. The defaults are RMS over components for the standard optimizer and the largest atomic force for the protocol.

**Band scheme.** *Re-space images evenly after each step* (uncoupled) moves each image along its own perpendicular force and then re-spaces the images to equal arc length. This is the scheme of the original paper and is required by its protocol. *Spring forces* (coupled NEB, Henkelman–Jónsson) connects neighbouring images with springs (default constant 10). It distributes the images automatically but converges more slowly with noisy forces.

**Tangent.** The direction along the band in which the force is removed. *Improved* (Henkelman–Jónsson) uses the energies of the neighbouring images to choose the direction and avoids kinks in the band; it is the default for the standard optimizer. *Bisector* averages the normalized segments to the two neighbours. *Central secant* (eq. 6 of the original paper) uses the difference between the two neighbours; it is the default for the protocol.

**Projection** (protocol with a Cartesian RCS only). *Whole reaction coordinate space* applies the projections of eqs. 5–7 to the full space. *Per atom* gives each atom its own tangent, perpendicular force and spring, as in the authors' program, and reproduces the force plateau of Figure 4. The barrier is the same with either choice (Table 2).

**Step rule** (protocol only). Sets the step length as a function of the force magnitude. *Paper text* uses the thresholds written in the paper (0.005, 0.002 and 0.0001 above 5 and 2.5 kcal mol$^{-1}$ Å$^{-1}$). *Authors' code* uses the thresholds of the authors' program (0.005, 0.002, 0.001 and 0.0001 above 11.5, 2.3 and 0.23) [TODO: confirm units of the authors' code thresholds against the Fortran source]. The protocol selects the authors' code by default.

**Convergence and statistics.** The force tolerance is compared with the force averaged over the convergence window (default 10 iterations), so that sampling noise averages out. An optional displacement tolerance stops a band that no longer moves even when the noisy force remains above the tolerance. The reported profile is the mean and standard deviation of the last 20 iterations by default. The random seed is automatic unless set, and the value used is written to `output.log`.

## 3.7 Implementation Summary and Usage

The add-on has eight modules in `addOns/pyFENEB/`. Table 3a lists the entry points a user needs; the remaining functions are internal to the optimization loop.

**Table 3a.** Main modules and functions of `pyFENEB`.

| Module                                        | Role                        | Main functions and classes                                                                                                                                                                     |
| --------------------------------------------- | --------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `FENEBCoordinate`                             | Reaction coordinate space   | `Distance`, `Dihedral`, `AngleDotProduct`, `MultipleDistance`, `MultipleTether` (Cartesian RCS); `Value`, `Dedv`, `SetReference`                                                               |
| `Band`                                        | Chain of images             | `FENEBBand`: `Distances`, `Tangent`, `ImprovedTangent`, `PerAtomTangent`, `RelaxSpacing`, `RelaxSpacingPerAtom`, `FreeEnergyProfile`                                                           |
| `ImageSampler`                                | Restrained MD per image     | `SampleImage` (mean force and its block standard error)                                                                                                                                        |
| `FIREOptimizer`                               | Band relaxation             | `FIREOptimizer`, `FIREState`                                                                                                                                                                   |
| `FENEBOptimize`                               | Iteration loop, checkpoints | `FENEB_Optimize`, `FENEB_OptimizeEndpoint`, `LoadResume`, `PaperStepRule`, `MalbeccStepRule`, `AutomaticFIREOptions`                                                                           |
| `MeanForce`                                   | Statistics of force series  | `Mean`, `Std`, `Drift`, `BlockStandardError`, `MannKendall`                                                                                                                                    |
| `FENEBAnalysis`                               | Post-processing             | `LoadRun`, `LoadLegacyRun`, `ProfileStatistics`, `DefaultWindow`, `DriftTest`, `WindowOverlap`, `ConvergenceDiagnostics`, `Report`, `AutocorrelationTime`, `BlockBootstrap`, `WriteProfileCSV` |
| `src/pdynamo/p_methods/feneb.py` (EasyHybrid) | Interface wrapper           | Translates the window settings into the calls above                                                                                                                                            |

The minimal script below runs FENEB on a system built from AMBER files. It uses the Cartesian RCS of five atoms, the default EasyHybrid settings (FIRE, improved tangent, whole-space projection, component RMS force metric, aligned images) and reports the barrier as the mean of the last 20 profiles. Energies are in kJ mol$^{-1}$ and forces in kJ mol$^{-1}$ Å$^{-1}$, as in pDynamo.

```python
import pBabel, pMolecule                      # import order required by pyFENEB
from pBabel     import AmberTopologyFileReader, AmberCrdFileReader
from pCore      import Clone
from pMolecule.NBModel import NBModelFull
from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize
from addOns.pyFENEB import FENEBAnalysis as FA

RCS = [4, 6, 8, 14, 16]                       # atoms defining the reaction coordinate space
NIMAGES, KCAL = 15, 4.184

reactant = AmberCrdFileReader.PathToCoordinates3("reactant.rst7")
product  = AmberCrdFileReader.PathToCoordinates3("product.rst7")
system   = AmberTopologyFileReader.PathToSystem("reactant.prmtop")
system.DefineNBModel(NBModelFull.WithDefaults())
system.coordinates3 = Clone(reactant)

# . Restraint on the Cartesian coordinates of the RCS atoms (k in kJ mol-1 A-2 per component).
tether = FENEBCoordinate.MultipleTether("RCS", RCS, 1046.0, reactant)

# . Initial band: linear interpolation of the RCS atoms; other atoms from the reactant.
images, starts = [], []
for i in range(NIMAGES):
    t = i / (NIMAGES - 1.0)
    z = [(1.0 - t) * reactant[a, k] + t * product[a, k] for a in RCS for k in range(3)]
    c = Clone(reactant)
    for j, a in enumerate(RCS):
        for k in range(3):
            c[a, k] = z[3 * j + k]
    images.append(z); starts.append(c)

# . Band optimization (EasyHybrid default settings).
FENEB_Optimize(system, [tether], images, initialCoordinates=starts,
               maxIterations=100, equilibrationSteps=5000, productionSteps=5000,
               timeStep=0.001, temperature=300.0, collisionFrequency=25.0,
               optimizer="fire", bandScheme="redistribute", tangent="improved", projection="full",
               forceMetric="component_rms", forceTolerance=2.0, convergenceWindow=10,
               profileAveragingIterations=20, alignImages=True, numberOfProcesses=NIMAGES,
               trajectoryDirectory="feneb_run", restartFile="feneb_run/feneb.restart")

# . Analysis: barrier as the mean over the last 20 profiles, with bootstrap standard error.
run   = FA.LoadRun("feneb_run")
first, last = FA.DefaultWindow(run)
stats = FA.ProfileStatistics(run, first, last)
print("barrier = {:.2f} +- {:.2f} kcal/mol".format(stats["barrier"]["mean"] / KCAL,
                                                  stats["barrier"]["se"] / KCAL))
```

For the Semelak et al. protocol, replace the optimization arguments by `optimizer="paper"`, `tangent="central"`, `projection="per_atom"`, `stepRule=MalbeccStepRule`, `forceMetric="atom_max"` and `forceTolerance=-1.0` (run all iterations), and optimize both endpoints first with `FENEB_OptimizeEndpoint`, as in `src/pdynamo3-eh/examples/addOns/pyFENEB/FENEBALADVacuumPaper.py`.

# 4. Comparison with the Original Formulation

We conducted a detailed algorithmic comparison between `pyFENEB`, the original Fortran code of Semelak et al. (`MALBECC/feneb`, commit `f1ff54f`), and the independent implementation in `adaptive_sampling` (Ochsenfeld group).[29,35] **Table 1** summarizes the key algorithmic features.

**Table 1.** Algorithmic comparison across FENEB implementations.

| Feature                | Paper Text (Semelak 2023)[29]                                                                                   | Original Fortran Code (`MALBECC/feneb`)                                                                          | `adaptive_sampling`[35]          | `pyFENEB` (This Work)                               |
| ---------------------- | --------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------- | -------------------------------- | --------------------------------------------------- |
| **Tangent**            | Central, full $3M$ space                                                                                        | Per-atom; central (pre-2023) or bisector                                                                         | Full space; bisector or improved | Full space; central, bisector, or improved          |
| **Projection**         | Full space                                                                                                      | Per-atom                                                                                                         | Full space                       | Full space or per-atom                              |
| **Step Rule**          | Heuristic: 0.005, 0.002, 0.0001 Å for forces $> 5$, $2.5\text{--}5$, $< 2.5\text{ kcal mol}^{-1}\text{ Å}^{-1}$ | Heuristic: 0.005, 0.002, 0.001, 0.0001 Å for forces $\ge 11.5$, $2.3\text{--}11.5$, $0.23\text{--}2.3$, $< 0.23$ | Heuristic or gradient descent    | Paper rule, original code rule, or FIRE             |
| **Convergence Metric** | Max RMS of atomic gradients                                                                                     | Max atomic norm over images/atoms (`atom_max`)                                                                   | Max atomic norm                  | Selectable: `atom_max`, `atom_rms`, `component_rms` |
| **Image Spacing**      | Spring relaxation to gaps $< 10^{-4}\text{ Å}$                                                                  | Per-atom springs; convergence checked on last atom                                                               | Full-space springs               | Full-space chords or springs                        |
| **Image Alignment**    | None                                                                                                            | None                                                                                                             | None                             | Optional Kabsch alignment                           |
| **Random Seeds**       | Random                                                                                                          | Fixed (`ig=2022` in tutorial)                                                                                    | External                         | Deterministic `SeedSequence` per image/step         |

A significant finding is that the original Fortran implementation evaluates tangents, projections, and spring relaxations *per atom*, whereas the published paper text describes operations in the full $3M$-dimensional space. Furthermore, the numerical force thresholds governing step-size selection in the code (11.5, 2.3, 0.23 $\text{kcal mol}^{-1}\text{ Å}^{-1}$) differ by a factor of ~2.3–4.6 from the values reported in the paper text (5, 2.5 $\text{kcal mol}^{-1}\text{ Å}^{-1}$).

**Alanine Dipeptide Benchmark (AMBER, in vacuo).** To quantify the physical impact of these differences, we simulated the $C_{7\mathrm{eq}} \to C_{7\mathrm{ax}}$ transition of alanine dipeptide in vacuo using the exact AMBER parameters and starting structures from the original MALBECC tutorial (15 images, $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$, 100 iterations of 10 ps per image). The results are presented in **Table 2**.

**Table 2.** Alanine dipeptide barrier and perpendicular force plateau under different formulation choices (mean of final 20 iterations).

| Formulation Variant                                    | Free-Energy Barrier ($\text{kcal mol}^{-1}$)         | Perpendicular Force Plateau ($\text{kcal mol}^{-1}\text{ Å}^{-1}$) | Band Arc Length (Å) |
| ------------------------------------------------------ | ---------------------------------------------------- | ------------------------------------------------------------------ | ------------------- |
| Per-atom, unaligned (original code choices)            | $9.58 \pm 1.10$                                      | $14.3 \pm 6.8$                                                     | 1.77                |
| Per-atom, aligned ("reimplemented authors' algorithm") | $8.12 \pm 0.34$ (seed 1)<br>$7.97 \pm 0.24$ (seed 2) | $4.95 \pm 0.90$<br>$5.07 \pm 1.33$                                 | 0.90                |
| Full-space, aligned (paper text equations)             | $7.83 \pm 0.43$                                      | $6.13 \pm 1.50$                                                    | 1.41                |
| Original Paper (Semelak et al. 2023)[29]               | $8.0$                                                | $5 \pm 2$                                                          | —                   |

As shown in Table 2, both aligned variants reproduce the reference free-energy barrier ($8.0\text{ kcal mol}^{-1}$) within statistical error. However, only the per-atom projection with Kabsch alignment accurately reproduces the characteristic perpendicular force plateau of $\sim 5\text{ kcal mol}^{-1}\text{ Å}^{-1}$ reported by Semelak et al.[29] Without alignment, unphysical rotational diffusion inflates the apparent perpendicular force to $> 14\text{ kcal mol}^{-1}\text{ Å}^{-1}$, lengthens the band to $1.77\text{ Å}$, and overestimates the barrier by $\sim 1.6\text{ kcal mol}^{-1}$.

**Reproducing the original formulation in the interface.** Table 3 lists the settings needed to reproduce the original formulation in EasyHybrid. Selecting the Semelak et al. 2023 protocol sets the optimizer-dependent options at once, so the remaining choices are the reaction coordinate space, the initial band and the alignment option, which the protocol does not change.

**Table 3.** Settings for reproducing the original formulation in EasyHybrid. Entries marked "preset" are set automatically when the Semelak et al. 2023 optimizer is selected.

| Setting                   | Original formulation (Semelak et al. 2023) | EasyHybrid setting                                     |
| ------------------------- | ------------------------------------------ | ------------------------------------------------------ |
| Reaction coordinate space | Cartesian coordinates of selected atoms    | Cartesian coordinates of selected atoms                |
| Initial band              | Linear in the RCS                          | Linear in the RCS, other atoms from the reactant       |
| Optimizer                 | Steepest descent on the mean force         | Semelak et al. 2023 protocol                           |
| Step rule                 | Thresholds in the paper text               | Authors' code (preset); paper text optional            |
| Tangent                   | Central secant (eq. 6)                     | Central secant (preset)                                |
| Projection                | Per atom (authors' program)                | Per atom (preset)                                      |
| Band scheme               | Uncoupled re-spacing                       | Re-space images evenly (fixed by the protocol)         |
| Force metric              | Largest atomic force                       | Largest atomic force (preset)                          |
| Kabsch alignment          | Aligned runs in Table 2                    | Optional; not changed by the preset, enable explicitly |

# 5. Case Studies

## 5.1 Cyclohexane Chair-to-Twist-Boat Conformational Transition

As an initial validation on a well-defined potential energy surface, we investigated the chair $\to$ twist-boat conformational transition of cyclohexane modelled with the DYFF force field.[32] The reaction coordinate space was defined by the Cartesian coordinates of the six ring carbon atoms ($D = 18$). The band comprised 15 images with $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$, optimized using FIRE.

The resulting free-energy profile and stationary-point energetics are displayed in **Figure 4**. FENEB yields a free-energy barrier for the half-chair transition state of $57.2\text{ kJ mol}^{-1}$ ($13.67\text{ kcal mol}^{-1}$) and a twist-boat product free energy of $29.8\text{ kJ mol}^{-1}$ ($7.12\text{ kcal mol}^{-1}$) relative to the chair conformer. These values show outstanding agreement with an independent harmonic reference calculation performed on the same surface with identical restraints ($57.4\text{ kJ mol}^{-1}$ and $30.0\text{ kJ mol}^{-1}$, respectively; deviation $< 0.2\text{ kJ mol}^{-1}$), confirming the accuracy of the line integration and restraint dynamics.

**Figure 4.** Cyclohexane chair $\to$ twist-boat isomerization (DYFF, FIRE optimizer, 15 images). (a) Averaged free-energy profile (mean $\pm$ SD) compared with the minimum energy path from potential-energy NEB (dashed line). (b) Stationary point energies for the half-chair transition state and twist-boat intermediate from FENEB, the harmonic reference, and the potential energy surface.

![Figure 4](../figures/paper/Fig4_cyclohexane.png)

## 5.2 Alanine Dipeptide in Vacuo: AMBER vs. OPLS-AA

We next examined the $C_{7\mathrm{eq}} \to C_{7\mathrm{ax}}$ transition of alanine dipeptide comparing the Cartesian RCS protocol with an internal coordinate RCS. **Figure 5** displays the convergence profiles and force histories for the AMBER variants, highlighting the stabilization of the force plateau near $5\text{ kcal mol}^{-1}\text{ Å}^{-1}$ when alignment is activated.

**Figure 5.** Alanine dipeptide conformational transition (AMBER, 15 images, 100 iterations). (a) Averaged free-energy profiles (shaded regions indicate $\pm$SD over the last 20 iterations). (b) Maximum atomic RMS perpendicular force per iteration. The grey band denotes the reference plateau of $5 \pm 1\text{ kcal mol}^{-1}\text{ Å}^{-1}$ from Semelak et al.[29]; the unaligned variant fails to reach the plateau due to rotational drift.

![Figure 5](../figures/paper/Fig5_alad_amber_variants.png)

When evaluated in the dihedral angle space $\boldsymbol{\xi} = (\phi, \psi)$ using the OPLS-AA force field with FIRE, FENEB converged within 45 iterations to a barrier of $7.95\text{ kcal mol}^{-1}$. **Figure 6** overlays the converged FENEB bands on relaxed 2D potential energy surfaces for both AMBER and OPLS-AA. While both force fields yield comparable barrier heights ($\sim 8.0\text{ kcal mol}^{-1}$), OPLS-AA places the $C_{7\mathrm{ax}}$ minimum $2.9\text{ kcal mol}^{-1}$ above $C_{7\mathrm{eq}}$, whereas AMBER yields nearly isoenergetic minima ($\Delta A \approx 0$). This demonstrates that FENEB accurately traces the underlying force field thermodynamics without artifacts.

**Figure 6.** Optimized FENEB bands overlaid on 2D relaxed potential energy surfaces $E(\phi, \psi)$ for alanine dipeptide. (a) AMBER force field (Cartesian RCS, aligned per-atom formulation, seed 1); (b) OPLS-AA force field (dihedral angle RCS, FIRE optimizer). Contours are spaced every $2\text{ kcal mol}^{-1}$.

![Figure 6](../figures/paper/Fig6_alad_phipsi_band.png)

{\color{red}
\textbf{[SUGESTÃO DE NOVA FIGURA 3 — Comparativo de Desempenho dos Otimizadores: FIRE vs. Regra Heurística do Paper]} 
Sugere-se incluir um gráfico comparativo de convergência (número de iterações vs. comprimento da banda e evolução da barreira de energia livre) confrontando o otimizador FIRE com a regra de passos discretos/heurísticos de Semelak et al. para o ciclohexano ou alanina dipeptídeo. Isso ilustrará com dados quantitativos como o amortecimento inercial do FIRE converge a cadeia de estados em menos de 20 iterações (reduzindo o tempo de amostragem em mais de 70\%) e evita o aprisionamento em oscilações transversais em vales curvos.
}

## 5.3 Haloalkane Dehalogenase LinB: $S_\mathrm{N}2$ Nucleophilic Attack (AM1/AMBER)

{\color{red}
\textbf{[SUGESTÃO DE NOVA FIGURA 4 — Representação Estrutural 3D dos RCS nos Sítios Ativos Enzimáticos]} 
Sugere-se incluir uma figura molecular tridimensional detalhada dos sítios catalíticos com renderização molecular: \textbf{Painel (a)} Sítio ativo da haloalcano desalogênase LinB destacando os 13 átomos do RCS cartesiano (Asp108 e 1-clorobutano), indicando as distâncias críticas de ataque $\mathrm{C2}-\mathrm{OD1}$ e quebra $\mathrm{C2}-\mathrm{CL1}$, comparando a banda inicial linear com a banda relaxada no estado de transição; \textbf{Painel (b)} Sítio catalítico da β-fosfoglicomutase evidenciando os 64 átomos do RCS cartesiano (G16P, Asp8, Asp10, $\mathrm{Mg}^{2+}$ e águas coordenadas), exibindo setas vetoriais de deslocamento atômico durante a transferência acoplada de fosforila e próton. Essa representação proporcionará clareza química direta aos leitores sobre a abrangência do RCS cartesiano em macromoléculas.
}

To assess FENEB on a macromolecular biocatalyst, we investigated the carbon–halogen bond cleavage in haloalkane dehalogenase LinB catalyzed by nucleophilic attack of Asp108 on 1-chlorobutane (**Figure 1** and **Figure 2a**).[36] The simulation system was constructed from the crystal structure (PDB ID: 1CV2) solvated in a periodic water box (4,629 atoms total). The hybrid QC/MM Hamiltonian treated 15 atoms quantum-mechanically using the AM1 semi-empirical model (the carboxylate group of nucleophile Asp108, the 1-chlorobutane substrate, and boundary link atoms; net charge $-1$), while the remainder of the protein and solvent were modelled with the AMBER99SB force field.

![](/home/fernando/.var/app/com.github.marktext.marktext/config/marktext/images/2026-12-04-14-13-59-image.png)

The reaction coordinate space comprised the Cartesian coordinates of 13 key active-site atoms ($D = 39$): the side-chain atoms of Asp108 (CB, HB2, HB3, CG, OD1, OD2) and the substrate atoms involved in nucleophilic substitution (CL1, C2, H3, H4, C5, H6, H7), tethered with $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$. Simulations were carried out at 300 K using FIRE, improved tangents, Kabsch alignment, and 50 optimization iterations (5 ps production per image/iteration). Two independent runs were conducted: a 30-image band on a 32-core workstation and a 60-image band on a high-performance computing cluster.

![](/home/fernando/.var/app/com.github.marktext.marktext/config/marktext/images/2026-12-04-14-13-36-image.png)

The resulting free-energy profiles are depicted in **Figure 2a**. The 30-image and 60-image simulations yield free-energy barriers of $15.91 \pm 0.19\text{ kcal mol}^{-1}$ and $16.81 \pm 0.10\text{ kcal mol}^{-1}$, respectively, with identical reaction free energies of $\Delta A = -6.28 \pm 0.08\text{ kcal mol}^{-1}$. For comparison, an umbrella sampling calculation conducted on the same system along an antisymmetric multiple-distance coordinate $\xi = d(\mathrm{C2}-\mathrm{CL1}) - d(\mathrm{C2}-\mathrm{OD1})$ (30 windows, $k = 2000\text{ kJ mol}^{-1}\text{ Å}^{-2}$, 50 ps per window, WHAM analysis) yielded a barrier of $19.6\text{ kcal mol}^{-1}$ ($82\text{ kJ mol}^{-1}$).[32]

As shown in **Figure 1**, both LinB runs exhibited stable barrier values over iterations 30–49 with zero drift ($+0.11 \pm 0.15\text{ kcal mol}^{-1}$), but the instantaneous perpendicular RMS force remained at $\sim 4.0--4.6\text{ kcal mol}^{-1}\text{ Å}^{-1}$. Because the thermal sampling noise for 5 ps MD trajectories is $\sigma_F \approx 0.50\text{ kcal mol}^{-1}\text{ Å}^{-1}$, the driving forces exceeded the noise floor, indicating that although the energetic barrier had reached a stationary plateau, conformational relaxation of the surrounding protein environment was still ongoing.

## 5.4 β-Phosphoglucomutase: Coupled Phosphoryl and Proton Transfer

We further applied FENEB to β-phosphoglucomutase (β-PGM), an enzyme that catalyzes the interconversion of β-D-glucose 1-phosphate to D-glucose 6-phosphate via a β-D-glucose 1,6-bisphosphate (G16P) intermediate.[37,38] This reaction involves simultaneous or sequential phosphoryl transfer from G16P to nucleophile Asp8 and general-acid proton transfer from Asp10 to the leaving oxygen O1 of G16P.



![](/home/fernando/.var/app/com.github.marktext.marktext/config/marktext/images/2026-12-04-14-14-59-image.png)



The QC/MM model contained 9,395 atoms (2,806 mobile atoms in a 25 Å active-site sphere). The quantum region comprised 64 atoms (G16P, the protonated Asp10 side chain, catalytic Asp8, Asp170, Lys145, the catalytic $\mathrm{Mg}^{2+}$ ion, two coordinating water molecules, and 6 boundary link atoms; net charge $-1$), described with the AM1/d-PhoT semi-empirical Hamiltonian reparametrized specifically for pentacoordinate phosphorus chemistry,[39,40] embedded in the AMBER force field.

The RCS was defined by the Cartesian coordinates of all 64 QC atoms ($D = 192$ dimensions), restrained with $k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$. The simulation employed 60 images and was propagated for 50 iterations on an HPC cluster using FIRE. The averaged free-energy profile over the final 20 iterations is shown in **Figure 2b**, and convergence diagnostics appear in **Figure 1**.

The calculated free-energy barrier is $4.84 \pm 0.95\text{ kcal mol}^{-1}$ (95% bootstrap confidence interval: $[3.37, 7.08]\text{ kcal mol}^{-1}$), located at image 30. A two-dimensional relaxed potential-energy scan of the same system along the two transferred distances (300 grid points) yielded an electronic barrier of $5.4\text{ kcal mol}^{-1}$ along the minimum-energy pathway.[32] Thus, the FENEB barrier is consistent with the relaxed surface saddle point. However, the end of the FENEB profile reaches $-1.14 \pm 0.83\text{ kcal mol}^{-1}$ rather than the scan product minimum of $-8.8\text{ kcal mol}^{-1}$, reflecting that the high-dimensional Cartesian linear interpolation between end points required more than 50 iterations to fully relax the extensive hydrogen-bonding network of the glucose ring and magnesium coordination shell.

**Figure 1.** Numerical convergence of FENEB for the QC/MM enzyme simulations. (a) Window-averaged perpendicular force compared against the nominal tolerance threshold ($0.48\text{ kcal mol}^{-1}\text{ Å}^{-1} = 2.0\text{ kJ mol}^{-1}\text{ Å}^{-1}$, dashed line). (b) Instantaneous RMS perpendicular force per iteration. (c) Free-energy barrier height per iteration. Blue: LinB with 30 images; orange: LinB with 60 images; grey: β-PGMase with 60 images.

![](/home/fernando/.var/app/com.github.marktext.marktext/config/marktext/images/2026-12-04-14-15-26-image.png)

![Figure 1](../figures/paper/Fig1_convergence.png)

**Figure 2.** Averaged free-energy profiles over iterations 30–49 with 95% moving-block bootstrap confidence intervals (shaded). (a) LinB $S_\mathrm{N}2$ nucleophilic substitution (AM1/AMBER, 30 and 60 images); (b) β-Phosphoglucomutase coupled transfer (AM1/d-PhoT/AMBER, 60 images).

![Figure 2](../figures/paper/Fig2_profiles.png)

**Figure 3.** Benchmark summary across the studied systems. (a) Free-energy barriers with 95% confidence intervals, compared against independent reference calculations (LinB umbrella sampling, $19.6\text{ kcal mol}^{-1}$; β-PGMase 2D scan saddle point, $5.4\text{ kcal mol}^{-1}$). (b) Reaction free energies $\Delta A = A(\mathrm{product}) - A(\mathrm{reactant})$ compared with reference values.

![Figure 3](../figures/paper/Fig3_barriers_endpoints.png)

# 6. Discussion

## 6.1 Convergence Criteria in Finite-Temperature Path Optimization

A critical distinction between potential-energy NEB and free-energy NEB lies in the mathematical nature of the driving forces. In potential-energy NEB, atomic gradients $\nabla V(\mathbf{x})$ are deterministic and smooth, asymptotically approaching zero at stationary points. Consequently, standard optimization thresholds (e.g., $|\mathbf{F}_\perp| < 0.05\text{ kcal mol}^{-1}\text{ Å}^{-1}$) are mathematically well-posed.

In contrast, the driving forces in FENEB are thermodynamic mean forces $\langle \mathbf{F}_i \rangle$ estimated from finite-time molecular dynamics trajectories. Because each MD segment is subject to thermal fluctuations, the estimated mean force inherently carries a statistical sampling error $\sigma_F$. For a harmonic restraint with force constant $k$ sampled over trajectory duration $t_\mathrm{sim}$ with velocity autocorrelation time $\tau_v$, the sampling uncertainty in the force is:

$$
\sigma_F \approx \sqrt{\frac{2 k_\mathrm{B} T k \, \tau_v}{t_\mathrm{sim}}}
$$

For typical simulation parameters ($k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$, $T = 300\text{ K}$, $t_\mathrm{sim} = 5--10\text{ ps}$), $\sigma_F$ ranges between $0.35$ and $0.60\text{ kcal mol}^{-1}\text{ Å}^{-1}$ ($1.5--2.5\text{ kJ mol}^{-1}\text{ Å}^{-1}$). 

If a user specifies a deterministic force tolerance below this intrinsic noise floor (such as the default tolerance of $2.0\text{ kJ mol}^{-1}\text{ Å}^{-1} \approx 0.48\text{ kcal mol}^{-1}\text{ Å}^{-1}$), the band can never satisfy the criterion, as the optimizer will perpetually chase thermal noise. In alanine dipeptide (Table 2), the perpendicular force plateaus at $\sim 5\text{ kcal mol}^{-1}\text{ Å}^{-1}$, representing the residual force perpendicular to the reaction path that balances thermal dispersion across the discrete images.

**Figure 8.** Convergence diagnostics for the alanine dipeptide EasyHybrid default run (seed 1, 100 iterations). (a) Maximum over images of the RMS perpendicular force (blue) and the per-iteration sampling noise of the mean force, $\sigma_F$, measured from the block standard errors (grey). The analytic floor $\sigma_F \approx \sqrt{2 k_\mathrm{B} T k \tau_v / t_\mathrm{sim}}$ (orange; $\tau_v$ = integrated autocorrelation time of the restraint trajectories, median 0.024 ps over 15 windows) gives 1.20 kcal mol$^{-1}$ Å$^{-1}$, against a measured median of 1.05 kcal mol$^{-1}$ Å$^{-1}$. The default tolerance (dotted) lies well below the noise. (b) Barrier per iteration (blue) and the drift statistic $|\Delta A_\mathrm{drift}|/\mathrm{SE}$ over 20-iteration sliding windows (orange; the dotted line marks 2). The statistic exceeds 2 in the last 20 iterations, so this run had not stationarised in the sense of Section 2.4.

![Figure 8](../figures/paper/Fig8_convergence_diagnostics.png)

Based on our results, we recommend three complementary statistical criteria for assessing FENEB convergence:

1. **Signal-to-Noise Ratio**: Optimization should proceed until the averaged perpendicular force approaches the statistical noise floor ($|\langle \mathbf{F}_\perp \rangle| \approx \sigma_F$).
2. **Barrier Stationarity and Drift**: The estimated barrier and free-energy profile should be stationary over an analysis window of at least $10--20$ iterations, with the drift between the first and second halves of the window being strictly smaller than the bootstrap standard error ($| \Delta A_\mathrm{drift} | < \mathrm{SE}$).
3. **Displacement Metric**: The average root-mean-square displacement of the images over the window should fall below the thermal width of the restraint ($\mathrm{RMSD}(\Delta \mathbf{z}) < \sigma_x = \sqrt{k_\mathrm{B}T / (2k)} \approx 0.03\text{ Å}$).

{\color{red}
\textbf{[SUGESTÃO DE NOVA FIGURA 5 — Diagnóstico de Ruído Térmico e Limite de Força Perpendicular]} 
Sugere-se incluir uma figura metodológica de diagnóstico para apoiar a Seção 6.1: \textbf{Painel (a)} Histórico da força perpendicular média por iteração confrontada com a distribuição do ruído de amostragem instantâneo ($\sigma_F$) e a linha analítica do piso de ruído térmico ($\sigma_F \approx \sqrt{2 k_\mathrm{B} T k \tau_v / t_\mathrm{sim}}$); \textbf{Painel (b)} Evolução da barreira e teste de drift entre as duas metades da janela de análise ($\Delta A_\mathrm{drift}$ vs. SE). Isso comprova graficamente por que critérios de tolerância determinísticos estritos abaixo do ruído são inalcançáveis e valida os critérios estatísticos de parada sugeridos.
}

## 6.2 Selection of Reaction Coordinate Spaces: Cartesian Tethers vs. Internal Coordinates

The choice of reaction coordinate space represents a fundamental trade-off between chemical intuition and conformational freedom.

The primary advantage of a Cartesian RCS (tethering the 3D positions of a selected subset of active-site atoms) is convenience: initial paths can be generated via simple linear interpolation between reactant and product coordinates, bypassing the need to hand-craft complicated nonlinear collective variables. As demonstrated for LinB (39 dimensions) and β-PGMase (192 dimensions), FENEB readily optimizes paths in high-dimensional spaces where conventional multi-dimensional umbrella sampling would be utterly impractical.

However, Cartesian tethers possess distinct limitations:

- **Rotational/Translational Invariance**: Cartesian coordinates are not invariant under global rigid-body movements. As shown in Section 4, without automatic Kabsch superposition (`alignImages = True`), thermal rotational diffusion corrupts the path geometry and artificially inflates barrier estimates.
- **Orthogonal Relaxation and Orthogonal Friction**: Restraining absolute Cartesian positions of 13 to 64 atoms constrains non-reactive degrees of freedom (such as side-chain librations and local solvent packing). In LinB, the 39D Cartesian FENEB barrier ($16.8\text{ kcal mol}^{-1}$) is $\sim 2.8\text{ kcal mol}^{-1}$ lower than the 1D multiple-distance umbrella sampling barrier ($19.6\text{ kcal mol}^{-1}$). This discrepancy arises because the antisymmetric distance coordinate in US enforces a specific 1D transition coordinate while allowing the rest of the active site to fully relax over long simulation times (50 ps/window), whereas Cartesian tethers in FENEB partially preserve non-equilibrium solvent/protein configurations over short 5 ps iterations.
- **Path Length and Corner-Cutting**: In complex multi-step transformations (such as β-PGMase), linear interpolation in Cartesian space can generate initial pathways that traverse sterically hindered regions. While FENEB successfully relieves steric clashes, 50 iterations were insufficient to completely relax the active-site hydrogen-bonding network to the final product minimum.

When the reaction coordinate can be formulated using internal coordinates (such as the $\phi, \psi$ dihedrals in alanine dipeptide or interatomic distance differences in simple bond-cleavage steps), internal coordinate RCS definitions naturally preserve translational and rotational invariance, exhibit lower effective dimensionality, and accelerate band convergence.

## 6.3 Methodological Comparison: FENEB vs. Umbrella Sampling and Metadynamics

It is instructive to contextualize FENEB against established enhanced-sampling methods:

- **Umbrella Sampling / WHAM**: US is the gold standard for well-characterized 1D or 2D reaction coordinates. However, constructing overlapping windows in $D \ge 3$ dimensions requires an exponential number of simulation windows ($\sim M^D$), rendering US unviable for high-dimensional reaction coordinates. Furthermore, if the reaction coordinate misses slow, orthogonal degrees of freedom, US exhibits severe hysteresis.[26] In contrast, FENEB discretizes only the 1D curve embedded within the $D$-dimensional space, requiring only $N$ images regardless of $D$.
- **Metadynamics**: Metadynamics explores free-energy surfaces by iteratively depositing repulsive Gaussian potentials. While well-tempered metadynamics ensures asymptotic convergence, performance degrades rapidly beyond 3–4 collective variables due to the diffuse dispersion of Gaussians in high-dimensional spaces. FENEB focuses computational effort strictly along the reactive tube connecting known reactant and product basins.
- **Computational Cost**: In umbrella sampling, all windows can be executed in a single embarrassingly parallel pass. FENEB requires iterative cycles: each iteration involves $N$ parallel MD runs of 5–10 ps, followed by band updates. For LinB (60 images, 50 iterations), the total aggregate MD time is $60 \times 50 \times 5\text{ ps} = 15\text{ ns}$, comparable to a 30-window US protocol sampled for 500 ps per window. The essential benefit of FENEB is not necessarily reduced aggregate simulation time, but its ability to explore high-dimensional pathways without a priori knowledge of the exact reaction coordinate.

## 6.4 Optimizer Dynamics: FIRE vs. Heuristic Step Rules

Our implementation reveals that optimizer choice profoundly impacts the efficiency of free-energy path relaxation. The heuristic step-size rule of Semelak et al.[29] functions as a steepest-descent optimizer with discrete step lengths. While robust, steepest descent tends to oscillate in narrow, curved free-energy valleys, requiring dozens of iterations to advance along gentle slopes.

In contrast, the FIRE algorithm[33] leverages inertia to accelerate along flat valleys while rapidly damping oscillations perpendicular to the path. On the cyclohexane benchmark, FIRE converged the band in fewer than 20 iterations (~1 min on 16 cores). However, applying FIRE to noisy thermodynamic mean forces requires careful tuning: when force noise is large, the velocity-force projection $P = \mathbf{F} \cdot \mathbf{v}$ fluctuates frequently between positive and negative values, which can cause conventional FIRE implementations to reduce the time step $\Delta t$ to zero. The inclusion of a configurable time-step floor ($\Delta t_\mathrm{min}$) in `pyFENEB` prevents this artificial freeze-out and ensures continuous progress toward the minimum free-energy path.

# 7. Conclusions

We have developed, validated, and applied an open-source implementation of the Free-Energy Nudged Elastic Band (FENEB) method within the pDynamo3 framework and the EasyHybrid graphical environment. The software provides an extensible platform featuring adaptive FIRE dynamics, multiple tangent schemes, automated Kabsch alignment, parallel deterministic sampling, and rigorous autocorrelation-corrected bootstrap error analysis.

Systematic comparison with the reference Fortran code resolved key discrepancies between published formulations and actual implementations, demonstrating that per-atom projections and rigid-body alignment are critical for reproducing reported force plateaus and barrier heights in Cartesian coordinate spaces. Applications to cyclohexane and alanine dipeptide established the quantitative accuracy of the implementation against analytical and harmonic benchmarks. 

Full-scale hybrid QC/MM simulations on haloalkane dehalogenase LinB and β-phosphoglucomutase demonstrated the practical power of FENEB in optimizing high-dimensional enzymatic reaction paths (up to 192 dimensions) directly from Cartesian coordinates without requiring pre-computed multi-dimensional histograms. At the same time, our findings highlight the necessity of adopting noise-aware convergence criteria rather than deterministic gradient thresholds, as thermal sampling noise sets a fundamental physical floor on mean force evaluations. 

The integration of `pyFENEB` into EasyHybrid enables researchers to set up, execute, inspect, and analyze free-energy reaction pathways on local workstations or remote supercomputing clusters through an intuitive visual interface, providing a robust computational tool for mechanistic enzymology and condensed-phase chemical physics.

# Data and Code Availability

The `pyFENEB` source code, test suites, and EasyHybrid graphical interface are openly available under the CeCILL / GNU General Public License at `https://github.com/easyhybrid/EasyHybrid3`. Complete simulation inputs, analysis scripts, and raw data for all benchmarks and QC/MM case studies (cyclohexane, alanine dipeptide, LinB, and β-phosphoglucomutase) are provided in the repository under `docs/FENEB/paper/data/` and `docs/FENEB/paper/tutorial_package/`.

# Acknowledgements

J.F.B. and M.K. acknowledge financial support from FAPERGS (Fundação de Amparo à Pesquisa do Rio Grande do Sul) and CNPq (Conselho Nacional de Desenvolvimento Científico e Tecnológico). J.S. and D.A.E. acknowledge support from CONICET, ANPCyT, and the University of Buenos Aires. M.J.F. acknowledges support from the French National Research Agency (ANR) and CEA.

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
29. Semelak, J. A.; Zeida, A.; Foglia, N. O.; Estrin, D. A. Free-Energy Nudged Elastic Band: An Efficient Method to Search for Minimum Free-Energy Paths in Multidimensional Reaction Coordinate Spaces. *J. Chem. Theory Comput.* **2023**, 19 (18), 6273–6285.
30. Field, M. J.; Albe, M.; Bret, C.; Proust-De Martin, F.; Ruiz-López, M. F. The pDynamo Program for Simulation of Molecular Systems Using Hybrid Quantum Chemical and Molecular Mechanical Potentials. *J. Comput. Chem.* **2008**, 29 (4), 520–536.
31. Field, M. J. A Practical Guide to Molecular Simulation; Cambridge University Press: Cambridge, U.K., 2007.
32. Bachega, J. F.; Hagen, G.; Sequeiros-Borja, C.; Nikklas, K.; Chahine, J.; Timmers, L. F. M. S.; Field, M. J. EasyHybrid: An Interactive Graphical Environment for Quantum, Classical and Hybrid Simulations with pDynamo3. *J. Chem. Inf. Model.* **2026**, 66 (3), 1286–1292.
33. Bitzek, E.; Koskinen, P.; Gähler, F.; Moseler, M.; Gumbsch, P. Structural Relaxation Made Simple. *Phys. Rev. Lett.* **2006**, 97 (17), 170201.
34. Sokal, A. Monte Carlo Methods in Statistical Mechanics: Foundations and New Algorithms. In *Functional Integration: Basics and Applications*; DeWitt-Morette, C., Cartier, P., Folacci, A., Eds.; NATO ASI Series; Springer: Boston, MA, 1997; pp 131–192.
35. Burger, S.; Kussmann, J.; Ochsenfeld, C. Adaptive Sampling Scheme for Free Energy Landscapes: The `adaptive_sampling` Suite. *J. Chem. Phys.* **2021**, 155 (12), 124105.
36. Wang, Y.; Damborský, J.; Mulholland, A. J. Quantum Mechanics/Molecular Mechanics Modeling of the Reaction Mechanism of Haloalkane Dehalogenase LinB. *Phys. Chem. Chem. Phys.* **2018**, 20 (31), 20540–20551.
37. Tremblay, L. W.; Zhang, G.; Dai, J.; Dunaway-Mariano, D.; Allen, K. N. Chemical Trapping of the Pentacoordinate Phosphorus Intermediate in the Catalytic Cycle of β-Phosphoglucomutase. *J. Am. Chem. Soc.* **2005**, 127 (15), 5298–5299.
38. Dai, J.; Wang, L.; Allen, K. N.; Dunaway-Mariano, D. Mechanistic Investigation of the Phosphoryl Transfer Reaction in β-Phosphoglucomutase. *Biochemistry* **2006**, 45 (25), 7818–7824.
39. Nam, K.; Cui, Q.; Gao, J.; York, D. M. Specific Reaction Parameter Approach for Proton and Phosphoryl Transfer Reactions: AM1/d-PhoT. *J. Chem. Theory Comput.* **2007**, 3 (2), 486–504.
40. Marcos, E.; López, C.; Roca, M.; Moliner, V.; Field, M. J. Pentacoordinated Phosphorus Intermediate in β-Phosphoglucomutase Revisited by High-Level QC/MM Simulations. *Proteins: Struct., Funct., Bioinf.* **2010**, 78 (14), 2898–2910.
