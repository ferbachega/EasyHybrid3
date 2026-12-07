# EasyHybrid 3 Manual

EasyHybrid is a graphical environment for quantum mechanical (QM), molecular mechanical (MM)
and hybrid QM/MM simulations with the [pDynamo3](https://github.com/pdynamo/pDynamo3) library.
It is built with Python 3, GTK 3 and the VISMOL OpenGL graphics engine.

This manual describes **version 3.3.x**. Earlier releases, and older tutorials, may differ.

## What you can do

- Build and edit molecular systems, and assign force fields (AMBER, CHARMM, OPLS, DYFF).
- Prepare QM/MM partitions and select QC, fixed and free atoms.
- Run single points, geometry optimizations, molecular dynamics, normal modes, scans,
  nudged elastic band (NEB), umbrella sampling and FENEB (free energy along a NEB path).
- Analyse trajectories and results: distances and angles, RMSD and RMSF, radial distribution
  functions, Ramachandran plots, surfaces and ligand interactions.
- Run jobs on remote machines over SSH, with or without a SLURM scheduler.

## How this manual is organised

- [Installation](installation.md): getting the code, building it and starting the program.
- [The interface](interface.md): the main window, the menus and the selection tools.
- [Remote machines](remote-machines.md): setting up a cluster and running jobs on it.

!!! note "Scope"
    Chapters are added as they are checked against the program. Menu names in this manual
    follow the menus of the main window.
