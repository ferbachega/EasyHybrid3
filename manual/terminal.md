# 6. The EasyHybrid Terminal

The Terminal is a command line inside EasyHybrid. It changes representations, selections and the
camera, edits molecules, and prepares, solvates and exports systems, without opening windows. Its
commands are short and repeatable, which makes it useful for large systems and for doing the same
steps on several systems.

Open it with **Terminal** in the toolbar or **View → EasyHybrid Terminal**. Type a command in the
line at the bottom and press <kbd>Enter</kbd>.

![The Terminal](figures/terminal/terminal.png)

## 6.1 Syntax

```
command  argument=value  argument=value ...
```

- Values with spaces go in quotes: `load file="/home/me/my project/system.pdb"`.
- `true` / `false` and numbers are recognized.
- <kbd>↑</kbd> and <kbd>↓</kbd> browse the history; <kbd>Tab</kbd> completes a command, and a
  second <kbd>Tab</kbd> lists the options for what has been typed.
- `help` lists the commands; `help show` (or `help cmd=show`) explains one command with examples.
- `sys=` is a system number (from `systems`) and `obj=` an object number (from `list`). Without
  `sys=`, commands act on the active system.

### Choosing atoms

`show`, `hide`, `select`, `color` and `center` take the same filters, combined with AND:

| Filter | Example | Selects |
|---|---|---|
| `obj` | `obj=0` | the object (required with the other filters) |
| `chain` | `chain=A` or `chain=A,B` | chains |
| `resi` | `resi=45`, `resi=10-20`, `resi=1-5,8` | residue numbers |
| `resn` | `resn=HIS` | residue names |
| `name` | `name=CA` | atom names |
| `symbol` | `symbol=H` or `symbol=C,N,O` | elements |
| `not_chain`, `not_resi`, `not_resn`, `not_name`, `not_symbol` | `not_symbol=H` | everything except these |

Without `obj=`, `show`, `hide`, `color` and `center` act on **the active selection**, set with
`select` and cleared with `deselect`. With `obj=` they act only on the atoms given, and the active
selection is not changed.

## 6.2 Commands

**Objects and view**

| Command | Example | What it does |
|---|---|---|
| `list` | `list` | the objects of the session, with their numbers |
| `load` | `load file=/home/me/1ZNF.pdb` | opens a file as **File → Open** (structures, `.pkl`, `.yaml`, `.easy`) |
| `show` / `hide` | `show rep=sticks obj=0 resn=HIS not_symbol=H` | representations: `lines`, `sticks`, `spheres`, `vdw_spheres`, `dash`, `ribbons`, `cartoon`, `nonbonded`, `dynamic`, `labels` |
| `select` / `deselect` | `select obj=0 chain=A resi=10-30` | sets or clears the active selection |
| `color` | `color color=gray` or `color obj=0 resn=HIS r=1 g=0.5 b=0` | colors atoms, by name or RGB (0–1) |
| `center` | `center obj=0 resn=ZN` | centers the view on the atoms given (or on the selection) |
| `zoom` | `zoom dir=out steps=10` | moves the camera closer (`in`) or away (`out`) |
| `slab` | `slab dir=wider` | makes the drawn slice wider or thinner, as the mouse wheel |
| `axes` | `axes show=false` | the orientation axes |

**Trajectories**

| Command | Example | What it does |
|---|---|---|
| `frame` | `frame n=50` | shows the current frame, or goes to frame `n` |
| `next` / `prev` | `next` | one frame forward / back |
| `play` / `pause` | `play fps=10` | plays the shown object in a loop (the mini player) |

**Systems and force fields** (the long ones run in the background; the result appears in the
Status panel)

| Command | Example | What it does |
|---|---|---|
| `systems` | `systems` | the systems: id, atoms, force field, QC region, tag; `*` marks the active one |
| `activate` | `activate sys=2` | makes a system the active one |
| `rename` | `rename sys=2 name="zinc finger"` | renames a system |
| `energy` | `energy sys=1` | single-point energy of the frame shown |
| `metals` | `metals` | the metal sites as Prepare DYFF System sees them |
| `dyff` | `dyff name=1ZNF_DYFF charge=4 scan=true` | **Prepare DYFF System** without the window ([chapter 10](dyff.md)) |
| `dyffload` | `dyffload folder=/home/me/work/dyff_param_lig_...` | applies a saved DYFF parametrization |
| `opls` | `opls rebuild=true ph=7.4` | **Prepare OPLS System** without the window |
| `ffinfo` | `ffinfo sys=2` | summary of the force field of a system |
| `esp` | `esp sele=true apply=resp2` | ESP / RESP charges ([chapter 12](charges.md)) |
| `solvate` | `solvate padding=12 conc=0.15` | water box and ions (a new system) |
| `namd` | `namd prefix=/home/me/md/zinc_finger` | exports a DYFF or OPLS system to NAMD |

**Builder** (see [chapter 8](builder.md))

| Command | Example | What it does |
|---|---|---|
| `new` | `new name=my_ligand` | an empty molecule to build |
| `add` / `delete` | `add obj=0 symbol=C x=0 y=0 z=0` | adds or removes one atom |
| `bond` / `unbond` | `bond order=2` | bonds (or unbonds) the picked atoms #1–#2, or `atom1=`/`atom2=` |
| `placemode`, `tool` | `tool name=add` | click mode of the Builder |

`bond` and `unbond` with `frame=` (`frame=true`, `frame=12`, `frame=1:20`, `frame=all`) change only
the **dynamic bonds** drawn in those frames, not the bonds of the system.

## 6.3 Examples

Show the active site of 1ZNF as sticks without hydrogens, on a cartoon:

```
load file=tests/data/metalloproteins/1ZNF.pdb
hide rep=lines obj=0
show rep=cartoon obj=0
show rep=sticks obj=0 resn=CYS,HIS not_symbol=H
show rep=vdw_spheres obj=0 resn=ZN
center obj=0 resn=ZN
```

Prepare, check and solvate a system:

```
dyff name=1ZNF_DYFF
systems
ffinfo sys=1
solvate sys=1 padding=12 conc=0.15
```
