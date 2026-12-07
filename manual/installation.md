# Installation

## 1. Get the code

EasyHybrid depends on two submodules: the pDynamo3 fork and the graphics engine.
Clone with `--recurse-submodules`:

```bash
git clone --recurse-submodules https://github.com/ferbachega/EasyHybrid3.git
```

To use the development branch instead, add `-b dev`. It is updated often and may contain
experimental features.

If the submodules were not downloaded, run:

```bash
git submodule update --init --recursive
```

## 2. Python packages

```bash
pip install -r requirements.txt --user
```

The GTK 3.0 typelib is an operating-system package and is not installed by `pip`. On
Debian or Ubuntu:

```bash
sudo apt-get install gir1.2-gtk-3.0
```

Without it, `import gi` works, but `gi.require_version('Gtk', '3.0')` fails with
`Namespace Gtk not available`.

## 3. Run the installer

```bash
cd EasyHybrid3
python3 ./install.py
```

The installer builds the pDynamo3 fork and the graphics engine, and checks the optional
programs it finds. Its options:

| Option | Effect |
|---|---|
| `-y`, `--yes` | Accept every prompt (for scripts and containers). |
| `--profile ff` | Install only the force-field side (pDynamo3 and DYFF), without the GUI. |
| `--profile dock` | Same as `ff`, plus DYFFDock. No GUI. |
| `--profile full` | Default. Everything, including the GUI. |
| `--with-dyffdock` | Also clone and check DYFFDock on top of the chosen profile. |
| `--credits` | Print the authors and the citation, then exit. |

## 4. Start EasyHybrid

```bash
./easyhybrid.py
```

## QC programs

EasyHybrid calls external quantum chemistry programs. Install the ones you need and make
them available in your `PATH` or in the paths set by the installer:

- **xTB** (GFN1/GFN2 and g-xTB in xTB 6.7 or later)
- **ORCA**
- **PySCF** (Python package)

!!! warning "Experimental parts"
    The DYFF-G2LJ parameters are experimental, and modified DYFF models are not recommended for
    production.
