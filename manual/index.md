# EasyHybrid 3 Manual

EasyHybrid is a graphical environment for QC/MM and molecular simulations built on
[pDynamo3](https://www.pdynamo.org). It prepares systems (proteins, metalloproteins, ligands,
solvent), runs pDynamo simulations (energies, optimizations, molecular dynamics, reaction-path and
free-energy methods) and analyses their results, all from one window.

![The EasyHybrid main window, with a potential energy surface open over a QC/MM system](images/main_window.png)

## Where to start

| You want to | Read |
|---|---|
| install the program | [Installation](installation.md) |
| find your way around the window | [The main window](main-window.md), [Toolbars and icons](toolbars.md) |
| open a structure and give it a force field | [Systems, files and sessions](systems-and-files.md), [Force fields](force-fields.md) |
| set up a QC/MM calculation | [The QC region](qc-region.md), [External QC programs](external-programs.md) |
| find a reaction path and its barrier | [Scans](scans.md), [Reaction paths](reaction-paths.md) |
| compute a free-energy profile | [Umbrella sampling](umbrella-sampling.md), [Metadynamics](metadynamics.md), [FENEB](feneb.md) |
| follow a complete example | [QC/MM free energy of the SN2 step in LinB](tutorial-linb-sn2.md) |
| solve a problem | [Troubleshooting](troubleshooting.md) |

## About this manual

This manual follows version 3.4 of EasyHybrid. Some figures were taken with earlier versions, so
icons and details can differ from your window.

- Menu paths are written **System → Force Field → Prepare DYFF System...**.
- Keys and mouse buttons are written <kbd>Ctrl</kbd>, *left click*, *right click*.
- *The active system* is the system selected with the round button in the Objects tree; most
  tools act on it.
- Energies are in kJ/mol and distances in Å unless a window says otherwise.

If you use EasyHybrid in your work, please [cite it](citing.md). To report a problem, open an
[issue on GitHub](https://github.com/ferbachega/EasyHybrid3/issues).
