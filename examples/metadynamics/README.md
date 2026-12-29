# Metadynamics examples

One short metadynamics run per collective variable, on cyclohexane (the DYFF system of the
feneb tutorial). Each script calls the shared helper `metad_common.py` and prints a summary.

```bash
cd examples/metadynamics
python3 04_com_distance.py
```

Output: `results/<cv>/` (`hills.dat`, `fes.dat`, the trajectory and `output.log`).
The method, the window and the parameters are in the manual, chapter 33 (Metadynamics).

| Script | Collective variable |
|---|---|
| `01_distance.py` | distance |
| `02_angle.py` | angle |
| `03_dihedral.py` | dihedral |
| `04_com_distance.py` | centre-of-mass distance |
| `05_distance_difference.py` | distance difference |
| `06_coordination.py` | coordination number |
| `07_gyration.py` | radius of gyration |
| `08_axis_distance.py` | distance along an axis |
| `09_rmsd.py` | RMSD to the start |

These runs are short (5000 steps) to show the workflow. They are not converged production runs.
