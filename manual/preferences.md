# 7. Preferences

**Edit → Preferences** sets how EasyHybrid looks and behaves. The window has three groups,
**Interface**, **Viewer** and **Elements**, on the left; each has its own tabs.

The buttons at the bottom are the same on every tab:

| Button | Effect |
|---|---|
| **Apply** | uses the new values now, for this session |
| **Apply and Save** | uses them and keeps them for the next sessions (in `.config.json`, in the EasyHybrid folder) |
| **Reset** | goes back to the default values |
| **Cancel** | closes the window without changing anything |

Several settings (fog, line spacing, stick radii, labels, cartoon colors) are applied as soon as
they are changed.

## 7.1 Interface

### Startup / Shutdown

![Interface → Startup / Shutdown](figures/preferences/interface_startupshutdown.png)

| Setting | Effect |
|---|---|
| **Temporary autosave** | saves a copy of the session while you work (`<session>.easy~`, [section 5.4](systems-and-files.md#54-saving-the-session)) |
| **Ask about unsaved/modified projects** | asks whether to save when closing with unsaved changes |
| **Autosave interval (minutes)**, **Autosave every N changes** | how often the copy is written: after this time or this number of changes, whichever comes first |
| **V-Sync** | synchronization of the 3D view with the screen refresh. *Auto-detect* turns it off on Intel integrated graphics, where it slows the view down |
| **Interface theme** | the colors of the windows: the system theme, or one of the EasyHybrid themes (Scientific Ribbon, Graphite, Nord, Slate, High contrast) |
| **Save window size** | the main window opens with the size it had when closed |
| **Startup Path** | the folder file dialogs open in |
| **Workspace** | the default folder for the working folders of new systems |
| **Temporary Files** | pDynamo's scratch folder: QC program files and the autosave of sessions never saved |

### Outputs

![Interface → Outputs](figures/preferences/interface_outputs.png)

The names that simulation windows propose for their output folders and files are built from the
parts ticked here: system tag, system name, force field, QC model, QC charge, QC multiplicity,
QC size (number of QC atoms) and simulation type. For example, `1-MOL_AM1_QC10_PES_scan`.

## 7.2 Viewer

### General

![Viewer → General](figures/preferences/viewer_general.png)

| Setting | Effect |
|---|---|
| **Mouse Rotation Sensitivity** | how much the view turns for a given drag |
| **Ctrl+wheel step (Å)** | how far <kbd>Ctrl</kbd> + *wheel* moves the molecules toward or away from the camera |
| **Centering animation delay (s)** | the pause between the steps of the animation that centers the view on an atom; 0 jumps at once |
| **Field of View** | the opening angle of the camera, in degrees; small values flatten the perspective |
| **Labels scale with zoom** | on: labels grow and shrink with the distance; off: they keep their size on the screen |
| **Wheel slab rate (fraction)** | how much each turn of the wheel widens or thins the slab |
| **glArea Color** | the background of the 3D view |
| **Fog** | fading of distant atoms into the background (below) |
| **Sequence Viewer** | the background and text colors of the sequence tab |

**Fog.** With **Enable fog** on, atoms fade toward the background color with their distance;
**Intensity** is how far they fade (100 % = fully). The range of the fog is either automatic or
custom:

- **Automatic range** – *Far plane*: the fog covers a fixed depth in front of the far clipping
  plane, scaled by **Automatic range extent**; *Camera center - offset*: the fog starts **Offset
  before center** Å in front of the center of rotation, so the part of the molecule you are looking
  at stays clear.
- **Custom range** – **Start** and **End** as percentages of the visible depth (0 % = the near
  plane, 100 % = the far plane).

### Selections

![Viewer → Selections](figures/preferences/viewer_selections.png)

The color and size of the selection dots; the colors and sizes of the picking labels (#1–#4), of
the distance labels and of the dashed lines; the font of the labels; and the color of each picking
sphere (pk1–pk4).

### Bonds

How EasyHybrid finds bonds from distances, for files without bonds and for the **dynamic bonds**
recomputed in every frame: **Grid Size** (Å) of the search grid, **Maximum Bond Size** (Å) and
**Bond Tolerance** (how much longer than the usual length a bond may be).

### Representations

| Tab | Settings |
|---|---|
| **Labels** | the text of atom labels (atom name, element, index, MM charge, residue name, residue number, chain), font and size; **Show for All Atoms** and **Hide All** act at once on every object |
| **Lines** | width, width of selected atoms, spacing of the lines of double and triple bonds |
| **Sticks** | radius of single, double and triple bonds and spacing of their cylinders; whether double and triple bonds are drawn; a single color for all sticks; the same choices for **dynamic bonds** |
| **Spheres** | scale (fraction of the van der Waals radius) and quality |
| **Cartoon** | ribbon dimensions (helix, strand, arrowhead, coil), smoothness, how helices and strands are assigned (P-SEA tolerances and minimum lengths, once or in every frame), and the colors of helix, strand and coil and the transparency |

The **Type** fields of lines, sticks and spheres choose the drawing method (shader variant); they
are developer settings and should stay at 0.

![Viewer → Representations → Cartoon](figures/preferences/viewer_representations_cartoon.png)

### Light

![Viewer → Light](figures/preferences/viewer_light.png)

| Setting | Effect |
|---|---|
| **Light setup** | *Headlight* (one light from the camera) or *Three-point* (key, fill and rim lights) |
| **Shading** | *Standard*, *Flat*, *Toon*, *Matte*, *Glossy* or *Rim light* |
| **Antialiasing** | smoothing of edges: off, 2x, 4x or 8x (higher is smoother and slower) |
| Position, Color, Ambient Coef, Shininess, Intensity, Specular Color | the headlight itself |

## 7.3 Elements

The table of the elements used by the 3D view: atomic number, symbol, color, mass, covalent radius
(used to find bonds) and van der Waals radius (used by *vdw_spheres*). It is for reference; the
color of atoms is changed with **Change Color** ([section 3.4](viewing.md#34-colors)).
