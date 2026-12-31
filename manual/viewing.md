# 3. Viewing molecules

This chapter covers the 3D view: moving the camera, choosing how atoms are drawn
(representations), colors and labels, and exporting images. Selections, which most of these
commands act on, are described in [chapter 4](selections.md).

![Cartoon with the Zn(Cys)2(His)2 site of 1ZNF in sticks and the zinc as a sphere](figures/viewing/cartoon_zinc_site.png)

## 3.1 Mouse and keyboard

| Action | Effect |
|---|---|
| *left drag* | rotates the view around the center |
| *middle drag* | moves (pans) the view |
| *right drag* | zooms: moves the camera toward or away from the center |
| *mouse wheel* | changes the **slab**: the thickness of the slice that is drawn (see below) |
| <kbd>Ctrl</kbd> + *wheel* | moves the molecules toward or away from the camera |
| *left click* on an atom | selects it (Viewing mode) or picks it (Picking mode) |
| <kbd>Shift</kbd> + *left drag* | draws a box; the atoms inside it are selected (Viewing mode) |
| *middle click* on an atom | centers the view on that atom |
| *right click* | opens a menu: on the selection, on an atom, on the picked atoms, or on the background (section 3.3) |
| <kbd>←</kbd> / <kbd>→</kbd> | previous / next frame of the trajectory |
| <kbd>Shift</kbd> + *wheel*, Picking mode | with 4 atoms picked, rotates the dihedral 1-2-3-4; with 2 picked, moves atom 2's side along the 1–2 bond |

On macOS without a middle button, <kbd>Cmd</kbd> + *right drag* (or <kbd>Cmd</kbd> + two-finger
drag on a trackpad) pans the view.

**The slab.** Only the atoms between two planes perpendicular to the screen are drawn; the wheel
moves the planes apart (wider slab) or together. A thin slab is useful to look inside a protein.
When a system is opened EasyHybrid frames it: the slab is opened to the whole molecule and the camera
is moved back until it fits. If parts of a molecule disappear while you rotate or zoom, turn the
wheel to open the slab. The speed of the wheel and the fog
that fades distant atoms are set in **Edit → Preferences** ([chapter 7](preferences.md)).

## 3.2 Representations

Each atom can be drawn in several representations at the same time. EasyHybrid shows a new system
as **lines** (bonds) and **nonbonded** (crosses on atoms without bonds, such as ions and water
oxygens).

![Representations of 1ZNF](figures/viewing/representations.png)

| Representation | Draws |
|---|---|
| **lines** | bonds as lines, colored by the two atoms |
| **sticks** | bonds as cylinders, with double and triple bonds drawn as two or three cylinders |
| **spheres** | small spheres on the atoms (ball-and-stick together with sticks) |
| **vdw_spheres** | spheres with the van der Waals radius (space filling) |
| **ribbons** | a line through the Cα atoms |
| **cartoon** | helices, strands and loops of proteins |
| **dash** | bonds as dashed lines |
| **nonbonded** | a cross on each atom without bonds |
| **dynamic bonds** | bonds recomputed from the distances in every frame (used for the QC region, where bonds form and break) |
| **labels** | text on each atom: name, element, index, MM charge, residue name, residue number or chain |

There are three ways to change representations:

- the **object menu** in the Objects tree: **Representation** turns a representation on or off
  for the whole object (the system menu does it for all objects of the system);
- the **selection menu** (*right click* on a selection in the 3D view): **Show** and **Hide**
  act on the selected atoms. **Hide → hydrogens** hides the hydrogens of the selection;
- the **Terminal**: `show rep=sticks obj=0 resn=HIS`, `hide rep=lines obj=0` ([chapter 6](terminal.md)).

Surfaces (van der Waals, solvent accessible and solvent excluded; orbitals, densities and the
electrostatic potential) are objects of their own, created from **Representation → New
Surface...** and described in [chapter 27](surfaces.md).

### Cartoon

**Representation → Cartoon Setup...** sets how the cartoon of an object is colored: by
secondary structure, as a rainbow from the N to the C terminus of each chain, by chain, by the color
of the Cα atom, or in a single color. The colors used for helices, strands and coils, and the
shape of the cartoon, are in **Edit → Preferences → Viewer → Representations → Cartoon**.

![Cartoon Setup](figures/viewing/cartoon_setup.png)

## 3.3 The menus of the 3D view

A *right click* in the 3D view opens one of four menus.

**On the selection** (when atoms are selected):

![Selection menu](figures/viewing/selection_menu.png)

| Entry | What it does |
|---|---|
| Send to Selection List | saves the selection under a name in the selection list |
| Extend Selection | opens the window that expands or completes the selection |
| Show / Hide | turns representations on or off for the selected atoms; **Show → labels** chooses the label text |
| Change Color | colors the selected atoms; EasyHybrid asks whether to keep the color in the system |
| Selection Type, Selecting By | the same choices as the selection mode box |
| Set as QC Atoms | makes the selection the QC region (opens the QC setup) |
| Set as Fixed Atoms / Set as Free Atoms | fixes or frees the selected atoms in simulations |
| Add Restraint | restrains the positions of the selected atoms |
| Prune to Selection | creates a new system with only the selected atoms |

**On an atom** (no selection): center the view on the atom, and show or hide representations.

**On the picked atoms** (Picking mode): add a harmonic distance restraint between atoms 1 and 2,
add or remove the bond between atoms 1 and 2, and show or hide representations.

**On the background**: show the current selection again, open the selection list, change the
selection mode and unit, and **Import System**.

![The current selection (cyan dots) after selecting the histidines](figures/viewing/selection_highlight.png)

## 3.4 Colors

- **System → Reference Color** (or the system menu) sets the color of the carbon atoms of every
  object of a system. Each new system gets a different color, so systems can be told apart.
- **Change Color** in the selection menu colors any group of atoms. The color can be kept in the
  system (it is then saved with the session) or used only for the view. **System → Remove → Custom
  Colors** goes back to the element colors.
- **View → Set Background Color** changes the background.
- **View → Orientation Axes** shows or hides the small x/y/z axes in the corner.

## 3.5 Exporting images and movies

**Export Image** in the toolbar opens the Export window. The buttons at the top choose what to
make, and the preview shows the result:

![The Export window in Image mode](figures/viewing/export_window_image.png)

| Mode | Makes |
|---|---|
| **Image** | a PNG of the 3D view |
| **Movie** | an animation of a trajectory |
| **Figure** | a flat ball-and-stick drawing of a few atoms, with labels and measurements |

The preview is updated when you come back to the window after changing the 3D view (or with the
refresh button, F5). **Live** makes it follow the 3D view all the time. The current selection is
drawn in the image too: clear it (*left click* on the background) before exporting.

The bar at the bottom is the same for the three modes: the size in pixels, **Export** (Ctrl+E),
and, for images and figures, copy to the clipboard and **Quick Save**, which writes
`<tag>_frame<N>.png` in the project folder without asking (and replaces a file with that name).

**Image.** Click a style: *Natural*, *Contour* (outlines from the geometry), *Pencil* (hatching),
*Outline* (dark edges, original colors) or *Cartoon* (flat color bands). **Adjust** then shows the
options of that style. *Contour*, *Pencil* and the first two effects need solid shapes (sticks,
spheres, cartoon, surfaces); they do not change lines. The effects are:

- **Soft shadows** (ambient occlusion): darkens the buried parts, which makes shapes easier to read;
- **Depth halo**: a light gap around what is in front;
- **Transparent background**: exports with an alpha channel. Fog and translucent surfaces become
  partly transparent too, so that the picture fits a slide or poster of any color.

**My styles** saves the current style with its adjustments and effects, and brings it back.

**Movie.** Choose the trajectory, the frames, the speed and the format: GIF, PNG files in a folder,
or, when the ffmpeg program is installed, MP4 and WebM. The style and effects are the ones of the
Image mode. Use the play button under the preview to check the movie first. While it is written, the
Export button becomes **Cancel**. *Export Image / Movie...* in the menu of an object opens the window
directly in this mode.

![The Export window in Movie mode](figures/viewing/export_window_movie.png)

**Figure.** Select atoms in the 3D view and click **Use Current Selection**, or choose the QC region.
**Labels**, **Measurements** (distances, angles and dihedrals) and **Depth** open more options.

![The Export window in Figure mode](figures/viewing/export_window_figure.png)

Plots in the analysis windows have their own **Export PNG** or **Export Image** buttons.
