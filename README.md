# Docking a Glycosaminoglycan (GAG) to 3-O-Sulfotransferase (3-OST-1)

![DockingPie](https://img.shields.io/badge/DockingPie-1.2.x-1f6feb)
![PyMOL](https://img.shields.io/badge/PyMOL-2.3.4%2B-0f7b6c)
![Level](https://img.shields.io/badge/level-beginner-2da44e)
![Topic](https://img.shields.io/badge/topic-molecular%20docking-8957e5)

A step-by-step, beginner-friendly tutorial on **molecular docking** with
[**DockingPie**](https://github.com/paiardin/DockingPie), a docking plugin that
runs inside PyMOL. You will dock a glycosaminoglycan (GAG) substrate into the
sugar-binding site of the enzyme 3-*O*-sulfotransferase (3-OST-1, PDB entry
**3UAN**), first with **AutoDock Vina** and then with **GlycoTorch Vina**, a
version of Vina tuned for carbohydrates, and compare the two results with the
experimental X-ray pose.

Everything is done through the graphical interface: no scripting is required
except for two short PyMOL commands and one command-line call.

> [!NOTE]
> **Docking in one sentence.** Docking predicts how a small molecule (the
> **ligand**) sits inside a binding site of a protein (the **receptor**), by
> generating many candidate orientations and ranking them with a **scoring
> function** that estimates the **binding affinity** in kcal/mol. Each
> candidate orientation is called a **pose**.

---

## Contents

| | Section | |
| --- | --- | --- |
| | [Before you start](#before-you-start) | Software, input files, prior knowledge |
| 1 | [Installing the DockingPie plugin](#1-installing-the-dockingpie-plugin) | PyMOL plugin manager |
| 2 | [Configuring the external docking programs](#2-configuring-the-external-docking-programs) | CONFIGURATION tab |
| 3 | [Preparing the system for docking](#3-preparing-the-system-for-docking) | Fetch 3UAN, clean it, split receptor and ligand |
| 4 | [Preparing the receptor and ligand input files](#4-preparing-the-receptor-and-ligand-input-files) | Hydrogens, waters, torsions, PDBQT files |
| 5 | [Assigning the search space: grid settings](#5-assigning-the-search-space-grid-settings) | Grid centre and box size |
| 6 | [Running the docking with AutoDock Vina](#6-running-the-docking-with-autodock-vina) | Poses, exhaustiveness, energy range |
| 7 | [Analysing the Vina results](#7-analysing-the-vina-results) | Comparing poses with the X-ray structure |
| 8 | [GlycoTorch Vina: obtaining the input files](#8-glycotorch-vina-obtaining-the-input-files) | Reusing the PDBQT files |
| 9 | [GlycoTorch Vina: the configuration file](#9-glycotorch-vina-the-configuration-file) | `GTVina.conf` explained |
| 10 | [GlycoTorch Vina: running the docking](#10-glycotorch-vina-running-the-docking) | Command line |
| 11 | [Comparing Vina and GlycoTorch Vina](#11-comparing-vina-and-glycotorch-vina) | Which pose reproduces the crystal structure |
| | [References](#references) | Papers to cite |
| | [Acknowledgements](#acknowledgements) | Credits and funding |
| | [Author](#author) | Contact |

---

## Before you start

### Software you need

**Minimal requirement**: a recent version of PyMOL installed on your computer.

DockingPie is compatible with incentive PyMOL builds distributed by
[Schrodinger](https://pymol.org/2/ "Schrodinger website") (required PyMOL
version >= 2.3.4) and open source builds (required PyMOL version >= 2.3.0).

DockingPie is distributed freely to the public, and it has been tested and runs
on the Windows, macOS, and Linux versions of PyMOL.

| Software | What it is used for | Download |
| --- | --- | --- |
| PyMOL | Molecular viewer that hosts the plugin | [Windows](https://pymol.org/installers/PyMOL-2.5.4-Windows-x86_64.exe) · [macOS](https://pymol.org/installers/PyMOL-2.5.4_420-MacOS-py37.dmg) · [Linux](https://pymol.org/installers/PyMOL-2.5.4_404-Linux-x86_64-py37.tar.bz2) |
| DockingPie | The docking plugin itself (ZIP file) | [Direct download](https://github.com/paiardin/DockingPie/archive/refs/heads/main.zip "DockingPie plugin ZIP file direct download") |
| AutoDock Vina | Docking program used in sections 4–7 | [Windows](https://vina.scripps.edu/wp-content/uploads/sites/55/2020/12/autodock_vina_1_1_2_win32.msi) · [Linux](https://vina.scripps.edu/wp-content/uploads/sites/55/2020/12/autodock_vina_1_1_2_linux_x86.tgz) · [macOS](https://vina.scripps.edu/wp-content/uploads/sites/55/2020/12/autodock_vina_1_1_2_mac_64bit.tar.gz) |
| GlycoTorch Vina | Carbohydrate-aware Vina used in sections 8–11 | [Windows](https://ericboittier.pythonanywhere.com/static/GlycoTorchVina.exe) · [Linux](https://ericboittier.pythonanywhere.com/static/GlycoTorchVina) |

> [!WARNING]
> Some of the direct download links above were published in 2023 and no longer
> respond. If one of them fails, use the project pages instead: PyMOL from
> [pymol.org/2/#download](https://pymol.org/2/#download), AutoDock Vina from
> [vina.scripps.edu/downloads](https://vina.scripps.edu/downloads/), and
> GlycoTorch Vina from
> [github.com/EricBoittier/GlycoTorch-Vina](https://github.com/EricBoittier/GlycoTorch-Vina).

> [!IMPORTANT]
> Some incompatibilities may arise with the usage of PyMOL version 2.5.x if the
> "undo" function is enabled, which in PyMOL 2.5.2 still shows some
> shortcomings. Therefore, when the plugin is opened, the "undo" function is
> automatically disabled, and it is strongly suggested to keep it disabled when
> using the plugin.

### Input files used in this tutorial

Nothing has to be downloaded in advance: the structure is fetched from the
Protein Data Bank in [section 3](#3-preparing-the-system-for-docking). The
[`tutorial/`](tutorial) folder of this repository contains the files produced
along the way, so you can check your own output against them or skip ahead:

| File | What it is |
| --- | --- |
| [`tutorial/receptor.pdb`](tutorial/receptor.pdb) | Chain A of 3UAN, the protein receptor |
| [`tutorial/lig_xray.pdb`](tutorial/lig_xray.pdb) | The GAG ligand as seen in the X-ray structure |
| [`tutorial/01_receptor_Vina.pdbqt`](tutorial/01_receptor_Vina.pdbqt) | Receptor prepared by DockingPie (PDBQT format) |
| [`tutorial/01_lig-xray_Vina.pdbqt`](tutorial/01_lig-xray_Vina.pdbqt) | Ligand prepared by DockingPie (PDBQT format) |
| [`tutorial/GTVina.conf`](tutorial/GTVina.conf) | Configuration file for GlycoTorch Vina |
| [`tutorial/Run_1_Vina.pdbqt`](tutorial/Run_1_Vina.pdbqt), [`tutorial/Run_1_Vina_log.txt`](tutorial/Run_1_Vina_log.txt) | Vina docking poses and log |
| [`tutorial/Run_1_GTVina.pdbqt`](tutorial/Run_1_GTVina.pdbqt), [`tutorial/Run_1_GTVina_log.txt`](tutorial/Run_1_GTVina_log.txt) | GlycoTorch Vina docking poses and log |

> [!NOTE]
> **PDBQT** is the file format used by AutoDock Vina. It is a PDB file with two
> extra columns: a partial charge (Q) and an atom type (T). DockingPie writes
> these files for you.

### Assumed prior knowledge

You should be able to start PyMOL, load a structure, and rotate and zoom the
view with the mouse. No previous docking experience is assumed, and every
docking term is explained where it first appears.

---

## 1. Installing the DockingPie plugin

DockingPie is installed, as any other PyMOL [1] plugin, via the PyMOL plugin
manager. This is a one-off step.

1. First download the latest version of the plugin ZIP file
   [here](https://github.com/paiardin/DockingPie/archive/refs/heads/main.zip "DockingPie plugin ZIP file direct download").
2. Launch PyMOL and use the `Plugin → Plugin Manager` command from the main menu
   of PyMOL. The plugin manager window of PyMOL will open.
3. Click on **Install New Plugin** and press the **Choose File…** button. Select
   the **DockingPie ZIP file** which you have downloaded before.
4. You will be asked to give the path of the directory in which to install the
   plugin files. Just select the default option if you are unsure about what to
   do (the location of the plugin files does not make any difference when
   running the plugin).

![PyMOL plugin manager: Plugin to Plugin Manager, then Install New Plugin and choosing the DockingPie ZIP file](images/DockingPie_install.png)

**You will know it worked** when DockingPie appears under the `Plugin` menu of
PyMOL (as `DockingPie 1.2`) and opens its own window.

---

## 2. Configuring the external docking programs

DockingPie does not contain the docking engines itself: it downloads and
installs them for you. Run this once, before your first docking.

DockingPie, at the current and first release, integrates four different docking
programs: RxDock [3], Vina [4], Smina and ADFR [5]; several chemo-informatics
python modules (i.e. AutoDockTools, Openbabel [6], sPyRMSD [7]) and other
external tools like sdsorter. The CONFIGURATION tab provides an easy way for the
installation of the needed tools from within the plugin in two steps, as
reported next.

1. **Configure external tools:** `CONFIGURATION tab → Configure → Start Download
   → Finish Download`
2. **Install external tools:** If the needed tools are not currently installed
   on the user's machine, the **Install** button is enabled and it can be used
   to install the external components.

![DockingPie CONFIGURATION tab, showing the Configure button and the completed download dialogue](images/DockingPie_Configure.png)

**You will know it worked** when the external tools are no longer reported as
*Not Found* at the top of the CONFIGURATION tab.

---

## 3. Preparing the system for docking

Before docking, the crystal structure has to be split into the two molecules the
program needs: the **receptor** (the protein you dock into) and the **ligand**
(the molecule you dock). Here the ligand is the GAG chain that was resolved in
the X-ray structure; keeping it gives us a reference pose to judge the docking
against.

### 3.1 Download the structure

Open PyMOL and download PDB ID 3UAN: `File → Get PDB → Write '3UAN' → Click
Download`.

### 3.2 Delete alternate locations in the structure

Some residues in a crystal structure are modelled in two or more alternate
positions (A, B, …). Docking programs expect a single position per atom, so keep
only one. Use the following code to delete alternate locations of certain
residues in PyMOL:

```text
remove not alt ''+A
alter all,  alt=''
```

### 3.3 Split the protein and the GAG molecule

To dock the GAG into the protein, first save protein and GAG separately into two
different entries.

1. Select Chain A by changing the selection mode to chain and then clicking on
   chain A, and then extract the `sele` entry as a new object:
   `sele → A → Extract To Object (Obj01)`.
2. Rename `Obj01` as receptor: `Obj01 → A → Rename Object`, write the name
   `receptor` and hit enter.
3. Similarly select the GAG molecule and extract this entry by the name
   `lig_xray`.

**You will know it worked** when the PyMOL object panel lists two separate
objects named `receptor` and `lig_xray`.

---

## 4. Preparing the receptor and ligand input files

Docking needs more than coordinates: hydrogens have to be added, waters and
non-standard residues removed, and the rotatable bonds of the ligand defined.
DockingPie does all of this and writes the PDBQT files that Vina reads.

### 4.1 Receptor input file

`PyMOL → Plugin → DockingPie 1.2 → Open Panel Vina → Sub-panel Receptors →
Import from PyMOL → Select receptor → Import → Check Add hydrogens, Remove
Non-standard residues, Remove Water (if you did not delete them before!) →
Generate Receptor → Select Receptor → Set`

### 4.2 Ligand input file

`DockingPie 1.2 → Panel Vina → Sub-panel Ligands → Import from PyMOL → Select
lig_xray → Import → Check All but Guanidinium and Amide, Add hydrogen →
Generate Ligand → Select Ligand → Set`

<img width="977" alt="DockingPie Vina panel: the Receptors sub-panel on the left and the Ligands sub-panel with its Active Torsions options on the right" src="https://user-images.githubusercontent.com/10772897/228326317-c51c952d-bd8d-4dc6-8373-c9c11cf27361.png">

> [!TIP]
> **Active torsions** are the single bonds the docking program is allowed to
> rotate while it searches. *All but Guanidinium and Amide* keeps those two
> chemical groups rigid, because they are planar in reality.

**You will know it worked** when the prepared files appear in the list boxes on
the right of each sub-panel (here `01_receptor_Vina` and `01_lig-xray_Vina`) and
the **Set** button has been pressed for both.

---

## 5. Assigning the search space: grid settings

The **grid box** (or search box) is the region of space in which the program
looks for poses. Centring it on the GAG seen in the X-ray structure focuses the
search on the known binding site.

### 5.1 Set the grid box centre

`PyMOL → Plugin → DockingPie 1.2 → Panel Vina → Sub-panel Grid Settings → Import
Objects from PyMOL → Selection: lig_xray`

Here we choose coordinates of the GAG in the X-ray structure as centre of the
docking box.

### 5.2 Set the grid box dimensions

Set the grid dimensions as follows, and then click **Set in Docking Tab**:

| Parameter | Value |
| --- | --- |
| All | 1 |
| x | 40 |
| y | 40 |
| z | 40 |

These numbers specify a box of dimension 40 Å x 40 Å x 40 Å centred at the
geometric centre of the GAG in the X-ray structure, defined as the search space
for docking. The docking program will try finding an optimized binding pose of
the ligand inside the defined search space only. The search space effectively
restricts where the movable atoms, including those in the flexible side chains,
should lie.

> [!IMPORTANT]
> Please note down the grid centre coordinates and dimensions. We will use these
> numbers later in the tutorial to perform docking of the GAG using GlycoTorch
> Vina, which is not supported in DockingPie 1.2 yet.

---

## 6. Running the docking with AutoDock Vina

Now the search itself. Vina generates many poses inside the grid box and ranks
them by predicted binding affinity, the lowest (most negative) value first.

1. Go to `DockingPie 1.2 → Panel Vina → Sub-panel Docking`.
2. Select **ALLvsALL** in the Docking tab.
3. Select the available cavity: **Grid Center_1**.
4. Select the Receptor(s): `01_receptor_Vina`.
5. Select the Ligand(s): `01_lig-xray_Vina`.
6. Set the search parameters:

   | Parameter | Value | Meaning |
   | --- | --- | --- |
   | Poses | 20 | Generate 20 docking poses |
   | Exhaustiveness | 8 | Exhaustiveness of the global search. This increases the time linearly and decreases the probability of not finding the minimum exponentially |
   | Energy Range | 5 | Maximum energy difference between the best binding mode and the worst one displayed (kcal/mol) |

7. Click **Run Docking → Start**.

<img width="534" alt="DockingPie Docking sub-panel with ALLvsALL selected, the Grid Center_1 cavity, Poses 20, Exhaustiveness 8, Energy Range 5 and the running progress dialogue" src="https://user-images.githubusercontent.com/10772897/228357313-1dfa7725-ccc9-46b4-9c3c-a1a83d524074.png">

> [!NOTE]
> The names listed under Receptor(s) and Ligand(s) are built from the object
> names you used in PyMOL, so they may differ from the ones shown here.

**You will know it worked** when the progress bars reach 100% and the log
reports the 20 modes with their affinities (see
[`tutorial/Run_1_Vina_log.txt`](tutorial/Run_1_Vina_log.txt)).

---

## 7. Analysing the Vina results

A docking run is only useful if you look at the poses. Because the GAG position
is known from the crystal structure, you can judge the result by eye and by
**RMSD**, the root-mean-square deviation in Å between the atoms of a docked pose
and the same atoms in the X-ray pose: the smaller the RMSD, the closer the
prediction.

1. When the docking run is 100% complete, a new entry **Vina** is created in
   PyMOL. Click **+** to expand the entries under **Vina**. The entry
   `Run_1_Vina` contains all the docking poses.
2. Visualize the docking poses in PyMOL and compare the docking poses with the
   one determined in the X-ray structure.

<img width="950" alt="Three views of 3-OST-1 in green cartoon with the magenta X-ray GAG pose superposed on the cyan Vina poses M1, M3 and M5" src="https://user-images.githubusercontent.com/10772897/228370232-28bc5583-befe-4d77-986b-03099f4e24a3.png">

---

## 8. GlycoTorch Vina: obtaining the input files

GlycoTorch Vina is a version of AutoDock Vina optimized for docking of
glycosaminoglycans to proteins, so the input files for both programs are the
same. In this case, we will copy the receptor and ligand input files prepared by
the DockingPie plugin and use them for docking with GlycoTorch Vina. Nothing has
to be prepared again.

1. Copy the files `01_receptor_Vina.pdbqt` and `01_lig-xray_Vina.pdbqt` from the
   DockingPie working directory, or download them from here:
   [`01_receptor_Vina.pdbqt`](tutorial/01_receptor_Vina.pdbqt) and
   [`01_lig-xray_Vina.pdbqt`](tutorial/01_lig-xray_Vina.pdbqt).
2. Type `pwd` in the PyMOL terminal to know the location of these files.

> [!TIP]
> **Typically the path is:**
> `C:\ProgramData\pymol\lib\site-packages\pmg_tk\startup\DockingPie1\lib\docking_program_main\tmp\Vina_tmp\`

---

## 9. GlycoTorch Vina: the configuration file

GlycoTorch Vina has no graphical interface, so the settings you clicked together
in DockingPie are written into a plain text file instead. This is where the grid
centre and box size you noted down in [section 5](#5-assigning-the-search-space-grid-settings)
are used.

One can write all the input information in a text file
[`GTVina.conf`](tutorial/GTVina.conf) and use it as input to GlycoTorch Vina. For
example:

```text
receptor = 01_receptor_Vina.pdbqt   # name of receptor input file
ligand = 01_lig-xray_Vina.pdbqt     # name of the ligand input file

out = Run_1_GTVina.pdbqt            # name of the docking output file
log = Run_1_GTVina_log.txt

center_x=11.46                      # x, y and z coordinate of the search box
center_y=12.49
center_z=47.96

size_x=40                           # Size of the search space box in Angstrom in x, y and z direction
size_y=40
size_z=40

num_modes=20                        # number of docking solutions
exhaustiveness=8                    # exhaustiveness of the global search (roughly proportional to time)
energy_range=5                      # within energy range
cpu=8                               # number of CPU cores used for docking

chi_coeff=1                         # Chi coefficient energy (used in vina-carb only)
chi_cutoff=2                        # Chi cutoff energy (used in vina-carb only)
```

> [!NOTE]
> `chi_coeff` and `chi_cutoff` control the carbohydrate-specific energy term
> that distinguishes GlycoTorch Vina from plain Vina. They are what makes the
> glycosidic linkages adopt realistic geometries.

---

## 10. GlycoTorch Vina: running the docking

GlycoTorch Vina is run from a terminal rather than from PyMOL.

1. Copy both input PDBQT files and the `GTVina.conf` configuration file into one
   directory, and then open the Command Prompt.
2. Change directory to the working directory. Write `cd` and drag and drop the
   working directory onto the command prompt.
3. Then run GlycoTorch Vina:

   ```bash
   GlycoTorchVina.exe --config GTVina.conf
   ```

4. Wait until the docking is done.

**You will know it worked** when `Run_1_GTVina.pdbqt` and `Run_1_GTVina_log.txt`
appear in the directory, the log ending with `Writing output ... done.` (compare
with [`tutorial/Run_1_GTVina_log.txt`](tutorial/Run_1_GTVina_log.txt)).

---

## 11. Comparing Vina and GlycoTorch Vina

The point of the whole exercise: does a carbohydrate-aware scoring function
reproduce the experimental binding mode better than the general-purpose one?

Open the GlycoTorch Vina output file, `Run_1_GTVina.pdbqt`, in PyMOL and
visualize the docking poses generated by Vina and GlycoTorch. The top-ranked
pose (M1) from GlycoTorch closely resembles the crystal structure binding mode
of the GAG, while only the 5th ranked docking pose from Vina is in close
agreement with the crystal structure binding mode.

<img width="950" alt="3-OST-1 with the magenta X-ray GAG pose compared against the GlycoTorch Vina M1 pose at -8.5 kcal/mol and the Vina M3 and M5 poses" src="https://user-images.githubusercontent.com/10772897/228370979-7f82046c-ed39-4831-9af4-afd2c895ba9a.png">

The results suggest that GlycoTorch performed better than Vina in terms of
generating docking poses that are close to the crystal structure binding mode of
the GAG. Specifically, the highest ranked pose generated by GlycoTorch (labeled
as "M1") was very close to the crystal structure binding mode, while only the
5th ranked pose generated by Vina was close to the crystal structure binding
mode.

It is evident that GlycoTorch Vina may be a more accurate or effective docking
program for predicting the binding mode of glycosaminoglycans (GAGs) than Vina.
However, it is important to note that the performance of different docking
programs can vary depending on various factors. Therefore, it may be necessary
to analyze the top few docking poses and use other methods, like molecular
dynamics, to further validate the results and confirm the accuracy of the
docking predictions.

---

## References

[1] DeLano, WL. (2002). "The PyMOL Molecular Graphics System on World Wide Web." CCP4 Newsletter On Protein Crystallography

[2] DockingPie: Serena Rosignoli, Alessandro Paiardini, DockingPie: a consensus docking plugin for PyMOL (2022). [Bioinformatics, 38(17) pp. 4233–4234](https://doi.org/10.1093/bioinformatics/btac452).

[3] Ruiz-Carmona, S., Alvarez-Garcia, D., Foloppe, N., Garmendia-Doval, A. B., Juhos, S., Schmidtke, P., Barril, X., Hubbard, R. E., & Morley, S. D. (2014). rDock: a fast, versatile and open source program for docking ligands to proteins and nucleic acids. [PLoS computational biology, 10(4), e1003571.](https://doi.org/10.1371/journal.pcbi.1003571)

[4] O. Trott, A. J. Olson, AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization and multithreading (2010). [Journal of Computational Chemistry 31:455-461](https://onlinelibrary.wiley.com/doi/10.1002/jcc.21334)

[5] Ravindranath PA, Forli S, Goodsell DS, Olson AJ, Sanner MF. AutoDockFR: Advances in Protein-Ligand Docking with Explicitly Specified Binding Site Flexibility (2015). [PLoS Comput Biol. 11(12):e1004586.](https://doi.org/10.1371/journal.pcbi.1004586)

[6] O'Boyle, N.M., Banck, M., James, C.A. et al. Open Babel: An open chemical toolbox. [J Cheminform 3, 33 (2011).](https://doi.org/10.1186/1758-2946-3-33)

[7] Meli, R., Biggin, P.C. spyrmsd: symmetry-corrected RMSD calculations in Python. [J Cheminform 12, 49 (2020).](https://doi.org/10.1186/s13321-020-00455-2)

---

## Acknowledgements

This tutorial is based on the tutorial created by the authors of the DockingPie
program [2].

This workshop is supported by an Institutional Development Award (IDeA) from the
National Institute of General Medical Sciences of the US National Institutes of
Health under award number **P20GM130460**.

---

## Author

**Sushil Mishra, PhD**
Assistant Professor of Biomedical Engineering
Biomolecular Simulation Group, The University of Mississippi
University, MS 38677, USA

[Group website](https://glycodynamics.github.io) ·
[X / @glycodynamics](https://x.com/glycodynamics) ·
[GitHub](https://github.com/glycodynamics)
