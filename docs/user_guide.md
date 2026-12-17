# User guide

The basic path in pyAF, from the files of the microscope to the comparison of conditions: load, check, correct, compute, sort, compare, export. The example is the elasticity; the other computations follow the same path.

The formulas are in [models.md](models.md), the format of the projects in [file_format.md](file_format.md), and the installation in the [README](../README.md).

1. [Overview](#1-overview)
2. [Load the files](#2-load-the-files)
3. [Check the calibration and the curves](#3-check-the-calibration-and-the-curves)
4. [Correct the curves and the heights](#4-correct-the-curves-and-the-heights)
5. [Compute the elasticity](#5-compute-the-elasticity)
6. [Check the results](#6-check-the-results)
7. [Sort the curves](#7-sort-the-curves)
8. [Select regions of the maps](#8-select-regions-of-the-maps)
9. [Compare the conditions](#9-compare-the-conditions)
10. [Export](#10-export)
11. [Save the project](#11-save-the-project)
12. [Problems](#12-problems)

## 1. Overview

The main window has six tabs, used from left to right:

| Tab | Use |
| --- | --- |
| **Data** | list of the files, calibration, raw curves, curve sorting |
| **Compute** | corrections, parameters and computations |
| **Results** | maps and fitted curves |
| **Plots** | distribution of the values of each file |
| **Replicates** | files grouped in replicates, replicates in conditions |
| **SuperPlots** | comparison of the conditions, with the tests |

*Results*, *Plots* and *Replicates* open after the first computation.

Most buttons, lists and column headers have a tooltip: leave the mouse on them. The **?** buttons explain a computation.

Moving between the curves of a map, in *Data*, *Compute* and *Results*:

- click on a pixel, use the arrow keys, or type its position (from 1);
- **Random** (or the **R** key) shows a curve at random, **<** and **>** go back to the last ones.

In the list of the files, after a click on it, the up and down arrows change the file.

## 2. Load the files

1. Click **Load** in the first window and select the files. Maps, single curves and projects (`.pyaf`) can be selected together.
2. The next window lists them. Click on **Name** or **Date** to sort them: they are loaded in this order. Untick the ones you do not want; **Add more** adds files from another folder.
3. Click **Load**.

The *Error* column shows the files with a problem. An *Incomplete file* (map stopped before its end) can be loaded. For a *Nanoscope version error*, choose the version of the Nanoscope software in the list.

To add files later: **+** in the *Data* tab, or *File / Load more ...*. Below the list, **-** removes the selected file from pyAF (not from the disk), **Rename** renames it, and **Copy** duplicates it, e.g. to compare two sets of parameters on the same data.

## 3. Check the calibration and the curves

The *Calibration* box has the values saved by the microscope. Check them first: every force and modulus depends on them.

- Type a value to correct it. **Apply on all** gives the three values of the selected file to all the files: only for files recorded with the same cantilever and calibration.
- **Reset** gives back the value of the file for the parameter whose name is in bold (click on a name to select it), **Reset all** the three values of all the files.
- After a change of the spring constant or of the deflection sensitivity, compute again.

To check the deflection sensitivity, show a curve recorded on a hard substrate (glass), choose **Force vs distance** in the *Navigation* box and turn on **Zoom**: the contact is vertical when the sensitivity is right.

Then look at a few curves of each file (**Random**). A good curve has a flat baseline before the contact, long enough to be fitted, and a clear contact.

## 4. Correct the curves and the heights

These corrections are optional, in the *Compute* tab. Make them before the computation: the results do not change until you compute again.

### Tilted baseline and noise: Tilting/Smoothing

If the baseline is tilted:

1. Turn on **Apply to all** to correct all the files.
2. Leave **Auto** on: pyAF finds the baseline of each curve, and one slope for each file.
3. Click **Fit from trace** (baseline of the approach) or **Fit from retrace** (retraction). The correction is applied to both parts of the curve.
4. A message lists the curves with a short baseline or an unusual slope: look at them. **Check** shows them on a map, **Reset** removes the correction.

Without *Auto*, the baseline is fitted between the two heights of **Segment**, for each curve.

**Smoothing** (Savitzky-Golay) reduces the noise; a larger *Width* smooths more. Keep it off unless the noise prevents the detection of the contact: it also rounds the contact and the jumps.

### Height of the maps: Flatten

**Flatten** removes the offset (order 0), the slope (1) or the curvature (2) of each line. Drag rectangles on the cells in the left map to leave them out of the fits, then click **Apply**. It changes the heights, not the elasticity.

### Missing lines: Clean Up

**Clean Up** lists the curves too short to be fitted, and can replace a curve or a line by another one. The replaced data are lost in the project. To only ignore a curve, discard it ([section 7](#7-sort-the-curves)).

## 5. Compute the elasticity

In the *Compute* tab, the *Elasticity* page has the parameters, and the curve above shows the detection of the point of contact.

### Files concerned

- **Apply to all** (on by default) gives the parameters you type to all the files.
- **Compute all** (off by default) computes all the files. Otherwise only the selected one is computed.

With maps and single curves loaded together, both only concern the files of the same kind as the selected one.

### Point of contact

On the curve, the red line is the fit of the baseline, with the points used in thick red. The green line is the detection threshold, and the magenta dot the point of contact.

| Parameter | Default | Meaning |
| --- | --- | --- |
| Fit skip (start) | 100 nm | start of the curve left out |
| Fit length | 500 nm | length of the baseline fitted |
| Fit noise | 5 | threshold, in multiples of the noise of the baseline |
| Fit refit | 500 nm | the baseline is fitted again, on a segment ending at this distance before the contact (0: no refit) |
| Refit | 2 | number of refits |

Check the dot on several curves:

- dot too early, in the baseline: increase *Fit noise*;
- dot too late, in the contact: decrease *Fit noise*, or make sure that the red segment is not already in the contact (increase *Fit refit*);
- short curves: reduce *Fit length* and *Fit refit*.

### Model

Choose the model according to the shape of the tip, then enter its radius or its **half-opening** angle (from the axis to the face), and the Poisson ratio (0.5: incompressible sample).

| Tip | Model |
| --- | --- |
| bead, indentation much smaller than its radius | Paraboloid (Hertz) |
| bead, deeper indentation | Sphere (Sneddon) |
| pyramidal tip | 4-sided pyramid (Barber & Billings) |
| pyramidal tip, indentation close to the radius of its apex | Blunted 4-sided pyramid (Rico) |
| conical tip | Cone (Sneddon), or Blunted cone (Briscoe) |
| cylinder with a flat end | Flat punch (Sneddon) |

The default values of the radius and of the angle are only examples: enter the ones of your tip. The other models are described in [models.md](models.md#3-elasticity-contact-models).

### Method and fit range

**Fitting** gives one modulus per curve. **Tomography** gives the slope of each segment of the indentation, in N/m.

With *Fitting*, the **Fit range** is in percentage of the maximum force (0 to 100 % by default), or in nm of indentation (Stop 0: up to the end). Use the same range for all the files you compare: the modulus can depend on the depth.

The fit also adjusts the point of contact. It keeps the detected one when the sample is too stiff for the cantilever (*Min. indentation*) or when the fit moves it too far (*Max. POC shift*).

### Thin samples

On a thin sample, the stiff substrate increases the modulus. The *B.E.C.* box corrects it, with the height of the sample (**Sample height**) or the substrate drawn on the map (**Substrate ROI**, see [section 8](#8-select-regions-of-the-maps)). When one of them is set, *Compute* also gives the corrected modulus, next to the uncorrected one.

### Compute

Click **Compute**. The message at the end lists the curves that could not be fitted, and warns if the indentation is larger than the tip radius with the paraboloid: in this case, change the model or the fit range.

To use again the parameters of a previous analysis, click **Load parameters** and choose a parameters file exported by pyAF ([section 10](#10-export)).

## 6. Check the results

In the *Results* tab, choose the map in the list **Map** (the maps not computed are greyed out). Click on the pixels: the curve shows its point of contact and its fit.

Check at least:

- **Elasticity**: are the extreme values on real structures, or on bad curves?
- **Fit R²**: low values show the curves the model does not describe.
- **Indentation**: compare it with the radius of the tip and the thickness of the sample.
- **Fit: fixed point of contact**: 1 where the point of contact could not be fitted.

For the curve, the type **Residuals plot** shows the difference between the curve and its fit.

A right-click on the map opens its options, with **Color Options** for the colour scale (limits, log scale). **Multi Meshgrids** shows the maps of all the files together, **Profiles** the values along a line (drawn first with **Plot profile**, in the right-click menu), and **Used parameters** the parameters of the results displayed.

If a parameter is wrong, change it in *Compute* and compute again: the results are replaced.

## 7. Sort the curves

A discarded curve is crossed on the maps and left out of the plots, the statistics and the exports. Its data are kept, and it can be used again.

Decide what a bad curve is before you compare the conditions, and use the same criteria for all of them. Discard curves for their shape (no contact, no baseline, several contacts), not for their value.

### By hand

**Ctrl+D** (Cmd+D on macOS) discards the curve displayed, or keeps it again. Also with a right-click on the map: **Discard curve**. The same menu discards the curves too short to be fitted (**Discard short curves**).

### Automatically

With many curves, pyAF learns from a few examples, in the *Curve sorting* box of the *Data* tab:

1. Show a curve and click **Good** or **Bad** (keys **G** and **B**). Mark 5 to 10 good curves, and 5 to 10 of each kind of bad curve, in any file.
2. Click **Sort all files**: the bad curves of all the files are discarded.
3. Click **Check uncertain** to see the curves the sorting is the least sure of, and mark them. After about ten marks, click **Sort all files** again.
4. Look at a few kept and discarded curves in each condition.

**Undo** keeps again the curves discarded by the sorting. The marks are lost when pyAF is closed; the discarded curves are saved in the project.

The tilt correction and the smoothing are not applied to the discarded curves: with these corrections, compute again if you use a discarded curve again.

## 8. Select regions of the maps

A ROI limits the results to a part of a map, e.g. the cell without the substrate. Click **ROI Manager** (*Compute* or *Results* tab):

1. Choose the file, and the map to draw on.
2. Click **Add ROI**, then draw on the map with **Draw**; **Erase** removes pixels. *Pencil size* changes the size of the pencil.
3. For another region, add another ROI: the *Draw* column selects the one drawn.

Then:

- in the *Plots* tab, the column **ROI** limits a row to the ROI chosen;
- **Define as substrate** makes the ROI the reference of the heights, for the bottom effect correction and **Planefit**;
- **Discard data** discards the curves of the ROI;
- **ROI assistance** completes the ROIs from a few pixels drawn in each of them.

## 9. Compare the conditions

pyAF uses four levels:

> **condition** (control, treated...) > **replicate** (independent repetition: one dish, one gel) > **file** (one map or one single curve) > **curves**

The replicate is what is counted in the tests. Several maps of the same dish are not independent: put them in the same replicate. Counting each curve as an independent measurement gives p-values that are far too small.

### Files: Plots tab

1. Choose the type of result in the list below the plot.
2. Tick the rows to display them. They are not ticked after the first computation: the box in the header ticks all of them.
3. Choose the **Replicate** of each file. For several files, select their rows, then right-click on the header of the table: **Change selected replicates**. The same menu adds and renames the replicates.

The table gives the mean, the median and the standard deviation of each file. To show two ROIs of the same file, duplicate its row (*Plots / Duplicate row*) and choose another ROI.

The values far from the others can be outside of the plot: their number is written above or below their violin. They are kept in the statistics.

**vs Time** shows the median of each ticked file along the experiment: a trend can come from the sample, the tip or the calibration.

### Replicates tab

1. Choose the **Condition** of each replicate. Two conditions are ready; a right-click on the header of the table adds and renames them.
2. If the conditions were measured in parallel (same day, same cells), give the same **Experiment** number to the replicates done together: it is used by the paired tests and by the colours of the SuperPlots. By default, it is the order of the replicate in its condition. Choose the conditions first.

### SuperPlots tab

Each small dot is a file (median of its curves), each large dot a replicate (mean of its files). The bar is the mean of the replicates. Below each condition, *N* is the number of replicates and *n* the number of files.

The unticked rows of the *Plots* tab are used here too. To leave a file out, set its replicate to *None*.

1. Choose the **Control**, or *None: all pairs* to compare all the conditions with each other.
2. Choose **Unpaired**, or **Paired (same exp.)** for replicates with the same experiment number.
3. Choose the **Test**: *Replicate means*, or *Mixed model*, which uses all the curves and takes into account that the curves of a file, and the files of a replicate, are not independent.
4. Turn on **Log scale** if the values extend over several decades. It also applies to the tests.

| Test on the replicate means | Two conditions | Several, with a control | All pairs |
| --- | --- | --- | --- |
| Unpaired | Welch t-test | Dunnett | Tukey (also for two conditions) |
| Paired | paired t-test | paired t-tests, Holm correction | paired t-tests, Holm correction |

Choose the test before looking at the p-values. At least two replicates per condition are needed to compute a test, and this is very few: look at the **fold change** and its 95 % confidence interval, which shows how large the effect can be.

## 10. Export

The *Export* menu:

| Export | Content |
| --- | --- |
| Data table (CSV) | one row per curve (or per event), for the ticked rows of the *Plots* tab |
| Summary per row (CSV) | statistics of each ticked row |
| SuperPlot values and tests (CSV) | value of each file, and the tests in a second file (`_tests.csv`) |
| DFS fits (CSV) | fits of the DFS window (force spectroscopy) |
| Map values (32-bit TIFF, for analysis) | values of the map of the *Results* tab, for ImageJ / Fiji |
| Map figure (PNG, PDF or SVG) | the same map as a figure, with its colour bar |
| Parameters (JSON) | calibration and parameters of all the files |
| Everything to a folder | all of the above, for all the files and all the computed results |

The parameters are written with each export, in a `.params.json` file next to it (inside the image for the TIFF). Keep this file: it documents the analysis, and **Load parameters** can read it.

**Units**: the data table and the summary are in SI units (elasticity in Pa, forces in N), except the indentation, in nm. The SuperPlot values are in the unit of the plot (elasticity in kPa), and the maps in the unit of their colour bar.

For the other figures, the *Figures* menu opens the map, the curve or the plot displayed in a window, where it can be zoomed and saved. **White background**, in the options of the plots, is made for publications.

## 11. Save the project

*File / Save* (Ctrl+S, Cmd+S on macOS) writes a project (`.pyaf`) with the curves, the parameters, the results, the ROIs, the discarded curves and the replicates. The files of the microscope are never modified, and are not needed to open the project again.

pyAF does not save automatically, and does not ask to save when it is closed. A message reminds you every 5 minutes (it can be turned off in the preferences).

## 12. Problems

- **There is not enough space in the temporary folder**: pyAF copies the curves to a temporary file, which needs about twice the size of the files. In the first window, click **Advanced**, then **Change path**, and choose a folder on a disk with more space. If files are already loaded, save the project, close pyAF and open the project with the new folder.
- **No elasticity value was found**: the baseline window (*Fit skip* + *Fit length*) may be longer than the curve: reduce it. Otherwise, check the fit range.
- **The fit failed for some curves**: they have no contact, or not enough points in the fit range. They have no value; look at them, and discard them if they are bad.
- **The modulus is far from what you expect**: check the spring constant, the deflection sensitivity, the unit of the radius (nm), the half-opening angle and the point of contact, in this order.
- **Nothing in the plot of the Plots tab**: tick the rows.
- **No test in the SuperPlots tab**: choose the replicate of each file, then the condition of each replicate, with at least two replicates per condition.
- **An error window opens**: **Create issue** copies the log of pyAF and opens the page of the bug reports, where you paste it. This page is public, and the log has the names of your files: remove them if needed. Do not overwrite your project after an error: save it under another name.

Report bugs at https://github.com/sebastienjanel/pyAF/issues.
