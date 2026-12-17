# Format of the pyAF projects (.pyaf)

A `.pyaf` project is a standard HDF5 file. It holds the curves, the maps, the results of the computations and the settings of pyAF, so it can be read without pyAF and without the original AFM files.

The arrays are compressed with Blosc: read them with [PyTables](https://www.pytables.org) (used by pyAF), or with `h5py` and the `hdf5plugin` package. Nothing in a project is executed when it is read.

## 1. Structure

```
/data
    /_0                     first file
        /curves             approach, retraction (pause, modulation)
        /piezo_image        piezo_image
        /positions          approach_positions, retraction_positions
        /results            results of the computations
    /_1 ...                 next files
/pyaf_project               attributes: format, version (of pyAF), nbr_files
    experiment              settings of the project (JSON)
    file_0, file_1 ...      settings of each file (JSON)
    /arrays                 a0, a1 ...: arrays of the settings
```

The settings `file_N` have a `unique_id`: the data of this file are in `/data/_<unique_id>`.

In the tables below, `nx` and `ny` are the numbers of pixels of the map (1 × 1 for a single curve), and `[i, j]` is the pixel at column `i` (x) and line `j` (y), from the bottom left corner of the map.

## 2. Curves and heights

| Dataset | Shape | Content |
|---|---|---|
| `curves/approach` | nx, ny, rows, points | Approach, from the far end to the contact |
| `curves/retraction` | nx, ny, rows, points | Retraction, **also stored from the far end to the contact** (reverse of the recording), except for the PeakForce files: from the contact to the far end |
| `curves/pause` | nx, ny, rows, points | Pause segment, if recorded |
| `curves/modulation` | nx, ny, segments, rows, points | Sine modulations (microrheology), if recorded. Valid points of each segment: `modulation_nbr_points` |
| `piezo_image/piezo_image` | nx, ny | Height of the piezo at the end of the approach [nm] |
| `positions/approach_positions` | nx, ny, 2 | First index and end (excluded) of the valid points of the approach |
| `positions/retraction_positions` | nx, ny, 2 | The same for the retraction |

Rows of the curves (32-bit floats):

| Row | Content |
|---|---|
| 0 | Piezo extension [nm], increasing towards the sample |
| 1 | Deflection [V], as recorded: multiply it by the deflection sensitivity [nm/V] |
| 2 | Time [s], JPK and Nanosurf files only |

The time of the retraction is in the order of the recording, unlike its two other rows: the time of the point `k` is `retraction[i, j, 2, ::-1][k]`.

The curves are the raw data: the tilt correction and the smoothing are settings, applied when the curves are used.

## 3. Results

The results of a computation are valid only if its flag is `true` in the settings of the file. The tables of a computation which was not done are empty or at 0.

The deflections and the baselines of the results are the ones of the curves after the tilt correction and the smoothing, if they were applied: they cannot be compared directly with the raw deflection.

Two kinds of datasets:

- **Map**: one value (or a few) per pixel, `[i, j]`.
- **List**: a variable number of values per curve. The row of the pixel `[i, j]` is `i * ny + j`.

### Elasticity (`stiffness_calculated`)

| Dataset | Kind | Content |
|---|---|---|
| `pocs_indices` | map | Index of the point before the point of contact, on the approach |
| `pocs_real` | map, 2 | Point of contact: piezo extension and deflection [nm] |
| `fits_poc` | map, 3 | Baseline: slope [nm/nm], offset [nm], threshold of the detection [nm] (noise of the baseline × its multiplier) |
| `topography` | map | Zero-force height [nm], minimum at 0 |
| `indentation` | map | Indentation reached in the fit [nm] |
| `fit_quality` | map, 3 | R², 1 if the point of contact was fixed (0 if fitted), shift of the fitted point of contact from the detected one [nm] |
| `stiffness_array` | list | Elasticity [Pa], or stiffness [N/m] with the Slope model (`used_stiffness_model_selected` = 3): one value, or one per indentation segment |
| `stiffness_corrected` | list | Elasticity with the bottom effect correction [Pa] (`stiffness_corrected`) |

### Work and rupture force (`work_and_rupture_force1_calculated`)

| Dataset | Kind | Content |
|---|---|---|
| `jocs1_indices`, `jocs2_indices` | map | Indexes of the points before the two jumps of contact, on the retraction (1: end of the contact, far side; 2: start of the adhesion, sample side) |
| `jocs1_real`, `jocs2_real` | map, 2 | Their piezo extension and deflection [nm] |
| `fits_joc` | map, 3 | Baseline: slope [nm/nm], offset [nm], threshold of the detection [nm] (negative: below the baseline) |
| `work` | map | Work of detachment [J] |
| `rupture_force1` | map | Rupture force [N] |

### Events (`events_calculated`)

The events of a curve are in the order of the stored retraction: the first one is the last rupture (farthest from the sample).

| Dataset | Kind | Content |
|---|---|---|
| `events_positions_start`, `events_positions_middle`, `events_positions_stop` | list | Indexes of the events on the retraction |
| `events_forces` | list | Force of the steps [N] |
| `events_slopes` | list | Slope of the force after the rupture [nN/nm] |
| `events_classes` | list | 0: undetermined, 1: bond, 2: tether |
| `events_forces_distance` | list | Distance from the jump of contact [m] |
| `events_jocs2_indices` | map | Index of the jump of contact on the retraction |
| `events_jocs2_real` | map, 2 | Its piezo extension and deflection [nm] |
| `events_fits_joc` | map, 3 | Baseline: slope [nm/nm], offset [nm], threshold of the detection [nm] |
| `loading_rates` | list | Loading rate of each event [N/s] (`loading_rates_calculated`) |

### Results stored with the settings

These arrays are in the settings of the file (section 4). The values which were not found are NaN.

| Setting | Flag | Shape | Values (last dimension) |
|---|---|---|---|
| `visco_results` | `visco_calculated` | nx, ny, 6 | E₀ [Pa], power-law exponent β, time of the contact [s], force offset [N], R², sample height used by the bottom effect correction [nm] |
| `microrheo_results` | `microrheo_calculated` | nx, ny, frequencies, 4 | G′ [Pa], G″ [Pa], R², working indentation [m] |
| `breakthrough_results` | `breakthrough_calculated` | nx, ny, events, 4 | Force [N], thickness [nm], indexes of the force peak and of the end of the jump on the approach |
| `brush_results` | `brush_calculated` | nx, ny, 5 | Modulus of the body [Pa], brush length [nm], grafting density [1/µm²], R², surface of the body from the point of contact [nm] |
| `plant_results` | `plant_calculated` | nx, ny, 6 | k_as [N/m], k_as of the approach and of the retraction [N/m], their R², E Hertz [Pa] |

The wall modulus and the turgor pressure of the plant cells are not stored: pyAF computes them from `plant_results`, the ROIs and the wall thickness. They are in the exported tables. The formulas of all the models are in [models.md](models.md).

## 4. Settings

`experiment` and `file_N` are JSON texts (UTF-8, stored as bytes). The main settings of a file:

| Setting | Content |
|---|---|
| `filename`, `file_type`, `date` | Original file |
| `nbr_pixels_x`, `nbr_pixels_y` | Size of the map [pixels] |
| `scan_size_x`, `scan_size_y` | Size of the map [nm] |
| `_original_spring_constant`, `_spring_constant` | Spring constant [N/m]: from the file, and entered by the user (`null` if not changed) |
| `_original_deflection_sensitivity`, `_deflection_sensitivity` | Deflection sensitivity [nm/V], the same way |
| `approach_velocity`, `retraction_velocity` | Velocities [nm/s] |
| `tip_radius`, `tip_angle`, `poisson_ratio` | Tip radius [nm], half-angle [°], Poisson's ratio |
| `discarded_curves` | Map, 1 for the discarded curves |
| `roi_list` | ROIs, the pixels `[i, j]` of each one in `values` |
| `used_...` | Value of a setting used by the last computation |

The values without equivalent in JSON are objects with a key starting with `__`:

| JSON | Value |
|---|---|
| `{"__array__": n}` | Array, in `/pyaf_project/arrays/a<n>` |
| `{"__float__": "nan"}` | `nan`, `inf` or `-inf` |
| `{"__scalar__": dtype, "value": v}` | NumPy number |
| `{"__tuple__": [...]}`, `{"__set__": [...]}` | Tuple, set |
| `{"__dict__": [[key, value], ...]}` | Dictionary whose keys are not all texts |
| `{"__strings__": dtype, "shape": s, "values": [...]}` | Array of texts |
| `{"__object__": name, "state": {...}}` | Object of pyAF (a ROI, a row of the Plots tab...) and its attributes |

## 5. Example

Force curve, point of contact and elasticity of a pixel, with Python (`pip install numpy tables`):

```python
import json
import tables

with tables.open_file("project.pyaf") as project:
    settings = json.loads(bytes(project.root.pyaf_project.file_0.read()))
    data = project.get_node("/data/_" + str(settings["unique_id"]))
    ny = settings["nbr_pixels_y"]
    i, j = 0, 0


    def value(name):
        """Value entered by the user, else the one of the file."""
        changed = settings["_" + name]
        return settings["_original_" + name] if changed is None else changed


    # Approach: piezo [nm], deflection [nm] and force [nN] (raw curve: the
    # baseline is not at 0)
    start, stop = data.positions.approach_positions[i, j]
    piezo, volts = data.curves.approach[i, j, :2, start:stop]
    deflection = volts * value("deflection_sensitivity")
    force = deflection * value("spring_constant")

    if settings["stiffness_calculated"]:
        piezo_contact, deflection_contact = data.results.pocs_real[i, j]
        elasticity = data.results.stiffness_array[i * ny + j]
        print("Contact at", piezo_contact, "nm, E =", elasticity, "Pa")  # N/m: Slope model

    # ROIs: pixels of each one
    rois = [roi["state"]["values"] for roi in settings["roi_list"]]
```
