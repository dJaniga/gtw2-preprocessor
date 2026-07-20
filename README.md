# gtw2pre — GTW2 input file preprocessor

`gtw2pre` builds a complete GTW2 input file (`.inp`) from three small JSON
files that are easy to edit and to keep under version control:

| file              | content                                                     |
|-------------------|-------------------------------------------------------------|
| `geology.json`    | **mandatory** — geological column: depth intervals, rocks and their thermal properties, geothermal gradients |
| `well.json`       | **mandatory** — well trajectory (vertical / slanted / horizontal sections) and casing designs with their materials |
| `simulation.json` | everything else: GTW2 parameters, mesh, time stepping, output times, injection history |

The preprocessor walks the well trajectory through the geological column and
generates the GTW2 segment table automatically:

* well sections are **split at every geological layer boundary**, so each GTW2
  segment sits in exactly one rock;
* `dz_ds` is computed from the section type / inclination;
* `temp_diff` of each segment is computed from the geothermal gradient of the
  layer and the vertical interval the segment covers;
* `nz_cells` is computed from a target cell length;
* the `begin_properties` block is assembled from the well materials
  (insulation, steel, cement, …) plus the rocks of the geology file.

## Usage

```
python -m gtw2pre -g geology.json -w well.json -s simulation.json -o mycase.inp
```

(or just `gtw2pre …` after `pip install -e .`). Without `-o` the output name
is `<case_name>.inp`. A summary of the generated segments is printed, and it
is also embedded as a comment in the `.inp` file. Then run the simulator:

```
gtw2 input=mycase.inp
```

A complete worked example is in `examples/` (run from the project root):

```
python -m gtw2pre -g examples/geology.json -w examples/well.json -s examples/simulation.json -o examples/example.inp
```

## 1. The geological section — `geology.json`

Depths are in metres, **positive downwards**, starting at 0 at the surface.
Layers must be contiguous (no gaps, no overlaps) and must cover the whole
vertical reach of the well.

```json
{
  "surface_temperature": 11.0,
  "geothermal_gradient": 0.0325,

  "layers": [
    { "name": "Overburden", "rock": "shale",     "top": 0.0,    "bottom": 1200.0 },
    { "name": "Rotliegend", "rock": "sandstone", "top": 1200.0, "bottom": 2600.0,
      "geothermal_gradient": 0.030 }
  ],

  "rocks": {
    "shale":     { "heat_cond": 2.1, "heat_cap": 900.0, "density": 2500.0, "darcy_flux": 0.0 },
    "sandstone": { "heat_cond": 3.0, "heat_cap": 830.0, "density": 2650.0 }
  }
}
```

* `surface_temperature` [°C] — becomes `temp_surf` (unless overridden in
  `simulation.json`).
* `geothermal_gradient` [°C/m] — default gradient; each layer may override it.
* `rocks` — units: `heat_cond` [W/(m·K)], `heat_cap` [J/(kg·K)],
  `density` [kg/m³], `darcy_flux` [m/s] (optional, default 0).

## 2. The well configuration — `well.json`

```json
{
  "trajectory": [
    { "name": "vertical", "type": "vertical",   "length": 3000.0, "casing": "cased" },
    { "name": "build",    "type": "slanted",    "length": 1200.0, "inclination": 60.0, "casing": "cased" },
    { "name": "lateral",  "type": "horizontal", "length": 2500.0, "casing": "open-hole",
      "cell_length": 100.0 }
  ],

  "casings": {
    "cased": {
      "dr_tube": 0.050, "dr_wall": 0.015, "dr_annulus": 0.01585,
      "dr_layer1": 0.00805, "dr_layer2": 0.010, "dr_layer3": 0.010,
      "roughness": 0.0,
      "props_wall": "wall", "props_layer1": "casing",
      "props_layer2": "cement", "props_layer3": "rock"
    }
  },

  "materials": {
    "wall":   { "heat_cond": 0.1,  "heat_cap": 300.0, "density": 250.0 },
    "casing": { "heat_cond": 43.0, "heat_cap": 466.0, "density": 8000.0 },
    "cement": { "heat_cond": 0.8,  "heat_cap": 880.0, "density": 1900.0 }
  }
}
```

### Trajectory

Sections are listed from the surface downwards. `length` is the measured
length along the well [m]. The steepness comes from the section `type`:

* `"vertical"` → `dz_ds = -1`
* `"horizontal"` → `dz_ds = 0`
* `"slanted"` → give `inclination` in degrees from vertical
  (0 = straight down, 90 = horizontal, up to 180 = straight up),
  or an explicit `dz_ds` (GTW2 convention, negative pointing down).
* `"build"` → a curved build/drop section with accurate curvature. Give
  `build_rate` [°/30 m, dogleg-severity convention] and `final_inclination`
  [°]; the start inclination is taken from the end of the previous section
  (or vertical at the surface), and the arc length follows from the two.
  The arc is discretized into straight pieces of at most `max_step` m
  (default 30). Each piece gets the exact average steepness of its part of
  the arc, so the accumulated TVD is exact for the circular arc regardless
  of the step size. Example:

  ```json
  { "name": "kickoff", "type": "build", "build_rate": 3.0,
    "final_inclination": 90.0, "max_step": 30.0, "casing": "cased" }
  ```

`cell_length` [m] optionally overrides the mesh cell length for one section.

### Detailed 3-D geometry: survey mode

Instead of `trajectory`, a well can be described by a directional survey —
useful when you have the real well path from drilling data. Note that GTW2
is axisymmetric, so only the TVD-vs-MD profile enters the simulation;
azimuth is still used where it matters, in the minimum-curvature conversion
(a turn adds dogleg and changes the vertical progress).

```json
{
  "survey": [
    { "md": 0,    "inc": 0,  "azi": 0 },
    { "md": 2500, "inc": 0,  "azi": 0 },
    { "md": 2650, "inc": 12, "azi": 45 },
    { "md": 3550, "inc": 90, "azi": 48 },
    { "md": 6000, "inc": 90, "azi": 48 }
  ],
  "casing_program": [
    { "to_md": 3550, "casing": "cased" },
    { "casing": "open-hole", "cell_length": 100.0 }
  ]
}
```

* Stations need `md` [m] plus one of two formats (consistent for the whole
  survey; mixing formats is an error):
  - **`tvd` [m]** — the TVD–MD profile directly. Each interval becomes a
    straight piece with `dz_ds = -(Δtvd/Δmd)`. This is the simplest input
    if you already have a computed well path.
  - **`inc`/`azi` [°]** — a classic directional survey, converted with the
    **minimum-curvature method** (`azi` defaults to 0).

  If every station carries a `tvd`, the `tvd` values win even when `inc`
  and `azi` columns are also present, so exported survey tables can be
  pasted in as-is. The first station must be at `md = 0` (and `tvd = 0`).
* Casings are assigned by measured depth with `casing_program` (ascending
  `to_md`; the last entry may omit it to mean "to total depth"), or with a
  single `casing` for the whole well. Survey intervals are split where the
  casing changes.
* Consecutive intervals that end up identical (same steepness, casing and
  geological layer — e.g. a long vertical hold sampled every 30 m) are
  merged back into one GTW2 segment, so a dense survey does not bloat the
  segment table. Curved parts keep one segment per interval, preserving the
  curvature.

`examples/well-build.json`, `examples/well-survey.json` (inc/azi) and
`examples/well-survey-tvd.json` (md/tvd) all describe the same well. The option `-p path.csv` writes the computed
well path (md, tvd, horizontal displacement, section, layer) to a csv file
so the geometry can be checked before running GTW2.

### Casings

Each section refers to a casing design by name. The `dr_*` values are the
radial build-up (radius of the inner tube, then thicknesses) exactly as in
the GTW2 segment table; `props_*` name the materials of the insulating wall
and the three layers outside the annulus.

The special value `"rock"` for `props_layer1/2/3` is a **sentinel**: it is
replaced by the rock of the geological layer the segment ends up in (e.g. an
open-hole completion where layer 2 and 3 are the formation itself). If you
define a material literally named `rock` in `materials`, the sentinel is
disabled and the name is used as-is.

## 3. The simulation settings — `simulation.json`

```json
{
  "parameters": {
    "case_name": "example-res", "fluid": "CONST",
    "r_max": 100, "nr_nodes": 50, "nz_extra": 10, "length_extra": 10
  },
  "mesh": { "cell_length": 50.0 },
  "time_stepping": { "unit": "days", "t_begin": 0, "t_end": 10000,
                     "dt_min": 1, "dt_first": 1, "dt_max": 100, "dt_factor": 1.2 },
  "output_times": { "unit": "days", "times": [1, 10, 100, 1000, 10000] },
  "injection_history": {
    "unit": "days",
    "entries": [
      { "time": 0, "rate": 8.8, "temp_in": 45.0, "pres_in": 40e5 }
    ]
  }
}
```

* `parameters` — written verbatim into `begin_parameters`; any GTW2 parameter
  from the manual (e.g. `init_temp_method`, `const_dens`, `use_cont_Nu`,
  `dir_name_tables`, …) can be added here and is passed through.
* `mesh.cell_length` [m] — target length of the cells along the well, used to
  compute `nz_cells` per segment.
* `injection_history.entries` — each entry needs `time`, `temp_in`, `pres_in`
  and exactly one of `rate` [kg/s] (negative = reverse flow),
  `fixed_rate` [kg/s], `fixed_heat` [W] or `fixed_temp_out` [°C].
  The first entry must be at `t_begin`.
* Valid time units: `sec`, `min`, `hours`, `days`, `years`.

## Project layout

```
gtw2pre/            the package (stdlib only, no dependencies)
  geology.py        reader/validator for geology.json
  well.py           reader/validator for well.json
  simulation.py     reader/validator for simulation.json
  builder.py        well x geology -> segment table
  writer.py         formats the .inp file
  cli.py            command line interface
examples/           worked example (geology + well + simulation -> example.inp)
tests/              unit tests for the segmentation logic (python -m pytest)
```

All input errors (gaps in the geology, unknown material names, a well deeper
than the geological column, …) are reported with a message pointing at the
offending file and key.
