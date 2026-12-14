# WAVE
WAVE computes the impulse waves created by a snow avalanche entering a lake. The avalanche is computed with [AVAC](https://github.com/cancey/avac). WAVE then solves the Saint-Venant equations for the water, using [Clawpack/GeoClaw](https://www.clawpack.org).

![How the avalanche enters the lake](doc/figures/coupling_en.png)

## Requirements
* Clawpack 5.15 or later (official version), see https://www.clawpack.org/installing.html. For Clawpack 5.14, use the previous version of WAVE in [legacy_version](legacy_version)
* a Fortran compiler (gfortran) and make
* Jupyter and the Python packages used by AVAC (`check_packages()` in `module_avac` lists the missing ones)
* the GDAL command-line tools, LaTeX (figure labels), and ffmpeg (animations)

## Getting started
The repository includes AVAC 4.6 and an example: a small lake in the French Alps, and the 300-year avalanche. Run three notebooks:
1. `AVAC/AVAC.ipynb` computes the avalanche. WAVE does not need the last cells (animations), which take more than 10 minutes. The results need 10 GB of disk space.
2. `Waves_preprocess.ipynb` sets the parameters and prepares the data.
3. `Waves/Waves_postprocess.ipynb` runs WAVE and plots the results.

The notebook `Waves/Waves_check.ipynb` compares the results of AVAC and WAVE.

The figure captions are in English or in French, depending on the key `Language` of the dictionary `output` in `Waves_preprocess.ipynb` (and in `AVAC.ipynb` for AVAC).

To study your own site, place your data in the folder `Topo`, and adapt the parameters of both notebooks:
* a raster file that includes the lake bed (`topo1m.tif` in the example)
* a shapefile with the starting areas of the avalanche (`ZA.shp`)
* a shapefile with a polygon around the lake (`lake.shp`) that will be used as a mask to identify the lake boundaries (the polygon does not need to follow the lake contour closely: this step is done automatically).
* a shapefile with the gauges (`gauges.shp`) if needed.

Check the folder architecture or change the files if you need to change the architecture.

## How the avalanche enters the lake
The parameter `mode` offers two options:
* `shore` (default): the mass and momentum of the avalanche are added to the lake along its shoreline
* `bc`: the avalanche enters through the boundaries of the computational domain, and flows to the lake as water

## Saint-Venant or Boussinesq equations
By default, WAVE solves the Saint-Venant equations. The parameter `equations = 'SGN'` selects the Serre-Green-Naghdi equations (also referred to as the Boussinesq model), which include the dispersion of short waves. Be aware that:
* the run is longer (about 2 minutes instead of 30 seconds in the example; 27 minutes with PETSc in the previous version)
* wave breaking is not modelled, so that steep waves may be overestimated
* PETSc and MPI are no longer needed: since Clawpack 5.15, GeoClaw has its own linear solver (GMRES, see https://www.clawpack.org/bouss2d.html). The first time, the `Makefile` copies Clawpack into `~/.wave_boussinesq` and compiles WAVE with this copy; your installation of Clawpack is not modified.

How Clawpack solves the SGN equations is explained in a recent paper by Marsha Berger and Randall LeVeque (Berger, M.J. and R.J. LeVeque, Implicit adaptive mesh refinement for dispersive tsunami propagation. *SIAM Journal on Scientific Computing*, 2024. **46**: p. B554--B578.)

## Documentation
* [doc/wave_en.pdf](doc/wave_en.pdf): parameters, equations, Python functions, and limitations

## Caveat
The model has not been compared with measured waves. The height of the first wave near the impact depends on the mode.

WAVE is still under development.

## History of changes
Update 14 December 2026
* compatibility with Clawpack 5.15 and AVAC 4.6
* Boussinesq equations without PETSc or MPI (linear solver of GeoClaw)
* the previous version (Clawpack 5.14) is kept in `legacy_version`

Update 4 December 2026
* avalanche added to the lake along its shoreline
* discharge of the avalanche conserved at the boundaries (mode `bc`)
* corrected overflow, energies, friction coefficients, and lake mask
* optional Boussinesq equations
* compatibility with AVAC 4.5
* notebooks and messages in English, figure captions in English or French

Update May 2026
* energy of the waves and of the avalanche, overflow, and weirs

## See also
* [AVAC](https://github.com/cancey/avac), the avalanche-dynamics model
* [AVAC4QGIS](https://github.com/cgotelli/AVAC-QGIS), a QGIS plugin based on AVAC and WAVE, developed by Clemente Gotelli

## Acknowledgements
* Vincent Bain, [Toraval](https://www.toraval.fr), Héry-sur-Ugine, France, for the data of the example. The elevation data come from the lidar survey of the French mapping agency ([IGN](https://www.ign.fr)).
* Axel Giboulot, EPFL, for the changes to the WAVE codes ([TriftGeoClaw](https://github.com/giboul/TriftGeoClaw)) and the refinement of the coupling between the two computational codes (mass and/or momentum transfers).
* Clemente Gotelli, EPFL, for the changes to the AVAC code, the QGIS interface, the standalone application and the implementation of the 'shoreline' option (which makes it possible to describe the avalanche entering the lake across the identified shoreline).
* Gruner/Stucky for their feedback on the code and a list of bugs.
* AI assistance: Claude (opus 5.5) for code corrections, translation, and documentation.
