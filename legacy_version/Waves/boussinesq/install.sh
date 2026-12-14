#!/bin/bash
# Install what WAVE needs to solve the Boussinesq equations (computation['equations'] = 'SGN'):
#   * PETSc, MPI, and their Fortran compiler, in a separate conda environment
#   * a copy of Clawpack. The original one, $CLAW, is not modified: it must not be
#     compiled with two different compilers.
# Usage: bash install.sh
# To uninstall, delete the directory $WAVE_BOUSS_DIR (by default ~/.wave_boussinesq).
set -e
DIR=${WAVE_BOUSS_DIR:-$HOME/.wave_boussinesq}
: "${CLAW:?The environment variable CLAW is not set}"
command -v conda > /dev/null || { echo "conda is required: https://conda-forge.org/download/"; exit 1; }
[ -e "$DIR" ] && { echo "$DIR already exists. Delete it to install again."; exit 1; }
mkdir -p "$DIR"
echo "Copying Clawpack..."
(cd "$CLAW" && tar --exclude=.git --exclude='*.o' --exclude='*.mod' --exclude='_output*' --exclude='_plots*' -cf - .) | (mkdir "$DIR/clawpack" && cd "$DIR/clawpack" && tar xf -)
echo "Installing PETSc and MPI..."
conda create -y -q -p "$DIR/petsc" -c conda-forge --override-channels "petsc=3.24.*=real*" openmpi fortran-compiler c-compiler make
echo "Done. Set 'equations':'SGN' in Waves_preprocess.ipynb."
