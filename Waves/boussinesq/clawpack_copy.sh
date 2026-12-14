#!/bin/bash
# Private copy of Clawpack for the Serre-Green-Naghdi equations (computation['equations'] = 'SGN').
# GeoClaw compiles its library files where they are. The Boussinesq solver compiles some of
# them with a different amr_module, so that the Saint-Venant and Boussinesq solvers (and AVAC)
# must not share the same object files. The copy is made once per version of Clawpack.
# Usage: bash clawpack_copy.sh <CLAW> <WAVE_BOUSS_DIR>   (prints the path of the copy)
# To remove it, delete the directory <WAVE_BOUSS_DIR>/clawpack-<version>.
set -e
CLAW_SRC=$1
DIR=${2:-$HOME/.wave_boussinesq}
version=$(sed -n 's/^\(MAJOR\|MINOR\|MICRO\) *= *\([0-9]*\).*/\2/p' "$CLAW_SRC/setup.py" | paste -sd.)
COPY="$DIR/clawpack-$version"
if [ ! -d "$COPY" ]; then
    mkdir -p "$COPY"
    (cd "$CLAW_SRC" && tar --exclude=.git --exclude='*.o' --exclude='*.mod' --exclude='_output*' \
         --exclude='_plots*' --exclude=build -cf - .) | (cd "$COPY" && tar xf -)
fi
echo "$COPY"
