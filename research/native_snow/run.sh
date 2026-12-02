#!/usr/bin/env bash
set -euo pipefail
root="$GITHUB_WORKSPACE"
export CIME_MACHINE=ubuntu-latest
export NETCDF_PATH="$CONDA_PREFIX" NETCDF_C_PATH="$CONDA_PREFIX" NETCDF_FORTRAN_PATH="$CONDA_PREFIX" MPI_PATH="$CONDA_PREFIX" PNETCDF_PATH="$CONDA_PREFIX" CMAKE_PREFIX_PATH="$CONDA_PREFIX"
export ESMFMKFILE="$(find "$CONDA_PREFIX" -name esmf.mk -print -quit)"
test -f "$ESMFMKFILE"
gfortran --version
nf-config --all
echo "$ESMFMKFILE"
mkdir -p "$HOME/cesm/inputdata" "$root/results"
git clone --no-checkout --filter=blob:none https://github.com/ESCOMP/CTSM.git "$RUNNER_TEMP/ctsm"
cd "$RUNNER_TEMP/ctsm"
git checkout 72209e4a87f606ad0fc7f150760b60ffadff9126
./bin/git-fleximod update
# Fleximod has already checked out the declared component dependencies.
# CISM-wrapper contains unrelated nested gitlinks without submodule mappings.
git submodule status
for required in cime/scripts/create_newcase ccs_config/machines/config_machines.xml share components/cmeps components/cdeps libraries/parallelio src/fates; do
  test -e "$required" || { echo "Missing required dependency: $required"; exit 1; }
done
# Use the official Ubuntu machine's OpenMPI configuration for both variants.
sed -i 's/MPILIB=mpi-serial/MPILIB=openmpi/g' cime_config/usermods_dirs/clm/NEON/defaults/shell_commands
sourcefile=src/biogeophys/SnowHydrologyMod.F90
cp "$sourcefile" "$RUNNER_TEMP/SnowHydrologyMod.original"
for variant in baseline candidate; do
  cp "$RUNNER_TEMP/SnowHydrologyMod.original" "$sourcefile"
  if [[ "$variant" == candidate ]]; then
    python "$root/research/native_snow/patch.py" "$sourcefile"
  fi
  out="$RUNNER_TEMP/$variant"
  mkdir -p "$out"
  ./tools/site_and_regional/run_tower --neon-sites NIWO --neon-version v4 --prism --run-type transient --no-batch --setup-only --output-root "$out" --xmlchange RUN_STARTDATE=2018-01-01,STOP_OPTION=nmonths,STOP_N=12,RESUBMIT=0,NTASKS=1,MPILIB=openmpi
  casepath="$(find "$out" -name case.build -path '*NIWO.transient*' -printf '%h\n' | head -1)"
  test -n "$casepath"
  cd "$casepath"
  # Retain official site initial condition and forcing, configure daily diagnostic output.
  python "$root/research/native_snow/history.py" user_nl_clm
  ./xmlchange STOP_OPTION=nmonths,STOP_N=12,RESUBMIT=0,DOUT_S=FALSE,NTASKS=1,MPILIB=openmpi
  ./case.setup --reset
  ./preview_namelists
  ./check_input_data --download
  param="$(sed -n "s/^[[:space:]]*paramfile[[:space:]]*=[[:space:]]*'\([^']*\)'.*/\1/p" CaseDocs/lnd_in | head -1)"
  python - "$param" <<'PY'
import sys, netCDF4
with netCDF4.Dataset(sys.argv[1]) as p:
    for name in ("eta0_vionnet", "ceta"):
        print(name, p[name][:])
PY
  ./case.build
  ./case.submit --no-batch
  run_dir="$(./xmlquery RUNDIR --value)"
  mkdir -p "$root/results/$variant"
  cp "$run_dir"/*.clm2.h0.*.nc "$root/results/$variant/"
  cp CaseStatus CaseDocs/lnd_in "$root/results/$variant/"
  cd "$RUNNER_TEMP/ctsm"
done
python "$root/research/native_snow/compare.py" "$root/results" | tee "$root/results/comparison.txt"
