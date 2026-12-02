#!/usr/bin/env bash
set -euo pipefail
root="$GITHUB_WORKSPACE"
export CIME_MACHINE=ubuntu-latest
# CESM initialization uses large temporary arrays; do not inherit the runner stack limit.
ulimit -s unlimited
ulimit -s
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GFORTRAN_ERROR_BACKTRACE=1
# Hosted runners have a virtual MANA NIC on which UCX ud_verbs cannot initialize.
# A single-node, single-rank case needs no RDMA transport.
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,tcp
export OMPI_MCA_btl_tcp_if_include=lo
# Use installed OSC implementations; do not force a component absent from Open MPI 5.
unset OMPI_MCA_osc

command -v gdb
export NETCDF_PATH="$CONDA_PREFIX" NETCDF_C_PATH="$CONDA_PREFIX" NETCDF_FORTRAN_PATH="$CONDA_PREFIX" MPI_PATH="$CONDA_PREFIX" PNETCDF_PATH="$CONDA_PREFIX" CMAKE_PREFIX_PATH="$CONDA_PREFIX"
export ESMFMKFILE="$(find "$CONDA_PREFIX" -name esmf.mk -print -quit)"
test -f "$ESMFMKFILE"
# Local, ephemeral case-history commits made by CIME require an identity.
git config --global user.name "CTSM Research Runner"
git config --global user.email "ctsm-research@users.noreply.github.com"
# Use the MPI compiler and NetCDF from the same environment.
mpif90 --version
mpif90 --showme
ompi_info --version
ompi_info --param osc all
ompi_info --param pml all
ompi_info --param btl all
nf-config --all
cat > "$RUNNER_TEMP/mpi_preflight.f90" <<'F90'
program preflight
  use mpi
  implicit none
  integer :: ierr, comm, rank, size, target, source, outgoing, incoming, req(2), statuses(MPI_STATUS_SIZE,2)
  call MPI_Init(ierr)
  call MPI_Comm_dup(MPI_COMM_WORLD,comm,ierr)
  call MPI_Comm_rank(comm,rank,ierr)
  call MPI_Comm_size(comm,size,ierr)
  target=mod(rank+1,size)
  source=mod(rank+size-1,size)
  outgoing=rank+123; incoming=-1
  call MPI_Irecv(incoming,1,MPI_INTEGER,source,42,comm,req(1),ierr)
  call MPI_Isend(outgoing,1,MPI_INTEGER,target,42,comm,req(2),ierr)
  call MPI_Waitall(2,req,statuses,ierr)
  if(incoming /= source+123) call MPI_Abort(comm,1,ierr)
  if(rank==0) print *, "MPI transport preflight passed, ranks=",size
  call MPI_Comm_free(comm,ierr)
  call MPI_Finalize(ierr)
end program
F90
mpif90 "$RUNNER_TEMP/mpi_preflight.f90" -o "$RUNNER_TEMP/mpi_preflight"
mpiexec -n 1 "$RUNNER_TEMP/mpi_preflight"
mpiexec -n 2 "$RUNNER_TEMP/mpi_preflight"

test -e "$CONDA_PREFIX/lib/liblapack.so"
test -e "$CONDA_PREFIX/lib/libblas.so"
python -c 'import numpy, pandas, xarray, netCDF4, scipy, requests, cftime; print("Python dependencies OK")'
# Verify every LAPACK symbol that failed in the previous final link.
cat > "$RUNNER_TEMP/lapack_preflight.f90" <<'F90'
program preflight
  implicit none
  double precision :: a(1,1), b(1,1), work(16), dl(1), d(1), du(1)
  integer :: piv(1), info
  a=2d0; b=4d0
  call dgesv(1,1,a,1,piv,b,1,info)
  if(info /= 0 .or. abs(b(1,1)-2d0)>1d-12) stop 1
  a=2d0; b=4d0
  call dgels('N',1,1,1,a,1,b,1,work,16,info)
  if(info /= 0 .or. abs(b(1,1)-2d0)>1d-12) stop 2
  d=2d0; b=4d0; dl=0d0; du=0d0
  call dgtsv(1,1,dl,d,du,b,1,info)
  if(info /= 0 .or. abs(b(1,1)-2d0)>1d-12) stop 3
  a=2d0; b=4d0
  call dgbsv(1,0,0,1,a,1,piv,b,1,info)
  if(info /= 0 .or. abs(b(1,1)-2d0)>1d-12) stop 4
  print *, "LAPACK preflight passed: dgesv dgels dgtsv dgbsv"
end program
F90
mpif90 "$RUNNER_TEMP/lapack_preflight.f90" -L"$CONDA_PREFIX/lib" -Wl,-rpath,"$CONDA_PREFIX/lib" -llapack -lblas -o "$RUNNER_TEMP/lapack_preflight"
"$RUNNER_TEMP/lapack_preflight"

echo "$ESMFMKFILE"
mkdir -p "$HOME/cesm/inputdata" "$root/results"
# Keep diagnostics even when CIME fails before writing comparison results.
collect_logs() {
  rc=$?
  set +e
  for variant in baseline candidate; do
    if [[ -d "$RUNNER_TEMP/$variant" ]]; then
      mkdir -p "$root/results/diagnostics/$variant"
      find "$RUNNER_TEMP/$variant" -type f \( -name '*.bldlog*' -o -name '*.log.*' -o -name CaseStatus -o -name lnd_in -o -name Macros.cmake -o -name CMakeCache.txt \) -exec cp --parents '{}' "$root/results/diagnostics/$variant/" \;
    fi
  done
  exit "$rc"
}
trap collect_logs EXIT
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
# Use the CIME SLIBS mechanism, as in the upstream container machine macro.
# This puts LAPACK/BLAS after the model libraries on the executable link line.
cat >> ccs_config/machines/ubuntu-latest/ubuntu-latest.cmake <<'CMAKE'
string(APPEND SLIBS " -L$ENV{CONDA_PREFIX}/lib -Wl,-rpath,$ENV{CONDA_PREFIX}/lib -llapack -lblas")
string(APPEND FFLAGS " -g -fbacktrace")
string(APPEND CFLAGS " -g")
string(APPEND CXXFLAGS " -g")
CMAKE
# Use the official Ubuntu machine's OpenMPI configuration for both variants.
sed -i 's/MPILIB=mpi-serial/MPILIB=openmpi/g' cime_config/usermods_dirs/clm/NEON/defaults/shell_commands
sourcefile=src/biogeophys/SnowHydrologyMod.F90
cp "$sourcefile" "$RUNNER_TEMP/SnowHydrologyMod.original"
# Validate the candidate patch before spending time on either model build.
cp "$sourcefile" "$RUNNER_TEMP/SnowHydrologyMod.patchcheck"
python "$root/research/native_snow/patch.py" "$RUNNER_TEMP/SnowHydrologyMod.patchcheck"
diff -u "$RUNNER_TEMP/SnowHydrologyMod.original" "$RUNNER_TEMP/SnowHydrologyMod.patchcheck" || test "$?" -eq 1
for variant in baseline candidate; do
  cp "$RUNNER_TEMP/SnowHydrologyMod.original" "$sourcefile"
  if [[ "$variant" == candidate ]]; then
    python "$root/research/native_snow/patch.py" "$sourcefile"
  fi
  out="$RUNNER_TEMP/$variant"
  mkdir -p "$out"
  ./tools/site_and_regional/run_tower --neon-sites NIWO --neon-version v4 --prism --run-type transient --no-batch --setup-only --output-root "$out" --xmlchange RUN_STARTDATE=2018-01-01,STOP_OPTION=ndays,STOP_N=363,RESUBMIT=0,NTASKS=1,MPILIB=openmpi
  casepath="$(find "$out" -name case.build -path '*NIWO.transient*' -printf '%h\n' | head -1)"
  test -n "$casepath"
  cd "$casepath"
  # NIWO lacks a staged compatible restart in this setup. Use a common cold start
  # for the 2018 sensitivity screen; do not present it as an equilibrated simulation.
  python "$root/research/native_snow/history.py" user_nl_clm
  ./xmlchange STOP_OPTION=ndays,STOP_N=363,RESUBMIT=0,DOUT_S=FALSE,NTASKS=1,MPILIB=openmpi,RUN_TYPE=startup,CONTINUE_RUN=FALSE,CLM_FORCE_COLDSTART=on,GET_REFCASE=FALSE,RUN_STARTDATE=2018-01-01
  # Remove any tower wrapper-supplied initial file, so the explicit cold-start
  # setting is not overridden by a user namelist entry.
  sed -i -E '/^[[:space:]]*finidat(_interp_source|_interp_dest)?[[:space:]]*=/Id' user_nl_clm
  ./case.setup --reset
  ./preview_namelists
  python - <<'PY'
import re
from pathlib import Path
s=Path("CaseDocs/lnd_in").read_text()
for key in ("finidat", "finidat_interp_source"):
    m=re.search(r"(?im)^\s*"+key+r"\s*=\s*['\"]([^'\"]*)['\"]",s)
    if m and m.group(1).strip():
        raise SystemExit(f"Cold-start preflight failed: {key}={m.group(1)}")
print("Cold-start namelist preflight passed")
PY
  ./check_input_data --download
  param="$(sed -n "s/^[[:space:]]*paramfile[[:space:]]*=[[:space:]]*'\([^']*\)'.*/\1/p" CaseDocs/lnd_in | head -1)"
  python - "$param" <<'PY'
import sys, netCDF4
with netCDF4.Dataset(sys.argv[1]) as p:
    for name in ("eta0_vionnet", "ceta"):
        print(name, p[name][:])
PY
  # The prior baseline reached 2018-12-31 before DATM hit its limit.
  # Stop on 2018-12-30 00:00; retain the original observed forcing and its limit.
  ./xmlquery RUN_STARTDATE,STOP_OPTION,STOP_N,DATM_YR_START,DATM_YR_END,DATM_YR_ALIGN
  ./case.build
  run_dir="$(./xmlquery RUNDIR --value)"
  exe="$(./xmlquery EXEROOT --value)/cesm.exe"
  mkdir -p "$root/results/$variant"
  test -x "$exe"
  ldd "$exe" | tee "$root/results/$variant/linked-libraries.txt"
  if grep -q 'not found' "$root/results/$variant/linked-libraries.txt"; then exit 1; fi
  submit_rc=0
  ./case.submit --no-batch || submit_rc=$?
  if [[ "$submit_rc" != 0 ]] || ! grep -q 'case.run success' CaseStatus; then
    echo "Native $variant failed: case.submit=$submit_rc"
    tail -60 CaseStatus
    for logfile in "$run_dir"/*.log.*; do
      if [[ -f "$logfile" && "$logfile" != *.gz ]]; then echo "=== $logfile"; tail -30 "$logfile"; fi
    done
    # Reproduce the crash using the same built executable, without a rebuild.
    # This run is diagnostic only; never count its outputs as science evidence.
    (cd "$run_dir" && timeout 300 mpiexec -n 1 gdb -batch -ex 'set pagination off' -ex run -ex 'thread apply all bt' --args "$exe") > "$root/results/$variant/gdb.log" 2>&1 || true
    tail -100 "$root/results/$variant/gdb.log"
    exit 1
  fi
  find "$run_dir" -maxdepth 1 -type f -name '*.clm2.h0*.nc' -exec cp '{}' "$root/results/$variant/" \;
  compgen -G "$root/results/$variant/*.nc" >/dev/null || { echo "Missing native history files"; exit 1; }
  cp CaseStatus CaseDocs/lnd_in "$root/results/$variant/"
  cd "$RUNNER_TEMP/ctsm"
done
python "$root/research/native_snow/compare.py" "$root/results" | tee "$root/results/comparison.txt"
