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
# Run a test from CTSM's own testlist_clm.xml, not a handwritten tower case.
# Original: SMS_Ld10_D_Mmpi-serial.CLM_USRDAT.I1PtClm60BgcRsGs
# testmods: clm/default--clm/NEON/HARV
# GC adapter: ubuntu-latest_gnu + OpenMPI instead of Derecho mpi-serial.
mkdir -p "$RUNNER_TEMP/baseline"
test_name="SMS_Ld10_D_Mopenmpi.CLM_USRDAT.I1PtClm60BgcRsGs.ubuntu-latest_gnu.clm-default--clm-NEON-HARV"
echo "Official CTSM HARV smoke test (GC machine adapter): $test_name"
rc=0
./cime/scripts/create_test "$test_name" --no-batch --wait --test-root "$RUNNER_TEMP/baseline" --output-root "$RUNNER_TEMP/baseline" --test-id HARVSMOKE || rc=$?
mkdir -p "$root/results"
find "$RUNNER_TEMP/baseline" -name TestStatus -type f -print -exec cat '{}' \; | tee "$root/results/TestStatus.txt"
find "$RUNNER_TEMP/baseline" -name TestStatus -type f -exec cp --parents '{}' "$root/results/" \;
test "$rc" -eq 0
grep -q '^PASS .* RUN' "$root/results/TestStatus.txt"
