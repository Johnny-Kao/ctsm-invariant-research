#!/usr/bin/env bash
# Run the upstream NEON TOOL single-point configuration twice, changing only
# the additional impedance multiplier. This is a sensitivity experiment,
# not a validated replacement for the surface-boundary conductivity.
set -euo pipefail
source /entrypoint.sh
cd /root/model
git config --global --add safe.directory /root/model
git rev-parse HEAD
git submodule status
gfortran --version
nf-config --all
mkdir -p /root/storage/{cases,inputdata,archive,research_results}
mkdir -p /root/storage/inputdata/lmwg
ln -sfn /root/storage/inputdata/lmwg /root/storage/inputdata-clmforc

python3 - <<'PY'
from pathlib import Path
p = Path("src/biogeophys/SurfaceWaterMod.F90")
s = p.read_text()
start = s.index("  subroutine QflxH2osfcDrain(")
end = s.index("  end subroutine QflxH2osfcDrain", start)
b = s[start:end]
assert b.count("    real(r8) :: smp1") == 1
b = b.replace("    real(r8) :: smp1", "    real(r8) :: research_base, research_single, research_hk\n    logical :: research_counterfactual\n    real(r8) :: smp1", 1)
assert b.count("      dtime = get_step_size_real()") == 1
b = b.replace("      dtime = get_step_size_real()", """      dtime = get_step_size_real()
      inquire(file='/root/storage/enable_single_ice', exist=research_counterfactual)
""", 1)
needle = "            if(h2osfcflag==0) then"
assert b.count(needle) == 1
b = b.replace(needle, """            research_base = qflx_h2osfc_drain(c)
            research_hk = frac_h2osfc(c)*hk(c,1)
            research_single = -research_hk*(smp(c,1)-smp1)/den + research_hk
            research_single = min(frac_h2osfc(c)*qinmax(c), research_single, h2osfc(c)/dtime)
            if (h2osfcflag /= 0 .and. h2osfc(c)>0._r8 .and. frac_h2osfc(c)>0._r8) then
               write(*,'(A,5ES24.15)') 'POND_PROBE ', icefrac(c), frac_h2osfc(c), &
                    h2osfc(c), research_base*dtime, research_single*dtime
            endif
            if (research_counterfactual .and. h2osfcflag /= 0) qflx_h2osfc_drain(c) = research_single
""" + needle, 1)
p.write_text(s[:start]+b+s[end:])
PY
git diff -- src/biogeophys/SurfaceWaterMod.F90
case=/root/storage/cases/pond_tool
cime/scripts/create_newcase --case "$case" --compset I1PtClm60SpRsGs --res CLM_USRDAT --machine docker --compiler gnu --mpilib mpich --pecount 1 --run-unsupported --user-mods-dir "$PWD/cime_config/usermods_dirs/clm/NEON/TOOL" "$PWD/cime_config/testdefs/testmods_dirs/clm/nofireemis"
cd "$case"
./xmlchange MPILIB=mpich,RUN_STARTDATE=2020-01-01,STOP_OPTION=nmonths,STOP_N=9,RESUBMIT=0,CONTINUE_RUN=FALSE,DOUT_S=FALSE
cat >> user_nl_clm <<'EOF'
hist_fincl1 += 'QINFL','QRUNOFF','TOTSOILLIQ','TOTSOILICE','FH2OSFC','H2OSNO'
EOF
./case.setup
./preview_namelists
./check_input_data --download
./case.build
run_dir=$(./xmlquery RUNDIR --value)
for mode in baseline single_ice_counterfactual; do
  echo "NATIVE_RUN_BEGIN $mode"
  if [[ "$mode" == baseline ]]; then
    rm -f /root/storage/enable_single_ice
  else
    touch /root/storage/enable_single_ice
  fi
  ./xmlchange CONTINUE_RUN=FALSE
  ./case.submit
  mkdir -p "/root/storage/research_results/$mode"
  find "$run_dir" -maxdepth 1 -type f \( -name '*.h*.nc' -o -name '*.log*' -o -name 'lnd_in' \) -exec cp -p {} "/root/storage/research_results/$mode/" \;
  echo "NATIVE_RUN_END $mode"
  # Preserve each run's diagnostics separately, avoid mixing the old and new logs.
  find "$run_dir" -maxdepth 1 -type f \( -name '*.h*.nc' -o -name '*.log*' \) -delete
done
rm -f /root/storage/enable_single_ice
