"""T0 source-extracted Fortran probe, not a CTSM model simulation."""
from pathlib import Path
import subprocess
import tempfile

source = Path("src/biogeophys/PhotosynthesisMod.F90").read_text()
phs = source.split("subroutine hybrid_PHS(", 1)[1].split("end subroutine hybrid_PHS", 1)[0]
start = phs.index("          if ( (f1sun - f0sun) == 0._r8)")
end = phs.index("          call ci_func_PHS(x,x1sun", start)
block = phs[start:end]
assert "x0sun=x1sun" in block and "x0sha=x1sha" in block
assert "f0sun=f1sun" not in block and "f0sha=f1sha" not in block

candidate = block.replace("          x0sun=x1sun", "          f0sun=f1sun\n          x0sun=x1sun", 1).replace(
    "          x0sha=x1sha", "          f0sha=f1sha\n          x0sha=x1sha", 1
)

template = """
program probe
  use iso_fortran_env, only: r8=>real64
  implicit none
  real(r8) :: x0sun,x1sun,x0sha,x1sha,f0sun,f1sun,f0sha,f1sha,dxsun,dxsha
  real(r8) :: rootsun,rootsha,expected
  integer :: i,j,violations
  violations=0
  do i=1,100
    rootsun=10._r8+0.1_r8*i
    rootsha=8._r8+0.1_r8*i
    x0sun=rootsun*1.4_r8
    x1sun=x0sun*0.99_r8
    x0sha=rootsha*1.25_r8
    x1sha=x0sha*0.99_r8
    f0sun=residual(x0sun,rootsun)
    f1sun=residual(x1sun,rootsun)
    f0sha=residual(x0sha,rootsha)
    f1sha=residual(x1sha,rootsha)
    do j=1,2
BLOCK
      if (abs(f0sun-residual(x0sun,rootsun))>1.e-10_r8) violations=violations+1
      if (abs(f0sha-residual(x0sha,rootsha))>1.e-10_r8) violations=violations+1
      f1sun=residual(x1sun,rootsun)
      f1sha=residual(x1sha,rootsha)
    enddo
  enddo
  print '(A,I0)', 'state_pair_violations=',violations
  if (violations/=0) stop 1
contains
  pure real(r8) function residual(x,root)
    real(r8), intent(in)::x,root
    residual=x*x-root*root
  end function
end program
"""
with tempfile.TemporaryDirectory() as tmp:
    for label, statements, expected_rc in [("baseline", block, 1), ("candidate", candidate, 0)]:
        path = Path(tmp) / f"{label}.f90"
        exe = Path(tmp) / label
        path.write_text(template.replace("BLOCK", statements))
        subprocess.run(["gfortran","-std=f2008","-Wall","-fcheck=all","-ffpe-trap=invalid,zero,overflow",str(path),"-o",str(exe)],check=True)
        result = subprocess.run([str(exe)],capture_output=True,text=True)
        print(label, result.stdout.strip(), result.stderr.strip(), flush=True)
        assert result.returncode == expected_rc, (label,result.returncode)
print("T0 RED/GREEN confirmed for synthetic state-pair invariant only; no native CTSM or production-frequency claim.")
