"""Source-extracted constitutive and ponded-drainage sensitivity probe.

No claim of a validated surface boundary scheme or site/global simulation.
The single-factor counterfactual preserves the stored interlayer conductivity.
The top-boundary alternative is exploratory, not a proposed fix.
"""
from pathlib import Path
import subprocess
import tempfile

root = Path(__file__).resolve().parent
soil = (root / "src/biogeophys/SoilWaterRetentionCurveClappHornberg1978Mod.F90").read_text()
surf = (root / "src/biogeophys/SurfaceWaterMod.F90").read_text()
mov = (root / "src/biogeophys/SoilWaterMovementMod.F90").read_text()
assert "hk=imped*hksat*s**(2._r8*bsw+3._r8)" in soil
assert "call IceImpedance(0.5_r8*(icefrac(c,j) + icefrac(c,j+1)), imped(j) )" in mov
assert "hk_l(c,j) = hk(j)" in mov
expr = next(x.strip() for x in soil.splitlines() if x.strip().startswith("hk=imped*hksat"))
start = surf.index("            ice_imped = 10._r8**(-params_inst%e_ice*icefrac(c))", surf.index("  subroutine QflxH2osfcDrain"))
end = surf.index("            if(h2osfcflag==0)", start)
block = surf[start:end].replace("params_inst%e_ice", "e_ice")
assert "hk1 = frac_h2osfc(c)*ice_imped*hk(c,1)" in block
single = block.replace("hk1 = frac_h2osfc(c)*ice_imped*hk(c,1)", "hk1 = frac_h2osfc(c)*hk(c,1)")
src = """module probe
use iso_fortran_env, only: r8=>real64
implicit none
contains
function conductivity(imped,hksat,s,bsw) result(hk)
real(r8),intent(in):: imped,hksat,s,bsw
real(r8)::hk
""" + expr + """
end function
subroutine drain(e_ice,ice,kh,psi,suction,frac,cap,pond,baseline,counterfactual)
real(r8),intent(in)::e_ice,ice,kh,psi,suction,frac,cap,pond
real(r8),intent(out)::baseline,counterfactual
integer,parameter::c=1
real(r8),parameter::m_to_mm=1000._r8,dtime=1800._r8
real(r8):: ice_imped,den,hk1,smp1
real(r8):: icefrac(1),z(1,1),hk(1,1),smp(1,1),sucsat(1,1),frac_h2osfc(1),qinmax(1),h2osfc(1),qflx_h2osfc_drain(1)
icefrac=ice
z=0.01_r8
hk=kh
smp=psi
sucsat=suction
frac_h2osfc=frac
qinmax=cap
h2osfc=pond
""" + block + """
baseline=qflx_h2osfc_drain(1)
""" + single + """
counterfactual=qflx_h2osfc_drain(1)
end subroutine
end module
program main
use probe
implicit none
integer::i,j,k,l,m,n,p,r,count,active,large,largeabs,control,nonphysical
real(r8):: e,ice1,ice2,s1,s2,ks,bsw,psi,suction,frac,cap,pond,kh,a,b,ratio,diff,maxdiff
real(r8),parameter::ices(6)=[0._r8,.05_r8,.1_r8,.2_r8,.3_r8,.5_r8]
real(r8),parameter::sats(5)=[.2_r8,.4_r8,.6_r8,.8_r8,1._r8]
real(r8),parameter::ksvals(3)=[.001_r8,.01_r8,.1_r8]
real(r8),parameter::es(3)=[2._r8,4._r8,6._r8]
count=0;active=0;large=0;largeabs=0;control=0;nonphysical=0;maxdiff=0
! Illustrative physically bounded liquid and ice fractions, not a frequency sample.
do i=1,6
do j=1,6
do k=1,5
do l=1,5
ice1=ices(i);ice2=ices(j);s1=sats(k);s2=sats(l)
if(s1+ice1>1._r8+1.e-12_r8.or.s2+ice2>1._r8+1.e-12_r8) cycle
do m=1,3
do n=1,3
do p=1,2
do r=1,2
ks=ksvals(m);e=es(n);bsw=4._r8
frac=.1_r8*p;pond=10._r8*r;suction=100._r8
psi=-suction*s1**(-bsw)
kh=conductivity(10._r8**(-e*(ice1+ice2)/2._r8),ks,(s1+s2)/2._r8,bsw)
! Third layer has same ice fraction as second; fsat=0.1.
cap=.9_r8*ks*min(10._r8**(-e*ice1),10._r8**(-e*ice2))
call drain(e,ice1,kh,psi,suction,frac,cap,pond,a,b)
count=count+1
if(a < 0._r8.or.b < 0._r8) nonphysical=nonphysical+1
if(ice1==0._r8) then
  control=control+1
  if(abs(a-b)>1.e-14_r8) error stop "zero top ice control differs"
endif
if(b>1.e-12_r8) then
  ratio=a/b
  diff=(b-a)*1800._r8
  if(a>b+1.e-12_r8) error stop "extra multiplier increased downward flux"
  if(ratio<.999_r8) active=active+1
  if(ratio<.5_r8) large=large+1
  if(diff>.1_r8) largeabs=largeabs+1
  maxdiff=max(maxdiff,diff)
endif
enddo
enddo
enddo
enddo
enddo
enddo
enddo
enddo
print '(a,i0)', "grid_cases=",count
print '(a,i0)', "zero_top_ice_controls=",control
print '(a,i0)', "nonzero_effect_cases=",active
print '(a,i0)', "reduction_gt_50pct_cases=",large
print '(a,i0)', "difference_gt_0.1mm_per_step_cases=",largeabs
print '(a,f12.6)', "max_difference_mm_per_step=",maxdiff
print '(a,i0)', "negative_flux_cases=",nonphysical
if(active==0.or.large==0) error stop "no counterfactual difference"
! One selected state: top/bottom ice=.2, liquid saturation=.8, e=6.
e=6._r8;ice1=.2_r8;s1=.8_r8;ks=.01_r8;bsw=4._r8;suction=100._r8;frac=.2_r8;pond=10._r8
kh=conductivity(10._r8**(-e*ice1),ks,s1,bsw)
cap=.9_r8*ks*10._r8**(-e*ice1)
psi=-suction*s1**(-bsw)
call drain(e,ice1,kh,psi,suction,frac,cap,pond,a,b)
print '(a,es16.8)', "example_current_mm_per_step=",a*1800._r8
print '(a,es16.8)', "example_single_factor_mm_per_step=",b*1800._r8
! Exploratory saturated surface/node average, with one local ice factor.
kh=conductivity(10._r8**(-e*ice1),ks,(1._r8+s1)/2._r8,bsw)
call drain(e,ice1,kh,psi,suction,frac,cap,pond,a,b)
print '(a,es16.8)', "example_top_boundary_alternative_mm_per_step=",b*1800._r8
end program
"""
with tempfile.TemporaryDirectory() as d:
    f = Path(d) / "probe.f90"
    f.write_text(src)
    subprocess.run(["gfortran","-O0","-fcheck=all","-ffpe-trap=invalid,zero,overflow","-ffree-line-length-none",str(f),"-o",str(Path(d)/"probe")],cwd=d,check=True)
    subprocess.run([str(Path(d)/"probe")],cwd=d,check=True)
