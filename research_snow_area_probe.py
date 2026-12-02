from pathlib import Path
import re, subprocess, tempfile
src=Path("src/biogeophys/SnowHydrologyMod.F90").read_text()
def extract(kind,name):
    return re.search(r"(?ims)^  "+kind+r" "+name+r"\b.*?^  end "+kind+r" "+name+r"\b",src).group()
thick=extract("subroutine","PostPercolation_AdjustLayerThicknesses")
thick=re.sub(r"(?m)^.*SHR_ASSERT_FL.*\n","",thick)
comp=extract("function","OverburdenCompactionVionnet2012")
# Exercise the source-extracted original routine, and a candidate applying the
# physical snow-covered area convention. Parameters are published Crocus
# constants, not verified CTSM parameter-file values.
fixed=thick.replace("h2osoi_liq, dz)","h2osoi_liq, dz, frac)").replace("    ! !LOCAL VARIABLES:","    real(r8), intent(in) :: frac(:)\n    ! !LOCAL VARIABLES:").replace("h2osoi_liq(c,j)/denh2o + h2osoi_ice(c,j)/denice","(h2osoi_liq(c,j)/denh2o + h2osoi_ice(c,j)/denice)/frac(c)").replace("PostPercolation_AdjustLayerThicknesses","fixed_thickness")
assert fixed!=thick
module="""module probe
implicit none
integer, parameter :: r8=kind(1d0), nlevsno=1
real(r8), parameter :: denice=917d0, denh2o=1000d0
type bounds_type
integer :: begc=1,endc=1
end type
type parameters
real(r8):: ceta=250d0,eta0_vionnet=7.62237d6
end type
type(parameters)::params_inst
contains
"""+thick+"\n"+fixed+"\n"+comp+"\nend module\n"
driver="""program run
use probe
implicit none
type(bounds_type):: b
real(r8):: frac(1),ice(1,0:0),liq(1,0:0),dz0(1,0:0),dz1(1,0:0),d,need,oldrate,newrate,ratio
real(r8):: fa,bi,td,wx,burden,liquid,dold,dnew,mass,dt,rr
integer::i,j,k,l,m,step,n,red,green,controls,cbad,thred,thgreen,thcontrols
real(r8):: maxratio,maxdelta,maxdepth,depthdelta
integer:: filter(1)=[1],snl(1)=[-1]
real(r8),parameter:: fs(5)=[0.1d0,0.25d0,0.5d0,0.75d0,1d0]
real(r8),parameter:: dens(4)=[100d0,200d0,300d0,400d0], depths(3)=[0.05d0,0.15d0,0.3d0]
real(r8),parameter:: wet(3)=[0d0,0.02d0,0.05d0]
real(r8),parameter:: over(3)=[0d0,20d0,100d0]
red=0;green=0;controls=0;cbad=0;thred=0;thgreen=0;thcontrols=0
maxratio=0;maxdelta=0;maxdepth=0;n=0
do i=1,5
 fa=fs(i);frac=fa
 do j=1,4
  do k=1,3
   do l=1,3
    d=depths(k);bi=dens(j);td=2d0
    ice=fa*bi*d;liq=fa*wet(l)*denh2o*d
    need=(ice(1,0)/denice+liq(1,0)/denh2o)/fa
    ! Conditional capacity stress test: initially one-half of required thickness.
    dz0=0.5d0*need;dz1=dz0
    call PostPercolation_AdjustLayerThicknesses(b,1,filter,snl,ice,liq,dz0)
    call fixed_thickness(b,1,filter,snl,ice,liq,dz1,frac)
    if(dz0(1,0)<need-1d-12)thred=thred+1
    if(dz1(1,0)<need-1d-12)thgreen=thgreen+1
    if(i==5.and.abs(dz0(1,0)-dz1(1,0))<1d-12)thcontrols=thcontrols+1
    do m=1,3
      mass=bi*d;liquid=wet(l)*denh2o*d;wx=mass+liquid;burden=over(m)
      oldrate=OverburdenCompactionVionnet2012(fa*liquid,d,fa*burden,fa*wx,td,bi)
      newrate=OverburdenCompactionVionnet2012(liquid,d,burden,wx,td,bi)
      ratio=abs(newrate/oldrate)
      maxratio=max(maxratio,ratio)
      n=n+1
      if(abs(oldrate-newrate)>1d-12)red=red+1
      if(i==5)then
       controls=controls+1
       if(abs(oldrate-newrate)>1d-12)cbad=cbad+1
      endif
      ! 24 hours with fixed mass, coverage, temperature, and overburden.
      ! Apply source compaction thickness update and physical volume bound.
      dold=d;dnew=d;dt=1800d0
      do step=1,48
       rr=OverburdenCompactionVionnet2012(fa*liquid,dold,fa*burden,fa*wx,td,mass/dold)
       dold=max(dold*(1d0+rr*dt),mass/denice+liquid/denh2o)
       rr=OverburdenCompactionVionnet2012(liquid,dnew,burden,wx,td,mass/dnew)
       dnew=max(dnew*(1d0+rr*dt),mass/denice+liquid/denh2o)
      enddo
      depthdelta=abs(dold-dnew)/d
      maxdelta=max(maxdelta,depthdelta)
      maxdepth=max(maxdepth,abs(dold-dnew))
      if(j==2.and.k==2.and.l==2.and.m==2) print '(A,F5.2,A,F8.3,A,F9.4,A,F9.4)', &
      'example coverage=',fa,' rate_ratio=',ratio,' old_depth_m=',dold,' corrected_depth_m=',dnew
    enddo
   enddo
  enddo
 enddo
enddo
print *, 'thickness_baseline_violations=',thred,' candidate_violations=',thgreen,' full_cover_controls=',thcontrols
print *, 'compaction_cases=',n,' rate_differences=',red,' full_cover_controls=',controls,' control_failures=',cbad
print *, 'max_rate_ratio=',maxratio,' max_24h_depth_delta_fraction=',maxdelta,' max_24h_depth_delta_m=',maxdepth
if(thred/=144.or.thgreen/=0.or.thcontrols/=36.or.cbad/=0.or.red/=432)stop 1
end program
"""
with tempfile.TemporaryDirectory() as t:
    p=Path(t)/"probe.f90"
    p.write_text(module+driver)
    subprocess.run(["gfortran","-std=f2008","-O0","-fcheck=all","-ffpe-trap=invalid,zero,overflow","-ffree-line-length-none",str(p),"-o",str(Path(t)/"probe")],check=True,cwd=t)
    subprocess.run([str(Path(t)/"probe")],check=True,cwd=t)
