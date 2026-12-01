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


# T1: exact source-extracted PHS residual and inner iteration with a fixed
# hydraulic stress state. Brent calls are replaced by an independent bisection
# oracle, so this isolates the stale-residual mechanism, not full CLM behavior.
import re
residual_src=source.split("subroutine ci_func_PHS(",1)[1].split("end subroutine ci_func_PHS",1)[0]
residual_src=residual_src[residual_src.index("    if (c3flag(p)) then"):residual_src.rindex("    end associate")]
residual_src=residual_src.replace("params_inst%","").replace("patch%itype(p)","1")
residual_src=residual_src.replace("call endrun(", "call bad(")
inner=phs[phs.index("       do                !inner loop finds ci"):phs.index("       !update unstressed stomatal conductance")]
inner,n=re.subn(r"call ci_func_PHS\(x,x1sun, x1sha,.*?waterfluxbulk_inst\)", "call eval(x1sun,x1sha,f1sun,f1sha)",inner,flags=re.S)
assert n==2,n
inner,n=re.subn(r"call brent_PHS\(xsun,.*?waterfluxbulk_inst\)", "call bracket_solve(x0sun,x1sun,x0sha,x1sha,xsun,xsha)",inner,flags=re.S)
assert n==1,n
patched_inner=inner.replace("          x0sun=x1sun\n          x1sun=x1sun+dxsun", "          f0sun=f1sun\n          x0sun=x1sun\n          x1sun=x1sun+dxsun").replace("          x0sha=x1sha\n          x1sha=x1sha+dxsha", "          f0sha=f1sha\n          x0sha=x1sha\n          x1sha=x1sha+dxsha")
assert patched_inner!=inner
driver="""
module fixture
  use iso_fortran_env, only: r8=>real64
  use, intrinsic :: ieee_arithmetic
  implicit none
  integer, parameter :: p=1,iv=1,c=1,sun=1,sha=2,stomatalcond_mtd_medlyn2011=1,stomatalcond_mtd_bb1987=2
  integer :: stomatalcond_mtd=1,invalid_brackets=0,ivt(1)=[1]
  logical :: c3flag(1)=.true.
  real(r8) :: forc_pbot(1)=101325._r8, cair=40._r8,oair=21000._r8,cp(1)=4.2_r8,kc(1)=40._r8,ko(1)=28000._r8
  real(r8) :: medlynslope(1)=4._r8,medlynintercept(1)=10000._r8,bbb(1)=10000._r8,mbb(1)=9._r8
  real(r8) :: theta_cj(1)=0.95_r8,theta_ip=0.98_r8,qe(1)=0.05_r8,max_cs=1.e-6_r8,nan=0._r8
  real(r8) :: ac(1,2,1),aj(1,2,1),ap(1,2,1),ag(1,2,1),vcmax_z(1,2,1),tpu_z(1,2,1),kp_z(1,2,1)
  real(r8) :: an_sun(1,1),an_sha(1,1),gs_mol_sun,gs_mol_sha,bsun,bsha,jesun,jesha,lmr_z_sun,lmr_z_sha
  real(r8) :: gb_mol,rh_can,par_z_sun,par_z_sha,lastf(2),lastci(2)
contains
  subroutine bad(msg)
    character(*),intent(in)::msg
    print *,msg
    stop 2
  end subroutine
  subroutine quadratic_roots(a,b,c,r1,r2,file,line)
    real(r8),intent(in)::a,b,c
    real(r8),intent(out)::r1,r2
    character(*),intent(in),optional::file
    integer,intent(in),optional::line
    real(r8)::q,disc
    disc=b*b-4*a*c
    if(disc<0) then
      r1=ieee_value(0._r8,ieee_quiet_nan)
      r2=r1
      return
    endif
    q=-0.5_r8*(b+sign(sqrt(disc),b))
    if(q==0._r8) then
      r1=-b/(2*a)
      r2=r1
    else
      r1=q/a
      r2=c/q
    endif
  end subroutine
  subroutine eval(cisun,cisha,fvalsun,fvalsha)
    real(r8),intent(in)::cisun,cisha
    real(r8),intent(out)::fvalsun,fvalsha
    real(r8)::ai,cs_sun,cs_sha,aquad,bquad,cquad,r1,r2,term
    lastci=[cisun,cisha]
RESIDUAL
    lastf=[fvalsun,fvalsha]
  end subroutine
  subroutine bracket_solve(a1,b1,a2,b2,xsun,xsha)
    real(r8),intent(in)::a1,b1,a2,b2
    real(r8),intent(out)::xsun,xsha
    real(r8)::a(2),b(2),mid(2),fa(2),fb(2),fm(2)
    integer::i,j
    a=[a1,a2];b=[b1,b2]
    call eval(a(1),a(2),fa(1),fa(2))
    call eval(b(1),b(2),fb(1),fb(2))
    if(any(fa*fb>0._r8)) then
      invalid_brackets=invalid_brackets+1
      ! Diagnostic: recover using a fresh physical bracket, not the upstream behavior.
      a=cp(1)+2._r8;b=cair
      call eval(a(1),a(2),fa(1),fa(2))
      call eval(b(1),b(2),fb(1),fb(2))
    endif
    do i=1,70
      mid=(a+b)*0.5_r8
      call eval(mid(1),mid(2),fm(1),fm(2))
      do j=1,2
        if(fa(j)*fm(j)<=0._r8) then
          b(j)=mid(j)
        else
          a(j)=mid(j);fa(j)=fm(j)
        endif
      enddo
    enddo
    xsun=(a(1)+b(1))*0.5_r8;xsha=(a(2)+b(2))*0.5_r8
    call eval(xsun,xsha,fm(1),fm(2))
  end subroutine
  subroutine run_inner(patched,agout,gsout,resout)
    logical,intent(in)::patched
    real(r8),intent(out)::agout(2),gsout(2),resout(2)
    real(r8)::x0sun,x1sun,x0sha,x1sha,f0sun,f1sun,f0sha,f1sha,dxsun,dxsha,minf,minxsun,minxsha,xsun,xsha,tolsun,tolsha,finalci(2)
    integer::iter2
    integer,parameter::itmax=3
    real(r8),parameter::eps1=1.e-4_r8
    x0sun=cair*0.7_r8;x0sha=x0sun;x1sun=0.99_r8*x0sun;x1sha=0.99_r8*x0sha
    tolsun=abs(x1sun)*0.01_r8;tolsha=abs(x1sha)*0.01_r8
    iter2=0
    call eval(x0sun,x0sha,f0sun,f0sha)
    call eval(x1sun,x1sha,f1sun,f1sha)
    if(patched) then
CANDIDATE
    else
BASELINE
    endif
    agout=ag(1,:,1);gsout=[gs_mol_sun,gs_mol_sha]
    ! Re-evaluate the final actual physical state independently of stale residual storage.
    finalci=lastci
    call eval(finalci(1),finalci(2),resout(1),resout(2))
  end subroutine
end module
program t1
  use fixture
  implicit none
  integer::i,j,k,l,m,n,valid,changed,improved,worsened,base_bad,fix_bad,base_brackets,fix_brackets
  real(r8)::base_ag(2),fix_ag(2),base_gs(2),fix_gs(2),base_r(2),fix_r(2),ref_ag(2),ref_gs(2),xsun,xsha
  real(r8)::ea,eb,ga,gb,max_ag,max_gs,sum_ag,sum_gs,flo(2),fhi(2)
  n=0;valid=0;changed=0;improved=0;worsened=0;base_bad=0;fix_bad=0;base_brackets=0;fix_brackets=0
  max_ag=0;max_gs=0;sum_ag=0;sum_gs=0
  do i=1,5
    vcmax_z=20._r8+15._r8*i
    tpu_z=vcmax_z*0.12_r8
    kp_z=10000._r8
    do j=1,5
      jesun=30._r8*j;jesha=jesun*0.45_r8
      par_z_sun=40._r8*j;par_z_sha=par_z_sun*0.45_r8
      do k=1,4
        bsun=0.2_r8*k+0.2_r8;bsha=bsun
        lmr_z_sun=vcmax_z(1,1,1)*0.015_r8;lmr_z_sha=lmr_z_sun
        do l=1,4
          rh_can=0.2_r8*l
          do m=1,3
            gb_mol=200000._r8*m
            n=n+1
            call eval(cp(1)+2._r8,cp(1)+2._r8,flo(1),flo(2))
            call eval(cair,cair,fhi(1),fhi(2))
            if(any(flo>=0._r8).or.any(fhi<=0._r8)) cycle
            call bracket_solve(cp(1)+2._r8,cair,cp(1)+2._r8,cair,xsun,xsha)
            ref_ag=ag(1,:,1);ref_gs=[gs_mol_sun,gs_mol_sha]
            if(any(ref_ag<=0._r8).or.any(ref_gs<=0._r8)) cycle
            if(an_sun(1,1)<=0._r8.or.an_sha(1,1)<=0._r8) cycle
            if(maxval(abs(lastf))>1.e-6_r8) cycle
            invalid_brackets=0
            call run_inner(.false.,base_ag,base_gs,base_r)
            base_brackets=base_brackets+invalid_brackets
            invalid_brackets=0
            call run_inner(.true.,fix_ag,fix_gs,fix_r)
            fix_brackets=fix_brackets+invalid_brackets
            if(.not.all(ieee_is_finite([base_ag,base_gs,base_r,fix_ag,fix_gs,fix_r]))) cycle
            valid=valid+1
            ea=maxval(abs(base_ag-ref_ag)/ref_ag);eb=maxval(abs(fix_ag-ref_ag)/ref_ag)
            ga=maxval(abs(base_gs-ref_gs)/ref_gs);gb=maxval(abs(fix_gs-ref_gs)/ref_gs)
            if(maxval(abs(base_r))>0.1_r8) base_bad=base_bad+1
            if(maxval(abs(fix_r))>0.1_r8) fix_bad=fix_bad+1
            if(maxval(abs(base_ag-fix_ag)/ref_ag)>0.01_r8.or.maxval(abs(base_gs-fix_gs)/ref_gs)>0.01_r8) changed=changed+1
            if(eb<ea-1.e-8_r8) improved=improved+1
            if(eb>ea+1.e-8_r8) worsened=worsened+1
            max_ag=max(max_ag,maxval(abs(base_ag-fix_ag)/ref_ag))
            max_gs=max(max_gs,maxval(abs(base_gs-fix_gs)/ref_gs))
            sum_ag=sum_ag+ea;sum_gs=sum_gs+eb
          enddo
        enddo
      enddo
    enddo
  enddo
  print '(A,I0)', 'parameter_grid=',n
  print '(A,I0)', 'valid_positive_assimilation_cases=',valid
  print '(A,I0)', 'changed_gt_1pct=',changed
  print '(A,I0)', 'baseline_residual_gt_0.1Pa=',base_bad
  print '(A,I0)', 'candidate_residual_gt_0.1Pa=',fix_bad
  print '(A,I0)', 'baseline_invalid_brackets=',base_brackets
  print '(A,I0)', 'candidate_invalid_brackets=',fix_brackets
  print '(A,I0)', 'assimilation_error_improved=',improved
  print '(A,I0)', 'assimilation_error_worsened=',worsened
  print '(A,F12.6)', 'max_relative_assimilation_delta=',max_ag
  print '(A,F12.6)', 'max_relative_conductance_delta=',max_gs
  print '(A,F12.6)', 'mean_baseline_assimilation_error=',sum_ag/max(valid,1)
  print '(A,F12.6)', 'mean_candidate_assimilation_error=',sum_gs/max(valid,1)
  if(valid==0) stop 3
end program
"""
driver=driver.replace("RESIDUAL",residual_src.replace("file=sourcefile, line=__LINE__", "file='fixture', line=0"))
driver=driver.replace("CANDIDATE",patched_inner).replace("BASELINE",inner)
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/"t1.f90"
    exe=Path(tmp)/"t1"
    path.write_text(driver)
    subprocess.run(["gfortran","-std=f2008","-ffree-line-length-none","-fcheck=all",str(path),"-o",str(exe)],check=True)
    subprocess.run([str(exe)],check=True)
print("T1 fixed-stress C3 parameter sweep; source-extracted residual and inner loop; independent quadratic and bisection helpers. Not native CTSM model or observed trigger prevalence.")
