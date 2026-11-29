! test_3QS_bruteforce.f90
! Checks three_QS_calculation_mod against brute-force Simpson integration of rho^2(z):
! volume, z_cm, Q2, continuity of rho^2 and d(rho^2)/dz at z1, z2, alpha_g, and rho^2 >= 0.
! Build: gfortran -ffree-line-length-none constant_mod.f90 nucleus_mod.f90 three_QS_calculation_mod.f90 test_3QS_bruteforce.f90 -o test_3QS.exe
program drv
  use iso_fortran_env, only: dp=>real64
  use constant_mod, only: pi
  use nucleus_mod
  use three_QS_calculation_mod
  implicit none
  type(nucleus_property) :: nuc
  nuc%Z=92; nuc%N=144; nuc%semi1 = 1.16_dp*236.0_dp**(1.0_dp/3.0_dp)
  call nuc%calculate_fundamental_properties()
  ! arguments: Q2 [fm^2, 240Pu-normalized], d = neck diameter [fm], alpha_g, eps_f1, eps_f2
  call run(5000.0_dp, 8.0_dp, 0.0_dp, 0.2_dp, 0.2_dp)     ! symmetric
  call run(5856.8_dp, 8.696_dp, 0.1_dp, 0.2_dp, 0.3_dp)   ! asymmetric
  call run(7000.0_dp, 6.0_dp, 0.15_dp, 0.1_dp, 0.35_dp)   ! asymmetric, thinner neck
  call run(4000.0_dp, 2.5_dp, 0.1_dp, 0.2_dp, 0.3_dp)     ! unreachable target: error_code /= 0 expected
contains
  real(dp) function rho2(s,z)
    type(three_QS_calculation), intent(in) :: s; real(dp), intent(in) :: z
    integer :: i
    if (z < s%z_i(1)) then; i=1; else if (z > s%z_i(2)) then; i=2; else; i=3; end if
    rho2 = s%a_i(i)**2 - s%k_i(i)*(z-s%l_i(i))**2
  end function
  real(dp) function r2i(s,i,z)
    type(three_QS_calculation), intent(in) :: s; integer, intent(in)::i; real(dp), intent(in) :: z
    r2i = s%a_i(i)**2 - s%k_i(i)*(z-s%l_i(i))**2
  end function
  subroutine run(Q2,d,ag,e1,e2)
    real(dp), intent(in) :: Q2,d,ag,e1,e2
    type(three_QS_calculation) :: s
    real(dp) :: zl,zr,h,z,w,V,Z1,Q,r2,c1,c2,M1,M2,eps
    integer :: n,j,nneg,ierr
    print '(/,a,5f8.3)', '=== Q2,d,ag,ef1,ef2 =', Q2,d,ag,e1,e2
    ierr=0
    call s%calculate_three_QS_parameters(Q2,d,ag,e1,e2,nuc,ierr)
    print *, 'error_code =', ierr
    print *, 'sigma1t, sigma(1:3) =', s%sigma_1t, s%sigma_i
    print *, 'a =', s%a_i; print *, 'l =', s%l_i; print *, 'k =', s%k_i; print *,'z1,z2 =', s%z_i
    c1=sqrt(s%c_i_2(1)); c2=sqrt(s%c_i_2(2))
    zl = s%l_i(1)-c1; zr = s%l_i(2)+c2
    n=200000; h=(zr-zl)/n; V=0; Z1=0; Q=0; nneg=0
    do j=0,n
      z=zl+j*h; w=merge(1.0_dp,merge(4.0_dp,2.0_dp,mod(j,2)==1),j==0.or.j==n)
      r2=rho2(s,z); if (r2 < -1e-9_dp) nneg=nneg+1
      V=V+w*r2; Z1=Z1+w*z*r2; Q=Q+w*(2*z*z*r2-0.5_dp*r2*r2)
    end do
    V=V*h/3*pi; Z1=Z1*h/3*pi/V; Q=Q*h/3*pi*3*nuc%Z/(4*pi*nuc%R_a**3)*(94.0_dp/nuc%Z)*(240.0_dp/nuc%A)**(2.0_dp/3.0_dp)
    if (nneg>0) print *, '!! rho^2 < 0 at', nneg, ' grid points: UNPHYSICAL shape'
    print *, 'brute V/Vtarget =', V/nuc%volume, '  module V/Vt =', s%volume/nuc%volume
    print *, 'brute z_cm =', Z1
    print *, 'brute Q2 =', Q, '  module Q2 =', s%Q2_cal, ' target', Q2
    print *, 'module d(a3)=', s%d_neck_cal, ' target', d
    eps=1e-7_dp
    do j=1,2
      print *, 'z',j,' jump rho2 =', r2i(s,j,s%z_i(j))-r2i(s,3,s%z_i(j)), &
        ' jump drho2/dz =', -2*s%k_i(j)*(s%z_i(j)-s%l_i(j)) + 2*s%k_i(3)*(s%z_i(j)-s%l_i(3))
    end do
    M1=s%a_i(1)**2*c1; M2=s%a_i(2)**2*c2
    print *, 'alpha_g recomputed =', (M1-M2)/(M1+M2), '  '
    print *, 'z1 in surf1 range?', s%z_i(1) > zl, ' z1<l3<z2?', s%z_i(1)<s%l_i(3) .and. s%l_i(3)<s%z_i(2)
  end subroutine
end program
