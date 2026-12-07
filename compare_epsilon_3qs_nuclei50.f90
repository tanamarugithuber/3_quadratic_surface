! Fixed-geometry epsilon versus 3QS regression test for 208Pb.
! Both geometries represent the same volume-preserving spheroid.
program compare_epsilon_3qs_nuclei50
  use iso_fortran_env, only: dp => real64
  use nucleus_mod, only: nucleus_property
  use shape_mod, only: epsilon_shape, three_QS_shape, epsilon_shape_from, three_QS_shape_from
  use frldm_mod, only: frldm_variables
  use micro_constant_mod, only: microscopic_variables
  use shell_bcs_mod, only: shell_bcs_result, shell_bcs_calculation, shell_bcs_calculation_3QS
  implicit none
  integer, parameter :: npoints=50, maxrows=12000
  integer :: zs(maxrows), ns(maxrows), nvalid, iz, in, ia, pick, m, t, nseed, seed_value
  integer :: order(maxrows)
  integer, allocatable :: seed(:)
  real(dp) :: epsvals(maxrows), x, e3, e4, e6
  character(len=512) :: line
  character(len=32) :: seedarg
  type(nucleus_property) :: nuc
  type(epsilon_shape) :: eps_shape
  type(three_QS_shape) :: qs_shape
  type(frldm_variables) :: mac_e,mac_q
  type(microscopic_variables) :: mv_e,mv_q
  type(shell_bcs_result) :: mic_e,mic_q
  real(dp) :: eps,a,c,k,vol_target,vol_e,vol_q,area_e,area_q
  real(dp) :: z,xe(3),xq(3),max_rho_error,rr
  real(dp) :: q2,eps_f
  integer :: i,j,u,ngh,ios,itab
  character(len=32) :: arg
  character(len=32) :: pairing
  real(dp) :: avec(3),kvec(3),lvec(3),joints(2)

  ngh=44
  pairing='LN'
  if (command_argument_count()>=1) then
    call get_command_argument(1,arg)
    read(arg,*,iostat=ios) ngh
    if(ios/=0 .or. ngh<1) error stop 'First argument must be a positive integer n_gh.'
  endif
  if (command_argument_count()>=2) call get_command_argument(2,pairing)
  if (trim(pairing)/='LN' .and. trim(pairing)/='BCS') error stop 'Pairing must be LN or BCS.'

  seed_value=20261204
  if (command_argument_count()>=3) then
    call get_command_argument(3,seedarg)
    read(seedarg,*,iostat=ios) seed_value
    if (ios/=0) error stop 'Third argument must be integer seed.'
  endif
  call random_seed(size=nseed)
  allocate(seed(nseed))
  seed=seed_value
  call random_seed(put=seed)
  open(newunit=itab,file='frdm2012_table.dat',status='old',action='read',iostat=ios)
  if(ios/=0) error stop 'Cannot open frdm2012_table.dat.'
  nvalid=0
  do
    read(itab,'(a)',iostat=ios) line
    if(ios/=0) exit
    if(len_trim(line)==0 .or. line(1:1)=='#') cycle
    read(line,*,iostat=ios) iz,in,ia,x,e3,e4,e6
    if(ios/=0) cycle
    ! Select only rows whose tabulated eps3, eps4, eps6 are all zero.
    ! gamma is not tabulated here; this comparison fixes gamma=0.
    if(iz<8 .or. iz>82 .or. in<8 .or. ia>208) cycle
    if(abs(x)>0.30_dp) cycle
    if(e3/=0.0_dp .or. e4/=0.0_dp .or. e6/=0.0_dp) cycle
    nvalid=nvalid+1
    if(nvalid>maxrows) error stop 'Increase maxrows.'
    zs(nvalid)=iz
    ns(nvalid)=in
    epsvals(nvalid)=x
    order(nvalid)=nvalid
  enddo
  close(itab)
  if(nvalid<npoints) error stop 'Fewer than 50 eligible nuclei.'
  ! Partial Fisher-Yates shuffle: uniformly sample 50 distinct table rows.
  do i=1,npoints
    call random_number(x)
    pick=i+int(x*real(nvalid-i+1,dp))
    t=order(i)
    order(i)=order(pick)
    order(pick)=t
  enddo
  open(newunit=u,file='compare_epsilon_3qs_nuclei50.dat',status='replace',action='write')
  write(u,'(a,i0)') '# random_seed=',seed_value
  write(u,'(a,i0)') '# eligible_nuclei=',nvalid
  write(u,'(a)') '# selection: tabulated eps3=eps4=eps6=0; gamma set to 0'
  write(u,'(a)') '# Z N A epsilon2 a c eps_f Q2_geom volume_eps volume_3qs area_eps area_3qs max_rho_error'// &
    ' B1_eps B1_3qs delta_B1 B3_eps B3_3qs delta_B3 Emac_eps Emac_3qs delta_Emac'// &
    ' Eshell_eps Eshell_3qs delta_Eshell Epair_eps Epair_3qs delta_Epair Etotal_eps Etotal_3qs delta_Etotal'
  do i=1,npoints
    m=order(i)
    nuc%Z=zs(m)
    nuc%N=ns(m)
    nuc%semi1=nuc%R0*real(nuc%Z+nuc%N,dp)**(1.0_dp/3.0_dp)
    call nuc%calculate_fundamental_properties()
    vol_target=4.0_dp*acos(-1.0_dp)*nuc%R_a**3/3.0_dp
    eps=epsvals(m)
    nuc%epsilon2=eps
    nuc%gamma_deg=0.0_dp
    nuc%epsilon3=0.0_dp
    nuc%epsilon4=0.0_dp
    nuc%epsilon6=0.0_dp
    eps_shape=epsilon_shape_from(nuc%R_a,eps,0.0_dp,0.0_dp,0.0_dp,0.0_dp)
    ! For epsilon_shape, stretched coordinates are used twice: a=C/f_perp, c=C/f_z.
    a=eps_shape%C/eps_shape%f(1)
    c=eps_shape%C/eps_shape%f(3)
    if (abs(eps_shape%f(1)-eps_shape%f(2))>1.0e-12_dp) error stop 'Non-axial epsilon shape.'
    k=(a/c)**2
    avec=a
    kvec=k
    lvec=0.0_dp
    ! Arbitrary junctions strictly inside the ellipsoid. All three polynomials coincide.
    joints=[-0.5_dp*c,0.5_dp*c]
    qs_shape=three_QS_shape_from(avec,kvec,lvec,joints)
    ! Inverse of k=((3-2 eps_f)/(3+eps_f))**2 (positive branch).
    rr=sqrt(k)
    eps_f=3.0_dp*(1.0_dp-rr)/(2.0_dp+rr)
    q2=(2.0_dp/5.0_dp)*real(nuc%Z+nuc%N,dp)*(c*c-a*a)
    vol_e=eps_shape%volume()
    vol_q=qs_shape%volume()
    area_e=eps_shape%relative_area()
    area_q=qs_shape%relative_area()
    max_rho_error=0.0_dp
    do j=1,199
      z=c*(-1.0_dp+real(j,dp)/100.0_dp)
      rr=sqrt(max(0.0_dp,a*a*(1.0_dp-(z/c)**2)))
      max_rho_error=max(max_rho_error,abs(sqrt(qs_shape%rho2(z))-rr))
    enddo
    if(abs(vol_e-vol_target)/vol_target>1.0e-7_dp .or. &
       abs(vol_q-vol_target)/vol_target>1.0e-7_dp) error stop 'Volume mismatch.'
    call mac_e%calculate_frldm_energy(nuc,eps_shape,mac_e%E_frldm)
    call mac_q%calculate_frldm_energy(nuc,qs_shape,mac_q%E_frldm)
    call shell_bcs_calculation(nuc,mv_e,mic_e,n_gh=ngh,pairing=trim(pairing))
    call shell_bcs_calculation_3QS(nuc,mv_q,mic_q,avec,kvec,lvec,joints,n_gh=ngh,pairing=trim(pairing))
    write(u,'(3(i6,1x),*(es23.14,1x))') nuc%Z,nuc%N,nuc%Z+nuc%N,eps,a,c,eps_f,q2,vol_e,vol_q,area_e,area_q,max_rho_error, &
      mac_e%B_1,mac_q%B_1,mac_q%B_1-mac_e%B_1, &
      mac_e%B_3,mac_q%B_3,mac_q%B_3-mac_e%B_3, &
      mac_e%E_frldm,mac_q%E_frldm,mac_q%E_frldm-mac_e%E_frldm, &
      mic_e%e_shell,mic_q%e_shell,mic_q%e_shell-mic_e%e_shell, &
      mic_e%e_pair,mic_q%e_pair,mic_q%e_pair-mic_e%e_pair, &
      mac_e%E_frldm+mic_e%e_micro,mac_q%E_frldm+mic_q%e_micro, &
      mac_q%E_frldm+mic_q%e_micro-mac_e%E_frldm-mic_e%e_micro
    flush(u)
    write(*,'(a,f6.2,a,es12.3,a,es12.3,a,es12.3)') &
      'eps2=',eps,' dEmac=',mac_q%E_frldm-mac_e%E_frldm, &
      ' dEshell=',mic_q%e_shell-mic_e%e_shell,' dEpair=',mic_q%e_pair-mic_e%e_pair
  enddo
  close(u)
  print '(a)','Saved compare_epsilon_3qs_nuclei50.dat'
end program compare_epsilon_3qs_nuclei50
