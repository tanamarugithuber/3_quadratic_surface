! N_bas convergence scan including FRDM2012 zero-point energy.
! Usage: ./n_bas_scan.exe magic [frdm2012_table.dat]
!        ./n_bas_scan.exe random [frdm2012_table.dat]
program n_bas_scan
    use iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use nucleus_mod, only: nucleus_property
    use shape_mod, only: epsilon_shape, epsilon_shape_from
    use frldm_mod, only: frldm_variables
    use micro_constant_mod, only: microscopic_variables
    use shell_bcs_mod, only: shell_bcs_result, shell_bcs_calculation
    use zero_point_mod, only: zero_eps2, zero_gamma, stiffness_fit
    implicit none
    integer, parameter :: dp=real64, n_scan=7, n_gh=44, n_random=50
    integer, parameter :: n_bas_values(n_scan)=[8,10,12,14,16,18,20]
    integer, parameter :: magic_z(9)=[2,8,20,20,28,28,50,50,82]
    integer, parameter :: magic_n(9)=[2,8,20,28,28,50,50,82,126]
    type :: table_row
        integer :: z,n
        real(dp) :: eps2,eps3,eps4,eps6,m_exp,m_th_fl
    end type
    type(table_row), allocatable :: rows(:)
    integer, allocatable :: chosen(:)
    character(len=256) :: mode, table_file, line
    integer :: u,ios,i,j,k,nrows,nchosen,idx,tmp,seed_size,out
    integer, allocatable :: seed(:)
    real(dp) :: r

    if (command_argument_count()<1) then
        print '(a)', 'Usage: ./n_bas_scan.exe magic|random [frdm2012_table.dat]'
        stop 1
    end if
    call get_command_argument(1,mode)
    if (trim(mode)/='magic'.and.trim(mode)/='random') error stop 'First argument must be magic or random.'
    table_file='frdm2012_table.dat'
    if (command_argument_count()>=2) call get_command_argument(2,table_file)

    open(newunit=u,file=trim(table_file),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open FRDM2012 table.'
    nrows=0
    do
        read(u,'(a)',iostat=ios) line
        if (ios<0) exit
        if (ios/=0) error stop 'Error reading FRDM2012 table.'
        if (len_trim(line)==0) cycle
        if (line(1:1)=='#') cycle
        read(line,*,iostat=ios) i,j,k
        if (ios==0) nrows=nrows+1
    end do
    if (nrows==0) error stop 'No nuclei in FRDM2012 table.'
    allocate(rows(nrows))
    rewind(u)
    j=0
    do
        read(u,'(a)',iostat=ios) line
        if (ios<0) exit
        if (ios/=0) error stop 'Error reading FRDM2012 table.'
        if (len_trim(line)==0) cycle
        if (line(1:1)=='#') cycle
        block
            integer :: z,n,a
            real(dp) :: b2,b3,b4,b6,esp,emic,ebind,mth,sigma,emicfl
            real(dp) :: e2,e3,e4,e6,mexp,mfl
            read(line,*,iostat=ios) z,n,a,e2,e3,e4,e6, &
                b2,b3,b4,b6,esp,emic,ebind,mth,mexp,sigma,emicfl,mfl
            if (ios/=0) error stop 'Expected 19 columns in FRDM2012 table.'
            j=j+1
            rows(j)=table_row(z,n,e2,e3,e4,e6,mexp,mfl)
        end block
    end do
    close(u)

    if (trim(mode)=='magic') then
        allocate(chosen(size(magic_z)))
        nchosen=0
        do i=1,size(magic_z)
            idx=lookup(magic_z(i),magic_n(i))
            if (idx==0) then
                print '(a,i0,a,i0,a)', 'Skipping Z=',magic_z(i),', N=',magic_n(i),' (not in table)'
            else
                nchosen=nchosen+1
                chosen(nchosen)=idx
            end if
        end do
    else
        if (nrows<n_random) error stop 'Fewer than 50 table entries.'
        allocate(chosen(nrows))
        chosen=[(i,i=1,nrows)]
        call random_seed(size=seed_size)
        allocate(seed(seed_size))
        call system_clock(count=k)
        seed=k+37*[(i,i=1,seed_size)]
        call random_seed(put=seed)
        ! Partial Fisher-Yates shuffle: sample 50 distinct table rows.
        do i=1,n_random
            call random_number(r)
            j=i+int(r*real(nrows-i+1,dp))
            tmp=chosen(i)
            chosen(i)=chosen(j)
            chosen(j)=tmp
        end do
        nchosen=n_random
    end if

    open(newunit=out,file='n_bas_scan_all.dat',status='replace',action='write',iostat=ios)
    if (ios/=0) error stop 'Cannot open n_bas_scan_all.dat.'
    write(out,'(a)') '# Z N N_bas N_state eps2 eps3 eps4 eps6 E_mac E_shell E_pair E_micro E_zp M_th M_th_FL M_exp'
    print '(a,a,a,i0)', 'Mode: ',trim(mode),'; number of nuclei: ',nchosen
    do i=1,nchosen
        print '(a,i0,a,i0,a,i0)', 'Processing ',i,'/',nchosen,': Z=',rows(chosen(i))%z
        call scan_one(rows(chosen(i)),out)
    end do
    close(out)
    print '(a)', 'All scans completed: n_bas_scan_all.dat'

contains
    integer function lookup(z,n) result(index)
        integer,intent(in) :: z,n
        integer :: t
        index=0
        do t=1,nrows
            if (rows(t)%z==z.and.rows(t)%n==n) then
                index=t
                return
            end if
        end do
    end function

    subroutine scan_one(entry,out)
        type(table_row),intent(in) :: entry
        integer,intent(in) :: out
        type(nucleus_property) :: nuc
        type(microscopic_variables) :: mv
        type(shell_bcs_result) :: res
        type(frldm_variables) :: frldm
        integer :: b,nbas,nstates
        real(dp) :: emac,eshell,epair,emicro,ezp,e0eps,e0gam,mth

        nuc%Z=entry%z
        nuc%N=entry%n
        nuc%semi1=nuc%R0*real(entry%z+entry%n,dp)**(1.0_dp/3.0_dp)
        nuc%epsilon2=entry%eps2
        nuc%gamma_deg=0.0_dp
        nuc%epsilon3=entry%eps3
        nuc%epsilon4=entry%eps4
        nuc%epsilon6=entry%eps6
        call nuc%calculate_fundamental_properties()
        frldm%verbose=.false.
        block
            type(epsilon_shape) :: shape
            shape=epsilon_shape_from(nuc%R_a,entry%eps2,0.0_dp, &
                                     entry%eps3,entry%eps4,entry%eps6)
            call frldm%calculate_frldm_energy(nuc,shape,emac)
        end block

        do b=1,n_scan
            nbas=n_bas_values(b)
            call shell_bcs_calculation(nuc,mv,res,n_gh,'LN',basis_shells=nbas)
            eshell=res%e_shell
            epair=res%e_pair
            emicro=res%e_micro
            nstates=size(res%neutron%e)/2
            call compute_zpe(nuc,entry,nbas,emac+eshell+epair,ezp,e0eps,e0gam)
            mth=emac+eshell+epair+ezp
            write(out,'(4(i8,1x),12(es20.11,1x))') entry%z,entry%n,nbas,nstates, &
                entry%eps2,entry%eps3,entry%eps4,entry%eps6, &
                emac,eshell,epair,emicro,ezp,mth,entry%m_th_fl,entry%m_exp
            print '(a,i0,a,i0,a,i0,a,f12.5,a,f12.5)', '  Z=',entry%z,' N=',entry%n, &
                ' Nbas=',nbas,' E_zp=',ezp,' M_th=',mth
            flush(out)
        end do
    end subroutine

    subroutine compute_zpe(nuc,entry,nbas,e_gs,e_zp,e_eps,e_gamma)
        type(nucleus_property),intent(in) :: nuc
        type(table_row),intent(in) :: entry
        integer,intent(in) :: nbas
        real(dp),intent(in) :: e_gs
        real(dp),intent(out) :: e_zp,e_eps,e_gamma
        real(dp),parameter :: h_eps=0.05_dp,h_gamma_deg=5.0_dp,pi=acos(-1.0_dp)
        real(dp) :: e7(7),h_rad
        integer :: t
        type(zero_eps2) :: zp_eps
        type(zero_gamma) :: zp_gam
        e7(4)=e_gs
        do t=-3,3
            if (t/=0) e7(t+4)=energy_at(nuc,entry%eps2+t*h_eps,0.0_dp, &
                                        entry%eps3,entry%eps4,entry%eps6,nbas)
        end do
        if (stiffness_fit(e7,h_eps)>0.0_dp) then
            call zp_eps%cal_energy(nuc,entry%eps2,h_eps,e7,e_eps)
        else
            e_eps=0.0_dp
            print '(a)', '  Warning: C_eps2 <= 0; E0_eps2 set to zero.'
        end if
        if (entry%eps2<0.17_dp) then
            e_gamma=e_eps
        else
            e7(4)=e_gs
            do t=-3,3
                if (t/=0) e7(t+4)=energy_at(nuc,entry%eps2,t*h_gamma_deg, &
                                            entry%eps3,entry%eps4,entry%eps6,nbas)
            end do
            h_rad=h_gamma_deg*pi/180.0_dp
            if (stiffness_fit(e7,h_rad)>0.0_dp) then
                call zp_gam%cal_energy(nuc,entry%eps2,h_rad,e7,e_gamma)
            else
                e_gamma=e_eps
                print '(a)', '  Warning: C_gamma <= 0; E0_gamma set to E0_eps2.'
            end if
        end if
        e_zp=e_eps+e_gamma
    end subroutine

    real(dp) function energy_at(base,e2,gamma,e3,e4,e6,nbas) result(energy)
        type(nucleus_property),intent(in) :: base
        real(dp),intent(in) :: e2,gamma,e3,e4,e6
        integer,intent(in) :: nbas
        type(nucleus_property) :: nuc
        type(epsilon_shape) :: shape
        type(frldm_variables) :: frldm
        type(microscopic_variables) :: mv
        type(shell_bcs_result) :: res
        real(dp) :: emac
        nuc=base
        nuc%epsilon2=e2
        nuc%gamma_deg=gamma
        nuc%epsilon3=e3
        nuc%epsilon4=e4
        nuc%epsilon6=e6
        shape=epsilon_shape_from(nuc%R_a,e2,gamma*acos(-1.0_dp)/180.0_dp,e3,e4,e6)
        frldm%verbose=.false.
        call frldm%calculate_frldm_energy(nuc,shape,emac)
        call shell_bcs_calculation(nuc,mv,res,n_gh,'LN',basis_shells=nbas)
        energy=emac+res%e_shell+res%e_pair
    end function
end program n_bas_scan
