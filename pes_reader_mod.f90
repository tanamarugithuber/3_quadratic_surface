module pes_reader_mod
    ! Reads the 3QS potential-energy surface written by main.f90 (data/3QS_ZZZ_NNN.dat) into
    ! 5-dimensional arrays for the immersion program (immersion.f90).
    ! 【日本語】
    ! 【目的】main.f90 (3QS) が書いた data/3QS_ZZZ_NNN.dat を読み, 5 次元配列に入れる.
    ! 【配列の添字の順】(iq, id, i1, i2, ia) = (Q2, d_neck, eps_f1, eps_f2, alpha_g).
    !         d_neck の格子は (Q2, eps_f1, eps_f2, alpha_g) ごとに違うので, d は 5 次元配列で持つ.
    !         id = 1 が首の一番太い形, id = n_d が一番細い形 (initialize_three_QS の順).
    ! 【書かれていない点】非物理的な形や入力範囲の外の点はファイルにない. その点は
    !         computed = .false., E = E_missing (大きな値) にするので, immersion では乾いた壁になる.
    ! 【複数のファイル】Q2 の範囲などを分けて別々のジョブで計算したときは, 全部のファイルを
    !         read_pes に続けて渡せば 1 つの格子にまとまる (同じ核, 同じ格子の大きさであること).
    use iso_fortran_env, only: real64
    implicit none
    private
    integer, parameter :: dp = real64

    real(dp), parameter, public :: E_missing = 1.0e3_dp   ! energy of points not in the file [MeV]

    type, public :: pes_grid
        integer :: Z = 0, N = 0
        integer :: ng(5) = 0                   ! (n_Q2, n_d, n_eps_f1, n_eps_f2, n_alpha_g)
        real(dp) :: E_ref = 0.0_dp             ! E_gs + E_zp [MeV]
        ! coordinates of the grid points (0 where no point has been read)
        real(dp), allocatable :: Q2(:)         ! Q2(iq) [b]
        real(dp), allocatable :: eps_f1(:)     ! eps_f1(i1)
        real(dp), allocatable :: eps_f2(:)     ! eps_f2(i2)
        real(dp), allocatable :: alpha_g(:)    ! alpha_g(ia)
        real(dp), allocatable :: d(:,:,:,:,:)  ! d(iq, id, i1, i2, ia) [fm]
        ! energies
        real(dp), allocatable :: E_pot(:,:,:,:,:)  ! E_pot [MeV]
        real(dp), allocatable :: E(:,:,:,:,:)      ! E_pot - E_gs - E_zp [MeV] (E_missing if not computed)
        logical, allocatable :: computed(:,:,:,:,:)
        integer :: n_read = 0                  ! number of points read
    contains
        procedure :: read_file => pes_read_file
        procedure :: lowest_point => pes_lowest_point
    end type pes_grid

contains

    subroutine pes_read_file(this, file_name)
        ! Adds the points of one .dat file to the grid (allocates the arrays on the first call).
        ! 【日本語】.dat ファイル 1 つを読み, 格子に点を足す (最初の呼び出しで配列を確保する).
        class(pes_grid), intent(inout) :: this
        character(*), intent(in) :: file_name
        character(512) :: line
        integer :: unit, ios, Z, N, ng(5), iq, id, i1, i2, ia, n_line
        real(dp) :: E_ref, Q2, d, ef1, ef2, ag, E_pot, E
        logical :: have_header

        open(newunit=unit, file=trim(file_name), status='old', action='read', iostat=ios)
        if (ios /= 0) error stop "pes_reader_mod: cannot open " // trim(file_name)

        have_header = .false.
        n_line = 0
        do
            read(unit, '(a)', iostat=ios) line
            if (ios /= 0) exit
            n_line = n_line + 1
            line = adjustl(line)
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle

            if (.not. have_header) then
                ! first data line: Z N n_Q2 n_d n_eps_f1 n_eps_f2 n_alpha_g E_ref
                read(line, *, iostat=ios) Z, N, ng, E_ref
                if (ios /= 0) error stop "pes_reader_mod: bad header line in " // trim(file_name)
                call set_header(this, Z, N, ng, E_ref, file_name)
                have_header = .true.
                cycle
            end if

            read(line, *, iostat=ios) iq, id, i1, i2, ia, Q2, d, ef1, ef2, ag, E_pot, E
            if (ios /= 0) then
                print '(a, i0, a)', " pes_reader_mod: skipped bad line ", n_line, " in " // trim(file_name)
                cycle
            end if
            if (any([iq, id, i1, i2, ia] < 1) .or. any([iq, id, i1, i2, ia] > this%ng)) then
                print '(a, i0, a)', " pes_reader_mod: index out of range on line ", n_line, " in " // trim(file_name)
                cycle
            end if
            if (.not. this%computed(iq, id, i1, i2, ia)) this%n_read = this%n_read + 1
            this%Q2(iq) = Q2
            this%eps_f1(i1) = ef1
            this%eps_f2(i2) = ef2
            this%alpha_g(ia) = ag
            this%d(iq, id, i1, i2, ia) = d
            this%E_pot(iq, id, i1, i2, ia) = E_pot
            this%E(iq, id, i1, i2, ia) = E
            this%computed(iq, id, i1, i2, ia) = .true.
        end do
        close(unit)
        if (.not. have_header) error stop "pes_reader_mod: no header line in " // trim(file_name)
    end subroutine pes_read_file

    subroutine set_header(this, Z, N, ng, E_ref, file_name)
        ! Allocates the arrays (first file) or checks that the file belongs to the same grid.
        class(pes_grid), intent(inout) :: this
        integer, intent(in) :: Z, N, ng(5)
        real(dp), intent(in) :: E_ref
        character(*), intent(in) :: file_name

        if (allocated(this%E)) then
            if (Z /= this%Z .or. N /= this%N .or. any(ng /= this%ng)) &
                error stop "pes_reader_mod: " // trim(file_name) // " is for another nucleus or grid"
            if (abs(E_ref - this%E_ref) > 1.0e-4_dp) &
                print '(a)', " pes_reader_mod: warning: E_gs + E_zp differs in " // trim(file_name)
            return
        end if
        this%Z = Z
        this%N = N
        this%ng = ng
        this%E_ref = E_ref
        allocate(this%Q2(ng(1)), this%eps_f1(ng(3)), this%eps_f2(ng(4)), this%alpha_g(ng(5)))
        allocate(this%d(ng(1), ng(2), ng(3), ng(4), ng(5)))
        allocate(this%E_pot, this%E, mold=this%d)
        allocate(this%computed(ng(1), ng(2), ng(3), ng(4), ng(5)))
        this%Q2 = 0.0_dp
        this%eps_f1 = 0.0_dp
        this%eps_f2 = 0.0_dp
        this%alpha_g = 0.0_dp
        this%d = 0.0_dp
        this%E_pot = E_missing
        this%E = E_missing
        this%computed = .false.
        this%n_read = 0
    end subroutine set_header

    function pes_lowest_point(this) result(idx)
        ! Grid indices (iq, id, i1, i2, ia) of the lowest computed point.
        ! 【日本語】計算された点のうちエネルギーが最も低い点の番号.
        class(pes_grid), intent(in) :: this
        integer :: idx(5)
        idx = minloc(this%E, mask=this%computed)
    end function pes_lowest_point

end module pes_reader_mod
