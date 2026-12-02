module pes_reader_mod
    ! Reads the 3QS potential-energy surface written by main.f90 (data/3QS_ZZZ_NNN.dat, or .bin
    ! with pes_format = 'binary') into 5-dimensional arrays for the immersion program (immersion.f90).
    ! 【日本語】
    ! 【目的】main.f90 (3QS) が書いた PES ファイル (テキストの .dat かバイナリの .bin) を読み,
    !         5 次元配列に入れる. 形式はファイルの先頭で自動判定する.
    ! 【配列の添字の順】(iq, id, i1, i2, ia) = (Q2, d_neck, eps_f1, eps_f2, alpha_g).
    !         d_neck の格子は (Q2, eps_f1, eps_f2, alpha_g) ごとに違うので, d は 5 次元配列で持つ.
    !         id = 1 が首の一番太い形, id = n_d が一番細い形 (initialize_three_QS の順).
    ! 【書かれていない点】非物理的な形や入力範囲の外の点はファイルにない. その点は
    !         computed = .false., E = E_missing (大きな値) にするので, immersion では乾いた壁になる.
    ! 【複数のファイル】Q2 の範囲などを分けて別々のジョブで計算したときは, 全部のファイルを
    !         read_file に続けて渡せば 1 つの格子にまとまる. 核, 格子 (大きさと値), n_gh, pairing が
    !         違うファイルは混ぜられない (止まる).
    ! 【途中で止まったファイル】最後の終了行がないファイルは警告を出し, complete = .false. にする.
    use iso_fortran_env, only: real64
    implicit none
    private
    integer, parameter :: dp = real64

    real(dp), parameter, public :: E_missing = 1.0e3_dp   ! energy of points not in the file [MeV]
    character(8), parameter :: magic = "3QSPES01"          ! first 8 bytes of a binary file

    type, public :: pes_grid
        integer :: Z = 0, N = 0
        integer :: ng(5) = 0                   ! (n_Q2, n_d, n_eps_f1, n_eps_f2, n_alpha_g)
        integer :: n_gh = 0
        character(8) :: pairing = ''
        real(dp) :: E_ref = 0.0_dp             ! E_gs + E_zp [MeV]
        ! grid values (from the header)
        real(dp), allocatable :: Q2(:)         ! Q2(iq) [b]
        real(dp), allocatable :: eps_f1(:)     ! eps_f1(i1)
        real(dp), allocatable :: eps_f2(:)     ! eps_f2(i2)
        real(dp), allocatable :: alpha_g(:)    ! alpha_g(ia)
        real(dp), allocatable :: d(:,:,:,:,:)  ! d(iq, id, i1, i2, ia) [fm] (0 where not computed)
        ! input ranges of each file: ranges(:, k) = Q2_min, Q2_max, d_neck_min, d_neck_max,
        ! eps_f1_min, eps_f1_max, eps_f2_min, eps_f2_max, alpha_g_min, alpha_g_max
        real(dp), allocatable :: ranges(:,:)
        ! energies
        real(dp), allocatable :: E_pot(:,:,:,:,:)  ! E_pot [MeV]
        real(dp), allocatable :: E(:,:,:,:,:)      ! E_pot - E_gs - E_zp [MeV] (E_missing if not computed)
        logical, allocatable :: computed(:,:,:,:,:)
        integer :: n_read = 0                  ! number of points read
        integer :: n_files = 0
        logical :: complete = .true.           ! .false. if a file has no end marker
    contains
        procedure :: read_file => pes_read_file
        procedure :: lowest_point => pes_lowest_point
    end type pes_grid

contains

    subroutine pes_read_file(this, file_name)
        ! Adds the points of one PES file (text or binary) to the grid.
        ! 【日本語】PES ファイル 1 つを読み, 格子に点を足す (最初のファイルで配列を確保する).
        class(pes_grid), intent(inout) :: this
        character(*), intent(in) :: file_name
        character(8) :: head
        integer :: unit, ios

        open(newunit=unit, file=trim(file_name), status='old', action='read', access='stream', &
            form='unformatted', iostat=ios)
        if (ios /= 0) error stop "pes_reader_mod: cannot open " // trim(file_name)
        head = ''
        read(unit, iostat=ios) head
        close(unit)
        if (head == magic) then
            call read_binary(this, file_name)
        else
            call read_text(this, file_name)
        end if
        this%n_files = this%n_files + 1
    end subroutine pes_read_file

    subroutine read_text(this, file_name)
        class(pes_grid), intent(inout) :: this
        character(*), intent(in) :: file_name
        character(512) :: line
        character(8) :: pairing
        integer :: unit, ios, Z, N, ng(5), n_gh, iq, id, i1, i2, ia, n_line
        real(dp) :: E_ref, Q2, d, ef1, ef2, ag, E_pot, E, ranges(10)
        real(dp), allocatable :: gQ2(:), gf1(:), gf2(:), gag(:)
        logical :: done

        open(newunit=unit, file=trim(file_name), status='old', action='read', iostat=ios)
        if (ios /= 0) error stop "pes_reader_mod: cannot open " // trim(file_name)

        ! header: Z N n_Q2 n_d n_eps_f1 n_eps_f2 n_alpha_g n_gh pairing E_ref, then the grid values
        ! and the ranges (list-directed, may span several lines)
        call skip_comments(unit, ios)
        if (ios == 0) read(unit, *, iostat=ios) Z, N, ng, n_gh, pairing, E_ref
        if (ios /= 0) error stop "pes_reader_mod: bad header in " // trim(file_name) // &
            " (written by an older main.f90? run main.exe again)"
        allocate(gQ2(ng(1)), gf1(ng(3)), gf2(ng(4)), gag(ng(5)))
        call skip_comments(unit, ios)
        if (ios == 0) read(unit, *, iostat=ios) gQ2
        call skip_comments(unit, ios)
        if (ios == 0) read(unit, *, iostat=ios) gf1
        call skip_comments(unit, ios)
        if (ios == 0) read(unit, *, iostat=ios) gf2
        call skip_comments(unit, ios)
        if (ios == 0) read(unit, *, iostat=ios) gag
        call skip_comments(unit, ios)
        if (ios == 0) read(unit, *, iostat=ios) ranges
        if (ios /= 0) error stop "pes_reader_mod: bad grid values in the header of " // trim(file_name)
        call set_header(this, Z, N, ng, n_gh, pairing, E_ref, gQ2, gf1, gf2, gag, ranges, file_name)

        done = .false.
        n_line = 0
        do
            read(unit, '(a)', iostat=ios) line
            if (ios /= 0) exit
            n_line = n_line + 1
            line = adjustl(line)
            if (index(line, '# end') == 1) then
                done = .true.
                exit
            end if
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
            read(line, *, iostat=ios) iq, id, i1, i2, ia, Q2, d, ef1, ef2, ag, E_pot, E
            if (ios /= 0) then
                print '(a, i0, a)', " pes_reader_mod: skipped bad line ", n_line, " after the header of " // &
                    trim(file_name)
                cycle
            end if
            call add_point(this, iq, id, i1, i2, ia, d, E_pot, E, file_name)
        end do
        close(unit)
        call check_end(this, done, file_name)
    end subroutine read_text

    subroutine read_binary(this, file_name)
        class(pes_grid), intent(inout) :: this
        character(*), intent(in) :: file_name
        character(8) :: head, pairing
        integer :: unit, ios, Z, N, ng(5), n_gh, iq, id, i1, i2, ia, n_ok, n_skip
        real(dp) :: E_ref, d, E_pot, E, ranges(10)
        real(dp), allocatable :: gQ2(:), gf1(:), gf2(:), gag(:)
        logical :: done

        open(newunit=unit, file=trim(file_name), status='old', action='read', access='stream', &
            form='unformatted', iostat=ios)
        if (ios /= 0) error stop "pes_reader_mod: cannot open " // trim(file_name)
        read(unit, iostat=ios) head, Z, N, ng, n_gh, pairing, E_ref
        if (ios /= 0) error stop "pes_reader_mod: bad header in " // trim(file_name)
        allocate(gQ2(ng(1)), gf1(ng(3)), gf2(ng(4)), gag(ng(5)))
        read(unit, iostat=ios) gQ2, gf1, gf2, gag, ranges
        if (ios /= 0) error stop "pes_reader_mod: bad grid values in the header of " // trim(file_name)
        call set_header(this, Z, N, ng, n_gh, pairing, E_ref, gQ2, gf1, gf2, gag, ranges, file_name)

        done = .false.
        do
            read(unit, iostat=ios) iq
            if (ios /= 0) exit
            if (iq == -1) then                 ! end marker: -1, n_ok, n_skip
                read(unit, iostat=ios) n_ok, n_skip
                done = .true.
                exit
            end if
            read(unit, iostat=ios) id, i1, i2, ia, d, E_pot, E
            if (ios /= 0) exit                 ! truncated record (job stopped while writing)
            call add_point(this, iq, id, i1, i2, ia, d, E_pot, E, file_name)
        end do
        close(unit)
        call check_end(this, done, file_name)
    end subroutine read_binary

    subroutine skip_comments(unit, ios)
        ! Positions the file at the next line that is neither empty nor a '#' comment.
        integer, intent(in) :: unit
        integer, intent(out) :: ios
        character(512) :: line
        do
            read(unit, '(a)', iostat=ios) line
            if (ios /= 0) return
            line = adjustl(line)
            if (len_trim(line) > 0 .and. line(1:1) /= '#') exit
        end do
        backspace(unit)
    end subroutine skip_comments

    subroutine add_point(this, iq, id, i1, i2, ia, d, E_pot, E, file_name)
        class(pes_grid), intent(inout) :: this
        integer, intent(in) :: iq, id, i1, i2, ia
        real(dp), intent(in) :: d, E_pot, E
        character(*), intent(in) :: file_name
        if (any([iq, id, i1, i2, ia] < 1) .or. any([iq, id, i1, i2, ia] > this%ng)) then
            print '(a)', " pes_reader_mod: index out of range in " // trim(file_name)
            return
        end if
        if (.not. this%computed(iq, id, i1, i2, ia)) this%n_read = this%n_read + 1
        this%d(iq, id, i1, i2, ia) = d
        this%E_pot(iq, id, i1, i2, ia) = E_pot
        this%E(iq, id, i1, i2, ia) = E
        this%computed(iq, id, i1, i2, ia) = .true.
    end subroutine add_point

    subroutine check_end(this, done, file_name)
        class(pes_grid), intent(inout) :: this
        logical, intent(in) :: done
        character(*), intent(in) :: file_name
        if (done) return
        this%complete = .false.
        print '(a)', " pes_reader_mod: warning: " // trim(file_name) // " has no end marker " // &
            "(the PES job stopped before the end?)"
    end subroutine check_end

    subroutine set_header(this, Z, N, ng, n_gh, pairing, E_ref, gQ2, gf1, gf2, gag, ranges, file_name)
        ! Allocates the arrays (first file) or checks that the file belongs to the same calculation.
        class(pes_grid), intent(inout) :: this
        integer, intent(in) :: Z, N, ng(5), n_gh
        character(*), intent(in) :: pairing
        real(dp), intent(in) :: E_ref, gQ2(:), gf1(:), gf2(:), gag(:), ranges(10)
        character(*), intent(in) :: file_name
        real(dp), allocatable :: tmp(:,:)
        real(dp), parameter :: tol = 1.0e-10_dp

        if (allocated(this%E)) then
            if (Z /= this%Z .or. N /= this%N) &
                error stop "pes_reader_mod: " // trim(file_name) // " is for another nucleus"
            if (any(ng /= this%ng)) &
                error stop "pes_reader_mod: " // trim(file_name) // " has another grid size"
            if (any(abs(gQ2 - this%Q2) > tol) .or. any(abs(gf1 - this%eps_f1) > tol) .or. &
                any(abs(gf2 - this%eps_f2) > tol) .or. any(abs(gag - this%alpha_g) > tol)) &
                error stop "pes_reader_mod: " // trim(file_name) // " has other grid values (Q2, eps_f, alpha_g)"
            if (n_gh /= this%n_gh .or. trim(pairing) /= trim(this%pairing)) &
                error stop "pes_reader_mod: " // trim(file_name) // " was computed with another n_gh or pairing"
            if (abs(E_ref - this%E_ref) > 1.0e-4_dp) &
                error stop "pes_reader_mod: " // trim(file_name) // " has another E_gs + E_zp"
            tmp = this%ranges
            deallocate(this%ranges)
            allocate(this%ranges(10, size(tmp, 2) + 1))
            this%ranges(:, 1:size(tmp, 2)) = tmp
            this%ranges(:, size(tmp, 2) + 1) = ranges
            return
        end if
        this%Z = Z
        this%N = N
        this%ng = ng
        this%n_gh = n_gh
        this%pairing = pairing
        this%E_ref = E_ref
        this%Q2 = gQ2
        this%eps_f1 = gf1
        this%eps_f2 = gf2
        this%alpha_g = gag
        allocate(this%ranges(10, 1))
        this%ranges(:, 1) = ranges
        allocate(this%d(ng(1), ng(2), ng(3), ng(4), ng(5)))
        allocate(this%E_pot, this%E, mold=this%d)
        allocate(this%computed(ng(1), ng(2), ng(3), ng(4), ng(5)))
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
