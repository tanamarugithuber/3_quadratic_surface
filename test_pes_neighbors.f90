program test_pes_neighbors
    ! Test of pes_reader_mod: neighbours on a small synthetic 3QS grid.
    ! 【日本語】小さい人工の格子 (n_Q2 = 3, n_d = 4, n_eps_f1 = 2, n_eps_f2 = 1, n_alpha_g = 1) を
    !         .dat に書いて読み, 隣の点を確かめる.
    !   1. 隣の関係が対称 (A の隣に B があれば B の隣に A がある).
    !   2. d の方向は id ± 1, 他の方向は d が最も近い点 (と, その点を最も近いとする点).
    !   3. 計算されていない点は隣にならない.
    ! 使い方: gfortran pes_reader_mod.f90 test_pes_neighbors.f90 -o test_pes_neighbors.exe && ./test_pes_neighbors.exe
    use iso_fortran_env, only: real64
    use pes_reader_mod, only: pes_grid, max_neighbors
    implicit none
    integer, parameter :: dp = real64
    character(*), parameter :: file_name = "test_pes_neighbors.tmp.dat"
    type(pes_grid) :: pes
    integer :: unit, iq, id, i1, p(5), q(5), nb(5, max_neighbors), n_nb, nb2(5, max_neighbors), n_nb2, j, k
    integer :: n_fail
    real(dp) :: d
    logical :: found

    ! d grid of each (iq, i1): different ranges, as in the 3QS grid. (iq=2, id=4, i1=1) is not computed.
    open(newunit=unit, file=file_name, status="replace", action="write")
    write(unit, '(a)') "# test"
    write(unit, '(a)') "92 140 3 4 2 1 1 20 'LN' 0.0"
    write(unit, '(a)') "1.0 2.0 3.0"
    write(unit, '(a)') "0.1 0.2"
    write(unit, '(a)') "0.0"
    write(unit, '(a)') "0.0"
    write(unit, '(a)') "0 100 0 100 -1 1 -1 1 -1 1"
    do iq = 1, 3
        do i1 = 1, 2
            do id = 1, 4
                if (iq == 2 .and. id == 4 .and. i1 == 1) cycle
                d = d_of(iq, id, i1)
                write(unit, '(5i4, 2f10.4, 3f8.3, 2f16.6)') iq, id, i1, 1, 1, real(iq, dp), d, &
                    0.1_dp * i1, 0.0_dp, 0.0_dp, real(iq + id, dp), real(iq + id, dp)
            end do
        end do
    end do
    write(unit, '(a)') "# end n_ok n_skip 23 1"
    close(unit)

    call pes%read_file(file_name)
    call pes%build_neighbors()
    n_fail = 0

    ! 1. symmetry and 3. no uncomputed neighbours, for every computed point
    do iq = 1, 3
        do i1 = 1, 2
            do id = 1, 4
                p = [iq, id, i1, 1, 1]
                call pes%neighbors(p, nb, n_nb)
                do j = 1, n_nb
                    q = nb(:, j)
                    if (.not. pes%computed(q(1), q(2), q(3), q(4), q(5))) then
                        print '(a, 5i3, a, 5i3)', " FAIL: uncomputed neighbour ", q, " of ", p
                        n_fail = n_fail + 1
                    end if
                    call pes%neighbors(q, nb2, n_nb2)
                    found = .false.
                    do k = 1, n_nb2
                        if (all(nb2(:, k) == p)) found = .true.
                    end do
                    if (.not. found) then
                        print '(a, 5i3, a, 5i3)', " FAIL: not symmetric ", p, " -> ", q
                        n_fail = n_fail + 1
                    end if
                end do
            end do
        end do
    end do

    ! 2. an explicit case: p = (1, 2, 1) with d = 7.
    !    d grids: (iq=1, i1=1) 9 7 5 3, (iq=2, i1=1) 8 6 4 (id=4 not computed), (iq=1, i1=2) 8.5 7.5 6.5 5.5
    !    along d     : (1, 1, 1), (1, 3, 1)
    !    along Q2 +1 : p picks id=1 (d=8, tie with 6, first taken); (2, 2, 1) with d=6 picks p (tie 7/5,
    !                  first taken) -> (2, 1, 1), (2, 2, 1)
    !    along eps_f1: p picks id=2 (d=7.5); (1, 3, 2) with d=6.5 picks p -> (1, 2, 2), (1, 3, 2)
    p = [1, 2, 1, 1, 1]
    call pes%neighbors(p, nb, n_nb)
    print '(a, i0, a)', " neighbours of (1, 2, 1, 1, 1): ", n_nb, " points"
    do j = 1, n_nb
        print '(5i4, a, f6.2)', nb(:, j), "   d = ", pes%d(nb(1, j), nb(2, j), nb(3, j), nb(4, j), nb(5, j))
    end do
    call expect([1, 1, 1, 1, 1])
    call expect([1, 3, 1, 1, 1])
    call expect([2, 1, 1, 1, 1])
    call expect([2, 2, 1, 1, 1])
    call expect([1, 2, 2, 1, 1])
    call expect([1, 3, 2, 1, 1])
    if (n_nb /= 6) then
        print '(a, i0)', " FAIL: expected 6 neighbours, got ", n_nb
        n_fail = n_fail + 1
    end if

    open(newunit=unit, file=file_name, status="old")
    close(unit, status="delete")
    if (n_fail == 0) then
        print '(a)', " test_pes_neighbors: all tests passed"
    else
        print '(a, i0, a)', " test_pes_neighbors: ", n_fail, " failures"
        stop 1
    end if

contains

    pure function d_of(iq, id, i1) result(d)
        ! d grid of each (iq, i1): a different range for each slice, as in the 3QS grid
        integer, intent(in) :: iq, id, i1
        real(dp) :: d
        if (i1 == 1) then
            d = 10.0_dp - real(iq, dp) - 2.0_dp * real(id - 1, dp)
        else
            d = 8.5_dp - real(iq - 1, dp) - real(id - 1, dp)
        end if
    end function d_of

    subroutine expect(q)
        integer, intent(in) :: q(5)
        integer :: k
        do k = 1, n_nb
            if (all(nb(:, k) == q)) return
        end do
        print '(a, 5i3)', " FAIL: missing neighbour ", q
        n_fail = n_fail + 1
    end subroutine expect

end program test_pes_neighbors
