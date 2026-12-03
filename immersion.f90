program immersion
    ! Immersion (flooding) method on the 3QS potential-energy surface
    ! (Moller et al., PRC 79, 064304 (2009), Sec. III B-E).
    ! This program is separate from main.f90: main.f90 (shape_type = '3QS') writes the PES to
    ! data/3QS_ZZZ_NNN.dat, and this program reads it and runs the immersion method.
    ! 【日本語】
    ! 【目的】3QS の PES の上で immersion 法を行い, 核分裂経路を探す.
    ! 【PES との関係】PES を作る main.f90 とは別のプログラム. main.f90 が書いた
    !         data/3QS_ZZZ_NNN.dat を読む (pes_reader_mod).
    ! 【使い方】bash build_immersion.sh
    !         ./immersion.exe data/3QS_110_148.dat                  (ファイル 1 つ, .bin も可)
    !         ./immersion.exe run1/data/3QS_110_148.dat run2/...    (範囲を分けて計算したとき)
    use iso_fortran_env, only: real64
    use pes_reader_mod, only: pes_grid, max_neighbors
    implicit none
    integer, parameter :: dp = real64

    type(pes_grid) :: pes
    character(512) :: file_name
    integer :: i_arg, start(5), nb(5, max_neighbors), n_nb, j
    ! immersion parameters [MeV]
    real(dp), parameter :: step_start = 0.1_dp     ! first step of the water level
    real(dp), parameter :: step_min = 1.0e-5_dp    ! the saddle energy is determined to this precision
    ! random energy added to every point, uniform in [-noise, noise] (PRC 79 Sec. III C): makes the
    ! energies of different points different, so that only one point (the saddle) lies in the
    ! last small step. Fixed seed: the same result in every run.
    real(dp), parameter :: noise = 1.0e-3_dp
    integer, parameter :: max_saddles = 100
    integer :: iter, n_saddle, saddle(5, max_saddles), p_saddle(5), n_seed
    integer, allocatable :: seed(:)
    real(dp), allocatable :: R(:,:,:,:,:)
    real(dp) :: E_level, E_prev, step, E_top, E_saddle(max_saddles)
    logical :: spilled
    integer, allocatable :: Wet(:,:,:,:,:), Wet_prev(:,:,:,:,:)

    if (command_argument_count() < 1) then
        print '(a)', " usage: ./immersion.exe data/3QS_ZZZ_NNN.dat [more .dat/.bin files of the same calculation]"
        stop 1
    end if
    do i_arg = 1, command_argument_count()
        call get_command_argument(i_arg, file_name)
        call pes%read_file(trim(file_name))
        print '(a)', " read " // trim(file_name)
    end do

    print '(a, i0, a, i0)', " Z = ", pes%Z, ", N = ", pes%N
    print '(a, 5(i0, 1x), a)', " grid (Q2, d, eps_f1, eps_f2, alpha_g): ", pes%ng, ""
    print '(a, i0, a, i0)', " points read: ", pes%n_read, " of ", product(pes%ng)
    print '(a, f12.4, a)', " E_gs + E_zp = ", pes%E_ref, " MeV"
    print '(a, i0, a, a)', " n_gh = ", pes%n_gh, ", pairing = ", trim(pes%pairing)
    print '(a, i0, a, l1)', " files: ", pes%n_files, ", all complete: ", pes%complete

    ! neighbours: id +/- 1 along d; along Q2, eps_f1, eps_f2, alpha_g the point of the +/-1 slice
    ! with the closest d (symmetrised). See pes_reader_mod.
    call pes%build_neighbors()

    ! random noise of at most +/- noise on every energy (the printed energies include it)
    call random_seed(size=n_seed)
    allocate(seed(n_seed))
    seed = 20090603
    call random_seed(put=seed)
    allocate(R(pes%ng(1), pes%ng(2), pes%ng(3), pes%ng(4), pes%ng(5)))
    call random_number(R)
    where (pes%computed) pes%E = pes%E + noise * (2.0_dp * R - 1.0_dp)
    deallocate(R)

    start = pes%lowest_point()
    associate (iq => start(1), id => start(2), i1 => start(3), i2 => start(4), ia => start(5))
        print '(a, 5(i0, 1x))', " lowest point (iq, id, i1, i2, ia): ", start
        print '(a, f8.3, a, f8.3, a, f7.3, a, f7.3, a, f7.3, a, f10.4, a)', "   Q2 = ", pes%Q2(iq), &
            " b, d = ", pes%d(iq, id, i1, i2, ia), " fm, eps_f1 = ", pes%eps_f1(i1), ", eps_f2 = ", &
            pes%eps_f2(i2), ", alpha_g = ", pes%alpha_g(ia), ", E = ", pes%E(iq, id, i1, i2, ia), " MeV"
    end associate
    call pes%neighbors(start, nb, n_nb)
    print '(a, i0, a)', " neighbours of the lowest point: ", n_nb, " points"
    do j = 1, n_nb
        print '(3x, 5(i3, 1x), a, f8.3, a, f10.4)', nb(:, j), " d = ", &
            pes%d(nb(1, j), nb(2, j), nb(3, j), nb(4, j), nb(5, j)), "  E = ", &
            pes%E(nb(1, j), nb(2, j), nb(3, j), nb(4, j), nb(5, j))
    end do

    ! ------------------------------------------------------------------------------------------
    ! Immersion method
    !   The water level E_level is raised from the lowest point in steps of `step`. At each level
    !   the grid is scanned again and again (flood): a dry computed point with E <= E_level and a
    !   wet neighbour becomes wet, until no point changes. If a point with E < E_prev (the previous
    !   level) becomes wet, it was already under water but not connected: the water has flowed over
    !   a saddle between E_prev and E_level ("spill"). Then the level goes back to E_prev and the
    !   step is divided by 10, until step < step_min. The saddle is the highest point that became
    !   wet in that last small step. The saddle is recorded, the flooding continues with
    !   step = step_start, and the run stops when the wet region does not grow any more.
    ! 【日本語】
    !   水位 E_level を一番低い点から step ずつ上げる. 各水位で「E <= E_level かつ隣が Wet」の点を
    !   Wet にする走査を, 新しい Wet がなくなるまで繰り返す (flood).
    !   前の水位 E_prev より低い点が新しく Wet になったら, その点は水面下にあったのにつながって
    !   いなかった点なので, E_prev と E_level の間で鞍点を越えた (spill) ことになる.
    !   そのときは Wet と水位を E_prev の状態に戻し, 刻みを 1/10 にしてやり直す. 刻みが step_min
    !   より小さくなったら, 最後の小さい刻みで Wet になった点のうち E が最大の点を鞍点とする.
    !   鞍点を記録したら刻みを step_start に戻して続け, Wet が増えなくなったら終わる.
    ! ------------------------------------------------------------------------------------------
    allocate(Wet(pes%ng(1), pes%ng(2), pes%ng(3), pes%ng(4), pes%ng(5)))
    allocate(Wet_prev, mold=Wet)
    Wet = 0
    Wet(start(1), start(2), start(3), start(4), start(5)) = 1
    E_top = maxval(pes%E, mask=pes%computed)           ! highest computed point
    E_prev = pes%E(start(1), start(2), start(3), start(4), start(5))
    step = step_start
    E_level = E_prev + step
    n_saddle = 0
    iter = 0

    print '(a)', " immersion: saddles found (E = E_pot - E_gs - E_zp)"
    print '(a)', "     E_saddle[MeV]   iq  id  i1  i2  ia    Q2[b]    d[fm]  eps_f1  eps_f2 alpha_g    wet points"
    do
        iter = iter + 1
        Wet_prev = Wet                                  ! state flooded up to E_prev
        call flood(E_level, E_prev, .true., spilled, p_saddle)
        if (spilled) then
            if (step > step_min) then
                ! saddle between E_prev and E_level: go back to E_prev with a 10 times smaller step
                Wet = Wet_prev
                step = step / 10.0_dp
                E_level = E_prev + step
                cycle
            end if
            ! step < step_min: the saddle is p_saddle. Record it and flood the rest at this level.
            if (n_saddle < max_saddles) then
                n_saddle = n_saddle + 1
                saddle(:, n_saddle) = p_saddle
                E_saddle(n_saddle) = pes%E(p_saddle(1), p_saddle(2), p_saddle(3), p_saddle(4), p_saddle(5))
            end if
            call flood(E_level, E_prev, .false., spilled, p_saddle)
            associate (q => saddle(:, n_saddle))
                print '(f18.4, 5i4, f9.3, f9.3, 3f8.3, i14)', E_saddle(n_saddle), q, pes%Q2(q(1)), &
                    pes%d(q(1), q(2), q(3), q(4), q(5)), pes%eps_f1(q(3)), pes%eps_f2(q(4)), &
                    pes%alpha_g(q(5)), count(Wet == 1)
            end associate
            step = step_start
        end if
        if (E_level > E_top) exit                       ! every point under water: nothing more to wet
        E_prev = E_level
        E_level = E_level + step
    end do
    print '(a, i0, a, i0, a, i0)', " immersion: ", n_saddle, " saddles, wet points ", count(Wet == 1), &
        " of ", pes%n_read
    print '(a, i0, a)', " immersion: ", iter, " water levels"

contains

    subroutine flood(level, level_prev, stop_on_spill, spill, p_top)
        ! Wets every computed point with E <= level connected to the wet region (scans until no
        ! change). spill = .true. if a point with E < level_prev became wet. With stop_on_spill the
        ! scan stops at the first spill. p_top = highest point (E > level_prev) wetted in this call.
        real(dp), intent(in) :: level, level_prev
        logical, intent(in) :: stop_on_spill
        logical, intent(out) :: spill
        integer, intent(out) :: p_top(5)
        integer :: iq, id, i1, i2, ia, k, n_new
        real(dp) :: E, E_max

        spill = .false.
        p_top = 0
        E_max = -huge(1.0_dp)
        do
            n_new = 0
            ! iq innermost: the first index runs fastest in memory (column-major)
            do ia = 1, pes%ng(5)
                do i2 = 1, pes%ng(4)
                    do i1 = 1, pes%ng(3)
                        do id = 1, pes%ng(2)
                            do iq = 1, pes%ng(1)
                                if (Wet(iq, id, i1, i2, ia) == 1) cycle
                                if (.not. pes%computed(iq, id, i1, i2, ia)) cycle
                                E = pes%E(iq, id, i1, i2, ia)
                                if (E > level) cycle
                                call pes%neighbors([iq, id, i1, i2, ia], nb, n_nb)
                                do k = 1, n_nb
                                    if (Wet(nb(1, k), nb(2, k), nb(3, k), nb(4, k), nb(5, k)) == 1) exit
                                end do
                                if (k > n_nb) cycle                 ! no wet neighbour
                                Wet(iq, id, i1, i2, ia) = 1
                                n_new = n_new + 1
                                if (E > level_prev .and. E > E_max) then
                                    E_max = E
                                    p_top = [iq, id, i1, i2, ia]
                                end if
                                if (E < level_prev) then
                                    spill = .true.
                                    if (stop_on_spill) return
                                end if
                            end do
                        end do
                    end do
                end do
            end do
            if (n_new == 0) exit
        end do
    end subroutine flood

end program immersion
