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
    use pes_reader_mod, only: pes_grid, E_missing, max_neighbors
    implicit none
    integer, parameter :: dp = real64

    type(pes_grid) :: pes
    character(512) :: file_name
    integer :: i_arg, start(5), nb(5, max_neighbors), n_nb, j
    integer :: iq, id, i1, i2, ia
    integer :: iter, max_iter = 1000
    real(dp) :: water_level, water_level_step = 0.1_dp, water_level_prev
    real(dp) :: E_level, E_prev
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
    ! TODO: immersion method
    !   pes%E(iq, id, i1, i2, ia)        : E_pot - E_gs - E_zp [MeV] (E_missing = 1000 MeV if not computed)
    !   pes%computed(iq, id, i1, i2, ia) : .true. if the point is in the .dat file
    !   start                            : indices of the lowest point (starting point of the water)
    !   call pes%neighbors(p, nb, n_nb)  : neighbours nb(:, 1:n_nb) of the point p(5)
    ! 【日本語】ここに immersion 法を書く.
    !   E_level = pes%E(iq, id, i1, i2, ia) - pes%E_ref で水位を上げていき, 水に浸かる点を Wet(iq, id, i1, i2, ia) = 1 とする.
    !   水に浸かる点の neighbours も水に浸かる. 水につかる点の中で，
    ! ------------------------------------------------------------------------------------------
    allocate(Wet(pes%ng(1), pes%ng(2), pes%ng(3), pes%ng(4), pes%ng(5)))
    allocate(Wet_prev(pes%ng(1), pes%ng(2), pes%ng(3), pes%ng(4), pes%ng(5)))
    Wet = 0
    wet(start(1), start(2), start(3), start(4), start(5)) = 1
    E_level = pes%E(start(1), start(2), start(3), start(4), start(5)) 
    do while (iter < max_iter)
        iter = iter + 1
        do iq = 1, pes%ng(1)
            do id = 1, pes%ng(2)
                do i1 = 1, pes%ng(3)
                    do i2 = 1, pes%ng(4)
                        do ia = 1, pes%ng(5)
                            if (Wet(iq, id, i1, i2, ia) == 1) Cycle
                            if (.not. pes%computed(iq, id, i1, i2, ia)) Cycle
                            Call pes%neighbors([iq, id, i1, i2, ia], nb, n_nb)
                            do j = 1, n_nb
                                if (Wet(nb(1, j), nb(2, j), nb(3, j), nb(4, j), nb(5, j)) == 1) then
                                    if (pes%E(iq, id, i1, i2, ia) <= E_level) then
                                        if (pes%E(iq, id, i1, i2, ia) < E_prev) then
                                        Wet(:,:,:,:,:) = Wet_prev
                                        E_level = E_prev
                                        water_level_step = water_level_step / 10.0_dp
                                        exit
                                        end if
                                        Wet(iq, id, i1, i2, ia) = 1
                                    end if
                                end if  
                            end do  
                        end do
                    end do
                end do
            end do
        end do
        E_prev = pes%E(iq, id, i1, i2, ia)
        E_level = E_level + water_level_step
    end do
        
   

end program immersion
