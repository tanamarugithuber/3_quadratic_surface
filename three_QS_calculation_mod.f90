module three_QS_calculation_mod
    !---------------------------------------------------------------------------
    ! 3_quadratic_surface/three_QS_calculation_mod.f90
    ! This is a module for calculating the parameters of three quadratic surfaces.
    !---------------------------------------------------------------------------
    use iso_fortran_env, only: dp => real64
    use constant_mod, only: pi, hbar_c, m_nucleon
    use nucleus_mod, only: nucleus_property
    implicit none
    private

    ! .false. suppresses the warning/error messages (e.g. while scanning a deformation grid)
    logical, public :: three_QS_verbose = .true.

    type, public :: three_QS_calculation
        !---------------------------
        ! Parameters for three quadratic surfaces
        !---------------------------
        real(dp) :: a_i(3) = 0.0_dp  ! a_i^2
        real(dp) :: c_i_2(3) = 0.0_dp  ! c_i^2
        real(dp) :: alpha_i(3) = 0.0_dp  ! alpha_i
        real(dp) :: sigma_i(3) = 0.0_dp  ! sigma_i
        real(dp) :: l_i(3) = 0.0_dp  ! l_i
        real(dp) :: z_i(2) = 0.0_dp  ! z_i
        real(dp) :: z_cm = 0.0_dp  ! center of mass along z-axis

        real(dp) :: k_i(3) = 0.0_dp  ! k_i
        real(dp) :: sigma_1t = 0.0_dp  ! sigma_1t
        real(dp) :: volume = 0.0_dp  ! volume of the nucleus
        real(dp) :: u = 1.0_dp  ! scaling factor for the quadratic surfaces
        real(dp) :: Q2_cal = 0.0_dp  ! calculated quadrupole moment
        real(dp) :: d_neck_cal = 0.0_dp  ! calculated neck thickness

        !---------------------------
        ! input Parametrs 
        !---------------------------
        real(dp) :: eps_f1 = 0.0_dp  ! epsilon_f1
        real(dp) :: eps_f2 = 0.0_dp  ! epsilon_f2
        real(dp) :: Q2 = 0.0_dp  ! quadrupole moment
        real(dp) :: d_neck = 0.0_dp  ! neck thickness
        real(dp) :: alpha_g = 0.0_dp  ! alpha_g

        

        contains
        procedure :: calculate_three_QS_parameters
        !procedure :: calculate_volume_Q2_zcm
        procedure :: calculate_easily_determine_parameters
        ! procedure :: integrate_3QS
        procedure :: calculate_sigma1_sigma2
        procedure :: calculate_Q2_d_neck
        procedure :: initialize_three_QS

    end type three_QS_calculation

    abstract interface
            function antiderivative(a, k, l, i, z) result(F)
                import :: three_QS_calculation, dp
                real(dp), intent(in) :: a(3), k(3), l(3)
                integer, intent(in) :: i
                real(dp), intent(in) :: z
                real(dp) :: F
            end function antiderivative
    end interface

    contains
        !---------------------------------------------------------------------------
        ! Function to integrate the antiderivative function F over the three quadratic surfaces
        !---------------------------------------------------------------------------
        function integrate_3QS(a, k, l, z, c_2, F)result(total)
            real(dp), intent(in) :: a(3), k(3), l(3)
            procedure(antiderivative) :: F
            real(dp) :: total, zb(4)
            integer, parameter :: surf(3) = [1, 3, 2]
            integer :: j
            
            real(dp), intent(in) :: z(2), c_2(2)
            zb = [l(1) - sqrt(c_2(1)), z(1), &
            z(2), l(2) + sqrt(c_2(2))]
            total = 0.0_dp
            do j = 1, 3
                total = total + F(a, k, l, surf(j), zb(j+1)) - F(a, k, l, surf(j), zb(j))
            end do
        end function integrate_3QS

        function F_V(a, k, l, i, z)
                implicit none
                real(dp), intent(in) :: a(3), k(3), l(3)
                integer, intent(in) :: i
                real(dp), intent(in) :: z
                real(dp) :: F_V

                
                F_V = a(i)**2 * z - k(i) * (z - l(i))**3/3.0_dp
        end function F_V

        function F_z_rho(a, k, l, i, z)
                implicit none
                real(dp), intent(in) :: a(3), k(3), l(3)
                integer, intent(in) :: i
                real(dp), intent(in) :: z
                real(dp) :: F_z_rho

                F_z_rho = a(i)**2 * z**2/2.0_dp - k(i) * z* (z - l(i))**3/3.0_dp &
                + k(i) * (z - l(i))**4/12.0_dp
        end function F_z_rho

        function F_Q2(a, k, l, i, z)
                implicit none
                real(dp), intent(in) :: a(3), k(3), l(3)
                integer, intent(in) :: i
                real(dp), intent(in) :: z
                real(dp) :: F_Q2

                
                F_Q2 = 1.0_dp/6.0_dp * a(i)**2  * z**3 - 0.125_dp * a(i) **4*z&
                + a(i)**2 * k(i) * (z - l(i))**3/12.0_dp &
                - k(i)**2 * (z - l(i))**5/40.0_dp &
                - k(i) *(z - l(i))**3 * z**2/6.0_dp &
                + k(i) * (z - l(i))**4 * z/12.0_dp & 
                - k(i) * (z - l(i))**5/60.0_dp
        end function F_Q2



        !---------------------------------------------------------------------------
        ! Subroutine to calculate the parameters of three quadratic surfaces
        !---------------------------------------------------------------------------
        subroutine calculate_three_QS_parameters(this, Q2, d_neck, alpha_g, eps_f1, eps_f2, nucleus, error_code, &
            sigma1_start, sigma2_start)
            implicit none
            class(three_QS_calculation), intent(inout) :: this
            type(nucleus_property), intent(in) :: nucleus
            real(dp), intent(in) :: Q2, d_neck, alpha_g, eps_f1, eps_f2
            integer, intent(inout) :: error_code
            ! optional Newton starting values (e.g. sigma1_out, sigma2_out of initialize_three_QS)
            real(dp), intent(in), optional :: sigma1_start, sigma2_start
            error_code = 0
            this%Q2 = Q2
            this%d_neck = d_neck
            this%alpha_g = alpha_g
            this%eps_f1 = eps_f1
            this%eps_f2 = eps_f2

            ! Calculate the parameters of three quadratic surfaces based on the nucleus properties
            call this%calculate_easily_determine_parameters()
            call this%calculate_sigma1_sigma2(nucleus, error_code, sigma1_start, sigma2_start)
            if (error_code /= 0) then
                if (three_QS_verbose) print *, "Error occurred in calculate_sigma1_sigma2.", &
                    "It may indicate that the parametr set is not physically meaningful."
                return
            end if

        end subroutine calculate_three_QS_parameters

        subroutine calculate_easily_determine_parameters(this)
            implicit none
            class(three_QS_calculation), intent(inout) :: this
            real(dp) :: agp1, agm1, s3pa3,s3ma3
            real(dp) :: denom, numer, denom2, numer2
            this%k_i(1) = ((3.0_dp - 2.0_dp * this%eps_f1) / (3.0_dp + this%eps_f1))**2
            this%k_i(2) = ((3.0_dp - 2.0_dp * this%eps_f2) / (3.0_dp + this%eps_f2))**2
            this%alpha_i(3) = this%k_i(1) - this%k_i(2)
            this%sigma_i(3) = 0.5_dp * (this%k_i(1) + this%k_i(2))

            ! calculate alpha2
            agp1 = this%alpha_g + 1.0_dp
            agm1 = this%alpha_g - 1.0_dp
            s3pa3 = 2.0_dp*this%sigma_i(3) + this%alpha_i(3)
            s3ma3 = 2.0_dp*this%sigma_i(3) - this%alpha_i(3)
            denom = (agp1**2 * s3pa3/ (agm1**2 * s3ma3))**(1.0_dp/3.0_dp) + 1.0_dp
            numer = denom - 2.0_dp
            this%alpha_i(2) = 2.0_dp * numer / denom

            ! calculate sigma_1t
            denom2 = this%alpha_i(2)*this%alpha_i(3) + 2.0_dp*this%alpha_i(2)*this%sigma_i(3) &
            - 2.0_dp*this%alpha_i(3) - 4.0_dp*this%sigma_i(3)
            numer2 = denom2 - 4.0_dp*this%alpha_i(2)*this%sigma_i(3) + 4.0_dp*this%alpha_i(3)
            numer = sqrt(numer2 / denom2) + 1.0_dp
            denom = sqrt((this%alpha_i(3) - 2.0_dp*this%sigma_i(3))/(this%alpha_i(2) - 2.0_dp))
            this%sigma_1t = numer/ denom
        end subroutine calculate_easily_determine_parameters



        subroutine calculate_sigma1_sigma2(this, nucleus, error_code, sigma1_start, sigma2_start)
            implicit none
            class(three_QS_calculation), intent(inout) :: this
            type(nucleus_property), intent(in) :: nucleus
            integer, intent(out) :: error_code
            real(dp), intent(in), optional :: sigma1_start, sigma2_start
            ! constants are parameters and delta has no initialiser: an initialised local
            ! (real(dp) :: x = ...) has the implicit SAVE attribute, i.e. one copy shared by all
            ! OpenMP threads, and delta is overwritten below (race in the parallel 3QS grid)
            real(dp), parameter :: epsilon = 1.0e-6_dp
            integer, parameter :: max_iter = 10000
            integer :: iter
            real(dp) :: Q2_cal_err(3), d_neck_cal_err(3)
            real(dp) :: delta
            real(dp) :: J_error(2,2), J_inv(2,2) ! Jacobian matrix and its inverse

            error_code = 0


            ! Calculate sigma1 and sigma2 based on the parameters of the three quadratic surfaces
            ! This is a placeholder for the actual implementation
            this%sigma_i(1) = this%sigma_1t  ! Placeholder value for sigma1
            this%sigma_i(2) = -0.5_dp
            if (present(sigma1_start)) this%sigma_i(1) = sigma1_start
            if (present(sigma2_start)) this%sigma_i(2) = sigma2_start
            do iter = 1, max_iter
                ! This is a placeholder for the actual implementation
                ! Update this%sigma_i(1) and this%sigma_i(2) based on the Newton method
                call this%calculate_Q2_d_neck(nucleus, this%sigma_i(1), &
                this%sigma_i(2), Q2_cal_err(1), d_neck_cal_err(1), error_code)

                if (abs(Q2_cal_err(1)) < epsilon .and. abs(d_neck_cal_err(1)) < epsilon) then
                    exit
                end if

                call this%calculate_Q2_d_neck(nucleus, this%sigma_i(1) + epsilon, &
                this%sigma_i(2), Q2_cal_err(2), d_neck_cal_err(2), error_code)

                call this%calculate_Q2_d_neck(nucleus, this%sigma_i(1), &
                this%sigma_i(2) + epsilon, Q2_cal_err(3), d_neck_cal_err(3),error_code)

                ! Compute the inverse of the Jacobian matrix
                ! This is a placeholder for the actual implementation
                ! J_inv = inverse(J_error)
                
                J_error(1,1) = (Q2_cal_err(2) - Q2_cal_err(1)) / epsilon
                J_error(1,2) = (Q2_cal_err(3) - Q2_cal_err(1)) / epsilon
                J_error(2,1) = (d_neck_cal_err(2) - d_neck_cal_err(1)) / epsilon
                J_error(2,2) = (d_neck_cal_err(3) - d_neck_cal_err(1)) / epsilon

                ! invert the Jacobian matrix
                delta = J_error(1,1)*J_error(2,2) - J_error(1,2)*J_error(2,1)
                if (abs(delta) < epsilon) then
                    if (three_QS_verbose) print *, "Jacobian matrix is singular. Stopping iteration.", &
                        "It may indicate that the parametr set is not physically meaningful."
                    error_code = error_code + 1
                    return
                end if
                J_inv(1,1) = J_error(2,2) / delta
                J_inv(1,2) = -J_error(1,2) / delta
                J_inv(2,1) = -J_error(2,1) / delta
                J_inv(2,2) = J_error(1,1) / delta

                ! Update sigma1 and sigma2 using the inverse Jacobian
                this%sigma_i(1) = this%sigma_i(1) - (J_inv(1,1) * Q2_cal_err(1) + J_inv(1,2) * d_neck_cal_err(1))
                this%sigma_i(2) = this%sigma_i(2) - (J_inv(2,1) * Q2_cal_err(1) + J_inv(2,2) * d_neck_cal_err(1))

                if (iter == max_iter) then
                    if (three_QS_verbose) print *, "Warning: Maximum iterations reached in calculate_sigma1_sigma2."
                    error_code = error_code + 1
                    return
                end if
                if (abs(this%sigma_i(2)- this%k_i(1)) < epsilon .or. abs(this%sigma_i(2)- this%k_i(2)) < epsilon) then
                    if (three_QS_verbose) print *, "Warning: sigma1 and sigma2 are too close. Stopping iteration.", &
                        "It may indicate that the parametr set is not physically meaningful."
                    error_code = error_code + 1
                    return
                end if
                if (error_code /= 0) then
                    if (three_QS_verbose) print *, "Error occurred in calculate_Q2_d_neck. Stopping iteration.", &
                        "It may indicate that the parametr set is not physically meaningful."
                    return
                end if
            end do


        end subroutine calculate_sigma1_sigma2

        subroutine calculate_Q2_d_neck(this, nucleus,sigma1,sigma2, Q2_err, d_neck_err,error_code)
            implicit none
            class(three_QS_calculation), intent(inout) :: this
            type(nucleus_property), intent(in) :: nucleus
            integer, intent(inout) :: error_code
            real(dp), intent(in) :: sigma1, sigma2
            real(dp), intent(out) :: Q2_err, d_neck_err
            real(dp) :: Q2_cal, d_neck_cal
            real(dp) :: s ! scaling factor for u
            real(dp) :: p, q, solution1, solution2, a3_check
            real(dp), parameter :: epsilon = 1.0e-6_dp
            real(dp) :: u, z_cm, volume
            real(dp) :: a_i(3), l_i(3), z_i(2), c_i_2(3), k_i(3), alpha_i(3), sigma_i(3)
            s = 1.0_dp

            u = 1.0_dp
            a_i(:) = this%a_i(:)
            l_i(:) = this%l_i(:)
            z_i(:) = this%z_i(:)
            c_i_2(:) = this%c_i_2(:)
            k_i(:) = this%k_i(:)
            alpha_i(:) = this%alpha_i(:)
            sigma_i(:) = this%sigma_i(:)
            sigma_i(1) = sigma1
            sigma_i(2) = sigma2

            

            u = 1.0_dp
            alpha_i(1) = 0.0_dp
            k_i(3) = sigma2 
            a_i(1) = u * sqrt(alpha_i(2)*0.5_dp+1.0_dp)
            a_i(2) = u * sqrt(1.0_dp- alpha_i(2)*0.5_dp)
            l_i(1) = u * ( alpha_i(1) - 0.5_dp*sigma_i(1))
            l_i(2) = u * ( alpha_i(1) + 0.5_dp*sigma_i(1))
            c_i_2(1) = a_i(1)**2/ k_i(1) 
            c_i_2(2) = a_i(2)**2/ k_i(2)
            p = k_i(1)*k_i(3)/(k_i(1)-k_i(3))
            q = k_i(2)*k_i(3)/(k_i(2)-k_i(3))

            ! Solve the quadratic equation for l_i(3)
            ! The equation is of the form:
            !   (p-q)*l_i(3)^2 - 2*(l_i(1)*p - l_i(2)*q)*l_i(3) + (a_i(1)^2 - a_i(2)^2 + p*l_i(1)^2 - q*l_i(2)^2) = 0
            call solve_two_power_equation(p-q, -2.0_dp*(l_i(1)*p - l_i(2)*q), &
            p*l_i(1)**2 - q*l_i(2)**2&
            + a_i(1)**2 - a_i(2)**2, solution1, solution2, error_code)

            if (l_i(1) < solution1 .and. solution1 < l_i(2)) then
                l_i(3) = solution1
            else if (l_i(1) < solution2 .and. solution2 < l_i(2)) then
                l_i(3) = solution2
            else
                if (three_QS_verbose) print *, "Error: No valid solution for l_i(3).", &
                    "This parametr set may not be physically meaningful."
                error_code = error_code + 1
                return
            end if

            ! update a_i(3), z_i(1), z_i(2)
            if (a_i(1)**2 + p * (l_i(1) - l_i(3))**2 < 0.0_dp .or. a_i(2)**2 + q * (l_i(2) - l_i(3))**2 < 0.0_dp) then
                if (three_QS_verbose) print *, "Error: Negative value under square root for a_i(3).", &
                    "This parametr set may not be physically meaningful."
                error_code = error_code + 1
                return
            end if
            a_i(3) = sqrt(a_i(1)**2 + p * (l_i(1) - l_i(3))**2)
            a3_check = sqrt(a_i(2)**2 + q * (l_i(2) - l_i(3))**2)
            if (abs(a_i(3) - a3_check) > epsilon) then
                if (three_QS_verbose) print *, "Warning: a_i(3) and a3_check do not match within tolerance."
                error_code = error_code + 1
                return
            end if
            z_i(1) = (l_i(1)*k_i(1) - l_i(3)*k_i(3)) / (k_i(1) - k_i(3))
            z_i(2) = (l_i(2)*k_i(2) - l_i(3)*k_i(3)) / (k_i(2) - k_i(3))

            if (z_i(1) < l_i(1) - sqrt(c_i_2(1)) .or. z_i(1) > l_i(1) + sqrt(c_i_2(1))) then
                if (three_QS_verbose) print *, "Warning: z_i(1) is out of bounds for the first quadratic surface."
                error_code = error_code + 1
                return
            end if
            if (z_i(2) < l_i(2) - sqrt(c_i_2(2)) .or. z_i(2) > l_i(2) + sqrt(c_i_2(2))) then
                if (three_QS_verbose) print *, "Warning: z_i(2) is out of bounds for the second quadratic surface."
                error_code = error_code + 1
                return
            end if

            ! Scale the parameters to match the volume of the nucleus
            volume = integrate_3QS(a_i, k_i, l_i, z_i, c_i_2, F_V)*pi
            s = (nucleus%volume / volume)**(1.0_dp/3.0_dp)
            a_i(:) = a_i(:) * s
            l_i(:) = l_i(:) * s
            c_i_2(:) = c_i_2(:) * s**2
            z_i(:) = z_i(:) * s

            ! Recalculate the volume after scaling
            volume = integrate_3QS(a_i, k_i, l_i, z_i, c_i_2, F_V)*pi
            if (abs(volume - nucleus%volume) / nucleus%volume > epsilon) then
                if (three_QS_verbose) print *, "Warning: Volume mismatch after scaling.", &
                    "This may indicate an issue with the parameter calculation."
                error_code = error_code + 1
                return
            end if

            ! calculate z_cm and adjust l_i(3), z_i(1), z_i(2) to ensure center of mass is at z=0
            z_cm = integrate_3QS(a_i, k_i, l_i, z_i, c_i_2, F_z_rho)*pi / volume
            l_i(:) = l_i(:) - z_cm
            z_i(:) = z_i(:) - z_cm

            ! calculate Q2 and d_neck
            d_neck_cal = 2.0_dp * a_i(3)
            Q2_cal = integrate_3QS(a_i, k_i, l_i, z_i, c_i_2, F_Q2)*pi&
            *4.0_dp*3.0_dp*nucleus%Z/(4*pi*nucleus%R_a**3)
            Q2_cal = Q2_cal * (94.0_dp/nucleus%Z)*(240.0_dp/nucleus%A)**(2.0_dp/3.0_dp)

            if (sigma1 == this%sigma_i(1) .and. sigma2 == this%sigma_i(2)) then
                this%Q2_cal = Q2_cal
                this%d_neck_cal = d_neck_cal
                this%z_cm = z_cm
                this%volume = volume
                this%a_i(:) = a_i(:)
                this%l_i(:) = l_i(:)
                this%c_i_2(:) = c_i_2(:)
                this%z_i(:) = z_i(:)
                this%k_i(:) = k_i(:)
                this%alpha_i(:) = alpha_i(:)
            end if
            
            ! Calculate the errors in Q2 and d_neck
            Q2_err = (Q2_cal - this%Q2)/nucleus%R0**2
            d_neck_err = (d_neck_cal - this%d_neck)/nucleus%R0

        end subroutine calculate_Q2_d_neck



        subroutine solve_two_power_equation(a, b, c, root1, root2, error_code)
            implicit none
            real(dp), intent(in) :: a, b, c
            real(dp), intent(out) :: root1, root2
            integer, intent(inout) :: error_code
            real(dp) :: discriminant

            if ( a == 0.0_dp ) then
                if ( b == 0.0_dp ) then
                    if (three_QS_verbose) print *, "Error: Both a and b are zero. No solution."
                    error_code = error_code + 1
                    return
                else
                    root1 = -c / b
                    root2 = root1
                    return
                end if
            end if

            discriminant = b**2 - 4.0_dp*a*c
            if (discriminant < 0.0_dp) then
                if (three_QS_verbose) print *, "Error: Discriminant is negative. No real roots."
                error_code = error_code + 1
                return
            end if

            ! Solve the quadratic equation ax^2 + bx + c = 0
            ! to avoid numerical instability, we use a method that minimizes loss of significance
            if ( b > 0.0_dp ) then
                root1 = (-b - sqrt(discriminant)) / (2.0_dp * a)
                root2 = c / (a * root1)
            else if ( b < 0.0_dp ) then
                root1 = (-b + sqrt(discriminant)) / (2.0_dp * a)
                root2 = c / (a * root1)
            else 
                root1 = sqrt(-c / a)
                root2 = -root1
            end if
        end subroutine solve_two_power_equation

        !---------------------------------------------------------------------------
        ! Determine the d_neck grid (15 values) for fixed (Q2, alpha_g, eps_f1, eps_f2).
        !   1. scan sigma2 = -10^t (t = -3 ... 2, log spaced, n_scan points). For each
        !      sigma2, sigma1 is solved by 1D Newton so that Q2 is reproduced
        !      (warm start from the previous sigma2).
        !   2. d is monotonic in sigma2, so d_max = d at the valid point closest to
        !      sigma2 = 0-, and d_min = d at the most negative valid sigma2. If the
        !      shape becomes invalid on the way (e.g. a3^2 < 0 for sigma1 > sigma1t),
        !      the boundary is refined by bisection.
        !   3. d_neck(1:15) = equally spaced values from d_max to d_min.
        ! Optional outputs sigma1_out, sigma2_out are (sigma1, sigma2) for each d_neck(j),
        ! linearly interpolated from the scan table, usable as starting values.
        ! error_code /= 0 if no valid shape exists for this (Q2, alpha_g, eps_f1, eps_f2).
        !---------------------------------------------------------------------------
        subroutine initialize_three_QS(this, Q2, alpha_g, eps_f1, eps_f2, d_neck, nucleus, error_code, &
            sigma1_out, sigma2_out)
            implicit none
            class(three_QS_calculation), intent(inout) :: this
            real(dp), intent(in) :: Q2, alpha_g, eps_f1, eps_f2
            real(dp), intent(inout) :: d_neck(15)
            type(nucleus_property), intent(in) :: nucleus
            integer, intent(inout) :: error_code
            real(dp), intent(out), optional :: sigma1_out(15), sigma2_out(15)
            integer, parameter :: n_scan = 30, n_d = 15
            real(dp), parameter :: t_min = -3.0_dp, t_max = 2.0_dp
            integer :: i, j, k, i_first, i_last, ierr, n_valid
            real(dp) :: sigma2(n_scan), sigma1_scan(n_scan), d_scan(n_scan)
            logical :: valid(n_scan)
            real(dp) :: s1, s1_guess, d, s2_lo, s2_hi, s2_mid, s1_lo, s1_mid, d_lo, d_mid
            real(dp) :: d_max, d_min, w
            ! table used for interpolation (valid points only, d decreasing)
            real(dp) :: tab_d(n_scan + 1), tab_s1(n_scan + 1), tab_s2(n_scan + 1)

            error_code = 0
            ! Initialize the three_QS_calculation object with the given parameters
            this%Q2 = Q2
            this%alpha_g = alpha_g
            this%eps_f1 = eps_f1
            this%eps_f2 = eps_f2
            call this%calculate_easily_determine_parameters()

            ! sigma2 = -10^t, t = t_min ... t_max logarithmically spaced (-1e-3 ... -100)
            do i = 1, n_scan
                sigma2(i) = -10.0_dp**(t_min + (t_max - t_min) * real(i - 1, dp) / real(n_scan - 1, dp))
            end do

            ! 1. scan
            valid(:) = .false.
            sigma1_scan(:) = 0.0_dp
            d_scan(:) = 0.0_dp
            s1_guess = this%sigma_1t
            do i = 1, n_scan
                call solve_sigma1_for_Q2(this, nucleus, sigma2(i), s1_guess, s1, d, ierr)
                if (ierr == 0) then
                    valid(i) = .true.
                    sigma1_scan(i) = s1
                    d_scan(i) = d
                    s1_guess = s1      ! warm start for the next sigma2
                end if
            end do

            n_valid = count(valid)
            if (n_valid == 0) then
                if (three_QS_verbose) print *, "initialize_three_QS: no valid shape for this (Q2, alpha_g, eps_f1, eps_f2)."
                error_code = 1
                return
            end if

            ! valid points closest to sigma2 = 0- (d_max) and most negative (d_min)
            i_first = 0
            do i = 1, n_scan
                if (valid(i)) then
                    i_first = i
                    exit
                end if
            end do
            i_last = i_first
            do i = i_first + 1, n_scan
                if (.not. valid(i)) exit
                i_last = i
            end do

            k = 0
            do i = i_first, i_last
                k = k + 1
                tab_d(k) = d_scan(i)
                tab_s1(k) = sigma1_scan(i)
                tab_s2(k) = sigma2(i)
            end do

            ! 2. refine the lower boundary by bisection if the shape becomes invalid there
            if (i_last < n_scan) then
                s2_hi = sigma2(i_last)          ! valid
                s2_lo = sigma2(i_last + 1)      ! invalid
                s1_lo = sigma1_scan(i_last)
                d_lo = d_scan(i_last)
                do j = 1, 40
                    s2_mid = 0.5_dp * (s2_lo + s2_hi)
                    call solve_sigma1_for_Q2(this, nucleus, s2_mid, s1_lo, s1_mid, d_mid, ierr)
                    if (ierr == 0) then
                        s2_hi = s2_mid
                        s1_lo = s1_mid
                        d_lo = d_mid
                    else
                        s2_lo = s2_mid
                    end if
                    if (abs(s2_hi - s2_lo) < 1.0e-8_dp * max(1.0_dp, abs(s2_hi))) exit
                end do
                k = k + 1
                tab_d(k) = d_lo
                tab_s1(k) = s1_lo
                tab_s2(k) = s2_hi
            end if

            d_max = tab_d(1)
            d_min = tab_d(k)
            if (d_max < d_min) then
                if (three_QS_verbose) print *, "initialize_three_QS: d is not decreasing with sigma2. Check the shape."
                error_code = 1
                return
            end if

            ! 3. equally spaced d_neck values from d_max to d_min
            do j = 1, n_d
                d_neck(j) = d_max - (d_max - d_min) * real(j - 1, dp) / real(n_d - 1, dp)
            end do

            ! optional starting values (sigma1, sigma2) for each d_neck(j)
            if (present(sigma1_out) .or. present(sigma2_out)) then
                do j = 1, n_d
                    if (k == 1) then
                        i = 1
                        w = 0.0_dp
                    else
                        i = 1
                        do while (i < k - 1 .and. tab_d(i + 1) > d_neck(j))
                            i = i + 1
                        end do
                        if (abs(tab_d(i) - tab_d(i + 1)) > 0.0_dp) then
                            w = (tab_d(i) - d_neck(j)) / (tab_d(i) - tab_d(i + 1))
                        else
                            w = 0.0_dp
                        end if
                        w = min(max(w, 0.0_dp), 1.0_dp)
                    end if
                    if (present(sigma1_out)) then
                        if (k == 1) then
                            sigma1_out(j) = tab_s1(1)
                        else
                            sigma1_out(j) = (1.0_dp - w) * tab_s1(i) + w * tab_s1(i + 1)
                        end if
                    end if
                    if (present(sigma2_out)) then
                        if (k == 1) then
                            sigma2_out(j) = tab_s2(1)
                        else
                            sigma2_out(j) = (1.0_dp - w) * tab_s2(i) + w * tab_s2(i + 1)
                        end if
                    end if
                end do
            end if

        end subroutine initialize_three_QS

        !---------------------------------------------------------------------------
        ! For fixed sigma2, solve sigma1 by 1D Newton (finite-difference derivative)
        ! so that the calculated Q2 equals this%Q2. Returns sigma1 and d = 2 a3.
        ! ierr /= 0 if the shape is invalid or Newton does not converge.
        !---------------------------------------------------------------------------
        subroutine solve_sigma1_for_Q2(this, nucleus, sigma2, sigma1_guess, sigma1, d, ierr)
            implicit none
            class(three_QS_calculation), intent(inout) :: this
            type(nucleus_property), intent(in) :: nucleus
            real(dp), intent(in) :: sigma2, sigma1_guess
            real(dp), intent(out) :: sigma1, d
            integer, intent(out) :: ierr
            integer, parameter :: max_iter = 100
            real(dp), parameter :: tol = 1.0e-8_dp, h = 1.0e-6_dp
            real(dp) :: f0, f1, d0, d1, step
            integer :: iter, e0, e1

            ierr = 0
            sigma1 = sigma1_guess
            d = 0.0_dp
            do iter = 1, max_iter
                ! calculate_Q2_d_neck stores the shape in this% only when the
                ! arguments equal this%sigma_i(1:2), so set them first
                this%sigma_i(1) = sigma1
                this%sigma_i(2) = sigma2
                e0 = 0
                call this%calculate_Q2_d_neck(nucleus, sigma1, sigma2, f0, d0, e0)
                if (e0 /= 0) then
                    ierr = 1
                    return
                end if
                if (abs(f0) < tol) then
                    d = this%d_neck_cal
                    return
                end if
                e1 = 0
                call this%calculate_Q2_d_neck(nucleus, sigma1 + h, sigma2, f1, d1, e1)
                if (e1 /= 0 .or. f1 == f0) then
                    ierr = 1
                    return
                end if
                step = f0 * h / (f1 - f0)
                ! limit the step so that Newton does not jump far outside the valid region
                step = sign(min(abs(step), 0.5_dp), step)
                sigma1 = sigma1 - step
                if (sigma1 <= 0.0_dp) then
                    ierr = 1
                    return
                end if
            end do
            ierr = 1
        end subroutine solve_sigma1_for_Q2


end module three_QS_calculation_mod
