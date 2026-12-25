! find_tetra with the search-box grid (boole_grid_for_find_tetra) on the grid_kind 2 mesh of
! the AUG test equilibrium (MHD_EQUILIBRIA/g_file_for_test), cylindrical coordinates.
! The box index a = (R - amin)/delta_a + 1 is truncated toward zero, so a marker less than
! two boxes below amin gets a = 0. It must be reported as outside the domain
! (ind_tetr_out = -1) instead of addressing box 0, which lies outside entry_counter when
! b = c = 1 (bottom corner of the box grid).
! Usage: test_find_tetra_bounds_driver.x <MHD_EQUILIBRIA directory>
program test_find_tetra_bounds_driver
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use orbit_timestep_gorilla_mod, only: initialize_gorilla
    use gorilla_settings_mod, only: load_gorilla_inp
    use tetra_grid_settings_mod, only: load_tetra_grid_inp
    use tetra_grid_mod, only: verts_rphiz
    use tetra_physics_mod, only: mag_axis_R0, mag_axis_Z0
    use find_tetra_mod, only: find_tetra
    implicit none
    character(len=512) :: eqdir
    integer, parameter :: n1 = 30, n3 = 60
    real(dp), parameter :: s_min = 0.1_dp
    real(dp) :: r_min, r_max, z_min, z_max, delta_r
    logical :: ok

    call get_command_argument(1, eqdir)
    call copy_file(trim(eqdir)//'/g_file_for_test', 'g_file_for_test')
    call copy_file(trim(eqdir)//'/convex_wall_for_test.dat', 'convex_wall_for_test.dat')
    call write_inputs(1, 2, 0.0_dp)

    call load_tetra_grid_inp()
    call load_gorilla_inp()
    call initialize_gorilla()

    r_min = minval(verts_rphiz(1, :))
    r_max = maxval(verts_rphiz(1, :))
    z_min = minval(verts_rphiz(3, :))
    z_max = maxval(verts_rphiz(3, :))
    ! R box width of grid_for_find_tetra with a_factor = 1 (na = n1). The Z boxes are of
    ! similar height, so z_min + 0.01*delta_r lies in the lowest Z box (c = 1).
    delta_r = (r_max - r_min)/n1

    ok = .true.
    call expect_outside('a = 0, b = c = 1', r_min - 0.25_dp*delta_r, 1.0e-3_dp, z_min + 0.01_dp*delta_r)
    call expect_outside('a = 0, mid height', r_min - 1.5_dp*delta_r, 1.0e-3_dp, 0.5_dp*(z_min + z_max))
    call expect_inside('plasma interior', 0.5_dp*(mag_axis_R0 + r_max), 1.0e-3_dp, mag_axis_Z0)
    if (ok) then
        print *, 'PASS'
    else
        print *, 'FAIL: find_tetra lower-bound check'
        error stop 1
    end if

contains

    subroutine expect_outside(label, r, phi, z)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: r, phi, z
        real(dp) :: x(3)
        integer :: ind_tetr, iface
        x = [r, phi, z]
        call find_tetra(x, 0.5_dp, 0.5_dp, ind_tetr, iface)
        print '(a,a,a,i0)', '  ', label, ': ind_tetr = ', ind_tetr
        if (ind_tetr /= -1) ok = .false.
    end subroutine expect_outside

    subroutine expect_inside(label, r, phi, z)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: r, phi, z
        real(dp) :: x(3)
        integer :: ind_tetr, iface
        x = [r, phi, z]
        call find_tetra(x, 0.5_dp, 0.5_dp, ind_tetr, iface)
        print '(a,a,a,i0)', '  ', label, ': ind_tetr = ', ind_tetr
        if (ind_tetr <= 0) ok = .false.
    end subroutine expect_inside

    subroutine copy_file(src, dst)
        character(*), intent(in) :: src, dst
        character(len=1024) :: line
        integer :: iin, iout, ios
        open(newunit=iin, file=src, status='old', action='read')
        open(newunit=iout, file=dst, status='replace', action='write')
        do
            read(iin, '(a)', iostat=ios) line
            if (ios /= 0) exit
            write(iout, '(a)') trim(line)
        end do
        close(iin)
        close(iout)
    end subroutine copy_file

    subroutine write_inputs(coord_system, theta_geom_flux, clustering)
        integer, intent(in) :: coord_system, theta_geom_flux
        real(dp), intent(in) :: clustering
        integer :: iu
        open(newunit=iu, file='tetra_grid.inp', status='replace')
        write(iu, '(a)') '&TETRA_GRID_NML'
        write(iu, '(a,i0,a,i0,a)') ' grid_kind = 2, n1 = ', n1, ', n2 = 4, n3 = ', n3, ','
        write(iu, '(a,es12.4,a)') ' sfc_s_min = ', s_min, ','
        write(iu, '(a,i0,a)') ' theta_geom_flux = ', theta_geom_flux, ', theta0_at_xpoint = .true.,'
        if (clustering > 0.0_dp) write(iu, '(a,f6.3,a)') ' theta_xpoint_clustering = ', clustering, &
            ', theta_xpoint_clustering_width = 0.1,'
        write(iu, '(a)') " g_file_filename = 'g_file_for_test',"
        write(iu, '(a)') " convex_wall_filename = 'convex_wall_for_test.dat',"
        write(iu, '(a)') " netcdf_filename = 'none.nc',"
        write(iu, '(a)') ' boole_n_field_periods = .true., n_field_periods_manual = 1,'
        write(iu, '(a)') " boole_write_mesh_obj = .false., filename_mesh_rphiz = 'm.obj', filename_mesh_sthetaphi = 'm2.obj',"
        write(iu, '(a)') '/'
        close(iu)
        open(newunit=iu, file='gorilla.inp', status='replace')
        write(iu, '(a)') '&GORILLANML'
        write(iu, '(a,i0,a)') ' coord_system = ', coord_system, ', ispecies = 2,'
        write(iu, '(a)') ' eps_Phi = 0.0, boole_periodic_relocation = .true.,'
        write(iu, '(a)') ' ipusher = 2, boole_pusher_ode45 = .false., rel_err_ode45 = 1e-10,'
        write(iu, '(a)') ' boole_dt_dtau = .true., boole_newton_precalc = .false.,'
        write(iu, '(a)') ' poly_order = 2, i_precomp = 0, boole_guess = .true.,'
        write(iu, '(a)') ' i_time_tracing_option = 1, handover_processing_kind = 1,'
        write(iu, '(a)') ' boole_axi_noise_vector_pot = .false., axi_noise_eps_A = 0.0,'
        write(iu, '(a)') ' boole_axi_noise_elec_pot = .false., axi_noise_eps_Phi = 0.0,'
        write(iu, '(a)') ' boole_non_axi_noise_vector_pot = .false., non_axi_noise_eps_A = 0.0,'
        write(iu, '(a)') ' boole_pert_from_mephit = .false., boole_helical_pert = .false.,'
        write(iu, '(a)') ' helical_pert_eps_Aphi = 0.0, helical_pert_m_fourier = 0,'
        write(iu, '(a)') ' helical_pert_n_fourier = 0, boole_time_hamiltonian = .false.,'
        write(iu, '(a)') ' boole_gyrophase = .false., boole_vpar_int = .false.,'
        write(iu, '(a)') ' boole_vpar2_int = .false., boole_adaptive_time_steps = .false.,'
        write(iu, '(a)') ' desired_delta_energy = 1e-10, max_n_intermediate_steps = 10000,'
        write(iu, '(a)') ' boole_grid_for_find_tetra = .true., a_factor = 1, b_factor = 0,'
        write(iu, '(a)') ' c_factor = 0, boole_strong_electric_field = .false.,'
        write(iu, '(a)') " boole_save_electric = .false., er_profile_file = '',"
        write(iu, '(a)') " filename_electric_field = 'electric_field.dat',"
        write(iu, '(a)') " filename_electric_drift = 'electric_drift.dat',"
        write(iu, '(a)') " er_equil_mapping_file = './flux_functions.dat',"
        write(iu, '(a)') '/'
        close(iu)
        open(newunit=iu, file='field_divB0.inp', status='replace')
        write(iu, '(a)') '0'
        write(iu, '(a)') '1'
        write(iu, '(a)') '1.0'
        write(iu, '(a)') '72'
        write(iu, '(a)') '0.99'
        write(iu, '(a)') '4'
        write(iu, '(a)') "'see_tetra_grid_inp'"
        write(iu, '(a)') "'none'"
        write(iu, '(a)') "'see_tetra_grid_inp'"
        write(iu, '(a)') "'none'"
        write(iu, '(a)') '0'
        write(iu, '(a)') '0'
        write(iu, '(a)') '0'
        close(iu)
        open(newunit=iu, file='preload_for_SYNCH.inp', status='replace')
        write(iu, '(a)') '3600      nstep'
        write(iu, '(a)') '500       nlabel'
        write(iu, '(a)') '500       ntheta'
        write(iu, '(a)') '10000     nsurfmax'
        close(iu)
    end subroutine write_inputs

end program test_find_tetra_bounds_driver
