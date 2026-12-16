module vertex_data_mod
!
! Poloidal triangle mesh with field data at its vertices (grid_kind = 7).
! The netCDF file is written e.g. by PREPROCESSING/JOREK/jorek2gorilla.py.
! All quantities are in CGS units and right-handed cylindrical coordinates (R,phi,Z):
!   triangles(three,n_triangles)  one-based vertex indices
!   R, Z                          vertex positions [cm]
!   A_R, A_phi, A_Z               covariant vector potential [G cm, G cm^2, G cm]
!   B_R, B_phi, B_Z, Bmod         physical magnetic field [G]
!   Phi                           electrostatic potential [statV]
!   n, T_i, T_e                   density [cm^-3] and temperatures [eV]
!   mesh_label (optional)         label constant along the poloidal mesh lines, orients the prisms
!                                 (default: A_phi)
!   dn_dA_phi, dT_i_dA_phi,       flux-function gradients of n, T_i, T_e with respect to A_phi
!   dT_e_dA_phi (optional)        [cm^-3/(G cm^2), eV/(G cm^2)], e.g. from PREPROCESSING/JOREK/profile_gradients.py
!   n_src, T_i_src, T_e_src       tapered flux-function profiles defining the reference Maxwellian of the
!   (optional)                    delta-f source [cm^-3, eV] (profile_gradients.py)
!   E_par (optional)              parallel (inductive) electric field E.B/|B| [statV/cm], e.g. from a JOREK
!                                 snapshot (jorek_e_par.py); drives delta-f via vertex_data_e_par
!   u_ipar (optional)             parallel ion flow u_i.B/|B| [cm/s] (e.g. from an ion delta-f run); background
!                                 ion flow seen by electron markers via vertex_data_u_ipar
!   toroidal_mode(n_modes),       non-axisymmetric part of A and B (optional): with the variables above as n = 0 part,
!   A_R_cos, A_R_sin, ...         X(phi) = X + sum_n [X_cos(n) cos(n phi) + X_sin(n) sin(n phi)] at every vertex,
!   B_Z_cos, B_Z_sin              X = A_R, A_phi, A_Z, B_R, B_phi, B_Z. Bmod then follows from the summed B.
!                                 Profiles, E_par and u_ipar stay axisymmetric.
!
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf
!
    implicit none
    private
!
    integer, public, protected :: n_vertices_2d = 0
    integer, public, protected :: n_triangles_2d = 0
    integer, dimension(:,:), allocatable, public, protected :: triangles_2d
    real(dp), dimension(:), allocatable, public, protected :: R_2d, Z_2d
    real(dp), dimension(:), allocatable, public, protected :: A_R_2d, A_phi_2d, A_Z_2d
    real(dp), dimension(:), allocatable, public, protected :: B_R_2d, B_phi_2d, B_Z_2d, Bmod_2d
    real(dp), dimension(:), allocatable, public, protected :: Phi_2d, n_2d, T_i_2d, T_e_2d
    real(dp), dimension(:), allocatable, public, protected :: mesh_label_2d
    real(dp), dimension(:), allocatable, public, protected :: dn_dA_phi_2d, dT_i_dA_phi_2d, dT_e_dA_phi_2d
    logical, public, protected :: boole_profile_gradients = .false.
    real(dp), dimension(:), allocatable, public, protected :: n_src_2d, T_i_src_2d, T_e_src_2d
    logical, public, protected :: boole_source_profiles = .false.
    real(dp), dimension(:), allocatable, public, protected :: E_par_2d
    logical, public, protected :: boole_e_par = .false.
    real(dp), dimension(:), allocatable, public, protected :: u_ipar_2d
    logical, public, protected :: boole_u_ipar = .false.
    !Toroidal harmonics (n > 0): component (A_R, A_phi, A_Z, B_R, B_phi, B_Z), vertex, mode
    integer, public, protected :: n_modes_2d = 0
    integer, dimension(:), allocatable, public, protected :: toroidal_mode_2d
    real(dp), dimension(:,:,:), allocatable, protected :: harmonics_cos_2d, harmonics_sin_2d
    character(len=5), dimension(6), parameter :: harmonic_names = ['A_R  ', 'A_phi', 'A_Z  ', 'B_R  ', 'B_phi', 'B_Z  ']
!
    public :: load_vertex_data, vertex_data_rphiz, vertex_data_profiles, vertex_data_source_profiles, &
              vertex_data_e_par, vertex_data_u_ipar
!
contains
!
    subroutine load_vertex_data(filename)
!
        character(len=*), intent(in) :: filename
        integer :: ncid, varid, dimid
!
        call clear_vertex_data()
        call check_nc(nf90_open(trim(filename), nf90_nowrite, ncid), 'open '//trim(filename))
!
        call check_nc(nf90_inq_dimid(ncid, 'n_vertices', dimid), 'find dimension n_vertices')
        call check_nc(nf90_inquire_dimension(ncid, dimid, len=n_vertices_2d), 'read dimension n_vertices')
        call check_nc(nf90_inq_dimid(ncid, 'n_triangles', dimid), 'find dimension n_triangles')
        call check_nc(nf90_inquire_dimension(ncid, dimid, len=n_triangles_2d), 'read dimension n_triangles')
!
        allocate(triangles_2d(3, n_triangles_2d))
        call check_nc(nf90_inq_varid(ncid, 'triangles', varid), 'find variable triangles')
        call check_nc(nf90_get_var(ncid, varid, triangles_2d), 'read variable triangles')
!
        call read_vertex_variable(ncid, 'R', R_2d)
        call read_vertex_variable(ncid, 'Z', Z_2d)
        call read_vertex_variable(ncid, 'A_R', A_R_2d)
        call read_vertex_variable(ncid, 'A_phi', A_phi_2d)
        call read_vertex_variable(ncid, 'A_Z', A_Z_2d)
        call read_vertex_variable(ncid, 'B_R', B_R_2d)
        call read_vertex_variable(ncid, 'B_phi', B_phi_2d)
        call read_vertex_variable(ncid, 'B_Z', B_Z_2d)
        call read_vertex_variable(ncid, 'Bmod', Bmod_2d)
        call read_vertex_variable(ncid, 'Phi', Phi_2d)
        call read_vertex_variable(ncid, 'n', n_2d)
        call read_vertex_variable(ncid, 'T_i', T_i_2d)
        call read_vertex_variable(ncid, 'T_e', T_e_2d)
        if (nf90_inq_varid(ncid, 'mesh_label', varid) == nf90_noerr) then
            call read_vertex_variable(ncid, 'mesh_label', mesh_label_2d)
        else
            allocate(mesh_label_2d, source=A_phi_2d)
        end if
        boole_profile_gradients = (nf90_inq_varid(ncid, 'dn_dA_phi', varid) == nf90_noerr)
        if (boole_profile_gradients) then
            call read_vertex_variable(ncid, 'dn_dA_phi', dn_dA_phi_2d)
            call read_vertex_variable(ncid, 'dT_i_dA_phi', dT_i_dA_phi_2d)
            call read_vertex_variable(ncid, 'dT_e_dA_phi', dT_e_dA_phi_2d)
        end if
        boole_source_profiles = (nf90_inq_varid(ncid, 'n_src', varid) == nf90_noerr)
        if (boole_source_profiles) then
            call read_vertex_variable(ncid, 'n_src', n_src_2d)
            call read_vertex_variable(ncid, 'T_i_src', T_i_src_2d)
            call read_vertex_variable(ncid, 'T_e_src', T_e_src_2d)
        end if
        boole_e_par = (nf90_inq_varid(ncid, 'E_par', varid) == nf90_noerr)
        if (boole_e_par) call read_vertex_variable(ncid, 'E_par', E_par_2d)
        boole_u_ipar = (nf90_inq_varid(ncid, 'u_ipar', varid) == nf90_noerr)
        if (boole_u_ipar) call read_vertex_variable(ncid, 'u_ipar', u_ipar_2d)
        call read_harmonics(ncid)
!
        call check_nc(nf90_close(ncid), 'close '//trim(filename))
!
        if (minval(triangles_2d) < 1 .or. maxval(triangles_2d) > n_vertices_2d) then
            error stop 'vertex_data_mod: triangle vertex index out of range'
        end if
        if (minval(R_2d) <= 0.0_dp) error stop 'vertex_data_mod: vertex with R <= 0'
!
        print *, 'Vertex data: loaded ', n_vertices_2d, ' vertices and ', n_triangles_2d, &
                 ' triangles from ', trim(filename)
        if (n_modes_2d > 0) print *, 'Vertex data: 3D field with toroidal modes n = ', toroidal_mode_2d
!
    end subroutine load_vertex_data
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine vertex_data_rphiz(iv_2d, phi, A_r, A_phi, A_z, B_r, B_phi, B_z, bmod, phi_elec)
!
        ! Field data of 2D vertex iv_2d at the toroidal angle phi (only used if the file has toroidal harmonics).
        ! Same output convention as vector_potential_rphiz: B_phi is the covariant component R*B_phi.
!
        integer, intent(in) :: iv_2d
        real(dp), intent(in) :: phi
        real(dp), intent(out) :: A_r, A_phi, A_z, B_r, B_phi, B_z, bmod, phi_elec
        real(dp) :: added(6)
        integer :: m
!
        A_r = A_R_2d(iv_2d)
        A_phi = A_phi_2d(iv_2d)
        A_z = A_Z_2d(iv_2d)
        B_r = B_R_2d(iv_2d)
        B_phi = B_phi_2d(iv_2d)*R_2d(iv_2d)
        B_z = B_Z_2d(iv_2d)
        bmod = Bmod_2d(iv_2d)
        phi_elec = Phi_2d(iv_2d)
!
        if (n_modes_2d == 0) return
!
        added = 0.0_dp
        do m = 1, n_modes_2d
            added = added + harmonics_cos_2d(:, iv_2d, m)*cos(toroidal_mode_2d(m)*phi) &
                          + harmonics_sin_2d(:, iv_2d, m)*sin(toroidal_mode_2d(m)*phi)
        end do
        A_r = A_r + added(1)
        A_phi = A_phi + added(2)
        A_z = A_z + added(3)
        B_r = B_r + added(4)
        B_phi = B_phi + added(5)*R_2d(iv_2d)
        B_z = B_z + added(6)
        bmod = sqrt(B_r**2 + (B_phi/R_2d(iv_2d))**2 + B_z**2)
!
    end subroutine vertex_data_rphiz
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine vertex_data_profiles(ind_tetr, r, z, dens, temp_i, temp_e, ddens, dtemp_i, dtemp_e)
!
        ! Density [cm^-3] and temperatures [eV] at (r,z) inside tetrahedron ind_tetr, linearly
        ! interpolated over the triangle of the prism the tetrahedron belongs to (exact for the
        ! axisymmetric vertex data). Relies on the tetrahedron ordering of calc_mesh_from_triangles:
        ! three tetrahedra per prism, prisms in the order of the triangles, slice after slice.
        ! Optionally also their derivatives with respect to A_phi (requires the gradient variables).
!
        integer, intent(in) :: ind_tetr
        real(dp), intent(in) :: r, z
        real(dp), intent(out) :: dens, temp_i, temp_e
        real(dp), intent(out), optional :: ddens, dtemp_i, dtemp_e
        integer :: i_triangle, k1, k2, k3
        real(dp) :: det, l1, l2, l3
!
        if (n_triangles_2d == 0) error stop 'vertex_data_profiles: no vertex data loaded (grid_kind = 7 required)'
!
        i_triangle = mod((ind_tetr-1)/3, n_triangles_2d) + 1
        k1 = triangles_2d(1, i_triangle)
        k2 = triangles_2d(2, i_triangle)
        k3 = triangles_2d(3, i_triangle)
!
        det = (R_2d(k2)-R_2d(k1))*(Z_2d(k3)-Z_2d(k1)) - (R_2d(k3)-R_2d(k1))*(Z_2d(k2)-Z_2d(k1))
        l2 = ((r-R_2d(k1))*(Z_2d(k3)-Z_2d(k1)) - (R_2d(k3)-R_2d(k1))*(z-Z_2d(k1)))/det
        l3 = ((R_2d(k2)-R_2d(k1))*(z-Z_2d(k1)) - (r-R_2d(k1))*(Z_2d(k2)-Z_2d(k1)))/det
        l1 = 1.0_dp - l2 - l3
!
        dens = l1*n_2d(k1) + l2*n_2d(k2) + l3*n_2d(k3)
        temp_i = l1*T_i_2d(k1) + l2*T_i_2d(k2) + l3*T_i_2d(k3)
        temp_e = l1*T_e_2d(k1) + l2*T_e_2d(k2) + l3*T_e_2d(k3)
!
        if (present(ddens) .or. present(dtemp_i) .or. present(dtemp_e)) then
            if (.not. boole_profile_gradients) error stop &
                'vertex_data_profiles: vertex data file has no dn_dA_phi, dT_i_dA_phi, dT_e_dA_phi'
            if (present(ddens)) ddens = l1*dn_dA_phi_2d(k1) + l2*dn_dA_phi_2d(k2) + l3*dn_dA_phi_2d(k3)
            if (present(dtemp_i)) dtemp_i = l1*dT_i_dA_phi_2d(k1) + l2*dT_i_dA_phi_2d(k2) + l3*dT_i_dA_phi_2d(k3)
            if (present(dtemp_e)) dtemp_e = l1*dT_e_dA_phi_2d(k1) + l2*dT_e_dA_phi_2d(k2) + l3*dT_e_dA_phi_2d(k3)
        end if
!
    end subroutine vertex_data_profiles
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine vertex_data_source_profiles(ind_tetr, r, z, dens, temp_i, temp_e)
!
        ! Source profiles n_src, T_i_src, T_e_src, interpolated linearly (barycentric) on the 2D triangle of
        ! tetrahedron ind_tetr like vertex_data_profiles (continuous across faces).
!
        integer, intent(in) :: ind_tetr
        real(dp), intent(in) :: r, z
        real(dp), intent(out) :: dens, temp_i, temp_e
        integer :: i_triangle, k1, k2, k3
        real(dp) :: det, l1, l2, l3
!
        if (.not. boole_source_profiles) error stop &
            'vertex_data_source_profiles: vertex data file has no n_src, T_i_src, T_e_src (run profile_gradients.py)'
        i_triangle = mod((ind_tetr-1)/3, n_triangles_2d) + 1
        k1 = triangles_2d(1, i_triangle)
        k2 = triangles_2d(2, i_triangle)
        k3 = triangles_2d(3, i_triangle)
        det = (R_2d(k2)-R_2d(k1))*(Z_2d(k3)-Z_2d(k1)) - (R_2d(k3)-R_2d(k1))*(Z_2d(k2)-Z_2d(k1))
        l2 = ((r-R_2d(k1))*(Z_2d(k3)-Z_2d(k1)) - (R_2d(k3)-R_2d(k1))*(z-Z_2d(k1)))/det
        l3 = ((R_2d(k2)-R_2d(k1))*(z-Z_2d(k1)) - (r-R_2d(k1))*(Z_2d(k2)-Z_2d(k1)))/det
        l1 = 1.0_dp - l2 - l3
        dens = l1*n_src_2d(k1) + l2*n_src_2d(k2) + l3*n_src_2d(k3)
        temp_i = l1*T_i_src_2d(k1) + l2*T_i_src_2d(k2) + l3*T_i_src_2d(k3)
        temp_e = l1*T_e_src_2d(k1) + l2*T_e_src_2d(k2) + l3*T_e_src_2d(k3)
!
    end subroutine vertex_data_source_profiles
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine vertex_data_e_par(ind_tetr, r, z, v_loop, scale_e_par, e_par)
!
        ! Parallel electric field [statV/cm] at (r,z) in tetrahedron ind_tetr (barycentric on its triangle):
        !   e_par = scale_e_par * E_par (file variable, if scale_e_par /= 0)
        !         + v_loop/(2 pi r) * B_phi/|B|   (uniform loop voltage v_loop [statV], toroidal E_phi)
        ! B_phi/|B| is interpolated from the vertices. Positive v_loop: E_phi along +phi (right-handed R,phi,Z).
!
        integer, intent(in) :: ind_tetr
        real(dp), intent(in) :: r, z, v_loop, scale_e_par
        real(dp), intent(out) :: e_par
        integer :: k(3)
        real(dp) :: l(3)
        real(dp), parameter :: twopi = 6.283185307179586_dp
!
        call triangle_weights(ind_tetr, r, z, k, l)
        e_par = 0.0_dp
        if (v_loop /= 0.0_dp) e_par = v_loop/(twopi*r) * sum(l*B_phi_2d(k)/Bmod_2d(k))
        if (scale_e_par /= 0.0_dp) then
            if (.not. boole_e_par) error stop 'vertex_data_e_par: vertex data file has no variable E_par'
            e_par = e_par + scale_e_par*sum(l*E_par_2d(k))
        end if
!
    end subroutine vertex_data_e_par
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine vertex_data_u_ipar(ind_tetr, r, z, scale_u_ipar, u_ipar)
!
        ! Parallel ion flow [cm/s] at (r,z) in tetrahedron ind_tetr: scale_u_ipar * u_ipar (file variable),
        ! barycentric on the triangle. Sign: along B.
!
        integer, intent(in) :: ind_tetr
        real(dp), intent(in) :: r, z, scale_u_ipar
        real(dp), intent(out) :: u_ipar
        integer :: k(3)
        real(dp) :: l(3)
!
        if (.not. boole_u_ipar) error stop 'vertex_data_u_ipar: vertex data file has no variable u_ipar'
        call triangle_weights(ind_tetr, r, z, k, l)
        u_ipar = scale_u_ipar*sum(l*u_ipar_2d(k))
!
    end subroutine vertex_data_u_ipar
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine triangle_weights(ind_tetr, r, z, k, l)
!
        ! vertex indices k and barycentric weights l of (r,z) on the 2D triangle of tetrahedron ind_tetr
!
        integer, intent(in) :: ind_tetr
        real(dp), intent(in) :: r, z
        integer, intent(out) :: k(3)
        real(dp), intent(out) :: l(3)
        integer :: i_triangle
        real(dp) :: det
!
        i_triangle = mod((ind_tetr-1)/3, n_triangles_2d) + 1
        k = triangles_2d(:, i_triangle)
        det = (R_2d(k(2))-R_2d(k(1)))*(Z_2d(k(3))-Z_2d(k(1))) - (R_2d(k(3))-R_2d(k(1)))*(Z_2d(k(2))-Z_2d(k(1)))
        l(2) = ((r-R_2d(k(1)))*(Z_2d(k(3))-Z_2d(k(1))) - (R_2d(k(3))-R_2d(k(1)))*(z-Z_2d(k(1))))/det
        l(3) = ((R_2d(k(2))-R_2d(k(1)))*(z-Z_2d(k(1))) - (r-R_2d(k(1)))*(Z_2d(k(2))-Z_2d(k(1))))/det
        l(1) = 1.0_dp - l(2) - l(3)
!
    end subroutine triangle_weights
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine read_vertex_variable(ncid, name, values)
!
        integer, intent(in) :: ncid
        character(len=*), intent(in) :: name
        real(dp), dimension(:), allocatable, intent(out) :: values
        integer :: varid
!
        allocate(values(n_vertices_2d))
        call check_nc(nf90_inq_varid(ncid, name, varid), 'find variable '//name)
        call check_nc(nf90_get_var(ncid, varid, values), 'read variable '//name)
!
    end subroutine read_vertex_variable
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine read_harmonics(ncid)
!
        ! Optional toroidal harmonics of A and B (3D field)
!
        integer, intent(in) :: ncid
        integer :: varid, dimid, i
        real(dp), dimension(:,:), allocatable :: values
!
        if (nf90_inq_varid(ncid, 'toroidal_mode', varid) /= nf90_noerr) return
        call check_nc(nf90_inq_dimid(ncid, 'n_modes', dimid), 'find dimension n_modes')
        call check_nc(nf90_inquire_dimension(ncid, dimid, len=n_modes_2d), 'read dimension n_modes')
        allocate(toroidal_mode_2d(n_modes_2d), values(n_vertices_2d, n_modes_2d))
        allocate(harmonics_cos_2d(6, n_vertices_2d, n_modes_2d), harmonics_sin_2d(6, n_vertices_2d, n_modes_2d))
        call check_nc(nf90_get_var(ncid, varid, toroidal_mode_2d), 'read variable toroidal_mode')
        if (minval(toroidal_mode_2d) < 1) error stop 'vertex_data_mod: toroidal_mode must be > 0'
        do i = 1, 6
            call check_nc(nf90_inq_varid(ncid, trim(harmonic_names(i))//'_cos', varid), &
                          'find variable '//trim(harmonic_names(i))//'_cos')
            call check_nc(nf90_get_var(ncid, varid, values), 'read variable '//trim(harmonic_names(i))//'_cos')
            harmonics_cos_2d(i, :, :) = values
            call check_nc(nf90_inq_varid(ncid, trim(harmonic_names(i))//'_sin', varid), &
                          'find variable '//trim(harmonic_names(i))//'_sin')
            call check_nc(nf90_get_var(ncid, varid, values), 'read variable '//trim(harmonic_names(i))//'_sin')
            harmonics_sin_2d(i, :, :) = values
        end do
!
    end subroutine read_harmonics
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine check_nc(status, operation)
!
        integer, intent(in) :: status
        character(len=*), intent(in) :: operation
!
        if (status /= nf90_noerr) then
            write(*, '(A)') trim(operation)//': '//trim(nf90_strerror(status))
            error stop 'vertex_data_mod: NetCDF error'
        end if
!
    end subroutine check_nc
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
    subroutine clear_vertex_data()
!
        if (allocated(triangles_2d)) deallocate(triangles_2d)
        if (allocated(R_2d)) deallocate(R_2d, Z_2d, A_R_2d, A_phi_2d, A_Z_2d, B_R_2d, B_phi_2d, &
                                        B_Z_2d, Bmod_2d, Phi_2d, n_2d, T_i_2d, T_e_2d, mesh_label_2d)
        if (allocated(dn_dA_phi_2d)) deallocate(dn_dA_phi_2d, dT_i_dA_phi_2d, dT_e_dA_phi_2d)
        boole_profile_gradients = .false.
        if (allocated(n_src_2d)) deallocate(n_src_2d, T_i_src_2d, T_e_src_2d)
        boole_source_profiles = .false.
        if (allocated(E_par_2d)) deallocate(E_par_2d)
        boole_e_par = .false.
        if (allocated(u_ipar_2d)) deallocate(u_ipar_2d)
        boole_u_ipar = .false.
        if (allocated(toroidal_mode_2d)) deallocate(toroidal_mode_2d, harmonics_cos_2d, harmonics_sin_2d)
        n_modes_2d = 0
        n_vertices_2d = 0
        n_triangles_2d = 0
!
    end subroutine clear_vertex_data
!
end module vertex_data_mod
