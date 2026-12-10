! B^varphi of vmec_field against VMEC's own bsupvmnc on MHD_EQUILIBRIA/netcdf_file_for_test.nc
! (signgs = -1), at theta = varphi = 0 on a half-grid surface. GORILLA works in cm and Gauss,
! so B^varphi [G/cm] = 100 bsupv [T/m].
! Usage: test_vmec_field_orientation_driver.x <source directory>
program test_vmec_field_orientation_driver
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf
    use tetra_grid_settings_mod, only: load_tetra_grid_inp, netcdf_filename
    use spline_vmec_data_mod, only: spline_vmec_data
    use splint_vmec_data_mod, only: vmec_field
    implicit none
    character(len=512) :: srcdir
    integer :: ncid, varid, dimid, ns, mnmax_nyq, j
    real(dp), allocatable :: bsupvmnc(:, :)
    real(dp) :: s, bsupv, A_theta, A_phi, dA_theta_ds, dA_phi_ds, aiota, sqg, alam, &
        dl_ds, dl_dt, dl_dp, B_vartheta, B_varphi, Bcov_r, Bcov_vartheta, Bcov_varphi

    call get_command_argument(1, srcdir)
    call execute_command_line('cp '//trim(srcdir)//'/INPUT/tetra_grid.inp . && mkdir -p MHD_EQUILIBRIA && cp ' &
        //trim(srcdir)//'/MHD_EQUILIBRIA/netcdf_file_for_test.nc MHD_EQUILIBRIA/')
    call load_tetra_grid_inp()
    call spline_vmec_data

    call check(nf90_open(trim(netcdf_filename), nf90_nowrite, ncid))
    call check(nf90_inq_dimid(ncid, 'radius', dimid))
    call check(nf90_inquire_dimension(ncid, dimid, len=ns))
    call check(nf90_inq_dimid(ncid, 'mn_mode_nyq', dimid))
    call check(nf90_inquire_dimension(ncid, dimid, len=mnmax_nyq))
    allocate(bsupvmnc(mnmax_nyq, ns))
    call check(nf90_inq_varid(ncid, 'bsupvmnc', varid))
    call check(nf90_get_var(ncid, varid, bsupvmnc))
    call check(nf90_close(ncid))

    j = ns/2
    s = (j - 1.5_dp)/(ns - 1)
    bsupv = sum(bsupvmnc(:, j))
    call vmec_field(s, 0.0_dp, 0.0_dp, A_theta, A_phi, dA_theta_ds, dA_phi_ds, aiota, sqg, alam, &
        dl_ds, dl_dt, dl_dp, B_vartheta, B_varphi, Bcov_r, Bcov_vartheta, Bcov_varphi)
    print '(a,es14.6,a,es14.6)', ' B^varphi/100 ', B_varphi/100.0_dp, ' VMEC bsupv ', bsupv
    if (abs(B_varphi/100.0_dp - bsupv) > 1.0e-2_dp*abs(bsupv)) then
        print *, 'FAIL: B^varphi differs from VMEC bsupv'
        error stop 1
    end if
    print *, 'PASS'

contains

    subroutine check(status)
        integer, intent(in) :: status
        if (status /= nf90_noerr) then
            print *, 'FAIL: ', trim(nf90_strerror(status))
            error stop 1
        end if
    end subroutine check

end program test_vmec_field_orientation_driver
