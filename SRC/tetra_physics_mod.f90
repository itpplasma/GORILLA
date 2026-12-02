!

  module tetra_physics_mod

    use, intrinsic :: iso_fortran_env, only: dp => real64
!
    implicit none
!---------------------------------------------------------------------------------------------------------
    type tetrahedron_physics
      sequence
      !Geometric properties (coordinates of the first vertex: tetra_x1)
      double precision :: dist_ref               ! normal distance of vertex1 to face1 * |n_1| <-- normal vector to face 1
      double precision, dimension(4)    :: dist_ref_vec
      double precision :: tetra_dist_ref         ! distance reference of a tetrahdron in unit length
      double precision, dimension(3,4) :: anorm  ! normals to faces pointing inwards
      !Field properties
      double precision, dimension(3)   :: curlA  ! $\epsilon^{ijk}\difp{A_k}{x^j}$ = vector a_4^i ("curl A")
      double precision :: bmod1                  ! module of B in the first vertex
      double precision :: Atheta1                ! theta-component of the vector potential A in the first vertex
      double precision :: Aphi1                  ! phi-component of the vector potential A in the first vertex
      double precision :: h1_1                   ! 1st component of the unit vector h in the first vertex
      double precision :: h2_1                   ! 2nd component of the unit vector h in the first vertex
      double precision :: h3_1                   ! 3rd component of the unit vector h in the first vertex
      double precision :: Phi1                   ! electrostatic potential in the first vertex
      double precision :: R1                     ! major radius in the first vertex
      double precision :: Z1                     ! Z in the first vertex
      double precision :: vE1_1                  ! 1st (covariant) component of drift velcoity v_E in the first vertex
      double precision :: vE2_1                  ! 2nd (covariant) component of drift velcoity v_E in the first vertex
      double precision :: vE3_1                  ! 3rd (covariant) component of drift velcoity v_E in the first vertex
      double precision :: v2Emod_1               ! module squared of drift velocity v_E in first vertex
      double precision :: Er_mod                 ! module of the electric field in r-direction (for tau_estimate in weak E-field case)
      double precision :: v_E_mod_average        ! averaged modulo of ExB drift over tetrahedron corners for tau_estimate in pusher
      double precision :: sqg1                   ! square root g (metric determinant) at the first vertex (ONLY for grid_kind = 3)
      double precision :: dt_dtau_const          ! Factor dt_dtau averaged of the four vertices
      double precision :: gBxcurlA               ! $\epsilon^{ijk}\difp{B}{x^i}\difp{A_k}{x^j}$ scalar
                                                 ! of "curl A" with gradient of B module
      double precision :: gPhixcurlA             ! $\epsilon^{ijk}\difp{Phi}{x^i}\difp{A_k}{x^j}$ scalar
                                                 ! of "curl A" with gradient of Phi
      double precision :: gv2EmodxcurlA          ! $\epsilon^{ijk}\difp{v2Emod}{x^i}\difp{A_k}{x^j}$ scalar
                                                 ! of "curl A" with gradient of v2Emod
      double precision :: gBxcurlvE              ! $\epsilon^{ijk}\difp{B}{x^i}\difp{vE_k}{x^j}$ scalar
                                                 ! of "curl vE" with gradient of B module
      double precision :: gPhixcurlvE            ! $\epsilon^{ijk}\difp{Phi}{x^i}\difp{vE_k}{x^j}$ scalar
                                                 ! of "curl vE" with gradient of Phi
      double precision :: gv2EmodxcurlvE          ! $\epsilon^{ijk}\difp{v2Emod}{x^i}\difp{vE_k}{x^j}$ scalar
                                                 ! of "curl vE" with gradient of v2Emod
      double precision :: spalpmat               ! alpha matrix element(4,4)= trace of the real space
                                                 ! part of matrix alpha (see below)
      double precision :: spbetmat               ! beta matrix element(4,4)= trace of the real space
                                                 ! part of matrix beta (see below)
      double precision :: spgammat               ! gamma matrix element(4,4)= trace of the real space
                                                 ! part of matrix gamma (see below)
      double precision, dimension(3)   :: gBxh1  ! $\epsilon^{ijk} \difp{B}{x^j} h_k$ - vector product
                                                 ! of gradient B module with $\bh$ in the first vertex
      double precision, dimension(3)   :: gPhixh1  ! $\epsilon^{ijk} \difp{Phi}{x^j} h_k$ - vector product
                                                 ! of gradient Phi with $\bh$ in the first vertex
      double precision, dimension(3)   :: gv2Emodxh1  ! $\epsilon^{ijk} \difp{v2Emod}{x^j} h_k$ - "vector product"
                                                 ! of gradient v2Emod with $\bh$ in the first vertex
      double precision, dimension(3)   :: gB     ! gradient of B module
      double precision, dimension(3)   :: gPhi   ! gradient of Phi
      double precision, dimension(3)   :: gR     ! gradient of R (major radius)
      double precision, dimension(3)   :: gZ     ! gradient of Z
      double precision, dimension(3)   :: gsqg   ! gradient of square root g (metric determinant) (ONLY for grid_kind = 3)
      double precision, dimension(3)   :: gAtheta! gradient of theta-component of the vector potential A
      double precision, dimension(3)   :: gAphi  ! gradient of phi-component of the vector potential A
      double precision, dimension(3)   :: gh1    ! gradient of the 1st component of the unit vector h
      double precision, dimension(3)   :: gh2    ! gradient of the 2nd component of the unit vector h
      double precision, dimension(3)   :: gh3    ! gradient of the 3rd component of the unit vector h
      double precision, dimension(3)   :: curlh  ! $\epsilon^{ijk}\difp{h_k}{x^j}$ = "curl" of $\bh$
      double precision, dimension(3)   :: gvE1   ! gradient of the 1st component of the drift velocity v_E
      double precision, dimension(3)   :: gvE2   ! gradient of the 2nd component of the drift velocity v_E
      double precision, dimension(3)   :: gvE3   ! gradient of the 3rd component of the drift velocity v_E
      double precision, dimension(3)   :: curlvE ! $\epsilon^{ijk}\difp{vE_k}{x^j}$ = "curl" of $\bvE$
      double precision, dimension(3)   :: gv2Emod! gradient of the modulo squared of drift velocity v_E
      !3DGeoInt properties
      double precision, dimension(3,3) :: alpmat ! real space part of matrix alpha (block from 1 to 3)
      double precision, dimension(3,3) :: betmat ! real space part of matrix beta (block from 1 to 3)
      double precision, dimension(3,3) :: gammat ! real space part of matrix gamma (block from 1 to 3) (strong electric fields)
      double precision, dimension(4)   :: acoef_pre    !Factor of acoef for analytical quadratic approximation
      double precision, dimension(4)   :: acoef_pre_strong_electric    !Additional term to add to acoef_pre in case of strong electric field mode 
! 
    end type tetrahedron_physics
!
    type(tetrahedron_physics), dimension(:),   allocatable, public, protected :: tetra_physics
!
!---------------------------------------------------------------------------------------------------------
!
    type tetrahedron_skew_coord
      sequence
!
      !Position exchange in between tetrahedra via Cartesian coorinates
      double precision, dimension(3,3,4) :: skew_coord_x1x2x3      !Matrix of skew coordinates for all four faces in (coord_system)-coordinates
      double precision, dimension(3,3,4) :: skew_coord_xyz         !Matrix of skew coordinates for all four faces in Cartesian coordinates
      double precision, dimension(3,3,4) :: inv_skew_coord_x1x2x3  !Inverse Matrix of skew coordinates for all four faces in (coord_system)-coordinates
      double precision, dimension(3,3,4) :: inv_skew_coord_xyz     !Inverse Matrix of skew coordinates for all four faces in Cartesian coordinates
      double precision, dimension(3,4)   :: skew_ref_x1x2x3        !Reference vertex for skew coordintes in (coord_system)-coordinates
      double precision, dimension(3,4)   :: skew_ref_xyz           !Reference vertex for skew coordintes in Cartesian coordinates
    end type tetrahedron_skew_coord
!
    type(tetrahedron_skew_coord), dimension(:),   allocatable, public, protected :: tetra_skew_coord
!
!---------------------------------------------------------------------------------------------------------
!
    type hamiltonian_time_type
        sequence
!
        double precision                :: h1_in_curlA               !Scalar product of $\bh$ in the first vertex with curl of $\bA$ - $(h_i)_0 \epsilon^{ijk}\difp{A_k}{x^j}$
        double precision                :: h1_in_curlh               !Scalar product of $\bh$ in the first vertex with curl of $\bh$ - $(h_i)_0 \epsilon^{ijk}\difp{A_k}{x^j}$
        double precision, dimension(3)  :: vec_mismatch_der          !Mismatch vector: $\difp{h_i}{x^l} \epsilon^{ijk} \difp{A_k}{x^j}
        double precision, dimension(3)  :: vec_parcurr_der           !Parallel current derivative vector: $\difp{h_i}{x^l} \epsilon^{ijk} \difp{h_k}{x^j}
        double precision :: dt_dtau_const_save                       ! Factor dt_dtau averaged of the four vertices
!
    end type hamiltonian_time_type
!
    type(hamiltonian_time_type), dimension(:), allocatable, public, protected :: hamiltonian_time
!
!---------------------------------------------------------------------------------------------------------
!
    double precision,public :: cm_over_e,particle_charge,particle_mass,mag_axis_R0,mag_axis_Z0
    real(dp), dimension(:), allocatable :: phi_elec
    integer, public, protected :: coord_system
    integer, public, protected :: sign_sqg
!
    ! Coordinates of the first vertex of every tetrahedron (stored for all tetrahedra).
    double precision, dimension(:,:), allocatable, public, protected :: tetra_x1
!
    ! Slice storage (gorilla_settings: boole_axisymmetric_storage). For an axisymmetric field
    ! the per-tetrahedron data of all toroidal slices are equal up to the first-vertex
    ! coordinates, so tetra_physics, tetra_physics_poly1 and hamiltonian_time keep one slice
    ! (ntetr_slice entries) and pind maps a tetrahedron index to its entry. Without slice
    ! storage pind is the identity and every tetrahedron has its own entry (ntetr_phys = ntetr).
    logical, public, protected :: boole_slice_storage = .false.
    integer, public, protected :: ntetr_phys = 0
    integer, public, protected :: ntetr_slice = 0
!
  contains
!
    pure elemental integer function pind(ind)
!
      integer, intent(in) :: ind
!
      if (boole_slice_storage) then
        pind = modulo(ind-1, ntetr_slice) + 1
      else
        pind = ind
      endif
!
    end function pind
!
    subroutine make_tetra_physics(coord_system_in,ipert_in,bmod_multiplier_in, boole_keep_phi_elec)
!
      use tetra_grid_mod, only: tetra_grid,verts_rphiz,verts_sthetaphi,verts_theta_vmec,ntetr,nvert, &
                                & set_verts_sthetaphi,verts_xyz
      use tetra_grid_settings_mod, only: grid_kind,grid_size,n_field_periods,n_extra_rings,R0_analytic_circ
      use constants, only: pi
      use field_mod, only: ipert
      use various_functions_mod, only: dmatinv3
      use gorilla_settings_mod, only: eps_Phi,handover_processing_kind, boole_axi_noise_vector_pot, &
            & boole_axi_noise_elec_pot, boole_non_axi_noise_vector_pot, &
            & axi_noise_eps_A, axi_noise_eps_Phi, non_axi_noise_eps_A, &
            & boole_strong_electric_field, boole_save_electric, boole_pert_from_mephit, boole_magnetic_drift, &
            & boole_axisymmetric_storage
      use tetra_grid_settings_mod, only: helical_pert_file_analytic_circ
      use strong_electric_field_mod, only: get_electric_field, save_electric_field, get_v_E, save_v_E
      use differentiate_mod, only: differentiate
      use splint_vmec_data_mod, only: splint_vmec_data
      use, intrinsic :: ieee_arithmetic, only: ieee_set_flag, ieee_invalid, ieee_overflow, &
                                              & ieee_divide_by_zero, ieee_get_flag
      use magdata_in_symfluxcoordinates_mod, only: magdata_in_symfluxcoord_ext
      use field_divB0_mod, only: field
!
      integer, intent(in) :: ipert_in,coord_system_in
      double precision, intent(in),optional :: bmod_multiplier_in
      logical, intent(in), optional :: boole_keep_phi_elec
      integer :: iv,i,j,k,l,ind_tetr,ierr
      integer :: nr,nphi,nz,navec,inp_label
      integer,dimension(4) :: vertex_indices
      double precision :: rnd_non_axi_noise_x1,rnd_non_axi_noise_x2,rnd_non_axi_noise_x3,bmod_multiplier,met_det
      double precision, dimension(4)   :: p_x1,p_x2,p_x3
      double precision, dimension(3) :: cur_comp1, cur_comp2, cur_comp3
      double precision, dimension(3) :: curCoordi
      double precision, dimension(:), allocatable   :: davec_dx1,davec_dx2,davec_dx3
      double precision, dimension(:,:),allocatable :: avec
      double precision, dimension(:),           allocatable :: A_x1,A_x2,A_x3
      double precision, dimension(:),           allocatable :: E_x1,E_x2,E_x3,v_E_x1,v_E_x2,v_E_x3,v2_E_mod
      double precision, dimension(:),           allocatable :: h_x1,h_x2,h_x3,bmod,sqg,dR_ds,dZ_ds
      double precision, dimension(:),           allocatable :: rnd_axi_noise
      double precision :: rrr,ppp,zzz,B_r,B_p,B_z,dBrdR,dBrdp,dBrdZ    &
                          ,dBpdR,dBpdp,dBpdZ,dBzdR,dBzdp,dBzdZ
      double precision :: s,theta,phi,A_phi,A_theta,dA_phi_ds,dA_theta_ds,aiota,       &
                          R,Z,alam,dR_ds1,dR_dt,dR_dp,dZ_ds1,dZ_dt,dZ_dp,dl_ds,dl_dt,dl_dp,q    
      double precision :: Bctrvr_vartheta,Bctrvr_varphi,Bcovar_vartheta,Bcovar_varphi
      double precision :: Bcovar_r,B_vartheta,B_varphi
      double precision :: psi_pol,dq_ds,sqrtg,dbmod_dtheta,dR_dtheta
      double precision :: dZ_dtheta,bmod1    
      double precision :: r_minor
!
      double precision, dimension(3) :: vec_h_1
      double precision, dimension(3,3) :: mat_gh
!
      double precision :: b_x1_added, b_x2_added, b_x3_added
      integer          :: triangle, n_fourier_modes
      complex, dimension(:,:), allocatable :: A_x1_mat, A_x2_mat, A_x3_mat, b_x1_mat, b_x2_mat, b_x3_mat
!
      !Slice storage: only for an axisymmetric analytic circular field (the verified case)
      boole_slice_storage = .false.
      ntetr_slice = ntetr
      if (boole_axisymmetric_storage) then
        if (grid_kind.ne.5) error stop 'boole_axisymmetric_storage requires grid_kind = 5'
        if (ipert_in.ne.0) error stop 'boole_axisymmetric_storage requires ipert = 0'
        if (len_trim(helical_pert_file_analytic_circ).gt.0) &
            & error stop 'boole_axisymmetric_storage requires no helical perturbation'
        if (boole_axi_noise_vector_pot.or.boole_axi_noise_elec_pot.or.boole_non_axi_noise_vector_pot) &
            & error stop 'boole_axisymmetric_storage requires no noise on the potentials'
        if (boole_pert_from_mephit) error stop 'boole_axisymmetric_storage requires no MEPHIT perturbation'
        if (handover_processing_kind.eq.2) error stop 'boole_axisymmetric_storage requires handover_processing_kind = 1'
        if (mod(ntetr,grid_size(2)).ne.0) error stop 'boole_axisymmetric_storage: ntetr is not a multiple of n2'
        boole_slice_storage = .true.
        ntetr_slice = ntetr/grid_size(2)
      endif
      ntetr_phys = ntetr_slice
!
      !Allocation of quantities dependent on number of vertices
      if (.not.allocated(tetra_physics)) allocate(tetra_physics(ntetr_phys))
      if (.not.allocated(tetra_x1)) allocate(tetra_x1(3,ntetr))
      allocate(A_x1(nvert),A_x2(nvert),A_x3(nvert))
      allocate(bmod(nvert),h_x1(nvert),h_x2(nvert),h_x3(nvert))
      if (.not.allocated(phi_elec)) allocate(phi_elec(nvert))
!
      !Hamiltonian time quantities
      if (.not.allocated(hamiltonian_time)) allocate(hamiltonian_time(ntetr_phys))
!
      if (.not.allocated(tetra_skew_coord)) then
        !Distinguish the Processing of particle handover to tetrahedron neighbour
        select case(handover_processing_kind)
            case(1) !Processing with special treatment of periodic boundaries and manipulation of periodic position values
                allocate(tetra_skew_coord(1)) !Dummy value for parallelization
            case(2) !Position exchange via Cartesian variables (skew_coordinates) - Necessary precomputation is included below
                allocate(tetra_skew_coord(ntetr))
        end select
      endif
!
      !Distinguish, in between EFIT and VMEC
      if(grid_kind.eq.3) then !VMEC
        allocate(sqg(nvert))
        navec = 11
      else !EFIT
        navec = 10
      endif
!
      !Strong electric fields and grid_kind=3 are mutually exclusive
      if(boole_strong_electric_field) then
        if(grid_kind.ne.3) then
            allocate(E_x1(nvert),E_x2(nvert),E_x3(nvert))
            allocate(v_E_x1(nvert),v_E_x2(nvert),v_E_x3(nvert),v2_E_mod(nvert))
            navec = navec + 4 !Adding v_E (3 components) and v2_E_mod to the quantities to be stored in the tetrahedrons
        else !if grid_kind = 3
            print *, 'Error: Wrong grid_kind - grid_kind=3 is not compatible with current implementation of strong electric fields.'
            stop
        endif
      endif !boole_strong_electric_field
!
      allocate(avec(4,navec))
      allocate(davec_dx1(navec),davec_dx2(navec),davec_dx3(navec))
!
      !Set ipert value in module according to ipert_in
      ipert = ipert_in
!
      !Set coord_system in module according to coord_system_in
      if( ((grid_kind.eq.1).or.(grid_kind.eq.4)).and.(coord_system_in.ne.1)) then
        print *, 'Error: Wrong coordinate system - Only RPhiZ-coordinates allowed for &
                 &rectangular or SOLEDGE3X_EIRENE grid.'
        stop
      elseif((grid_kind.eq.3).and.(coord_system_in.ne.2)) then
        print *, 'Error: Wrong coordinate system - Only (s,theta,phi)-coordinates are allowed for field aligned VMEC grid.'
        stop
      else
        coord_system = coord_system_in
      endif 
!
      if(coord_system.eq.2) then
        allocate(dR_ds(nvert))
        allocate(dZ_ds(nvert))
      endif
!
      !Manipulation of the axisymmetric electromagnetic field with noise
      ! - Check that noise is only added in the case of axisymmetric electromagnetic field
      ! - Precompute noise in the case of axisymmetric noise
      if(boole_axi_noise_vector_pot.or.boole_axi_noise_elec_pot.or.boole_non_axi_noise_vector_pot) then
            select case(grid_kind)
                case(1,2)
                    if(boole_axi_noise_vector_pot.or.boole_axi_noise_elec_pot) then
                        allocate(rnd_axi_noise(nvert/grid_size(2)))
                        call random_number(rnd_axi_noise)
                    endif
                case default
                    print *, 'Error: Manipulation of electromagnetic field with noise ONLY for axisymmetric configurations &
                                & of EFIT equilibrium.'
                    stop
            end select
      endif
!
      !Pre-processing for EFIT
!
      if( (grid_kind.eq.1).or.(grid_kind.eq.2).or.(grid_kind.eq.4).or.(grid_kind.eq.5) ) then
        !subroutine field must be called in order to realize perturbation according to ipert_in
        rrr=1.d0
        ppp=0.d0
        zzz=0.d0
!
        call field(rrr,ppp,zzz,B_r,B_p,B_z,dBrdR,dBrdp,dBrdZ,  &      !field must be called in order to obtain Rmin/Rmax and Zmin/Zmax values
                   & dBpdR,dBpdp,dBpdZ,dBzdR,dBzdp,dBzdZ)
      endif
                   
      !Optional input argument bmod_multiplier: Option to calculate magnetic field line (0th order drift orbits)
      if(present(bmod_multiplier_in)) then
        bmod_multiplier = bmod_multiplier_in
      else
        bmod_multiplier = 1.d0  !For normal conditions (drift orbits)
      endif
! 
      !Store cylindrical coordinates and bmod of magnetic axis
      select case(coord_system)
        case(1) !RphiZ --> Cylindrical coordinate system (then only used for safety margin calculation of tau_estimate)
            print *, 'Magnetic axis for cylindrical coordinates are NOT computed. Magnetic axis is HARD CODED!!!'
            select case(grid_kind)
                case(2)
                    mag_axis_R0 = 170.80689536175018d0
                    mag_axis_Z0 = 8.9514398817462517d0
                case(4)
                    mag_axis_R0 = 240.0d0
                    mag_axis_Z0 = 0.0d0
                case(5)
                    mag_axis_R0 = R0_analytic_circ
                    mag_axis_Z0 = 0.0d0
            end select
!
        case(2) !sthetaphi --> Symmetry flux coordinate system
            select case(grid_kind)
                case(2) !EFIT (axisymmetric data)
                    !inp_label - input switch: 1 for s and 2 for psi
                    inp_label = 1
                    call magdata_in_symfluxcoord_ext(inp_label,0.d0,psi_pol,2.706d0,q,dq_ds, &
                                         sqrtg,bmod1,dbmod_dtheta,mag_axis_R0,dR_ds1,dR_dtheta,       &
                                         mag_axis_Z0,dZ_ds1,dZ_dtheta)
                case(3) !VMEC (non-axisymmetric)
                    call splint_vmec_data(1.d-16,0.1d0,0.1d0,A_phi,A_theta,dA_phi_ds,dA_theta_ds,aiota, &
                                            mag_axis_R0,mag_axis_Z0,alam,dR_ds1,dR_dt,dR_dp,dZ_ds1,dZ_dt,dZ_dp,dl_ds,dl_dt,dl_dp)
!
                case(5) !analytic circular tokamak
                    mag_axis_R0 = R0_analytic_circ
                    mag_axis_Z0 = 0.0d0
!
            end select
      end select
!
      if (boole_pert_from_mephit) then
        allocate(A_x1_mat(grid_size(1)*grid_size(3),9)) !later on import these matrices from mephit
        allocate(A_x2_mat(grid_size(1)*grid_size(3),9))
        allocate(A_x3_mat(grid_size(1)*grid_size(3),9))
        allocate(b_x1_mat(grid_size(1)*grid_size(3),9))
        allocate(b_x2_mat(grid_size(1)*grid_size(3),9))
        allocate(b_x3_mat(grid_size(1)*grid_size(3),9))
        n_fourier_modes = size(A_x1_mat(1,:))
      endif
!
      !Get field quantities at vertices
      do iv = 1,nvert
!
        select case(coord_system)
          case(1) !RphiZ --> Cylindrical coordinate system
!
            call vector_potential_rphiz(verts_rphiz(1,iv),verts_rphiz(2,iv),verts_rphiz(3,iv),ipert_in,bmod_multiplier, &
                              & A_x1(iv),A_x2(iv),A_x3(iv),h_x1(iv),h_x2(iv),h_x3(iv),Bmod(iv))
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! add vector potential and magnetic field perturbations from Markus here !!!!!!!!!!!!!!!
            if (boole_pert_from_mephit) then
              k = int(iv/(grid_size(1)*grid_size(3)))
              triangle = mod((iv-1),(grid_size(1)*grid_size(3)))+1
!
              b_x1_added = 0
              b_x2_added = 0
              b_x3_added = 0
!
              ! add constant component
              A_x1(iv) = A_x1(iv) + real(A_x1_mat(triangle,1))
              A_x2(iv) = A_x2(iv) + real(A_x2_mat(triangle,1))
              A_x3(iv) = A_x3(iv) + real(A_x3_mat(triangle,1))
              b_x1_added = b_x1_added + real(b_x1_mat(triangle,1))
              b_x2_added = b_x2_added + real(b_x2_mat(triangle,1))
              b_x3_added = b_x3_added + real(b_x3_mat(triangle,1))

              !add other fourier modes
              do j = 1,n_fourier_modes-1
                  A_x1(iv) = A_x1(iv) + 2*real(A_x1_mat(triangle,j+1))*cos(2*pi*j*k/grid_size(2)) &
                                      - 2*aimag(A_x1_mat(triangle,j+1))*sin(2*pi*j*k/grid_size(2))
                  A_x2(iv) = A_x2(iv) + 2*real(A_x2_mat(triangle,j+1))*cos(2*pi*j*k/grid_size(2)) &
                                      - 2*aimag(A_x2_mat(triangle,j+1))*sin(2*pi*j*k/grid_size(2))
                  A_x3(iv) = A_x3(iv) + 2*real(A_x3_mat(triangle,j+1))*cos(2*pi*j*k/grid_size(2)) &
                                      - 2*aimag(A_x3_mat(triangle,j+1))*sin(2*pi*j*k/grid_size(2))
                  b_x1_added = b_x1_added + 2*real(b_x1_mat(triangle,j+1))*cos(2*pi*j*k/grid_size(2)) &
                                          - 2*aimag(b_x1_mat(triangle,j+1))*sin(2*pi*j*k/grid_size(2))
                  b_x2_added = b_x2_added + 2*real(b_x2_mat(triangle,j+1))*cos(2*pi*j*k/grid_size(2)) &
                                          - 2*aimag(b_x2_mat(triangle,j+1))*sin(2*pi*j*k/grid_size(2))
                  b_x3_added = b_x3_added + 2*real(b_x3_mat(triangle,j+1))*cos(2*pi*j*k/grid_size(2)) &
                                          - 2*aimag(b_x3_mat(triangle,j+1))*sin(2*pi*j*k/grid_size(2))
              enddo
!
              Bmod(iv) = sqrt((h_x1(iv)*Bmod(iv)+b_x1_added)**2+ &
                              ((h_x2(iv)*Bmod(iv)+b_x2_added)/verts_rphiz(1,iv))**2+ &
                              (h_x3(iv)*Bmod(iv)+b_x3_added)**2)
!
              h_x1(iv) = h_x1(iv) + b_x1_added/Bmod(iv)
              h_x2(iv) = h_x2(iv) + b_x2_added/Bmod(iv)
              h_x3(iv) = h_x3(iv) + b_x3_added/Bmod(iv)
              !what about b_mod_multiplier?
            endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          case(2) !sthetaphi --> Symmetry flux coordinate system
            select case(grid_kind)
              case(2) !EFIT (axisymmetric data)
                call vector_potential_sthetaphi(verts_sthetaphi(1,iv),verts_sthetaphi(2,iv),verts_sthetaphi(3,iv),&
                                & ipert_in,bmod_multiplier,A_x1(iv),A_x2(iv),A_x3(iv),h_x1(iv),h_x2(iv),h_x3(iv),&
                                & Bmod(iv),q,dR_ds(iv),dZ_ds(iv))
!
              case(3) !VMEC (non-axisymmetric)
                !Read VMEC
                call vector_potential_sthetaphi_vmec(verts_sthetaphi(1,iv),verts_theta_vmec(iv),verts_sthetaphi(3,iv), &
                                  & ipert_in,bmod_multiplier,A_x1(iv),A_x2(iv),A_x3(iv),h_x1(iv),h_x2(iv),h_x3(iv),Bmod(iv), &
                                  & sqg(iv),dR_ds(iv),dZ_ds(iv))
!
              case(5) !analytic circular tokamak
                call vector_potential_sthetaphi_circ(verts_sthetaphi(1,iv),verts_sthetaphi(2,iv),verts_sthetaphi(3,iv), &
                                  & ipert_in,bmod_multiplier,A_x1(iv),A_x2(iv),A_x3(iv),h_x1(iv),h_x2(iv),h_x3(iv), &
                                  & Bmod(iv),q,dR_ds(iv),dZ_ds(iv))
!
            end select
!
        end select
!
!
!
        !Optionally add axisymmetric noise to vector potential
        if(boole_axi_noise_vector_pot) then
            A_x1(iv) = A_x1(iv)+A_x1(iv)*axi_noise_eps_A*rnd_axi_noise(modulo(iv-1,(nvert/grid_size(2))) +1)
            A_x2(iv) = A_x2(iv)+A_x2(iv)*axi_noise_eps_A*rnd_axi_noise(modulo(iv-1,(nvert/grid_size(2))) +1)
            A_x3(iv) = A_x3(iv)+A_x3(iv)*axi_noise_eps_A*rnd_axi_noise(modulo(iv-1,(nvert/grid_size(2))) +1)
        endif

        !Optionally add non-axisymmetric noise to vector potential
        if(boole_non_axi_noise_vector_pot) then
            call random_number(rnd_non_axi_noise_x1)
            call random_number(rnd_non_axi_noise_x2)
            call random_number(rnd_non_axi_noise_x3)
            A_x1(iv) = A_x1(iv)+A_x1(iv)*non_axi_noise_eps_A*rnd_non_axi_noise_x1
            A_x2(iv) = A_x2(iv)+A_x2(iv)*non_axi_noise_eps_A*rnd_non_axi_noise_x2
            A_x3(iv) = A_x3(iv)+A_x3(iv)*non_axi_noise_eps_A*rnd_non_axi_noise_x3
        endif
!
        !Unit vector in the direction of the magnetic field
        h_x1(iv)=h_x1(iv)/Bmod(iv)
        h_x2(iv)=h_x2(iv)/Bmod(iv)
        h_x3(iv)=h_x3(iv)/Bmod(iv)
!
        !Optionally in case of strong electric fields for Soledge3X-EIRENE collaboration (only cylindrical coordinates) one needs
        !Electric field E at the vertices (wrapper get_electric_field with different ways to get the field)
        if(boole_strong_electric_field) then
            call get_electric_field(verts_rphiz(1,iv),verts_rphiz(2,iv),verts_rphiz(3,iv),E_x1(iv),E_x2(iv),E_x3(iv),phi_elec(iv))
            call get_v_E(verts_rphiz(1,iv),E_x1(iv),E_x2(iv),E_x3(iv),h_x1(iv),h_x2(iv),h_x3(iv),Bmod(iv), &
                                & v_E_x1(iv),v_E_x2(iv),v_E_x3(iv),v2_E_mod(iv))
        else
            !Electrostatic potential as a product of co-variant component of vector potential and a factor eps_Phi (gorilla.inp)
            if (present(boole_keep_phi_elec)) then
              if (boole_keep_phi_elec) then
                !Do nothing, phi_elec is set from outside and should not be overwritten
              else
                phi_elec(iv) = A_x2(iv)*eps_Phi
              endif
            else
              phi_elec(iv) = A_x2(iv)*eps_Phi
            endif
        endif
!
        !Optionally add axisymmetric noise to electrostatic potential
        if(boole_axi_noise_elec_pot) then
            phi_elec(iv) = phi_elec(iv)+phi_elec(iv)*axi_noise_eps_Phi*rnd_axi_noise(modulo(iv-1,(nvert/grid_size(2))) +1)
        endif
!
      enddo !iv (index vertex)
!
!Reading out the calculated electric field/drift velocity for testing/debugging/visualization purposes
if(boole_save_electric) call save_electric_field(E_x1,E_x2,E_x3)
if(boole_save_electric) call save_v_E(v_E_x1,v_E_x2,v_E_x3,v2_E_mod)
!
  !$OMP PARALLEL &
  !$OMP& DO DEFAULT(NONE) &
  !$OMP& SHARED(ntetr,tetra_grid,coord_system,verts_rphiz,grid_kind,verts_sthetaphi, &
  !$OMP& grid_size,A_x1,A_x2,A_x3,h_x1,h_x2,h_x3,Bmod,phi_elec,v_E_x1,v_E_x2,v_E_x3,v2_E_mod,boole_strong_electric_field, &
  !$OMP& handover_processing_kind,hamiltonian_time, &
  !$OMP& sqg,tetra_physics,tetra_skew_coord,navec,verts_xyz,mag_axis_R0,mag_axis_Z0,dR_ds,dZ_ds,n_field_periods, &
  !$OMP& tetra_x1,ntetr_phys) &
  !$OMP& PRIVATE(ind_tetr,i,j,k,l,iv,p_x1,p_x2,p_x3,A_phi,A_theta,dA_phi_ds, &
  !$OMP& dA_theta_ds,aiota,R,Z,alam,dR_ds1,dR_dt,dR_dp,dZ_ds1,dZ_dt,dZ_dp,dl_ds,dl_dt,dl_dp, &
  !$OMP& avec,cur_comp1,cur_comp2,cur_comp3,curCoordi,davec_dx1,davec_dx2,davec_dx3,met_det, &
  !$OMP& vertex_indices,ierr,r_minor,mat_gh,vec_h_1)
!
  do ind_tetr=1,ntetr_phys
!
    do i=1,4
      iv=tetra_grid(ind_tetr)%ind_knot(i)
!
      select case(coord_system)
        case(1) !R,Phi,Z --> Cylindrical coordinate system
          p_x1(i)=verts_rphiz(1,iv)
          p_x2(i)=verts_rphiz(2,iv)
          p_x3(i)=verts_rphiz(3,iv)
        case(2) !s,theta,phi --> Symmetry flux coordinate system
          select case(grid_kind)
            case(2) !EFIT (axisymmetric data)
              p_x1(i)=verts_sthetaphi(1,iv)
              p_x2(i)=verts_sthetaphi(2,iv)
              p_x3(i)=verts_sthetaphi(3,iv)
!
            case(3) !VMEC (non-axisymmetric)
              p_x1(i)=verts_sthetaphi(1,iv)
              p_x2(i)=verts_sthetaphi(2,iv)
              p_x3(i)=verts_sthetaphi(3,iv)
!
            case(5) !analytic circular tokamak
              p_x1(i)=verts_sthetaphi(1,iv)
              p_x2(i)=verts_sthetaphi(2,iv)
              p_x3(i)=verts_sthetaphi(3,iv)
!
          end select
      end select
      
!
      !Consider periodic boundary conditions
      select case(grid_kind)
        case(1) !rectangular grid
          !nothing to change
        case(2) !field-aligned grid EFIT
          select case(coord_system)
            case(1) !R,Phi,Z --> Cylindrical coordinate system
              if ((ind_tetr .ge. ntetr-ntetr/grid_size(2)+1) .and. (verts_rphiz(2,iv) .eq. 0.d0)) then
                p_x2(i) = 2.d0*pi
              endif
            case(2) !s,theta,phi --> Symmetry flux coordinate system
              if ((ind_tetr .ge. ntetr-ntetr/grid_size(2)+1) .and. (verts_sthetaphi(3,iv) .eq. 0.d0)) then !if(tetra in last phi_slice & phi .eq. 0)
                p_x3(i) = 2.d0*pi/n_field_periods
              endif
          end select
        case(3) !VMEC field-aligned grid in Symmetry flux coordinate system
          if ((ind_tetr .ge. ntetr-ntetr/grid_size(2)+1) .and. (verts_sthetaphi(3,iv) .eq. 0.d0)) then !if(tetra in last phi_slice & phi .eq. 0)
            p_x3(i) = 2.d0*pi/n_field_periods
          endif
        case(4) !SOLEDGE3X_EIRENE grid
                !R,Phi,Z --> Cylindrical coordinate system
                if ((ind_tetr .ge. ntetr-ntetr/grid_size(2)+1) .and. (verts_rphiz(2,iv) .eq. 0.d0)) then
                p_x2(i) = 2.d0*pi
                endif
!
        case(5) !analytic circular tokamak
          select case(coord_system)
            case(1) !R,Phi,Z: phi is p_x2
              if ((ind_tetr .ge. ntetr-ntetr/grid_size(2)+1) .and. (verts_rphiz(2,iv) .eq. 0.d0)) then
                p_x2(i) = 2.d0*pi
              endif
            case(2) !s,theta,phi: phi is p_x3
              if ((ind_tetr .ge. ntetr-ntetr/grid_size(2)+1) .and. (verts_sthetaphi(3,iv) .eq. 0.d0)) then
                p_x3(i) = 2.d0*pi/n_field_periods
              endif
          end select
!
      end select
!
      avec(i,1)=A_x1(iv)
      avec(i,2)=A_x2(iv)
      avec(i,3)=A_x3(iv)
      avec(i,4)=h_x1(iv)
      avec(i,5)=h_x2(iv)
      avec(i,6)=h_x3(iv)
      avec(i,7)=Bmod(iv)
      avec(i,8)=phi_elec(iv)
      avec(i,9)=verts_rphiz(1,iv) !major radius R
      avec(i,10)=verts_rphiz(3,iv) !Z
!      
      if(grid_kind.eq.3) avec(i,11)=sqg(iv)
!
      !Strong electric fields and grid_kind=3 are mutually exclusive 
      !(grid_kind=3 -> flux coordinates, strong E -> cylindrical coordinates)
      if(boole_strong_electric_field) then
        avec(i,11) = v_E_x1(iv)
        avec(i,12) = v_E_x2(iv)
        avec(i,13) = v_E_x3(iv)
        avec(i,14) = v2_E_mod(iv)
      endif
    enddo
!
    !At least one vertex lies on theta = 2pi, but reference point in verts-matrix is 0
    if(coord_system.eq.2) then
        do j = 1,4
            if( (p_x2(j).eq.0.d0) .and. any(p_x2.ge.pi)) then
                p_x2(j) = 2.d0*pi
            endif
        enddo
    endif
!
    ! Calculate geometric properties (x1,anorm,dist_ref)
    
       ! (1) Coordinates of first vertex within each tetrahedron
        tetra_x1(:,ind_tetr) = [p_x1(1),p_x2(1),p_x3(1)]
!
        ! (2.1) Major radius R of first vertex within each tetrahedron
        tetra_physics(pind(ind_tetr))%R1 = verts_rphiz(1,tetra_grid(ind_tetr)%ind_knot(1))
!
        ! (2.2) Z of first vertex within each tetrahedron
        tetra_physics(pind(ind_tetr))%Z1 = verts_rphiz(3,tetra_grid(ind_tetr)%ind_knot(1))
!
        ! (3) Normal vectors anorm (pointing inwards) and dist_ref
        do i=1,4 !Iterating over all 4 faces for which i want to calculate the normal vectors
!
          k = 0
          do j = 1,4
            if(j.eq.i) cycle
            k = k+1
            cur_comp1(k) = p_x1(j)
            cur_comp2(k) = p_x2(j)
            cur_comp3(k) = p_x3(j)
          enddo
!
          !calculate the vectors in the plane
          cur_comp1(1:2)=cur_comp1(1:2)-cur_comp1(3)
          cur_comp2(1:2)=cur_comp2(1:2)-cur_comp2(3)
          cur_comp3(1:2)=cur_comp3(1:2)-cur_comp3(3)
!
          !calculate the cross product of these 2 vectors
          tetra_physics(pind(ind_tetr))%anorm(1,i)=cur_comp2(1)*cur_comp3(2)-cur_comp2(2)*cur_comp3(1)
          tetra_physics(pind(ind_tetr))%anorm(2,i)=cur_comp3(1)*cur_comp1(2)-cur_comp3(2)*cur_comp1(1)
          tetra_physics(pind(ind_tetr))%anorm(3,i)=cur_comp1(1)*cur_comp2(2)-cur_comp1(2)*cur_comp2(1)
!
          !Coordinates of the current i-th vertex opposing the current face i
          curCoordi = [p_x1(i),p_x2(i),p_x3(i)]
!
          tetra_physics(pind(ind_tetr))%dist_ref_vec(i)                           &
                  =tetra_physics(pind(ind_tetr))%anorm(1,i)*(curCoordi(1)-cur_comp1(3)) &
                  +tetra_physics(pind(ind_tetr))%anorm(2,i)*(curCoordi(2)-cur_comp2(3)) &
                  +tetra_physics(pind(ind_tetr))%anorm(3,i)*(curCoordi(3)-cur_comp3(3))
          if(tetra_physics(pind(ind_tetr))%dist_ref_vec(i).lt.0.d0) then
            tetra_physics(pind(ind_tetr))%dist_ref_vec(i)=-tetra_physics(pind(ind_tetr))%dist_ref_vec(i)
            tetra_physics(pind(ind_tetr))%anorm(:,i)=-tetra_physics(pind(ind_tetr))%anorm(:,i)
          endif
!
        enddo
        !Hard coded 1st plane
        tetra_physics(pind(ind_tetr))%dist_ref = tetra_physics(pind(ind_tetr))%dist_ref_vec(1)
!
    !module of B in the first vertex:
    tetra_physics(pind(ind_tetr))%bmod1 = avec(1,7)
!
    !phi-component of the vector potential A in the first vertex
    select case(coord_system)
        case(1)
            tetra_physics(pind(ind_tetr))%Aphi1 = avec(1,2)
        case(2)
            tetra_physics(pind(ind_tetr))%Atheta1 = avec(1,2)
            tetra_physics(pind(ind_tetr))%Aphi1 = avec(1,3)
    end select
!
! 1st component of the unit vector h in the first vertex
    tetra_physics(pind(ind_tetr))%h1_1 = avec(1,4)
!
! 2nd component of the unit vector h in the first vertex
    tetra_physics(pind(ind_tetr))%h2_1 = avec(1,5)
!
! 3rd component of the unit vector h in the first vertex
    tetra_physics(pind(ind_tetr))%h3_1 = avec(1,6)
!
! Electrostatic Potential Phi in the first vertex:
    tetra_physics(pind(ind_tetr))%Phi1 = avec(1,8)
!
! Square root g in the first vertex:
    if(grid_kind.eq.3) tetra_physics(pind(ind_tetr))%sqg1 = avec(1,11)
!
! Components of the drift velocity v_E and modulo squared of drift veloctiy v_E in the first vertex (only if grid_kind =/= 3)
    if(boole_strong_electric_field) then
        tetra_physics(pind(ind_tetr))%vE1_1 = avec(1,11)
        tetra_physics(pind(ind_tetr))%vE2_1 = avec(1,12)
        tetra_physics(pind(ind_tetr))%vE3_1 = avec(1,13)
        tetra_physics(pind(ind_tetr))%v2Emod_1 = avec(1,14)
    endif !boole_strong_electric_field (origin quantities)
! 
! derivatives:
    call differentiate(p_x1,p_x2,p_x3,navec,avec,davec_dx1,davec_dx2,davec_dx3)
!
! "curl(A)" -  $\epsilon^{ijk}\difp{A_k}{x^j}$ :
    tetra_physics(pind(ind_tetr))%curlA(1) = davec_dx2(3)-davec_dx3(2)
    tetra_physics(pind(ind_tetr))%curlA(2) = davec_dx3(1)-davec_dx1(3)
    tetra_physics(pind(ind_tetr))%curlA(3) = davec_dx1(2)-davec_dx2(1)
!
! gradient of B times "curl(A)" - $\epsilon^{ijk}difp{B}{x^i}\difp{A_k}{x^j} :
    tetra_physics(pind(ind_tetr))%gBxcurlA = davec_dx1(7)*tetra_physics(pind(ind_tetr))%curlA(1) &
                             + davec_dx2(7)*tetra_physics(pind(ind_tetr))%curlA(2) &
                             + davec_dx3(7)*tetra_physics(pind(ind_tetr))%curlA(3)
!
! gradient of Phi times "curl(A)" - $\epsilon^{ijk}difp{Phi}{x^i}\difp{A_k}{x^j} :
    tetra_physics(pind(ind_tetr))%gPhixcurlA = davec_dx1(8)*tetra_physics(pind(ind_tetr))%curlA(1) &
                             + davec_dx2(8)*tetra_physics(pind(ind_tetr))%curlA(2) &
                             + davec_dx3(8)*tetra_physics(pind(ind_tetr))%curlA(3)
!
! gradient of B module - $\difp{B}{x^i} :
    tetra_physics(pind(ind_tetr))%gB(1) = davec_dx1(7)
    tetra_physics(pind(ind_tetr))%gB(2) = davec_dx2(7)
    tetra_physics(pind(ind_tetr))%gB(3) = davec_dx3(7)
!
! gradient of Phi - $\difp{Phi}{x^i} :
    tetra_physics(pind(ind_tetr))%gPhi(1) = davec_dx1(8)
    tetra_physics(pind(ind_tetr))%gPhi(2) = davec_dx2(8)
    tetra_physics(pind(ind_tetr))%gPhi(3) = davec_dx3(8)
!
! gradient of R - $\difp{R}{x^i} :
    tetra_physics(pind(ind_tetr))%gR(1) = davec_dx1(9)
    tetra_physics(pind(ind_tetr))%gR(2) = davec_dx2(9)
    tetra_physics(pind(ind_tetr))%gR(3) = davec_dx3(9)
!
! gradient of Z - $\difp{Z}{x^i} :
    tetra_physics(pind(ind_tetr))%gZ(1) = davec_dx1(10)
    tetra_physics(pind(ind_tetr))%gZ(2) = davec_dx2(10)
    tetra_physics(pind(ind_tetr))%gZ(3) = davec_dx3(10)
!
! gradient of sqrtg - $\difp{\sqrt(g)}{x^i} :
    if(grid_kind.eq.3) then
      tetra_physics(pind(ind_tetr))%gsqg(1) = davec_dx1(11)
      tetra_physics(pind(ind_tetr))%gsqg(2) = davec_dx2(11)
      tetra_physics(pind(ind_tetr))%gsqg(3) = davec_dx3(11)
    endif  
!
! gradient of Aphi - $\difp{Aphi}{x^i} :
    select case(coord_system)
        case(1)
            tetra_physics(pind(ind_tetr))%gAphi(1) = davec_dx1(2)
            tetra_physics(pind(ind_tetr))%gAphi(2) = davec_dx2(2)
            tetra_physics(pind(ind_tetr))%gAphi(3) = davec_dx3(2)
        case(2)
            tetra_physics(pind(ind_tetr))%gAtheta(1) = davec_dx1(2)
            tetra_physics(pind(ind_tetr))%gAtheta(2) = davec_dx2(2)
            tetra_physics(pind(ind_tetr))%gAtheta(3) = davec_dx3(2)
            tetra_physics(pind(ind_tetr))%gAphi(1) = davec_dx1(3)
            tetra_physics(pind(ind_tetr))%gAphi(2) = davec_dx2(3)
            tetra_physics(pind(ind_tetr))%gAphi(3) = davec_dx3(3)
    end select
!
! gradient of h1 - $\difp{h1}{x^i} :
    tetra_physics(pind(ind_tetr))%gh1(1) = davec_dx1(4)
    tetra_physics(pind(ind_tetr))%gh1(2) = davec_dx2(4)
    tetra_physics(pind(ind_tetr))%gh1(3) = davec_dx3(4)
!
! gradient of h2 - $\difp{h2}{x^i} :
    tetra_physics(pind(ind_tetr))%gh2(1) = davec_dx1(5)
    tetra_physics(pind(ind_tetr))%gh2(2) = davec_dx2(5)
    tetra_physics(pind(ind_tetr))%gh2(3) = davec_dx3(5)
!
! gradient of h3 - $\difp{h3}{x^i} :
    tetra_physics(pind(ind_tetr))%gh3(1) = davec_dx1(6)
    tetra_physics(pind(ind_tetr))%gh3(2) = davec_dx2(6)
    tetra_physics(pind(ind_tetr))%gh3(3) = davec_dx3(6)
!
    !Strong electric field quantities (mutually exclusive with grid_kind=3)
    if(boole_strong_electric_field) then
    ! gradient of vE1 - $\difp{vE1}{x^i}:
        tetra_physics(pind(ind_tetr))%gvE1(1) = davec_dx1(11)
        tetra_physics(pind(ind_tetr))%gvE1(2) = davec_dx2(11)
        tetra_physics(pind(ind_tetr))%gvE1(3) = davec_dx3(11)
    ! gradient of vE2 - $\difp{vE2}{x^i}:
        tetra_physics(pind(ind_tetr))%gvE2(1) = davec_dx1(12)
        tetra_physics(pind(ind_tetr))%gvE2(2) = davec_dx2(12)
        tetra_physics(pind(ind_tetr))%gvE2(3) = davec_dx3(12)
    ! gradient of vE3 - $\difp{vE3}{x^i}:
        tetra_physics(pind(ind_tetr))%gvE3(1) = davec_dx1(13)
        tetra_physics(pind(ind_tetr))%gvE3(2) = davec_dx2(13)
        tetra_physics(pind(ind_tetr))%gvE3(3) = davec_dx3(13)
    ! gradient of v2Emod - $\difp{v2Emod}{x^i}:
        tetra_physics(pind(ind_tetr))%gv2Emod(1) = davec_dx1(14)
        tetra_physics(pind(ind_tetr))%gv2Emod(2) = davec_dx2(14)
        tetra_physics(pind(ind_tetr))%gv2Emod(3) = davec_dx3(14)
    ! "curl(vE)" -  $\epsilon^{ijk}\difp{vE_k}{x^j}$ :
        tetra_physics(pind(ind_tetr))%curlvE(1) = davec_dx2(13)-davec_dx3(12)
        tetra_physics(pind(ind_tetr))%curlvE(2) = davec_dx3(11)-davec_dx1(13)
        tetra_physics(pind(ind_tetr))%curlvE(3) = davec_dx1(12)-davec_dx2(11)
    ! "vector product" of grad v2Emod times vector h in the first vertex:
        tetra_physics(pind(ind_tetr))%gv2Emodxh1(1) = davec_dx2(14)*avec(1,6)-davec_dx3(14)*avec(1,5)
        tetra_physics(pind(ind_tetr))%gv2Emodxh1(2) = davec_dx3(14)*avec(1,4)-davec_dx1(14)*avec(1,6)
        tetra_physics(pind(ind_tetr))%gv2Emodxh1(3) = davec_dx1(14)*avec(1,5)-davec_dx2(14)*avec(1,4)
    ! gradient of v2Emod times "curl(A)" - $\epsilon^{ijk}difp{v2Emod}{x^i}\difp{A_k}{x^j} :
        tetra_physics(pind(ind_tetr))%gv2EmodxcurlA = davec_dx1(14)*tetra_physics(pind(ind_tetr))%curlA(1) &
                                                + davec_dx2(14)*tetra_physics(pind(ind_tetr))%curlA(2) &
                                                + davec_dx3(14)*tetra_physics(pind(ind_tetr))%curlA(3)
    ! gradient of B times "curl(vE)" - $\epsilon^{ijk}difp{B}{x^i}\difp{vE_k}{x^j} :
        tetra_physics(pind(ind_tetr))%gBxcurlvE = davec_dx1(7)*tetra_physics(pind(ind_tetr))%curlvE(1) &
                                            + davec_dx2(7)*tetra_physics(pind(ind_tetr))%curlvE(2) &
                                            + davec_dx3(7)*tetra_physics(pind(ind_tetr))%curlvE(3)
    ! gradient of Phi times "curl(vE)" - $\epsilon^{ijk}difp{Phi}{x^i}\difp{vE_k}{x^j} :
        tetra_physics(pind(ind_tetr))%gPhixcurlvE = davec_dx1(8)*tetra_physics(pind(ind_tetr))%curlvE(1) &
                                            + davec_dx2(8)*tetra_physics(pind(ind_tetr))%curlvE(2) &
                                            + davec_dx3(8)*tetra_physics(pind(ind_tetr))%curlvE(3)
    ! gradient of v2Emod times "curl(vE)" - $\epsilon^{ijk}difp{v2Emod}{x^i}\difp{vE_k}{x^j} :
        tetra_physics(pind(ind_tetr))%gv2EmodxcurlvE = davec_dx1(14)*tetra_physics(pind(ind_tetr))%curlvE(1) &
                                                + davec_dx2(14)*tetra_physics(pind(ind_tetr))%curlvE(2) &
                                                + davec_dx3(14)*tetra_physics(pind(ind_tetr))%curlvE(3)
    endif !boole_strong_electric_field (differentiated quantities)
!
! "curl(h)" -  $\epsilon^{ijk}\difp{h_k}{x^j}$ :
    tetra_physics(pind(ind_tetr))%curlh(1) = davec_dx2(6)-davec_dx3(5)
    tetra_physics(pind(ind_tetr))%curlh(2) = davec_dx3(4)-davec_dx1(6)
    tetra_physics(pind(ind_tetr))%curlh(3) = davec_dx1(5)-davec_dx2(4)
!
! "vector product" of grad B times vector h in the first vertex:
    tetra_physics(pind(ind_tetr))%gBxh1(1) = davec_dx2(7)*avec(1,6)-davec_dx3(7)*avec(1,5)
    tetra_physics(pind(ind_tetr))%gBxh1(2) = davec_dx3(7)*avec(1,4)-davec_dx1(7)*avec(1,6)
    tetra_physics(pind(ind_tetr))%gBxh1(3) = davec_dx1(7)*avec(1,5)-davec_dx2(7)*avec(1,4)
!
! "vector product" of grad Phi times vector h in the first vertex:
    tetra_physics(pind(ind_tetr))%gPhixh1(1) = davec_dx2(8)*avec(1,6)-davec_dx3(8)*avec(1,5)
    tetra_physics(pind(ind_tetr))%gPhixh1(2) = davec_dx3(8)*avec(1,4)-davec_dx1(8)*avec(1,6)
    tetra_physics(pind(ind_tetr))%gPhixh1(3) = davec_dx1(8)*avec(1,5)-davec_dx2(8)*avec(1,4)
!
! real space part of matrix alpha:
    tetra_physics(pind(ind_tetr))%alpmat(1,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gB(1) &
                                + davec_dx2(7)*davec_dx1(6)-davec_dx3(7)*davec_dx1(5)
    tetra_physics(pind(ind_tetr))%alpmat(1,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gB(2) &
                                + davec_dx2(7)*davec_dx2(6)-davec_dx3(7)*davec_dx2(5)
    tetra_physics(pind(ind_tetr))%alpmat(1,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gB(3) &
                                + davec_dx2(7)*davec_dx3(6)-davec_dx3(7)*davec_dx3(5)
!
    tetra_physics(pind(ind_tetr))%alpmat(2,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gB(1) &
                                + davec_dx3(7)*davec_dx1(4)-davec_dx1(7)*davec_dx1(6)
    tetra_physics(pind(ind_tetr))%alpmat(2,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gB(2) &
                                + davec_dx3(7)*davec_dx2(4)-davec_dx1(7)*davec_dx2(6)
    tetra_physics(pind(ind_tetr))%alpmat(2,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gB(3) &
                                + davec_dx3(7)*davec_dx3(4)-davec_dx1(7)*davec_dx3(6)
!
    tetra_physics(pind(ind_tetr))%alpmat(3,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gB(1) &
                                + davec_dx1(7)*davec_dx1(5)-davec_dx2(7)*davec_dx1(4)
    tetra_physics(pind(ind_tetr))%alpmat(3,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gB(2) &
                                + davec_dx1(7)*davec_dx2(5)-davec_dx2(7)*davec_dx2(4)
    tetra_physics(pind(ind_tetr))%alpmat(3,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gB(3) &
                                + davec_dx1(7)*davec_dx3(5)-davec_dx2(7)*davec_dx3(4)
!
! real space part of matrix beta:
    tetra_physics(pind(ind_tetr))%betmat(1,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gPhi(1) &
                                + davec_dx2(8)*davec_dx1(6)-davec_dx3(8)*davec_dx1(5)
    tetra_physics(pind(ind_tetr))%betmat(1,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gPhi(2) &
                                + davec_dx2(8)*davec_dx2(6)-davec_dx3(8)*davec_dx2(5)
    tetra_physics(pind(ind_tetr))%betmat(1,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gPhi(3) &
                                + davec_dx2(8)*davec_dx3(6)-davec_dx3(8)*davec_dx3(5)
!
    tetra_physics(pind(ind_tetr))%betmat(2,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gPhi(1) &
                                + davec_dx3(8)*davec_dx1(4)-davec_dx1(8)*davec_dx1(6)
    tetra_physics(pind(ind_tetr))%betmat(2,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gPhi(2) &
                                + davec_dx3(8)*davec_dx2(4)-davec_dx1(8)*davec_dx2(6)
    tetra_physics(pind(ind_tetr))%betmat(2,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gPhi(3) &
                                + davec_dx3(8)*davec_dx3(4)-davec_dx1(8)*davec_dx3(6)
!
    tetra_physics(pind(ind_tetr))%betmat(3,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gPhi(1) &
                                + davec_dx1(8)*davec_dx1(5)-davec_dx2(8)*davec_dx1(4)
    tetra_physics(pind(ind_tetr))%betmat(3,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gPhi(2) &
                                + davec_dx1(8)*davec_dx2(5)-davec_dx2(8)*davec_dx2(4)
    tetra_physics(pind(ind_tetr))%betmat(3,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gPhi(3) &
                                + davec_dx1(8)*davec_dx3(5)-davec_dx2(8)*davec_dx3(4)
!
! trace of real space part of matrix alpha (element $\alpha^4_4$):
    tetra_physics(pind(ind_tetr))%spalpmat = tetra_physics(pind(ind_tetr))%alpmat(1,1) &
                             + tetra_physics(pind(ind_tetr))%alpmat(2,2) &
                             + tetra_physics(pind(ind_tetr))%alpmat(3,3)
!
! trace of real space part of matrix beta (element $\beta^4_4$):
    tetra_physics(pind(ind_tetr))%spbetmat = tetra_physics(pind(ind_tetr))%betmat(1,1) &
                             + tetra_physics(pind(ind_tetr))%betmat(2,2) &
                             + tetra_physics(pind(ind_tetr))%betmat(3,3)
!
    if(boole_strong_electric_field) then
        !
        ! real space part of matrix gamma (strong electric fields):
        tetra_physics(pind(ind_tetr))%gammat(1,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gv2Emod(1) &
                                    + davec_dx2(14)*davec_dx1(6)-davec_dx3(14)*davec_dx1(5)
        tetra_physics(pind(ind_tetr))%gammat(1,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gv2Emod(2) &
                                    + davec_dx2(14)*davec_dx2(6)-davec_dx3(14)*davec_dx2(5)
        tetra_physics(pind(ind_tetr))%gammat(1,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(1)*tetra_physics(pind(ind_tetr))%gv2Emod(3) &
                                    + davec_dx2(14)*davec_dx3(6)-davec_dx3(14)*davec_dx3(5)
        !
        tetra_physics(pind(ind_tetr))%gammat(2,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gv2Emod(1) &
                                    + davec_dx3(14)*davec_dx1(4)-davec_dx1(14)*davec_dx1(6)
        tetra_physics(pind(ind_tetr))%gammat(2,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gv2Emod(2) &
                                    + davec_dx3(14)*davec_dx2(4)-davec_dx1(14)*davec_dx2(6)
        tetra_physics(pind(ind_tetr))%gammat(2,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(2)*tetra_physics(pind(ind_tetr))%gv2Emod(3) &
                                    + davec_dx3(14)*davec_dx3(4)-davec_dx1(14)*davec_dx3(6)
        !
        tetra_physics(pind(ind_tetr))%gammat(3,1) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gv2Emod(1) &
                                    + davec_dx1(14)*davec_dx1(5)-davec_dx2(14)*davec_dx1(4)
        tetra_physics(pind(ind_tetr))%gammat(3,2) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gv2Emod(2) &
                                    + davec_dx1(14)*davec_dx2(5)-davec_dx2(14)*davec_dx2(4)
        tetra_physics(pind(ind_tetr))%gammat(3,3) = 2.d0*tetra_physics(pind(ind_tetr))%curlh(3)*tetra_physics(pind(ind_tetr))%gv2Emod(3) &
                                    + davec_dx1(14)*davec_dx3(5)-davec_dx2(14)*davec_dx3(4)
        ! trace of real space part of matrix beta (element $\beta^4_4$):
        tetra_physics(pind(ind_tetr))%spgammat = tetra_physics(pind(ind_tetr))%gammat(1,1) &
                                    + tetra_physics(pind(ind_tetr))%gammat(2,2) &
                                    + tetra_physics(pind(ind_tetr))%gammat(3,3)
    endif !boole_strong_electric_field (gamma matrix)
!
! precomputation of acef_pre for analytical quadratic approximation
    tetra_physics(pind(ind_tetr))%acoef_pre = matmul(tetra_physics(pind(ind_tetr))%curlA,tetra_physics(pind(ind_tetr))%anorm)
!
    if (boole_strong_electric_field) then
        ! Additional precomputed term for analytical quadratic approximation of RK4 pusher in case of strong electric field mode
        tetra_physics(pind(ind_tetr))%acoef_pre_strong_electric = matmul(tetra_physics(pind(ind_tetr))%curlvE,tetra_physics(pind(ind_tetr))%anorm) 
    endif
!
! Constant dt_dtau averaged over all 4 vertices of tetrahedron
    tetra_physics(pind(ind_tetr))%dt_dtau_const = 0.d0
    do j = 1,4
        ! Calculate metric_determinant dependening on coordinate system and vertex j
        select case(coord_system)
          case(1) !R,Phi,Z --> Cylindrical coordinate system
            met_det = p_x1(j)
          case(2) !s,theta,phi --> Symmetry flux coordinate system 
!
            select case(grid_kind)
              case(2) !EFIT -> Use linearized quantity
                met_det = metric_determinant(ind_tetr,[p_x1(j),p_x2(j),p_x3(j)])
!
              case(3) !VMEC
                met_det = avec(j,11)
!
              case(5) !analytic circular tokamak: same formula as EFIT with analytic psitor_max
                met_det = metric_determinant(ind_tetr,[p_x1(j),p_x2(j),p_x3(j)])
!
            end select
        end select
!    
        !dt_dtau = metric_determinant * bmod 
        tetra_physics(pind(ind_tetr))%dt_dtau_const = tetra_physics(pind(ind_tetr))%dt_dtau_const + met_det*  avec(j,7)
!
    enddo
    !Average over all 4 vertices
    tetra_physics(pind(ind_tetr))%dt_dtau_const = tetra_physics(pind(ind_tetr))%dt_dtau_const/4.d0
!
    !Getting quantities for ExB drift contribution to estimated passing time of orbit in the tetrahedron
    if (boole_strong_electric_field) then
        !In case of strong electric field mode one can acess ExB drift directly
        tetra_physics(pind(ind_tetr))%v_E_mod_average = 0.d0
        do j = 1,4
            iv=tetra_grid(ind_tetr)%ind_knot(j)
!                
            tetra_physics(pind(ind_tetr))%v_E_mod_average = tetra_physics(pind(ind_tetr))%v_E_mod_average + sqrt(v2_E_mod(iv))
        enddo
        tetra_physics(pind(ind_tetr))%v_E_mod_average = tetra_physics(pind(ind_tetr))%v_E_mod_average/4.d0
    else
        !Constant electric field modulus in r-direction averaged over all four vertices in case one has not ExB directly available
        tetra_physics(pind(ind_tetr))%Er_mod = 0.d0
        select case(coord_system)
            case(1) !R,Phi,Z --> Cylindrical coordinate system
                do j = 1,4
                    iv=tetra_grid(ind_tetr)%ind_knot(j)
!                
                    !Minor radius at the position of the vertex Sqrt((R-R0)^2 + (Z-Z0)^2)
                    r_minor = sqrt((avec(j,9)-mag_axis_R0)**2+(avec(j,10)-mag_axis_Z0)**2)
!
                    !Skip the projection onto the minor-radius direction at a vertex that
                    !sits exactly on the magnetic axis (r_minor=0): the radial direction is
                    !undefined there and the numerators vanish too, so 0/0 would otherwise
                    !raise an FP-invalid exception. The on-axis radial-E contribution is 0.
                    !(grid_kind=5 places a vertex on (R0,0) when the mesh is symmetric.)
                    if(r_minor > 0.d0) then
                      tetra_physics(pind(ind_tetr))%Er_mod = tetra_physics(pind(ind_tetr))%Er_mod + & !dPhi_dR*dR_dr + dPhi_dZ*dZ_dr
                                      & (tetra_physics(pind(ind_tetr))%gPhi(1) * (avec(j,9)-mag_axis_R0)/r_minor + &
                                      &  tetra_physics(pind(ind_tetr))%gPhi(3) * (avec(j,10)-mag_axis_Z0)/r_minor)
                    endif
                enddo
            case(2) !s,theta,phi --> Symmetry flux coordinate system 
                do j = 1,4
                    iv=tetra_grid(ind_tetr)%ind_knot(j)
                    tetra_physics(pind(ind_tetr))%Er_mod = tetra_physics(pind(ind_tetr))%Er_mod + & !dPhi_ds * ds_dr
                                    & tetra_physics(pind(ind_tetr))%gPhi(1) * &
                                    & sqrt((avec(j,9)-mag_axis_R0)**2+(avec(j,10)-mag_axis_Z0)**2) &
                                    & /((avec(j,9)-mag_axis_R0)*dR_ds(iv) + (avec(j,10)-mag_axis_Z0)*dZ_ds(iv))  
                enddo
        end select
        tetra_physics(pind(ind_tetr))%Er_mod = abs(tetra_physics(pind(ind_tetr))%Er_mod/4.d0)
    endif
!
! Tetrahedron reference distance in the first vertex
    tetra_physics(pind(ind_tetr))%tetra_dist_ref = 2.d0*pi/n_field_periods*tetra_physics(pind(ind_tetr))%R1/grid_size(2)
!
!
        !-------------------- Computation of tetrahedron-dependent constants for Hamiltonian time ------------------------------!
!
        !Vector $\bh$ in the first vertex
        vec_h_1 = [tetra_physics(pind(ind_tetr))%h1_1,tetra_physics(pind(ind_tetr))%h2_1,tetra_physics(pind(ind_tetr))%h3_1]
!
        !Matrix consisting of gradients of the components of h
        mat_gh(:,1) = tetra_physics(pind(ind_tetr))%gh1
        mat_gh(:,2) = tetra_physics(pind(ind_tetr))%gh2
        mat_gh(:,3) = tetra_physics(pind(ind_tetr))%gh3
!
        !See description in the allocation
        hamiltonian_time(pind(ind_tetr))%h1_in_curlA = sum(vec_h_1 * tetra_physics(pind(ind_tetr))%curlA)
!
        hamiltonian_time(pind(ind_tetr))%h1_in_curlh = sum(vec_h_1 * tetra_physics(pind(ind_tetr))%curlh)
!
        hamiltonian_time(pind(ind_tetr))%vec_mismatch_der = matmul(mat_gh,tetra_physics(pind(ind_tetr))%curlA)
!
        hamiltonian_time(pind(ind_tetr))%vec_parcurr_der = matmul(mat_gh,tetra_physics(pind(ind_tetr))%curlh)
!
!
        !-------------- Precomputation of matrices for position exchange in between tetrahedra via Cartesian coorinates ---------!
!
        !Precomputation is only performed, if position exchange via Cartesian variables (skew_coordinates) is selected
        if(handover_processing_kind.eq.2) then
!
            !Loop over all four 'ifaces'
            do k = 1,4
!
              !The indices of the vertices must be chosen in such a way, that iface is not the reference point.
              !Meaning, that two of the skew coord-vectors MUST lie in the plane of the iface.
              !vertex_indices(1) is ALWAYS the reference vertex and it takes never the value of iface
              do l = 1,4
                vertex_indices(l) = modulo(k+l-1,4) + 1
              enddo
!
              !Reference vertex for skew coordinates in (coord_system)-coordinates
              tetra_skew_coord(ind_tetr)%skew_ref_x1x2x3(1,k) = p_x1(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_ref_x1x2x3(2,k) = p_x2(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_ref_x1x2x3(3,k) = p_x3(vertex_indices(1))
!
              !Matrix of skew coordinates for all four faces in (coord_system)-coordinates
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(1,1,k) = p_x1(vertex_indices(2))-p_x1(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(1,2,k) = p_x1(vertex_indices(3))-p_x1(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(1,3,k) = p_x1(vertex_indices(4))-p_x1(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(2,1,k) = p_x2(vertex_indices(2))-p_x2(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(2,2,k) = p_x2(vertex_indices(3))-p_x2(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(2,3,k) = p_x2(vertex_indices(4))-p_x2(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(3,1,k) = p_x3(vertex_indices(2))-p_x3(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(3,2,k) = p_x3(vertex_indices(3))-p_x3(vertex_indices(1))
              tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(3,3,k) = p_x3(vertex_indices(4))-p_x3(vertex_indices(1))
!
              !Compute inverse of matrix of skew coordinates for all four faces in (coord_system)-coordinates
              call dmatinv3(tetra_skew_coord(ind_tetr)%skew_coord_x1x2x3(:,:,k), &
                            & tetra_skew_coord(ind_tetr)%inv_skew_coord_x1x2x3(:,:,k),ierr)
!
              !Reference vertex for skew coordinates in Cartesian coordinates
              tetra_skew_coord(ind_tetr)%skew_ref_xyz(1,k) = verts_xyz(1,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_ref_xyz(2,k) = verts_xyz(2,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_ref_xyz(3,k) = verts_xyz(3,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
!
              !Matrix of skew coordinates for all four faces in Cartesian coordinates
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(1,1,k) = verts_xyz(1,tetra_grid(ind_tetr)%ind_knot(vertex_indices(2)))-&
                                          & verts_xyz(1,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(1,2,k) = verts_xyz(1,tetra_grid(ind_tetr)%ind_knot(vertex_indices(3)))-&
                                          & verts_xyz(1,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(1,3,k) = verts_xyz(1,tetra_grid(ind_tetr)%ind_knot(vertex_indices(4)))-&
                                          & verts_xyz(1,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(2,1,k) = verts_xyz(2,tetra_grid(ind_tetr)%ind_knot(vertex_indices(2)))-&
                                          & verts_xyz(2,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(2,2,k) = verts_xyz(2,tetra_grid(ind_tetr)%ind_knot(vertex_indices(3)))-&
                                          & verts_xyz(2,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(2,3,k) = verts_xyz(2,tetra_grid(ind_tetr)%ind_knot(vertex_indices(4)))-&
                                          & verts_xyz(2,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(3,1,k) = verts_xyz(3,tetra_grid(ind_tetr)%ind_knot(vertex_indices(2)))-&
                                          & verts_xyz(3,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(3,2,k) = verts_xyz(3,tetra_grid(ind_tetr)%ind_knot(vertex_indices(3)))-&
                                          & verts_xyz(3,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
              tetra_skew_coord(ind_tetr)%skew_coord_xyz(3,3,k) = verts_xyz(3,tetra_grid(ind_tetr)%ind_knot(vertex_indices(4)))-&
                                          & verts_xyz(3,tetra_grid(ind_tetr)%ind_knot(vertex_indices(1)))
!
              !Compute inverse of matrix of skew coordinates for all four faces in Cartesian coordinates
              call dmatinv3(tetra_skew_coord(ind_tetr)%skew_coord_xyz(:,:,k), &
                            & tetra_skew_coord(ind_tetr)%inv_skew_coord_xyz(:,:,k),ierr)
!
            enddo !Loop over all four 'ifaces'
!
        endif !handover_processing_kind.eq.2
!
enddo
!$OMP END PARALLEL DO
!
    !First-vertex coordinates of the tetrahedra outside the stored slice (grid_kind = 5),
    !with the same periodic correction of the last slice as in the loop above
    if (boole_slice_storage) then
      do ind_tetr = ntetr_phys+1, ntetr
        iv = tetra_grid(ind_tetr)%ind_knot(1)
        select case(coord_system)
          case(1)
            tetra_x1(:,ind_tetr) = verts_rphiz(:,iv)
            if ((ind_tetr .ge. ntetr-ntetr/grid_size(2)+1) .and. (verts_rphiz(2,iv) .eq. 0.d0)) &
                & tetra_x1(2,ind_tetr) = 2.d0*pi
          case(2)
            tetra_x1(:,ind_tetr) = verts_sthetaphi(:,iv)
            if ((ind_tetr .ge. ntetr-ntetr/grid_size(2)+1) .and. (verts_sthetaphi(3,iv) .eq. 0.d0)) &
                & tetra_x1(3,ind_tetr) = 2.d0*pi/n_field_periods
        end select
      enddo
    endif
!
    ! Applied after the parallel loop so the default drift-on code is unchanged.
    if(.not.boole_magnetic_drift) then
      do ind_tetr = 1,ntetr_phys
          ! Drift-free diagnostic. The curvature drift (m c/e) v_par^2 curl(h) enters
          ! through the energy substitution for v_par^2: curlh*k1, 2*k3*curlh and the
          ! 2*curlh x grad(B), grad(Phi), grad(v_E^2) parts of alpmat/betmat/gammat.
          ! The grad-B drift is gBxh1 plus the remaining alpmat part. The traces are the
          ! curl(h) part of B* in dv_par/dtau. E x B (gPhixh1, grad(Phi) x grad(h)),
          ! streaming curl(A), parallel forces and strong-field terms without curl(h) remain.
          do i = 1,3
              tetra_physics(pind(ind_tetr))%betmat(i,:) = tetra_physics(pind(ind_tetr))%betmat(i,:) &
                  & - 2.d0*tetra_physics(pind(ind_tetr))%curlh(i)*tetra_physics(pind(ind_tetr))%gPhi
              if(boole_strong_electric_field) tetra_physics(pind(ind_tetr))%gammat(i,:) = tetra_physics(pind(ind_tetr))%gammat(i,:) &
                  & - 2.d0*tetra_physics(pind(ind_tetr))%curlh(i)*tetra_physics(pind(ind_tetr))%gv2Emod
          enddo
          tetra_physics(pind(ind_tetr))%alpmat = 0.d0
          tetra_physics(pind(ind_tetr))%spalpmat = 0.d0
          tetra_physics(pind(ind_tetr))%spbetmat = 0.d0
          if(boole_strong_electric_field) tetra_physics(pind(ind_tetr))%spgammat = 0.d0
          tetra_physics(pind(ind_tetr))%gBxh1 = 0.d0
          tetra_physics(pind(ind_tetr))%curlh = 0.d0
      enddo
    endif
!
!
        !Save sign of sqrt g - Load value from tetrahedral cell with index 1
        sign_sqg = int(sign(1.d0,metric_determinant(1,tetra_x1(:,1))))
!print *, 'Sign of sqrt g', sign_sqg
!stop
!
        !Deallocate quantities
        deallocate(davec_dx1,davec_dx2,davec_dx3)
        deallocate(avec)
        deallocate(A_x1,A_x2,A_x3)
        deallocate(h_x1,h_x2,h_x3,bmod)
        if(boole_strong_electric_field) deallocate(E_x1,E_x2,E_x3)
        if(boole_strong_electric_field) deallocate(v_E_x1,v_E_x2,v_E_x3,v2_E_mod)
        if(coord_system.eq.2) deallocate(dR_ds,dZ_ds)
        if(grid_kind.eq.3) deallocate(sqg)
        if(boole_axi_noise_vector_pot.or.boole_axi_noise_elec_pot) deallocate(rnd_axi_noise)
!
        ! Clear any FPE sticky flags set by LAPACK's internal pivot operations
        ! during the OMP PARALLEL DO above (transient NaN/Inf in dgesv can set
        ! FPE flags even when the final result is valid; the flags persist and
        ! fire when the next !$OMP PARALLEL region is entered on macOS ARM64).
        if(coord_system.eq.2) then
          call ieee_set_flag(ieee_invalid,        .false.)
          call ieee_set_flag(ieee_overflow,       .false.)
          call ieee_set_flag(ieee_divide_by_zero, .false.)
        endif
!
      end subroutine make_tetra_physics
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      function isinside(ind_tetr,current_x) result(bool_isinside)
!
        use constants, only: eps
!
        implicit none
!
        integer, intent(in) :: ind_tetr
        double precision,dimension(3), intent(in):: current_x
!
        logical :: bool_isinside
!
        integer:: ind_normdist, i
        double precision :: dist_min
        double precision,dimension(4) :: cur_dist_value
!
        !It is needed to understand, if vector is inside the tetrahedron
        dist_min=eps*abs(tetra_physics(pind(ind_tetr))%dist_ref)
        bool_isinside = .false.
!
        do ind_normdist = 1,4
          if (ind_normdist .ne. 1) then
            cur_dist_value(ind_normdist) = sum(tetra_physics(pind(ind_tetr))%anorm(:,ind_normdist)*(current_x-tetra_x1(:,ind_tetr)))
          else ! ind_normdist .eq. 1
            cur_dist_value(ind_normdist) = sum(tetra_physics(pind(ind_tetr))%anorm(:,ind_normdist)*&
            &(current_x-tetra_x1(:,ind_tetr)))+tetra_physics(pind(ind_tetr))%dist_ref
          endif
        enddo
!
        if (all(cur_dist_value .ge. -dist_min)) then
          bool_isinside  = .true.
        else
          bool_isinside = .false.
        endif

      end function isinside
! 
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      subroutine vector_potential_rphiz(r,phi,z,ipert,bmod_multiplier,A_r,A_phi,A_z,B_r,B_phi,B_z,bmod)
!
        use field_eq_mod,                 only : rtf,btf,psif
        use field_mod,                    only : ampl
        use getout_vector_potentials_mod, only : ar,az
        use field_divB0_mod, only: field
        use tetra_grid_settings_mod, only: grid_kind, &
            R0_analytic_circ, a_analytic_circ, B0_analytic_circ, &
            q0_analytic_circ, q1_analytic_circ
        use field_analytic_circ_mod, only: helpert_loaded, eval_helical_pert_circ

!
        implicit none
!
        integer, intent(in) :: ipert
        double precision, intent(in) :: bmod_multiplier
        double precision :: r,phi,z,A_r,A_phi,A_z,B_phi,bmod
        double precision :: B_r,B_p,B_z,dBrdR,dBrdp,dBrdZ    &
                            ,dBpdR,dBpdp,dBpdZ,dBzdR,dBzdp,dBzdZ
        ! Locals for the A_z = -int_{rtf}^{r} F(psi(R',z))/R' dR' midpoint sum.
        ! field() already returns B_phi_phys = fpol(psi(R,Z))/R when use_fpol=.true.
        ! (EFIT default), so summing -B_p_k*dR integrates F/R analytically.
        ! Replaces the legacy A_z = -rtf*btf*log(r) which used the vacuum constant F=rtf*btf.
        integer, parameter :: n_int = 64
        integer :: k_int
        double precision :: R_ref, dR_int, R_k
        double precision :: B_rk, B_pk, B_zk
        double precision :: dBrkdR, dBrkdp, dBrkdZ
        double precision :: dBpkdR, dBpkdp, dBpkdZ
        double precision :: dBzkdR, dBzkdp, dBzkdZ
        double precision :: rho_ac, q_loc
        double precision :: dA_hp, dP_hp, dA_p, dA_m
        double precision, parameter :: h_hp = 1.d-3
!
        call field(r,phi,z,B_r,B_p,B_z,dBrdR,dBrdp,dBrdZ  &
                  ,dBpdR,dBpdp,dBpdZ,dBzdR,dBzdp,dBzdZ)
!
        bmod=sqrt(B_r**2+B_p**2+B_z**2)*bmod_multiplier
!
        A_r=0.d0
        ! A_phi = psi_pol for ALL grid kinds.  field() (field_divB0) sets psif =
        ! poloidal flux for the analytic-circ too -- analytic (parabola/quartic) OR
        ! TABULATED q (psi_tabulated).  The old grid_kind==5 branch recomputed A_phi
        ! from the hardcoded quadratic q0/q1 parabola, IGNORING q_profile_file; that
        ! made Aphi1 inconsistent with the field & flux-mapping whenever a tabulated
        ! q was used -> eval_s_local returned a wrong s_loc (the Re-sign flip /
        ! amplitude artifact).  Using psif keeps Aphi1 consistent in every case.
        A_phi = psif
!
        R_ref = rtf
        dR_int = (r - R_ref) / dble(n_int)
        A_z = 0.d0
        do k_int = 1, n_int
          R_k = R_ref + (dble(k_int) - 0.5d0) * dR_int
          call field(R_k, phi, z, B_rk, B_pk, B_zk, &
                     dBrkdR, dBrkdp, dBrkdZ,        &
                     dBpkdR, dBpkdp, dBpkdZ,        &
                     dBzkdR, dBzkdp, dBzkdZ)
          A_z = A_z - B_pk * dR_int
        end do
!
        ! Prescribed helical perturbation (grid_kind = 5): A_phi += dA_phi and the
        ! matching dB_R = -d_Z dA_phi/R, dB_Z = d_R dA_phi/R (dB_phi = 0), so h and
        ! |B| at the vertices are consistent with curl A.
        if (grid_kind .eq. 5 .and. helpert_loaded) then
          call eval_helical_pert_circ(r, phi, z, dA_hp, dP_hp)
          A_phi = A_phi + dA_hp
          call eval_helical_pert_circ(r, phi, z + h_hp, dA_p, dP_hp)
          call eval_helical_pert_circ(r, phi, z - h_hp, dA_m, dP_hp)
          B_r = B_r - (dA_p - dA_m)/(2.d0*h_hp)/r
          call eval_helical_pert_circ(r + h_hp, phi, z, dA_p, dP_hp)
          call eval_helical_pert_circ(r - h_hp, phi, z, dA_m, dP_hp)
          B_z = B_z + (dA_p - dA_m)/(2.d0*h_hp)/r
          bmod = sqrt(B_r**2 + B_p**2 + B_z**2)*bmod_multiplier
        endif
!
        B_phi=B_p*R
!
        if(ipert.gt.0) then
          A_r=A_r+ar*ampl
          A_z=A_z+az*ampl
          !A_phi = A_phi + eps * cos(m*theta +n phi)
        endif
!
      end subroutine vector_potential_rphiz
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      subroutine vector_potential_sthetaphi(s,theta,phi,ipert,bmod_multiplier,A_s,A_theta,A_phi,B_s,B_theta,B_phi,bmod, &
                                            & q,dR_ds,dZ_ds)
!
        use field_eq_mod,                 only : rtf,btf,psif
        use field_mod,                    only : ampl
        use getout_vector_potentials_mod, only : ar,az
        use magdata_in_symfluxcoor_mod,   only : psitor_max
        use gorilla_settings_mod,         only : boole_helical_pert, helical_pert_eps_Aphi, helical_pert_m_fourier, &
                                               & helical_pert_n_fourier
        use magdata_in_symfluxcoordinates_mod, only: magdata_in_symfluxcoord_ext  
        use field_divB0_mod, only: field
!
        implicit none
!
        integer, intent(in) :: ipert
        integer :: inp_label,m,n
        double precision, intent(in) :: bmod_multiplier
        double precision :: s,theta,phi,A_s,A_theta,A_phi,B_phi,bmod,bmod1
        double precision :: psi_pol,q,dq_ds,sqrtg,dbmod_dtheta,R,dR_ds,dR_dtheta
        double precision :: Z, dZ_ds, dZ_dtheta,B_s,B_theta,B_theta1
        double precision :: B_r,B_p,B_z,dBrdR,dBrdp,dBrdZ    &
                            ,dBpdR,dBpdp,dBpdZ,dBzdR,dBzdp,dBzdZ
!
        !inp_label - input switch: 1 for s and 2 for psi
        inp_label = 1
        call magdata_in_symfluxcoord_ext(inp_label,s,psi_pol,theta,q,dq_ds, &
                                         sqrtg,bmod1,dbmod_dtheta,R,dR_ds,dR_dtheta,       &
                                         Z,dZ_ds,dZ_dtheta)
!
        call field(R,phi,Z,B_r,B_p,B_z,dBrdR,dBrdp,dBrdZ  &
                  ,dBpdR,dBpdp,dBpdZ,dBzdR,dBzdp,dBzdZ)
!
        bmod=sqrt(B_r**2+B_p**2+B_z**2)*bmod_multiplier
!
        !Calculate covarient components of the magnetic field B
        B_phi=B_p*R
        B_s = B_r*dR_ds + B_z*dZ_ds
        B_theta = B_r*dR_dtheta + B_z*dZ_dtheta
        B_theta1 = (dR_dtheta**2+dZ_dtheta**2)*B_p/(q*R)
!
        !Calculate vector potentials
        A_s=0.d0
        A_theta = s * psitor_max
        A_phi= psi_pol !Eventuell Vorzeichen
!
        !Analytical perturbation
        if(boole_helical_pert) then
            A_phi = A_phi + A_phi*helical_pert_eps_Aphi * cos(helical_pert_m_fourier*theta +helical_pert_n_fourier*phi)
        endif
!
      end subroutine vector_potential_sthetaphi
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      subroutine vector_potential_sthetaphi_circ(s,theta,phi,ipert,bmod_multiplier, &
                                                 A_s,A_theta,A_phi,B_s,B_theta,B_phi,bmod, &
                                                 q,dR_ds,dZ_ds)
!
!  Analytic SFL vector potential for the circular tokamak (grid_kind=5).
!  All flux quantities are per-toroidal-radian (consistent with the
!  psi_pol convention used in vector_potential_rphiz for grid_kind=5).
!
        use tetra_grid_settings_mod, only: R0_analytic_circ, a_analytic_circ, &
                                         & B0_analytic_circ, q0_analytic_circ, q1_analytic_circ
        use field_divB0_mod, only: field
!
        implicit none
!
        integer,          intent(in)  :: ipert
        double precision, intent(in)  :: bmod_multiplier
        double precision, intent(in)  :: s, theta, phi
        double precision, intent(out) :: A_s, A_theta, A_phi
        double precision, intent(out) :: B_s, B_theta, B_phi, bmod
        double precision, intent(out) :: q, dR_ds, dZ_ds
!
        double precision :: R0, a, B0, q0, q1
        double precision :: s_edge, rho2, rho, R, Z
        double precision :: drho_ds, dR_dtheta, dZ_dtheta
        double precision :: psi_pol, psitor_max
        double precision :: B_r, B_p, B_z
        double precision :: dBrdR, dBrdp, dBrdZ
        double precision :: dBpdR, dBpdp, dBpdZ
        double precision :: dBzdR, dBzdp, dBzdZ
!
        R0 = R0_analytic_circ
        a  = a_analytic_circ
        B0 = B0_analytic_circ
        q0 = q0_analytic_circ
        q1 = q1_analytic_circ
!
        ! Recompute s_edge (not module-public from tetra_grid_mod)
        s_edge = R0 - sqrt(R0**2 - a**2)
!
        ! Invert s = (R0 - sqrt(R0^2 - rho^2)) / s_edge for rho
        rho2 = R0**2 - (R0 - s*s_edge)**2
        rho  = sqrt(max(rho2, 0.d0))
!
        ! Physical (R, Z) from flux-aligned (rho, theta)
        R = R0 + rho*cos(theta)
        Z =      rho*sin(theta)
!
        ! Safety factor
        if (q1 .ne. 0.d0) then
          q = q0 + q1*(rho/a)**2
        else
          q = q0
        endif
!
        ! Geometry derivatives w.r.t. s and theta
        if (rho .gt. 0.d0) then
          drho_ds = s_edge*(R0 - s*s_edge) / rho
        else
          drho_ds = 0.d0
        endif
        dR_ds     =  drho_ds*cos(theta)
        dZ_ds     =  drho_ds*sin(theta)
        dR_dtheta = -rho*sin(theta)
        dZ_dtheta =  rho*cos(theta)
!
        ! Poloidal flux per toroidal radian (same formula as vector_potential_rphiz)
        if ((q1 .ne. 0.d0) .and. (q0 .gt. 0.d0) .and. (q .gt. 0.d0)) then
          psi_pol = B0 * a**2 / (2.d0*q1) * log(q/q0)
        else
          psi_pol = 0.d0
        endif
!
        ! Toroidal flux per toroidal radian: psi_tor = B0*rho^2/2
        ! psitor_max = B0*a^2/2  (value at s=1, rho=a)
        ! (NOT the full-loop B0*pi*a^2 — avoids the 2pi convention bug)
        psitor_max = 0.5d0 * B0 * a**2
!
        ! Covariant B components via the generic field wrapper
        call field(R,phi,Z, B_r,B_p,B_z, dBrdR,dBrdp,dBrdZ, &
                            dBpdR,dBpdp,dBpdZ, dBzdR,dBzdp,dBzdZ)
!
        bmod    = sqrt(B_r**2 + B_p**2 + B_z**2) * bmod_multiplier
        B_phi   = B_p * R
        B_s     = B_r*dR_ds     + B_z*dZ_ds
        B_theta = B_r*dR_dtheta + B_z*dZ_dtheta
!
        ! Vector potentials
        A_s     = 0.d0
        A_theta = s * psitor_max
        A_phi   = psi_pol
!
      end subroutine vector_potential_sthetaphi_circ
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      subroutine vector_potential_sthetaphi_vmec(s,theta,phi,ipert,bmod_multiplier,A_s,A_theta,A_phi, &
                                                 & B_s,B_vartheta,B_varphi,bmod,sqg,dR_ds,dZ_ds)
!
        use splint_vmec_data_mod, only: splint_vmec_data, vmec_field

        implicit none
!
        integer, intent(in) :: ipert
        double precision, intent(in) :: bmod_multiplier
        double precision, intent(in) :: s,theta,phi
        double precision, intent(out) :: bmod
        double precision :: A_s, A_phi,A_theta,dA_phi_ds,dA_theta_ds,aiota,        &
                            alam,dl_ds,dl_dt,dl_dp
        double precision :: Bctrvr_vartheta,Bctrvr_varphi,Bcovar_vartheta,Bcovar_varphi,sqg
        double precision :: Bcovar_r,B_s,B_vartheta,B_varphi
!
        !VMEC field quantities
        double precision :: A_s_V,A_theta_V,A_phi_V,Bcovar_s_V,Bcovar_theta_V,Bcovar_phi_V
        double precision :: R,Z,dR_ds,dR_dt,dR_dp,dZ_ds,dZ_dt,dZ_dp
!       
        call splint_vmec_data(s,theta,phi,A_phi,A_theta,dA_phi_ds,dA_theta_ds,aiota,       &
                        R,Z,alam,dR_ds,dR_dt,dR_dp,dZ_ds,dZ_dt,dZ_dp,dl_ds,dl_dt,dl_dp)
!
        call vmec_field(s,theta,phi,A_theta,A_phi,dA_theta_ds,dA_phi_ds,aiota,     &
                        sqg,alam,dl_ds,dl_dt,dl_dp,Bctrvr_vartheta,Bctrvr_varphi,     &
                        Bcovar_r,Bcovar_vartheta,Bcovar_varphi)
!
        !Squareroot(g) is for some reason a negative quantity ???
!        sqg = abs(sqg) ! <-- Only needed for underlying problem, that in vmec_field() sqg = J instead of sqg = ABS(J),
                       ! This respects the fact that depending on the coordinate system, the actual integration might go 
                       ! backwards in time (orbitparameter ~ -physical time), but this is inpracticable with the pusher routine, 
                       ! which always assumes positive tau and positive integration time -> may lead to issues with t-uneven moments

        !Physical component of B-Field
        bmod = sqrt(Bctrvr_vartheta*Bcovar_vartheta + Bctrvr_varphi*Bcovar_varphi)*bmod_multiplier
!
        !Covariant s-component of vector potential in symmetry flux coordinates
        A_s = 0.d0
!
        B_s = Bcovar_r
        B_vartheta = Bcovar_vartheta
        B_varphi = Bcovar_varphi
!
      end subroutine vector_potential_sthetaphi_vmec
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      function psi_rphiz(ind_tetr,x) result(psi_linear)
!
        implicit none
!
        integer :: ind_tetr
        double precision :: psi_linear
        double precision, dimension(3) :: x
!
        psi_linear = tetra_physics(pind(ind_tetr))%Aphi1 + &
                   & tetra_physics(pind(ind_tetr))%curlA(3)*(x(1)-tetra_x1(1,ind_tetr)) - &
                   & tetra_physics(pind(ind_tetr))%curlA(1)*(x(3)-tetra_x1(3,ind_tetr))
!
      end function psi_rphiz
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      function dt_dtau(ind_tetr,x_enter,x_exit)
!
        implicit none
!
        integer, intent(in ) :: ind_tetr
        double precision :: dt_dtau,met_det_xenter,met_det_xexit
        double precision, dimension(3), intent(in) :: x_enter,x_exit
        double precision, dimension(3) :: x1
!
        ! This function calculates the constant factor dt_dtau for a particle orbit inside a tetrahedron,
        ! while considering the points, where the particle enters and exits the tetrahedron.
        ! The metric tensor sqrtg is adapted to the kind of coordinate system.
!
        !Coordinates at first vertex
        x1 = tetra_x1(:,ind_tetr)
!
        !Metric determinants at entering and exit point
        met_det_xenter = metric_determinant(ind_tetr,x_enter)
        met_det_xexit = metric_determinant(ind_tetr,x_exit)
        dt_dtau = 0.5d0 * ( tetra_physics(pind(ind_tetr))%bmod1*(met_det_xenter + met_det_xexit) &
                        & + sum(tetra_physics(pind(ind_tetr))%gB * ((x_enter-x1)*met_det_xenter + (x_exit-x1)*met_det_xexit) ) )
!
      end function dt_dtau
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      function metric_determinant(ind_tetr,x)
!
        use magdata_in_symfluxcoor_mod,   only : psitor_max
        use tetra_grid_settings_mod, only: grid_kind, B0_analytic_circ, a_analytic_circ
!
        implicit none
!
        integer :: ind_tetr
        double precision :: metric_determinant
        double precision, dimension(3),intent(in) :: x
        double precision, dimension(3) :: x1
        double precision :: psitor_max_ac
!
        ! Calculate metric_determinant dependening on coordinate system and position
        select case(coord_system)
          case(1) !R,Phi,Z --> Cylindrical coordinate system
            metric_determinant = x(1)
          case(2) !s,theta,phi --> Symmetry flux coordinate system
            x1 = tetra_x1(:,ind_tetr)
!
            select case(grid_kind)
              case(2) !EFIT
                metric_determinant = ( (tetra_physics(pind(ind_tetr))%R1+sum(tetra_physics(pind(ind_tetr))%gR*(x-x1)) )**2 * psitor_max ) / &
                                       & ( (tetra_physics(pind(ind_tetr))%h3_1 + sum(tetra_physics(pind(ind_tetr))%gh3*(x-x1))) * &
                                       &   (tetra_physics(pind(ind_tetr))%bmod1 + sum(tetra_physics(pind(ind_tetr))%gB*(x-x1))) )
!
              case(3) !VMEC
                metric_determinant = tetra_physics(pind(ind_tetr))%sqg1 + sum(tetra_physics(pind(ind_tetr))%gsqg * (x-x1))
!
              case(5) !analytic circular tokamak: same structure as EFIT, analytic psitor_max
                psitor_max_ac = 0.5d0 * B0_analytic_circ * a_analytic_circ**2
                metric_determinant = ( (tetra_physics(pind(ind_tetr))%R1+sum(tetra_physics(pind(ind_tetr))%gR*(x-x1)) )**2 * psitor_max_ac ) / &
                                       & ( (tetra_physics(pind(ind_tetr))%h3_1 + sum(tetra_physics(pind(ind_tetr))%gh3*(x-x1))) * &
                                       &   (tetra_physics(pind(ind_tetr))%bmod1 + sum(tetra_physics(pind(ind_tetr))%gB*(x-x1))) )
!
            end select
        end select
!
      end function metric_determinant
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      subroutine check_tetra_overlaps
!
        use tetra_grid_mod, only: ntetr, tetra_grid, set_neighbour_face, verts_sthetaphi
        use constants, only: pi
!
        implicit none
!
        integer :: i,j,neighbour_tetra,neighbour_face, counter_wrong_cases
!
        counter_wrong_cases = 0
!
      !$OMP PARALLEL &
      !$OMP& DO DEFAULT(NONE) &
      !$OMP& SHARED(ntetr,tetra_grid,tetra_physics,counter_wrong_cases) &
      !$OMP& PRIVATE(i,j,neighbour_tetra,neighbour_face)
        do i = 1,ntetr
!
          do j = 1,4
            neighbour_tetra = tetra_grid(i)%neighbour_tetr(j)
!
            if(neighbour_tetra.eq.-1) cycle
            neighbour_face = tetra_grid(i)%neighbour_face(j)
!
            !If opposing normal vectors point in the same direction, tetrahedra overlap
            if ( sum(tetra_physics(pind(i))%anorm(:,j) * tetra_physics(pind(neighbour_tetra))%anorm(:,neighbour_face)).ge.0.d0) then
              !The respective face is not valid anymore
              call set_neighbour_face(i,j,-1) !External setter: tetra_grid(i)%neighbour_face(j) = -1
              !$omp critical
                counter_wrong_cases = counter_wrong_cases +1
              !$omp end critical
              print *, 'tetr i', i
            endif
          enddo
        enddo
        !$OMP END PARALLEL DO
!
        if(counter_wrong_cases.eq.0) then
          print *, 'Normal vectors are valid: &
          & All opposing normal vectors of neighbouring tetrahedra with shared face are pointing in a different direction. '
        else
          print *, 'Some normal vectors are invalid: &
          & Some opposing normal vectors of neighbouring tetrahedra with shared face are pointing in the "same" direction.'
          print *, 'Error counter: ', counter_wrong_cases
        endif
!        
      end subroutine check_tetra_overlaps
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      subroutine get_dt_dtau_const_1(dt_dtau_const)
!
        implicit none
!
        double precision,intent(out),optional :: dt_dtau_const
!
        !Extract value of dt_dtau_const in the first tetrahedron
        dt_dtau_const = tetra_physics(pind(1))%dt_dtau_const
!
      end subroutine get_dt_dtau_const_1
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      subroutine set_all_dt_dtau_const(dt_dtau_const_new)
!
        implicit none
!
        double precision,intent(in),optional :: dt_dtau_const_new
!
        !Save dt_dtau_const in hamiltonian_time_type
        hamiltonian_time(:)%dt_dtau_const_save = tetra_physics(:)%dt_dtau_const
!
        !Set all dt_dtau_const values to new value
        tetra_physics(:)%dt_dtau_const = dt_dtau_const_new
!
      end subroutine set_all_dt_dtau_const
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      subroutine deallocate_tetra_physics
!
! Deallocates tetra_physics arrays to allow rebuilding with different grid
!
        implicit none
!
        if (allocated(tetra_physics)) deallocate(tetra_physics)
        if (allocated(tetra_x1)) deallocate(tetra_x1)
        if (allocated(tetra_skew_coord)) deallocate(tetra_skew_coord)
        if (allocated(hamiltonian_time)) deallocate(hamiltonian_time)
        if (allocated(phi_elec)) deallocate(phi_elec)
!
      end subroutine deallocate_tetra_physics
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
  end module tetra_physics_mod

