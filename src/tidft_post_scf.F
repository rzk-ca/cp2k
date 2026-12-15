!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright (C) 2000 - 2020  CP2K developers group                                               !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Post processing of VM TIDFT results
!> \par History
!>       2024.07 created [Rustam Z Khaliullin]
!> \author Rustam Z. Khaliullin
! **************************************************************************************************
MODULE tidft_post_scf
   USE population_analyses,             ONLY: lowdin_population_analysis,&
                                              mulliken_population_analysis
   USE tidft_guess_methods,             ONLY: construct_canonical_orbitals
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_write_formatted,&
                                              cp_fm_release
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE tidft_qs,                        ONLY: tidft_dm_to_qs_env
   USE almo_scf_methods,                ONLY: almo_scf_p_blk_to_t_blk,&
                                              almo_scf_t_rescaling,&
                                              almo_scf_t_to_proj,&
                                              distribute_domains,&
                                              orthogonalize_mos,&
                                              get_overlap
   USE physcon,                         ONLY: evolt
   USE almo_scf_optimizer,              ONLY: almo_scf_block_diagonal,&
                                              almo_scf_construct_nlmos,&
                                              almo_scf_xalmo_eigensolver,&
                                              almo_scf_xalmo_pcg,&
                                              almo_scf_xalmo_trustr
   USE almo_scf_qs,                     ONLY: almo_dm_to_almo_ks,&
                                              almo_scf_construct_quencher,&
                                              calculate_w_matrix_almo,&
                                              construct_qs_mos,&
                                              init_almo_ks_matrix_via_qs,&
                                              matrix_almo_create,&
                                              matrix_qs_to_almo
   USE almo_scf_types,                  ONLY: almo_mat_dim_aobasis,&
                                              almo_mat_dim_occ,&
                                              almo_mat_dim_virt,&
                                              almo_mat_dim_virt_disc,&
                                              almo_mat_dim_virt_full,&
                                              optimizer_options_type,&
                                              print_optimizer_options
   USE cp_dbcsr_cholesky,               ONLY: cp_dbcsr_cholesky_decompose,&
                                              cp_dbcsr_cholesky_invert
   USE cp_dbcsr_singular,               ONLY: cp_dbcsr_adjugate
   USE tidft_types,                     ONLY: tidft_env_type
   USE tidft_optimizer_methods,         ONLY: tidft_variational_optimization
   USE tidft_methods,                   ONLY: stitch_columns, &
                                              split_columns, &
                                              determinant_local, &
                                              matrix_invert_local, &
                                              gradVAR_scale_split_increment, &
                                              tidft_mainvar_orthonormalize, &
                                              dbcsr_set_element
   USE tidft_env_methods,               ONLY: tidft_env_deallocate,&
                                              tidft_init
!                                             tidft_env_deallocate_remaining
   USE tidft_qs,                        ONLY: tidft_dm_to_tidft_ks,&
                                              matrix_layout
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE bibliography,                    ONLY: Khaliullin2013,&
                                              Kolafa2004,&
                                              Scheiber2018,&
                                              Staub2019,&
                                              cite_reference
   USE qs_operators_ao,                 ONLY: rRc_xyz_ao
   USE moments_utils,                   ONLY: get_reference_point
   USE kahan_sum,                       ONLY: accurate_dot_product
   USE cp_blacs_env,                    ONLY: cp_blacs_env_release
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_diag,                   ONLY: cp_dbcsr_syevd
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm, &
                                              dbcsr_allocate_matrix_set, &
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_unit_nr,&
                                              cp_logger_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_add_on_diag, dbcsr_binary_read, dbcsr_checksum, dbcsr_copy, dbcsr_create, &
        dbcsr_distribution_get, dbcsr_distribution_type, dbcsr_filter, dbcsr_finalize, &
        dbcsr_get_info, dbcsr_get_stored_coordinates, dbcsr_init_p, dbcsr_dot, &
        dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, dbcsr_iterator_start, &
        dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_multiply, dbcsr_nblkcols_total, &
        dbcsr_nblkrows_total, dbcsr_p_type, dbcsr_release, dbcsr_reserve_block2d, dbcsr_scale, &
        dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry, dbcsr_type_symmetric, dbcsr_work_create, &
        dbcsr_print, dbcsr_get_diag, dbcsr_set_diag, dbcsr_transposed, dbcsr_binary_write, dbcsr_init_random, &
        dbcsr_desymmetrize
   USE qs_tddfpt2_properties,           ONLY: tddfpt_print_nto_analysis
   USE qs_tddfpt2_types,                ONLY: tddfpt_ground_state_mos
   USE tidft_guess_types,               ONLY: orbital_set_type
   USE domain_submatrix_methods,        ONLY: init_submatrices,&
                                              release_submatrices
   USE input_constants,                 ONLY: &
        almo_deloc_none, almo_deloc_scf, almo_deloc_x, almo_deloc_x_then_scf, &
        almo_deloc_xalmo_1diag, almo_deloc_xalmo_scf, almo_deloc_xalmo_x, almo_deloc_xk, &
        almo_domain_layout_molecular, almo_mat_distr_atomic, almo_mat_distr_molecular, &
        almo_scf_diag, almo_scf_dm_sign, almo_scf_pcg, almo_scf_skip, almo_scf_trustr, &
        atomic_guess, molecular_guess, optimizer_diis, optimizer_lin_eq_pcg, optimizer_pcg, &
        optimizer_trustr, restart_guess, smear_fermi_dirac, virt_full, virt_number, virt_occ_size, &
        xalmo_case_block_diag, xalmo_case_fully_deloc, xalmo_case_normal, xalmo_trial_r0_out, &
        tddfpt_dipole_length, tddfpt_dipole_velocity
   USE input_section_types,             ONLY: section_vals_type
   USE iterate_matrix,                  ONLY: invert_Hotelling,&
                                              determinant,&
                                              matrix_sqrt_Newton_Schulz
   USE kinds,                           ONLY: default_path_length,&
                                              dp
   USE mathlib,                         ONLY: binomial
   USE molecule_types,                  ONLY: get_molecule_set_info,&
                                              molecule_type
   USE mscfg_types,                     ONLY: get_matrix_from_submatrices,&
                                              molecular_scf_guess_env_type
   USE particle_types,                  ONLY: particle_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_poisson_types,                ONLY: pw_poisson_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_initial_guess,                ONLY: calculate_mopac_dm !, calculate_atomic_block_dm
   USE qs_atomic_block,                 ONLY: calculate_atomic_block_dm                                      
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_p_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_overlap,                      ONLY: build_overlap_matrix
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_scf_post_scf,                 ONLY: qs_scf_compute_properties
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_scf_types,                    ONLY: qs_scf_env_type,&
                                              scf_env_release
   USE string_utilities,                ONLY: integer_to_string
   USE util,                            ONLY: sort
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'tidft_post_scf'

   PUBLIC :: tidft_postprocess

   LOGICAL, PARAMETER :: debug_mode = .FALSE.
   LOGICAL, PARAMETER :: safe_mode = .FALSE.

   ! A state closer in energy to the ground state than this threshold (a.u.) is treated as
   ! degenerate with it: the velocity form of its transition dipole is not defined
   REAL(kind=dp), PARAMETER :: degeneracy_threshold = 1.0E-4_dp

CONTAINS

! **************************************************************************************************
!> \brief Print the final TIDFT excitation energies and oscillator strengths.
!> \par History
!>       2022.06 created [Rustam Z Khaliullin]
!> \author Rustam Khaliullin
! **************************************************************************************************
   SUBROUTINE tidft_postprocess(qs_env, tidft_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tidft_env_type), INTENT(INOUT)                :: tidft_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tidft_postprocess'

      REAL(kind=dp), DIMENSION(3)                        :: reference_point
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: dipole_ao_xyz, matrix_s, &
                                                            overlap_as_operator, scrm
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_poisson_type), POINTER                     :: poisson_env
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      INTEGER                                            :: unit_nr
      CHARACTER(len=2)                                   :: lsd_str
      CHARACTER(len=20)                                  :: mult_str, count_str, &
                                                            threshold_str
      INTEGER                                            :: handle, ideriv, ispin, &
                                                            istate, nspins, &
                                                            nstates, idet, &
                                                            indexGS, indexES, &
                                                            nderivs, ndets
      LOGICAL                                            :: dipoles_computed, flip_check
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: dipole_defined
      REAL(kind=dp)                                      :: osc_strength, &
                                                            excitationE, &
                                                            normalization, &
                                                            state_overlap
      REAL(kind=dp), DIMENSION(1)                        :: number_check
      REAL(kind=dp), ALLOCATABLE, DIMENSION(:, :)        :: trans_dipoles_from_GS
      REAL(kind=dp), ALLOCATABLE, DIMENSION(:, :)        :: excitation_number
      REAL(kind=dp), ALLOCATABLE, DIMENSION(:)           :: state_norm, elements, &
                                                            elements_reverse, dipole_GS
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: index_true, &
                                                            fake_e_per_block
      REAL(kind=dp), ALLOCATABLE, DIMENSION(:)           :: energies, energies_temp
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_type)                                   :: tempNO1, tempNO2
      TYPE(dbcsr_type), DIMENSION(:), ALLOCATABLE        :: mat_proj

      CALL timeset(routineN, handle)

      ! get a useful output_unit
      logger => cp_get_default_logger()
      IF (logger%para_env%mepos == logger%para_env%source) THEN
         unit_nr = cp_logger_get_default_unit_nr(logger, local=.TRUE.)
      ELSE
         unit_nr = -1
      ENDIF

      nderivs = 3
      nspins = tidft_env%nspins
      nstates = tidft_env%nstates
      ndets=1
      IF (tidft_env%triplet_correction) ndets = 2

      ! Closed-shell determinants (nspins = 1) that are orthogonal to each other differ in
      ! two spin orbitals at least: their transition dipoles are zero and are not computed.
      dipoles_computed = nspins .NE. 1 .OR. debug_mode

      ! Components of the operator of the transition dipoles in the AO basis
      NULLIFY (dipole_ao_xyz, matrix_s)
      IF (dipoles_computed) THEN
         CALL get_qs_env(qs_env, matrix_s=matrix_s)
         CALL dbcsr_allocate_matrix_set(dipole_ao_xyz, nderivs)

         SELECT CASE (tidft_env%dipole_form)
         CASE (tddfpt_dipole_length)

            ! the position operator is not defined in a periodic cell
            NULLIFY (pw_env, poisson_env)
            CALL get_qs_env(qs_env, pw_env=pw_env)
            CALL pw_env_get(pw_env, poisson_env=poisson_env)
            IF (COUNT(poisson_env%parameters%periodic == 1) /= 0) THEN
               CALL cp_warn(__LOCATION__, &
                            "Non-periodic Poisson solver (PERIODIC none) is needed "// &
                            "for oscillator strengths based on the length operator")
            END IF

            !aeph: Final QS overlap filters by EPS_FILTER, rRc_xyz_ao should use original matrices template
            DO ideriv = 1, nderivs
               CALL dbcsr_init_p(dipole_ao_xyz(ideriv)%matrix)
               CALL dbcsr_copy(dipole_ao_xyz(ideriv)%matrix, matrix_s(1)%matrix) !was tidft_env%mat_s
               CALL dbcsr_set(dipole_ao_xyz(ideriv)%matrix, 0.0_dp) ! aeph: otherwise the operator is r + S
            END DO

            CALL get_reference_point( &
                    rpoint=reference_point, &
                    qs_env=qs_env, &
                    reference=tidft_env%dipole_reference_type, &
                    ref_point=tidft_env%dipole_reference_point)

            ! Compute the dipole matrix in the AO basis set
            CALL rRc_xyz_ao( &
                    op=dipole_ao_xyz, &
                    qs_env=qs_env, &
                    rc=reference_point, &
                    order=1, &
                    minimum_image=.FALSE., &
                    soft=.FALSE.)

         CASE (tddfpt_dipole_velocity)

            ! The derivatives of the overlap matrix with respect to the position of the first
            ! basis function are the matrices of the gradient operator, <mu|d/dr|nu>.
            ! They are antisymmetric and are expanded into full matrices here
            NULLIFY (ks_env, sab_orb, scrm)
            CALL get_qs_env(qs_env, ks_env=ks_env, sab_orb=sab_orb)
            CALL build_overlap_matrix(ks_env, matrix_s=scrm, nderivative=1, &
                                      basis_type_a="ORB", basis_type_b="ORB", &
                                      sab_nl=sab_orb)
            DO ideriv = 1, nderivs
               CALL dbcsr_init_p(dipole_ao_xyz(ideriv)%matrix)
               CALL dbcsr_create(dipole_ao_xyz(ideriv)%matrix, template=scrm(ideriv + 1)%matrix, &
                                 matrix_type=dbcsr_type_no_symmetry)
               CALL dbcsr_desymmetrize(scrm(ideriv + 1)%matrix, dipole_ao_xyz(ideriv)%matrix)
            END DO
            CALL dbcsr_deallocate_matrix_set(scrm)

         CASE DEFAULT
            CPABORT("Unknown form of the dipole operator")
         END SELECT
      ENDIF

      ALLOCATE(index_true(nstates))
      ALLOCATE(energies(nstates))
      ALLOCATE(energies_temp(nstates))

      ! RZK-WARNING: which slater/state energy to use - theory is not developed
      DO istate = 1, nstates
         energies(istate) = tidft_env%e_states(istate)%state_energy
      ENDDO

      energies_temp(:) = energies(:)
      CALL sort(energies_temp, nstates, index_true)
      indexGS = index_true(1)

      ! transition dipole moment
      ALLOCATE (trans_dipoles_from_GS(nstates, nderivs))
      trans_dipoles_from_GS(:, :) = 0.0_dp
      ! false for the states whose transition dipole cannot be given in the chosen form
      ALLOCATE (dipole_defined(nstates))
      dipole_defined(:) = .TRUE.

      ! excitation numbers
      ALLOCATE (excitation_number(nstates, 2)) ! second dim is spin
      excitation_number(: , :) = 0.0_dp

      idet = 1
      IF (tidft_env%triplet_correction) THEN
         CPWARN("The lowest-energy open-shell singlet is used as the ground state.")
      ENDIF

      ! Transition dipoles between the ground state I and the excited states J. The states are
      ! orthogonal only within the tolerance of the constraint, so the ground-state component
      ! is projected out of each excited state, |J'> = (|J> - s|I>)/SQRT(1 - s^2), s = <I|J>:
      !    <I|D|J'> = (<I|D|J> - s <I|D|I>)/SQRT(1 - s^2)
      ! Without the projection the result contains s times the dipole moment of the ground
      ! state and depends on the reference point of the operator.
      IF (dipoles_computed) THEN

         ALLOCATE (state_norm(nstates), elements(nderivs), elements_reverse(nderivs), dipole_GS(nderivs))

         ! norms of the states and the dipole moment of the ground state
         DO istate = 1, nstates
            indexES = index_true(istate)
            CALL state_pair_elements(tidft_env, indexES, indexES, dipole_ao_xyz, &
                                     state_norm(indexES), elements)
            IF (istate .EQ. 1) dipole_GS(:) = elements(:)/state_norm(indexGS)
            IF (debug_mode .AND. unit_nr > 0) THEN
               ! the optimizer keeps the determinants of the last evaluation of each state
               WRITE (unit_nr, '(1X,A,I5,A,2ES22.14E3)') "TIDFT-DEBUG| state", indexES, &
                  " norm, norm kept by the optimizer", state_norm(indexES), &
                  tidft_env%mat_phi_spin(indexES, indexES, 1)* &
                  tidft_env%mat_phi_spin(indexES, indexES, nspins)
            ENDIF
         ENDDO

         ! debug: the terms with the alpha and beta orbitals of the ket exchanged can be
         ! checked on single determinants with N(alpha) = N(beta)
         flip_check = debug_mode .AND. nspins .EQ. 2 .AND. .NOT. tidft_env%triplet_correction
         IF (flip_check) THEN
            flip_check = tidft_env%e_states(indexGS)%slater_det(1)%nelectrons_ab(1) .EQ. &
                         tidft_env%e_states(indexGS)%slater_det(1)%nelectrons_ab(2)
         ENDIF

         DO istate = 2, nstates

            indexES = index_true(istate)

            CALL state_pair_elements(tidft_env, indexGS, indexES, dipole_ao_xyz, &
                                     state_overlap, elements)
            normalization = SQRT(state_norm(indexGS)*state_norm(indexES))
            state_overlap = state_overlap/normalization
            IF (ABS(state_overlap) .GE. 1.0_dp) THEN
               CPABORT("An excited state coincides with the ground state")
            ENDIF

            trans_dipoles_from_GS(indexES, :) = &
               (elements(:)/normalization - state_overlap*dipole_GS(:))/ &
               SQRT(1.0_dp - state_overlap**2)

            IF (debug_mode) THEN
               ! the element of a symmetric (antisymmetric) operator does not change
               ! (changes its sign) when the two states are exchanged
               CALL state_pair_elements(tidft_env, indexES, indexGS, dipole_ao_xyz, &
                                        number_check(1), elements_reverse)
               IF (unit_nr > 0) THEN
                  WRITE (unit_nr, '(1X,A,I5,A,ES17.9E3)') "TIDFT-DEBUG| state", indexES, &
                     " overlap with the ground state", state_overlap
                  WRITE (unit_nr, '(1X,A,3ES17.9E3)') "TIDFT-DEBUG|   element           ", &
                     elements(:)/normalization
                  WRITE (unit_nr, '(1X,A,3ES17.9E3)') "TIDFT-DEBUG|   element, reversed ", &
                     elements_reverse(:)/normalization
                  WRITE (unit_nr, '(1X,A,3ES17.9E3)') "TIDFT-DEBUG|   element, projected", &
                     trans_dipoles_from_GS(indexES, :)
               ENDIF
               ! if the bra is a closed-shell determinant the element does not change when
               ! the alpha and beta orbitals of the ket are exchanged
               IF (flip_check) THEN
                  CALL slater_pair_elements(tidft_env, indexGS, indexES, .TRUE., dipole_ao_xyz, &
                                            number_check(1), elements_reverse)
                  IF (unit_nr > 0) THEN
                     WRITE (unit_nr, '(1X,A,3ES17.9E3)') "TIDFT-DEBUG|   element, flipped  ", &
                        elements_reverse(:)/normalization
                  ENDIF
               ENDIF
            ENDIF

            ! <I|r|J> = <I|grad|J>/(E_J - E_I) because [r,H] = grad. For a state that is
            ! degenerate with the ground state the ratio is not defined: no value is given
            IF (tidft_env%dipole_form .EQ. tddfpt_dipole_velocity) THEN
               excitationE = energies(indexES) - energies(indexGS)
               IF (excitationE .LT. degeneracy_threshold) THEN
                  dipole_defined(indexES) = .FALSE.
                  trans_dipoles_from_GS(indexES, :) = 0.0_dp
               ELSE
                  trans_dipoles_from_GS(indexES, :) = trans_dipoles_from_GS(indexES, :)/excitationE
               ENDIF
            ENDIF

         ENDDO

         IF (debug_mode) THEN
            IF (unit_nr > 0) THEN
               WRITE (unit_nr, '(1X,A,3ES17.9E3)') "TIDFT-DEBUG| ground-state element    ", dipole_GS(:)
            ENDIF
            ! With the AO overlap matrix in place of the operator the element is
            ! the number of electrons times the overlap of the states
            NULLIFY (overlap_as_operator)
            CALL dbcsr_allocate_matrix_set(overlap_as_operator, 1)
            CALL dbcsr_init_p(overlap_as_operator(1)%matrix)
            CALL dbcsr_copy(overlap_as_operator(1)%matrix, tidft_env%mat_s)
            DO istate = 1, nstates
               indexES = index_true(istate)
               CALL state_pair_elements(tidft_env, indexGS, indexES, overlap_as_operator, &
                                        state_overlap, number_check)
               IF (unit_nr > 0) THEN
                  WRITE (unit_nr, '(1X,A,I5,A,2ES22.14E3)') "TIDFT-DEBUG| state", indexES, &
                     " element of S, electrons*overlap", &
                     number_check(1), tidft_env%nelectrons*state_overlap
               ENDIF
               IF (flip_check) THEN
                  CALL slater_pair_elements(tidft_env, indexGS, indexES, .TRUE., overlap_as_operator, &
                                            state_overlap, number_check)
                  IF (unit_nr > 0) THEN
                     WRITE (unit_nr, '(1X,A,I5,A,2ES22.14E3)') "TIDFT-DEBUG| state", indexES, &
                        " the same with the ket flipped  ", &
                        number_check(1), tidft_env%nelectrons*state_overlap
                  ENDIF
               ENDIF
            ENDDO
            CALL dbcsr_deallocate_matrix_set(overlap_as_operator)
         ENDIF

         IF (nspins .EQ. 1) THEN
            IF (unit_nr > 0) THEN
               DO istate = 2, nstates
                  indexES = index_true(istate)
                  WRITE (unit_nr, '(1X,A,I5,3ES17.9E3)') "TIDFT-DEBUG| closed shell, computed", &
                     indexES, trans_dipoles_from_GS(indexES, :)
               ENDDO
            ENDIF
            trans_dipoles_from_GS(:, :) = 0.0_dp
            dipole_defined(:) = .TRUE.
         ENDIF

         IF (.NOT. ALL(dipole_defined)) THEN
            CALL integer_to_string(COUNT(.NOT. dipole_defined), count_str)
            WRITE (threshold_str, '(ES8.1E2)') degeneracy_threshold
            CALL cp_warn(__LOCATION__, &
                         "The velocity form of the transition dipole is not defined for "// &
                         TRIM(count_str)//" state(s) that are within "// &
                         TRIM(ADJUSTL(threshold_str))//" a.u. of the ground state: "// &
                         "their transition dipoles and oscillator strengths are not printed")
         ENDIF

         DEALLOCATE (state_norm, elements, elements_reverse, dipole_GS)

      ENDIF

      ! Compute the number of excited electrons
      DO ispin = 1, nspins

         ! Check if there are electrons of this spin
         IF (tidft_env%e_states(indexGS)%slater_det(idet)%nelectrons_ab(ispin) .GT. 0) THEN

            DO istate = 2, nstates

               indexES = index_true(istate)

               ! tempNO1 = D.T_GS
               CALL dbcsr_create(tempNO1, &
                       template=tidft_env%mat_sigma(indexGS, indexGS, idet, ispin))
               CALL dbcsr_create(tempNO2, &
                       template=tidft_env%mat_sigma(indexGS, indexGS, idet, ispin))

               ! tempNO1 = sigma_(0I) . siginv_(II)
               IF (indexGS .LE. indexES) THEN
                  CALL dbcsr_multiply("N", "N", 1.0_dp, &
                          tidft_env%mat_sigma_inv(indexGS, idet, ispin), &
                          tidft_env%mat_sigma(indexGS, indexES, idet, ispin), &
                          0.0_dp, tempNO1, &
                          filter_eps=tidft_env%eps_filter)
                  CALL dbcsr_multiply("T", "N", 1.0_dp, &
                          tidft_env%mat_sigma(indexGS, indexES, idet, ispin), &
                          tempNO1, &
                          0.0_dp, tempNO2, &
                          filter_eps=tidft_env%eps_filter)
               ELSE
                  ! Note the transpose
                  CALL dbcsr_multiply("N", "T", 1.0_dp, &
                          tidft_env%mat_sigma_inv(indexGS, idet, ispin), &
                          tidft_env%mat_sigma(indexES, indexGS, idet, ispin), &
                          0.0_dp, tempNO1, &
                          filter_eps=tidft_env%eps_filter)
                  CALL dbcsr_multiply("N", "N", 1.0_dp, &
                          tidft_env%mat_sigma(indexES, indexGS, idet, ispin), &
                          tempNO1, &
                          0.0_dp, tempNO2, &
                          filter_eps=tidft_env%eps_filter)
               ENDIF

               ! exc_no(ES,ispin) = Trace [ siginv_II . sigma_I0 . siginv_00 . sigma_0I] =
               !                  = Trace [ Rho_I . Rho_0 ]
               CALL dbcsr_dot( &
                       tidft_env%mat_sigma_inv(indexES, idet, ispin), &
                       tempNO2, &
                       excitation_number(indexES, ispin))

               excitation_number(indexES, ispin) = &
                  tidft_env%e_states(indexGS)%slater_det(idet)%nelectrons_ab(ispin) - &
                  excitation_number(indexES, ispin)

               CALL dbcsr_release(tempNO2)
               CALL dbcsr_release(tempNO1)

            ENDDO ! excited states

         ENDIF ! non-zero electrons

      ENDDO

      IF (nspins == 1) THEN
         excitation_number(:, 2) = excitation_number(:, 1)
      END IF

      ! Print header
      IF (tidft_env%restricted) THEN
         IF (tidft_env%unpairings .EQ. 0) THEN
            IF (tidft_env%desired_multip.EQ.1) THEN
               lsd_str = 'R'
            ELSE
               lsd_str = 'RO'
            ENDIF
         ELSE
            lsd_str = 'RO'
         ENDIF
      ELSE
         lsd_str = 'U'
      ENDIF

      IF (unit_nr > 0) THEN
         CALL integer_to_string(tidft_env%desired_multip, mult_str)

         WRITE (unit_nr, '()')
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)
         IF (nspins .EQ. 1) THEN
            WRITE (unit_nr, '(1X,A,A)') TRIM(lsd_str), &
               "-TIDFT states of multiplicity 1: closed-shell Slater determinants"
         ELSE IF (tidft_env%triplet_correction) THEN
            WRITE (unit_nr, '(1X,A,A)') TRIM(lsd_str), &
               "-TIDFT states of multiplicity 1: two Slater determinants per state"
         ELSE
            ! one determinant is not a spin eigenstate in general, so no multiplicity is printed
            CALL integer_to_string(tidft_env%desired_multip - 1, mult_str)
            WRITE (unit_nr, '(1X,A,A,A)') TRIM(lsd_str), &
               "-TIDFT states: single Slater determinants, N(alpha) - N(beta) = ", TRIM(mult_str)
         ENDIF
         IF (dipoles_computed) THEN
            IF (tidft_env%dipole_form .EQ. tddfpt_dipole_velocity) THEN
               WRITE (unit_nr, '(1X,A)') "Transition dipoles calculated using velocity formulation"
            ELSE
               WRITE (unit_nr, '(1X,A)') "Transition dipoles calculated using length formulation"
            ENDIF
         ENDIF
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)

         WRITE (unit_nr, '(1X,6X,A5,A5,A20,A7,A27,A9)') &
            "Exct", &
            "SCF", &
            "SCF energy", &
            "Exct", &
            "Transition dipole (a.u.)", &
            "Oscl str"
         WRITE (unit_nr, '(1X,6X,A5,A5,A20,A7,3A9,A9)') &
            "no.", &
            "no.", &
            "(a.u.)", &
            "(eV)", &
            "x", "y", "z", &
            "(a.u.)"
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)
      ENDIF

      ! Include the GS into the print out
      IF (unit_nr > 0) THEN

         WRITE (unit_nr, '(1X,A6,I5,I5,F20.10,F7.2,3ES9.1E2,ES9.2E2)') &
            "TIDFT|", &
            0, &
            indexGS, &
            tidft_env%e_states(indexGS)%state_energy, &
            0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp

      END IF

      ! Print excited-state info state-by-state
      DO istate = 2, nstates

         indexES = index_true(istate) ! istate - incremental index, indexES - index in TIDFT arrays

         excitationE = energies(indexES) - energies(indexGS)
         tidft_env%e_states(indexES)%excitation_energy = excitationE

         ! zero is stored for a state without a defined transition dipole
         osc_strength = 2.0_dp/3.0_dp * excitationE * &
            accurate_dot_product(trans_dipoles_from_GS(indexES, :), trans_dipoles_from_GS(indexES, :))
         tidft_env%e_states(indexES)%osc_strength = osc_strength

         IF (unit_nr > 0) THEN

            IF (dipole_defined(indexES)) THEN
               WRITE (unit_nr, '(1X,A6,I5,I5,F20.10,F7.2,3ES9.1E2,ES9.2E2)') &
                  "TIDFT|", &
                  istate-1, &
                  indexES, &
                  tidft_env%e_states(indexES)%state_energy, &
                  excitationE*evolt, &
                  trans_dipoles_from_GS(indexES, 1:nderivs), &
                  osc_strength
            ELSE
               WRITE (unit_nr, '(1X,A6,I5,I5,F20.10,F7.2,4A9)') &
                  "TIDFT|", &
                  istate-1, &
                  indexES, &
                  tidft_env%e_states(indexES)%state_energy, &
                  excitationE*evolt, &
                  "n/a", "n/a", "n/a", "n/a"
            ENDIF

         END IF

      ENDDO

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)
         IF (nspins .EQ. 1) THEN
            WRITE (unit_nr, '(T2,A)') &
               "The transition dipoles are zero: closed-shell determinants that are orthogonal"
            WRITE (unit_nr, '(T2,A)') &
               "to the ground state differ from it in two spin orbitals at least."
         ELSE IF (tidft_env%desired_multip .EQ. 1 .AND. .NOT. tidft_env%triplet_correction) THEN
            WRITE (unit_nr, '(T2,A)') &
               "A determinant with unpaired electrons and N(alpha) = N(beta) is not a singlet:"
            WRITE (unit_nr, '(T2,A)') &
               "it mixes singlet and triplet. For a singly excited determinant the oscillator"
            WRITE (unit_nr, '(T2,A)') &
               "strength of the singlet is about twice the printed value."
         ENDIF
         IF (.NOT. ALL(dipole_defined)) THEN
            WRITE (unit_nr, '(T2,A,ES7.1E2,A)') &
               "n/a: the state is within ", degeneracy_threshold, &
               " a.u. of the ground state. The velocity"
            WRITE (unit_nr, '(T2,A)') &
               "form divides by the excitation energy and is not defined for such states."
         ENDIF
      ENDIF

      ! Second table
      IF (unit_nr > 0) THEN
         CALL integer_to_string(tidft_env%desired_multip, mult_str)

         WRITE (unit_nr, '()')
         WRITE (unit_nr, '(1X,6X,A5,A5,A42)') &
            "Exct", &
            "SCF", &
            "No. of excited electrons"
         WRITE (unit_nr, '(1X,6X,A5,A5,3A14)') &
            "no.", &
            "no.", &
            "Alpha", &
            "Beta", &
            "Total"
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)
      ENDIF

      ! Include the GS into the print out
      IF (unit_nr > 0) THEN

         WRITE (unit_nr, '(1X,A6,I5,I5,3F14.10)') &
            "TIDFT|", &
            0, &
            indexGS, &
            0.0_dp, &
            0.0_dp, &
            0.0_dp

      END IF

      ! Print excited-state info state-by-state
      DO istate = 2, nstates

         indexES = index_true(istate) ! istate - index of increasing energy, indexES - index if TIDFT arrays

         IF (unit_nr > 0) THEN

            WRITE (unit_nr, '(1X,A6,I5,I5,3F14.10)') &
               "TIDFT|", &
               istate-1, &
               indexES, &
               excitation_number(indexES, 1), &
               excitation_number(indexES, 2), &
               SUM(excitation_number(indexES,:))

         END IF

      ENDDO

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)
      ENDIF

      ! ==================================
      ! Print population analysis
      ALLOCATE(mat_proj(nspins))
      ALLOCATE(fake_e_per_block(1))
      fake_e_per_block(:) = -1

      !idet = 1

      DO istate = 1, nstates

         indexES = index_true(istate) ! istate - index of increasing energy, indexES - index if TIDFT arrays

         DO ispin = 1, nspins

            CALL dbcsr_create(mat_proj(ispin), template=tidft_env%mat_s)

            ! Create projectors only if there are electrons of this spin
            IF (tidft_env%e_states(indexES)%slater_det(idet)%nelectrons_ab(ispin).GT.0) THEN

               ! compute projectors from electronic states
               CALL almo_scf_t_to_proj(t=tidft_env%e_states(indexES)%slater_det(idet)%mat_t(ispin), &
                                       p=mat_proj(ispin), &
                                       eps_filter=tidft_env%eps_filter, &
                                       orthog_orbs=.FALSE., &
                                       nocc_of_domain=fake_e_per_block, &
                                       s=tidft_env%mat_s, &
                                       ! RZK-WARNING: sigma and sigma_inv will be overwritten
                                       sigma=tidft_env%mat_sigma(indexES,indexES,idet,ispin), &
                                       sigma_inv=tidft_env%mat_sigma_inv(indexES,idet,ispin), &
                                       use_guess=.FALSE., &
                                       smear=tidft_env%smear, &
                                       algorithm=tidft_env%sigma_inv_algorithm, &
                                       !eps_lanczos=tidft_env%eps_lanczos, &
                                       !max_iter_lanczos=tidft_env%max_iter_lanczos, &
                                       !inv_eps_factor=tidft_env%matrix_iter_eps_error_factor, &
                                       para_env=tidft_env%para_env, &
                                       blacs_env=tidft_env%blacs_env)

            ENDIF

         ENDDO ! ispin

         ! compute dm from the projector(s)
         IF (nspins == 1) THEN
            CALL dbcsr_scale(mat_proj(1), 2.0_dp)
         ENDIF

         ! copy DM/projector into qs_env
         CALL tidft_dm_to_qs_env(qs_env, mat_proj)
         ! perform population analysis
         CALL mulliken_population_analysis(qs_env, &
                 output_unit = unit_nr, &
                 print_level = 2)

         ! re-compute projector from the dm
         IF (nspins == 1) THEN
            CALL dbcsr_scale(mat_proj(1), 0.5_dp)
         ENDIF

         DO ispin = 1, nspins
            CALL dbcsr_release(mat_proj(ispin))
         ENDDO

      ENDDO ! istate

      CALL nto_analysis(qs_env, tidft_env)

      DEALLOCATE(mat_proj)
      DEALLOCATE(fake_e_per_block)
      ! ==================================

      IF (dipoles_computed) CALL dbcsr_deallocate_matrix_set(dipole_ao_xyz)
      DEALLOCATE(excitation_number)
      DEALLOCATE(dipole_defined)
      DEALLOCATE(trans_dipoles_from_GS)
      DEALLOCATE(energies) 
      DEALLOCATE(energies_temp) 
      DEALLOCATE(index_true)

      CALL timestop(handle)

   END SUBROUTINE tidft_postprocess

! **************************************************************************************************
!> \brief Overlap and matrix elements of spin-free one-electron operators between two states.
!>        A state is one Slater determinant D or, for spin-pure open-shell singlets, the
!>        combination D + Dbar, where Dbar is D with its alpha and beta orbitals exchanged
!>        (D - Dbar is the triplet). Exchanging the spin labels of both determinants does
!>        not change an element, so that
!>           <D_I + Dbar_I|O|D_J + Dbar_J> = 2 ( <D_I|O|D_J> + <D_I|O|Dbar_J> )
!>        The factor of two is left out here for all pairs of states. It cancels when the
!>        elements are divided by the norms of the states obtained from this routine.
!> \param tidft_env ...
!> \param state_bra index of the bra state
!> \param state_ket index of the ket state
!> \param operators matrices of the operators in the AO basis
!> \param overlap overlap of the two states, not normalized
!> \param elements element of each operator, not normalized
!> \par History
!>       2026.12 created
! **************************************************************************************************
   SUBROUTINE state_pair_elements(tidft_env, state_bra, state_ket, operators, overlap, elements)

      TYPE(tidft_env_type), INTENT(IN)                   :: tidft_env
      INTEGER, INTENT(IN)                                :: state_bra, state_ket
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: operators
      REAL(kind=dp), INTENT(OUT)                         :: overlap
      REAL(kind=dp), DIMENSION(:), INTENT(OUT)           :: elements

      REAL(kind=dp)                                      :: overlap_flip
      REAL(kind=dp), ALLOCATABLE, DIMENSION(:)           :: elements_flip

      CALL slater_pair_elements(tidft_env, state_bra, state_ket, .FALSE., operators, &
                                overlap, elements)

      IF (tidft_env%triplet_correction) THEN
         ALLOCATE (elements_flip(SIZE(elements)))
         CALL slater_pair_elements(tidft_env, state_bra, state_ket, .TRUE., operators, &
                                   overlap_flip, elements_flip)
         overlap = overlap + overlap_flip
         elements(:) = elements(:) + elements_flip(:)
         DEALLOCATE (elements_flip)
      ENDIF

   END SUBROUTINE state_pair_elements

! **************************************************************************************************
!> \brief Overlap and matrix elements of spin-free one-electron operators between the first
!>        Slater determinants of two states. The orbitals of the two determinants are not
!>        orthogonal to each other, so the elements are obtained from the overlap matrices
!>        of the orbitals, sigma = T_bra^T.S.T_ket, of the two spin channels:
!>           <bra|ket>   = det(sigma_alpha) * det(sigma_beta)
!>           <bra|O|ket> = c_alpha * det(sigma_beta) + c_beta * det(sigma_alpha)
!>           c_spin      = Trace[ T_bra^T.O.T_ket.adj(sigma_spin) ]
!>        The adjugate is used because sigma is singular when the determinants are orthogonal.
!> \param tidft_env ...
!> \param state_bra index of the bra state
!> \param state_ket index of the ket state
!> \param flip_ket exchange the alpha and beta orbitals of the ket determinant
!> \param operators matrices of the operators in the AO basis
!> \param overlap overlap of the two determinants, not normalized
!> \param elements element of each operator, not normalized
!> \par History
!>       2026.12 created
! **************************************************************************************************
   SUBROUTINE slater_pair_elements(tidft_env, state_bra, state_ket, flip_ket, operators, &
                                   overlap, elements)

      TYPE(tidft_env_type), INTENT(IN)                   :: tidft_env
      INTEGER, INTENT(IN)                                :: state_bra, state_ket
      LOGICAL, INTENT(IN)                                :: flip_ket
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: operators
      REAL(kind=dp), INTENT(OUT)                         :: overlap
      REAL(kind=dp), DIMENSION(:), INTENT(OUT)           :: elements

      CHARACTER(LEN=*), PARAMETER :: routineN = 'slater_pair_elements'

      INTEGER                                            :: handle, ichannel, iop, ispin_bra, &
                                                            ispin_ket, nmos, nops
      REAL(kind=dp), DIMENSION(2)                        :: det_sigma
      REAL(kind=dp), ALLOCATABLE, DIMENSION(:, :)        :: contraction
      TYPE(dbcsr_type)                                   :: op_t_adj, sigma, t_adj

      CALL timeset(routineN, handle)

      nops = SIZE(operators)
      CPASSERT(SIZE(elements) .EQ. nops)
      ALLOCATE (contraction(nops, 2))
      contraction(:, :) = 0.0_dp
      ! the determinant of an empty matrix, for a spin channel without electrons
      det_sigma(:) = 1.0_dp

      DO ichannel = 1, 2

         ispin_bra = ichannel
         ispin_ket = ichannel
         IF (flip_ket) ispin_ket = 3 - ichannel

         nmos = tidft_env%e_states(state_bra)%slater_det(1)%nelectrons_ab(ispin_bra)
         IF (nmos .NE. tidft_env%e_states(state_ket)%slater_det(1)%nelectrons_ab(ispin_ket)) THEN
            CPABORT("The two determinants have different numbers of electrons in a spin channel")
         ENDIF
         IF (nmos .EQ. 0) CYCLE

         ! closed-shell determinants keep one set of orbitals for both spin channels
         ispin_bra = MIN(ispin_bra, tidft_env%nspins)
         ispin_ket = MIN(ispin_ket, tidft_env%nspins)

         ASSOCIATE (t_bra => tidft_env%e_states(state_bra)%slater_det(1)%mat_t(ispin_bra), &
                    t_ket => tidft_env%e_states(state_ket)%slater_det(1)%mat_t(ispin_ket))

            CALL matrix_layout( &
                    matrix_ao_template=tidft_env%mat_s, &
                    matrix_new=sigma, &
                    name_new='m_sig_pair', &
                    orbital_type_new=(/almo_mat_dim_occ, almo_mat_dim_occ/), &
                    suggested_mo_blk_size=tidft_env%suggested_mo_block_size, &
                    symmetry_new=dbcsr_type_no_symmetry, &
                    nmos=(/nmos, nmos/))

            CALL get_overlap(bra=t_bra, ket=t_ket, &
                             overlap=sigma, &
                             metric=tidft_env%mat_s, &
                             retain_overlap_sparsity=.FALSE., &
                             eps_filter=tidft_env%eps_filter)

            ! sigma is replaced with its adjugate
            CALL cp_dbcsr_adjugate(matrix=sigma, &
                                   det=det_sigma(ichannel), &
                                   para_env=tidft_env%para_env, &
                                   blacs_env=tidft_env%blacs_env)

            ! t_adj = T_ket.adj(sigma)
            CALL dbcsr_create(t_adj, template=t_bra)
            CALL dbcsr_multiply("N", "N", 1.0_dp, &
                                t_ket, sigma, &
                                0.0_dp, t_adj, &
                                filter_eps=tidft_env%eps_filter)

            ! c = Trace[ T_bra^T.(O.t_adj) ]
            CALL dbcsr_create(op_t_adj, template=t_bra)
            DO iop = 1, nops
               CALL dbcsr_multiply("N", "N", 1.0_dp, &
                                   operators(iop)%matrix, t_adj, &
                                   0.0_dp, op_t_adj, &
                                   filter_eps=tidft_env%eps_filter)
               CALL dbcsr_dot(t_bra, op_t_adj, contraction(iop, ichannel))
            ENDDO

            CALL dbcsr_release(op_t_adj)
            CALL dbcsr_release(t_adj)
            CALL dbcsr_release(sigma)

         END ASSOCIATE

      ENDDO

      overlap = det_sigma(1)*det_sigma(2)
      elements(:) = contraction(:, 1)*det_sigma(2) + contraction(:, 2)*det_sigma(1)

      DEALLOCATE (contraction)

      CALL timestop(handle)

   END SUBROUTINE slater_pair_elements

! *****************************************************************************
!> \brief NTO analysis
!> \par History
!>       2024.07 created [Rustam Z Khaliullin]
!> \author Rustam Z. Khaliullin
! **************************************************************************************************
   SUBROUTINE nto_analysis(qs_env, tidft_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tidft_env_type), INTENT(INOUT)                :: tidft_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'nto_analysis'

      TYPE(cp_logger_type), POINTER                      :: logger
      INTEGER                                            :: handle, &
                                                            nfullcols_total, &
                                                            nfullrows_total, &
                                                            unit_nr, &
                                                            nspins, &
                                                            nstates, &
                                                            idet, &
                                                            istate, &
                                                            ispin, &
                                                            ivirtual, &
                                                            norbs, &
                                                            indexGS, &
                                                            indexES
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: evects
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      REAL(kind=dp), DIMENSION(:), ALLOCATABLE           :: excitation_energies, &
                                                            energies_temp, &
                                                            ostrength
      INTEGER, DIMENSION(:), ALLOCATABLE                 :: index_true
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(dbcsr_type)                                   :: tempNOcc, &
                                                            tempVOcc
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(orbital_set_type)                             :: orbital_set

      CALL timeset(routineN, handle)

      ! get a useful output_unit
      logger => cp_get_default_logger()
      IF (logger%para_env%is_source()) THEN
         unit_nr = cp_logger_get_default_unit_nr(logger, local=.TRUE.)
      ELSE
         unit_nr = -1
      ENDIF

      nspins = tidft_env%nspins
      nstates = tidft_env%nstates
      idet = 1 ! RZK-WARNING: "mixed" state is used, but there is no theoretical foundation for it

      ! Sort excitations
      ALLOCATE(index_true(nstates))
      ALLOCATE(energies_temp(nstates))
      DO istate = 1, nstates
         energies_temp(istate) = tidft_env%e_states(istate)%state_energy
      ENDDO
      CALL sort(energies_temp, nstates, index_true)
      DEALLOCATE(energies_temp)
      indexGS = index_true(1)

      ! STEP 1. Convert ground-state MOs to tddfpt_ground_state_mos
      ! Only occupied MOs are required for NTO printing and
      ! only occupied MOs are created: fm matrix for gs_mos(ispin)%mos_occ
      NULLIFY(gs_mos)
      ALLOCATE(gs_mos(nspins))
      DO ispin = 1, nspins

         ! Convert T(GS) into fm format
         CALL dbcsr_get_info( &
                 tidft_env%e_states(indexGS)%slater_det(idet)%mat_t(ispin), &
                 nfullrows_total=nfullrows_total, &
                 nfullcols_total=nfullcols_total)

         IF (nfullcols_total .GT. 0) THEN

            NULLIFY (fm_struct)
            CALL cp_fm_struct_create(fm_struct, &
                    context=tidft_env%blacs_env, &
                    nrow_global=nfullrows_total, &
                    ncol_global=nfullcols_total, &
                    para_env=tidft_env%para_env)
            NULLIFY(gs_mos(ispin)%mos_occ)
            ALLOCATE(gs_mos(ispin)%mos_occ)
            CALL cp_fm_create(gs_mos(ispin)%mos_occ, fm_struct, name="gs_T")
            CALL cp_fm_struct_release(fm_struct)

            CALL copy_dbcsr_to_fm( &
                    tidft_env%e_states(indexGS)%slater_det(idet)%mat_t(ispin), &
                    gs_mos(ispin)%mos_occ)

         ENDIF

      ENDDO

      ! Prepare storage to call canonical orbtials
      ! It is re-used in the state loop
      ! The first index is spin, the second is occ/virt
      ALLOCATE(orbital_set%orbital_list(nspins, 2))
      DO ispin = 1, nspins
         DO ivirtual = 1, 2
            IF (ivirtual .EQ. 1) THEN
               CALL dbcsr_get_info(tidft_env%mat_sigma_inv(indexGS,idet,ispin), nfullrows_total=norbs)
            ELSE
               CALL dbcsr_get_info(tidft_env%mat_sigma_vv(indexGS,idet,ispin), nfullrows_total=norbs)
            ENDIF
            orbital_set%orbital_list(ispin, ivirtual)%norbs = norbs
            IF (norbs .GT. 0) THEN
               ALLOCATE(orbital_set%orbital_list(ispin, ivirtual)%orb_energy(norbs))
            ENDIF
         ENDDO
      ENDDO

      ALLOCATE (evects(nspins, nstates - 1))
      ALLOCATE (excitation_energies(nstates - 1))
      ALLOCATE (ostrength(nstates - 1))

      DO istate = 2, nstates

         ! istate - incremental index, indexES - index in TIDFT arrays
         indexES = index_true(istate)

         ! Store excitation energy in the correct order
         excitation_energies(istate - 1) = &
            tidft_env%e_states(indexES)%excitation_energy

         ! Store oscillator strengths in the correct order
         ostrength(istate - 1) = &
            tidft_env%e_states(indexES)%osc_strength

         ! STEP 2. Compute canonical orbitals. Perhaps, it is better to do
         ! this outside NTO subroutine.

         CALL construct_canonical_orbitals(tidft_env, estate = indexES, &
                 orbital_set = orbital_set)

         ! STEP 3. Compute X(I) = Q(0).S.T(I) = V(0).V(0)^t.S.T(I)
         ! Sigma_VV is not necessary because canonical orbitals are
         ! orthogonal
         DO ispin = 1, nspins

            CALL dbcsr_get_info( &
                    tidft_env%e_states(indexES)%slater_det(idet)%mat_t(ispin), &
                    nfullcols_total=norbs)

            IF (norbs .GT. 0) THEN

               CALL dbcsr_create(tempNOcc, &
                       template=tidft_env%e_states(indexES)%slater_det(idet)%mat_t(ispin), &
                       matrix_type=dbcsr_type_no_symmetry)
               CALL dbcsr_create(tempVOcc, &
                       template=tidft_env%e_states(indexES)%slater_det(idet)%mat_vo(ispin), &
                       matrix_type=dbcsr_type_no_symmetry)

               CALL dbcsr_multiply("N", "N", 1.0_dp, &
                       tidft_env%mat_s, &
                       tidft_env%e_states(indexES)%slater_det(idet)%mat_t(ispin), &
                       0.0_dp, tempNOcc, &
                       filter_eps=tidft_env%eps_filter)

               CALL dbcsr_multiply("T", "N", 1.0_dp, &
                       tidft_env%e_states(indexGS)%slater_det(idet)%mat_v(ispin), &
                       tempNOcc, &
                       0.0_dp, tempVOcc, &
                       filter_eps=tidft_env%eps_filter)

               CALL dbcsr_multiply("N", "N", 1.0_dp, &
                       tidft_env%e_states(indexGS)%slater_det(idet)%mat_v(ispin), &
                       tempVOcc, &
                       0.0_dp, tempNOcc, &
                       filter_eps=tidft_env%eps_filter)

               ! STEP 4. Convert X into fm format and place fm matrix in the
               ! correct order.
               CALL dbcsr_get_info( &
                       tempNOcc, &
                       nfullrows_total=nfullrows_total, &
                       nfullcols_total=nfullcols_total)

               NULLIFY (fm_struct)
               CALL cp_fm_struct_create(fm_struct, context=tidft_env%blacs_env, &
                       nrow_global=nfullrows_total, &
                       ncol_global=nfullcols_total, &
                       para_env=tidft_env%para_env)
               ! Note that evects are ordered in increasing excitation
               ! energy
               CALL cp_fm_create(evects(ispin, istate-1), fm_struct, name="fm_X")
               CALL cp_fm_struct_release(fm_struct)

               CALL copy_dbcsr_to_fm(tempNOcc, evects(ispin, istate-1))
               !CALL dbcsr_print(tempNOcc)
               !CALL cp_fm_write_formatted(evects(ispin, istate-1), unit_nr, "ES EIGENVECTORS")

               CALL dbcsr_release(tempNOcc)
               CALL dbcsr_release(tempVOcc)

            ENDIF ! non-zero orbitals

         ENDDO ! loop over spins

      ENDDO ! loop over electronic states

      ! Clean up orbital_set - storage for orbital energies
      DO ispin = 1, nspins
         DO ivirtual = 1, 2
            IF ( orbital_set%orbital_list(ispin, ivirtual)%norbs .GT. 0 ) THEN
               DEALLOCATE(orbital_set%orbital_list(ispin, ivirtual)%orb_energy)
            ENDIF
         ENDDO
      ENDDO
      DEALLOCATE(orbital_set%orbital_list)

      CALL get_qs_env(qs_env, matrix_s=matrix_s)
      ! STEP 5. Call the TDDFPT NTO analysis to transform X into NTOs
      ! and print results.
      CALL tddfpt_print_nto_analysis( &
              qs_env = qs_env, &
              evects = evects, &
              evals = excitation_energies, &
              ostrength = ostrength, &
              gs_mos = gs_mos, &
              !matrix_s = tidft_env%mat_s, &
              matrix_s = matrix_s(1)%matrix, &
              print_section = tidft_env%tidft_print_section)

      ! Clean up fm excitation matrices
      ! It is assumed that all states have the
      ! same number of alpha nad beta electrons
      DO ispin = 1, nspins
         CALL dbcsr_get_info( &
                 tidft_env%e_states(indexGS)%slater_det(idet)%mat_t(ispin), &
                 nfullcols_total=norbs)
         IF (norbs .GT. 0) THEN
            DO istate = 2, nstates
               CALL cp_fm_release(evects(ispin, istate-1))
            ENDDO ! loop over electronic states
         ENDIF
      ENDDO ! loop over spins
      DEALLOCATE (evects)

      DEALLOCATE(excitation_energies)
      DEALLOCATE(ostrength)

      DO ispin = nspins, 1, -1
         IF (ASSOCIATED(gs_mos(ispin)%mos_occ)) THEN
            CALL cp_fm_release(gs_mos(ispin)%mos_occ)
            DEALLOCATE (gs_mos(ispin)%mos_occ)
         END IF
      ENDDO
      DEALLOCATE(gs_mos)

      DEALLOCATE(index_true)

      CALL timestop(handle)

   END SUBROUTINE nto_analysis

END MODULE tidft_post_scf

