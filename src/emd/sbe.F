!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Main structure of the semiconductor Bloch equations (SBE) code
!> \author Stepan Marek
!> \date 10.2025
! **************************************************************************************************
MODULE sbe
   USE cell_types,                      ONLY: cell_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_release_p
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type,&
                                              cp_to_string
   USE cp_output_handling,              ONLY: cp_add_iter_level,&
                                              cp_iterate,&
                                              cp_print_key_should_output,&
                                              cp_rm_iter_level
   USE efield_utils,                    ONLY: make_field
   USE force_env_types,                 ONLY: force_env_get,&
                                              force_env_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_k_r_trafo_simple,         ONLY: groups_to_kp,&
                                              replicate_rs_matrices,&
                                              rs_to_kp
   USE kpoint_types,                    ONLY: kpoint_type
   USE mathconstants,                   ONLY: twopi
   USE mathlib,                         ONLY: gemm_square,&
                                              invcmat,&
                                              vector_product
   USE particle_types,                  ONLY: particle_type
   USE qs_energy_init,                  ONLY: qs_energies_init
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_scf,                          ONLY: scf
   USE sbe_io,                          ONLY: &
        output_current, output_field, output_ham_rs_restart, output_occupation_file, &
        output_occupations_kp_file, output_run_info, prepare_bandstructure, print_bandstructure, &
        read_ham_rs_restart
   USE sbe_methods,                     ONLY: add_current_kp,&
                                              add_occ_numbers_kp,&
                                              diagonalize_ham_zero,&
                                              get_damping_term,&
                                              init_densmat_at_kp,&
                                              nonidempot_metric,&
                                              propagate_field
   USE sbe_types,                       ONLY: get_moments_rs_dbcsr,&
                                              ikp_in_dist,&
                                              init_sbe_env,&
                                              release_sbe_env,&
                                              sbe_env_type
   USE sbe_utils,                       ONLY: print_sbe_header_info
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'sbe'
   ! Image groups pay from this many images per group on: a group term costs about two image terms, so at
   ! four images per group the groups halve the work
   INTEGER, PARAMETER, PRIVATE :: min_images_per_group = 4
   ! Bytes of stored group sums per rank: they come on top of the replicated real-space arrays, so above the
   ! cap a run that fits with image sums could run out of memory
   INTEGER(KIND=int_8), PARAMETER, PRIVATE :: max_group_sum_bytes = 2_int_8**30
   ! Bytes of kept k-point matrices per rank, on top of the replicated real-space arrays as the group sums are; with
   ! one spin those sums take 128 n_grp n_ao^2 bytes per k-point against the store's 112 n_ao^2 + 8 n_ao, so under
   ! the same cap the store fits whenever the groups do
   INTEGER(KIND=int_8), PARAMETER, PRIVATE :: max_kp_store_bytes = max_group_sum_bytes
   ! Largest |H0(-R)^T - H0(R)| relative to the largest |H0| element before SBE warns: far above the noise of QS's
   ! H0 (2e-9 with RI-HFX); a restart file whose images belong to other cells mixes blocks of different cells
   REAL(KIND=dp), PARAMETER, PRIVATE :: ham_zero_defect_rel_eps = 1.0E-6_dp

   PUBLIC :: run_propagation_sbe

CONTAINS
! **************************************************************************************************
!> \brief Runs the electron-only real time SBE propagation
!> \param force_env ...
!> \date 10.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE run_propagation_sbe(force_env)
      TYPE(force_env_type), POINTER                      :: force_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'run_propagation_sbe'

      COMPLEX(KIND=dp), DIMENSION(3)                     :: current_induced, total_current
      INTEGER                                            :: handle, i, i_local, i_step, j, unit_nr
      LOGICAL                                            :: do_band_occs, do_current_induced_output, &
                                                            do_current_output, do_info, do_kp_occs
      REAL(KIND=dp)                                      :: max_buffer, max_ham_zero_defect
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: local_eigvals
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: global_eigvals
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp, moments_rs_img
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(sbe_env_type), POINTER                        :: sbe_env

      unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) CALL print_sbe_header_info(unit_nr)

      CALL force_env_get(force_env, qs_env=qs_env)

      ! Allocate the basics
      CALL qs_energies_init(qs_env, calc_forces=.FALSE.)

      ! Initialize the environment
      NULLIFY (sbe_env)
      CALL init_sbe_env(sbe_env, force_env)
      IF (unit_nr > 0) WRITE (unit_nr, "(A29,I51)") " SBE| Number of mirror images", sbe_env%n_images
      IF (unit_nr > 0) WRITE (unit_nr, "(A52,E25.3,A3)") &
         " SBE| Approximate memory per rank for overlap matrix", REAL(sbe_env%n_spin, KIND=dp)* &
         REAL(sbe_env%n_images, KIND=dp)*REAL(sbe_env%n_ao, KIND=dp)*REAL(sbe_env%n_ao, KIND=dp)/ &
         (1024.0_dp*1024.0_dp*1024.0_dp), "GiB"

      ! Read restart file if it exists, run scf otherwise
      ! Calculates and distributes the equilibrium Hamiltonian
      CALL read_restart_or_run_scf(sbe_env, qs_env)
      ! QS stores the same-atom blocks of H0 at R and -R separately (replicate_rs_matrices mirrors only cross-atom
      ! blocks), so H0(-R)^T = H0(R) holds only to their accuracy; symmetrised before the image lists and every
      ! reader of H0(R), so that H0(k) and ∂H0/∂k are Hermitian up to rounding
      CALL symmetrize_rs_images(sbe_env%ham_zero_rs, sbe_env%kpoints, max_ham_zero_defect)
      IF (unit_nr > 0) WRITE (unit_nr, "(A,T59,ES22.3)") " SBE| Largest |H0(-R)^T - H0(R)| before symmetrising [Ha]", &
         max_ham_zero_defect
      ! The restart file stores no cell per image, so a file whose images belong to other cells passes its check
      IF (max_ham_zero_defect > ham_zero_defect_rel_eps*MAXVAL(ABS(sbe_env%ham_zero_rs))) THEN
         CALL cp_warn(__LOCATION__, &
                      "The largest |H0(-R)^T - H0(R)| exceeds 1e-6 times the largest |H0| element, far above "// &
                      "numerical noise. SBE nevertheless continues with the symmetrised H0. If H0 was read from "// &
                      "the restart Hamiltonian file (DFT%REAL_TIME_PROPAGATION%PRINT%RESTART_HAM), remove it so "// &
                      "that SBE recomputes H0 by the SCF: the file's check of cell and atoms does not see images "// &
                      "that belong to other cells.")
      END IF
      CALL get_nonzero_images(sbe_env%ham_zero_rs, sbe_env%nonzero_img_ham_zero)

      ! Distribute the S matrix
      ! Needed here, as bandstructure already uses S^{-1}
      CALL get_qs_env(qs_env, matrix_s_kp=matrix_s_kp, kpoints=kpoints)
      CALL replicate_rs_matrices(matrix_s_kp, kpoints, sbe_env%overlap_rs, sbe_env%kpoints%cell_to_index, 1)
      CALL get_nonzero_images(sbe_env%overlap_rs, sbe_env%nonzero_img_overlap)

      ! Prepare and print the equilibrium bandstructure
      ! Is relevant for cases, where the excited state k-path differs from equilibrium one
      CALL prepare_bandstructure(sbe_env%n_spin, sbe_env%n_ao, &
                                 sbe_env%kset_dist, sbe_env%kset_nkp, sbe_env%kpoints, &
                                 local_eigvals, global_eigvals)

      CALL calculate_local_bandstructure(sbe_env, local_eigvals)

      ! Print initial bandstructure
      ! local_eigvals and global_eigvals are deallocated there, based on where they were allocated before
      CALL print_bandstructure(sbe_env%bandstructure_section, &
                               sbe_env%kpoints, sbe_env%kset_dist, sbe_env%kset_xkp, &
                               local_eigvals, global_eigvals)

      ! Calculate and distribute the dipole matrices
      NULLIFY (moments_rs_img)
      ALLOCATE (moments_rs_img(3, sbe_env%n_images))
      CALL get_moments_rs_dbcsr(qs_env, moments_rs_img, sbe_env%sab_all)
      CALL replicate_rs_matrices(moments_rs_img, sbe_env%kpoints, &
                                 sbe_env%moments_rs, sbe_env%kpoints%cell_to_index)
      ! Free the moment dbcsr matrices
      DO i = 1, 3
         DO j = 1, sbe_env%n_images
            CALL dbcsr_release_p(moments_rs_img(i, j)%matrix)
         END DO
      END DO
      DEALLOCATE (moments_rs_img)
      CALL get_nonzero_images(sbe_env%moments_rs, sbe_env%nonzero_img_moments)
      IF (unit_nr > 0) WRITE (unit_nr, "(A,T51,3I10)") " SBE| Mirror images summed for S, H0, dipoles", &
         SIZE(sbe_env%nonzero_img_overlap), SIZE(sbe_env%nonzero_img_ham_zero), SIZE(sbe_env%nonzero_img_moments)

      ! After the lists and before the initial density, so that rho(0) and the propagation take the same path
      CALL build_image_groups(sbe_env, unit_nr)
      ! The store serves the time loop only; rho(0) is built without it
      CALL build_kp_store(sbe_env, unit_nr)

      ! Initialization of the density matrix
      ! Needs KS orbitals at full kp_dist -- need to get kpoint overlap and ham_zero
      DO i = sbe_env%kpoints%kp_dist(1, sbe_env%mepos), sbe_env%kpoints%kp_dist(2, sbe_env%mepos)
         ! Explicitly set the fields to zero
         sbe_env%field(:) = 0.0_dp
         sbe_env%vector_potential(:) = 0.0_dp
         i_local = i - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
         DO j = 1, sbe_env%n_spin
            CALL update_kp_matrices(sbe_env, ikp=i, ispin_opt=j)
            CALL diagonalize_ham_zero(sbe_env, ispin_opt=j)
            ! Initialize the density
            CALL init_densmat_at_kp(sbe_env%densmat(j, :, :, i_local), j, &
                                    qs_env, sbe_env)
         END DO
      END DO

      ! RT-schemes typically use "MD" as the iteration level
      logger => cp_get_default_logger()
      CALL cp_add_iter_level(logger, "MD")

      ! Start time measure
      CALL timeset(routineN, handle)

      ! Start the actual simulation
      DO i_step = sbe_env%sim_start, sbe_env%sim_nsteps
         ! Update timestep parameters
         sbe_env%sim_step = i_step
         sbe_env%sim_time = REAL(i_step, KIND=dp)*sbe_env%sim_dt

         ! Determine various outputs -- if not needed, do not calculate expensive matrices
         !                              or run mpi summations
         do_current_output = (cp_print_key_should_output(logger%iter_info, &
                                                         sbe_env%current_section) /= 0)
         do_info = (cp_print_key_should_output(logger%iter_info, sbe_env%run_info_section) /= 0)
         do_band_occs = do_info .OR. & ! Info prints difference in total el. number, so needs band occs.
                        (cp_print_key_should_output(logger%iter_info, sbe_env%occ_section) /= 0)
         do_kp_occs = (cp_print_key_should_output(logger%iter_info, sbe_env%occ_kp_section) /= 0)
         do_current_induced_output = (cp_print_key_should_output(logger%iter_info, &
                                                                 sbe_env%current_induced_section) /= 0)
         ! Update the field to current value
         ! Vector potential holds value from last iteration
         IF (sbe_env%dft_control%apply_efield_field) THEN
            CALL make_field(sbe_env%dft_control, sbe_env%field, sbe_env%sim_step, sbe_env%sim_time)
         END IF
         ! Output the field value to the file/to the __STDOUT__
         ! Default field is zero, so should be safe
         CALL output_field(sbe_env%sim_time, sbe_env%field, sbe_env%vector_potential, &
                           sbe_env%field_section, i_step == sbe_env%sim_start_orig)

         ! Propagate matrices and log observables from the local kpoint group
         CALL propagate_local_kp(sbe_env, qs_env, max_buffer, total_current, current_induced, &
                                 do_info, do_band_occs, do_kp_occs, do_current_output, do_current_induced_output)

         ! Sum over the occupation numbers across all ranks
         IF (sbe_env%integrand_nkp > 0) THEN
            IF (do_band_occs) CALL sbe_env%kpoints%para_env%sum(sbe_env%occ_numbers)
            IF (do_current_output) CALL sbe_env%kpoints%para_env%sum(total_current)
            IF (do_current_induced_output) CALL sbe_env%kpoints%para_env%sum(current_induced)
         END IF

         ! Time-resolved outputs
         ! Done before iteration to match conditions for setting of do_current_output etc.

         ! Run info - outputs initial time/timestep
         CALL output_run_info(sbe_env, max_buffer)

         ! We are now at the next time
         sbe_env%sim_time = REAL(i_step + 1, KIND=dp)*sbe_env%sim_dt

         ! Polarisation current calculation in AO
         ! Therefore, time is increased
         IF (do_current_output) THEN
            CALL output_current(total_current, sbe_env%sim_time, sbe_env%current_section, &
                                do_headers=(i_step == sbe_env%sim_start_orig))
         END IF
         IF (do_current_induced_output) THEN
            CALL output_current(current_induced, sbe_env%sim_time, sbe_env%current_induced_section, &
                                do_headers=(i_step == sbe_env%sim_start_orig), &
                                prefix_opt=" SBE_CURRENT_INDUCED|")
         END IF

         ! Output occupations/vacancies into files
         ! Only output when there is some data, i.e. there is some integrand distribution
         CALL output_occupation_file(sbe_env%occ_numbers(:, :), sbe_env%sim_time, sbe_env%occ_section, &
                                     sbe_env%integrand_dist, header_opt=(i_step == sbe_env%sim_start_orig), vacancy_opt=.FALSE.)
         CALL output_occupation_file(sbe_env%occ_numbers(:, :), sbe_env%sim_time, sbe_env%occ_section, &
                                     sbe_env%integrand_dist, header_opt=(i_step == sbe_env%sim_start_orig), vacancy_opt=.TRUE.)

         ! k-resolved
         CALL output_occupations_kp_file(sbe_env, sbe_env%band_occupations, sbe_env%gathered_occupations, &
                                         headers_opt=(i_step == sbe_env%sim_start_orig))
         CALL output_occupations_kp_file(sbe_env, sbe_env%band_occupations, sbe_env%gathered_occupations, &
                                         headers_opt=(i_step == sbe_env%sim_start_orig), vacancy_opt=.TRUE.)

         ! Increment iterations
         CALL cp_iterate(logger%iter_info, iter_nr=i_step, last=(i_step == sbe_env%sim_nsteps))

         ! Set the current density matrix for the next step
         sbe_env%densmat(:, :, :, :) = sbe_env%densmat_next(:, :, :, :)

         ! Update vector potential
         sbe_env%vector_potential(:) = sbe_env%vector_potential_next(:)

      END DO

      ! Stop iteratons
      CALL cp_rm_iter_level(logger, "MD")
      ! Deallocations
      CALL release_sbe_env(sbe_env)

      CALL timestop(handle)
   END SUBROUTINE run_propagation_sbe
! **************************************************************************************************
!> \brief Propagates the local kp group matrices and other observables to the next timestep
!> \param sbe_env SBE environment
!> \param qs_env QS environment, provides the occupations of the initial state
!> \param max_nonidempot Maximum non-idempotency deviation within the local kpoint group
!> \param total_current Current integrated over the local kpoint group
!> \param current_induced Current of rho minus the initially filled bands at k+A, local kpoint group
!> \param do_info Whether to carry out calculations of observables for info printing
!> \param do_band_occs Whether to carry out calculations of observables for band occupations
!> \param do_kp_occs Whether to carry out calculations of observables for k-resolved occupations
!> \param do_current_output Whether to carry out calculations of observables for current
!> \param do_current_induced_output Whether to carry out calculations of observables for the induced current
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE propagate_local_kp(sbe_env, qs_env, max_nonidempot, total_current, current_induced, &
                                 do_info, do_band_occs, do_kp_occs, do_current_output, do_current_induced_output)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      REAL(KIND=dp), INTENT(OUT)                         :: max_nonidempot
      COMPLEX(KIND=dp), DIMENSION(3), INTENT(OUT)        :: total_current, current_induced
      LOGICAL, INTENT(IN)                                :: do_info, do_band_occs, do_kp_occs, &
                                                            do_current_output, &
                                                            do_current_induced_output

      CHARACTER(LEN=*), PARAMETER :: routineN = 'propagate_local_kp'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: densmat_zero
      INTEGER                                            :: handle, ikp, ikp_local, ispin, k
      LOGICAL                                            :: slot_hit
      REAL(KIND=dp)                                      :: buffer

      CALL timeset(routineN, handle)

      ! Default values
      max_nonidempot = 0.0_dp
      total_current(:) = CMPLX(0.0, 0.0, KIND=dp)
      current_induced(:) = CMPLX(0.0, 0.0, KIND=dp)
      IF (do_current_induced_output) ALLOCATE (densmat_zero(sbe_env%n_ao, sbe_env%n_ao))
      sbe_env%occ_numbers(:, :) = 0.0_dp
      ! The source rank prints A(t) to FIELD and can hold no kpoints
      IF (sbe_env%local_nkp == 0) CALL propagate_vector_potential(sbe_env)

      ! Iterate over local group of kpoints
      DO ikp = sbe_env%kpoints%kp_dist(1, sbe_env%mepos), sbe_env%kpoints%kp_dist(2, sbe_env%mepos)
         ikp_local = ikp - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
         ! Set the k-matrices at the current A, restored from the store or recalculated
         DO ispin = 1, sbe_env%n_spin
            ! Set the matrices to the current field
            ! If there is more than one spin species
            ! All spinless matrices are updated, only the ispin matrices are updated
            ! A slot holds the matrices of (k-point, A) alone: H0, S and d in real space, their image lists and group
            ! sums, the cell and the k-points stay fixed for the run; a writer of any of them must clear store_valid
            IF (sbe_env%store_ready) THEN
               ! Nested, since .AND. need not short-circuit and store_valid is empty when the store is unused
               IF (sbe_env%store_valid(ikp_local)) THEN
                  ! Bitwise: the slot was keyed on vector_potential_next, which the time loop copies to vector_potential
                  slot_hit = ALL(sbe_env%store_vector_potential(:, ikp_local) == sbe_env%vector_potential(:))
               ELSE
                  slot_hit = .FALSE.
               END IF
            ELSE
               slot_hit = .FALSE.
            END IF
            IF (slot_hit) THEN
               ! S, S^-1, d, H0 and its eigenpairs at (k, A) from the slot, then H^eff with this step's E, which can
               ! differ from the E of the slot's update by the rounding of t. xkp_shift and grp_phases depend on A
               ! alone and may hold another A's, from the last update; every reader runs after the next one rewrites them
               CALL restore_kp_store(sbe_env, ikp_local)
               CALL build_ham_kp(sbe_env, sbe_env%field, ispin)
            ELSE
               ! The same at k_t = k + h^T A/2π from the Bloch sums, then the eigenpairs
               CALL update_kp_matrices(sbe_env, ikp=ikp, ispin_opt=ispin)
               CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)
            END IF
            ! Log max idempotency violation in this k-point cycle
            ! Needed here, because only in this loop, the relevant S_kp matrix is set
            IF (do_info) THEN
               buffer = nonidempot_metric(sbe_env%densmat(ispin, :, :, ikp_local), sbe_env%overlap_kp, sbe_env%densmat_work)
               IF (buffer > max_nonidempot) max_nonidempot = buffer
            END IF
            CALL propagate_density_at_kp(sbe_env, sbe_env%densmat(ispin, :, :, ikp_local), &
                                         sbe_env%densmat_next(ispin, :, :, ikp_local), ispin, ikp)
            IF (sbe_env%store_ready) CALL save_kp_store(sbe_env, ikp_local)
         END DO

         ! All k-matrices are now evaluated at the next timestep, i.e. at time t+dt,
         ! with exception of density matrix -- t+dt one is stored in densmat_next

         ! K-point observables

         IF ((do_kp_occs .AND. ikp_in_dist(sbe_env%kset_dist, ikp, sbe_env%mepos)) .OR. & ! kset grid needs densmat^MO
             ((do_band_occs .OR. do_current_output .OR. do_current_induced_output) .AND. &
              ikp_in_dist(sbe_env%integrand_dist, ikp, sbe_env%mepos))) THEN ! mgrid needs densmat^MO
            ! for kset, the spin iteration is outside
            DO ispin = 1, sbe_env%n_spin
               ikp_local = ikp - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
               ! Determine the k-resolved occupations and save them
               CALL gemm_square(sbe_env%eigvectors(ispin, :, :), "C", sbe_env%overlap_kp, "N", &
                                sbe_env%densmat_work(1, :, :))
               CALL gemm_square(sbe_env%densmat_work(1, :, :), "N", sbe_env%densmat_next(ispin, :, :, ikp_local), "N", &
                                sbe_env%densmat_work(2, :, :))
               CALL gemm_square(sbe_env%densmat_work(2, :, :), "N", sbe_env%overlap_kp, "N", &
                                sbe_env%densmat_work(1, :, :))
               CALL gemm_square(sbe_env%densmat_work(1, :, :), "N", sbe_env%eigvectors(ispin, :, :), "N", &
                                sbe_env%densmat_work(2, :, :))
               IF (ikp_in_dist(sbe_env%kset_dist, ikp, sbe_env%mepos)) THEN
                  ikp_local = ikp - sbe_env%kset_dist(1, sbe_env%mepos) + 1
                  DO k = 1, sbe_env%n_ao
                     sbe_env%band_occupations(ikp_local, ispin, k) = sbe_env%densmat_work(2, k, k)
                  END DO
               END IF
            END DO

            ! For integrand grid, the spin iteration is inside add_occ_numbers_kp
            ! Export integrated observables
            IF (ikp_in_dist(sbe_env%integrand_dist, ikp, sbe_env%mepos)) THEN
               ikp_local = ikp - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
               IF (do_band_occs) THEN
                  CALL add_occ_numbers_kp(sbe_env, sbe_env%occ_numbers, sbe_env%densmat_next(:, :, :, ikp_local), ikp)
               END IF
               ! both arms accumulate total_current, the first also the current of densmat - P^0
               IF (do_current_induced_output) THEN
                  DO ispin = 1, sbe_env%n_spin
                     ! P^0: filled bands of the initial state at k+A(t+dt), eigenvectors set by the propagation
                     CALL init_densmat_at_kp(densmat_zero, ispin, qs_env, sbe_env)
                     CALL add_current_kp(sbe_env, sbe_env%densmat_next(ispin, :, :, ikp_local), &
                                         ispin, total_current(:), ikp, densmat_zero, current_induced(:))
                  END DO
               ELSE IF (do_current_output) THEN
                  DO ispin = 1, sbe_env%n_spin
                     CALL add_current_kp(sbe_env, sbe_env%densmat_next(ispin, :, :, ikp_local), &
                                         ispin, total_current(:), ikp)
                  END DO
               END IF
            END IF
         END IF

      END DO

      IF (do_current_induced_output) DEALLOCATE (densmat_zero)

      CALL timestop(handle)
   END SUBROUTINE propagate_local_kp
! **************************************************************************************************
!> \brief Propagates from one density to other, switch between different propagators here
!> \param sbe_env SBE environment
!> \param densmat_old Explicit old density
!> \param densmat_new Explicit new density
!> \param ispin ...
!> \param ikp ...
!> \date 12.2025
!> \author Stepan Marek
!> \note Uses the previously calculated overlap, inverse overlap and hamiltonian in kspace
!> \note Field/vector potential calculation done in here, since there is explicit t dependence
! **************************************************************************************************
   SUBROUTINE propagate_density_at_kp(sbe_env, densmat_old, densmat_new, ispin, ikp)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: densmat_old
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: densmat_new
      INTEGER, INTENT(IN)                                :: ispin, ikp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'propagate_density_at_kp'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! RK-4
      ! k1 term
      ! Vector potential is always set from before
      CALL propagator_commutator(sbe_env%densmat_work(1, :, :), &
                                 sbe_env%inv_overlap_kp(:, :), &
                                 sbe_env%ham_kp(ispin, :, :), &
                                 densmat_old(:, :), &
                                 densmat_new(:, :))
      ! Add the damping term -- eigvectors set before
      CALL get_damping_term(sbe_env, sbe_env%damping, densmat_old(:, :), ispin)
      ! k1 term for the density matrix
      sbe_env%densmat_work(1, :, :) = sbe_env%densmat_work(1, :, :) + sbe_env%damping(:, :)
      ! k1 term for vector potential
      sbe_env%vector_potential_ks(1, :) = -sbe_env%field(:)
      ! k2 and k3 terms are evaluated at t+Delta t/2 - recalculate h, S, S^(-1), eigectors and field
      ! k2 term
      ! Update the field, mid-point
      CALL propagate_field(sbe_env, sbe_env%field_next, sbe_env%vector_potential_next, &
                           step_opt=0, dt_opt=0.5_dp*sbe_env%sim_dt)
      sbe_env%vector_potential_ks(2, :) = -sbe_env%field_next(:)
      ! Use staging vector potential from k1 for kp-matrices
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + &
                                         sbe_env%vector_potential_ks(1, :)*0.5_dp*sbe_env%sim_dt
      ! Since vector potential changes, update kp matrices
      CALL update_kp_matrices(sbe_env, ikp, sbe_env%vector_potential_next, sbe_env%field_next(:), &
                              ispin_opt=ispin)
      ! Update the eigvectors
      CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)
      ! Propagate
      CALL propagator_commutator(sbe_env%densmat_work(2, :, :), &
                                 sbe_env%inv_overlap_kp(:, :), &
                                 sbe_env%ham_kp(ispin, :, :), &
                                 densmat_old(:, :) + &
                                 sbe_env%sim_dt*0.5_dp*sbe_env%densmat_work(1, :, :), &
                                 densmat_new(:, :))
      ! Add the non-commutator terms - damping
      CALL get_damping_term(sbe_env, sbe_env%damping, &
                            densmat_old(:, :) + sbe_env%sim_dt*0.5_dp*sbe_env%densmat_work(1, :, :), &
                            ispin)
      sbe_env%densmat_work(2, :, :) = sbe_env%densmat_work(2, :, :) + sbe_env%damping(:, :)
      ! k3 term
      sbe_env%vector_potential_ks(3, :) = -sbe_env%field_next(:)
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + &
                                         sbe_env%vector_potential_ks(2, :)*0.5_dp*sbe_env%sim_dt
      ! Vector potential updated, update kp-matrices
      CALL update_kp_matrices(sbe_env, ikp, sbe_env%vector_potential_next, sbe_env%field_next(:), &
                              ispin_opt=ispin)
      CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)
      CALL propagator_commutator(sbe_env%densmat_work(3, :, :), &
                                 sbe_env%inv_overlap_kp(:, :), &
                                 sbe_env%ham_kp(ispin, :, :), &
                                 densmat_old(:, :) + &
                                 sbe_env%sim_dt*0.5_dp*sbe_env%densmat_work(2, :, :), &
                                 densmat_new(:, :))
      ! Add the non-commutator terms - damping
      CALL get_damping_term(sbe_env, sbe_env%damping, &
                            densmat_old(:, :) + sbe_env%sim_dt*0.5_dp*sbe_env%densmat_work(2, :, :), &
                            ispin)
      sbe_env%densmat_work(3, :, :) = sbe_env%densmat_work(3, :, :) + sbe_env%damping(:, :)
      ! k4 term is evaluated at t+Delta t - recalculate h, S, S^(-1) and field
      ! k4 term
      CALL propagate_field(sbe_env, sbe_env%field_next, sbe_env%vector_potential_next, &
                           step_opt=1, dt_opt=sbe_env%sim_dt)
      sbe_env%vector_potential_ks(4, :) = -sbe_env%field_next(:)
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + &
                                         sbe_env%vector_potential_ks(3, :)*sbe_env%sim_dt
      ! Since vector potential changes, update kp matrices
      CALL update_kp_matrices(sbe_env, ikp, sbe_env%vector_potential_next, sbe_env%field_next(:), &
                              ispin_opt=ispin)
      ! Update the eigvectors
      CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)
      CALL propagator_commutator(sbe_env%densmat_work(4, :, :), &
                                 sbe_env%inv_overlap_kp(:, :), &
                                 sbe_env%ham_kp(ispin, :, :), &
                                 densmat_old(:, :) + &
                                 sbe_env%sim_dt*sbe_env%densmat_work(3, :, :), &
                                 densmat_new(:, :))
      ! Add the non-commutator terms - damping
      CALL get_damping_term(sbe_env, sbe_env%damping, &
                            densmat_old(:, :) + sbe_env%sim_dt*sbe_env%densmat_work(3, :, :), &
                            ispin)
      sbe_env%densmat_work(4, :, :) = sbe_env%densmat_work(4, :, :) + sbe_env%damping(:, :)
      ! Final determination of next step
      densmat_new(:, :) = densmat_old(:, :) + &
                          sbe_env%sim_dt*(sbe_env%densmat_work(1, :, :) + 2.0_dp*sbe_env%densmat_work(2, :, :) + &
                                          2.0_dp*sbe_env%densmat_work(3, :, :) + sbe_env%densmat_work(4, :, :))/6.0_dp
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + (sbe_env%sim_dt/6.0_dp)* &
                                         (sbe_env%vector_potential_ks(1, :) + 2.0_dp*sbe_env%vector_potential_ks(2, :) + &
                                          2.0_dp*sbe_env%vector_potential_ks(3, :) + sbe_env%vector_potential_ks(4, :))
      ! Determine the kp-matrices at the proper integrated k-point
      CALL update_kp_matrices(sbe_env, ikp, sbe_env%vector_potential_next, sbe_env%field_next(:), &
                              ispin_opt=ispin)
      CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)

      CALL timestop(handle)
   END SUBROUTINE propagate_density_at_kp
! **************************************************************************************************
!> \brief A(t+dt) into vector_potential_next by the RK4 step of propagate_density_at_kp, so that a
!>        rank without kpoints holds the A(t) the propagating ranks use:
!>        A(t+dt) = A(t) - dt/6 (E(t) + 4 E(t+dt/2) + E(t+dt))
!> \param sbe_env SBE environment
!> \date 12.2026
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE propagate_vector_potential(sbe_env)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env

      sbe_env%vector_potential_ks(1, :) = -sbe_env%field(:)
      CALL propagate_field(sbe_env, sbe_env%field_next, sbe_env%vector_potential_next, &
                           step_opt=0, dt_opt=0.5_dp*sbe_env%sim_dt)
      sbe_env%vector_potential_ks(2, :) = -sbe_env%field_next(:)
      sbe_env%vector_potential_ks(3, :) = -sbe_env%field_next(:)
      CALL propagate_field(sbe_env, sbe_env%field_next, sbe_env%vector_potential_next, &
                           step_opt=1, dt_opt=sbe_env%sim_dt)
      sbe_env%vector_potential_ks(4, :) = -sbe_env%field_next(:)
      sbe_env%vector_potential_next(:) = sbe_env%vector_potential(:) + (sbe_env%sim_dt/6.0_dp)* &
                                         (sbe_env%vector_potential_ks(1, :) + 2.0_dp*sbe_env%vector_potential_ks(2, :) + &
                                          2.0_dp*sbe_env%vector_potential_ks(3, :) + sbe_env%vector_potential_ks(4, :))
   END SUBROUTINE propagate_vector_potential
! **************************************************************************************************
!> \brief Calculates the propagator commutator, used in different propagator methods
!> \param commutator Resulting commutator matrix
!> \param inv_overlap Inverse overlap matrix
!> \param ham Hamiltonian matrix
!> \param densmat density matrix
!> \param work workspace, same dimensions as the matrices
!> \date 12.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE propagator_commutator(commutator, inv_overlap, ham, densmat, work)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: commutator
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: inv_overlap, ham, densmat
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: work

      ! S^(-1) h rho(t)
      CALL gemm_square(inv_overlap, 'N', ham, 'C', densmat, 'N', work)
      ! rho (t) h S^(-1)
      CALL gemm_square(densmat, 'N', ham, 'N', inv_overlap, 'N', commutator)

      commutator(:, :) = CMPLX(0.0, -1.0, KIND=dp)*(work(:, :) - commutator(:, :))
   END SUBROUTINE propagator_commutator
! **************************************************************************************************
!> \brief Updates kpoint matrices based on the current value of field and vector potential
!> \param sbe_env SBE Environment -- kpoint matrices are stored there
!> \param ikp Current (global) kpoint index; with grp_ready, one of this rank's kp_dist points, for which the
!>        group sums are stored
!> \param current_vector_opt Use this vector potential instead of the one in sbe_env (for staging)
!> \param field_opt Use this E-field instead of the one in sbe_env (for staging)
!> \param ispin_opt Only carry out calculations for this spin (concerns only H^0)
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE update_kp_matrices(sbe_env, ikp, current_vector_opt, field_opt, ispin_opt)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      INTEGER, INTENT(IN)                                :: ikp
      REAL(KIND=dp), DIMENSION(3), OPTIONAL              :: current_vector_opt, field_opt
      INTEGER, INTENT(IN), OPTIONAL                      :: ispin_opt

      INTEGER                                            :: ikp_local, info, ispin, j, k, spin_high, &
                                                            spin_low
      REAL(KIND=dp)                                      :: shift_along_field
      REAL(KIND=dp), DIMENSION(3)                        :: field, vector_potential, xkp_current

      ! Calculate the xkp based on equilibrium xkp and vector potential
      ! Save the shift for use with observables
      IF (PRESENT(current_vector_opt)) THEN
         vector_potential(:) = current_vector_opt(:)
      ELSE
         vector_potential(:) = sbe_env%vector_potential(:)
      END IF
      ! s = h^T A/2π, the shift of k in fractional coordinates
      sbe_env%xkp_shift(:) = MATMUL(TRANSPOSE(sbe_env%hmat), vector_potential(:))/twopi
      IF (sbe_env%grp_ready) THEN
         ! a = p·A/(p·p) for the group phases e^(i a q_g) (p·p absorbs the rounding of |p| = 1); without a field
         ! p = 0, all images form one group at q = 0, and a = 0
         IF (ANY(sbe_env%grp_direction /= 0.0_dp)) THEN
            shift_along_field = DOT_PRODUCT(sbe_env%grp_direction, vector_potential)/ &
                                DOT_PRODUCT(sbe_env%grp_direction, sbe_env%grp_direction)
         ELSE
            shift_along_field = 0.0_dp
         END IF
         sbe_env%grp_phases(:) = CMPLX(COS(shift_along_field*sbe_env%grp_q), SIN(shift_along_field*sbe_env%grp_q), &
                                       KIND=dp)
      END IF
      ikp_local = ikp - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1

      xkp_current(:) = sbe_env%kpoints%xkp(:, ikp) + sbe_env%xkp_shift(:)

      ! Determine the field
      IF (PRESENT(field_opt)) THEN
         field(:) = field_opt(:)
      ELSE
         field(:) = sbe_env%field(:)
      END IF

      ! Now, with the kpoint coordinate, calculate the matrices
      ! Start with overlap
      IF (sbe_env%grp_ready) THEN
         ! S(k_t) = Σ_g e^(i a q_g) G_g(k)
         CALL groups_to_kp(sbe_env%overlap_grp(:, :, :, ikp_local), sbe_env%grp_phases, sbe_env%overlap_kp(:, :))
      ELSE
         ! S(k_t) = Σ_R e^(2πi k_t·n_R) S(R), k_t = xkp_current
         CALL rs_to_kp(sbe_env%overlap_rs(1, :, :, :), sbe_env%overlap_kp(:, :), &
                       sbe_env%kpoints%index_to_cell, xkp_current, img_list=sbe_env%nonzero_img_overlap)
      END IF

      ! Calculate the inverse overlap
      sbe_env%inv_overlap_kp(:, :) = sbe_env%overlap_kp(:, :)
      CALL invcmat(sbe_env%inv_overlap_kp, info)
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "Overlap matrix inverse failed.")
      END IF

      ! Continue with direction dependent operators
      DO j = 1, 3
         ! Moments
         IF (sbe_env%grp_ready) THEN
            ! d_j(k_t) = Σ_g e^(i a q_g) G_g(k)
            CALL groups_to_kp(sbe_env%moments_grp(:, :, :, j, ikp_local), sbe_env%grp_phases, sbe_env%moments_kp(j, :, :))
         ELSE
            ! d_j(k_t) = Σ_R e^(2πi k_t·n_R) d_j(R)
            CALL rs_to_kp(sbe_env%moments_rs(j, :, :, :), sbe_env%moments_kp(j, :, :), &
                          sbe_env%kpoints%index_to_cell, xkp_current, img_list=sbe_env%nonzero_img_moments)
         END IF
      END DO

      ! Continue with spin dependent operators
      IF (PRESENT(ispin_opt)) THEN
         spin_low = ispin_opt
         spin_high = ispin_opt
      ELSE
         spin_low = 1
         spin_high = sbe_env%n_spin
      END IF
      DO ispin = spin_low, spin_high
         ! Equilibrium Hamiltonian
         IF (sbe_env%grp_ready) THEN
            ! H0(k_t) = Σ_g e^(i a q_g) G_g(k)
            CALL groups_to_kp(sbe_env%ham_zero_grp(:, :, :, ispin, ikp_local), sbe_env%grp_phases, &
                              sbe_env%ham_zero_kp(ispin, :, :))
         ELSE
            ! H0(k_t) = Σ_R e^(2πi k_t·n_R) H0(R)
            CALL rs_to_kp(sbe_env%ham_zero_rs(ispin, :, :, :), sbe_env%ham_zero_kp(ispin, :, :), &
                          sbe_env%kpoints%index_to_cell, xkp_current, img_list=sbe_env%nonzero_img_ham_zero)
         END IF
         ! Purify the equilibrium Hamiltonian
         DO j = 1, sbe_env%n_ao
            DO k = 1, sbe_env%n_ao
               ! Use ham_kp as workspace
               sbe_env%ham_kp(ispin, j, k) = CMPLX(0.5, 0.0, KIND=dp)* &
                                             (sbe_env%ham_zero_kp(ispin, j, k) + CONJG(sbe_env%ham_zero_kp(ispin, k, j)))
            END DO
         END DO
         ! Overwrite the original Hamiltonian
         sbe_env%ham_zero_kp(ispin, :, :) = sbe_env%ham_kp(ispin, :, :)
         ! ham_zero_kp is now manifestly Hermitian
         ! H^eff(k_t) = H0(k_t) + Σ_j E_j d_j(k_t)
         CALL build_ham_kp(sbe_env, field, ispin)
      END DO
   END SUBROUTINE update_kp_matrices
! **************************************************************************************************
!> \brief Builds the effective Hamiltonian at the current k-point from H0 and the field,
!>        H^eff_μν(k_t) = H0_μν(k_t) + Σ_j E_j d_j,μν(k_t), j = x, y, z
!> \param sbe_env SBE environment; reads ham_zero_kp and moments_kp, sets ham_kp
!> \param field Electric field E
!> \param ispin Spin of H0 and H^eff
!> \date 12.2026
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE build_ham_kp(sbe_env, field, ispin)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: field
      INTEGER, INTENT(IN)                                :: ispin

      INTEGER                                            :: j

      sbe_env%ham_kp(ispin, :, :) = sbe_env%ham_zero_kp(ispin, :, :)
      DO j = 1, 3
         sbe_env%ham_kp(ispin, :, :) = sbe_env%ham_kp(ispin, :, :) + &
                                       field(j)*sbe_env%moments_kp(j, :, :)
      END DO
   END SUBROUTINE build_ham_kp
! **************************************************************************************************
!> \brief Either reads RS Hamiltonian from restart file or runs scf
!> \param sbe_env SBE environment
!> \param qs_env QS environment, for running the SCF
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE read_restart_or_run_scf(sbe_env, qs_env)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: info
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_h_kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      NULLIFY (cell, particle_set)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)

      CALL read_ham_rs_restart(sbe_env%ham_rs_restart_section, sbe_env%ham_zero_rs, &
                               cell, particle_set, info)

      IF (info > 0) THEN
         ! Report
         SELECT CASE (info)
         CASE (1)
            ! File not found
            IF (sbe_env%unit_nr > 0) WRITE (sbe_env%unit_nr, "(A)") &
               " SBE| Restart Hamiltonian file not found - running SCF calculation"
         CASE (2)
            ! Mismatched restart file - need to abort to not overwrite different file
            CPABORT("SBE : Restart Hamiltonian file mismatched (dimensions or file format).")
         CASE (3)
            CPABORT("SBE : Restart Hamiltonian file mismatched (cell).")
         CASE (4)
            CPABORT("SBE : Restart Hamiltonian file mismatched (atomic positions).")
         CASE (5)
            CPABORT("SBE : Restart Hamiltonian file mismatched (atomic numbers or kind labels).")
         CASE DEFAULT
            ! Other unknown error, rerun SCF
            IF (sbe_env%unit_nr > 0) WRITE (sbe_env%unit_nr, "(A)") &
               " SBE| Restart Hamiltonian file error - running SCF calculation"
         END SELECT
         ! Run the actual SCF calculation
         CALL scf(qs_env)
         ! Extract the ks-matrix and distribute it
         CALL get_qs_env(qs_env, matrix_ks_kp=matrix_h_kp, kpoints=kpoints)
         CALL replicate_rs_matrices(matrix_h_kp, kpoints, sbe_env%ham_zero_rs, sbe_env%kpoints%cell_to_index)
         ! Save it for later, if required
         CALL output_ham_rs_restart(sbe_env%ham_rs_restart_section, sbe_env%ham_zero_rs, &
                                    cell, particle_set)
      ELSE
         IF (sbe_env%unit_nr > 0) WRITE (sbe_env%unit_nr, "(A)") " SBE| Skipping SCF calculation - RS Hamiltonian read from file"
      END IF
   END SUBROUTINE read_restart_or_run_scf
! **************************************************************************************************
!> \brief Calculates the eigenvalues on the local part of the kset grid
!> \param sbe_env SBE environment
!> \param local_eigvals Correctly (according to sbe_env%kset_dist) allocated array for band energies
!> \date 12.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE calculate_local_bandstructure(sbe_env, local_eigvals)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: local_eigvals

      INTEGER                                            :: ikp, ikp_local, ispin

      ! Iterate over local part of kset_dist, for which bandstructure is calculated
      DO ikp = sbe_env%kset_dist(1, sbe_env%mepos), sbe_env%kset_dist(2, sbe_env%mepos)
         ! Explicitly set the fields to zero
         sbe_env%field(:) = 0.0_dp
         sbe_env%vector_potential(:) = 0.0_dp
         ikp_local = ikp - sbe_env%kset_dist(1, sbe_env%mepos) + 1
         DO ispin = 1, sbe_env%n_spin
            CALL update_kp_matrices(sbe_env, ikp=ikp, ispin_opt=ispin)
            CALL diagonalize_ham_zero(sbe_env, ispin_opt=ispin)

            ! Log the eigenvalues
            local_eigvals(ikp_local, :, ispin) = sbe_env%eigvals(ispin, :)
         END DO
      END DO
   END SUBROUTINE calculate_local_bandstructure

! **************************************************************************************************
!> \brief Lists the images where a real-space array has a nonzero element for any first index;
!>        rs_to_kp sums only these
!> \param array_rs Real-space array, dim 1 : spin or direction, dim 2 : rows, dim 3 : cols, dim 4 : images
!> \param images Indices of those images, ascending
!> \date 12.2026
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE get_nonzero_images(array_rs, images)
      REAL(KIND=dp), DIMENSION(:, :, :, :), INTENT(IN)   :: array_rs
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: images

      INTEGER                                            :: i_img
      LOGICAL, DIMENSION(SIZE(array_rs, 4))              :: is_nonzero

      ! Exact test, so the sum over these images equals the sum over all
      DO i_img = 1, SIZE(array_rs, 4)
         is_nonzero(i_img) = ANY(array_rs(:, :, :, i_img) /= 0.0_dp)
      END DO
      ALLOCATE (images(COUNT(is_nonzero)))
      images(:) = PACK([(i_img, i_img=1, SIZE(array_rs, 4))], is_nonzero)
   END SUBROUTINE get_nonzero_images

! **************************************************************************************************
!> \brief Symmetrises a replicated real-space array over each image pair, X_sym,μν(R) = ½[X_μν(R) + X_νμ(-R)], so
!>        that X_sym,μν(k) = ½[X_μν(k) + X*_νμ(k)] for X(k) = Σ_R e^(2πi k·n_R) X(R), and the same for ∂/∂k_α
!> \param array_rs Real-space array X, dim 1 : spin, dim 2 : rows μ, dim 3 : cols ν, dim 4 : images R; symmetrised
!> \param kpoints Kpoint environment whose index_to_cell (n_R) and cell_to_index label the images of array_rs
!> \param max_defect max over spins, μν and R of |X_νμ(-R) - X_μν(R)|, on entry
!> \date 12.2026
!> \author Maximilian Graml
!> \note With X = H0 at its one call: update_kp_matrices takes the Hermitian part of H0(k), add_current_kp uses
!>       ∂H0/∂k_α as summed, so an H0(R) whose H0_νμ(-R) differs from H0_μν(R) gives the current an imaginary part.
! **************************************************************************************************
   SUBROUTINE symmetrize_rs_images(array_rs, kpoints, max_defect)
      REAL(KIND=dp), DIMENSION(:, :, :, :), &
         INTENT(INOUT)                                   :: array_rs
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      REAL(KIND=dp), INTENT(OUT)                         :: max_defect

      CHARACTER(LEN=*), PARAMETER :: routineN = 'symmetrize_rs_images'

      INTEGER                                            :: handle, i_img, i_mirror, ispin
      INTEGER, DIMENSION(3)                              :: cell
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: x_sym

      CALL timeset(routineN, handle)

      max_defect = 0.0_dp
      ALLOCATE (x_sym(SIZE(array_rs, 2), SIZE(array_rs, 3)))
      DO i_img = 1, SIZE(array_rs, 4)
         cell(:) = kpoints%index_to_cell(1:3, i_img)
         ! cell_to_index spans -n_R for every n_R it holds; 0 marks a cell without an image
         i_mirror = kpoints%cell_to_index(-cell(1), -cell(2), -cell(3))
         ! A half-symmetrised array would leave X(k) and ∂X/∂k non-Hermitian
         IF (i_mirror == 0) THEN
            CALL cp_abort(__LOCATION__, &
                          "SBE cannot symmetrise a real-space matrix over R and -R: the image cell -R of the cell ("// &
                          TRIM(ADJUSTL(cp_to_string(cell(1))))//", "// &
                          TRIM(ADJUSTL(cp_to_string(cell(2))))//", "// &
                          TRIM(ADJUSTL(cp_to_string(cell(3))))//"), in cell vectors, is missing. "// &
                          "The neighbour list holds both cells of each pair, so this is a bug; please report it.")
         END IF
         ! Each pair once; R = 0 is its own mirror
         IF (i_mirror < i_img) CYCLE
         DO ispin = 1, SIZE(array_rs, 1)
            ! max_defect = max(max_defect, max_μν |X_νμ(-R) - X_μν(R)|)
            max_defect = MAX(max_defect, MAXVAL(ABS(TRANSPOSE(array_rs(ispin, :, :, i_mirror)) - &
                                                    array_rs(ispin, :, :, i_img))))
            ! X_sym,μν(R) = ½[X_μν(R) + X_νμ(-R)], X_sym,μν(-R) = X_sym,νμ(R)
            x_sym(:, :) = 0.5_dp*(array_rs(ispin, :, :, i_img) + TRANSPOSE(array_rs(ispin, :, :, i_mirror)))
            array_rs(ispin, :, :, i_img) = x_sym(:, :)
            array_rs(ispin, :, :, i_mirror) = TRANSPOSE(x_sym(:, :))
         END DO
      END DO
      DEALLOCATE (x_sym)

      CALL timestop(handle)
   END SUBROUTINE symmetrize_rs_images

! **************************************************************************************************
!> \brief Finds the unit vector p along which all EFIELD sections point, if they share one direction
!> \param sbe_env SBE environment
!> \param direction p, the first EFIELD section's POLARISATION normalised by make_field's rule; zero without a field
!> \param one_line Whether every EFIELD section, one of amplitude zero included, points along p or -p
!> \date 12.2026
!> \author Maximilian Graml
!> \note A(t) starts at zero and is built only from make_field's fields (propagate_field and the RK4 stages of
!>       propagate_density_at_kp), so with one_line it stays along p up to rounding; a new source of A
!>       has to enter this test.
! **************************************************************************************************
   SUBROUTINE get_field_direction(sbe_env, direction, one_line)
      TYPE(sbe_env_type), INTENT(IN), POINTER            :: sbe_env
      REAL(KIND=dp), DIMENSION(3), INTENT(OUT)           :: direction
      LOGICAL, INTENT(OUT)                               :: one_line

      INTEGER                                            :: i_field
      REAL(KIND=dp), DIMENSION(3)                        :: polarisation

      direction(:) = 0.0_dp
      one_line = .TRUE.
      ! Without apply_efield_field, SBE runs without a field, and efield_fields can be unassociated
      IF (.NOT. sbe_env%dft_control%apply_efield_field) RETURN
      DO i_field = 1, SIZE(sbe_env%dft_control%efield_fields)
         polarisation(:) = sbe_env%dft_control%efield_fields(i_field)%efield%polarisation(1:3)
         ! make_field's rule: a zero polarisation means (1, 1, 1)/3, here as its unit vector
         IF (DOT_PRODUCT(polarisation, polarisation) == 0.0_dp) THEN
            polarisation(:) = 1.0_dp/SQRT(3.0_dp)
         ELSE
            polarisation(:) = polarisation(:)/NORM2(polarisation)
         END IF
         ! 64 eps: parallel or antiparallel up to the rounding of two normalised vectors
         IF (i_field == 1) THEN
            direction(:) = polarisation(:)
         ELSE IF (NORM2(vector_product(polarisation, direction)) > 64.0_dp*EPSILON(1.0_dp)) THEN
            one_line = .FALSE.
         END IF
      END DO
   END SUBROUTINE get_field_direction

! **************************************************************************************************
!> \brief Groups the images by their position q_R = p·R along the field direction p and, when the groups are
!>        used, stores their partial Bloch sums G_g(k), so that X(k + h^T A/2π) = Σ_g e^(i a q_g) G_g(k) for
!>        A = a p, k in fractional coordinates
!> \param sbe_env SBE environment; grp_ready is set when the image groups are used
!> \param unit_nr Output unit, positive on the rank that prints
!> \date 12.2026
!> \author Maximilian Graml
!> \note The decision uses replicated data only, so all ranks take the same path.
! **************************************************************************************************
   SUBROUTINE build_image_groups(sbe_env, unit_nr)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_image_groups'

      INTEGER                                            :: handle, i_grp, i_img, i_list, &
                                                            max_local_nkp, n_grp, n_list
      INTEGER(KIND=int_8)                                :: sum_bytes
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: grp_first, images, order
      LOGICAL                                            :: fits, one_line, pays
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: in_union
      REAL(KIND=dp)                                      :: max_half_width, max_r_norm, min_gap, tol
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: q
      REAL(KIND=dp), DIMENSION(3)                        :: cell_vector

      CALL timeset(routineN, handle)
      ! Steps:
      !   1. Field direction p
      !   2. Positions q_R of the listed images along p, sorted and split into groups
      !   3. Whether the groups pay and fit
      !   4. Group data and partial Bloch sums
      !   5. Output

      ! 1. Field direction p
      CALL get_field_direction(sbe_env, sbe_env%grp_direction, one_line)

      ! 2. Positions q_R of the listed images along p, sorted and split into groups
      ! Union of the three image lists
      ALLOCATE (in_union(sbe_env%n_images))
      in_union(:) = .FALSE.
      in_union(sbe_env%nonzero_img_overlap) = .TRUE.
      in_union(sbe_env%nonzero_img_ham_zero) = .TRUE.
      in_union(sbe_env%nonzero_img_moments) = .TRUE.
      n_list = COUNT(in_union)
      ALLOCATE (images(n_list), q(n_list), order(n_list), grp_first(n_list + 1))
      images(:) = PACK([(i_img, i_img=1, sbe_env%n_images)], in_union)
      ! Floor of 1 bohr: with only R = 0 listed, the tolerance below stays a positive length
      max_r_norm = 1.0_dp
      DO i_list = 1, n_list
         ! R = hmat n_R, q_R = p·R
         cell_vector(:) = MATMUL(sbe_env%hmat, REAL(sbe_env%kpoints%index_to_cell(1:3, images(i_list)), KIND=dp))
         q(i_list) = DOT_PRODUCT(sbe_env%grp_direction, cell_vector)
         max_r_norm = MAX(max_r_norm, NORM2(cell_vector))
      END DO
      CALL sort(q, n_list, order)
      ! 64 eps max(1, max |R|): the rounding of q_R grows with |R|; a tolerance too tight only splits equal q
      ! into more groups (slower, still exact), one too loose would merge different q
      tol = 64.0_dp*EPSILON(1.0_dp)*max_r_norm
      ! A group ends where q exceeds the group's first q by more than tol, so no group is wider than tol
      n_grp = 0
      DO i_list = 1, n_list
         IF (n_grp == 0) THEN
            n_grp = 1
            grp_first(1) = 1
         ELSE IF (q(i_list) - q(grp_first(n_grp)) > tol) THEN
            n_grp = n_grp + 1
            grp_first(n_grp) = i_list
         END IF
      END DO
      grp_first(n_grp + 1) = n_list + 1
      max_half_width = 0.0_dp
      DO i_grp = 1, n_grp
         max_half_width = MAX(max_half_width, 0.5_dp*(q(grp_first(i_grp + 1) - 1) - q(grp_first(i_grp))))
      END DO
      min_gap = HUGE(1.0_dp)
      DO i_grp = 2, n_grp
         min_gap = MIN(min_gap, q(grp_first(i_grp)) - q(grp_first(i_grp) - 1))
      END DO

      ! 3. Whether the groups pay and fit
      max_local_nkp = MAXVAL(sbe_env%kpoints%kp_dist(2, :) - sbe_env%kpoints%kp_dist(1, :) + 1)
      ! 16 bytes per element; S, d_x,y,z and per spin H0 and ∂H0/∂k_x,y,z
      sum_bytes = 16_int_8*INT(sbe_env%n_ao, int_8)**2*n_grp*(4 + 4*sbe_env%n_spin)*max_local_nkp
      pays = min_images_per_group*n_grp <= n_list
      fits = sum_bytes <= max_group_sum_bytes
      sbe_env%grp_ready = one_line .AND. pays .AND. fits

      ! 4. Group data and partial Bloch sums
      IF (sbe_env%grp_ready) THEN
         DEALLOCATE (sbe_env%grp_images, sbe_env%grp_first, sbe_env%grp_q, sbe_env%grp_phases)
         ALLOCATE (sbe_env%grp_images(n_list), sbe_env%grp_first(n_grp + 1), sbe_env%grp_q(n_grp), &
                   sbe_env%grp_phases(n_grp))
         sbe_env%grp_images(:) = images(order)
         sbe_env%grp_first(:) = grp_first(1:n_grp + 1)
         DO i_grp = 1, n_grp
            ! q_g at the middle of the group, so no image's q_R lies further from it than half the group's width
            sbe_env%grp_q(i_grp) = 0.5_dp*(q(grp_first(i_grp)) + q(grp_first(i_grp + 1) - 1))
         END DO
         CALL build_group_sums(sbe_env)
      END IF

      ! 5. Output
      IF (unit_nr > 0) THEN
         IF (sbe_env%grp_ready) THEN
            WRITE (unit_nr, "(A,T71,I10)") " SBE| Number of image groups", n_grp
            WRITE (unit_nr, "(A,T71,I10)") " SBE| Number of image cells in the groups", n_list
            WRITE (unit_nr, "(A,T71,F10.3)") " SBE| Memory for image group sums, largest rank [GiB]", &
               REAL(sum_bytes, KIND=dp)/(1024.0_dp**3)
            WRITE (unit_nr, "(A,T70,ES11.3)") " SBE| Grouping tolerance [bohr]", tol
            IF (n_grp > 1) WRITE (unit_nr, "(A,T59,2ES11.3)") &
               " SBE| Largest group half-width, smallest group gap [bohr]", max_half_width, min_gap
         ELSE
            WRITE (unit_nr, "(A,T71,I10)") " SBE| Number of image groups", 0
            IF (.NOT. one_line) THEN
               WRITE (unit_nr, "(A)") " SBE| Image groups not used: EFIELD POLARISATION in several directions"
            ELSE IF (.NOT. pays) THEN
               WRITE (unit_nr, "(A)") " SBE| Image groups not used: too few image cells per group"
            ELSE
               WRITE (unit_nr, "(A,F0.1,A)") " SBE| Image groups not used: their sums exceed ", &
                  REAL(max_group_sum_bytes, KIND=dp)/(1024.0_dp**3), " GiB per rank"
            END IF
         END IF
      END IF

      DEALLOCATE (in_union, images, q, order, grp_first)
      CALL timestop(handle)
   END SUBROUTINE build_image_groups

! **************************************************************************************************
!> \brief Stores per local k-point the partial Bloch sums G_g(k) = Σ_{R∈g} e^(2πi k·n_R) X(R) of each image
!>        group g, X = S, d_α, H0; for ∂H0/∂k_α the summand is i R_α e^(2πi k·n_R) H0(R), R = hmat n_R
!> \param sbe_env SBE environment, with grp_images, grp_first and grp_q set by build_image_groups
!> \date 12.2026
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE build_group_sums(sbe_env)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_group_sums'

      INTEGER                                            :: grp_begin, grp_end, handle, i_dir, &
                                                            i_grp, ikp, ikp_local, ispin, n_grp

      CALL timeset(routineN, handle)
      n_grp = SIZE(sbe_env%grp_q)
      DEALLOCATE (sbe_env%overlap_grp, sbe_env%moments_grp, sbe_env%ham_zero_grp, sbe_env%ham_zero_dk_grp)
      ALLOCATE (sbe_env%overlap_grp(sbe_env%n_ao, sbe_env%n_ao, n_grp, sbe_env%local_nkp), &
                sbe_env%moments_grp(sbe_env%n_ao, sbe_env%n_ao, n_grp, 3, sbe_env%local_nkp), &
                sbe_env%ham_zero_grp(sbe_env%n_ao, sbe_env%n_ao, n_grp, sbe_env%n_spin, sbe_env%local_nkp), &
                sbe_env%ham_zero_dk_grp(sbe_env%n_ao, sbe_env%n_ao, n_grp, 3, sbe_env%n_spin, sbe_env%local_nkp))
      DO ikp = sbe_env%kpoints%kp_dist(1, sbe_env%mepos), sbe_env%kpoints%kp_dist(2, sbe_env%mepos)
         ikp_local = ikp - sbe_env%kpoints%kp_dist(1, sbe_env%mepos) + 1
         DO i_grp = 1, n_grp
            ! Positions of the group's images in grp_images
            grp_begin = sbe_env%grp_first(i_grp)
            grp_end = sbe_env%grp_first(i_grp + 1) - 1
            ! G_g(k) = Σ_{R∈g} e^(2πi k·n_R) X(R) at the unshifted k
            CALL rs_to_kp(sbe_env%overlap_rs(1, :, :, :), sbe_env%overlap_grp(:, :, i_grp, ikp_local), &
                          sbe_env%kpoints%index_to_cell, sbe_env%kpoints%xkp(:, ikp), &
                          img_list=sbe_env%grp_images(grp_begin:grp_end))
            DO i_dir = 1, 3
               CALL rs_to_kp(sbe_env%moments_rs(i_dir, :, :, :), sbe_env%moments_grp(:, :, i_grp, i_dir, ikp_local), &
                             sbe_env%kpoints%index_to_cell, sbe_env%kpoints%xkp(:, ikp), &
                             img_list=sbe_env%grp_images(grp_begin:grp_end))
            END DO
            DO ispin = 1, sbe_env%n_spin
               CALL rs_to_kp(sbe_env%ham_zero_rs(ispin, :, :, :), &
                             sbe_env%ham_zero_grp(:, :, i_grp, ispin, ikp_local), &
                             sbe_env%kpoints%index_to_cell, sbe_env%kpoints%xkp(:, ikp), &
                             img_list=sbe_env%grp_images(grp_begin:grp_end))
               DO i_dir = 1, 3
                  ! ∂H0/∂k_α: G_g(k) = Σ_{R∈g} i R_α e^(2πi k·n_R) H0(R), R = hmat n_R
                  CALL rs_to_kp(sbe_env%ham_zero_rs(ispin, :, :, :), &
                                sbe_env%ham_zero_dk_grp(:, :, i_grp, i_dir, ispin, ikp_local), &
                                sbe_env%kpoints%index_to_cell, sbe_env%kpoints%xkp(:, ikp), i_dir, sbe_env%hmat, &
                                img_list=sbe_env%grp_images(grp_begin:grp_end))
               END DO
            END DO
         END DO
      END DO
      CALL timestop(handle)
   END SUBROUTINE build_group_sums

! **************************************************************************************************
!> \brief Sets up the store that keeps S, S^-1, d_x,y,z, H0 and its eigenpairs of the update at the end of each RK4
!>        step per local k-point, so that the k1 term of the next step, at the same vector potential, restores them
!> \param sbe_env SBE environment; store_ready is set when the store is used
!> \param unit_nr Output unit, positive on the rank that prints
!> \date 12.2026
!> \author Maximilian Graml
!> \note The decision uses replicated data only, so all ranks take the same path.
! **************************************************************************************************
   SUBROUTINE build_kp_store(sbe_env, unit_nr)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_kp_store'

      INTEGER                                            :: handle, max_local_nkp
      INTEGER(KIND=int_8)                                :: store_bytes
      LOGICAL                                            :: fits, one_spin

      CALL timeset(routineN, handle)

      ! 16 bytes per element of S, S^-1, H0, the eigenvectors and d_x,y,z, 8 per eigenvalue, on the rank with the
      ! most k-points
      max_local_nkp = MAXVAL(sbe_env%kpoints%kp_dist(2, :) - sbe_env%kpoints%kp_dist(1, :) + 1)
      store_bytes = (16_int_8*7*INT(sbe_env%n_ao, int_8)**2 + 8_int_8*sbe_env%n_ao)*max_local_nkp
      ! One spin: a slot holds no spin index
      one_spin = sbe_env%n_spin == 1
      fits = store_bytes <= max_kp_store_bytes
      sbe_env%store_ready = one_spin .AND. fits

      IF (sbe_env%store_ready) THEN
         DEALLOCATE (sbe_env%store_valid, sbe_env%store_vector_potential, sbe_env%overlap_store, &
                     sbe_env%inv_overlap_store, sbe_env%ham_zero_store, sbe_env%eigvectors_store, &
                     sbe_env%moments_store, sbe_env%eigvals_store)
         ALLOCATE (sbe_env%store_valid(sbe_env%local_nkp), source=.FALSE.)
         ALLOCATE (sbe_env%store_vector_potential(3, sbe_env%local_nkp))
         ALLOCATE (sbe_env%eigvals_store(sbe_env%n_ao, sbe_env%local_nkp))
         ALLOCATE (sbe_env%overlap_store(sbe_env%n_ao, sbe_env%n_ao, sbe_env%local_nkp))
         ALLOCATE (sbe_env%inv_overlap_store(sbe_env%n_ao, sbe_env%n_ao, sbe_env%local_nkp))
         ALLOCATE (sbe_env%ham_zero_store(sbe_env%n_ao, sbe_env%n_ao, sbe_env%local_nkp))
         ALLOCATE (sbe_env%eigvectors_store(sbe_env%n_ao, sbe_env%n_ao, sbe_env%local_nkp))
         ALLOCATE (sbe_env%moments_store(3, sbe_env%n_ao, sbe_env%n_ao, sbe_env%local_nkp))
      END IF

      IF (unit_nr > 0) THEN
         IF (sbe_env%store_ready) THEN
            WRITE (unit_nr, "(A,T71,I10)") " SBE| Number of k-points with matrices kept between steps", &
               sbe_env%kpoints%nkp
            WRITE (unit_nr, "(A,T71,F10.3)") " SBE| Memory for kept k-point matrices, largest rank [GiB]", &
               REAL(store_bytes, KIND=dp)/(1024.0_dp**3)
         ELSE
            WRITE (unit_nr, "(A,T71,I10)") " SBE| Number of k-points with matrices kept between steps", 0
            IF (.NOT. one_spin) THEN
               WRITE (unit_nr, "(A)") " SBE| k-point matrices not kept between steps: two spins"
            ELSE
               WRITE (unit_nr, "(A,F0.1,A)") " SBE| k-point matrices not kept between steps: they exceed ", &
                  REAL(max_kp_store_bytes, KIND=dp)/(1024.0_dp**3), " GiB per rank"
            END IF
         END IF
      END IF

      CALL timestop(handle)
   END SUBROUTINE build_kp_store

! **************************************************************************************************
!> \brief Keeps the matrices of the update at the end of the RK4 step for one local k-point, keyed on the vector
!>        potential they belong to
!> \param sbe_env SBE environment, with store_ready, hence one spin (index 1)
!> \param ikp_local Local index of the k-point
!> \date 12.2026
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE save_kp_store(sbe_env, ikp_local)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      INTEGER, INTENT(IN)                                :: ikp_local

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'save_kp_store'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
      sbe_env%overlap_store(:, :, ikp_local) = sbe_env%overlap_kp(:, :)
      sbe_env%inv_overlap_store(:, :, ikp_local) = sbe_env%inv_overlap_kp(:, :)
      sbe_env%ham_zero_store(:, :, ikp_local) = sbe_env%ham_zero_kp(1, :, :)
      sbe_env%moments_store(:, :, :, ikp_local) = sbe_env%moments_kp(:, :, :)
      sbe_env%eigvectors_store(:, :, ikp_local) = sbe_env%eigvectors(1, :, :)
      sbe_env%eigvals_store(:, ikp_local) = sbe_env%eigvals(1, :)
      sbe_env%store_vector_potential(:, ikp_local) = sbe_env%vector_potential_next(:)
      sbe_env%store_valid(ikp_local) = .TRUE.
      CALL timestop(handle)
   END SUBROUTINE save_kp_store

! **************************************************************************************************
!> \brief Restores the matrices kept by save_kp_store for one local k-point; ham_kp is left to the caller
!> \param sbe_env SBE environment, with store_ready, hence one spin (index 1)
!> \param ikp_local Local index of the k-point
!> \date 12.2026
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE restore_kp_store(sbe_env, ikp_local)
      TYPE(sbe_env_type), INTENT(INOUT), POINTER         :: sbe_env
      INTEGER, INTENT(IN)                                :: ikp_local

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'restore_kp_store'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
      sbe_env%overlap_kp(:, :) = sbe_env%overlap_store(:, :, ikp_local)
      sbe_env%inv_overlap_kp(:, :) = sbe_env%inv_overlap_store(:, :, ikp_local)
      sbe_env%ham_zero_kp(1, :, :) = sbe_env%ham_zero_store(:, :, ikp_local)
      sbe_env%moments_kp(:, :, :) = sbe_env%moments_store(:, :, :, ikp_local)
      sbe_env%eigvectors(1, :, :) = sbe_env%eigvectors_store(:, :, ikp_local)
      sbe_env%eigvals(1, :) = sbe_env%eigvals_store(:, ikp_local)
      CALL timestop(handle)
   END SUBROUTINE restore_kp_store
END MODULE sbe
