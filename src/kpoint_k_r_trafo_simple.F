!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Implements simple k-space/R-space transformations and Gamma-point MIC reconstruction.
!> \note The real-space matrices are replicated on every rank, so these routines need more memory
!>       than those of kpoint_methods.F.
!> \par History
!>       11.2025 created [Stepan Marek]
!> \author Stepan Marek
! **************************************************************************************************
MODULE kpoint_k_r_trafo_simple
   USE cell_types,                      ONLY: cell_type,&
                                              minimum_image_weights
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_info,&
                                              dbcsr_get_readonly_block_p,&
                                              dbcsr_p_type,&
                                              dbcsr_type,&
                                              dbcsr_type_antisymmetric,&
                                              dbcsr_type_no_symmetry
   USE cp_fm_struct,                    ONLY: cp_fm_struct_equivalent
   USE cp_fm_types,                     ONLY: cp_fm_get_info,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_types,                    ONLY: kpoint_type
   USE mathconstants,                   ONLY: twopi,&
                                              z_zero
   USE message_passing,                 ONLY: mp_comm_type
   USE omp_lib,                         ONLY: omp_get_max_threads,&
                                              omp_in_parallel
   USE particle_types,                  ONLY: particle_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'kpoint_k_r_trafo_simple'
   ! Multiply-adds per call below which threads cost more than they save: rows x columns x images summed in
   ! rs_to_kp (real), rows x columns x groups in groups_to_kp (complex, about two real ones); chosen from
   ! rs_to_kp's timings, used untimed for groups_to_kp
   INTEGER(KIND=int_8), PARAMETER, PRIVATE :: min_work_threaded = 2_int_8**15

   PUBLIC :: replicate_rs_matrices, &
             rs_to_kp, &
             groups_to_kp, &
             fm_gamma_to_kp, &
             fm_rs_to_kp, &
             add_kp_to_all_rs, &
             fm_add_kp_to_all_rs, &
             add_kp_to_rs

CONTAINS
! **************************************************************************************************
!> \brief Convert dbcsr matrices representing operators in real-space image cells to arrays
!> \param rs_dbcsr_in Array of dbcsr matrices
!> \param kpoint_in The kpoint environment of the source matrix (providing neighbor list and cell_to_index)
!> \param rs_array_out Multidimensional array - matrices are duplicated on each MPI rank
!>                     dim  1 : spin, dim 2 : rows, dim 3 : cols, dim 4 : image index
!> \param cell_to_index_out Cell to index array for the destination array
!> \param spins_to_repl Number of spins to replicate -- upper bound in rs_arra_out spin index
!> \date 11.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE replicate_rs_matrices(rs_dbcsr_in, kpoint_in, rs_array_out, cell_to_index_out, spins_to_repl)
      ! dimension 1 : spin, dimension 2 : image cell index
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rs_dbcsr_in
      TYPE(kpoint_type), POINTER                         :: kpoint_in
      REAL(KIND=dp), DIMENSION(:, :, :, :)               :: rs_array_out
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index_out
      INTEGER, OPTIONAL                                  :: spins_to_repl

      CHARACTER(LEN=*), PARAMETER :: routineN = 'replicate_rs_matrices'

      CHARACTER                                          :: matrix_sym
      INTEGER                                            :: handle, iatom, ispin, jatom, n_spin, &
                                                            src_index
      INTEGER, DIMENSION(3)                              :: cell
      TYPE(mp_comm_type)                                 :: group
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_kp_src

      CALL timeset(routineN, handle)

      IF (SIZE(rs_dbcsr_in, 2) < 1) THEN
         CALL cp_abort(__LOCATION__, "No source image cells provided!")
      END IF
      ! Start by constructing the cell_to_index_src
      sab_kp_src => kpoint_in%sab_nl
      ! NOTE : The first index in matrix_s_kp is not spin index, but number of derivatives.
      !        But, for matrix_ks_kp, this is indeed the spin index.
      IF (PRESENT(spins_to_repl)) THEN
         n_spin = spins_to_repl
      ELSE
         n_spin = SIZE(rs_dbcsr_in, 1)
      END IF
      CALL dbcsr_get_info(rs_dbcsr_in(1, 1)%matrix, group=group, matrix_type=matrix_sym)
      DO ispin = 1, n_spin
         CALL neighbor_list_iterator_create(iterator, sab_kp_src)
         DO WHILE (neighbor_list_iterate(iterator) == 0)
            CALL get_iterator_info(iterator, cell=cell, iatom=iatom, jatom=jatom)
            src_index = kpoint_in%cell_to_index(cell(1), cell(2), cell(3))
            IF (src_index == 0) THEN
               CALL cp_abort(__LOCATION__, "Image not found in the source array.")
            END IF
            ! NOTE : Expect only specific symmetry storage relevant for kpoint calculations
            IF (matrix_sym == dbcsr_type_no_symmetry) THEN
               CALL write_block_no_sym(iatom, jatom, cell, rs_dbcsr_in(ispin, src_index)%matrix, &
                                       rs_array_out(ispin, :, :, :), cell_to_index_out)
            ELSE
               CALL write_block_symmetric(iatom, jatom, cell, rs_dbcsr_in(ispin, src_index)%matrix, &
                                          rs_array_out(ispin, :, :, :), cell_to_index_out, &
                                          MERGE(-1.0_dp, 1.0_dp, matrix_sym == dbcsr_type_antisymmetric))
            END IF
         END DO
         CALL neighbor_list_iterator_release(iterator)
      END DO
      CALL group%sum(rs_array_out(:, :, :, :))
      CALL timestop(handle)
   END SUBROUTINE replicate_rs_matrices
! **************************************************************************************************
!> \brief Expand a triangular image block and its symmetric or antisymmetric mirror.
!> \param iatom first atom index
!> \param jatom second atom index
!> \param cell Current cell (of second atom)
!> \param matrix_in Input DBCSR matrix in canonical atom order
!> \param array_out Multidimensional array - dim 1 : rows, dim 2 : cols, dim 3 : rs_index
!> \param cell_to_index_out Mapping of cell coords to rs_indices
!> \param transpose_sign -1 for antisymmetric SOC image matrices, +1 otherwise
!> \date 11.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE write_block_symmetric(iatom, jatom, cell, matrix_in, array_out, cell_to_index_out, transpose_sign)
      INTEGER, INTENT(IN)                                :: iatom, jatom
      INTEGER, DIMENSION(3), INTENT(IN)                  :: cell
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_in
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT)   :: array_out
      INTEGER, DIMENSION(:, :, :), INTENT(IN), POINTER   :: cell_to_index_out
      REAL(dp), INTENT(IN)                               :: transpose_sign

      INTEGER                                            :: col_offset, col_size, dest_index, &
                                                            dest_index_t, i, i_g, j, j_g, &
                                                            row_offset, row_size
      INTEGER, DIMENSION(:), POINTER                     :: col_offsets, row_offsets
      LOGICAL                                            :: found
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block

      CALL dbcsr_get_info(matrix_in, row_blk_offset=row_offsets, col_blk_offset=col_offsets)
      IF (iatom > jatom) THEN
         CALL dbcsr_get_readonly_block_p(matrix_in, row=jatom, col=iatom, block=block, &
                                         row_size=row_size, col_size=col_size, found=found)
         IF (.NOT. found) RETURN
         ! Block found, prepare for write
         dest_index = cell_to_index_out(-cell(1), -cell(2), -cell(3))
         IF (dest_index == 0) CPABORT("Mirror image index not present.")
         dest_index_t = cell_to_index_out(cell(1), cell(2), cell(3))
         IF (dest_index_t == 0) CPABORT("Image index not present.")
         row_offset = row_offsets(jatom)
         col_offset = col_offsets(iatom)
      ELSE
         CALL dbcsr_get_readonly_block_p(matrix_in, row=iatom, col=jatom, block=block, &
                                         row_size=row_size, col_size=col_size, found=found)
         IF (.NOT. found) RETURN
         ! Block found, prepare for write
         dest_index = cell_to_index_out(cell(1), cell(2), cell(3))
         IF (dest_index == 0) CPABORT("Image index not present.")
         dest_index_t = cell_to_index_out(-cell(1), -cell(2), -cell(3))
         IF (dest_index_t == 0) CPABORT("Mirror image index not present.")
         row_offset = row_offsets(iatom)
         col_offset = col_offsets(jatom)
      END IF
      ! The stored block is already in canonical atom order. Only the mirror changes sign.
      !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(i,j,i_g,j_g) &
      !$OMP SHARED(row_size, col_size, row_offset, col_offset, array_out, &
      !$OMP dest_index, dest_index_t, block, iatom, jatom, transpose_sign)
      DO i = 1, row_size
         i_g = i + row_offset - 1
         DO j = 1, col_size
            j_g = j + col_offset - 1
            array_out(i_g, j_g, dest_index) = block(i, j)
            IF (iatom /= jatom) array_out(j_g, i_g, dest_index_t) = transpose_sign*block(i, j)
         END DO
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE write_block_symmetric
! **************************************************************************************************
!> \brief Write a single block from the dbcsr matrix to correct place, assuming no symmetry dbcsr
!> \param iatom first atom index
!> \param jatom second atom index
!> \param cell Current cell (of second atom)
!> \param matrix_in DBCSR matrix input, symmetric assumed (A_(mu nu)^(R) = A_(nu mu)^(-R))
!> \param array_out Multidimensional array - dim 1 : rows, dim 2 : cols, dim 3 : rs_index
!> \param cell_to_index_out Mapping of cell coords to rs_indices
!> \date 11.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE write_block_no_sym(iatom, jatom, cell, matrix_in, array_out, cell_to_index_out)
      INTEGER, INTENT(IN)                                :: iatom, jatom
      INTEGER, DIMENSION(3), INTENT(IN)                  :: cell
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_in
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT)   :: array_out
      INTEGER, DIMENSION(:, :, :), INTENT(IN), POINTER   :: cell_to_index_out

      INTEGER                                            :: col_offset, col_size, dest_index, i, &
                                                            i_g, j, j_g, row_offset, row_size
      INTEGER, DIMENSION(:), POINTER                     :: col_offsets, row_offsets
      LOGICAL                                            :: found
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block

      dest_index = cell_to_index_out(cell(1), cell(2), cell(3))
      IF (dest_index == 0) CPABORT("Image index not present.")
      CALL dbcsr_get_info(matrix_in, row_blk_offset=row_offsets, col_blk_offset=col_offsets)
      row_offset = row_offsets(iatom)
      col_offset = col_offsets(jatom)
      CALL dbcsr_get_readonly_block_p(matrix_in, row=iatom, col=jatom, block=block, found=found, &
                                      row_size=row_size, col_size=col_size)
      !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(i, j, i_g, j_g) &
      !$OMP SHARED(row_size, col_size, row_offset, col_offset, dest_index, block, array_out)
      DO i = 1, row_size
         i_g = i + row_offset - 1
         DO j = 1, col_size
            j_g = j + col_offset - 1
            array_out(i_g, j_g, dest_index) = block(i, j)
         END DO
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE write_block_no_sym
! **************************************************************************************************
!> \brief M_μν(k) = Σ_R e^(2πi k·n_R) M_μν(R), n_R = index_to_cell(:, R), over the listed images R;
!>        with deriv_direction α, ∂M_μν(k)/∂k_α = Σ_R i R_α e^(2πi k·n_R) M_μν(R), R = hmat n_R
!> \param rs_real Multidimensional array of real parts of the matrix, dim 1 : rows, dim 2 : cols, dim 3 : image index
!> \param ks_complex Target complex k-space matrix
!> \param index_to_cell Gets the image cell coordinates from the rs_dbcsr index
!> \param xkp Single kpoint where the transformation is evalued at
!> \param deriv_direction Derivative direction - indicates along which cartesian direction to take the derivative
!> \param hmat Cell size matrix, required for the derivative
!> \param img_list Images summed, as indices into dim 3 of rs_real; all when absent, none gives a zero matrix
!> \date 11.2025
!> \par History
!>    12.2026 Threads over column blocks, optional img_list [Maximilian Graml]
!> \author Stepan Marek
!> \note Threads take blocks of columns, at most one each, so each writes only its own columns of
!>       ks_complex and needs no reduction. No threads inside a caller's parallel region (the k-point
!>       moments call it there) or below min_work_threaded.
! **************************************************************************************************
   SUBROUTINE rs_to_kp(rs_real, ks_complex, index_to_cell, xkp, deriv_direction, hmat, img_list)
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: rs_real
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: ks_complex
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      INTEGER, INTENT(IN), OPTIONAL                      :: deriv_direction
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN), &
         OPTIONAL                                        :: hmat
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: img_list

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rs_to_kp'

      COMPLEX(KIND=dp)                                   :: factor, phase
      INTEGER :: block_width, first_col, handle, i_block, i_col, i_img, i_list, i_row, &
         max_block_width, n_blocks, n_col, n_list, n_row, n_threads
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: images
      REAL(KIND=dp)                                      :: angle
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: factor_im, factor_re
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ks_block_im, ks_block_re
      REAL(KIND=dp), DIMENSION(3)                        :: cell_vector

      CALL timeset(routineN, handle)
      ! Steps:
      !   1. Sizes and the images to sum
      !   2. Factor f_R of each image
      !   3. Threads from the work
      !   4. Sums per column block
      IF (PRESENT(deriv_direction) .AND. .NOT. PRESENT(hmat)) THEN
         CALL cp_abort(__LOCATION__, "Derivative requested but h matrix not provided!")
      END IF

      ! 1. Sizes and the images to sum
      ! One list in both cases, so step 4 reads rs_real(:, :, images(i_list)) either way
      n_row = SIZE(ks_complex, 1)
      n_col = SIZE(ks_complex, 2)
      IF (PRESENT(img_list)) THEN
         n_list = SIZE(img_list)
         ALLOCATE (images(n_list))
         images(:) = img_list(:)
      ELSE
         n_list = SIZE(rs_real, 3)
         ALLOCATE (images(n_list))
         images(:) = [(i_img, i_img=1, n_list)]
      END IF

      ! 2. Factor f_R of each image
      ! f_R = e^(2πi k·n_R), n_R = index_to_cell(:, R); for ∂/∂k_α, f_R = i R_α e^(2πi k·n_R)
      ALLOCATE (factor_re(n_list), factor_im(n_list))
      DO i_list = 1, n_list
         angle = twopi*SUM(xkp(:)*index_to_cell(:, images(i_list)))
         phase = CMPLX(COS(angle), SIN(angle), KIND=dp)
         IF (PRESENT(deriv_direction)) THEN
            ! R_α = Σ_β hmat_αβ n_R,β, the Cartesian cell vector
            cell_vector = MATMUL(hmat, index_to_cell(1:3, images(i_list)))
            factor = CMPLX(0.0_dp, cell_vector(deriv_direction), KIND=dp)*phase
         ELSE
            factor = phase
         END IF
         factor_re(i_list) = REAL(factor, KIND=dp)
         factor_im(i_list) = AIMAG(factor)
      END DO

      ! 3. Threads from the work
      ! None inside a caller's parallel region, nor below min_work_threaded
      IF (.NOT. omp_in_parallel() .AND. INT(n_row, int_8)*n_col*n_list >= min_work_threaded) THEN
         n_threads = omp_get_max_threads()
      ELSE
         n_threads = 1
      END IF
      ! MAX: an empty matrix gets width 1 and no block
      max_block_width = MAX(1, (n_col + n_threads - 1)/n_threads)
      n_blocks = (n_col + max_block_width - 1)/max_block_width

      ! 4. Sums per column block
      ! Re/Im ks_μν(k) = Σ_R Re/Im(f_R) rs_μν(R), ν in the block's columns; rs_real is real, so the
      ! two parts are real sums over the same operand, and each block writes only its own columns
      !$OMP PARALLEL IF(n_blocks > 1) DEFAULT(NONE) &
      !$OMP SHARED(rs_real, ks_complex, images, factor_re, factor_im, n_row, n_col, n_list, max_block_width, n_blocks) &
      !$OMP PRIVATE(ks_block_re, ks_block_im, i_block, first_col, block_width, i_list, i_col, i_row)
      ALLOCATE (ks_block_re(n_row, max_block_width), ks_block_im(n_row, max_block_width))
      !$OMP DO SCHEDULE(STATIC)
      DO i_block = 1, n_blocks
         first_col = (i_block - 1)*max_block_width + 1
         block_width = MIN(n_col, i_block*max_block_width) - first_col + 1
         ks_block_re(:, 1:block_width) = 0.0_dp
         ks_block_im(:, 1:block_width) = 0.0_dp
         DO i_list = 1, n_list
            DO i_col = 1, block_width
               DO i_row = 1, n_row
                  ks_block_re(i_row, i_col) = ks_block_re(i_row, i_col) + &
                                              factor_re(i_list)*rs_real(i_row, first_col + i_col - 1, images(i_list))
                  ks_block_im(i_row, i_col) = ks_block_im(i_row, i_col) + &
                                              factor_im(i_list)*rs_real(i_row, first_col + i_col - 1, images(i_list))
               END DO
            END DO
         END DO
         ks_complex(:, first_col:first_col + block_width - 1) = &
            CMPLX(ks_block_re(:, 1:block_width), ks_block_im(:, 1:block_width), KIND=dp)
      END DO
      !$OMP END DO
      DEALLOCATE (ks_block_re, ks_block_im)
      !$OMP END PARALLEL
      CALL timestop(handle)
   END SUBROUTINE rs_to_kp

! **************************************************************************************************
!> \brief M_μν = Σ_g φ_g G_μν,g, a k-space matrix from partial Bloch sums G_g over groups of images,
!>        each group turned by its phase φ_g
!> \param grp_sums Partial Bloch sums, dim 1 : rows, dim 2 : cols, dim 3 : groups
!> \param phases Phase of each group
!> \param ks_complex Target complex k-space matrix
!> \date 12.2026
!> \author Maximilian Graml
!> \note Threads take blocks of columns with rs_to_kp's setup; each block keeps one complex accumulator, where
!>       rs_to_kp keeps a real and an imaginary one. One thread sums each element over the groups in ascending
!>       order, so the result does not depend on the number of threads.
! **************************************************************************************************
   SUBROUTINE groups_to_kp(grp_sums, phases, ks_complex)
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: grp_sums
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: phases
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: ks_complex

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'groups_to_kp'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: ks_block
      INTEGER                                            :: block_width, first_col, handle, i_block, &
                                                            i_col, i_grp, i_row, max_block_width, &
                                                            n_blocks, n_col, n_grp, n_row, &
                                                            n_threads

      CALL timeset(routineN, handle)
      ! Steps:
      !   1. Threads from the work
      !   2. Sums per column block
      n_row = SIZE(ks_complex, 1)
      n_col = SIZE(ks_complex, 2)
      n_grp = SIZE(phases)

      ! 1. Threads from the work
      ! None inside a caller's parallel region, nor below min_work_threaded
      IF (.NOT. omp_in_parallel() .AND. INT(n_row, int_8)*n_col*n_grp >= min_work_threaded) THEN
         n_threads = omp_get_max_threads()
      ELSE
         n_threads = 1
      END IF
      ! MAX: an empty matrix gets width 1 and no block
      max_block_width = MAX(1, (n_col + n_threads - 1)/n_threads)
      n_blocks = (n_col + max_block_width - 1)/max_block_width

      ! 2. Sums per column block
      ! ks_μν = Σ_g φ_g G_μν,g, ν in the block's columns; each block writes only its own columns
      !$OMP PARALLEL IF(n_blocks > 1) DEFAULT(NONE) &
      !$OMP SHARED(grp_sums, phases, ks_complex, n_row, n_col, n_grp, max_block_width, n_blocks) &
      !$OMP PRIVATE(ks_block, i_block, first_col, block_width, i_grp, i_col, i_row)
      ALLOCATE (ks_block(n_row, max_block_width))
      !$OMP DO SCHEDULE(STATIC)
      DO i_block = 1, n_blocks
         first_col = (i_block - 1)*max_block_width + 1
         block_width = MIN(n_col, i_block*max_block_width) - first_col + 1
         ks_block(:, 1:block_width) = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
         DO i_grp = 1, n_grp
            DO i_col = 1, block_width
               DO i_row = 1, n_row
                  ks_block(i_row, i_col) = ks_block(i_row, i_col) + &
                                           phases(i_grp)*grp_sums(i_row, first_col + i_col - 1, i_grp)
               END DO
            END DO
         END DO
         ks_complex(:, first_col:first_col + block_width - 1) = ks_block(:, 1:block_width)
      END DO
      !$OMP END DO
      DEALLOCATE (ks_block)
      !$OMP END PARALLEL
      CALL timestop(handle)
   END SUBROUTINE groups_to_kp

! **************************************************************************************************
!> \brief Reconstruct a complex k-point matrix from a real Gamma matrix using one MIC phase.
!>        Among images within 1.0E-6 of the minimum distance, select the last candidate
!>        in index_to_cell order whose lattice coordinates lie between -1 and 1.
!> \param cfm_kp Complex output, with the same distributed layout as fm_gamma.
!> \param fm_gamma Real Gamma matrix.
!> \param cell Simulation cell.
!> \param particle_set Atom positions defining the minimum images.
!> \param atom_from_bf Atom index of each row/column basis function.
!> \param index_to_cell Candidate lattice translations, indexed (direction, image).
!> \param xkp Target k-point in reciprocal-cell coordinates.
! **************************************************************************************************
   SUBROUTINE fm_gamma_to_kp(cfm_kp, fm_gamma, cell, particle_set, atom_from_bf, index_to_cell, xkp)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: cfm_kp
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_gamma
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      TYPE(particle_type), DIMENSION(:), INTENT(IN)      :: particle_set
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_from_bf
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: index_to_cell
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fm_gamma_to_kp'

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: phases, row_phases
      INTEGER                                            :: handle, i_atom, i_atom_old, i_cell, &
                                                            i_mic_cell, i_row, j_atom, j_atom_old, &
                                                            j_col, ncol_local, nrow_local, &
                                                            num_cells
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: same_layout
      REAL(KIND=dp)                                      :: arg
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: weights

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(fm_gamma%matrix_struct))
      CPASSERT(fm_gamma%matrix_struct%nrow_global == fm_gamma%matrix_struct%ncol_global)
      CPASSERT(SIZE(atom_from_bf) == fm_gamma%matrix_struct%nrow_global)
      CPASSERT(ALL(atom_from_bf >= 1) .AND. ALL(atom_from_bf <= SIZE(particle_set)))
      CPASSERT(SIZE(index_to_cell, 1) == 3 .AND. SIZE(index_to_cell, 2) > 0)
      IF (.NOT. ASSOCIATED(cfm_kp%local_data)) CALL cp_cfm_create(cfm_kp, fm_gamma%matrix_struct)
      same_layout = cp_fm_struct_equivalent(cfm_kp%matrix_struct, fm_gamma%matrix_struct)
      same_layout = same_layout .AND. ALL(cfm_kp%matrix_struct%descriptor == fm_gamma%matrix_struct%descriptor)
      CPASSERT(same_layout)
      CALL cp_fm_get_info(fm_gamma, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      num_cells = SIZE(index_to_cell, 2)
      ALLOCATE (weights(num_cells), phases(num_cells), row_phases(nrow_local))
      DO i_cell = 1, num_cells
         arg = DOT_PRODUCT(REAL(index_to_cell(:, i_cell), KIND=dp), xkp)
         phases(i_cell) = CMPLX(COS(twopi*arg), SIN(twopi*arg), KIND=dp)
      END DO

      j_atom_old = 0
      phase = CMPLX(1.0_dp, 0.0_dp, dp)
      DO j_col = 1, ncol_local
         j_atom = atom_from_bf(col_indices(j_col))
         IF (j_atom /= j_atom_old) THEN
            ! Reuse the atom-pair phases for all local columns on the same atom.
            i_atom_old = 0
            DO i_row = 1, nrow_local
               i_atom = atom_from_bf(row_indices(i_row))
               IF (i_atom /= i_atom_old) THEN
                  CALL minimum_image_weights(particle_set(i_atom)%r, particle_set(j_atom)%r, &
                                             cell, index_to_cell, weights)
                  ! The weights identify the nearest images; use only the last eligible phase.
                  i_mic_cell = FINDLOC(weights > 0.0_dp .AND. &
                                       ALL(ABS(index_to_cell) <= 1, DIM=1), .TRUE., DIM=1, BACK=.TRUE.)
                  CPASSERT(i_mic_cell > 0)
                  phase = phases(i_mic_cell)
               END IF
               row_phases(i_row) = phase
               i_atom_old = i_atom
            END DO
            j_atom_old = j_atom
         END IF
         cfm_kp%local_data(1:nrow_local, j_col) = row_phases*fm_gamma%local_data(1:nrow_local, j_col)
      END DO

      CALL timestop(handle)

   END SUBROUTINE fm_gamma_to_kp

! **************************************************************************************************
!> \brief Transforms array of fm RS matrices into cfm k-space matrix, at given kpoint index
!> \param cfm_kp The resulting complex fm matrix, containing the k-space matrix elements
!> \param fm_rs The real space matrix array
!> \param kpoints Structure containing information about number, positions, weights etc. of kpoints
!> \param ikp Index of the target kpoint at which the transformation is evaluated
!> \par History
!>    05.2024 Created [Jan Wilhelm]
!>    11.2025 Moved to general file [Stepan Marek]
! **************************************************************************************************
   SUBROUTINE fm_rs_to_kp(cfm_kp, fm_rs, kpoints, ikp)
      TYPE(cp_cfm_type)                                  :: cfm_kp
      TYPE(cp_fm_type), DIMENSION(:)                     :: fm_rs
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER                                            :: ikp

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fm_rs_to_kp'

      INTEGER                                            :: handle, img, nimages, nimages_fm_rs

      CALL timeset(routineN, handle)

      nimages = SIZE(kpoints%index_to_cell, 2)
      nimages_fm_rs = SIZE(fm_rs)

      IF (nimages /= nimages_fm_rs) CALL cp_abort(__LOCATION__, "Index to cell and provided fm "// &
                                                  "array are inconsistent.")

      cfm_kp%local_data(:, :) = z_zero
      DO img = 1, nimages

         CALL add_rs_to_kp(cfm_kp%local_data, fm_rs(img)%local_data, kpoints%xkp(1:3, ikp), &
                           img, kpoints%index_to_cell)

      END DO

      CALL timestop(handle)
   END SUBROUTINE fm_rs_to_kp
! **************************************************************************************************
!> \brief Adds one image: ks_μν += e^(2πi k·n_R) rs_μν(R), R = imindex, n_R = index_to_cell(:, R)
!> \param ks_array_out The array representing (part) of the complex k-space matrix
!> \param rs_array_in The RS input array
!> \param xkp The kpoint coordinates, in units of unit cell
!> \param imindex The RS index, used for index to cell determination
!> \param index_to_cell Getting cell coordinates from the imindex
!> \par History
!>    05.2024 Created [Jan Wilhelm]
!>    11.2025 Added k-derivative option [Shridhar Shanbhag]
!>    11.2025 Moved to general file [Stepan Marek]
!>    12.2026 k-derivative option removed, rs_to_kp applies it itself [Maximilian Graml]
!> \note Always produces non-symmetric matrix, given a non-symmetric RS array
! **************************************************************************************************
   SUBROUTINE add_rs_to_kp(ks_array_out, rs_array_in, xkp, imindex, index_to_cell)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: ks_array_out
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: rs_array_in
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      INTEGER, INTENT(IN)                                :: imindex
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: index_to_cell

      COMPLEX(KIND=dp)                                   :: phase_factor
      INTEGER                                            :: i, j

      phase_factor = CMPLX(COS(twopi*SUM(xkp(:)*index_to_cell(:, imindex))), &
                           SIN(twopi*SUM(xkp(:)*index_to_cell(:, imindex))), KIND=dp)

      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP PRIVATE(i,j) &
      !$OMP SHARED(ks_array_out, rs_array_in, phase_factor)
      DO j = 1, SIZE(ks_array_out, 2)
         DO i = 1, SIZE(ks_array_out, 1)
            ks_array_out(i, j) = ks_array_out(i, j) + phase_factor*rs_array_in(i, j)
         END DO
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE add_rs_to_kp
! **************************************************************************************************
!> \brief Adds given kpoint matrix to all rs matrices
!> \param array_kp Input k-space matrix array
!> \param array_rs Output rs arrays
!> \param kpoints Structure containing information about number, positions, weights etc. of kpoints
!> \param ikp Index of the target kpoint at which the transformation is evaluated
!> \param index_to_cell_ext External supplied index_to_cell
!> \par History
!>    05.2024 Created [Jan Wilhelm]
!>    11.2025 Moved to general file [Stepan Marek]
!> \note Part of transform in parallelism over k-points (hence why not for a single rs cell)
! **************************************************************************************************
   SUBROUTINE add_kp_to_all_rs(array_kp, array_rs, kpoints, ikp, index_to_cell_ext)
      COMPLEX(KIND=dp), DIMENSION(:, :)                  :: array_kp
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: array_rs
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER                                            :: ikp
      INTEGER, DIMENSION(:, :), OPTIONAL, POINTER        :: index_to_cell_ext

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_kp_to_all_rs'

      INTEGER                                            :: handle, img
      INTEGER, DIMENSION(3)                              :: cell
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell

      index_to_cell => kpoints%index_to_cell
      IF (PRESENT(index_to_cell_ext)) index_to_cell => index_to_cell_ext

      CALL timeset(routineN, handle)

      IF (SIZE(array_rs, 3) /= SIZE(index_to_cell, 2)) CALL cp_abort(__LOCATION__, &
                                                                  "The provided RS array and cell_to_index array are inconsistent.")

      DO img = 1, SIZE(array_rs, 3)
         cell(:) = index_to_cell(:, img)
         CALL add_kp_to_rs(array_kp, array_rs(:, :, img), cell, kpoints, ikp)
      END DO

      CALL timestop(handle)
   END SUBROUTINE add_kp_to_all_rs
! **************************************************************************************************
!> \brief Adds given kpoint matrix to a single rs matrix
!> \param cfm_kp The input complex fm matrix, containing the k-space matrix elements
!> \param fm_rs The real space matrix array
!> \param kpoints Structure containing information about number, positions, weights etc. of kpoints
!> \param ikp Index of the target kpoint at which the transformation is evaluated
!> \par History
!>    05.2024 Created [Jan Wilhelm]
!>    11.2025 Moved to general file [Stepan Marek]
!> \note Part of transform in parallelism over k-points (hence why not for a single rs cell)
! **************************************************************************************************
   SUBROUTINE fm_add_kp_to_all_rs(cfm_kp, fm_rs, kpoints, ikp)
      TYPE(cp_cfm_type)                                  :: cfm_kp
      TYPE(cp_fm_type), DIMENSION(:)                     :: fm_rs
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER                                            :: ikp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fm_add_kp_to_all_rs'

      INTEGER                                            :: handle, img
      INTEGER, DIMENSION(3)                              :: cell

      CALL timeset(routineN, handle)

      IF (SIZE(fm_rs, 1) /= SIZE(kpoints%index_to_cell, 2)) CALL cp_abort(__LOCATION__, &
                                                                  "The provided RS array and cell_to_index array are inconsistent.")

      DO img = 1, SIZE(fm_rs, 1)
         cell(:) = kpoints%index_to_cell(:, img)
         CALL add_kp_to_rs(cfm_kp%local_data, fm_rs(img)%local_data, cell, kpoints, ikp)
      END DO
      CALL timestop(handle)
   END SUBROUTINE fm_add_kp_to_all_rs
! **************************************************************************************************
!> \brief Adds given kpoint matrix to a single rs matrix
!> \param array_kp The resulting complex fm matrix, containing the k-space matrix elements
!> \param array_rs The real space matrix array
!> \param cell The image cell of the target RS matrix
!> \param kpoints Structure containing information about number, positions, weights etc. of kpoints
!> \param ikp Index of the target kpoint at which the transformation is evaluated
!> \par History
!>    05.2024 Created [Jan Wilhelm]
!>    11.2025 Moved to general file [Stepan Marek]
!> \note Part of transform in parallelism over k-points (hence why not for a single rs cell)
! **************************************************************************************************
   SUBROUTINE add_kp_to_rs(array_kp, array_rs, cell, kpoints, ikp)
      COMPLEX(KIND=dp), DIMENSION(:, :)                  :: array_kp
      REAL(KIND=dp), DIMENSION(:, :)                     :: array_rs
      INTEGER, DIMENSION(3)                              :: cell
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER                                            :: ikp

      REAL(KIND=dp)                                      :: phase

      ! Determine the phase
      phase = twopi*SUM(kpoints%xkp(:, ikp)*cell(:))
      ! The array is real - it is assumed that imaginary parts cancel each other, so they are not handled
      ! Then e^(-i phi) S(k) = Re(S(k)) cos(phi) - i sin (phi) i Im(S(k)) =
      ! = Re(S(k)) cos(phi) + Im(S(k)) sin(phi)
      array_rs(:, :) = array_rs(:, :) + (REAL(array_kp(:, :))*COS(phase) + &
                                         AIMAG(array_kp(:, :))*SIN(phase))*kpoints%wkp(ikp)
   END SUBROUTINE add_kp_to_rs
! **************************************************************************************************
!> \brief Calculates the inverse transform, assuming all kpoints are present on the given rank
!> \param array_kp The input complex fm matrix, containing the k-space matrix elements
!> \param array_rs The output real space matrix array
!> \param cell The image cell of the target RS matrix
!> \param kpoints Structure containing information about number, positions, weights etc. of kpoints
!> \par History
!>    05.2024 Created [Jan Wilhelm]
!>    11.2025 Moved to general file [Stepan Marek]
!> \note Part of transform in parallelism over k-points
! **************************************************************************************************
   SUBROUTINE kp_to_rs(array_kp, array_rs, cell, kpoints)
      COMPLEX(KIND=dp), DIMENSION(:, :, :)               :: array_kp
      REAL(KIND=dp), DIMENSION(:, :)                     :: array_rs
      INTEGER, DIMENSION(3)                              :: cell
      TYPE(kpoint_type), POINTER                         :: kpoints

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'kp_to_rs'

      INTEGER                                            :: handle, ikp

      IF (kpoints%nkp /= SIZE(array_kp, 3)) CALL cp_abort(__LOCATION__, &
                                                          "Provided kpoints and array_kp are inconsistent.")

      CALL timeset(routineN, handle)

      array_rs(:, :) = 0.0_dp
      DO ikp = 1, kpoints%nkp
         CALL add_kp_to_rs(array_kp(:, :, ikp), array_rs, cell, kpoints, ikp)
      END DO

      CALL timestop(handle)
   END SUBROUTINE kp_to_rs
END MODULE kpoint_k_r_trafo_simple
