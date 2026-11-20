!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Collects the converged k-point SCF data into replicated arrays for lrLOSC2.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_kp_data

   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_get_submatrix,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_create,&
                                              dbcsr_deallocate_matrix,&
                                              dbcsr_desymmetrize,&
                                              dbcsr_p_type,&
                                              dbcsr_set,&
                                              dbcsr_type,&
                                              dbcsr_type_antisymmetric,&
                                              dbcsr_type_no_symmetry,&
                                              dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: rskp_transform
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE lrlosc_types,                    ONLY: lrlosc_kp_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind_set,&
                                              qs_kind_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_kp_data'

   PUBLIC :: lrlosc_collect_kp_data, lrlosc_mesh_index, lrlosc_rs_to_k

CONTAINS

! **************************************************************************************************
!> \brief Gather S(k), C(k), eigenvalues and occupations on every rank, set up q mesh and BvK cells
!> \param qs_env ...
!> \param kp ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_collect_kp_data(qs_env, kp, unit_nr)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(INOUT)                :: kp
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_collect_kp_data'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: c_buf
      INTEGER                                            :: handle, i, iat, ik, ik_loc, iq, ix, iy, &
                                                            iz, jk, n, nao, natom, nk, nmo, nocc_k
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf, last_sgf
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: use_real_wfn
      REAL(KIND=dp)                                      :: occ_err
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: re_buf
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers, wkp
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff
      TYPE(cp_fm_type), POINTER                          :: mo_coeff_re
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kpe
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_kp
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_inter_kp
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      NULLIFY (cell, dft_control, kpoints, particle_set, qs_kind_set, matrix_s, sab_nl, para_env, &
               blacs_env, cell_to_index, xkp, wkp)
      CALL get_qs_env(qs_env, cell=cell, dft_control=dft_control, kpoints=kpoints, &
                      particle_set=particle_set, qs_kind_set=qs_kind_set, matrix_s_kp=matrix_s, &
                      para_env=para_env, blacs_env=blacs_env)

      IF (dft_control%nspins /= 1) &
         CPABORT("lrLOSC2: only closed-shell restricted references are implemented")
      IF (.NOT. ASSOCIATED(kpoints)) CPABORT("lrLOSC2 requires a k-point calculation")
      IF (kpoints%symmetry) CPABORT("lrLOSC2 requires &KPOINTS SYMMETRY F")
      IF (.NOT. kpoints%full_grid) CPABORT("lrLOSC2 requires &KPOINTS FULL_GRID T")
      IF (ANY(cell%perd /= 1)) CPABORT("lrLOSC2 requires a three-dimensional periodic cell")

      CALL get_kpoint_info(kpoints, nkp=nk, xkp=xkp, wkp=wkp, use_real_wfn=use_real_wfn, &
                           kp_range=kp_range, sab_nl=sab_nl, cell_to_index=cell_to_index, &
                           para_env_inter_kp=para_env_inter_kp)
      IF (ANY(kpoints%nkp_grid < 1) .OR. PRODUCT(kpoints%nkp_grid) /= nk) &
         CPABORT("lrLOSC2 requires a complete uniform MONKHORST-PACK mesh")

      CALL get_qs_kind_set(qs_kind_set, nsgf=nao)
      natom = SIZE(particle_set)
      nmo = 0
      IF (SIZE(kpoints%kp_env) > 0) THEN
         mos_kp => kpoints%kp_env(1)%kpoint_env%mos
         CALL get_mo_set(mo_set=mos_kp(1), nmo=nmo)
      END IF
      CALL para_env_inter_kp%max(nmo)
      IF (nmo /= nao) CALL cp_abort(__LOCATION__, "lrLOSC2 needs every MO (nmo == nao). "// &
                                    "Set &SCF ADDED_MOS -1 and use diagonalization.")

      kp%nk = nk
      kp%nao = nao
      kp%nmo = nmo
      kp%natom = natom
      kp%mesh = kpoints%nkp_grid
      kp%hmat = cell%hmat
      kp%volume = cell%deth
      ALLOCATE (kp%xkp(3, nk), kp%wkp(nk))
      kp%xkp(:, :) = xkp(:, 1:nk)
      kp%wkp(:) = wkp(1:nk)
      IF (ANY(ABS(kp%wkp - 1.0_dp/REAL(nk, dp)) > 1.0E-10_dp)) &
         CPABORT("lrLOSC2 requires uniform k-point weights")

      ! wrapped positions, consistent with the neighbor lists (no symmetry => pbc)
      ALLOCATE (kp%ratom(3, natom), kp%ao_atom(nao), first_sgf(natom), last_sgf(natom))
      DO iat = 1, natom
         kp%ratom(:, iat) = pbc(particle_set(iat)%r(1:3), cell)
      END DO
      CALL get_particle_set(particle_set, qs_kind_set, first_sgf=first_sgf, last_sgf=last_sgf)
      DO iat = 1, natom
         kp%ao_atom(first_sgf(iat):last_sgf(iat)) = iat
      END DO
      DEALLOCATE (first_sgf, last_sgf)

      ! MO data
      ALLOCATE (kp%c(nao, nmo, nk), kp%eps(nmo, nk), kp%occ(nmo, nk))
      kp%c = (0.0_dp, 0.0_dp)
      kp%eps = 0.0_dp
      kp%occ = 0.0_dp
      ALLOCATE (re_buf(nao, nmo), c_buf(nao, nmo))
      DO ik = kp_range(1), kp_range(2)
         ik_loc = ik - kp_range(1) + 1
         kpe => kpoints%kp_env(ik_loc)%kpoint_env
         mos_kp => kpe%mos
         CALL get_mo_set(mos_kp(1), eigenvalues=eigenvalues, occupation_numbers=occupation_numbers)
         kp%eps(:, ik) = eigenvalues(1:nmo)
         kp%occ(:, ik) = occupation_numbers(1:nmo)
         IF (use_real_wfn) THEN
            CALL get_mo_set(mos_kp(1), mo_coeff=mo_coeff_re)
            CALL cp_fm_get_submatrix(mo_coeff_re, re_buf)
            kp%c(:, :, ik) = CMPLX(re_buf, 0.0_dp, KIND=dp)
         ELSE
            CALL get_mo_set(mos_kp(1), cmo_coeff=cmo_coeff)
            CALL cp_cfm_get_submatrix(cmo_coeff, c_buf)
            kp%c(:, :, ik) = c_buf
         END IF
      END DO
      DEALLOCATE (re_buf, c_buf)
      CALL para_env_inter_kp%sum(kp%c)
      CALL para_env_inter_kp%sum(kp%eps)
      CALL para_env_inter_kp%sum(kp%occ)

      ! occupations: integer closed shell insulator with the same count at every k
      occ_err = MAXVAL(MIN(ABS(kp%occ), ABS(kp%occ - 2.0_dp)))
      IF (occ_err > 1.0E-6_dp) CALL cp_abort(__LOCATION__, &
         "lrLOSC2 requires integer closed-shell occupations (insulator)")
      kp%nocc = COUNT(kp%occ(:, 1) > 1.0_dp)
      DO ik = 1, nk
         nocc_k = COUNT(kp%occ(:, ik) > 1.0_dp)
         IF (nocc_k /= kp%nocc) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: every k point must have the same occupied count")
         IF (ANY(kp%occ(1:nocc_k, ik) < 1.0_dp)) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: occupied MOs must come first")
      END DO
      IF (MINVAL(kp%eps(kp%nocc + 1, :)) - MAXVAL(kp%eps(kp%nocc, :)) <= 1.0E-10_dp) &
         CPABORT("lrLOSC2 requires a nonzero global band gap")

      ! overlap S(k)
      ALLOCATE (kp%s(nao, nao, nk))
      CALL lrlosc_rs_to_k(qs_env, matrix_s, 1, kp%xkp, kp%s)

      ! Gamma-centered q mesh and centered BvK lattice vectors in the same ordering
      ALLOCATE (kp%xq(3, nk), kp%rvec(3, nk), kp%kpq(nk, nk))
      iq = 0
      DO ix = 0, kp%mesh(1) - 1
         DO iy = 0, kp%mesh(2) - 1
            DO iz = 0, kp%mesh(3) - 1
               iq = iq + 1
               kp%rvec(:, iq) = [centered(ix, kp%mesh(1)), centered(iy, kp%mesh(2)), &
                                 centered(iz, kp%mesh(3))]
               kp%xq(:, iq) = REAL(kp%rvec(:, iq), dp)/REAL(kp%mesh, dp)
               IF (ALL(kp%rvec(:, iq) == 0)) THEN
                  kp%gamma_q = iq
                  kp%home_r = iq
               END IF
            END DO
         END DO
      END DO
      DO iq = 1, nk
         DO ik = 1, nk
            jk = lrlosc_mesh_index(kp%xkp, kp%xkp(:, ik) + kp%xq(:, iq))
            IF (jk < 1) CALL cp_abort(__LOCATION__, &
               "lrLOSC2: k+q is not on the k mesh; use a uniform MONKHORST-PACK mesh")
            kp%kpq(ik, iq) = jk
         END DO
      END DO
      ! the mesh must be closed under inversion (time-reversal pairs k, -k)
      DO ik = 1, nk
         IF (lrlosc_mesh_index(kp%xkp, -kp%xkp(:, ik)) < 1) &
            CPABORT("lrLOSC2 requires a k mesh closed under inversion")
      END DO

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T60,3I7)') "LRLOSC| k mesh", kp%mesh
         WRITE (unit_nr, '(T3,A,T60,3I7)') "LRLOSC| nao, nmo, nocc", nao, nmo, kp%nocc
         n = kp%nocc
         WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| parent gap [Hartree]", &
            MINVAL(kp%eps(n + 1, :)) - MAXVAL(kp%eps(n, :))
      END IF
      i = 0

      CALL timestop(handle)

   END SUBROUTINE lrlosc_collect_kp_data

! **************************************************************************************************
!> \brief Dense Bloch sum A(k) = sum_R exp(2 pi i k.R) A(R) of a real-space Quickstep matrix
!>        (overlap or Kohn-Sham, symmetric storage) on every rank
!> \param qs_env ...
!> \param matrix_rs (spin, image)
!> \param ispin ...
!> \param xkp fractional k points (3, nk)
!> \param ak (nao, nao, nk)
! **************************************************************************************************
   SUBROUTINE lrlosc_rs_to_k(qs_env, matrix_rs, ispin, xkp, ak)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_rs
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: ak

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_rs_to_k'

      INTEGER                                            :: handle, ik, nao
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: a_im, a_re
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: fm_a
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dbcsr_type), POINTER                          :: cmatrix, rmatrix, tmpmat
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl

      CALL timeset(routineN, handle)
      NULLIFY (kpoints, matrix_s, para_env, blacs_env, sab_nl, cell_to_index, fm_struct)
      CALL get_qs_env(qs_env, kpoints=kpoints, matrix_s_kp=matrix_s, para_env=para_env, blacs_env=blacs_env)
      CALL get_kpoint_info(kpoints, sab_nl=sab_nl, cell_to_index=cell_to_index)
      nao = SIZE(ak, 1)
      ALLOCATE (a_re(nao, nao), a_im(nao, nao))
      ALLOCATE (rmatrix, cmatrix, tmpmat)
      CALL dbcsr_create(rmatrix, template=matrix_s(1, 1)%matrix, matrix_type=dbcsr_type_symmetric)
      CALL dbcsr_create(cmatrix, template=matrix_s(1, 1)%matrix, matrix_type=dbcsr_type_antisymmetric)
      CALL dbcsr_create(tmpmat, template=matrix_s(1, 1)%matrix, matrix_type=dbcsr_type_no_symmetry)
      CALL cp_dbcsr_alloc_block_from_nbl(rmatrix, sab_nl)
      CALL cp_dbcsr_alloc_block_from_nbl(cmatrix, sab_nl)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=nao, ncol_global=nao, &
                               para_env=para_env)
      CALL cp_fm_create(fm_a, fm_struct, name="lrLOSC A(k)")
      CALL cp_fm_struct_release(fm_struct)
      DO ik = 1, SIZE(xkp, 2)
         CALL dbcsr_set(rmatrix, 0.0_dp)
         CALL dbcsr_set(cmatrix, 0.0_dp)
         CALL rskp_transform(rmatrix=rmatrix, cmatrix=cmatrix, rsmat=matrix_rs, ispin=ispin, &
                             xkp=xkp(1:3, ik), cell_to_index=cell_to_index, sab_nl=sab_nl)
         CALL dbcsr_desymmetrize(rmatrix, tmpmat)
         CALL copy_dbcsr_to_fm(tmpmat, fm_a)
         CALL cp_fm_get_submatrix(fm_a, a_re)
         CALL dbcsr_desymmetrize(cmatrix, tmpmat)
         CALL copy_dbcsr_to_fm(tmpmat, fm_a)
         CALL cp_fm_get_submatrix(fm_a, a_im)
         ak(:, :, ik) = CMPLX(a_re, a_im, KIND=dp)
      END DO
      CALL cp_fm_release(fm_a)
      CALL dbcsr_deallocate_matrix(rmatrix)
      CALL dbcsr_deallocate_matrix(cmatrix)
      CALL dbcsr_deallocate_matrix(tmpmat)
      DEALLOCATE (a_re, a_im)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_rs_to_k

! **************************************************************************************************
!> \brief Index of the mesh point equal to x modulo reciprocal lattice vectors, or -1
!> \param mesh ...
!> \param x ...
!> \return ...
! **************************************************************************************************
   FUNCTION lrlosc_mesh_index(mesh, x) RESULT(idx)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: mesh
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: x
      INTEGER                                            :: idx

      INTEGER                                            :: i
      REAL(KIND=dp), DIMENSION(3)                        :: d

      idx = -1
      DO i = 1, SIZE(mesh, 2)
         d = mesh(:, i) - x
         d = d - ANINT(d)
         IF (ALL(ABS(d) < 1.0E-8_dp)) THEN
            idx = i
            RETURN
         END IF
      END DO
   END FUNCTION lrlosc_mesh_index

! **************************************************************************************************
!> \brief fftfreq-style centered integer: 0, 1, ..., -1
!> \param i ...
!> \param n ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION centered(i, n) RESULT(c)
      INTEGER, INTENT(IN)                                :: i, n
      INTEGER                                            :: c

      IF (i < (n + 1)/2) THEN
         c = i
      ELSE
         c = i - n
      END IF
   END FUNCTION centered

END MODULE lrlosc_kp_data
