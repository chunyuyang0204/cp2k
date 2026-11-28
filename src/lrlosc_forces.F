!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Relaxed-density state and nuclear forces of periodic lrLOSC2 (lib_lrLOSC scf = 1).
!>
!>        E(R) = E_DFA[P] + E_lrLOSC(Lambda[P]),  Lambda_k = C_lo^H S_k P_k S_k C_lo,
!>        dE_lrLOSC = sum_k w_k Tr[V_k dLambda_k],  F_k = H_k + S_k Q_k S_k,  Q_k = C_lo V_k C_lo^H.
!>        P is stationary for fixed C_lo and kappa_R, so
!>          dE/dR = dE_DFA/dR|_P - sum_k w_k Tr[(W_k - A_k) dS_k/dR] + (responses of C_lo, kappa),
!>        with W_k = C f eps C^H from the eigenpairs of the full F and the explicit metric term
!>          A_k = P S Q + Q S P                                    (S inside Lambda)
!>              + c_ref Z c_ref^H     (orthonormal LOs: C_lo = c_ref G^-1/2; c_ref = C_lo, G = 1 when
!>                                     the LOs are not read from a file)
!>        where G = c_ref^H S c_ref = U g U^H, Y = c_ref^H S P S c_ref, B = Y G^-1/2 V + V G^-1/2 Y and
!>        Z = U [(U^H B U) o D] U^H with the divided differences D_ij of g^-1/2. A is subtracted
!>        from W(k) before the inverse Bloch transform, so the Quickstep overlap derivatives (forces
!>        of matrix_w_kp) give the complete metric term; the DFA part is the regular force of P.
!>        LO_FILE_READ + KAPPA_FILE_READ make C_lo(R) and kappa_R explicit: the force is exact.
!>        Self-localized LOs add their unitary rotations dC_lo = C_lo X (X anti-Hermitian) and a computed
!>        curvature its response; both are not implemented yet (FORCE_NEGLECT_RESPONSE drops them).
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_forces
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_copy,&
                                              dbcsr_create,&
                                              dbcsr_p_type,&
                                              dbcsr_set
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_density_transform
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE lrlosc_curvature,                ONLY: lrlosc_lo_potential
   USE lrlosc_linalg,                   ONLY: herm_eig,&
                                              z_one,&
                                              zmm
   USE lrlosc_scf,                      ONLY: lrlosc_commit_orbitals
   USE lrlosc_types,                    ONLY: lrlosc_kp_type,&
                                              lrlosc_lo_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_forces'

   PUBLIC :: lrlosc_relaxed_state, lrlosc_post_scf_forces

CONTAINS

! **************************************************************************************************
!> \brief Commit the relaxed lrLOSC2 orbitals (kp%c, kp%eps) to Quickstep, add E_lrLOSC to the total
!>        energy and, for forces, replace matrix_w_kp by the real-space images of W - A.
!> \param qs_env ...
!> \param kp eigenpairs of the full Fock matrix at the converged density
!> \param lo C_lo; lo%lo2co is updated; lo%c_ref (LO_FILE_READ) enables the file metric term
!> \param kappa_r frozen curvature
!> \param calc_forces build the force W matrix
!> \param e_total E_DFA[P] + E_lrLOSC of the committed orbitals
!> \param e_losc E_lrLOSC of the committed orbitals
!> \param unit_nr ...
!> \param metric_term the LO metric term of A (default); off when dC_lo/dR is supplied in full
!>        (frozen parent MOs, FROZEN_STATE_RELOCALIZE)
! **************************************************************************************************
   SUBROUTINE lrlosc_relaxed_state(qs_env, kp, lo, kappa_r, calc_forces, e_total, e_losc, unit_nr, metric_term)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_lo_type), INTENT(INOUT)                :: lo
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: kappa_r
      LOGICAL, INTENT(IN)                                :: calc_forces
      REAL(KIND=dp), INTENT(OUT)                         :: e_total, e_losc
      INTEGER, INTENT(IN)                                :: unit_nr
      LOGICAL, INTENT(IN), OPTIONAL                      :: metric_term

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_relaxed_state'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: sc
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: hk, vk
      INTEGER                                            :: handle, ik
      REAL(KIND=dp)                                      :: e_dfa
      TYPE(qs_energy_type), POINTER                      :: energy

      CALL timeset(routineN, handle)
      NULLIFY (energy)
      CALL get_qs_env(qs_env, energy=energy)
      energy%lrlosc = 0.0_dp
      ALLOCATE (hk(kp%nao, kp%nao, kp%nk), vk(lo%nlo, lo%nlo, kp%nk), sc(kp%nao, kp%nmo))
      CALL lrlosc_commit_orbitals(qs_env, kp, hk, e_dfa)
      DO ik = 1, kp%nk
         CALL zmm('N', 'N', kp%s(:, :, ik), kp%c(:, :, ik), sc)
         CALL zmm('C', 'N', lo%c_lo(:, :, ik), sc, lo%lo2co(:, :, ik))
      END DO
      CALL lrlosc_lo_potential(kp, lo%lo2co, kappa_r, e_losc, vk)
      energy%lrlosc = e_losc
      energy%total = e_dfa + e_losc
      e_total = energy%total
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| E_DFA of the relaxed density [Hartree]", e_dfa
         WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| Quickstep total energy incl. lrLOSC [Hartree]", &
            e_total
      END IF
      IF (calc_forces) CALL lrlosc_force_w_matrix(qs_env, kp, lo, vk, unit_nr, metric_term)
      DEALLOCATE (hk, vk, sc)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_relaxed_state

! **************************************************************************************************
!> \brief matrix_w_kp <- inverse Bloch transform of W_k - A_k (see the module header)
!> \param qs_env ...
!> \param kp ...
!> \param lo ...
!> \param vk (nlo, nlo, nk) LO-basis potential of the committed density
!> \param unit_nr ...
!> \param metric_term ...
! **************************************************************************************************
   SUBROUTINE lrlosc_force_w_matrix(qs_env, kp, lo, vk, unit_nr, metric_term)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: vk
      INTEGER, INTENT(IN)                                :: unit_nr
      LOGICAL, INTENT(IN), OPTIONAL                      :: metric_term

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_force_w_matrix'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: amat, cw, pmat, qmat, t1, wk
      INTEGER                                            :: handle, i, ik, ik_loc, nao, nlo, nmo
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: use_real_wfn
      REAL(KIND=dp)                                      :: amax, imag_max, lo_err
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fmwork
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp, matrix_w_kp
      TYPE(kpoint_env_type), POINTER                     :: kpe
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl

      CALL timeset(routineN, handle)
      NULLIFY (blacs_env, fm_struct, matrix_s_kp, matrix_w_kp, kpoints, para_env, sab_nl)
      CALL get_qs_env(qs_env, kpoints=kpoints, matrix_s_kp=matrix_s_kp, matrix_w_kp=matrix_w_kp, &
                      para_env=para_env, blacs_env=blacs_env)
      IF (.NOT. ASSOCIATED(matrix_w_kp)) CPABORT("lrLOSC2 forces: matrix_w_kp is not allocated")
      CALL get_kpoint_info(kpoints, kp_range=kp_range, use_real_wfn=use_real_wfn, sab_nl=sab_nl)
      nao = kp%nao
      nmo = kp%nmo
      nlo = lo%nlo

      ALLOCATE (amat(nao, nao), cw(nao, nmo), pmat(nao, nao), qmat(nao, nao), t1(nao, nao), &
                wk(nao, nao))
      amax = 0.0_dp
      imag_max = 0.0_dp
      lo_err = 0.0_dp
      DO ik = kp_range(1), kp_range(2)
         ik_loc = ik - kp_range(1) + 1
         kpe => kpoints%kp_env(ik_loc)%kpoint_env
         ! P = C f C^H and W = C f eps C^H of the full Fock matrix
         DO i = 1, nmo
            cw(:, i) = kp%c(:, i, ik)*kp%occ(i, ik)
         END DO
         CALL zmm('N', 'C', cw, kp%c(:, :, ik), pmat)
         DO i = 1, nmo
            cw(:, i) = cw(:, i)*kp%eps(i, ik)
         END DO
         CALL zmm('N', 'C', cw, kp%c(:, :, ik), wk)
         ! A = P S Q + Q S P with Q = C_lo V C_lo^H
         CALL lo_operator(lo%c_lo(:, :, ik), vk(:, :, ik), qmat)
         CALL zmm('N', 'N', kp%s(:, :, ik), qmat, t1)
         CALL zmm('N', 'N', pmat, t1, amat)
         amat(:, :) = amat + CONJG(TRANSPOSE(amat))
         ! orthonormality of the LOs: the metric part of dC_lo is explicit for any parametrization;
         ! self-localized LOs use c_ref = C_lo (G = 1), leaving only their unitary rotations as response
         IF (PRESENT(metric_term)) THEN
            IF (.NOT. metric_term) THEN
               ! nothing: the caller adds the whole dC_lo/dR
            ELSE IF (ALLOCATED(lo%c_ref)) THEN
               CALL file_metric_term(kp%s(:, :, ik), pmat, lo%c_ref(:, :, ik), lo%c_lo(:, :, ik), &
                                     vk(:, :, ik), amat, lo_err)
            ELSE
               CALL file_metric_term(kp%s(:, :, ik), pmat, lo%c_lo(:, :, ik), lo%c_lo(:, :, ik), &
                                     vk(:, :, ik), amat, lo_err)
            END IF
         ELSE IF (ALLOCATED(lo%c_ref)) THEN
            CALL file_metric_term(kp%s(:, :, ik), pmat, lo%c_ref(:, :, ik), lo%c_lo(:, :, ik), &
                                  vk(:, :, ik), amat, lo_err)
         ELSE
            CALL file_metric_term(kp%s(:, :, ik), pmat, lo%c_lo(:, :, ik), lo%c_lo(:, :, ik), &
                                  vk(:, :, ik), amat, lo_err)
         END IF
         amax = MAX(amax, MAXVAL(ABS(amat)))
         wk(:, :) = wk - amat
         wk(:, :) = 0.5_dp*(wk + CONJG(TRANSPOSE(wk)))
         IF (use_real_wfn) THEN
            imag_max = MAX(imag_max, MAXVAL(ABS(AIMAG(wk))))
            CALL cp_fm_set_submatrix(kpe%wmat(1, 1), REAL(wk, dp))
         ELSE
            CALL cp_fm_set_submatrix(kpe%wmat(1, 1), REAL(wk, dp))
            CALL cp_fm_set_submatrix(kpe%wmat(2, 1), AIMAG(wk))
         END IF
      END DO
      DEALLOCATE (amat, cw, pmat, qmat, t1, wk)
      CALL para_env%max(amax)
      CALL para_env%max(imag_max)
      CALL para_env%max(lo_err)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T56,ES25.6)') "LRLOSC| forces: max |A(k)| of the lrLOSC metric term", amax
         WRITE (unit_nr, '(T3,A,T56,ES25.6)') "LRLOSC| forces: max |C_lo - c_ref G^-1/2|", lo_err
      END IF
      IF (use_real_wfn .AND. imag_max > 1.0E-8_dp) CALL cp_abort(__LOCATION__, &
         "lrLOSC2 forces: complex W(k) on a real-wavefunction k-point set")
      IF (lo_err > 1.0E-6_dp) CALL cp_abort(__LOCATION__, &
         "lrLOSC2 forces: the LO-file orbitals are not c_ref (c_ref^H S c_ref)^-1/2; nmo must equal nao")

      ! inverse Bloch transform of W - A onto the overlap images
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=nao, ncol_global=nao, &
                               para_env=para_env)
      ALLOCATE (fmwork(4))
      DO i = 1, SIZE(fmwork)
         CALL cp_fm_create(fmwork(i), fm_struct)
      END DO
      CALL cp_fm_struct_release(fm_struct)
      DO ik = 1, SIZE(matrix_w_kp, 2)
         CALL dbcsr_set(matrix_w_kp(1, ik)%matrix, 0.0_dp)
      END DO
      CALL kpoint_density_transform(kpoints, matrix_w_kp, .TRUE., matrix_s_kp(1, 1)%matrix, sab_nl, fmwork)
      CALL cp_fm_release(fmwork)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_force_w_matrix

! **************************************************************************************************
!> \brief Q = C_lo V C_lo^H
!> \param c_lo (nao, nlo)
!> \param v (nlo, nlo)
!> \param q (nao, nao)
! **************************************************************************************************
   SUBROUTINE lo_operator(c_lo, v, q)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: c_lo, v
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: q

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: cv

      ALLOCATE (cv(SIZE(c_lo, 1), SIZE(c_lo, 2)))
      CALL zmm('N', 'N', c_lo, v, cv)
      CALL zmm('N', 'C', cv, c_lo, q)
      DEALLOCATE (cv)
   END SUBROUTINE lo_operator

! **************************************************************************************************
!> \brief A <- A + c_ref Z c_ref^H, the metric response of the symmetric orthonormalization
!>        C_lo = c_ref G^-1/2, G = c_ref^H S c_ref (see the module header)
!> \param s S(k)
!> \param p P(k)
!> \param c_ref file coefficients (nao, nlo)
!> \param c_lo orthonormal LOs in use (consistency check)
!> \param v V(k) (nlo, nlo)
!> \param a accumulated metric term (nao, nao)
!> \param err max |C_lo - c_ref G^-1/2| so far
! **************************************************************************************************
   SUBROUTINE file_metric_term(s, p, c_ref, c_lo, v, a, err)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: s, p, c_ref, c_lo, v
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: a
      REAL(KIND=dp), INTENT(INOUT)                       :: err

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: b, m, sc, t, u, y
      INTEGER                                            :: i, j, nao, nlo
      REAL(KIND=dp)                                      :: d
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: g, gm

      nao = SIZE(c_ref, 1)
      nlo = SIZE(c_ref, 2)
      ALLOCATE (b(nlo, nlo), m(nlo, nlo), sc(nao, nlo), t(nao, nlo), u(nlo, nlo), y(nlo, nlo), &
                g(nlo), gm(nlo))
      ! G = U g U^H and M = G^-1/2
      CALL zmm('N', 'N', s, c_ref, sc)
      CALL zmm('C', 'N', c_ref, sc, u)
      u(:, :) = 0.5_dp*(u + CONJG(TRANSPOSE(u)))
      CALL herm_eig(u, g)
      IF (g(1) <= 1.0E-10_dp) CPABORT("lrLOSC2 forces: the LO-file orbitals are linearly dependent")
      gm(:) = 1.0_dp/SQRT(g)
      DO j = 1, nlo
         t(1:nlo, j) = u(:, j)*gm(j)
      END DO
      CALL zmm('N', 'C', t(1:nlo, :), u, m)
      ! consistency: C_lo = c_ref M
      CALL zmm('N', 'N', c_ref, m, t)
      err = MAX(err, MAXVAL(ABS(t - c_lo)))
      ! Y = c_ref^H S P S c_ref
      CALL zmm('N', 'N', p, sc, t)
      CALL zmm('C', 'N', sc, t, y)
      ! B = Y M V + V M Y, rotated to the eigenbasis of G
      CALL zmm('N', 'N', y, m, b)
      CALL zmm('N', 'N', b, v, m)
      b(:, :) = m + CONJG(TRANSPOSE(m))
      CALL zmm('N', 'N', b, u, m)
      CALL zmm('C', 'N', u, m, b)
      ! divided differences of g^-1/2
      DO j = 1, nlo
         DO i = 1, nlo
            IF (ABS(g(i) - g(j)) > 1.0E-8_dp*MAX(g(i), g(j))) THEN
               d = (gm(i) - gm(j))/(g(i) - g(j))
            ELSE
               d = -0.25_dp*(gm(i)**3 + gm(j)**3)
            END IF
            b(i, j) = b(i, j)*d
         END DO
      END DO
      ! Z = U (B o D) U^H, A += c_ref Z c_ref^H
      CALL zmm('N', 'N', u, b, m)
      CALL zmm('N', 'C', m, u, b)
      CALL zmm('N', 'N', c_ref, b, t)
      CALL zmm('N', 'C', t, c_ref, a, beta=z_one)
      DEALLOCATE (b, m, sc, t, u, y, g, gm)
   END SUBROUTINE file_metric_term

! **************************************************************************************************
!> \brief SCF 0: Quickstep keeps the parent state; the lrLOSC2 energy is added to its total energy and,
!>        for forces, the explicit metric term -A (A = P S Q + Q S P of the parent density) to the
!>        parent W in matrix_w_kp
!> \param qs_env ...
!> \param kp parent state
!> \param lo ...
!> \param kappa_r ...
!> \param e_losc energy correction
!> \param unit_nr ...
!> \param calc_forces add the metric term to matrix_w_kp
! **************************************************************************************************
   SUBROUTINE lrlosc_post_scf_forces(qs_env, kp, lo, kappa_r, e_losc, unit_nr, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: kappa_r
      REAL(KIND=dp), INTENT(IN)                          :: e_losc
      INTEGER, INTENT(IN)                                :: unit_nr
      LOGICAL, INTENT(IN)                                :: calc_forces

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: amat, cw, pmat, qmat, t1
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: vk
      INTEGER                                            :: i, ik, ik_loc, img, nao
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp)                                      :: e_tmp
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fmwork
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp, matrix_w_kp, wtmp
      TYPE(kpoint_env_type), POINTER                     :: kpe
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(qs_energy_type), POINTER                      :: energy

      NULLIFY (blacs_env, fm_struct, matrix_s_kp, matrix_w_kp, wtmp, kpe, kpoints, para_env, sab_nl, energy)
      CALL get_qs_env(qs_env, energy=energy, kpoints=kpoints, matrix_s_kp=matrix_s_kp, &
                      matrix_w_kp=matrix_w_kp, para_env=para_env, blacs_env=blacs_env)
      energy%lrlosc = e_losc
      energy%total = energy%total + e_losc
      IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| Quickstep total energy incl. lrLOSC [Hartree]", &
         energy%total
      IF (.NOT. calc_forces) RETURN
      IF (.NOT. ASSOCIATED(matrix_w_kp)) CPABORT("lrLOSC2 forces: matrix_w_kp is not allocated")
      CALL get_kpoint_info(kpoints, kp_range=kp_range, sab_nl=sab_nl)
      nao = kp%nao
      ALLOCATE (vk(lo%nlo, lo%nlo, kp%nk), amat(nao, nao), cw(nao, kp%nmo), pmat(nao, nao), qmat(nao, nao), &
                t1(nao, nao))
      CALL lrlosc_lo_potential(kp, lo%lo2co, kappa_r, e_tmp, vk)
      DO ik = kp_range(1), kp_range(2)
         ik_loc = ik - kp_range(1) + 1
         kpe => kpoints%kp_env(ik_loc)%kpoint_env
         DO i = 1, kp%nmo
            cw(:, i) = kp%c(:, i, ik)*kp%occ(i, ik)
         END DO
         CALL zmm('N', 'C', cw, kp%c(:, :, ik), pmat)
         CALL lo_operator(lo%c_lo(:, :, ik), vk(:, :, ik), qmat)
         CALL zmm('N', 'N', kp%s(:, :, ik), qmat, t1)
         CALL zmm('N', 'N', pmat, t1, amat)
         amat(:, :) = -(amat + CONJG(TRANSPOSE(amat)))
         CALL cp_fm_set_submatrix(kpe%wmat(1, 1), REAL(amat, dp))
         IF (SIZE(kpe%wmat, 1) > 1) CALL cp_fm_set_submatrix(kpe%wmat(2, 1), AIMAG(amat))
      END DO
      DEALLOCATE (vk, amat, cw, pmat, qmat, t1)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=nao, ncol_global=nao, para_env=para_env)
      ALLOCATE (fmwork(4))
      DO i = 1, SIZE(fmwork)
         CALL cp_fm_create(fmwork(i), fm_struct)
      END DO
      CALL cp_fm_struct_release(fm_struct)
      CALL dbcsr_allocate_matrix_set(wtmp, 1, SIZE(matrix_w_kp, 2))
      DO img = 1, SIZE(matrix_w_kp, 2)
         ALLOCATE (wtmp(1, img)%matrix)
         CALL dbcsr_create(wtmp(1, img)%matrix, template=matrix_w_kp(1, img)%matrix)
         CALL dbcsr_copy(wtmp(1, img)%matrix, matrix_w_kp(1, img)%matrix)
         CALL dbcsr_set(wtmp(1, img)%matrix, 0.0_dp)
      END DO
      CALL kpoint_density_transform(kpoints, wtmp, .TRUE., matrix_s_kp(1, 1)%matrix, sab_nl, fmwork)
      CALL cp_fm_release(fmwork)
      DO img = 1, SIZE(matrix_w_kp, 2)
         CALL dbcsr_add(matrix_w_kp(1, img)%matrix, wtmp(1, img)%matrix, 1.0_dp, 1.0_dp)
      END DO
      CALL dbcsr_deallocate_matrix_set(wtmp)
   END SUBROUTINE lrlosc_post_scf_forces

END MODULE lrlosc_forces
