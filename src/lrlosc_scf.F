!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Density self-consistency of periodic lrLOSC2 with frozen AO localized orbitals and a frozen
!>        curvature (the inner SCF of lib_lrLOSC scf = 1 and 4).
!>
!>        E[P] = E_DFA[P] + E_lrLOSC(lambda[P]),  lambda_k = C_lo^H S P_k S C_lo / 2,
!>        F(k) = H_DFA(k)[P] + (S C_lo) V_k (S C_lo)^H,
!>        with V_k the LO-basis potential of lrlosc_lo_potential. The Kohn-Sham part H_DFA[P] and
!>        E_DFA[P] come from the regular Quickstep build for the committed k-point orbitals; the
!>        Fock matrices are extrapolated by CDIIS and diagonalized densely in k space, so the
!>        long-ranged lrLOSC potential is never truncated to the orbital neighbor lists.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_scf

   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_set_submatrix,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_density_matrices,&
                                              kpoint_density_transform
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE lrlosc_curvature,                ONLY: lrlosc_lo_potential
   USE lrlosc_kp_data,                  ONLY: lrlosc_rs_to_k
   USE lrlosc_linalg,                   ONLY: herm_eig,&
                                              herm_power,&
                                              z_zero,&
                                              zmm
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_kp_type,&
                                              lrlosc_lo_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_ks_methods,                   ONLY: qs_ks_update_qs_env
   USE qs_ks_types,                     ONLY: qs_ks_did_change
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho_methods,                  ONLY: qs_rho_update_rho
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_scf'

   PUBLIC :: lrlosc_commit_orbitals, lrlosc_density_scf

CONTAINS

! **************************************************************************************************
!> \brief Store replicated k-point orbitals in Quickstep, rebuild P(R), rho and the Kohn-Sham matrix
!> \param qs_env ...
!> \param kp replicated data; kp%c, kp%eps and kp%occ are committed
!> \param hk dense H_DFA(k) (nao, nao, nk) of the committed density
!> \param e_dfa total Quickstep energy of the committed density
! **************************************************************************************************
   SUBROUTINE lrlosc_commit_orbitals(qs_env, kp, hk, e_dfa)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: hk
      REAL(KIND=dp), INTENT(OUT)                         :: e_dfa

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_commit_orbitals'

      INTEGER                                            :: handle, i, ik, ik_loc
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: use_real_wfn
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fmwork
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_kp, matrix_s_kp, rho_ao_kp
      TYPE(kpoint_env_type), POINTER                     :: kpe
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_kp
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)
      NULLIFY (blacs_env, kpoints, matrix_ks_kp, matrix_s_kp, rho_ao_kp, para_env, sab_nl, energy, &
               rho, fm_struct)
      CALL get_qs_env(qs_env, kpoints=kpoints, matrix_s_kp=matrix_s_kp, rho=rho, para_env=para_env, &
                      blacs_env=blacs_env)
      CALL get_kpoint_info(kpoints, kp_range=kp_range, use_real_wfn=use_real_wfn, sab_nl=sab_nl)

      DO ik = kp_range(1), kp_range(2)
         ik_loc = ik - kp_range(1) + 1
         kpe => kpoints%kp_env(ik_loc)%kpoint_env
         mos_kp => kpe%mos
         CALL get_mo_set(mos_kp(1), eigenvalues=eigenvalues, occupation_numbers=occupation_numbers)
         eigenvalues(1:kp%nmo) = kp%eps(:, ik)
         occupation_numbers(1:kp%nmo) = kp%occ(:, ik)
         IF (use_real_wfn) THEN
            CALL get_mo_set(mos_kp(1), mo_coeff=mo_coeff)
            CALL cp_fm_set_submatrix(mo_coeff, REAL(kp%c(:, :, ik), dp))
         ELSE
            CALL get_mo_set(mos_kp(1), cmo_coeff=cmo_coeff)
            CALL cp_cfm_set_submatrix(cmo_coeff, kp%c(:, :, ik))
         END IF
      END DO

      CALL kpoint_density_matrices(kpoints)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=kp%nao, ncol_global=kp%nao, &
                               para_env=para_env)
      ALLOCATE (fmwork(4))
      DO i = 1, SIZE(fmwork)
         CALL cp_fm_create(fmwork(i), fm_struct)
      END DO
      CALL cp_fm_struct_release(fm_struct)
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      CALL kpoint_density_transform(kpoints, rho_ao_kp, .FALSE., matrix_s_kp(1, 1)%matrix, sab_nl, &
                                    fmwork, overlap_rs=matrix_s_kp)
      CALL cp_fm_release(fmwork)
      CALL qs_rho_update_rho(rho, qs_env=qs_env)
      CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)
      CALL qs_ks_update_qs_env(qs_env, calculate_forces=.FALSE., just_energy=.FALSE.)

      CALL get_qs_env(qs_env, matrix_ks_kp=matrix_ks_kp, energy=energy)
      CALL lrlosc_rs_to_k(qs_env, matrix_ks_kp, 1, kp%xkp, hk)
      DO ik = 1, kp%nk
         hk(:, :, ik) = 0.5_dp*(hk(:, :, ik) + CONJG(TRANSPOSE(hk(:, :, ik))))
      END DO
      e_dfa = energy%total
      CALL timestop(handle)
   END SUBROUTINE lrlosc_commit_orbitals

! **************************************************************************************************
!> \brief Relax the density for frozen AO LOs (lo%c_lo) and a frozen kappa_R. On return kp%c and
!>        kp%eps are the eigenpairs of F(k) at the converged density, lo%lo2co = C_lo^H S C and
!>        eps_dfa(n, k) = <n|H_DFA(k)|n>.
!> \param qs_env ...
!> \param kp ...
!> \param lo ...
!> \param kappa_r (nlo, nlo, nk)
!> \param ctrl ...
!> \param e_tot E_DFA + E_lrLOSC of the converged density
!> \param e_losc E_lrLOSC of the converged density
!> \param eps_dfa (nmo, nk)
!> \param converged ...
!> \param unit_nr ...
!> \param e_start E_DFA of the incoming orbitals (rebuilt, without density mixing)
! **************************************************************************************************
   SUBROUTINE lrlosc_density_scf(qs_env, kp, lo, kappa_r, ctrl, e_tot, e_losc, eps_dfa, converged, unit_nr, &
                                 e_start)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(INOUT)                :: kp
      TYPE(lrlosc_lo_type), INTENT(INOUT)                :: lo
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: kappa_r
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      REAL(KIND=dp), INTENT(OUT)                         :: e_tot, e_losc
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: eps_dfa
      LOGICAL, INTENT(OUT)                               :: converged
      INTEGER, INTENT(IN)                                :: unit_nr
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: e_start

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_density_scf'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: a, b, f, pmat, u
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: hk, sclo, vk, xk
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :) :: ediis, fdiis
      INTEGER                                            :: handle, i, ik, info, it, j, jk, nao, &
                                                            ndrop, nk, nlo, nmo, nocc, nown, &
                                                            nstore, slot
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ipiv, my_k
      REAL(KIND=dp)                                      :: de, e_dfa, e_old, errmax, gapk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: w
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: bmat, rhs
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)
      CALL get_qs_env(qs_env, para_env=para_env)
      nk = kp%nk
      nao = kp%nao
      nmo = kp%nmo
      nocc = kp%nocc
      nlo = lo%nlo
      ! k points diagonalized by this rank
      nown = 0
      DO ik = 1, nk
         IF (MODULO(ik - 1, para_env%num_pe) == para_env%mepos) nown = nown + 1
      END DO
      ALLOCATE (my_k(nown))
      nown = 0
      DO ik = 1, nk
         IF (MODULO(ik - 1, para_env%num_pe) /= para_env%mepos) CYCLE
         nown = nown + 1
         my_k(nown) = ik
      END DO

      ALLOCATE (hk(nao, nao, nk), sclo(nao, nlo, nk), vk(nlo, nlo, nk), xk(nao, nao, MAX(nown, 1)), &
                fdiis(nao, nao, MAX(nown, 1), ctrl%inner_ndiis), ediis(nao, nao, MAX(nown, 1), ctrl%inner_ndiis), &
                a(nao, nao), b(nao, nao), f(nao, nao), pmat(nao, nao), u(nao, nao), w(nao))
      DO ik = 1, nk
         CALL zmm('N', 'N', kp%s(:, :, ik), lo%c_lo(:, :, ik), sclo(:, :, ik))
      END DO
      ! Lowdin orthonormalization X = S^-1/2 of the owned k points
      DO j = 1, nown
         xk(:, :, j) = kp%s(:, :, my_k(j))
         CALL herm_power(xk(:, :, j), -0.5_dp, 1.0E-14_dp, ndrop)
         IF (ndrop > 0) CALL cp_abort(__LOCATION__, &
            "lrLOSC2 SCF: the overlap S(k) is numerically singular; remove linear dependencies")
      END DO

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(/,T3,A)') "LRLOSC| density SCF with frozen LOs and curvature (CDIIS in k space)"
         WRITE (unit_nr, '(T3,A,T16,A,T38,A,T60,A)') "LRLOSC| iter", "E_DFA + E_lrLOSC", "delta E", &
            "max |[F,P]|"
      END IF
      converged = .FALSE.
      e_old = 0.0_dp
      nstore = 0
      slot = 0
      DO it = 1, ctrl%inner_max_iter + 1
         ! F[P_in] and E[P_in]
         CALL lrlosc_commit_orbitals(qs_env, kp, hk, e_dfa)
         IF (it == 1 .AND. PRESENT(e_start)) e_start = e_dfa
         DO ik = 1, nk
            CALL zmm('C', 'N', sclo(:, :, ik), kp%c(:, :, ik), lo%lo2co(:, :, ik))
         END DO
         CALL lrlosc_lo_potential(kp, lo%lo2co, kappa_r, e_losc, vk)
         e_tot = e_dfa + e_losc
         slot = MODULO(slot, ctrl%inner_ndiis) + 1
         nstore = MIN(nstore + 1, ctrl%inner_ndiis)
         errmax = 0.0_dp
         DO j = 1, nown
            ik = my_k(j)
            CALL fock_k(ik, f)
            fdiis(:, :, j, slot) = f
            ! orthonormal-basis commutator X (F P S - S P F) X
            CALL zmm('N', 'C', kp%c(:, 1:nocc, ik), kp%c(:, 1:nocc, ik), pmat)
            CALL zmm('N', 'N', f, pmat, a)
            CALL zmm('N', 'N', a, kp%s(:, :, ik), b)
            a(:, :) = b - CONJG(TRANSPOSE(b))
            CALL zmm('N', 'N', xk(:, :, j), a, b)
            CALL zmm('N', 'N', b, xk(:, :, j), a)
            ediis(:, :, j, slot) = a
            errmax = MAX(errmax, MAXVAL(ABS(a)))
         END DO
         CALL para_env%max(errmax)
         de = e_tot - e_old
         IF (unit_nr > 0) THEN
            IF (it == 1) THEN
               WRITE (unit_nr, '(T3,A,I5,F22.12,T38,A,T56,ES14.4)') "LRLOSC|", it, e_tot, "-", errmax
            ELSE
               WRITE (unit_nr, '(T3,A,I5,F22.12,ES16.4,T56,ES14.4)') "LRLOSC|", it, e_tot, de, errmax
            END IF
         END IF
         IF (it > 1 .AND. ABS(de) < ctrl%inner_eps_energy .AND. errmax < ctrl%inner_eps_grad) converged = .TRUE.
         IF (converged .OR. it > ctrl%inner_max_iter) EXIT
         e_old = e_tot

         ! CDIIS extrapolation of F over the stored iterations
         ALLOCATE (bmat(nstore + 1, nstore + 1), rhs(nstore + 1, 1), ipiv(nstore + 1))
         bmat = 0.0_dp
         DO i = 1, nstore
            DO jk = 1, nstore
               DO j = 1, nown
                  bmat(i, jk) = bmat(i, jk) + REAL(SUM(CONJG(ediis(:, :, j, i))*ediis(:, :, j, jk)), dp)
               END DO
            END DO
         END DO
         CALL para_env%sum(bmat)
         bmat(nstore + 1, 1:nstore) = -1.0_dp
         bmat(1:nstore, nstore + 1) = -1.0_dp
         bmat(nstore + 1, nstore + 1) = 0.0_dp
         rhs = 0.0_dp
         rhs(nstore + 1, 1) = -1.0_dp
         IF (nstore > 1) THEN
            CALL dgesv(nstore + 1, 1, bmat, nstore + 1, ipiv, rhs, nstore + 1, info)
            IF (info /= 0) THEN
               rhs = 0.0_dp
               rhs(slot, 1) = 1.0_dp
            END IF
         ELSE
            rhs(1, 1) = 1.0_dp
         END IF

         ! diagonalize the extrapolated F(k) of the owned k points
         kp%c(:, :, :) = z_zero
         kp%eps(:, :) = 0.0_dp
         DO j = 1, nown
            ik = my_k(j)
            f(:, :) = z_zero
            DO i = 1, nstore
               f(:, :) = f + rhs(i, 1)*fdiis(:, :, j, i)
            END DO
            CALL diag_k(j, ik, f)
         END DO
         DEALLOCATE (bmat, rhs, ipiv)
         CALL para_env%sum(kp%c)
         CALL para_env%sum(kp%eps)
         DO ik = 1, nk
            gapk = kp%eps(nocc + 1, ik) - kp%eps(nocc, ik)
            IF (gapk <= 0.0_dp) CPWARN("lrLOSC2 SCF: no aufbau gap at some k point")
         END DO
      END DO
      IF (.NOT. converged) CPWARN("lrLOSC2 SCF: the density SCF did not converge")

      ! eigenpairs of the unextrapolated F at the final density
      kp%c(:, :, :) = z_zero
      kp%eps(:, :) = 0.0_dp
      eps_dfa(:, :) = 0.0_dp
      DO j = 1, nown
         ik = my_k(j)
         CALL fock_k(ik, f)
         CALL diag_k(j, ik, f)
         CALL zmm('N', 'N', hk(:, :, ik), kp%c(:, :, ik), a)
         DO i = 1, nmo
            eps_dfa(i, ik) = REAL(DOT_PRODUCT(kp%c(:, i, ik), a(:, i)), dp)
         END DO
      END DO
      CALL para_env%sum(kp%c)
      CALL para_env%sum(kp%eps)
      CALL para_env%sum(eps_dfa)
      DO ik = 1, nk
         CALL zmm('C', 'N', sclo(:, :, ik), kp%c(:, :, ik), lo%lo2co(:, :, ik))
      END DO
      IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| E_lrLOSC of the SCF density [Hartree]", &
         e_losc

      DEALLOCATE (hk, sclo, vk, xk, fdiis, ediis, a, b, f, pmat, u, w, my_k)
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief F(k) = H_DFA(k) + (S C_lo) V_k (S C_lo)^H
!> \param ikk ...
!> \param fk ...
! **************************************************************************************************
      SUBROUTINE fock_k(ikk, fk)
         INTEGER, INTENT(IN)                             :: ikk
         COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)  :: fk

         COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)  :: sv

         ALLOCATE (sv(nao, nlo))
         CALL zmm('N', 'N', sclo(:, :, ikk), vk(:, :, ikk), sv)
         fk(:, :) = hk(:, :, ikk)
         CALL zmm('N', 'C', sv, sclo(:, :, ikk), fk, beta=(1.0_dp, 0.0_dp))
         fk(:, :) = 0.5_dp*(fk + CONJG(TRANSPOSE(fk)))
         DEALLOCATE (sv)
      END SUBROUTINE fock_k

! **************************************************************************************************
!> \brief C(k) = X U, eps(k) = w for X F X = U w U^H
!> \param jj owned index
!> \param ikk ...
!> \param fk destroyed
! **************************************************************************************************
      SUBROUTINE diag_k(jj, ikk, fk)
         INTEGER, INTENT(IN)                             :: jj, ikk
         COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT) :: fk

         CALL zmm('N', 'N', xk(:, :, jj), fk, b)
         CALL zmm('N', 'N', b, xk(:, :, jj), u)
         CALL herm_eig(u, w)
         CALL zmm('N', 'N', xk(:, :, jj), u, kp%c(:, :, ikk))
         kp%eps(:, ikk) = w(1:nmo)
      END SUBROUTINE diag_k

   END SUBROUTINE lrlosc_density_scf

END MODULE lrlosc_scf
