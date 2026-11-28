!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Parent-state response of the lrLOSC2 SCF 1 force (stage 4): for the adjoints Cbar, epsbar
!>        of the lrLOSC2 energy with respect to the parent k-point MOs and energies, the k-point
!>        Z-vector of the parent Kohn-Sham equations and its force (see lrlosc_test/forces/DESIGN.md):
!>          A = C^H Cbar, dC = C U, U + U^H = -S1, U_ij = G_ij/(eps_j - eps_i), d eps_i = Re G_ii,
!>          G = C^H dF C - S1 eps, dF = F^(x) + K[dP], MO gauge Im (dC)_(imax, i) = 0,
!>          H z = Delta z + [C^H K[C (2z + 2z^H) C^H] C]_vo = b',
!>        and the gradient Re Tr[D_eff dF^(x)] + Re sum y_ij S1_ij evaluated with the Quickstep force
!>        routines (kinetic and core matrices with P_eff, v_Hxc[rho_par] with P_eff, the kernel
!>        potential of rho_eff with P_par and the core charges, W into matrix_w_kp).
!>        Closed shell, nmo = nao, GPW.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_parent_response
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
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_density_transform
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE lrlosc_kp_data,                  ONLY: lrlosc_rs_to_k
   USE lrlosc_linalg,                   ONLY: z_one,&
                                              z_zero,&
                                              zmm
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_gauge_ao_pivot,&
                                              lrlosc_kp_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_copy,&
                                              pw_scale,&
                                              pw_transfer,&
                                              pw_zero
   USE pw_poisson_methods,              ONLY: pw_poisson_solve
   USE pw_poisson_types,                ONLY: pw_poisson_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_core_matrices,                ONLY: core_matrices,&
                                              kinetic_energy_matrix
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_fxc,                          ONLY: qs_fxc_create
   USE qs_integrate_potential,          ONLY: integrate_v_core_rspace,&
                                              integrate_v_rspace
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho_atom_types,               ONLY: rho_atom_type
   USE qs_rho_methods,                  ONLY: qs_rho_rebuild,&
                                              qs_rho_update_rho
   USE qs_rho_types,                    ONLY: qs_rho_create,&
                                              qs_rho_get,&
                                              qs_rho_release,&
                                              qs_rho_type
   USE qs_vxc,                          ONLY: qs_vxc_create
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_parent_response'

   REAL(KIND=dp), PARAMETER :: deg_tol = 1.0E-6_dp

   ! **************************************************************************************************
   !> \brief Parent density, its potential, the response density and the k-point transforms
   ! **************************************************************************************************
   TYPE resp_env_type
      INTEGER                                            :: nimg = 0, kplocal = 0, nc = 0
      INTEGER, DIMENSION(2)                              :: kp_range = 0
      TYPE(kpoint_type), POINTER                         :: kpoints => NULL()
      TYPE(neighbor_list_set_p_type), DIMENSION(:), POINTER :: sab_nl => NULL()
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fmwork
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :, :)  :: pext
      TYPE(qs_rho_type), POINTER                         :: rho_par => NULL(), rho1 => NULL()
      TYPE(pw_r3d_rs_type)                               :: vhxc_par
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: himg => NULL()
      TYPE(section_vals_type), POINTER                   :: xc_section => NULL()
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: xkp
   END TYPE resp_env_type

   PUBLIC :: lrlosc_parent_forces, lrlosc_parent_rho_create, lrlosc_parent_rho_release

CONTAINS

! **************************************************************************************************
!> \brief Z-vector and force of the parent response, accumulated into the Quickstep forces and
!>        matrix_w_kp (call after lrlosc_relaxed_state, before the Quickstep force evaluation)
!> \param qs_env ...
!> \param kpar parent state in the localization coordinates (c = lo%loc_c, eps = lo%loc_eps, occ)
!> \param ctrl ...
!> \param cbar (nao, nmo, nk) adjoint w.r.t. kpar%c
!> \param ebar (nmo, nk) adjoint w.r.t. kpar%eps
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_parent_forces(qs_env, kpar, ctrl, cbar, ebar, unit_nr)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kpar
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: cbar
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: ebar
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_parent_forces'
      INTEGER, PARAMETER                                 :: max_cg = 200

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: t1, t2
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: amat, bvo, dk, gam, hz, kk, pz, rz, ymat, z
      INTEGER                                            :: handle, i, icg, ik, imax, j, nao, nk, nmo, &
                                                            nocc, nvir
      LOGICAL                                            :: same
      REAL(KIND=dp)                                      :: alpha, beta, de, gmax, p, pap, rr, rr0, &
                                                            rr_new
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: delta
      TYPE(resp_env_type)                                :: renv

      CALL timeset(routineN, handle)
      nk = kpar%nk
      nao = kpar%nao
      nmo = kpar%nmo
      nocc = kpar%nocc
      nvir = nmo - nocc
      IF (nmo /= nao) CALL cp_abort(__LOCATION__, &
         "lrLOSC2 parent response: all MOs are needed (ADDED_MOS -1, nmo = nao)")
      DO ik = 1, nk
         IF (ANY(ABS(kpar%occ(1:nocc, ik) - 2.0_dp) > 1.0E-10_dp) .OR. &
             ANY(ABS(kpar%occ(nocc + 1:nmo, ik)) > 1.0E-10_dp)) CALL cp_abort(__LOCATION__, &
                "lrLOSC2 parent response: closed-shell integer occupations required")
      END DO
      CALL renv_create(renv, qs_env, kpar)

      ! MO adjoint, gauge term, Gamma, b and the explicit S1 coefficients y
      ALLOCATE (amat(nmo, nmo, nk), gam(nmo, nmo, nk), ymat(nmo, nmo, nk), bvo(nvir, nocc, nk), &
                delta(nvir, nocc, nk), t1(nao, nmo), t2(nao, nmo))
      gmax = 0.0_dp
      ymat = z_zero
      gam = z_zero
      DO ik = 1, nk
         CALL zmm('C', 'N', kpar%c(:, :, ik), cbar(:, :, ik), amat(:, :, ik))
         ! Im (dC)_(imax_i, i) = 0: A_ji -= i (Im A_ii / p_i) conj(C(imax_i, j))
         DO i = 1, nmo
            IF (ctrl%mo_gauge == lrlosc_gauge_ao_pivot) THEN
               imax = MAXLOC(ABS(kpar%c(:, i, ik)), 1)
               p = REAL(kpar%c(imax, i, ik), dp)
               DO j = 1, nmo
                  IF (j == i) CYCLE
                  amat(j, i, ik) = amat(j, i, ik) - CMPLX(0.0_dp, AIMAG(amat(i, i, ik))/p, KIND=dp)* &
                                   CONJG(kpar%c(imax, j, ik))
               END DO
            ELSE
               gmax = MAX(gmax, ABS(AIMAG(amat(i, i, ik))))
            END IF
            amat(i, i, ik) = CMPLX(REAL(amat(i, i, ik), dp), 0.0_dp, KIND=dp)
         END DO
         DO j = 1, nmo
            DO i = 1, nmo
               same = (i <= nocc .AND. j <= nocc) .OR. (i > nocc .AND. j > nocc)
               IF (i == j) THEN
                  gam(i, i, ik) = ebar(i, ik)
                  ymat(i, i, ik) = ymat(i, i, ik) - 0.5_dp*REAL(amat(i, i, ik), dp)
               ELSE IF (same) THEN
                  de = kpar%eps(j, ik) - kpar%eps(i, ik)
                  IF (ABS(de) > deg_tol) THEN
                     gam(i, j, ik) = amat(i, j, ik)/de
                  ELSE
                     ymat(i, j, ik) = ymat(i, j, ik) - 0.5_dp*CONJG(amat(i, j, ik))
                  END IF
               ELSE IF (i <= nocc) THEN
                  ! (i occ, j vir): U_ij = -S1_ij - conj(U_ji)
                  ymat(i, j, ik) = ymat(i, j, ik) - CONJG(amat(i, j, ik))
               END IF
            END DO
            ymat(:, j, ik) = ymat(:, j, ik) - CONJG(gam(:, j, ik))*kpar%eps(j, ik)
         END DO
         DO i = 1, nocc
            DO j = 1, nvir
               bvo(j, i, ik) = amat(nocc + j, i, ik) - CONJG(amat(i, nocc + j, ik))
               delta(j, i, ik) = kpar%eps(nocc + j, ik) - kpar%eps(i, ik)
            END DO
         END DO
      END DO
      IF (ctrl%mo_gauge /= lrlosc_gauge_ao_pivot .AND. gmax > 1.0E-8_dp) &
         CALL cp_warn(__LOCATION__, "lrLOSC2 parent response: the energy depends on the MO phases; "// &
                      "use MO_GAUGE AO_PIVOT")

      ! b' = b + 4 [C^H K[D_Gamma] C]_vo
      ALLOCATE (dk(nao, nao, nk), kk(nao, nao, nk))
      CALL mo_to_ao(kpar, gam, .TRUE., dk)
      CALL renv_kernel(renv, qs_env, dk, kk)
      DO ik = 1, nk
         CALL zmm('N', 'N', kk(:, :, ik), kpar%c(:, 1:nocc, ik), t1(:, 1:nocc))
         CALL zmm('C', 'N', kpar%c(:, nocc + 1:nmo, ik), t1(:, 1:nocc), t2(1:nvir, 1:nocc))
         bvo(:, :, ik) = bvo(:, :, ik) + 4.0_dp*t2(1:nvir, 1:nocc)
      END DO

      ! Z-vector: H z = b' by preconditioned conjugate gradients
      ALLOCATE (z(nvir, nocc, nk), rz(nvir, nocc, nk), pz(nvir, nocc, nk), hz(nvir, nocc, nk))
      z(:, :, :) = bvo/delta
      CALL apply_h(z, hz)
      rz(:, :, :) = bvo - hz
      pz(:, :, :) = rz/delta
      rr = REAL(SUM(CONJG(rz)*pz), dp)
      rr0 = REAL(SUM(CONJG(bvo)*bvo/delta), dp)
      icg = 0
      DO icg = 1, max_cg
         IF (rr <= 1.0E-24_dp*MAX(rr0, TINY(1.0_dp))) EXIT
         CALL apply_h(pz, hz)
         pap = REAL(SUM(CONJG(pz)*hz), dp)
         alpha = rr/pap
         z(:, :, :) = z + alpha*pz
         rz(:, :, :) = rz - alpha*hz
         rr_new = REAL(SUM(CONJG(rz)*rz/delta), dp)
         beta = rr_new/rr
         rr = rr_new
         pz(:, :, :) = rz/delta + beta*pz
      END DO
      IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,I5,A,ES12.3)') "LRLOSC| parent Z-vector: CG iterations", icg, &
         "  residual", SQRT(rr/MAX(rr0, TINY(1.0_dp)))

      ! D_eff = D_Gamma - C herm(Z) C^H (Z: vo block z)
      DO ik = 1, nk
         gam(nocc + 1:nmo, 1:nocc, ik) = gam(nocc + 1:nmo, 1:nocc, ik) - 0.5_dp*z(:, :, ik)
         gam(1:nocc, nocc + 1:nmo, ik) = gam(1:nocc, nocc + 1:nmo, ik) - 0.5_dp*CONJG(TRANSPOSE(z(:, :, ik)))
         ! y_ai += conj(z_ai) eps_i
         DO i = 1, nocc
            ymat(nocc + 1:nmo, i, ik) = ymat(nocc + 1:nmo, i, ik) + CONJG(z(:, i, ik))*kpar%eps(i, ik)
         END DO
      END DO
      CALL mo_to_ao(kpar, gam, .TRUE., dk)
      ! the S1_oo part of dP: y_ij -= 2 [C^H K[D_eff] C]_ji (occupied)
      CALL renv_kernel(renv, qs_env, dk, kk)
      DO ik = 1, nk
         CALL zmm('N', 'N', kk(:, :, ik), kpar%c(:, 1:nocc, ik), t1(:, 1:nocc))
         CALL zmm('C', 'N', kpar%c(:, 1:nocc, ik), t1(:, 1:nocc), t2(1:nocc, 1:nocc))
         ymat(1:nocc, 1:nocc, ik) = ymat(1:nocc, 1:nocc, ik) - 2.0_dp*TRANSPOSE(t2(1:nocc, 1:nocc))
      END DO

      ! forces: Re Tr[D_eff dF^(x)] with P_eff = D_eff/w_k, and W = -herm(C y^T C^H)/w_k
      CALL renv_force(renv, qs_env, kpar, dk)
      DO ik = 1, nk
         ymat(:, :, ik) = TRANSPOSE(ymat(:, :, ik))
      END DO
      CALL mo_to_ao(kpar, ymat, .TRUE., kk)
      DO ik = 1, nk
         kk(:, :, ik) = -kk(:, :, ik)/kpar%wkp(ik)
      END DO
      CALL renv_add_w(renv, qs_env, kk)

      DEALLOCATE (amat, gam, ymat, bvo, delta, t1, t2, dk, kk, z, rz, pz, hz)
      CALL renv_release(renv, qs_env)
      CALL timestop(handle)

   CONTAINS
      SUBROUTINE apply_h(x, hx)
         COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)  :: x
         COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT) :: hx

         COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :) :: xm

         ALLOCATE (xm(nmo, nmo, nk))
         xm = z_zero
         DO ik = 1, nk
            xm(nocc + 1:nmo, 1:nocc, ik) = 2.0_dp*x(:, :, ik)
            xm(1:nocc, nocc + 1:nmo, ik) = 2.0_dp*CONJG(TRANSPOSE(x(:, :, ik)))
         END DO
         CALL mo_to_ao(kpar, xm, .FALSE., dk)
         CALL renv_kernel(renv, qs_env, dk, kk)
         DO ik = 1, nk
            CALL zmm('N', 'N', kk(:, :, ik), kpar%c(:, 1:nocc, ik), t1(:, 1:nocc))
            CALL zmm('C', 'N', kpar%c(:, nocc + 1:nmo, ik), t1(:, 1:nocc), t2(1:nvir, 1:nocc))
            hx(:, :, ik) = delta(:, :, ik)*x(:, :, ik) + t2(1:nvir, 1:nocc)
         END DO
         DEALLOCATE (xm)
      END SUBROUTINE apply_h
   END SUBROUTINE lrlosc_parent_forces

! **************************************************************************************************
!> \brief D_k = C X C^H per k (X Hermitian-projected on request)
!> \param kpar ...
!> \param x (nmo, nmo, nk)
!> \param herm ...
!> \param d (nao, nao, nk)
! **************************************************************************************************
   SUBROUTINE mo_to_ao(kpar, x, herm, d)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kpar
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: x
      LOGICAL, INTENT(IN)                                :: herm
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: d

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: t, xh
      INTEGER                                            :: ik

      ALLOCATE (t(kpar%nao, kpar%nmo), xh(kpar%nmo, kpar%nmo))
      DO ik = 1, kpar%nk
         xh(:, :) = x(:, :, ik)
         IF (herm) xh(:, :) = 0.5_dp*(xh + CONJG(TRANSPOSE(xh)))
         CALL zmm('N', 'N', kpar%c(:, :, ik), xh, t)
         CALL zmm('N', 'C', t, kpar%c(:, :, ik), d(:, :, ik))
         d(:, :, ik) = 0.5_dp*(d(:, :, ik) + CONJG(TRANSPOSE(d(:, :, ik))))
      END DO
      DEALLOCATE (t, xh)
   END SUBROUTINE mo_to_ao

! **************************************************************************************************
!> \brief Parent density rho_par from P_par(k) = C f C^H, its v_Hxc and the scratch structures
!> \param renv ...
!> \param qs_env ...
!> \param kpar ...
! **************************************************************************************************
   SUBROUTINE renv_create(renv, qs_env, kpar)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kpar

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: exc
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vxc_rho, vxc_tau
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(section_vals_type), POINTER                   :: input

      NULLIFY (rho_g, pw_env, pw_pool, vxc_rho, vxc_tau, ks_env, input)
      CALL get_qs_env(qs_env, pw_env=pw_env, ks_env=ks_env, input=input)
      renv%xc_section => section_vals_get_subs_vals(input, "DFT%XC")
      CALL renv_init_transform(renv, qs_env, kpar)

      ! parent and response densities
      CALL parent_rho(renv, qs_env, kpar, renv%rho_par)
      ALLOCATE (renv%rho1)
      CALL qs_rho_create(renv%rho1)
      CALL qs_rho_rebuild(renv%rho1, qs_env, rebuild_ao=.TRUE., rebuild_grids=.TRUE.)

      ! v_Hxc[rho_par] (Hartree with the core charges)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      CALL pw_pool%create_pw(renv%vhxc_par)
      CALL qs_rho_get(renv%rho_par, rho_g=rho_g)
      CALL hartree(qs_env, rho_g(1), .TRUE., renv%vhxc_par)
      CALL qs_vxc_create(ks_env=ks_env, rho_struct=renv%rho_par, xc_section=renv%xc_section, &
                         vxc_rho=vxc_rho, vxc_tau=vxc_tau, exc=exc)
      IF (ASSOCIATED(vxc_tau)) CALL cp_abort(__LOCATION__, &
         "lrLOSC2 parent response: meta-GGA parent functionals are not implemented")
      IF (ASSOCIATED(vxc_rho)) THEN
         CALL pw_axpy(vxc_rho(1), renv%vhxc_par)
         DO i = 1, SIZE(vxc_rho)
            CALL pw_pool%give_back_pw(vxc_rho(i))
         END DO
         DEALLOCATE (vxc_rho)
      END IF
   END SUBROUTINE renv_create

! **************************************************************************************************
!> \brief Real-space images from per-k Hermitian matrices (CP2K transform, k weights included)
!> \param renv ...
!> \param qs_env ...
!> \param dk (nao, nao, nk), replicated
!> \param images (1, nimg)
! **************************************************************************************************
   SUBROUTINE set_images(renv, qs_env, dk, images)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: dk
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: images

      INTEGER                                            :: ik, ikl, img
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp

      NULLIFY (matrix_s_kp)
      CALL get_qs_env(qs_env, matrix_s_kp=matrix_s_kp)
      DO ikl = 1, renv%kplocal
         ik = renv%kp_range(1) + ikl - 1
         CALL cp_fm_set_submatrix(renv%pext(ikl, 1, 1), REAL(dk(:, :, ik), dp))
         IF (renv%nc > 1) CALL cp_fm_set_submatrix(renv%pext(ikl, 2, 1), AIMAG(dk(:, :, ik)))
      END DO
      DO img = 1, SIZE(images, 2)
         CALL dbcsr_set(images(1, img)%matrix, 0.0_dp)
      END DO
      CALL kpoint_density_transform(renv%kpoints, images, .FALSE., matrix_s_kp(1, 1)%matrix, renv%sab_nl, &
                                    renv%fmwork, pmat_ext=renv%pext)
   END SUBROUTINE set_images

! **************************************************************************************************
!> \brief v_H of rho_g (optionally with the core charges) in real space, unscaled
!> \param qs_env ...
!> \param rho_g ...
!> \param with_core ...
!> \param vh_r ...
! **************************************************************************************************
   SUBROUTINE hartree(qs_env, rho_g, with_core, vh_r)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: rho_g
      LOGICAL, INTENT(IN)                                :: with_core
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: vh_r

      REAL(KIND=dp)                                      :: ehartree
      TYPE(pw_c1d_gs_type)                               :: rho_tot, vh_g
      TYPE(pw_c1d_gs_type), POINTER                      :: rho_core
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_poisson_type), POINTER                     :: poisson_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool

      NULLIFY (rho_core, pw_env, poisson_env, pw_pool)
      CALL get_qs_env(qs_env, pw_env=pw_env, rho_core=rho_core)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool, poisson_env=poisson_env)
      CALL pw_pool%create_pw(rho_tot)
      CALL pw_pool%create_pw(vh_g)
      CALL pw_copy(rho_g, rho_tot)
      IF (with_core) CALL pw_axpy(rho_core, rho_tot)
      CALL pw_poisson_solve(poisson_env, rho_tot, ehartree, vh_g)
      CALL pw_transfer(vh_g, vh_r)
      CALL pw_pool%give_back_pw(rho_tot)
      CALL pw_pool%give_back_pw(vh_g)
   END SUBROUTINE hartree

! **************************************************************************************************
!> \brief Kernel potential (v_H + f_xc[rho_par]) of renv%rho1 in v (unscaled)
!> \param renv ...
!> \param qs_env ...
!> \param v ...
! **************************************************************************************************
   SUBROUTINE kernel_potential(renv, qs_env, v)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: v

      INTEGER                                            :: i
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: fxc_rho, fxc_tau
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho0_atom_set, rho1_atom_set

      NULLIFY (rho_g, pw_env, pw_pool, fxc_rho, fxc_tau, rho0_atom_set, rho1_atom_set)
      CALL get_qs_env(qs_env, pw_env=pw_env)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      CALL qs_rho_get(renv%rho1, rho_g=rho_g)
      CALL hartree(qs_env, rho_g(1), .FALSE., v)
      CALL qs_fxc_create(qs_env, renv%rho_par, renv%rho1, rho0_atom_set, renv%xc_section, .FALSE., &
                         fxc_rho, fxc_tau, rho1_atom_set)
      IF (ASSOCIATED(fxc_rho)) THEN
         CALL pw_axpy(fxc_rho(1), v)
         DO i = 1, SIZE(fxc_rho)
            CALL pw_pool%give_back_pw(fxc_rho(i))
         END DO
         DEALLOCATE (fxc_rho)
      END IF
      IF (ASSOCIATED(fxc_tau)) THEN
         DO i = 1, SIZE(fxc_tau)
            CALL pw_pool%give_back_pw(fxc_tau(i))
         END DO
         DEALLOCATE (fxc_tau)
      END IF
   END SUBROUTINE kernel_potential

! **************************************************************************************************
!> \brief K_k = [K(dP)]_k for per-k density changes dP_k (Hartree + f_xc at rho_par)
!> \param renv ...
!> \param qs_env ...
!> \param dk (nao, nao, nk) Hermitian
!> \param kk (nao, nao, nk)
! **************************************************************************************************
   SUBROUTINE renv_kernel(renv, qs_env, dk, kk)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: dk
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: kk

      INTEGER                                            :: ik, img
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: hk1
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(pw_r3d_rs_type)                               :: v

      NULLIFY (hk1, rho_ao_kp, pw_env, pw_pool)
      CALL qs_rho_get(renv%rho1, rho_ao_kp=rho_ao_kp)
      CALL set_images(renv, qs_env, dk, rho_ao_kp)
      CALL qs_rho_update_rho(renv%rho1, qs_env)
      CALL get_qs_env(qs_env, pw_env=pw_env)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      CALL pw_pool%create_pw(v)
      CALL kernel_potential(renv, qs_env, v)
      CALL pw_scale(v, v%pw_grid%dvol)
      DO img = 1, renv%nimg
         CALL dbcsr_set(renv%himg(1, img)%matrix, 0.0_dp)
      END DO
      hk1 => renv%himg(1, :)
      CALL integrate_v_rspace(v_rspace=v, hmat_kp=hk1, qs_env=qs_env, calculate_forces=.FALSE.)
      CALL pw_pool%give_back_pw(v)
      CALL lrlosc_rs_to_k(qs_env, renv%himg, 1, renv%xkp, kk)
      DO ik = 1, SIZE(kk, 3)
         kk(:, :, ik) = 0.5_dp*(kk(:, :, ik) + CONJG(TRANSPOSE(kk(:, :, ik))))
      END DO
   END SUBROUTINE renv_kernel

! **************************************************************************************************
!> \brief Re Tr[D_eff dF^(x)] with P_eff = D_eff/w_k: kinetic and core matrices, v_Hxc[rho_par] with
!>        P_eff, (v_H + f_xc)[rho_eff] with P_par and v_H[rho_eff] on the core charges
!> \param renv ...
!> \param qs_env ...
!> \param kpar ...
!> \param deff (nao, nao, nk) Hermitian
! **************************************************************************************************
   SUBROUTINE renv_force(renv, qs_env, kpar, deff)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kpar
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: deff

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: pk
      INTEGER                                            :: ik, img
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: hk1, pp1, pe1
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: hscr, peff, ppar, scrt
      TYPE(neighbor_list_set_p_type), DIMENSION(:), POINTER :: sab_orb
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(pw_r3d_rs_type)                               :: v, vc

      NULLIFY (hk1, pp1, pe1, hscr, peff, ppar, scrt, sab_orb, rho_g, pw_env, pw_pool)
      CALL get_qs_env(qs_env, pw_env=pw_env, sab_orb=sab_orb)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      ALLOCATE (pk(kpar%nao, kpar%nao, kpar%nk))
      DO ik = 1, kpar%nk
         pk(:, :, ik) = deff(:, :, ik)/kpar%wkp(ik)
      END DO
      CALL qs_rho_get(renv%rho1, rho_ao_kp=peff)
      CALL set_images(renv, qs_env, pk, peff)
      CALL qs_rho_update_rho(renv%rho1, qs_env)
      CALL qs_rho_get(renv%rho_par, rho_ao_kp=ppar)
      DEALLOCATE (pk)

      ! kinetic and core (pseudopotential) matrices with P_eff
      CALL kinetic_energy_matrix(qs_env, matrixkp_t=scrt, matrix_p=peff, matrix_name="LRLOSC KINETIC", &
                                 calculate_forces=.TRUE., sab_orb=sab_orb, basis_type="ORB")
      CALL dbcsr_deallocate_matrix_set(scrt)
      DO img = 1, renv%nimg
         CALL dbcsr_set(renv%himg(1, img)%matrix, 0.0_dp)
      END DO
      hscr => renv%himg
      CALL core_matrices(qs_env, hscr, peff, .TRUE., 1)

      ! v_Hxc[rho_par] with P_eff
      CALL pw_pool%create_pw(v)
      CALL pw_copy(renv%vhxc_par, v)
      CALL pw_scale(v, v%pw_grid%dvol)
      DO img = 1, renv%nimg
         CALL dbcsr_set(renv%himg(1, img)%matrix, 0.0_dp)
      END DO
      hk1 => renv%himg(1, :)
      pe1 => peff(1, :)
      CALL integrate_v_rspace(v_rspace=v, hmat_kp=hk1, pmat_kp=pe1, qs_env=qs_env, calculate_forces=.TRUE.)

      ! kernel potential of rho_eff with P_par, and its Hartree part on the core charges
      CALL pw_pool%create_pw(vc)
      CALL qs_rho_get(renv%rho1, rho_g=rho_g)
      CALL hartree(qs_env, rho_g(1), .FALSE., vc)
      CALL pw_scale(vc, vc%pw_grid%dvol)
      CALL integrate_v_core_rspace(vc, qs_env)
      CALL pw_pool%give_back_pw(vc)
      CALL pw_zero(v)
      CALL kernel_potential(renv, qs_env, v)
      CALL pw_scale(v, v%pw_grid%dvol)
      DO img = 1, renv%nimg
         CALL dbcsr_set(renv%himg(1, img)%matrix, 0.0_dp)
      END DO
      pp1 => ppar(1, :)
      CALL integrate_v_rspace(v_rspace=v, hmat_kp=hk1, pmat_kp=pp1, qs_env=qs_env, calculate_forces=.TRUE.)
      CALL pw_pool%give_back_pw(v)
   END SUBROUTINE renv_force

! **************************************************************************************************
!> \brief matrix_w_kp += images of the per-k energy-weighted matrices wk
!> \param renv ...
!> \param qs_env ...
!> \param wk (nao, nao, nk) Hermitian
! **************************************************************************************************
   SUBROUTINE renv_add_w(renv, qs_env, wk)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: wk

      INTEGER                                            :: img
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_w_kp, wimg

      NULLIFY (matrix_w_kp, wimg)
      CALL get_qs_env(qs_env, matrix_w_kp=matrix_w_kp)
      IF (.NOT. ASSOCIATED(matrix_w_kp)) CALL cp_abort(__LOCATION__, &
         "lrLOSC2 parent response: matrix_w_kp is not allocated")
      CALL dbcsr_allocate_matrix_set(wimg, 1, SIZE(matrix_w_kp, 2))
      DO img = 1, SIZE(matrix_w_kp, 2)
         ALLOCATE (wimg(1, img)%matrix)
         CALL dbcsr_create(wimg(1, img)%matrix, template=matrix_w_kp(1, img)%matrix)
         CALL dbcsr_copy(wimg(1, img)%matrix, matrix_w_kp(1, img)%matrix)
      END DO
      CALL set_images(renv, qs_env, wk, wimg)
      DO img = 1, SIZE(matrix_w_kp, 2)
         CALL dbcsr_add(matrix_w_kp(1, img)%matrix, wimg(1, img)%matrix, 1.0_dp, 1.0_dp)
      END DO
      CALL dbcsr_deallocate_matrix_set(wimg)
   END SUBROUTINE renv_add_w

! **************************************************************************************************
!> \brief ...
!> \param renv ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE renv_release(renv, qs_env)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env

      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool

      CALL renv_release_transform(renv)
      NULLIFY (pw_env, pw_pool)
      CALL get_qs_env(qs_env, pw_env=pw_env)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      CALL pw_pool%give_back_pw(renv%vhxc_par)
      CALL qs_rho_release(renv%rho_par)
      CALL qs_rho_release(renv%rho1)
      DEALLOCATE (renv%rho_par, renv%rho1)
   END SUBROUTINE renv_release

! **************************************************************************************************
!> \brief k-point transform setup: k range, fm work and the external k matrices; scratch images
!> \param renv ...
!> \param qs_env ...
!> \param kpar ...
! **************************************************************************************************
   SUBROUTINE renv_init_transform(renv, qs_env, kpar)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kpar

      INTEGER                                            :: i, ic, ikl, img
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_kp
      TYPE(kpoint_env_type), POINTER                     :: kpe
      TYPE(mp_para_env_type), POINTER                    :: para_env

      NULLIFY (blacs_env, fm_struct, matrix_ks_kp, kpe, para_env)
      CALL get_qs_env(qs_env, kpoints=renv%kpoints, matrix_ks_kp=matrix_ks_kp, blacs_env=blacs_env, &
                      para_env=para_env)
      CALL get_kpoint_info(renv%kpoints, kp_range=renv%kp_range, sab_nl=renv%sab_nl)
      renv%kplocal = renv%kp_range(2) - renv%kp_range(1) + 1
      renv%nimg = SIZE(matrix_ks_kp, 2)
      ALLOCATE (renv%xkp(3, kpar%nk))
      renv%xkp(:, :) = kpar%xkp
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=kpar%nao, ncol_global=kpar%nao, &
                               para_env=para_env)
      ALLOCATE (renv%fmwork(4))
      DO i = 1, 4
         CALL cp_fm_create(renv%fmwork(i), fm_struct)
      END DO
      CALL cp_fm_struct_release(fm_struct)
      kpe => renv%kpoints%kp_env(1)%kpoint_env
      renv%nc = SIZE(kpe%pmat, 1)
      ALLOCATE (renv%pext(renv%kplocal, renv%nc, 1))
      DO ikl = 1, renv%kplocal
         kpe => renv%kpoints%kp_env(ikl)%kpoint_env
         DO ic = 1, renv%nc
            CALL cp_fm_create(renv%pext(ikl, ic, 1), kpe%pmat(ic, 1)%matrix_struct)
         END DO
      END DO
      CALL dbcsr_allocate_matrix_set(renv%himg, 1, renv%nimg)
      DO img = 1, renv%nimg
         ALLOCATE (renv%himg(1, img)%matrix)
         CALL dbcsr_create(renv%himg(1, img)%matrix, template=matrix_ks_kp(1, img)%matrix)
         CALL dbcsr_copy(renv%himg(1, img)%matrix, matrix_ks_kp(1, img)%matrix)
         CALL dbcsr_set(renv%himg(1, img)%matrix, 0.0_dp)
      END DO
   END SUBROUTINE renv_init_transform

! **************************************************************************************************
!> \brief ...
!> \param renv ...
! **************************************************************************************************
   SUBROUTINE renv_release_transform(renv)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv

      INTEGER                                            :: ic, ikl

      CALL cp_fm_release(renv%fmwork)
      DO ikl = 1, SIZE(renv%pext, 1)
         DO ic = 1, SIZE(renv%pext, 2)
            CALL cp_fm_release(renv%pext(ikl, ic, 1))
         END DO
      END DO
      DEALLOCATE (renv%pext, renv%xkp)
      CALL dbcsr_deallocate_matrix_set(renv%himg)
   END SUBROUTINE renv_release_transform

! **************************************************************************************************
!> \brief Collocated density of P(k) = C f C^H (a new qs_rho)
!> \param renv ...
!> \param qs_env ...
!> \param kpar ...
!> \param rho ...
! **************************************************************************************************
   SUBROUTINE parent_rho(renv, qs_env, kpar, rho)
      TYPE(resp_env_type), INTENT(INOUT)                 :: renv
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kpar
      TYPE(qs_rho_type), POINTER                         :: rho

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: cw
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: pk
      INTEGER                                            :: i, ik
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp

      NULLIFY (rho_ao_kp)
      ALLOCATE (rho)
      CALL qs_rho_create(rho)
      CALL qs_rho_rebuild(rho, qs_env, rebuild_ao=.TRUE., rebuild_grids=.TRUE.)
      ALLOCATE (pk(kpar%nao, kpar%nao, kpar%nk), cw(kpar%nao, kpar%nmo))
      DO ik = 1, kpar%nk
         DO i = 1, kpar%nmo
            cw(:, i) = kpar%c(:, i, ik)*kpar%occ(i, ik)
         END DO
         CALL zmm('N', 'C', cw, kpar%c(:, :, ik), pk(:, :, ik))
      END DO
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      CALL set_images(renv, qs_env, pk, rho_ao_kp)
      CALL qs_rho_update_rho(rho, qs_env)
      DEALLOCATE (pk, cw)
   END SUBROUTINE parent_rho

! **************************************************************************************************
!> \brief Parent density of the k-point MOs kpar%c (occupations kpar%occ), for the XC kernel of the
!>        curvature gradient in force runs (Quickstep then holds the SCF 1 density)
!> \param qs_env ...
!> \param kpar ...
!> \param rho ...
! **************************************************************************************************
   SUBROUTINE lrlosc_parent_rho_create(qs_env, kpar, rho)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kpar
      TYPE(qs_rho_type), POINTER                         :: rho

      TYPE(resp_env_type)                                :: renv

      CALL renv_init_transform(renv, qs_env, kpar)
      CALL parent_rho(renv, qs_env, kpar, rho)
      CALL renv_release_transform(renv)
   END SUBROUTINE lrlosc_parent_rho_create

! **************************************************************************************************
!> \brief ...
!> \param rho ...
! **************************************************************************************************
   SUBROUTINE lrlosc_parent_rho_release(rho)
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL qs_rho_release(rho)
      DEALLOCATE (rho)
   END SUBROUTINE lrlosc_parent_rho_release

END MODULE lrlosc_parent_response
