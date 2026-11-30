!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Driver of the periodic post-SCF lrLOSC2 correction (PROPERTIES%LRLOSC).
!>        Pipeline: replicated k-point data -> localized orbitals (or LO_FILE_READ) ->
!>        curvature kappa_R (or KAPPA_FILE_READ) -> energy and first-order band corrections.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_methods

   USE cp_control_types,                ONLY: dft_control_type
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE input_constants,                 ONLY: do_method_gpw
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              dp
   USE lrlosc_curvature,                ONLY: lrlosc_assemble_kappa,&
                                              lrlosc_band_correction,&
                                              lrlosc_correction,&
                                              lrlosc_lo_charges,&
                                              lrlosc_lo_potential,&
                                              lrlosc_rpa_coulomb
   USE lrlosc_integrals,                ONLY: lrlosc_basis_init,&
                                              lrlosc_basis_release,&
                                              lrlosc_basis_type,&
                                              lrlosc_coulomb_q,&
                                              lrlosc_lattice_2c,&
                                              lrlosc_metric_operator,&
                                              lrlosc_op_dx,&
                                              lrlosc_op_overlap,&
                                              lrlosc_store_build
   USE lrlosc_forces,                   ONLY: lrlosc_post_scf_forces,&
                                              lrlosc_relaxed_state
   USE lrlosc_kappa_grad,               ONLY: lrlosc_debug_kappa_gradient,&
                                              lrlosc_debug_parent_direction,&
                                              lrlosc_response_forces,&
                                              lrlosc_scf2_multiplier
   USE lrlosc_loc_grad,                 ONLY: lrlosc_debug_loc_gradient
   USE lrlosc_parent_response,          ONLY: lrlosc_parent_forces
   USE lrlosc_kp_data,                  ONLY: lrlosc_collect_kp_data,&
                                              lrlosc_mesh_index
   USE lrlosc_linalg,                   ONLY: expm_antiherm,&
                                              herm_eig,&
                                              herm_power,&
                                              z_zero,&
                                              zmm
   USE lrlosc_localization,             ONLY: lrlosc_iao_coefficients,&
                                              lrlosc_localize
   USE lrlosc_types,                    ONLY: &
        lrlosc_control_type, lrlosc_guess_identity, lrlosc_head_gb, lrlosc_kappa_release, &
        lrlosc_kappa_type, lrlosc_kp_release, lrlosc_kp_type, lrlosc_lo_release, lrlosc_lo_type, &
        lrlosc_metric_overlap, lrlosc_xc_grid_atomic, lrlosc_xc_grid_auto, lrlosc_xc_grid_pw, &
        lrlosc_gauge_ao_pivot, &
        lrlosc_diel_input, lrlosc_diel_parent_rpa
   USE lrlosc_scf,                      ONLY: lrlosc_commit_orbitals,&
                                              lrlosc_density_scf
   USE lrlosc_xc,                       ONLY: lrlosc_xc_curvature
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE lrlosc_store,                    ONLY: lrlosc_store_add_gauge,&
                                              lrlosc_tr_check,&
                                              lrlosc_store_init,&
                                              lrlosc_store_release,&
                                              lrlosc_store_reset_gauge,&
                                              lrlosc_store_type,&
                                              lrlosc_tr_gauge
   USE message_passing,                 ONLY: mp_para_env_type
   USE physcon,                         ONLY: evolt
   USE external_potential_types,        ONLY: gth_potential_type,&
                                              sgp_potential_type
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_methods'

   PUBLIC :: lrlosc_post_scf

   ! WARM_START: active LOs (nao, nact, nk, AO coefficients, localization order) of the previous call
   COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), SAVE :: warm_lo

CONTAINS

! **************************************************************************************************
!> \brief Periodic post-SCF lrLOSC2
!> \param qs_env ...
!> \param section PROPERTIES%LRLOSC
! **************************************************************************************************
   SUBROUTINE lrlosc_post_scf(qs_env, section, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: section
      LOGICAL, INTENT(IN)                                :: calc_forces

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_post_scf'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: iao, m_q, smin, som, sorb, v_q
      INTEGER                                            :: handle, i, iat, ik, iunit, n, nocc, unit_nr
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iao_atom
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: hk_frozen, umo, vk
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: cdir, xdir, xexp
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: cpar_resp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: epar_resp, mu_ev
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: lo2co_par
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ddir
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :) :: pk
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: hfull, tmpv
      LOGICAL                                            :: have_store, macro_ok, mo_stale, need_resp, &
                                                            used_guess
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: guess_lo
      TYPE(lrlosc_store_type)                            :: store
      TYPE(lrlosc_kp_type)                               :: kpp
      REAL(KIND=dp)                                      :: deig, e_frozen, e_tmp, gap_full
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eps_macro
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: wfull
      INTEGER                                            :: ikind
      TYPE(gth_potential_type), POINTER                  :: gth_pot
      TYPE(sgp_potential_type), POINTER                  :: sgp_pot
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      INTEGER                                            :: imacro
      LOGICAL                                            :: converged, inner_ok
      REAL(KIND=dp)                                      :: cbm, de, e_final, e_parent, e_prev, energy, &
                                                            gap_new, gap_old, op_range, serr, vbm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: deps, eps_dfa, eps_deg, eps_par, eps_resp
      TYPE(qs_energy_type), POINTER                      :: qs_energy
      TYPE(coulomb_operator_type)                        :: op
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(lrlosc_basis_type)                            :: minb, orb, ri
      TYPE(lrlosc_control_type)                          :: ctrl
      TYPE(lrlosc_kappa_type)                            :: kappa
      TYPE(lrlosc_kp_type)                               :: kp
      TYPE(lrlosc_lo_type)                               :: lo
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)
      have_store = .FALSE.
      need_resp = .FALSE.
      logger => cp_get_default_logger()
      unit_nr = cp_logger_get_default_io_unit(logger)
      CALL get_qs_env(qs_env, para_env=para_env)

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(/,T2,A)') REPEAT("=", 79)
         WRITE (unit_nr, '(T2,A)') "LRLOSC| Periodic post-SCF lrLOSC2 correction (rpaAllUnscreenedXC)"
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)
      END IF
      CALL read_control(section, ctrl)
      CALL get_qs_env(qs_env, dft_control=dft_control)
      IF (ctrl%xc_grid == lrlosc_xc_grid_auto) THEN
         IF (dft_control%qs_control%method_id == do_method_gpw) THEN
            ctrl%xc_grid = lrlosc_xc_grid_pw
         ELSE
            ctrl%xc_grid = lrlosc_xc_grid_atomic
         END IF
      END IF
      IF (ctrl%xc_grid == lrlosc_xc_grid_pw .AND. dft_control%qs_control%method_id /= do_method_gpw) &
         CALL cp_abort(__LOCATION__, "lrLOSC2: XC_GRID PW requires METHOD GPW; use XC_GRID ATOMIC")

      ! 1. parent data and basis checks
      CALL lrlosc_collect_kp_data(qs_env, kp, unit_nr)
      IF (ctrl%debug_mo_phase) THEN
         DO ik = 1, kp%nk
            DO n = 1, kp%nmo
               kp%c(:, n, ik) = kp%c(:, n, ik)*EXP(CMPLX(0.0_dp, 1.3_dp*n + 2.1_dp*ik, KIND=dp))
            END DO
         END DO
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A)') "LRLOSC| debug: parent MO phases changed"
      END IF
      IF (ctrl%mo_gauge == lrlosc_gauge_ao_pivot) THEN
         ! largest AO coefficient of every MO real positive
         DO ik = 1, kp%nk
            DO n = 1, kp%nmo
               i = MAXLOC(ABS(kp%c(:, n, ik)), 1)
               kp%c(:, n, ik) = kp%c(:, n, ik)*CONJG(kp%c(i, n, ik))/ABS(kp%c(i, n, ik))
            END DO
         END DO
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A)') "LRLOSC| parent MO gauge: largest AO coefficient real"
      END IF
      IF (calc_forces) THEN
         IF (ctrl%scf_mode == 3) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: SCF 3 has the total energy of SCF 0 (one ev step only changes the band energies); "// &
            "use SCF 0 for its forces")
         IF (ctrl%scf_mode == 4) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: nuclear forces are implemented for SCF 0, 1, 2 and 5 (not SCF 4)")
         IF (ctrl%scf_mode == 2 .OR. ctrl%scf_mode == 5) THEN
            ! the band corrections of degenerate groups are eigenvalues of V (their rotation is not differentiated)
            DO ik = 1, kp%nk
               DO n = 1, kp%nmo - 1
                  IF (ABS(kp%eps(n + 1, ik) - kp%eps(n, ik)) <= 1.0E-6_dp) CALL cp_abort(__LOCATION__, &
                     "lrLOSC2: SCF 2/5 forces with degenerate parent bands are not implemented")
               END DO
            END DO
            IF (ctrl%frozen_relocalize) CALL cp_abort(__LOCATION__, &
               "lrLOSC2: SCF 2/5 forces are not implemented with FROZEN_STATE_RELOCALIZE")
         END IF
         NULLIFY (virial)
         CALL get_qs_env(qs_env, virial=virial)
         IF (virial%pv_availability) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: the stress tensor of the lrLOSC2 correction is not implemented")
         need_resp = .NOT. ctrl%force_neglect_response .AND. LEN_TRIM(ctrl%lo_file_read) == 0 .AND. &
                     LEN_TRIM(ctrl%kappa_file_read) == 0
         IF (need_resp .AND. .NOT. ctrl%frozen_relocalize) THEN
            IF (ctrl%mo_gauge /= lrlosc_gauge_ao_pivot .AND. ctrl%complement_phase /= lrlosc_gauge_ao_pivot) &
               CALL cp_abort(__LOCATION__, "lrLOSC2 forces of self-localized LOs need an MO-gauge invariant "// &
                             "energy at k points: MO_GAUGE AO_PIVOT (or COMPLEMENT_PHASE AO_PIVOT)")
            IF (kp%nmo /= kp%nao) CALL cp_abort(__LOCATION__, &
               "lrLOSC2 forces of self-localized LOs need all MOs (ADDED_MOS -1, nmo = nao)")
         END IF
         IF ((ctrl%scf_mode == 0 .OR. ctrl%scf_mode == 2 .OR. ctrl%scf_mode == 5) .AND. .NOT. need_resp) &
            CALL cp_abort(__LOCATION__, "lrLOSC2 SCF 0/2/5 forces need self-localized LOs and the "// &
                          "computed curvature (the parent response)")
         IF (.NOT. ctrl%force_neglect_response .AND. .NOT. need_resp .AND. &
             (LEN_TRIM(ctrl%lo_file_read) == 0 .OR. LEN_TRIM(ctrl%kappa_file_read) == 0)) &
            CALL cp_abort(__LOCATION__, "lrLOSC2 forces: use LO_FILE_READ together with KAPPA_FILE_READ")
         IF (LEN_TRIM(ctrl%lo_file_read) > 0 .AND. kp%nmo /= kp%nao) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: forces with LO_FILE_READ need all MOs (ADDED_MOS -1, nmo = nao)")
         IF (ctrl%inner_eps_grad > 1.0E-6_dp) &
            CPWARN("lrLOSC2 forces: INNER_EPS_GRAD > 1E-6 limits the force accuracy")
         IF (unit_nr > 0) THEN
            IF (ctrl%force_neglect_response .AND. (LEN_TRIM(ctrl%lo_file_read) == 0 .OR. &
                                                   LEN_TRIM(ctrl%kappa_file_read) == 0)) THEN
               WRITE (unit_nr, '(T3,A)') "LRLOSC| forces: LO and curvature responses NEGLECTED (diagnostic)"
            ELSE IF (need_resp .AND. ctrl%frozen_relocalize) THEN
               WRITE (unit_nr, '(T3,A)') "LRLOSC| forces: curvature and LO responses at frozen parent MOs"
            ELSE IF (need_resp) THEN
               WRITE (unit_nr, '(T3,A)') "LRLOSC| forces: curvature, LO and parent-state responses"
            ELSE
               WRITE (unit_nr, '(T3,A)') "LRLOSC| forces: frozen LO file and curvature file (exact)"
            END IF
         END IF
      END IF
      CALL lrlosc_basis_init(qs_env, "ORB", orb)
      ALLOCATE (sorb(kp%nao, kp%nao, kp%nk))
      CALL lrlosc_metric_operator(.TRUE., 0.0_dp, 1.0_dp, op, op_range)
      CALL lrlosc_lattice_2c(qs_env, kp, orb, orb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, sorb)
      serr = MAXVAL(ABS(sorb - kp%s))
      IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T56,ES25.6)') "LRLOSC| max |S(k) lattice - S(k) CP2K|", serr
      IF (serr > 1.0E-6_dp) CALL cp_abort(__LOCATION__, &
         "lrLOSC2: internal Bloch/overlap conventions disagree with CP2K")
      DEALLOCATE (sorb)
      IF (ctrl%dielectric_mode == lrlosc_diel_parent_rpa) THEN
         ! the optical head needs the local velocity -i nabla: all-electron references only
         CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set)
         DO ikind = 1, SIZE(qs_kind_set)
            NULLIFY (gth_pot, sgp_pot)
            CALL get_qs_kind(qs_kind_set(ikind), gth_potential=gth_pot, sgp_potential=sgp_pot)
            IF (ASSOCIATED(gth_pot) .OR. ASSOCIATED(sgp_pot)) CALL cp_abort(__LOCATION__, &
               "lrLOSC2: DIELECTRIC_MODE PARENT_RPA needs an all-electron (GAPW) reference; "// &
               "pseudopotentials need the nonlocal [r, V_nl] velocity term")
         END DO
         ALLOCATE (pk(kp%nao, kp%nao, 3, kp%nk), sorb(kp%nao, kp%nao, kp%nk))
         DO i = 1, 3
            CALL lrlosc_lattice_2c(qs_env, kp, orb, orb, lrlosc_op_dx + i - 1, op, 0.0_dp, kp%xkp, sorb)
            pk(:, :, i, :) = CMPLX(0.0_dp, -1.0_dp, KIND=dp)*sorb
         END DO
         serr = 0.0_dp
         DO ik = 1, kp%nk
            DO i = 1, 3
               serr = MAX(serr, MAXVAL(ABS(pk(:, :, i, ik) - CONJG(TRANSPOSE(pk(:, :, i, ik))))))
            END DO
         END DO
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T56,ES25.6)') "LRLOSC| max |p(k) - p(k)^H|", serr
         DEALLOCATE (sorb)
      END IF

      ! 2. localized orbitals
      IF (LEN_TRIM(ctrl%frozen_state_read) > 0) THEN
         CALL read_frozen_state(ctrl%frozen_state_read, kp, lo, para_env)
         IF (ctrl%debug_parent_direction .AND. ctrl%debug_parent_t /= 0.0_dp) THEN
            ALLOCATE (xdir(kp%nmo, kp%nmo), xexp(kp%nmo, kp%nmo), ddir(kp%nmo), cdir(kp%nao, kp%nmo))
            DO ik = 1, kp%nk
               CALL lrlosc_debug_parent_direction(kp, ik, xdir, ddir)
               CALL expm_antiherm(ctrl%debug_parent_t*xdir, xexp)
               CALL zmm('N', 'N', kp%c(:, :, ik), xexp, cdir)
               kp%c(:, :, ik) = cdir
               kp%eps(:, ik) = kp%eps(:, ik) + ctrl%debug_parent_t*ddir
            END DO
            DEALLOCATE (xdir, xexp, ddir, cdir)
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T56,ES25.6)') "LRLOSC| debug: parent state moved by t", &
               ctrl%debug_parent_t
         END IF
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,A)') "LRLOSC| frozen MO/LO coefficients read from ", &
            TRIM(ctrl%frozen_state_read)
         ! the plane-wave XC kernel reads the Quickstep density: rebuild P(R) and rho from the frozen MOs
         IF (ctrl%include_xc .AND. ctrl%xc_grid == lrlosc_xc_grid_pw) THEN
            ALLOCATE (hk_frozen(kp%nao, kp%nao, kp%nk))
            CALL lrlosc_commit_orbitals(qs_env, kp, hk_frozen, e_frozen)
            DEALLOCATE (hk_frozen)
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T56,F25.12)') &
               "LRLOSC| density rebuilt from the frozen MOs, E_DFA", e_frozen
         END IF
      ELSE IF (LEN_TRIM(ctrl%lo_file_read) > 0) THEN
         CALL read_lo_file(ctrl%lo_file_read, kp, lo, para_env)
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,A)') "LRLOSC| localized orbitals read from ", &
            TRIM(ctrl%lo_file_read)
      END IF
      IF ((LEN_TRIM(ctrl%frozen_state_read) == 0 .AND. LEN_TRIM(ctrl%lo_file_read) == 0) .OR. &
          ctrl%frozen_relocalize) THEN
         CALL lrlosc_basis_init(qs_env, "MIN", minb)
         ALLOCATE (smin(minb%nbf, minb%nbf, kp%nk), som(kp%nao, minb%nbf, kp%nk), &
                   iao(kp%nao, minb%nbf, kp%nk), iao_atom(minb%nbf))
         CALL lrlosc_lattice_2c(qs_env, kp, minb, minb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, smin)
         CALL lrlosc_lattice_2c(qs_env, kp, orb, minb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, som)
         DO iat = 1, kp%natom
            iao_atom(minb%first(iat):minb%first(iat) + minb%nsgf(iat) - 1) = iat
         END DO
         CALL lrlosc_iao_coefficients(kp, smin, som, iao)
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T60,I7)') "LRLOSC| number of IAOs", minb%nbf
         ! warm start: a guess file, else the LOs of the previous call of this run
         used_guess = .FALSE.
         IF (LEN_TRIM(ctrl%lo_guess_read) > 0) THEN
            CALL read_guess_file(ctrl%lo_guess_read, kp, minb%nbf, guess_lo, para_env)
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,A)') "LRLOSC| warm start from ", TRIM(ctrl%lo_guess_read)
         ELSE IF (ctrl%warm_start .AND. ALLOCATED(warm_lo)) THEN
            ALLOCATE (guess_lo, SOURCE=warm_lo)
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A)') "LRLOSC| warm start from the LOs of the previous step"
         END IF
         CALL lrlosc_localize(kp, ctrl, iao, iao_atom, lo, unit_nr, guess=guess_lo, used_guess=used_guess)
         IF (ALLOCATED(guess_lo)) DEALLOCATE (guess_lo)
         ! active LOs in localization order for the next warm start
         IF (ctrl%warm_start .OR. LEN_TRIM(ctrl%lo_guess_write) > 0) THEN
            ALLOCATE (guess_lo(kp%nao, lo%n_active, kp%nk))
            DO ik = 1, kp%nk
               CALL zmm('N', 'N', lo%loc_c(:, :, ik), lo%loc_full(:, 1:lo%n_active, ik), guess_lo(:, :, ik))
            END DO
            IF (LEN_TRIM(ctrl%lo_guess_write) > 0) CALL write_guess_file(ctrl%lo_guess_write, kp, guess_lo, para_env)
            IF (ctrl%warm_start) THEN
               IF (ALLOCATED(warm_lo)) DEALLOCATE (warm_lo)
               CALL MOVE_ALLOC(guess_lo, warm_lo)
            ELSE
               DEALLOCATE (guess_lo)
            END IF
         END IF
         IF (ctrl%frozen_relocalize) THEN
            ! frozen MOs are not S-orthonormal away from their own geometry: use lo2co = C_lo^H S C
            ! (the form the gradients differentiate) instead of full^H
            ALLOCATE (tmpv(kp%nao, kp%nmo))
            DO ik = 1, kp%nk
               CALL zmm('N', 'N', kp%s(:, :, ik), kp%c(:, :, ik), tmpv)
               CALL zmm('C', 'N', lo%c_lo(:, :, ik), tmpv, lo%lo2co(:, :, ik))
            END DO
            DEALLOCATE (tmpv)
         END IF
         DEALLOCATE (smin, som, iao, iao_atom)
         CALL lrlosc_basis_release(minb)
         IF (ctrl%debug_loc_gradient) CALL lrlosc_debug_loc_gradient(qs_env, kp, ctrl, lo, orb, unit_nr)
      END IF
      IF (LEN_TRIM(ctrl%lo_file_write) > 0) CALL write_lo_file(ctrl%lo_file_write, kp, lo, para_env)

      ! 3. curvature (the integrals are kept while the curvature is updated self-consistently)
      ALLOCATE (kappa%charges(lo%nlo))
      CALL lrlosc_lo_charges(kp, lo%c_lo, kappa%charges)
      CALL get_qs_env(qs_env, energy=qs_energy)
      e_parent = qs_energy%total
      ALLOCATE (eps_par(kp%nmo, kp%nk), eps_dfa(kp%nmo, kp%nk), eps_resp(kp%nmo, kp%nk), &
                deps(kp%nmo, kp%nk), vk(lo%nlo, lo%nlo, kp%nk), umo(kp%nmo, kp%nmo, kp%nk))
      eps_par(:, :) = kp%eps
      IF (LEN_TRIM(ctrl%kappa_file_read) > 0) THEN
         IF (ctrl%scf_mode >= 2) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: KAPPA_FILE_READ cannot be combined with SCF 2-5 (the curvature is recomputed)")
         ALLOCATE (kappa%kappa_r(lo%nlo, lo%nlo, kp%nk))
         CALL read_kappa_file(ctrl%kappa_file_read, kp, kappa%kappa_r, para_env)
      ELSE
         CALL lrlosc_basis_init(qs_env, "RI_AUX", ri)
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T60,I7)') "LRLOSC| RI basis functions", ri%nbf
         ALLOCATE (m_q(ri%nbf, ri%nbf, kp%nk), v_q(ri%nbf, ri%nbf, kp%nk))
         CALL lrlosc_coulomb_q(qs_env, kp, ri, ctrl%ri_metric == lrlosc_metric_overlap, ctrl%ri_omega, &
                               ctrl%eps_integral, m_q, v_q)
         ! compressed pair projections (occ -> vir and LO pair densities) of every k pair, distributed
         CALL lrlosc_metric_operator(ctrl%ri_metric == lrlosc_metric_overlap, ctrl%ri_omega, &
                                     ctrl%eps_integral, op, op_range)
         CALL prepare_store()
         ALLOCATE (kappa%bare_q(lo%nlo, lo%nlo, kp%nk), kappa%coulomb_q(lo%nlo, lo%nlo, kp%nk), &
                   kappa%xc_q(lo%nlo, lo%nlo, kp%nk))
         kappa%xc_q = z_zero
         IF (ctrl%scf_mode < 2) THEN
            CALL curvature(.TRUE.)
            IF (ctrl%debug_kappa_gradient) &
               CALL lrlosc_debug_kappa_gradient(qs_env, kp, ctrl, lo, kappa, store, ri, orb, op, op_range, &
                                                m_q, v_q, para_env, unit_nr)
            IF (LEN_TRIM(ctrl%frozen_state_write) > 0) &
               CALL write_frozen_state(ctrl%frozen_state_write, kp, lo, para_env)
            ! the force response needs the records, the RI matrices and the parent state
            IF (need_resp) THEN
               kpp = kp
            ELSE
               DEALLOCATE (m_q, v_q)
               CALL lrlosc_store_release(store)
               have_store = .FALSE.
               CALL lrlosc_basis_release(ri)
            END IF
         END IF
      END IF

      ! 4. self-consistency and correction
      converged = .TRUE.
      SELECT CASE (ctrl%scf_mode)
      CASE (0)
         CALL lrlosc_correction(kp, lo, kappa%kappa_r, energy, deps)
         e_final = e_parent + energy
         ! the Quickstep total energy is the lrLOSC2 energy (as for SCF 1); forces add the metric term
         CALL lrlosc_post_scf_forces(qs_env, kp, lo, kappa%kappa_r, energy, unit_nr, calc_forces)
      CASE (1)
         CALL lrlosc_density_scf(qs_env, kp, lo, kappa%kappa_r, ctrl, e_final, energy, eps_dfa, converged, unit_nr, &
                                 e_start=e_parent)
         deps(:, :) = kp%eps - eps_par
      CASE (2, 3)
         ! ev-lrLOSC: frozen LOs and density, response energies eps_DFA + d eps
         eps_dfa(:, :) = eps_par
         CALL ev_loop(MERGE(1, ctrl%scf_max_iter, ctrl%scf_mode == 3), .TRUE.)
         deps(:, :) = eps_resp - eps_par
         e_final = e_parent + energy
         ! the Quickstep total energy is the lrLOSC2 energy; SCF 2 forces: the metric term of E_L and the
         ! multiplier of the response energies
         CALL lrlosc_post_scf_forces(qs_env, kp, lo, kappa%kappa_r, energy, unit_nr, calc_forces)
         IF (need_resp .AND. ctrl%scf_mode == 2) THEN
            kpp = kp
            ALLOCATE (mu_ev(kp%nmo, kp%nk), lo2co_par(lo%nlo, kp%nmo, kp%nk))
            lo2co_par(:, :, :) = lo%lo2co
            CALL lrlosc_scf2_multiplier(qs_env, kp, lo%lo2co, kp, lo%lo2co, ctrl, lo, kappa, store, ri, orb, op, &
                                        op_range, m_q, v_q, para_env, unit_nr, mu_ev)
         END IF
      CASE (4, 5)
         ! micro SCF-lrLOSC: ev curvature at the current density, then the density at frozen curvature
         eps_dfa(:, :) = eps_par
         e_prev = e_parent
         macro_ok = .FALSE.
         ALLOCATE (eps_macro(kp%nmo, kp%nk))
         IF (unit_nr > 0) WRITE (unit_nr, '(/,T3,A)') "LRLOSC| macro iterations: ev curvature, then density"
         DO imacro = 1, MERGE(1, ctrl%scf_max_iter, ctrl%scf_mode == 5)
            CALL ev_loop(ctrl%scf_max_iter, .TRUE.)
            ! SCF 5 forces: the parent state of the curvature (response energies) and its lo2co
            IF (need_resp .AND. ctrl%scf_mode == 5) THEN
               kpp = kp
               ALLOCATE (lo2co_par(lo%nlo, kp%nmo, kp%nk))
               lo2co_par(:, :, :) = lo%lo2co
            END IF
            ! the density SCF starts from the current orbitals; eps only labels them
            kp%eps(:, :) = eps_deg
            IF (imacro == 1) THEN
               ! the parent energy rebuilt from the parent orbitals (no density mixing)
               CALL lrlosc_density_scf(qs_env, kp, lo, kappa%kappa_r, ctrl, e_final, energy, eps_dfa, &
                                       inner_ok, unit_nr, e_start=e_parent)
               e_prev = e_parent
            ELSE
               CALL lrlosc_density_scf(qs_env, kp, lo, kappa%kappa_r, ctrl, e_final, energy, eps_dfa, &
                                       inner_ok, unit_nr)
            END IF
            converged = converged .AND. inner_ok
            ! new orbitals: the compressed projections are rebuilt before the next curvature
            mo_stale = .TRUE.
            de = e_final - e_prev
            e_prev = e_final
            ! the energy alone can be stationary while the curvature still changes (separate LOs keep the
            ! density): require two macro steps and stationary corrected eigenvalues as well
            deig = HUGE(1.0_dp)
            IF (imacro > 1) deig = MAXVAL(ABS(kp%eps - eps_macro))
            eps_macro(:, :) = kp%eps
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,I5,F22.12,ES16.4,A,ES12.4)') "LRLOSC| macro", imacro, &
               e_final, de, "  max |d eps|", MERGE(0.0_dp, deig, imacro == 1)
            macro_ok = ABS(de) < ctrl%scf_threshold .AND. deig < ctrl%macro_eig_threshold
            IF (macro_ok) EXIT
         END DO
         IF (.NOT. macro_ok .AND. ctrl%scf_mode == 4) THEN
            converged = .FALSE.
            CPWARN("lrLOSC2: SCF 4 macro iterations did not converge")
         END IF
         deps(:, :) = kp%eps - eps_par
      END SELECT
      IF (have_store .AND. .NOT. need_resp) THEN
         DEALLOCATE (m_q, v_q)
         CALL lrlosc_store_release(store)
         have_store = .FALSE.
         CALL lrlosc_basis_release(ri)
      END IF
      IF (LEN_TRIM(ctrl%kappa_file_write) > 0) CALL write_kappa_file(ctrl%kappa_file_write, kp, kappa%kappa_r, &
                                                                      para_env)
      ! relaxed densities: Quickstep keeps the lrLOSC2 state, its total energy and, for forces, W - A
      IF (ctrl%scf_mode == 1 .OR. ctrl%scf_mode == 4 .OR. ctrl%scf_mode == 5) &
         CALL lrlosc_relaxed_state(qs_env, kp, lo, kappa%kappa_r, calc_forces, e_final, energy, unit_nr, &
                                   metric_term=.NOT. need_resp)
      ! curvature and LO responses (frozen parent MOs), then the stored data can go
      IF (need_resp) THEN
         IF (ctrl%frozen_relocalize) THEN
            CALL lrlosc_response_forces(qs_env, kp, kpp, ctrl, lo, kappa, store, ri, orb, op, op_range, m_q, v_q, &
                                        para_env, unit_nr)
         ELSE
            ! parent response: adjoints in the localization coordinates, then the Z-vector
            ALLOCATE (cpar_resp(kp%nao, kp%nmo, kp%nk), epar_resp(kp%nmo, kp%nk))
            IF (ctrl%scf_mode == 5) THEN
               ! E_L of the SCF 1 orbitals, band corrections of the parent MOs
               ALLOCATE (mu_ev(kp%nmo, kp%nk))
               CALL lrlosc_scf2_multiplier(qs_env, kp, lo%lo2co, kpp, lo2co_par, ctrl, lo, kappa, store, ri, orb, &
                                           op, op_range, m_q, v_q, para_env, unit_nr, mu_ev)
            END IF
            IF (ALLOCATED(mu_ev)) THEN
               CALL lrlosc_response_forces(qs_env, kp, kpp, ctrl, lo, kappa, store, ri, orb, op, op_range, m_q, &
                                           v_q, para_env, unit_nr, cpar_out=cpar_resp, epar_out=epar_resp, mu=mu_ev, &
                                           lo2co_par=lo2co_par)
               DEALLOCATE (mu_ev, lo2co_par)
            ELSE
               CALL lrlosc_response_forces(qs_env, kp, kpp, ctrl, lo, kappa, store, ri, orb, op, op_range, m_q, &
                                           v_q, para_env, unit_nr, cpar_out=cpar_resp, epar_out=epar_resp)
            END IF
            kpp%c(:, :, :) = lo%loc_c
            kpp%eps(:, :) = lo%loc_eps
            CALL lrlosc_parent_forces(qs_env, kpp, ctrl, cpar_resp, epar_resp, unit_nr)
            DEALLOCATE (cpar_resp, epar_resp)
         END IF
         DEALLOCATE (m_q, v_q)
         CALL lrlosc_store_release(store)
         have_store = .FALSE.
         CALL lrlosc_basis_release(ri)
         CALL lrlosc_kp_release(kpp)
      END IF

      ! full-H spectrum of the frozen-density modes: eigenvalues of diag(eps_parent) + <m|V(k)|n>
      gap_full = 0.0_dp
      IF (ctrl%scf_mode == 0 .OR. ctrl%scf_mode == 2 .OR. ctrl%scf_mode == 3) THEN
         CALL lrlosc_lo_potential(kp, lo%lo2co, kappa%kappa_r, e_tmp, vk)
         ALLOCATE (hfull(kp%nmo, kp%nmo), tmpv(lo%nlo, kp%nmo), wfull(kp%nmo, kp%nk))
         DO ik = 1, kp%nk
            CALL zmm('N', 'N', vk(:, :, ik), lo%lo2co(:, :, ik), tmpv)
            CALL zmm('C', 'N', lo%lo2co(:, :, ik), tmpv, hfull)
            DO n = 1, kp%nmo
               hfull(n, n) = hfull(n, n) + eps_par(n, ik)
            END DO
            CALL herm_eig(hfull, wfull(:, ik))
         END DO
         gap_full = MINVAL(wfull(kp%nocc + 1, :)) - MAXVAL(wfull(kp%nocc, :))
         DEALLOCATE (hfull, tmpv)
      END IF
      ! all bands for densities of states: parent, first order (SCF 1/4/5: self-consistent), full H
      IF (LEN_TRIM(ctrl%eig_file) > 0 .AND. para_env%is_source()) THEN
         OPEN (NEWUNIT=iunit, FILE=TRIM(ctrl%eig_file), STATUS="REPLACE", ACTION="WRITE")
         WRITE (iunit, '(A,I3,A,I6,A,I6,A,I6)') "# lrLOSC2 eigenvalues [eV]; SCF", ctrl%scf_mode, "  nk", kp%nk, &
            "  nmo", kp%nmo, "  nocc", kp%nocc
         WRITE (iunit, '(A)') "# ik  kx ky kz (scaled)  weight  band  eps_parent  eps_first_order  eps_full_H"
         DO ik = 1, kp%nk
            DO n = 1, kp%nmo
               IF (ALLOCATED(wfull)) THEN
                  e_tmp = wfull(n, ik)
               ELSE
                  e_tmp = eps_par(n, ik) + deps(n, ik)
               END IF
               WRITE (iunit, '(I5,3F11.6,F11.8,I7,3F18.10)') ik, kp%xkp(:, ik), kp%wkp(ik), n, &
                  eps_par(n, ik)*evolt, (eps_par(n, ik) + deps(n, ik))*evolt, e_tmp*evolt
            END DO
         END DO
         CLOSE (iunit)
      END IF
      IF (ALLOCATED(wfull)) DEALLOCATE (wfull)
      IF (unit_nr > 0) THEN
         nocc = kp%nocc
         vbm = MAXVAL(eps_par(nocc, :))
         cbm = MINVAL(eps_par(nocc + 1, :))
         gap_old = cbm - vbm
         gap_new = MINVAL(eps_par(nocc + 1, :) + deps(nocc + 1, :)) - MAXVAL(eps_par(nocc, :) + deps(nocc, :))
         IF (ctrl%scf_mode == 0) THEN
            WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| energy correction per cell [Hartree]", energy
         ELSE
            WRITE (unit_nr, '(T3,A,T76,I5)') "LRLOSC| SCF mode", ctrl%scf_mode
            WRITE (unit_nr, '(T3,A,T78,L3)') "LRLOSC| converged", converged
            WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| parent total energy [Hartree]", e_parent
            WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| lrLOSC total energy [Hartree]", e_final
            WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| E_lrLOSC per cell [Hartree]", energy
            WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| energy correction per cell [Hartree]", e_final - e_parent
         END IF
         WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| parent gap [eV]", gap_old*evolt
         IF (ctrl%scf_mode == 0 .OR. ctrl%scf_mode == 2 .OR. ctrl%scf_mode == 3) THEN
            WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| corrected gap (full H) [eV]", gap_full*evolt
         END IF
         IF (ctrl%scf_mode == 0) THEN
            WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| corrected gap (first order) [eV]", gap_new*evolt
         ELSE
            WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| corrected gap [eV]", gap_new*evolt
         END IF
         WRITE (unit_nr, '(T3,A)') "LRLOSC| k point, band, parent eps [eV], correction [eV]"
         DO ik = 1, kp%nk
            DO n = 1, MIN(kp%nmo, nocc + 4)
               WRITE (unit_nr, '(T3,A,I5,3F10.5,I6,2F16.8)') "LRLOSC|", ik, kp%xkp(:, ik), n, &
                  eps_par(n, ik)*evolt, deps(n, ik)*evolt
            END DO
         END DO
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)
      END IF
      DEALLOCATE (deps, eps_par, eps_dfa, eps_resp, vk, umo)
      IF (ALLOCATED(eps_deg)) DEALLOCATE (eps_deg)
      IF (ALLOCATED(pk)) DEALLOCATE (pk)
      IF (ALLOCATED(eps_macro)) DEALLOCATE (eps_macro)

      CALL lrlosc_kappa_release(kappa)
      CALL lrlosc_lo_release(lo)
      CALL lrlosc_basis_release(orb)
      CALL lrlosc_kp_release(kp)
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Time-reversal gauge of the current MOs, then the compressed three-centre records for them
! **************************************************************************************************
      SUBROUTINE prepare_store()
         LOGICAL                                         :: tr_ok
         REAL(KIND=dp)                                   :: tr_dev

         tr_ok = .FALSE.
         tr_dev = 0.0_dp
         IF (ctrl%time_reversal) THEN
            IF (LEN_TRIM(ctrl%frozen_state_read) > 0) THEN
               CALL lrlosc_tr_check(kp, tr_ok)
            ELSE
               CALL lrlosc_tr_gauge(kp, lo%lo2co, tr_ok, tr_dev)
            END IF
         END IF
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T60,L7,ES14.4)') &
            "LRLOSC| time-reversal MO gauge applied, deviation", tr_ok, tr_dev
         IF (.NOT. have_store .OR. (store%tr .NEQV. tr_ok)) THEN
            CALL lrlosc_store_init(store, kp, ri%nbf, lo%nlo, tr_ok, ctrl%store_dir, para_env, unit_nr)
            have_store = .TRUE.
         END IF
         CALL lrlosc_store_build(store, kp, ri, orb, op, op_range, para_env, kp%c, lo%nlo, lo%c_lo, &
                                 ctrl%max_memory, unit_nr)
         CALL lrlosc_store_reset_gauge(store)
         mo_stale = .FALSE.
      END SUBROUTINE prepare_store

! **************************************************************************************************
!> \brief kappa from the current kp%c (and lo%lo2co), with kp%eps as response energies
!> \param do_xc recompute the XC curvature (density changed)
! **************************************************************************************************
      SUBROUTINE curvature(do_xc)
         LOGICAL, INTENT(IN)                             :: do_xc

         REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: xc_charges

         IF (mo_stale) THEN
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A)') "LRLOSC| three-centre projections rebuilt for the new orbitals"
            CALL prepare_store()
         END IF
         IF (ctrl%dielectric_mode == lrlosc_diel_parent_rpa) THEN
            CALL lrlosc_rpa_coulomb(kp, ctrl, lo%c_lo, lo%lo2co, store, m_q, v_q, kappa%bare_q, &
                                    kappa%coulomb_q, para_env, pk=pk, dielectric=kappa%dielectric)
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,/,(T3,A,T29,3F17.10))') &
               "LRLOSC| parent-RPA macroscopic dielectric", ("LRLOSC|", kappa%dielectric(i, :), i=1, 3)
         ELSE
            CALL lrlosc_rpa_coulomb(kp, ctrl, lo%c_lo, lo%lo2co, store, m_q, v_q, kappa%bare_q, &
                                    kappa%coulomb_q, para_env)
            kappa%dielectric(:, :) = ctrl%dielectric
         END IF
         IF (do_xc .AND. ctrl%include_xc) THEN
            ALLOCATE (xc_charges(lo%nlo))
            CALL lrlosc_xc_curvature(qs_env, kp, orb, lo%c_lo, ctrl, kappa%xc_q, xc_charges, unit_nr)
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T56,ES25.6)') &
               "LRLOSC| max |grid LO charge - 1|", MAXVAL(ABS(xc_charges - 1.0_dp))
            DEALLOCATE (xc_charges)
         END IF
         CALL lrlosc_assemble_kappa(kp, ctrl, kappa, unit_nr)
         IF (unit_nr > 0) THEN
            WRITE (unit_nr, '(T3,A)') &
               "LRLOSC| kappa_ii [eV]: bare(q-avg) coulomb(q-avg) xc(q-avg) total(R=0)"
            DO i = 1, lo%nlo
               WRITE (unit_nr, '(T3,A,I5,4ES14.5)') "LRLOSC|", i, &
                  evolt*REAL(SUM(kappa%bare_q(i, i, :))/REAL(kp%nk, dp), dp), &
                  evolt*REAL(SUM(kappa%coulomb_q(i, i, :))/REAL(kp%nk, dp), dp), &
                  evolt*REAL(SUM(kappa%xc_q(i, i, :))/REAL(kp%nk, dp), dp), &
                  evolt*kappa%kappa_r(i, i, kp%home_r)
            END DO
         END IF
      END SUBROUTINE curvature

! **************************************************************************************************
!> \brief ev iterations at the current density: kappa(eps_resp) -> eps_resp = eps_dfa + d eps.
!>        The first curvature uses the current kp%eps. Bands degenerate in the current kp%eps are
!>        rotated into eigenvectors of V, which fixes the gauge of the response energies.
!> \param max_iter ...
!> \param new_density the XC curvature is recomputed in the first iteration
! **************************************************************************************************
      SUBROUTINE ev_loop(max_iter, new_density)
         INTEGER, INTENT(IN)                             :: max_iter
         LOGICAL, INTENT(IN)                             :: new_density

         COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)  :: tmp
         INTEGER                                         :: iev, jk, n0, n1
         REAL(KIND=dp)                                   :: dmax

         IF (.NOT. ALLOCATED(eps_deg)) ALLOCATE (eps_deg(kp%nmo, kp%nk))
         eps_deg(:, :) = kp%eps
         ! <n|H_DFA|n> is not defined band by band inside a degenerate group: use the group mean
         DO jk = 1, kp%nk
            n0 = 1
            DO WHILE (n0 <= kp%nmo)
               n1 = n0
               DO WHILE (n1 < kp%nmo)
                  IF (ABS(eps_deg(n1 + 1, jk) - eps_deg(n0, jk)) > 1.0E-6_dp) EXIT
                  n1 = n1 + 1
               END DO
               eps_dfa(n0:n1, jk) = SUM(eps_dfa(n0:n1, jk))/REAL(n1 - n0 + 1, dp)
               n0 = n1 + 1
            END DO
         END DO
         ALLOCATE (tmp(MAX(kp%nao, lo%nlo), kp%nmo))
         IF (unit_nr > 0) WRITE (unit_nr, '(/,T3,A)') "LRLOSC| ev iterations (response energies eps_DFA + d eps)"
         DO iev = 1, max_iter
            CALL curvature(new_density .AND. iev == 1)
            CALL lrlosc_lo_potential(kp, lo%lo2co, kappa%kappa_r, energy, vk)
            CALL lrlosc_band_correction(kp, lo%lo2co, vk, eps_deg, deps, umo)
            DO jk = 1, kp%nk
               CALL zmm('N', 'N', kp%c(:, :, jk), umo(:, :, jk), tmp(1:kp%nao, :))
               kp%c(:, :, jk) = tmp(1:kp%nao, :)
               CALL zmm('N', 'N', lo%lo2co(:, :, jk), umo(:, :, jk), tmp(1:lo%nlo, :))
               lo%lo2co(:, :, jk) = tmp(1:lo%nlo, :)
            END DO
            ! the compressed projections follow the MO gauge
            IF (have_store) CALL lrlosc_store_add_gauge(store, umo)
            eps_resp(:, :) = eps_dfa + deps
            dmax = MAXVAL(ABS(eps_resp - kp%eps))
            kp%eps(:, :) = eps_resp
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,I5,A,ES14.4)') "LRLOSC| ev", iev, &
               "   max |change of eps| [Hartree]", dmax
            IF (dmax < ctrl%ev_threshold) EXIT
         END DO
         IF (dmax >= ctrl%ev_threshold .AND. max_iter > 1) THEN
            CPWARN("lrLOSC2: ev iterations did not converge")
            IF (ctrl%scf_mode == 2) converged = .FALSE.
         END IF
         DEALLOCATE (tmp)
      END SUBROUTINE ev_loop

   END SUBROUTINE lrlosc_post_scf

! **************************************************************************************************
!> \brief ...
!> \param section ...
!> \param ctrl ...
! **************************************************************************************************
   SUBROUTINE read_control(section, ctrl)
      TYPE(section_vals_type), POINTER                   :: section
      TYPE(lrlosc_control_type), INTENT(INOUT)           :: ctrl

      CHARACTER(LEN=default_path_length)                 :: cval
      INTEGER                                            :: i
      REAL(KIND=dp), DIMENSION(:), POINTER               :: diel

      CALL section_vals_val_get(section, "LOCALIZATION_MODE", i_val=ctrl%loc_mode)
      CALL section_vals_val_get(section, "INITIAL_GUESS", i_val=ctrl%loc_guess)
      CALL section_vals_val_get(section, "SEED", i_val=ctrl%loc_seed)
      CALL section_vals_val_get(section, "MAX_ITER", i_val=ctrl%loc_max_iter)
      CALL section_vals_val_get(section, "LBFGS_MEMORY", i_val=ctrl%loc_lbfgs_memory)
      CALL section_vals_val_get(section, "GAMMA", r_val=ctrl%loc_gamma)
      CALL section_vals_val_get(section, "ENERGY_SCALE", r_val=ctrl%loc_energy_scale)
      CALL section_vals_val_get(section, "ETA", r_val=ctrl%loc_eta)
      CALL section_vals_val_get(section, "EPS_GRAD", r_val=ctrl%loc_eps_grad)
      CALL section_vals_val_get(section, "LO_FILE_READ", c_val=cval)
      ctrl%lo_file_read = cval
      CALL section_vals_val_get(section, "LO_FILE_WRITE", c_val=cval)
      ctrl%lo_file_write = cval
      CALL section_vals_val_get(section, "WARM_START", l_val=ctrl%warm_start)
      CALL section_vals_val_get(section, "WARM_START_MIN_OVERLAP", r_val=ctrl%warm_min_overlap)
      CALL section_vals_val_get(section, "LO_GUESS_FILE_READ", c_val=cval)
      ctrl%lo_guess_read = cval
      CALL section_vals_val_get(section, "LO_GUESS_FILE_WRITE", c_val=cval)
      ctrl%lo_guess_write = cval
      CALL section_vals_val_get(section, "KAPPA_FILE_READ", c_val=cval)
      ctrl%kappa_file_read = cval
      CALL section_vals_val_get(section, "KAPPA_FILE_WRITE", c_val=cval)
      ctrl%kappa_file_write = cval
      CALL section_vals_val_get(section, "INCLUDE_XC", l_val=ctrl%include_xc)
      CALL section_vals_val_get(section, "SCREENING", l_val=ctrl%screening)
      CALL section_vals_val_get(section, "COULOMB_HEAD", i_val=ctrl%coulomb_head)
      CALL section_vals_val_get(section, "RI_METRIC", i_val=ctrl%ri_metric)
      CALL section_vals_val_get(section, "RI_OMEGA", r_val=ctrl%ri_omega)
      CALL section_vals_val_get(section, "EPS_RI_METRIC", r_val=ctrl%eps_ri_metric)
      CALL section_vals_val_get(section, "EPS_INTEGRAL", r_val=ctrl%eps_integral)
      CALL section_vals_val_get(section, "MAX_MEMORY", r_val=ctrl%max_memory)
      CALL section_vals_val_get(section, "TIME_REVERSAL", l_val=ctrl%time_reversal)
      CALL section_vals_val_get(section, "STORE_DIR", c_val=cval)
      ctrl%store_dir = cval
      CALL section_vals_val_get(section, "EIGENVALUE_FILE", c_val=cval)
      ctrl%eig_file = cval
      CALL section_vals_val_get(section, "XC_GRID", i_val=ctrl%xc_grid)
      CALL section_vals_val_get(section, "XC_RADIAL_POINTS", i_val=ctrl%xc_nrad)
      CALL section_vals_val_get(section, "XC_ANGULAR_POINTS", i_val=ctrl%xc_nang)
      CALL section_vals_val_get(section, "DIELECTRIC_MODE", i_val=ctrl%dielectric_mode)
      CALL section_vals_val_get(section, "DEGENERATE_RESPONSE", i_val=ctrl%degen_response)
      CALL section_vals_val_get(section, "DEGENERATE_RESPONSE_POWER", r_val=ctrl%degen_power)
      IF (ctrl%degen_power < 1.0_dp) CPABORT("lrLOSC2: DEGENERATE_RESPONSE_POWER must be >= 1")
      CALL section_vals_val_get(section, "SCF", i_val=ctrl%scf_mode)
      CALL section_vals_val_get(section, "SCF_MAX_ITER", i_val=ctrl%scf_max_iter)
      CALL section_vals_val_get(section, "SCF_THRESHOLD", r_val=ctrl%scf_threshold)
      CALL section_vals_val_get(section, "EV_THRESHOLD", r_val=ctrl%ev_threshold)
      CALL section_vals_val_get(section, "SCF_EIG_THRESHOLD", r_val=ctrl%macro_eig_threshold)
      CALL section_vals_val_get(section, "INNER_MAX_ITER", i_val=ctrl%inner_max_iter)
      CALL section_vals_val_get(section, "INNER_DIIS", i_val=ctrl%inner_ndiis)
      CALL section_vals_val_get(section, "INNER_EPS_ENERGY", r_val=ctrl%inner_eps_energy)
      CALL section_vals_val_get(section, "INNER_EPS_GRAD", r_val=ctrl%inner_eps_grad)
      CALL section_vals_val_get(section, "FORCE_NEGLECT_RESPONSE", l_val=ctrl%force_neglect_response)
      CALL section_vals_val_get(section, "FROZEN_STATE_WRITE", c_val=cval)
      ctrl%frozen_state_write = cval
      CALL section_vals_val_get(section, "FROZEN_STATE_READ", c_val=cval)
      ctrl%frozen_state_read = cval
      CALL section_vals_val_get(section, "DEBUG_KAPPA_GRADIENT", l_val=ctrl%debug_kappa_gradient)
      CALL section_vals_val_get(section, "DEBUG_KAPPA_PART", i_val=ctrl%debug_kappa_part)
      CALL section_vals_val_get(section, "FROZEN_STATE_RELOCALIZE", l_val=ctrl%frozen_relocalize)
      CALL section_vals_val_get(section, "DEBUG_LOC_GRADIENT", l_val=ctrl%debug_loc_gradient)
      CALL section_vals_val_get(section, "DEBUG_MO_PHASE", l_val=ctrl%debug_mo_phase)
      CALL section_vals_val_get(section, "COMPLEMENT_PHASE", i_val=ctrl%complement_phase)
      CALL section_vals_val_get(section, "MO_GAUGE", i_val=ctrl%mo_gauge)
      CALL section_vals_val_get(section, "DEBUG_PARENT_DIRECTION", l_val=ctrl%debug_parent_direction)
      CALL section_vals_val_get(section, "DEBUG_PARENT_T", r_val=ctrl%debug_parent_t)
      IF (ctrl%debug_parent_direction .AND. .NOT. ctrl%frozen_relocalize) &
         CPABORT("lrLOSC2: DEBUG_PARENT_DIRECTION needs FROZEN_STATE_RELOCALIZE")
      IF (ctrl%frozen_relocalize .AND. LEN_TRIM(ctrl%frozen_state_read) == 0) &
         CPABORT("lrLOSC2: FROZEN_STATE_RELOCALIZE needs FROZEN_STATE_READ")
      IF (ctrl%debug_loc_gradient .AND. .NOT. ctrl%frozen_relocalize) &
         CPABORT("lrLOSC2: DEBUG_LOC_GRADIENT needs FROZEN_STATE_RELOCALIZE")
      IF (ctrl%scf_mode < 0 .OR. ctrl%scf_mode > 5) &
         CPABORT("lrLOSC2: SCF must be 0 (post-SCF), 1, 2, 3, 4 or 5")
      IF (ctrl%scf_max_iter < 1 .OR. ctrl%inner_max_iter < 1 .OR. ctrl%inner_ndiis < 1) &
         CPABORT("lrLOSC2: SCF_MAX_ITER, INNER_MAX_ITER and INNER_DIIS must be positive")
      CALL section_vals_val_get(section, "DIELECTRIC", r_vals=diel)
      ctrl%dielectric = 0.0_dp
      IF (SIZE(diel) == 1) THEN
         DO i = 1, 3
            ctrl%dielectric(i, i) = diel(1)
         END DO
      ELSE IF (SIZE(diel) == 9) THEN
         ctrl%dielectric = RESHAPE(diel, [3, 3])
         ctrl%dielectric = 0.5_dp*(ctrl%dielectric + TRANSPOSE(ctrl%dielectric))
      ELSE
         CPABORT("lrLOSC2: DIELECTRIC takes one value or a 3x3 tensor (9 values)")
      END IF
      IF (ctrl%coulomb_head == lrlosc_head_gb .AND. ctrl%dielectric_mode == lrlosc_diel_input .AND. &
          ANY([(ctrl%dielectric(i, i), i=1, 3)] <= 0.0_dp)) &
         CPABORT("lrLOSC2: COULOMB_HEAD GB needs DIELECTRIC > 0 or DIELECTRIC_MODE PARENT_RPA")
      IF (ctrl%loc_guess == lrlosc_guess_identity) CONTINUE
   END SUBROUTINE read_control

! **************************************************************************************************
!> \brief Debug state file: "nk nao nmo nocc nlo", per k "ik kx ky kz", eps(nmo), occ(nmo), then
!>        C(nao,nmo) and C_lo(nao,nlo) as "re im" lines in column-major order
!> \param fname ...
!> \param kp ...
!> \param lo ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE write_frozen_state(fname, kp, lo, para_env)
      CHARACTER(LEN=*), INTENT(IN)                       :: fname
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(mp_para_env_type), POINTER                    :: para_env

      INTEGER                                            :: i, ik, iunit, j

      IF (para_env%is_source()) THEN
         CALL open_file(fname, file_status="REPLACE", file_action="WRITE", unit_number=iunit)
         WRITE (iunit, '(5I8)') kp%nk, kp%nao, kp%nmo, kp%nocc, lo%nlo
         DO ik = 1, kp%nk
            WRITE (iunit, '(I8,3ES26.16)') ik, kp%xkp(:, ik)
            DO j = 1, kp%nmo
               WRITE (iunit, '(2ES26.16)') kp%eps(j, ik), kp%occ(j, ik)
            END DO
            DO j = 1, kp%nmo
               DO i = 1, kp%nao
                  WRITE (iunit, '(2ES26.16)') kp%c(i, j, ik)
               END DO
            END DO
            DO j = 1, lo%nlo
               DO i = 1, kp%nao
                  WRITE (iunit, '(2ES26.16)') lo%c_lo(i, j, ik)
               END DO
            END DO
         END DO
         CALL close_file(iunit)
      END IF
   END SUBROUTINE write_frozen_state

! **************************************************************************************************
!> \brief Read a write_frozen_state file into kp (C, eps, occ) and lo (C_lo; lo2co = C_lo^H S C)
!> \param fname ...
!> \param kp ...
!> \param lo ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE read_frozen_state(fname, kp, lo, para_env)
      CHARACTER(LEN=*), INTENT(IN)                       :: fname
      TYPE(lrlosc_kp_type), INTENT(INOUT)                :: kp
      TYPE(lrlosc_lo_type), INTENT(INOUT)                :: lo
      TYPE(mp_para_env_type), POINTER                    :: para_env

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: sc
      INTEGER                                            :: i, idum, ik, iunit, j, jk, nlo
      INTEGER, DIMENSION(5)                              :: dims
      REAL(KIND=dp), DIMENSION(2)                        :: zz
      REAL(KIND=dp), DIMENSION(3)                        :: xk

      IF (para_env%is_source()) THEN
         CALL open_file(fname, file_status="OLD", file_action="READ", unit_number=iunit)
         READ (iunit, *) dims
      END IF
      CALL para_env%bcast(dims)
      IF (dims(1) /= kp%nk .OR. dims(2) /= kp%nao .OR. dims(3) /= kp%nmo .OR. dims(4) /= kp%nocc) &
         CPABORT("lrLOSC2: frozen state dimensions differ")
      nlo = dims(5)
      CALL lrlosc_lo_release(lo)
      lo%nlo = nlo
      ALLOCATE (lo%c_lo(kp%nao, nlo, kp%nk), lo%lo2co(nlo, kp%nmo, kp%nk), lo%mean_energy(nlo))
      lo%mean_energy = 0.0_dp
      IF (para_env%is_source()) THEN
         DO ik = 1, kp%nk
            READ (iunit, *) idum, xk
            jk = lrlosc_mesh_index(kp%xkp, xk)
            IF (jk < 1) CPABORT("lrLOSC2: frozen state k point is not on the mesh")
            DO j = 1, kp%nmo
               READ (iunit, *) zz
               kp%eps(j, jk) = zz(1)
               kp%occ(j, jk) = zz(2)
            END DO
            DO j = 1, kp%nmo
               DO i = 1, kp%nao
                  READ (iunit, *) zz
                  kp%c(i, j, jk) = CMPLX(zz(1), zz(2), KIND=dp)
               END DO
            END DO
            DO j = 1, nlo
               DO i = 1, kp%nao
                  READ (iunit, *) zz
                  lo%c_lo(i, j, jk) = CMPLX(zz(1), zz(2), KIND=dp)
               END DO
            END DO
         END DO
         CALL close_file(iunit)
      END IF
      CALL para_env%bcast(kp%eps)
      CALL para_env%bcast(kp%occ)
      CALL para_env%bcast(kp%c)
      CALL para_env%bcast(lo%c_lo)
      ALLOCATE (sc(kp%nao, kp%nmo))
      DO ik = 1, kp%nk
         CALL zmm('N', 'N', kp%s(:, :, ik), kp%c(:, :, ik), sc)
         CALL zmm('C', 'N', lo%c_lo(:, :, ik), sc, lo%lo2co(:, :, ik))
      END DO
      DEALLOCATE (sc)
   END SUBROUTINE read_frozen_state

! **************************************************************************************************
!> \brief LO file: "nk nao nlo", then per k "ik kx ky kz" followed by C_lo(nao,nlo) and
!>        lo2co(nlo,nmo) as "re im" lines in column-major order (CP2K AO order and atom wrapping)
!> \param fname ...
!> \param kp ...
!> \param lo ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE write_lo_file(fname, kp, lo, para_env)
      CHARACTER(LEN=*), INTENT(IN)                       :: fname
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(mp_para_env_type), POINTER                    :: para_env

      INTEGER                                            :: i, ik, iunit, j

      IF (para_env%is_source()) THEN
         CALL open_file(fname, file_status="REPLACE", file_action="WRITE", unit_number=iunit)
         WRITE (iunit, '(3I8)') kp%nk, kp%nao, lo%nlo
         DO ik = 1, kp%nk
            WRITE (iunit, '(I8,3ES26.16)') ik, kp%xkp(:, ik)
            DO j = 1, lo%nlo
               DO i = 1, kp%nao
                  WRITE (iunit, '(2ES26.16)') lo%c_lo(i, j, ik)
               END DO
            END DO
            DO j = 1, kp%nmo
               DO i = 1, lo%nlo
                  WRITE (iunit, '(2ES26.16)') lo%lo2co(i, j, ik)
               END DO
            END DO
         END DO
         CALL close_file(iunit)
      END IF
   END SUBROUTINE write_lo_file

! **************************************************************************************************
!> \brief Active LOs for LO_GUESS_FILE_READ: "nk nao nact", then per k "ik kx ky kz" and the
!>        AO coefficients (nao, nact) as "re im" lines in column-major order
!> \param fname ...
!> \param kp ...
!> \param phi (nao, nact, nk)
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE write_guess_file(fname, kp, phi, para_env)
      CHARACTER(LEN=*), INTENT(IN)                       :: fname
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: phi
      TYPE(mp_para_env_type), POINTER                    :: para_env

      INTEGER                                            :: i, ik, iunit, j

      IF (para_env%is_source()) THEN
         CALL open_file(fname, file_status="REPLACE", file_action="WRITE", unit_number=iunit)
         WRITE (iunit, '(3I8)') kp%nk, kp%nao, SIZE(phi, 2)
         DO ik = 1, kp%nk
            WRITE (iunit, '(I8,3ES26.16)') ik, kp%xkp(:, ik)
            DO j = 1, SIZE(phi, 2)
               DO i = 1, kp%nao
                  WRITE (iunit, '(2ES26.16)') phi(i, j, ik)
               END DO
            END DO
         END DO
         CALL close_file(iunit)
      END IF
   END SUBROUTINE write_guess_file

! **************************************************************************************************
!> \brief Read a LO_GUESS_FILE_WRITE file (active LOs, AO coefficients)
!> \param fname ...
!> \param kp ...
!> \param nact expected number of active LOs
!> \param phi (nao, nact, nk), allocated here
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE read_guess_file(fname, kp, nact, phi, para_env)
      CHARACTER(LEN=*), INTENT(IN)                       :: fname
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      INTEGER, INTENT(IN)                                :: nact
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: phi
      TYPE(mp_para_env_type), POINTER                    :: para_env

      INTEGER                                            :: i, idum, ik, iunit, j, jk
      INTEGER, DIMENSION(3)                              :: dims
      REAL(KIND=dp), DIMENSION(2)                        :: zz
      REAL(KIND=dp), DIMENSION(3)                        :: xk

      IF (para_env%is_source()) THEN
         CALL open_file(fname, file_status="OLD", file_action="READ", unit_number=iunit)
         READ (iunit, *) dims
      END IF
      CALL para_env%bcast(dims)
      IF (dims(1) /= kp%nk .OR. dims(2) /= kp%nao .OR. dims(3) /= nact) CALL cp_abort(__LOCATION__, &
         "lrLOSC2: LO guess file dimensions differ")
      ALLOCATE (phi(kp%nao, nact, kp%nk))
      IF (para_env%is_source()) THEN
         DO ik = 1, kp%nk
            READ (iunit, *) idum, xk
            jk = lrlosc_mesh_index(kp%xkp, xk)
            IF (jk < 1) CPABORT("lrLOSC2: LO guess file k point is not on the mesh")
            DO j = 1, nact
               DO i = 1, kp%nao
                  READ (iunit, *) zz
                  phi(i, j, jk) = CMPLX(zz(1), zz(2), KIND=dp)
               END DO
            END DO
         END DO
         CALL close_file(iunit)
      END IF
      CALL para_env%bcast(phi)
   END SUBROUTINE read_guess_file

! **************************************************************************************************
!> \brief ...
!> \param fname ...
!> \param kp ...
!> \param lo ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE read_lo_file(fname, kp, lo, para_env)
      CHARACTER(LEN=*), INTENT(IN)                       :: fname
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_lo_type), INTENT(INOUT)                :: lo
      TYPE(mp_para_env_type), POINTER                    :: para_env

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: sc, uu
      INTEGER                                            :: i, idum, ik, iunit, j, jk, nao, nk, nlo
      REAL(KIND=dp)                                      :: err
      REAL(KIND=dp), DIMENSION(2)                        :: zz
      REAL(KIND=dp), DIMENSION(3)                        :: xk

      IF (para_env%is_source()) THEN
         CALL open_file(fname, file_status="OLD", file_action="READ", unit_number=iunit)
         READ (iunit, *) nk, nao, nlo
      END IF
      CALL para_env%bcast(nk)
      CALL para_env%bcast(nao)
      CALL para_env%bcast(nlo)
      IF (nk /= kp%nk .OR. nao /= kp%nao .OR. nlo /= kp%nmo) CALL cp_abort(__LOCATION__, &
         "lrLOSC2: LO file dimensions differ")
      lo%nlo = nlo
      ALLOCATE (lo%c_lo(nao, nlo, nk), lo%lo2co(nlo, kp%nmo, nk), lo%mean_energy(nlo))
      lo%mean_energy = 0.0_dp
      IF (para_env%is_source()) THEN
         DO ik = 1, nk
            READ (iunit, *) idum, xk
            jk = lrlosc_mesh_index(kp%xkp, xk)
            IF (jk < 1) CPABORT("lrLOSC2: LO file k point is not on the mesh")
            DO j = 1, nlo
               DO i = 1, nao
                  READ (iunit, *) zz
                  lo%c_lo(i, j, jk) = CMPLX(zz(1), zz(2), KIND=dp)
               END DO
            END DO
            DO j = 1, kp%nmo
               DO i = 1, nlo
                  READ (iunit, *) zz
                  lo%lo2co(i, j, jk) = CMPLX(zz(1), zz(2), KIND=dp)
               END DO
            END DO
         END DO
         CALL close_file(iunit)
      END IF
      CALL para_env%bcast(lo%c_lo)
      ALLOCATE (lo%c_ref(nao, nlo, nk))
      lo%c_ref(:, :, :) = lo%c_lo
      ! the MO gauge of the file is irrelevant: lo2co = C_lo^H S C with the CP2K MOs. With a nearly
      ! linearly dependent basis the overlaps of two codes differ slightly, so project lo2co onto the
      ! nearest unitary matrix (polar factor) and rebuild C_lo = C lo2co^H from the CP2K MOs.
      ALLOCATE (sc(nao, kp%nmo), uu(nlo, nlo))
      err = 0.0_dp
      DO ik = 1, nk
         CALL zmm('N', 'N', kp%s(:, :, ik), kp%c(:, :, ik), sc)
         CALL zmm('C', 'N', lo%c_lo(:, :, ik), sc, lo%lo2co(:, :, ik))
         CALL zmm('N', 'C', lo%lo2co(:, :, ik), lo%lo2co(:, :, ik), uu)
         DO i = 1, nlo
            uu(i, i) = uu(i, i) - 1.0_dp
         END DO
         err = MAX(err, MAXVAL(ABS(uu)))
         ! polar factor U (U^H U)^-1/2
         CALL zmm('C', 'N', lo%lo2co(:, :, ik), lo%lo2co(:, :, ik), uu)
         CALL herm_power(uu, -0.5_dp, 0.0_dp)
         sc(1:nlo, 1:kp%nmo) = lo%lo2co(:, :, ik)
         CALL zmm('N', 'N', sc(1:nlo, 1:kp%nmo), uu, lo%lo2co(:, :, ik))
         CALL zmm('N', 'C', kp%c(:, :, ik), lo%lo2co(:, :, ik), lo%c_lo(:, :, ik))
      END DO
      DEALLOCATE (sc, uu)
      IF (para_env%is_source()) WRITE (*, '(T3,A,T56,ES25.6)') &
         "LRLOSC| LO file: max |U U^H - 1| before projection", err
      ! with all MOs (nmo = nao) the projection is the symmetric orthonormalization of the file
      ! orbitals in the current metric (displaced geometries); otherwise it must be a small correction
      IF (err > MERGE(1.0E-1_dp, 1.0E-3_dp, kp%nmo == kp%nao)) &
         CPABORT("lrLOSC2: LO file orbitals are not a unitary rotation of the MOs")
   END SUBROUTINE read_lo_file

! **************************************************************************************************
!> \brief kappa file: "nk nlo", then per BvK vector "R1 R2 R3" and kappa_R(nlo,nlo) column-major
!> \param fname ...
!> \param kp ...
!> \param kappa_r ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE write_kappa_file(fname, kp, kappa_r, para_env)
      CHARACTER(LEN=*), INTENT(IN)                       :: fname
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: kappa_r
      TYPE(mp_para_env_type), POINTER                    :: para_env

      INTEGER                                            :: i, ir, iunit, j

      IF (para_env%is_source()) THEN
         CALL open_file(fname, file_status="REPLACE", file_action="WRITE", unit_number=iunit)
         WRITE (iunit, '(2I8)') kp%nk, SIZE(kappa_r, 1)
         DO ir = 1, kp%nk
            WRITE (iunit, '(3I8)') kp%rvec(:, ir)
            DO j = 1, SIZE(kappa_r, 2)
               DO i = 1, SIZE(kappa_r, 1)
                  WRITE (iunit, '(ES26.16)') kappa_r(i, j, ir)
               END DO
            END DO
         END DO
         CALL close_file(iunit)
      END IF
   END SUBROUTINE write_kappa_file

! **************************************************************************************************
!> \brief ...
!> \param fname ...
!> \param kp ...
!> \param kappa_r ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE read_kappa_file(fname, kp, kappa_r, para_env)
      CHARACTER(LEN=*), INTENT(IN)                       :: fname
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)     :: kappa_r
      TYPE(mp_para_env_type), POINTER                    :: para_env

      INTEGER                                            :: i, ir, iunit, j, jr, nk, nlo
      INTEGER, DIMENSION(3)                              :: rv
      REAL(KIND=dp), DIMENSION(3)                        :: x

      kappa_r = 0.0_dp
      IF (para_env%is_source()) THEN
         CALL open_file(fname, file_status="OLD", file_action="READ", unit_number=iunit)
         READ (iunit, *) nk, nlo
         IF (nk /= kp%nk .OR. nlo /= SIZE(kappa_r, 1)) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: kappa file dimensions differ")
         DO ir = 1, nk
            READ (iunit, *) rv
            jr = -1
            DO i = 1, nk
               x = REAL(rv - kp%rvec(:, i), dp)/REAL(kp%mesh, dp)
               IF (ALL(ABS(x - ANINT(x)) < 1.0E-8_dp)) jr = i
            END DO
            IF (jr < 1) CPABORT("lrLOSC2: kappa file lattice vector is not a BvK class")
            DO j = 1, nlo
               DO i = 1, nlo
                  READ (iunit, *) kappa_r(i, j, jr)
               END DO
            END DO
         END DO
         CALL close_file(iunit)
      END IF
      CALL para_env%bcast(kappa_r)
   END SUBROUTINE read_kappa_file

END MODULE lrlosc_methods
