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
                                              lrlosc_correction,&
                                              lrlosc_lo_charges,&
                                              lrlosc_rpa_coulomb
   USE lrlosc_integrals,                ONLY: lrlosc_basis_init,&
                                              lrlosc_basis_release,&
                                              lrlosc_basis_type,&
                                              lrlosc_build_3c,&
                                              lrlosc_coulomb_q,&
                                              lrlosc_lattice_2c,&
                                              lrlosc_metric_operator,&
                                              lrlosc_op_overlap
   USE lrlosc_kp_data,                  ONLY: lrlosc_collect_kp_data,&
                                              lrlosc_mesh_index
   USE lrlosc_linalg,                   ONLY: herm_power,&
                                              z_zero,&
                                              zmm
   USE lrlosc_localization,             ONLY: lrlosc_iao_coefficients,&
                                              lrlosc_localize
   USE lrlosc_types,                    ONLY: &
        lrlosc_control_type, lrlosc_guess_identity, lrlosc_head_gb, lrlosc_kappa_release, &
        lrlosc_kappa_type, lrlosc_kp_release, lrlosc_kp_type, lrlosc_lo_release, lrlosc_lo_type, &
        lrlosc_metric_overlap, lrlosc_xc_grid_atomic, lrlosc_xc_grid_auto, lrlosc_xc_grid_pw
   USE lrlosc_xc,                       ONLY: lrlosc_xc_curvature
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE message_passing,                 ONLY: mp_para_env_release,&
                                              mp_para_env_type
   USE physcon,                         ONLY: evolt
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_methods'

   PUBLIC :: lrlosc_post_scf

CONTAINS

! **************************************************************************************************
!> \brief Periodic post-SCF lrLOSC2
!> \param qs_env ...
!> \param section PROPERTIES%LRLOSC
! **************************************************************************************************
   SUBROUTINE lrlosc_post_scf(qs_env, section)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: section

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_post_scf'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: iao, m_q, smin, som, sorb, v_q
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :, :) :: b3c
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: q_list, qneg
      INTEGER                                            :: handle, i, iat, ik, n, nocc, unit_nr
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iao_atom
      REAL(KIND=dp)                                      :: cbm, energy, gap_new, gap_old, op_range, &
                                                            serr, vbm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: xc_charges
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: deps
      TYPE(coulomb_operator_type)                        :: op
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(lrlosc_basis_type)                            :: minb, orb, ri
      TYPE(lrlosc_control_type)                          :: ctrl
      TYPE(lrlosc_kappa_type)                            :: kappa
      TYPE(lrlosc_kp_type)                               :: kp
      TYPE(lrlosc_lo_type)                               :: lo
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_grp
      TYPE(dft_control_type), POINTER                    :: dft_control

      CALL timeset(routineN, handle)
      NULLIFY (para_env_grp)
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
      CALL lrlosc_basis_init(qs_env, "ORB", orb)
      ALLOCATE (sorb(kp%nao, kp%nao, kp%nk))
      CALL lrlosc_metric_operator(.TRUE., 0.0_dp, 1.0_dp, op, op_range)
      CALL lrlosc_lattice_2c(qs_env, kp, orb, orb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, sorb)
      serr = MAXVAL(ABS(sorb - kp%s))
      IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T56,ES25.6)') "LRLOSC| max |S(k) lattice - S(k) CP2K|", serr
      IF (serr > 1.0E-6_dp) CALL cp_abort(__LOCATION__, &
         "lrLOSC2: internal Bloch/overlap conventions disagree with CP2K")
      DEALLOCATE (sorb)

      ! 2. localized orbitals
      IF (LEN_TRIM(ctrl%lo_file_read) > 0) THEN
         CALL read_lo_file(ctrl%lo_file_read, kp, lo, para_env)
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,A)') "LRLOSC| localized orbitals read from ", &
            TRIM(ctrl%lo_file_read)
      ELSE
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
         CALL lrlosc_localize(kp, ctrl, iao, iao_atom, lo, unit_nr)
         DEALLOCATE (smin, som, iao, iao_atom)
         CALL lrlosc_basis_release(minb)
      END IF
      IF (LEN_TRIM(ctrl%lo_file_write) > 0) CALL write_lo_file(ctrl%lo_file_write, kp, lo, para_env)

      ! 3. curvature
      ALLOCATE (kappa%charges(lo%nlo))
      CALL lrlosc_lo_charges(kp, lo%c_lo, kappa%charges)
      IF (LEN_TRIM(ctrl%kappa_file_read) > 0) THEN
         ALLOCATE (kappa%kappa_r(lo%nlo, lo%nlo, kp%nk))
         CALL read_kappa_file(ctrl%kappa_file_read, kp, kappa%kappa_r, para_env)
      ELSE
         CALL lrlosc_basis_init(qs_env, "RI_AUX", ri)
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T60,I7)') "LRLOSC| RI basis functions", ri%nbf
         ALLOCATE (m_q(ri%nbf, ri%nbf, kp%nk), v_q(ri%nbf, ri%nbf, kp%nk))
         CALL lrlosc_coulomb_q(qs_env, kp, ri, ctrl%ri_metric == lrlosc_metric_overlap, ctrl%ri_omega, &
                               ctrl%eps_integral, m_q, v_q)
         ! pair projections B(k, k+q) only for the q points of this rank's q group
         CALL setup_q_groups(kp, ctrl, 16.0_dp*REAL(kp%nao, dp)**2*REAL(ri%nbf, dp)*REAL(kp%nk, dp), &
                             para_env, q_list, qneg, para_env_grp, unit_nr)
         ALLOCATE (b3c(kp%nao, kp%nao, ri%nbf, kp%nk, MAX(SIZE(q_list), 1)))
         CALL lrlosc_metric_operator(ctrl%ri_metric == lrlosc_metric_overlap, ctrl%ri_omega, &
                                     ctrl%eps_integral, op, op_range)
         CALL lrlosc_build_3c(qs_env, kp, ri, orb, op, op_range, q_list, qneg, para_env_grp, b3c)
         ALLOCATE (kappa%bare_q(lo%nlo, lo%nlo, kp%nk), kappa%coulomb_q(lo%nlo, lo%nlo, kp%nk), &
                   kappa%xc_q(lo%nlo, lo%nlo, kp%nk))
         CALL lrlosc_rpa_coulomb(kp, ctrl, lo%c_lo, b3c, q_list, m_q, v_q, kappa%bare_q, kappa%coulomb_q, &
                                 para_env, para_env_grp)
         DEALLOCATE (b3c, m_q, v_q, q_list, qneg)
         CALL mp_para_env_release(para_env_grp)
         CALL lrlosc_basis_release(ri)
         kappa%xc_q = z_zero
         ALLOCATE (xc_charges(lo%nlo))
         IF (ctrl%include_xc) CALL lrlosc_xc_curvature(qs_env, kp, orb, lo%c_lo, ctrl, kappa%xc_q, &
                                                       xc_charges, unit_nr)
         IF (unit_nr > 0 .AND. ctrl%include_xc) WRITE (unit_nr, '(T3,A,T56,ES25.6)') &
            "LRLOSC| max |grid LO charge - 1|", MAXVAL(ABS(xc_charges - 1.0_dp))
         DEALLOCATE (xc_charges)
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
      END IF
      IF (LEN_TRIM(ctrl%kappa_file_write) > 0) CALL write_kappa_file(ctrl%kappa_file_write, kp, kappa%kappa_r, &
                                                                      para_env)

      ! 4. correction
      ALLOCATE (deps(kp%nmo, kp%nk))
      CALL lrlosc_correction(kp, lo, kappa%kappa_r, energy, deps)
      IF (unit_nr > 0) THEN
         nocc = kp%nocc
         vbm = MAXVAL(kp%eps(nocc, :))
         cbm = MINVAL(kp%eps(nocc + 1, :))
         gap_old = cbm - vbm
         gap_new = MINVAL(kp%eps(nocc + 1, :) + deps(nocc + 1, :)) - MAXVAL(kp%eps(nocc, :) + deps(nocc, :))
         WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| energy correction per cell [Hartree]", energy
         WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| parent gap [eV]", gap_old*evolt
         WRITE (unit_nr, '(T3,A,T56,F25.12)') "LRLOSC| corrected gap (first order) [eV]", gap_new*evolt
         WRITE (unit_nr, '(T3,A)') "LRLOSC| k point, band, parent eps [eV], correction [eV]"
         DO ik = 1, kp%nk
            DO n = 1, MIN(kp%nmo, nocc + 4)
               WRITE (unit_nr, '(T3,A,I5,3F10.5,I6,2F16.8)') "LRLOSC|", ik, kp%xkp(:, ik), n, &
                  kp%eps(n, ik)*evolt, deps(n, ik)*evolt
            END DO
         END DO
         WRITE (unit_nr, '(T2,A)') REPEAT("=", 79)
      END IF
      DEALLOCATE (deps)

      CALL lrlosc_kappa_release(kappa)
      CALL lrlosc_lo_release(lo)
      CALL lrlosc_basis_release(orb)
      CALL lrlosc_kp_release(kp)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_post_scf

! **************************************************************************************************
!> \brief Distribute the q points over groups of ranks. Every group owns whole {q, -q} classes, so
!>        that the mu <-> nu completion of B(k,k+q) and B(k+q,k) stays inside the group. The number
!>        of groups is the smallest one whose largest share of B fits into MAX_MEMORY (or the input).
!> \param kp ...
!> \param ctrl ...
!> \param bytes_per_q memory of B(k, k+q) for all k
!> \param para_env ...
!> \param q_list q points of this rank's group
!> \param qneg index of -q for every q
!> \param para_env_grp communicator of the group (allocated)
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE setup_q_groups(kp, ctrl, bytes_per_q, para_env, q_list, qneg, para_env_grp, unit_nr)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      REAL(KIND=dp), INTENT(IN)                          :: bytes_per_q
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: q_list, qneg
      TYPE(mp_para_env_type), POINTER                    :: para_env_grp
      INTEGER, INTENT(IN)                                :: unit_nr

      INTEGER                                            :: best, bestload, color, g, ic, iq, n, &
                                                            nclass, ngroup, nmax, nq
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: class_of, csize, gload, owner

      nq = kp%nk
      ALLOCATE (qneg(nq), class_of(nq), csize(nq), owner(nq))
      DO iq = 1, nq
         qneg(iq) = lrlosc_mesh_index(kp%xq, -kp%xq(:, iq))
         IF (qneg(iq) < 1) CPABORT("lrLOSC2: the q mesh is not closed under inversion")
      END DO
      nclass = 0
      class_of = 0
      DO iq = 1, nq
         IF (class_of(iq) > 0) CYCLE
         nclass = nclass + 1
         class_of(iq) = nclass
         class_of(qneg(iq)) = nclass
         csize(nclass) = MERGE(1, 2, qneg(iq) == iq)
      END DO
      nmax = MIN(para_env%num_pe, nclass)
      IF (ctrl%num_q_groups > 0) THEN
         ngroup = MIN(ctrl%num_q_groups, nmax)
         CALL assign_classes(ngroup)
      ELSE
         ! the smallest number of groups that fits; otherwise the smallest one reaching the
         ! minimal share (more groups only repeat the integrals without saving memory)
         best = 1
         bestload = HUGE(1)
         DO ngroup = 1, nmax
            CALL assign_classes(ngroup)
            IF (MAXVAL(gload) < bestload) THEN
               bestload = MAXVAL(gload)
               best = ngroup
            END IF
            IF (REAL(MAXVAL(gload), dp)*bytes_per_q <= ctrl%max_memory*1.0E6_dp) EXIT
         END DO
         ngroup = MIN(ngroup, best)
         CALL assign_classes(ngroup)
      END IF
      IF (REAL(MAXVAL(gload), dp)*bytes_per_q > ctrl%max_memory*1.0E6_dp) &
         CPWARN("lrLOSC2: B exceeds MAX_MEMORY; using the grouping with the smallest share")
      ! contiguous blocks of ranks form the groups
      color = (para_env%mepos*ngroup)/para_env%num_pe
      n = COUNT(owner(class_of(:)) == color)
      ALLOCATE (q_list(n))
      n = 0
      DO iq = 1, nq
         IF (owner(class_of(iq)) == color) THEN
            n = n + 1
            q_list(n) = iq
         END IF
      END DO
      ALLOCATE (para_env_grp)
      CALL para_env_grp%from_split(para_env, color)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T60,I7)') "LRLOSC| q groups for the three-centre projections", ngroup
         WRITE (unit_nr, '(T3,A,T56,F25.3)') "LRLOSC| memory of B per rank [MB]", &
            REAL(MAXVAL(gload), dp)*bytes_per_q/1.0E6_dp
      END IF
      DEALLOCATE (class_of, csize, owner, gload)
   CONTAINS
      SUBROUTINE assign_classes(ng)
         INTEGER, INTENT(IN)                             :: ng

         IF (ALLOCATED(gload)) DEALLOCATE (gload)
         ALLOCATE (gload(0:ng - 1))
         gload = 0
         ! classes of size two first, each to the least loaded group
         DO g = 2, 1, -1
            DO ic = 1, nclass
               IF (csize(ic) /= g) CYCLE
               owner(ic) = MINLOC(gload, 1) - 1
               gload(owner(ic)) = gload(owner(ic)) + csize(ic)
            END DO
         END DO
      END SUBROUTINE assign_classes
   END SUBROUTINE setup_q_groups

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
      CALL section_vals_val_get(section, "NUM_Q_GROUPS", i_val=ctrl%num_q_groups)
      CALL section_vals_val_get(section, "XC_GRID", i_val=ctrl%xc_grid)
      CALL section_vals_val_get(section, "XC_RADIAL_POINTS", i_val=ctrl%xc_nrad)
      CALL section_vals_val_get(section, "XC_ANGULAR_POINTS", i_val=ctrl%xc_nang)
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
      IF (ctrl%coulomb_head == lrlosc_head_gb .AND. ANY([(ctrl%dielectric(i, i), i=1, 3)] <= 0.0_dp)) &
         CPABORT("lrLOSC2: COULOMB_HEAD GB needs a positive DIELECTRIC")
      IF (ctrl%loc_guess == lrlosc_guess_identity) CONTINUE
   END SUBROUTINE read_control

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
      IF (err > 1.0E-3_dp) CPABORT("lrLOSC2: LO file orbitals are not a unitary rotation of the MOs")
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
