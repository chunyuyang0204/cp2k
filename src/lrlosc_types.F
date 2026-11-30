!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Data types for the periodic post-SCF lrLOSC2 correction.
!>
!>        All k-point quantities are stored as dense, replicated arrays in the CP2K AO order and
!>        the CP2K Bloch convention phi_k,mu(r) = sum_R exp(+2 pi i k.R) chi_mu(r - R_mu - R),
!>        with atoms wrapped into the home cell as in the CP2K neighbor lists. Bloch orbital
!>        coefficients never carry a 1/Nk factor; Wannier functions are
!>        w_i(r - R) = (1/Nk) sum_k exp(-2 pi i k.R) phi_k,i(r).
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_types

   USE kinds,                           ONLY: default_path_length,&
                                              dp
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_types'

   INTEGER, PARAMETER, PUBLIC :: lrlosc_loc_separate = 1, &
                                 lrlosc_loc_joint = 2
   ! phase conventions: largest parent-MO entry (lib_lrLOSC) or largest AO coefficient
   INTEGER, PARAMETER, PUBLIC :: lrlosc_gauge_none = 0, &
                                 lrlosc_gauge_mo_pivot = 1, &
                                 lrlosc_gauge_ao_pivot = 2
   INTEGER, PARAMETER, PUBLIC :: lrlosc_guess_identity = 1, &
                                 lrlosc_guess_random = 2, &
                                 lrlosc_guess_file = 3
   INTEGER, PARAMETER, PUBLIC :: lrlosc_head_none = 0, &
                                 lrlosc_head_gb = 1
   INTEGER, PARAMETER, PUBLIC :: lrlosc_metric_shortrange = 1, &
                                 lrlosc_metric_overlap = 2
   INTEGER, PARAMETER, PUBLIC :: lrlosc_diel_input = 0, &
                                 lrlosc_diel_parent_rpa = 1
   INTEGER, PARAMETER, PUBLIC :: lrlosc_degen_none = 0, &
                                 lrlosc_degen_power = 1, &
                                 lrlosc_degen_smoothstep = 2
   INTEGER, PARAMETER, PUBLIC :: lrlosc_xc_grid_auto = 0, &
                                 lrlosc_xc_grid_pw = 1, &
                                 lrlosc_xc_grid_atomic = 2

   ! **************************************************************************************************
   !> \brief Input parameters
   ! **************************************************************************************************
   TYPE, PUBLIC :: lrlosc_control_type
      ! localization
      INTEGER                                     :: loc_mode = lrlosc_loc_separate
      INTEGER                                     :: loc_guess = lrlosc_guess_random
      INTEGER                                     :: loc_seed = 1000
      INTEGER                                     :: loc_max_iter = 50000
      INTEGER                                     :: loc_lbfgs_memory = 20
      REAL(KIND=dp)                               :: loc_gamma = 750.0_dp
      REAL(KIND=dp)                               :: loc_energy_scale = 1.0_dp
      REAL(KIND=dp)                               :: loc_eta = 1.0E-9_dp
      REAL(KIND=dp)                               :: loc_eps_grad = 1.0E-7_dp
      CHARACTER(LEN=default_path_length)          :: lo_file_read = ""
      CHARACTER(LEN=default_path_length)          :: lo_file_write = ""
      ! warm start of the localization: previous LOs of this run, or a guess file
      LOGICAL                                     :: warm_start = .FALSE.
      REAL(KIND=dp)                               :: warm_min_overlap = 0.3_dp
      CHARACTER(LEN=default_path_length)          :: lo_guess_read = "", lo_guess_write = ""
      ! curvature
      LOGICAL                                     :: include_xc = .TRUE.
      LOGICAL                                     :: screening = .TRUE.
      INTEGER                                     :: coulomb_head = lrlosc_head_gb
      REAL(KIND=dp), DIMENSION(3, 3)              :: dielectric = 0.0_dp
      ! DIELECTRIC PARENT_RPA: macroscopic RPA dielectric of the current response energies
      INTEGER                                     :: dielectric_mode = lrlosc_diel_input
      ! occupation-constrained response (lib_lrLOSC degenerateResponse)
      INTEGER                                     :: degen_response = lrlosc_degen_none
      REAL(KIND=dp)                               :: degen_power = 1.0_dp
      INTEGER                                     :: ri_metric = lrlosc_metric_shortrange
      REAL(KIND=dp)                               :: ri_omega = 0.2_dp
      REAL(KIND=dp)                               :: eps_ri_metric = 1.0E-10_dp
      REAL(KIND=dp)                               :: eps_coulomb = 1.0E-10_dp
      REAL(KIND=dp)                               :: eps_integral = 1.0E-12_dp
      ! memory per rank for the three-centre projections [MB] and the number of q groups (0 = auto)
      REAL(KIND=dp)                               :: max_memory = 2000.0_dp
      ! time-reversal storage of the 3c records, their directory ("" = memory), DOS eigenvalue file
      LOGICAL                                     :: time_reversal = .TRUE.
      CHARACTER(LEN=default_path_length)          :: store_dir = ""
      CHARACTER(LEN=default_path_length)          :: eig_file = ""
      ! quadrature of the XC curvature
      INTEGER                                     :: xc_grid = lrlosc_xc_grid_auto
      INTEGER                                     :: xc_nrad = 150, xc_nang = 590
      CHARACTER(LEN=default_path_length)          :: kappa_file_write = ""
      CHARACTER(LEN=default_path_length)          :: kappa_file_read = ""
      ! self-consistency (lib_lrLOSC scf modes): 0 post-SCF, 1 density with frozen kappa,
      ! 2 ev (response energies), 3 one-shot ev, 4 ev + density, 5 one-shot of 4
      INTEGER                                     :: scf_mode = 0
      INTEGER                                     :: scf_max_iter = 10
      REAL(KIND=dp)                               :: scf_threshold = 1.0E-7_dp
      REAL(KIND=dp)                               :: ev_threshold = 1.0E-6_dp
      REAL(KIND=dp)                               :: macro_eig_threshold = 1.0E-5_dp
      INTEGER                                     :: inner_max_iter = 100
      INTEGER                                     :: inner_ndiis = 8
      REAL(KIND=dp)                               :: inner_eps_energy = 1.0E-9_dp
      REAL(KIND=dp)                               :: inner_eps_grad = 1.0E-5_dp
      ! nuclear forces: keep only the explicit terms of self-localized LOs / computed curvature
      LOGICAL                                     :: force_neglect_response = .FALSE.
      ! debug: frozen MO/LO coefficients (no orthonormalization) and the curvature gradient check
      CHARACTER(LEN=default_path_length)          :: frozen_state_write = "", frozen_state_read = ""
      LOGICAL                                     :: debug_kappa_gradient = .FALSE.
      INTEGER                                     :: debug_kappa_part = 0
      ! debug: localize the frozen MOs again (FROZEN_STATE_READ) and check the localization adjoint
      LOGICAL                                     :: frozen_relocalize = .FALSE., debug_loc_gradient = .FALSE.
      ! debug: multiply the parent MOs by fixed phases exp(i (1.3 n + 2.1 k)) (MO-gauge dependence)
      LOGICAL                                     :: debug_mo_phase = .FALSE.
      ! per-k phase of the frozen-complement LOs; gauge of the parent MOs (MO_GAUGE)
      INTEGER                                     :: complement_phase = lrlosc_gauge_mo_pivot
      INTEGER                                     :: mo_gauge = lrlosc_gauge_none
      ! debug: parent state C exp(t X), eps + t d along a fixed direction (with FROZEN_STATE_READ)
      LOGICAL                                     :: debug_parent_direction = .FALSE.
      REAL(KIND=dp)                               :: debug_parent_t = 0.0_dp
   END TYPE lrlosc_control_type

   ! **************************************************************************************************
   !> \brief Replicated k-point data of the converged parent calculation
   ! **************************************************************************************************
   TYPE, PUBLIC :: lrlosc_kp_type
      INTEGER                                     :: nk = 0, nao = 0, nmo = 0, nocc = 0, natom = 0
      INTEGER, DIMENSION(3)                       :: mesh = 0
      INTEGER                                     :: gamma_q = 0
      ! fractional k points (3, nk) and weights (nk)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: xkp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)    :: wkp
      ! Gamma-centered q mesh = BvK difference mesh (3, nk); qpk(ik, iq) = index of k+q
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: xq
      INTEGER, ALLOCATABLE, DIMENSION(:, :)       :: kpq
      ! centered BvK lattice vectors (3, nk); rvec(:, ir) == 0 for ir == home_r
      INTEGER, ALLOCATABLE, DIMENSION(:, :)       :: rvec
      INTEGER                                     :: home_r = 0
      ! AO overlap S(k) (nao, nao, nk), MO coefficients C(k) (nao, nmo, nk)
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :) :: s, c
      ! eigenvalues and occupations (nmo, nk), restricted occupations in [0, 2]
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: eps, occ
      ! wrapped atomic positions (3, natom) and atom of each AO (nao)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: ratom
      INTEGER, ALLOCATABLE, DIMENSION(:)          :: ao_atom
      REAL(KIND=dp), DIMENSION(3, 3)              :: hmat = 0.0_dp
      REAL(KIND=dp)                               :: volume = 0.0_dp
   END TYPE lrlosc_kp_type

   ! **************************************************************************************************
   !> \brief Localized orbitals: C_lo(k) = C(k) full(k), lo2co(k) = full(k)^H, C(k) = C_lo(k) lo2co(k)
   ! **************************************************************************************************
   TYPE, PUBLIC :: lrlosc_lo_type
      INTEGER                                     :: nlo = 0, n_active = 0, n_occ = 0, n_vvo = 0
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :) :: c_lo, lo2co
      ! LO_FILE_READ: the coefficients of the file, C_lo = c_ref (c_ref^H S c_ref)^-1/2 for nmo = nao
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :) :: c_ref
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)    :: mean_energy
      ! self-localized LOs: column j of C_lo is unsorted column order(j) of C [B U | frozen]
      INTEGER, ALLOCATABLE, DIMENSION(:)          :: order
      ! the parent MOs the localization used and the unsorted full(k) (later MO gauge changes keep them)
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :) :: loc_c, loc_full
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: loc_eps
      REAL(KIND=dp)                               :: objective_occ = 0.0_dp, objective_vir = 0.0_dp
   END TYPE lrlosc_lo_type

   ! **************************************************************************************************
   !> \brief Curvature results. kappa_q is unweighted, kappa_r includes the Coulomb head.
   ! **************************************************************************************************
   TYPE, PUBLIC :: lrlosc_kappa_type
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :) :: bare_q, coulomb_q, xc_q, kappa_q
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)    :: kappa_r
      REAL(KIND=dp)                               :: head_bare = 0.0_dp, head_screened = 0.0_dp
      ! dielectric tensor of the Gygi-Baldereschi head (input or parent RPA)
      REAL(KIND=dp), DIMENSION(3, 3)              :: dielectric = 0.0_dp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)    :: charges
   END TYPE lrlosc_kappa_type

   PUBLIC :: lrlosc_kp_release, lrlosc_lo_release, lrlosc_kappa_release

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param kp ...
! **************************************************************************************************
   SUBROUTINE lrlosc_kp_release(kp)
      TYPE(lrlosc_kp_type), INTENT(INOUT)                :: kp

      IF (ALLOCATED(kp%xkp)) DEALLOCATE (kp%xkp)
      IF (ALLOCATED(kp%wkp)) DEALLOCATE (kp%wkp)
      IF (ALLOCATED(kp%xq)) DEALLOCATE (kp%xq)
      IF (ALLOCATED(kp%kpq)) DEALLOCATE (kp%kpq)
      IF (ALLOCATED(kp%rvec)) DEALLOCATE (kp%rvec)
      IF (ALLOCATED(kp%s)) DEALLOCATE (kp%s)
      IF (ALLOCATED(kp%c)) DEALLOCATE (kp%c)
      IF (ALLOCATED(kp%eps)) DEALLOCATE (kp%eps)
      IF (ALLOCATED(kp%occ)) DEALLOCATE (kp%occ)
      IF (ALLOCATED(kp%ratom)) DEALLOCATE (kp%ratom)
      IF (ALLOCATED(kp%ao_atom)) DEALLOCATE (kp%ao_atom)
   END SUBROUTINE lrlosc_kp_release

! **************************************************************************************************
!> \brief ...
!> \param lo ...
! **************************************************************************************************
   SUBROUTINE lrlosc_lo_release(lo)
      TYPE(lrlosc_lo_type), INTENT(INOUT)                :: lo

      IF (ALLOCATED(lo%c_lo)) DEALLOCATE (lo%c_lo)
      IF (ALLOCATED(lo%lo2co)) DEALLOCATE (lo%lo2co)
      IF (ALLOCATED(lo%c_ref)) DEALLOCATE (lo%c_ref)
      IF (ALLOCATED(lo%mean_energy)) DEALLOCATE (lo%mean_energy)
      IF (ALLOCATED(lo%order)) DEALLOCATE (lo%order)
      IF (ALLOCATED(lo%loc_c)) DEALLOCATE (lo%loc_c)
      IF (ALLOCATED(lo%loc_full)) DEALLOCATE (lo%loc_full)
      IF (ALLOCATED(lo%loc_eps)) DEALLOCATE (lo%loc_eps)
   END SUBROUTINE lrlosc_lo_release

! **************************************************************************************************
!> \brief ...
!> \param kappa ...
! **************************************************************************************************
   SUBROUTINE lrlosc_kappa_release(kappa)
      TYPE(lrlosc_kappa_type), INTENT(INOUT)             :: kappa

      IF (ALLOCATED(kappa%bare_q)) DEALLOCATE (kappa%bare_q)
      IF (ALLOCATED(kappa%coulomb_q)) DEALLOCATE (kappa%coulomb_q)
      IF (ALLOCATED(kappa%xc_q)) DEALLOCATE (kappa%xc_q)
      IF (ALLOCATED(kappa%kappa_q)) DEALLOCATE (kappa%kappa_q)
      IF (ALLOCATED(kappa%kappa_r)) DEALLOCATE (kappa%kappa_r)
      IF (ALLOCATED(kappa%charges)) DEALLOCATE (kappa%charges)
   END SUBROUTINE lrlosc_kappa_release

END MODULE lrlosc_types
