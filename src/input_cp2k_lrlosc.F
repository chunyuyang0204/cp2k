!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Input section PROPERTIES%LRLOSC for the periodic post-SCF lrLOSC2 correction
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE input_cp2k_lrlosc

   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_create,&
                                              section_type
   USE input_val_types,                 ONLY: real_t
   USE kinds,                           ONLY: dp
   USE lrlosc_types,                    ONLY: lrlosc_degen_none,&
                                              lrlosc_degen_power,&
                                              lrlosc_degen_smoothstep,&
                                              lrlosc_diel_input,&
                                              lrlosc_diel_parent_rpa,&
                                              lrlosc_guess_identity,&
                                              lrlosc_guess_random,&
                                              lrlosc_head_gb,&
                                              lrlosc_head_none,&
                                              lrlosc_gauge_ao_pivot,&
                                              lrlosc_gauge_mo_pivot,&
                                              lrlosc_gauge_none,&
                                              lrlosc_loc_joint,&
                                              lrlosc_loc_separate,&
                                              lrlosc_metric_overlap,&
                                              lrlosc_metric_shortrange,&
                                              lrlosc_xc_grid_atomic,&
                                              lrlosc_xc_grid_auto,&
                                              lrlosc_xc_grid_pw
   USE string_utilities,                ONLY: s2a
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_lrlosc'

   PUBLIC :: create_lrlosc_section

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_lrlosc_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="LRLOSC", &
                          description="Periodic post-SCF lrLOSC2 correction (rpaAllUnscreenedXC curvature, "// &
                          "PM+energy orbitalets). Requires a closed-shell insulating k-point calculation on "// &
                          "a full Monkhorst-Pack mesh (FULL_GRID T, SYMMETRY F) with every MO (ADDED_MOS -1), "// &
                          "a MIN basis (IAO reference) and an RI_AUX basis for every kind.", &
                          n_keywords=25, n_subsections=0, repeats=.FALSE.)
      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LOCALIZATION_MODE", &
                          description="Localize occupied and valence-virtual blocks separately or jointly.", &
                          usage="LOCALIZATION_MODE SEPARATE", default_i_val=lrlosc_loc_separate, &
                          enum_c_vals=s2a("SEPARATE", "JOINT"), &
                          enum_i_vals=[lrlosc_loc_separate, lrlosc_loc_joint], &
                          enum_desc=s2a("Independent occupied and VVO blocks (bulk default)", &
                                        "One occupied+VVO block"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="COMPLEMENT_PHASE", &
                          description="Per-k phase of the frozen virtual-complement LOs. MO_PIVOT makes the "// &
                          "largest parent-MO entry real positive (lib_lrLOSC; depends on the arbitrary phases "// &
                          "of the k-point MOs), AO_PIVOT the largest AO coefficient (independent of the MO gauge).", &
                          usage="COMPLEMENT_PHASE AO_PIVOT", default_i_val=lrlosc_gauge_mo_pivot, &
                          enum_c_vals=s2a("MO_PIVOT", "AO_PIVOT"), &
                          enum_i_vals=[lrlosc_gauge_mo_pivot, lrlosc_gauge_ao_pivot], &
                          enum_desc=s2a("Largest parent-MO entry (lib_lrLOSC)", "Largest AO coefficient"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MO_GAUGE", &
                          description="Phase convention imposed on the parent k-point MOs before the "// &
                          "localization. AO_PIVOT makes the largest AO coefficient of every MO real positive.", &
                          usage="MO_GAUGE AO_PIVOT", default_i_val=lrlosc_gauge_none, &
                          enum_c_vals=s2a("NONE", "AO_PIVOT"), &
                          enum_i_vals=[lrlosc_gauge_none, lrlosc_gauge_ao_pivot], &
                          enum_desc=s2a("Phases of the eigensolver", "Largest AO coefficient real positive"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INITIAL_GUESS", &
                          description="Initial rotation of the localization.", &
                          usage="INITIAL_GUESS RANDOM", default_i_val=lrlosc_guess_random, &
                          enum_c_vals=s2a("IDENTITY", "RANDOM"), &
                          enum_i_vals=[lrlosc_guess_identity, lrlosc_guess_random], &
                          enum_desc=s2a("Canonical occupied and semicanonical VVO orbitals", &
                                        "Random unitary rotation at every k point"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SEED", description="Seed of the random guess.", &
                          usage="SEED 1000", default_i_val=1000)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="MAX_ITER", description="Maximum L-BFGS iterations.", &
                          usage="MAX_ITER 50000", default_i_val=50000)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="LBFGS_MEMORY", description="L-BFGS history length.", &
                          usage="LBFGS_MEMORY 20", default_i_val=20)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GAMMA", &
                          description="Energy weight of the fluctuation objective (750 for bulk lrLOSC2-MB).", &
                          usage="GAMMA 750.0", default_r_val=750.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_SCALE", &
                          description="Energy scale E0 of the fluctuation objective [Hartree].", &
                          usage="ENERGY_SCALE 1.0", default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="ETA", description="Regulator of the two-norm objective.", &
                          usage="ETA 1.0E-9", default_r_val=1.0E-9_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_GRAD", &
                          description="Convergence threshold of the Riemannian gradient norm.", &
                          usage="EPS_GRAD 1.0E-7", default_r_val=1.0E-7_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LO_FILE_READ", &
                          description="Read localized orbitals (CP2K AO order) instead of localizing.", &
                          usage="LO_FILE_READ lo.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LO_FILE_WRITE", &
                          description="Write the localized orbitals to this file.", &
                          usage="LO_FILE_WRITE lo.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="WARM_START", &
                          description="Start the localization from the LOs of the previous lrLOSC2 call of this "// &
                          "run (MD, GEO_OPT, ...), projected onto the new active space (polar factor of "// &
                          "the overlap). The LOs then follow one minimum of the objective continuously; "// &
                          "a random start can land on another, nearly degenerate minimum with a different "// &
                          "energy. The first call uses INITIAL_GUESS. The saved LOs are those of the "// &
                          "previous call of the process (several beads or replicas share them).", &
                          usage="WARM_START T", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="WARM_START_MIN_OVERLAP", &
                          description="Fall back to INITIAL_GUESS when the smallest singular value of the "// &
                          "overlap of the previous LOs with the new active space is below this value.", &
                          usage="WARM_START_MIN_OVERLAP 0.3", default_r_val=0.3_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LO_GUESS_FILE_READ", &
                          description="Warm start of the localization from the active LOs in this file "// &
                          "(written by LO_GUESS_FILE_WRITE, possibly at another geometry).", &
                          usage="LO_GUESS_FILE_READ guess.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LO_GUESS_FILE_WRITE", &
                          description="Write the active LOs (AO coefficients, localization order) for "// &
                          "LO_GUESS_FILE_READ.", &
                          usage="LO_GUESS_FILE_WRITE guess.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KAPPA_FILE_READ", &
                          description="Read kappa_R (including the head) instead of computing it.", &
                          usage="KAPPA_FILE_READ kappa.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KAPPA_FILE_WRITE", &
                          description="Write kappa_R (including the head) to this file.", &
                          usage="KAPPA_FILE_WRITE kappa.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INCLUDE_XC", &
                          description="Add the unscreened same-spin parent XC kernel to the curvature.", &
                          usage="INCLUDE_XC T", default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCREENING", &
                          description="Screen the Coulomb curvature with the static parent RPA response.", &
                          usage="SCREENING T", default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="COULOMB_HEAD", &
                          description="Treatment of the q+G=0 Coulomb head.", &
                          usage="COULOMB_HEAD GB", default_i_val=lrlosc_head_gb, &
                          enum_c_vals=s2a("GB", "NONE"), &
                          enum_i_vals=[lrlosc_head_gb, lrlosc_head_none], &
                          enum_desc=s2a("Dielectric-screened Gygi-Baldereschi (Madelung) head", &
                                        "Omit the singular head (finite-body diagnostic)"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DIELECTRIC", &
                          description="Ion-clamped macroscopic dielectric constant (one value) or Cartesian "// &
                          "tensor (nine values) used by the GB head.", &
                          usage="DIELECTRIC 2.5", type_of_var=real_t, n_var=-1, default_r_vals=[0.0_dp])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DIELECTRIC_MODE", &
                          description="Source of the dielectric tensor of the GB head. PARENT_RPA computes "// &
                          "the ion-clamped macroscopic RPA dielectric (q -> 0, Hartree local fields "// &
                          "eliminated) from the same response energies as the curvature; in SCF 2-5 it is "// &
                          "updated with the corrected energies. All-electron (GAPW) references only.", &
                          usage="DIELECTRIC_MODE PARENT_RPA", default_i_val=lrlosc_diel_input, &
                          enum_c_vals=s2a("INPUT", "PARENT_RPA"), &
                          enum_i_vals=[lrlosc_diel_input, lrlosc_diel_parent_rpa], &
                          enum_desc=s2a("Use the DIELECTRIC keyword", &
                                        "Macroscopic RPA dielectric of the reference"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEGENERATE_RESPONSE", &
                          description="Occupation-constrained response (lib_lrLOSC degenerateResponse): "// &
                          "response that shares LO occupation is removed smoothly with weight r(s) of the "// &
                          "occupation-sharing strength s, in the curvature and the PARENT_RPA dielectric.", &
                          usage="DEGENERATE_RESPONSE SMOOTHSTEP", default_i_val=lrlosc_degen_none, &
                          enum_c_vals=s2a("NONE", "POWER", "SMOOTHSTEP"), &
                          enum_i_vals=[lrlosc_degen_none, lrlosc_degen_power, lrlosc_degen_smoothstep], &
                          enum_desc=s2a("Plain static RPA (lib degenerateResponse=False)", &
                                        "r(s) = s^p", &
                                        "r(s) = (6s^5-15s^4+10s^3)^p (lib default for degenerateResponse=True)"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEGENERATE_RESPONSE_POWER", &
                          description="Removal power p >= 1 of DEGENERATE_RESPONSE.", &
                          usage="DEGENERATE_RESPONSE_POWER 1.0", default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RI_METRIC", &
                          description="Fitting metric of the pair densities.", &
                          usage="RI_METRIC SHORTRANGE", default_i_val=lrlosc_metric_shortrange, &
                          enum_c_vals=s2a("SHORTRANGE", "OVERLAP"), &
                          enum_i_vals=[lrlosc_metric_shortrange, lrlosc_metric_overlap], &
                          enum_desc=s2a("erfc(omega r)/r (the real-space Ewald part)", "Overlap metric"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RI_OMEGA", &
                          description="Range separation omega of the erfc metric and Ewald split [1/Bohr].", &
                          usage="RI_OMEGA 0.2", default_r_val=0.2_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_RI_METRIC", &
                          description="Relative eigenvalue cutoff when inverting the RI metric M(q).", &
                          usage="EPS_RI_METRIC 1.0E-10", default_r_val=1.0E-10_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_INTEGRAL", &
                          description="Accuracy defining the range of the erfc operator.", &
                          usage="EPS_INTEGRAL 1.0E-12", default_r_val=1.0E-12_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_MEMORY", &
                          description="Memory per MPI rank for one slab of the three-centre pair projections "// &
                          "while they are built [MB]; the auxiliary basis is processed in slabs of whole atoms. "// &
                          "The stored records themselves are distributed over the ranks (or kept in STORE_DIR).", &
                          usage="MAX_MEMORY 2000", default_r_val=2000.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="STORE_DIR", &
                          description="Existing directory for the compressed three-centre records, one file "// &
                          "per MPI rank, deleted at the end. Empty: keep them in memory.", &
                          usage="STORE_DIR /work/user/job", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TIME_REVERSAL", &
                          description="Use the time-reversal gauge C(-k) = C(k)^* and store one record per "// &
                          "time-reversal pair of k pairs (a real one where the pair is its own partner).", &
                          usage="TIME_REVERSAL F", default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EIGENVALUE_FILE", &
                          description="Write the parent, first-order corrected and (SCF 0/2/3) full-H corrected "// &
                          "eigenvalues of every band and k point [eV] to this file, e.g. for densities of states.", &
                          usage="EIGENVALUE_FILE bands.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="XC_GRID", &
                          description="Quadrature of the XC curvature. AUTO selects PW for GPW and ATOMIC "// &
                          "for GAPW (all-electron) references.", &
                          usage="XC_GRID ATOMIC", default_i_val=lrlosc_xc_grid_auto, &
                          enum_c_vals=s2a("AUTO", "PW", "ATOMIC"), &
                          enum_i_vals=[lrlosc_xc_grid_auto, lrlosc_xc_grid_pw, lrlosc_xc_grid_atomic], &
                          enum_desc=s2a("PW for GPW, ATOMIC otherwise", &
                                        "CP2K plane-wave grid and SCF density (GPW only)", &
                                        "Becke-partitioned radial x Lebedev atomic grids"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="XC_RADIAL_POINTS", &
                          description="Radial points per atom of the ATOMIC XC grid.", &
                          usage="XC_RADIAL_POINTS 150", default_i_val=150)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="XC_ANGULAR_POINTS", &
                          description="Minimum number of Lebedev angular points of the ATOMIC XC grid.", &
                          usage="XC_ANGULAR_POINTS 590", default_i_val=590)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCF", &
                          description="Self-consistency of lib_lrLOSC: 0 post-SCF; 1 relax the density "// &
                          "with frozen LOs and curvature; 2 ev-lrLOSC (frozen LOs and density, curvature "// &
                          "with corrected response energies); 3 one ev step; 4 ev curvature and density "// &
                          "with frozen LOs; 5 one macro step of 4.", &
                          usage="SCF 1", default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCF_MAX_ITER", &
                          description="Maximum ev iterations (SCF 2) or macro iterations (SCF 4).", &
                          usage="SCF_MAX_ITER 10", default_i_val=10)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCF_THRESHOLD", &
                          description="Total energy change [Hartree] converging the macro loop of SCF 4.", &
                          usage="SCF_THRESHOLD 1.0E-7", default_r_val=1.0E-7_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EV_THRESHOLD", &
                          description="Largest change of a corrected orbital energy [Hartree] converging "// &
                          "the ev iterations.", &
                          usage="EV_THRESHOLD 1.0E-6", default_r_val=1.0E-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCF_EIG_THRESHOLD", &
                          description="Largest change of a corrected eigenvalue [Hartree] between macro "// &
                          "iterations of SCF 4 (together with SCF_THRESHOLD); it must stay above the "// &
                          "eigenvalue noise of the inner density SCF.", &
                          usage="SCF_EIG_THRESHOLD 1.0E-5", default_r_val=1.0E-5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INNER_MAX_ITER", &
                          description="Maximum iterations of the density SCF with frozen curvature.", &
                          usage="INNER_MAX_ITER 100", default_i_val=100)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INNER_DIIS", &
                          description="Number of Fock matrices kept by the CDIIS of the density SCF.", &
                          usage="INNER_DIIS 8", default_i_val=8)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INNER_EPS_ENERGY", &
                          description="Energy change [Hartree] converging the density SCF.", &
                          usage="INNER_EPS_ENERGY 1.0E-9", default_r_val=1.0E-9_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INNER_EPS_GRAD", &
                          description="Largest element of the orthonormal-basis commutator FPS - SPF "// &
                          "converging the density SCF.", &
                          usage="INNER_EPS_GRAD 1.0E-5", default_r_val=1.0E-5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FORCE_NEGLECT_RESPONSE", &
                          description="Nuclear forces of SCF 1 normally require LO_FILE_READ and "// &
                          "KAPPA_FILE_READ, for which they are exact. With this flag, self-localized LOs "// &
                          "and a computed curvature are also accepted: the LOs stay orthonormal (symmetric "// &
                          "orthonormalization in the new metric) but their unitary rotations and the "// &
                          "curvature response are neglected. A diagnostic only.", &
                          usage="FORCE_NEGLECT_RESPONSE T", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FROZEN_STATE_WRITE", &
                          description="Debug: write the parent MOs, energies, occupations and LO "// &
                          "coefficients after the curvature (time-reversal gauge applied).", &
                          usage="FROZEN_STATE_WRITE frozen.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FROZEN_STATE_READ", &
                          description="Debug: use the AO coefficients, energies and occupations of a "// &
                          "FROZEN_STATE_WRITE file as they are (not orthonormalized in the current metric) "// &
                          "instead of the parent state and the localization.", &
                          usage="FROZEN_STATE_READ frozen.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_KAPPA_GRADIENT", &
                          description="Debug: print K = sum g kappa_R for fixed weights g and its explicit "// &
                          "nuclear gradient at frozen coefficients (SCF 0 or 1).", &
                          usage="DEBUG_KAPPA_GRADIENT T", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_KAPPA_PART", &
                          description="Debug (with DEBUG_KAPPA_GRADIENT): 0 the full K; 1 only the 2c part "// &
                          "K = Re sum_q <A_q, M_q> + <B_q, V_q>; 2 only the 3c part K = Re sum_q <A_q, Pi_q> + "// &
                          "<B_q, R_D,q> for fixed A, B; 3 only the XC curvature part of K.", &
                          usage="DEBUG_KAPPA_PART 1", default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FROZEN_STATE_RELOCALIZE", &
                          description="Debug (with FROZEN_STATE_READ): keep the frozen MOs and energies but "// &
                          "localize them again in the current geometry.", &
                          usage="FROZEN_STATE_RELOCALIZE T", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_LOC_GRADIENT", &
                          description="Debug: print L = sum_i g_i |sum_k t_ik^H C_lo(k)_i|^2 for fixed g, t and "// &
                          "its nuclear gradient through the localization at frozen MOs (FROZEN_STATE_RELOCALIZE).", &
                          usage="DEBUG_LOC_GRADIENT T", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_PARENT_DIRECTION", &
                          description="Debug (FROZEN_STATE_READ, FROZEN_STATE_RELOCALIZE, forces): move the frozen "// &
                          "parent state to C exp(t X), eps + t d along a fixed direction and print dE/dt from the "// &
                          "parent adjoints.", &
                          usage="DEBUG_PARENT_DIRECTION T", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_PARENT_T", &
                          description="Debug: the step t of DEBUG_PARENT_DIRECTION.", &
                          usage="DEBUG_PARENT_T 1.0E-3", default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_MO_PHASE", &
                          description="Debug: multiply the parent MOs by fixed phases exp(i (1.3 n + 2.1 k)) "// &
                          "to test the dependence of the results on the MO gauge.", &
                          usage="DEBUG_MO_PHASE T", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_lrlosc_section

END MODULE input_cp2k_lrlosc
