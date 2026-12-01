!>\file mpas_smoke_wrapper.F90
!! This file is MPAS Smoke wrapper
!! Haiqin.Li@noaa.gov 09/2024

module mpas_smoke_wrapper

   use mpas_kind_types
   use mpas_pool_routines
   use mpas_constants,        only: cp
   use mpas_timer, only : mpas_timer_start, mpas_timer_stop
   use mpas_smoke_config
   use mpas_smoke_init 
   use module_plumerise,      only : ebu_driver
   use module_fire_emissions  
   use module_anthro_emissions
   use module_add_emiss_burn, only : add_emis_burn
   use dep_dry_simple_mod,    only : dry_dep_driver_simple
   use dep_dry_mod_emerson,   only : dry_dep_driver_emerson, particle_settling_wrapper
   use dep_dry_mod_wesley,    only : calc_gas_dep_vel
   use dep_data_mod,          only : aero_dry_dep_init, aero_wet_dep_init, gas_dry_dep_init
   use rad_data_mod,          only : aero_rad_init
   use module_wetdep_ls,      only : wetdep_ls
   use dust_fengsha_mod,      only : gocart_dust_fengsha_driver
   use dust_gocart_simple_mod,only : gocart_dust_simple_driver
   use pollen_mod,            only : pollen_driver
   use module_anthro_emissions
   use module_anthro_pt_emissions
   use module_rwc_emissions
   use module_tactic_sna
   use ssalt_mod
   use module_smoke_diagnostics
   use module_data_rrtmgaeropt
   use module_hab_emissions,  only : hab_bacteria_driver
   use module_lightning_driver
   use module_simple_soa, only : simple_soa, simple_soa_voc
   use module_mp_aero_emissions

   implicit none

   private

   public :: mpas_smoke_driver

contains

    subroutine mpas_smoke_driver(                                                            &
           configs, num_chem              , chemistry_start             , chem           ,   &
           config_extra_chemical_tracers,                                                    &
           kanthro    , kbio, kfire, kvol, num_soil_types,                                   &
           config_ultrafine, config_coarse,                                                  &
           index_smoke_ultrafine , index_smoke_fine            , index_smoke_coarse,         &
           index_soa, index_bbsoa, index_antsoa, index_bbvoc, index_antvoc, index_biovoc,    &
           index_biosoa,  config_soa_scheme,                                                 &
           index_bc, index_oc, index_brc,                                                    &
           index_dust_ultrafine  , index_dust_fine             , index_dust_coarse,          &
           index_ssalt_fine      , index_ssalt_coarse          ,                             &
           index_polp_tree       , index_polp_grass            , index_polp_weed,            &
           index_polp_all        , index_pols_all              ,                             &
           index_pols_tree       , index_pols_grass            , index_pols_weed,            &
           index_ISOP            , index_TERP                  , index_SESQ,                 &
           index_unspc_ultrafine , index_unspc_fine            , index_unspc_coarse,         &
           index_no3_a_fine      , index_so4_a_fine            , index_nh4_a_fine,           &
           index_nh3             , index_so2                   , index_ch4,                  &
           index_co              , index_nox                   , index_bact_fine,            &
           e_ant_pt_in        , num_e_ant_pt_in          , num_anthro_pt,                    &
           e_ant_stack_groups_in , num_e_ant_stack_groups_in   ,                             &
           index_STKHT, index_STKDM, index_STKTK, index_STKVE,                               &
           ant_pt_local_cell_idx, ant_pt_rank,  myrank,                                      &
           index_e_bb_in_smoke_ultrafine, index_e_bb_in_smoke_fine, index_e_bb_in_smoke_coarse, &
           index_e_bb_in_co, index_e_bb_in_nh3, index_e_bb_in_ch4,                           &
           index_e_bb_in_nox, index_e_bb_in_so2, index_e_bb_in_voc,                          &
           index_e_bb_in_bc, index_e_bb_in_oc,                                               &
           num_bb_pt, bb_pt_local_cell_idx, bb_pt_rank,                                      & 
           index_e_ant_in_unspc_ultrafine, index_e_ant_in_unspc_fine, index_e_ant_in_unspc_coarse,  &
           index_e_ant_in_smoke_ultrafine,index_e_ant_in_smoke_fine, index_e_ant_in_smoke_coarse,   &
           index_e_ant_in_no3_a_fine, index_e_ant_in_so4_a_fine, &
           index_e_ant_in_nh4_a_fine, index_e_ant_in_so2, &
           index_e_ant_in_nh3, index_e_ant_in_ch4,                                           &
           index_e_ant_in_co, index_e_ant_in_nox, index_e_ant_in_voc,                        &
           index_e_ant_in_bc, index_e_ant_in_oc,                                             &
           index_e_ant_pt_in_unspc_ultrafine, index_e_ant_pt_in_unspc_fine, index_e_ant_pt_in_unspc_coarse,  &
           index_e_ant_pt_in_smoke_ultrafine,index_e_ant_pt_in_smoke_fine, index_e_ant_pt_in_smoke_coarse,   &
           index_e_ant_pt_in_no3_a_fine, index_e_ant_pt_in_so4_a_fine, &
           index_e_ant_pt_in_nh4_a_fine, index_e_ant_pt_in_so2, &
           index_e_ant_pt_in_nh3, index_e_ant_pt_in_ch4,                                     &
           index_e_ant_pt_in_co, index_e_ant_pt_in_nox, index_e_ant_pt_in_voc,               &
           index_e_ant_pt_in_bc, index_e_ant_pt_in_oc,                                       &
           index_e_bio_in_polp_tree, index_e_bio_in_polp_grass, index_e_bio_in_polp_weed,    &
           index_e_bio_in_ISOP, index_e_bio_in_TERP, index_e_bio_in_SESQ,                    &
           index_e_vol_in_vash_fine, index_e_vol_in_vash_coarse,                             &
           index_e_bb_out_smoke_ultrafine, index_e_bb_out_smoke_fine, index_e_bb_out_smoke_coarse, & 
           index_e_bb_out_nox, index_e_bb_out_ch4,index_e_bb_out_co,                         &
           index_e_bb_out_so2,index_e_bb_out_nh3,index_e_bb_out_voc,                         &
           index_e_bb_out_bc, index_e_bb_out_oc,                                             &
           index_e_ant_out_unspc_ultrafine, index_e_ant_out_unspc_fine, index_e_ant_out_unspc_coarse,   &
           index_e_ant_out_smoke_ultrafine, index_e_ant_out_smoke_fine, index_e_ant_out_smoke_coarse,   &
           index_e_ant_out_no3_a_fine, index_e_ant_out_so4_a_fine, &
           index_e_ant_out_nh4_a_fine, index_e_ant_out_so2, &
           index_e_ant_out_nh3, index_e_ant_out_ch4, &
           index_e_ant_out_co, index_e_ant_out_nox, index_e_ant_out_voc,                     &
           index_e_ant_out_bc, index_e_ant_out_oc,                                           &
           index_e_bio_out_polp_tree, index_e_bio_out_polp_grass, index_e_bio_out_polp_weed, &
           index_e_bio_out_ISOP, index_e_bio_out_TERP, index_e_bio_out_SESQ,                 &
           index_e_vol_out_vash_fine,  index_e_vol_out_vash_coarse,                          &
           index_e_dust_out_dust_ultrafine, index_e_dust_out_dust_fine, index_e_dust_out_dust_coarse,  &
           index_e_ss_out_ssalt_fine, index_e_ss_out_ssalt_coarse,                           &
           frp_in                , frp_out,    fre_in, fre_out, hwp,  coef_bb_dc          ,  &
           totprcp_prev24        , hwp_avg     , frp_avg,    fre_avg, fire_end_hr,           &
           nblocks               , EFs_map,                                                  &
           eco_id, efs_smold, efs_flam, efs_rsmold,fmc_avg,                                  &
           hfx_bb                , qfx_bb         ,  frac_grid_burned    ,                   &
           min_bb_plume          , max_bb_plume,  max_rwc_plume,                             &
           sandfrac_in           , clayfrac_in    , uthres_in, rdrag_in, ssm_in, erod_in,    &
           e_ant_in, e_bb_in, e_bio_in, e_vol_in,                                            &
           e_ant_out, e_bb_out, e_bio_out, e_dust_out, e_ss_out, e_vol_out,                  &
           num_e_ant_in, num_e_bb_in, num_e_bio_in, num_e_vol_in,                            &
           num_e_ant_out, num_e_bb_out, num_e_bio_out,                                       &
           num_e_dust_out, num_e_ss_out, num_e_vol_out   , drydep_flux           ,           &
           ddvel                 , wetdep_resolved       , tend_chem_settle      ,           &
           do_mpas_smoke         , do_mpas_dust          , do_mpas_pollen        ,           &
           do_mpas_anthro        , do_mpas_ssalt         , do_mpas_volc          ,           &
           do_mpas_sna           , do_mpas_soa           , do_mpas_methane       ,           &
           do_mpas_hab           , do_mpas_carbon_aero   ,                                   &
           do_mpas_rwc           , do_mpas_anthro_pt     ,                                   &
           calc_bb_emis_online   , bb_beta               , EBB                  ,            & !JR added EBB
           hwp_method            , hwp_alpha             , wetdep_ls_opt        ,            &
           wetdep_ls_alpha       , plumerise_opt         , plume_wind_eff       ,            &
           plume_alpha           , bb_emis_scale_factor, ebb_dcycle             ,            &
           drydep_opt            , pm_settling           , add_fire_heat_flux   ,            &
           add_fire_moist_flux   , plumerisefire_frq     , bb_qv_scale_factor   ,            &
           dust_opt              ,                                                           &
           dust_alpha            , dust_gamma            , dust_drylimit_factor ,            &
           dust_moist_correction ,                                                           &
           ic_flashcount, ic_flashrate, cg_flashcount, cg_flashrate, lpi,                    &
           num_pols_per_polp     , pollen_emis_scale_factor,                                 &
           tree_pollen_emis_scale_factor, grass_pollen_emis_scale_factor        ,            &
           weed_pollen_emis_scale_factor,                                                    &
           bact_water_conc,                                                                  &   
           config_convection_scheme, config_microp_scheme,                                   &
           do_pollen_lightning_rupture, do_pollen_rh_rupture,                                &
           config_lightning_option, &
           lightning_dt, &
           lightning_start_seconds, &
           flashrate_factor, &
           iccg_method, &
           iccg_prescribed_num, &
           iccg_prescribed_den, &
           lightning_cellcount_method, &
           lightning_cldtop_adjustment, &
           anthro_emis_scale_factor, anthro_pt_emis_scale_factor,                            &
           bb_input_prevh        , rwc_emis_scale_factor, plumerise_opt_rwc     ,            &
           RWC_denominator       , RWC_annual_sum       ,                                    &
           RWC_annual_sum_smoke_fine, RWC_annual_sum_smoke_coarse,                           &
           RWC_annual_sum_unspc_fine, RWC_annual_sum_unspc_coarse,                           &
           nwfa                  , nifa                 ,  vis                  ,            &
           qc_vis, qr_vis, qi_vis, qs_vis, qg_vis, blcldw_vis, blcldi_vis,                   &
           hno3_bkgd             , coszen                , config_mie_aod_opt   ,mie_frq,    &
           aod3d_smoke, aod3d   , aod3d_simple,&
           tauaer_lw_p           , tauaer_sw_p           , ssaaer_sw_p          , asyaer_sw_p,&
           ktau                  , dt                    , radt                 ,dxcell      ,&
           area                  , ter                   , xice                 ,            &
           xland                 , u10                   , v10                  ,            &
           ust                   , xlat                  , xlong                ,            &
           tskin                 , pblh                  , t2m                  ,            &
           p8w                   , dz8w                  , z_at_w               ,            &
           p_phy                 , t_phy                 , u_phy                ,            &
           v_phy                 , qv                    , vvel                 ,            &
           pi_phy                , rho_phy               , kpbl                 ,            &
           nsoil                 , smois                 , tslb                 ,            &
           ivgtyp                , isltyp                , nlcat                ,            &
           swdown                , z0                    , snowh                ,            &
           julian                , rmol                  , raincv               ,            &
           rainncv               , dpt2m                 , znt                  ,            &
           mavail                , g                     ,                                   &
           landusef              , cldfrac               , ktop_deep            ,            &
           refl10cm              ,                                                           &
           nwfa2d                , nifa2d                , config_mp_aero_emission  ,        &
           cp                    , rd                    , gmt                  ,            &
           ids       , ide       , jds       , jde       , kds       , kde      ,            &
           ims       , ime       , jms       , jme       , kms       , kme      ,            &
           its       , ite       , jts       , jte       , kts       , kte                   &
                                                                                             )
    implicit none

! intent arguments:
! array indexes
    TYPE(mpas_pool_type), INTENT(IN) :: configs
    integer, intent(in) :: config_mie_aod_opt
    integer, intent(in) :: config_soa_scheme
    integer,intent(in):: ids,ide,jds,jde,kds,kde,        &
                         ims,ime,jms,jme,kms,kme,        &
                         its,ite,jts,jte,kts,kte
! Timestep, day, constants
    real(RKIND),intent(in):: dt, julian, g, cp, rd, gmt, radt
! Time step #
    integer,intent(in):: ktau
    integer,intent(in)::nblocks
! Dimensions and indexes
    integer,intent(in):: nsoil, nlcat, num_chem, chemistry_start
    integer,intent(in):: kanthro, kbio, kfire, kvol
    integer,intent(in):: num_soil_types
    integer,intent(in):: num_e_ant_in,  num_e_bb_in,  num_e_bio_in,  num_e_vol_in
    integer,intent(in):: num_e_ant_out, num_e_bb_out, num_e_bio_out, num_e_dust_out, num_e_ss_out, num_e_vol_out
    integer,intent(in):: num_e_ant_pt_in, num_anthro_pt, num_e_ant_stack_groups_in, num_bb_pt
! INLN PTEGU
    integer,intent(in),dimension(1:num_anthro_pt),optional :: ant_pt_local_cell_idx, ant_pt_rank
    integer,intent(in) :: myrank
! INLN Fire
    integer,intent(in),dimension(1:num_bb_pt),optional :: bb_pt_local_cell_idx, bb_pt_rank
! 2D mesh arguments
    real(RKIND),intent(in), dimension(ims:ime, jms:jme)             :: xlat, xlong, dxcell, area, xland, xice, ter   ! grid
! 2D Met input
    integer,intent(in), dimension(ims:ime, jms:jme)                :: isltyp, ivgtyp ! domainant soil, vegetation type
    integer,intent(in), dimension(ims:ime, jms:jme)                :: kpbl          ! k-index of PBLH
    integer,intent(in), dimension(ims:ime, jms:jme),optional       :: ktop_deep
    real(RKIND),intent(in), dimension(ims:ime, jms:jme)            :: u10, v10      ! 10-m winds
    real(RKIND),intent(in), dimension(ims:ime, jms:jme)            :: tskin, t2m, dpt2m            ! temperature
    real(RKIND),intent(in), dimension(ims:ime, jms:jme)            :: pblh              ! PBL height [m]
    real(RKIND),intent(in), dimension(ims:ime, jms:jme)            :: swdown, z0, snowh, znt
    real(RKIND),intent(in), dimension(ims:ime, jms:jme)            :: coszen
    real(RKIND),intent(in), dimension(ims:ime, jms:jme)            :: raincv, rainncv, mavail                    
    real(RKIND),intent(inout), dimension(ims:ime, jms:jme)         :: rmol, ust
    real(RKIND),intent(inout), dimension(ims:ime, jms:jme),optional:: nwfa2d, nifa2d
! 2D Fire Input
    real(RKIND),intent(in), dimension(ims:ime, jms:jme), optional  :: totprcp_prev24, fire_end_hr,fmc_avg,     &
                                                                          efs_smold, efs_flam, efs_rsmold
    integer,intent(in), dimension(ims:ime,jms:jme),optional        :: eco_id
    real(RKIND),intent(in),dimension(1:num_bb_pt),optional         :: frp_in, fre_in      ! Fire input
! 2D + Time Fire Input
    real(RKIND),intent(in), dimension(ims:ime, jms:jme, nblocks),        &
                                                   optional        :: hwp_avg
! 1D + Time Fire Input
    real(RKIND),intent(in), dimension(1:num_bb_pt, nblocks), &
                                                   optional        :: fre_avg, frp_avg
! 2D HAB Input
    real(RKIND),intent(in), dimension(ims:ime, jms:jme),optional   :: bact_water_conc
! Residential Wood burning
    real(RKIND),intent(in), dimension(ims:ime, jms:jme),optional   :: RWC_denominator, &
                                                                       RWC_annual_sum,                        &
                                                                       RWC_annual_sum_smoke_fine, RWC_annual_sum_smoke_coarse, &
                                                                       RWC_annual_sum_unspc_fine, RWC_annual_sum_unspc_coarse
! 3D Met input 
    real(RKIND),intent(in), dimension(ims:ime, kms:kme, jms:jme)   :: p8w,    dz8w,    z_at_w, cldfrac,   &
                                                                       p_phy,  t_phy,   u_phy,  v_phy,     &
                                                                       pi_phy, rho_phy, vvel  
    real(RKIND),intent(inout),dimension(ims:ime, kms:kme, jms:jme),optional  :: nifa, nwfa, hno3_bkgd 
! 3D (2D + first 3 levels) for visibility calculations
    real(RKIND),intent(in),dimension(ims:ime,kms:kme,jms:jme),optional :: qc_vis, qr_vis, qi_vis, qs_vis, qg_vis, blcldw_vis, blcldi_vis
! 3D emission input
    real(RKIND),intent(in), dimension(ims:ime,1:kanthro,jms:jme,1:num_e_ant_in),optional :: e_ant_in
    real(RKIND),intent(in), dimension(1:num_bb_pt,1:kfire,1:num_e_bb_in),optional  :: e_bb_in
    real(RKIND),intent(in), dimension(ims:ime,1:kbio,jms:jme,1:num_e_bio_in),optional  :: e_bio_in
    real(RKIND),intent(in), dimension(ims:ime,1:kvol,jms:jme,1:num_e_vol_in),optional  :: e_vol_in
    real(RKIND),intent(in), dimension(25,1:num_anthro_pt,1:num_e_ant_pt_in),optional    :: e_ant_pt_in
    real(RKIND),intent(in), dimension(1:num_anthro_pt,1:num_e_ant_stack_groups_in),optional:: e_ant_stack_groups_in
! JLS - TODO, if we update QV via moist flux, we will need to update the scalar in the driver
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme),optional           :: qv
    real(RKIND),intent(in), dimension(ims:ime,1:nsoil, jms:jme)   ,optional            :: smois, tslb
    real(RKIND),intent(in), dimension(ims:ime,1:nlcat, jms:jme)  ,optional             :: landusef
! Minsu Choi, For inline bb emission with plume rise    
    real(RKIND), dimension(1:num_bb_pt,1:kfire,num_e_bb_in) :: ebu_plume_in
! Chemistry indexes into MPAS scalar array
    integer, intent(in),optional :: &
                           index_smoke_ultrafine, index_smoke_fine, index_smoke_coarse,&
                           index_soa, index_bbsoa, index_antsoa, index_bbvoc, index_antvoc, &
                           index_biovoc, index_biosoa, &
                           index_dust_ultrafine, index_dust_fine,  index_dust_coarse,               &
                           index_polp_tree,  index_polp_grass,   index_polp_weed,   &
                           index_pols_tree,  index_pols_grass,   index_pols_weed,   &
                           index_pols_all,   index_polp_all,                        &
                           index_ISOP, index_TERP, index_SESQ,                      &
                           index_unspc_ultrafine, index_unspc_fine, index_unspc_coarse,  &
                           index_ssalt_fine, index_ssalt_coarse,                    &
                           index_so4_a_fine, index_no3_a_fine, index_nh4_a_fine,    &
                           index_so2, index_nh3, index_ch4,                         &
                           index_co,  index_nox, index_bact_fine,                   &
                           index_bc, index_oc, index_brc   
    integer, intent(in),optional :: &
                           index_e_bb_in_smoke_ultrafine, index_e_bb_in_smoke_fine, index_e_bb_in_smoke_coarse, &
                           index_e_bb_in_co, index_e_bb_in_ch4, index_e_bb_in_nox, &
                           index_e_bb_in_so2, index_e_bb_in_nh3, index_e_bb_in_voc, &
                           index_e_bb_in_bc, index_e_bb_in_oc
    integer, intent(in),optional :: &
                           index_e_ant_in_unspc_ultrafine, index_e_ant_in_unspc_fine, index_e_ant_in_unspc_coarse, &
                           index_e_ant_in_smoke_ultrafine, index_e_ant_in_smoke_fine, index_e_ant_in_smoke_coarse, &
                           index_e_ant_in_no3_a_fine, index_e_ant_in_so4_a_fine, &
                           index_e_ant_in_nh4_a_fine, index_e_ant_in_so2, &
                           index_e_ant_in_nh3, index_e_ant_in_ch4,    &
                           index_e_ant_in_co,  index_e_ant_in_nox,    &
                           index_e_ant_in_voc, &
                           index_e_ant_in_bc, index_e_ant_in_oc
    integer, intent(in),optional :: &
                           index_e_ant_pt_in_unspc_ultrafine, index_e_ant_pt_in_unspc_fine, index_e_ant_pt_in_unspc_coarse, &
                           index_e_ant_pt_in_smoke_ultrafine, index_e_ant_pt_in_smoke_fine, index_e_ant_pt_in_smoke_coarse, &
                           index_e_ant_pt_in_no3_a_fine, index_e_ant_pt_in_so4_a_fine, &
                           index_e_ant_pt_in_nh4_a_fine, index_e_ant_pt_in_so2, &
                           index_e_ant_pt_in_nh3, index_e_ant_pt_in_ch4,    &
                           index_e_ant_pt_in_co,  index_e_ant_pt_in_nox,    &
                           index_e_ant_pt_in_voc, &
                           index_e_ant_pt_in_bc, index_e_ant_pt_in_oc
   integer, intent(in),optional :: &
                           index_e_bio_in_polp_tree, index_e_bio_in_polp_grass, index_e_bio_in_polp_weed, &
                           index_e_vol_in_vash_fine,  index_e_vol_in_vash_coarse, &
                           index_e_bio_in_ISOP, index_e_bio_in_TERP, index_e_bio_in_SESQ
   integer, intent(in),optional :: &
                           index_e_bb_out_smoke_ultrafine, index_e_bb_out_smoke_fine, index_e_bb_out_smoke_coarse, &
                           index_e_bb_out_ch4, index_e_bb_out_co, index_e_bb_out_nox, index_e_bb_out_nh3, index_e_bb_out_so2, &
                           index_e_bb_out_voc, index_e_bb_out_bc, index_e_bb_out_oc
   integer, intent(in),optional :: &
                           index_e_ant_out_unspc_ultrafine, index_e_ant_out_unspc_fine, index_e_ant_out_unspc_coarse, &
                           index_e_ant_out_smoke_ultrafine, index_e_ant_out_smoke_fine, index_e_ant_out_smoke_coarse, &
                           index_e_ant_out_no3_a_fine, index_e_ant_out_so4_a_fine, &
                           index_e_ant_out_nh4_a_fine, index_e_ant_out_so2, &
                           index_e_ant_out_nh3, index_e_ant_out_ch4, &
                           index_e_ant_out_co, index_e_ant_out_nox, &
                           index_e_ant_out_voc,                     & 
                           index_e_ant_out_bc, index_e_ant_out_oc
   integer, intent(in),optional :: &
                           index_e_bio_out_polp_tree, index_e_bio_out_polp_grass, index_e_bio_out_polp_weed, &
                           index_e_vol_out_vash_fine,  index_e_vol_out_vash_coarse, &
                           index_e_dust_out_dust_ultrafine, index_e_dust_out_dust_fine, index_e_dust_out_dust_coarse, &
                           index_e_ss_out_ssalt_fine, index_e_ss_out_ssalt_coarse, &
                           index_e_bio_out_ISOP, index_e_bio_out_TERP, index_e_bio_out_SESQ
    integer, intent(in),optional ::  index_STKHT, index_STKDM, index_STKTK, index_STKVE
! 2D dust input arrays 
    real(RKIND),intent(in), dimension(ims:ime, jms:jme),optional  :: sandfrac_in, clayfrac_in, uthres_in, &        ! dust (FENGSHA) input
                                                                     rdrag_in, ssm_in ! dust (FENGSHA) input
! 3D dust input arrays
    real(RKIND),intent(in), dimension(ims:ime, 1:num_soil_types, jms:jme),optional  :: erod_in ! dust (GOCART Simple) input
! 2D input/output arrays
    real(RKIND),intent(inout),dimension(ims:ime, jms:jme),optional :: frp_out, fre_out, EFs_map
    real(RKIND),intent(inout),dimension(ims:ime, jms:jme),optional :: hwp, coef_bb_dc
    real(RKIND),intent(inout),dimension(ims:ime, jms:jme),optional :: hfx_bb, qfx_bb, frac_grid_burned
    integer,intent(inout),dimension(ims:ime,jms:jme),optional      :: min_bb_plume, max_bb_plume, max_rwc_plume
    real(RKIND),intent(inout),dimension(ims:ime, jms:jme),optional :: ic_flashcount, ic_flashrate, cg_flashcount, cg_flashrate, lpi
    real(RKIND),intent(inout),dimension(ims:ime, kms:kme, jms:jme),optional :: refl10cm
! 2D + chem output arrays
    real(RKIND),intent(inout), dimension(ims:ime, jms:jme, 1:num_chem),optional :: wetdep_resolved
    real(RKIND),intent(inout), dimension(ims:ime, jms:jme, 1:num_chem),optional :: drydep_flux
    real(RKIND),intent(inout), dimension(ims:ime, jms:jme, 1:num_chem),optional :: ddvel
! 2D output arrays
    real(RKIND),intent(inout), dimension(ims:ime, jms:jme),optional                   :: vis
! 3D output emissions
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme,1:num_e_ant_out),optional   :: e_ant_out
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme,1:num_e_bb_out),optional    :: e_bb_out
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme,1:num_e_bio_out),optional   :: e_bio_out
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme,1:num_e_dust_out),optional  :: e_dust_out
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme,1:num_e_ss_out),optional    :: e_ss_out
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme,1:num_e_vol_out),optional   :: e_vol_out
! 3D + chem output arrays
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme, 1:num_chem)                :: chem
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme, 1:num_chem),optional       :: tend_chem_settle
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme),optional                   :: aod3d_smoke
    real(RKIND),intent(inout), dimension(ims:ime, kms:kme, jms:jme)                            :: aod3d, aod3d_simple
!>-- Namelist options
     logical,intent(in)               :: do_mpas_smoke
     logical,intent(in)               :: do_mpas_dust
     logical,intent(in)               :: do_mpas_pollen
     logical,intent(in)               :: do_mpas_anthro
     logical,intent(in)               :: do_mpas_ssalt
     logical,intent(in)               :: do_mpas_volc
     logical,intent(in)               :: do_mpas_sna
     logical,intent(in)               :: do_mpas_soa
     logical,intent(in)               :: do_mpas_methane
     logical,intent(in)               :: do_mpas_hab
     logical,intent(in)               :: do_mpas_rwc
     logical,intent(in)               :: do_mpas_carbon_aero
     character(len=*),intent(in)      :: config_extra_chemical_tracers
     logical,intent(in)               :: config_ultrafine, config_coarse
     logical,intent(in)               :: do_mpas_anthro_pt
     logical,intent(in)               :: calc_bb_emis_online
!JR sts
     integer, intent(in)              :: EBB
!JR ends     
     integer,intent(in)               :: hwp_method
     real(RKIND),intent(in)           :: hwp_alpha
     integer,intent(in)               :: wetdep_ls_opt
     real(kind=RKIND),intent(in)      :: wetdep_ls_alpha
     integer,intent(in)               :: plumerise_opt
     integer,intent(in)               :: plumerise_opt_rwc
     integer,intent(in)               :: plume_wind_eff
     real(kind=RKIND),intent(in)      :: plume_alpha
     real(kind=RKIND),intent(in)      :: bb_emis_scale_factor, bb_qv_scale_factor
     real(kind=RKIND),intent(in)      :: rwc_emis_scale_factor
     real(kind=RKIND),intent(in)      :: anthro_emis_scale_factor
     real(kind=RKIND),intent(in)      :: anthro_pt_emis_scale_factor
     integer,intent(in)               :: ebb_dcycle
     integer,intent(in)               :: drydep_opt
     integer,intent(in)               :: pm_settling
     logical,intent(in)               :: add_fire_heat_flux
     logical,intent(in)               :: add_fire_moist_flux
     integer,intent(in)               :: plumerisefire_frq
     integer,intent(in)               :: bb_beta
     real(RKIND),intent(in)           :: dust_alpha, dust_gamma
     integer,intent(in)               :: dust_opt
     real(RKIND),intent(in)           :: dust_drylimit_factor, dust_moist_correction
     integer,intent(in)               :: bb_input_prevh
     real(RKIND),intent(in),optional  :: pollen_emis_scale_factor, num_pols_per_polp 
     real(RKIND),intent(in),optional  :: tree_pollen_emis_scale_factor, &
                                         grass_pollen_emis_scale_factor, &
                                         weed_pollen_emis_scale_factor
     logical, intent(in)              :: do_pollen_lightning_rupture
     logical, intent(in)              :: do_pollen_rh_rupture
     character(len=*), intent(in)     :: config_lightning_option
     real(kind=RKIND), intent(in)     :: lightning_dt
     real(kind=RKIND), intent(in)     :: lightning_start_seconds
     real(kind=RKIND), intent(in)     :: flashrate_factor
     integer, intent(in)              :: iccg_method
     real(kind=RKIND), intent(in)     :: iccg_prescribed_num
     real(kind=RKIND), intent(in)     :: iccg_prescribed_den
     integer, intent(in)              :: lightning_cellcount_method
     real(kind=RKIND), intent(in)     :: lightning_cldtop_adjustment
     character(len=*), intent(in)     :: config_convection_scheme, config_microp_scheme 
     logical,intent(in)               :: config_mp_aero_emission

!----------------------------------
!>-- Local Variables
!>-- 3D met
    real(RKIND), dimension(ims:ime, kms:kme, jms:jme) :: rri,     &
                     wind_phy,theta_phy,zmid,t8w,relhum
    real(RKIND), dimension(ims:ime,jms:jme) :: rh2m
!>-- indexes, time
    integer :: julday
!>- dust & chemistry variables
!>- plume variables
    ! -- buffers
    real(RKIND), dimension(1:num_bb_pt, kms:kme, num_e_bb_in) :: ebu
    real(RKIND), dimension(ims:ime, jms:jme) :: EFs_map_work, fmc_dummy !JR added
    real(RKIND), dimension(ims:ime, jms:jme, num_fire_gas) :: gas_EFs_map_work
    integer, dimension(num_fire_gas) :: gas_ebu_index
    !JR st debug
    real(RKIND) :: jr_fine_max, jr_coarse_max
    !JR ends
   
    real(RKIND), dimension(ims:ime, jms:jme)          :: flam_frac,                               &
                                                         fire_hist, peak_hr,                      &
                                                         hwp_day_avg,                             &
                                                         uspdavg2d, hpbl2d, wind10m, windgustpot
    real(RKIND), dimension(ims:ime, jms:jme)          :: lu_nofire, lu_qfire, lu_sfire
    integer,     dimension(ims:ime, jms:jme)          :: fire_type
    integer,     dimension(ims:ime, jms:jme)          :: kpbl_thetav
    logical                                           :: call_plume
    real(RKIND), parameter                            :: conv_frpi   = 1.e-06_RKIND  ! FRP conversion factor, MW to W
    real(RKIND), parameter                            :: conv_frei   = 1.e-06_RKIND  ! FRE conversion factor, MW-s to W-s
!>- Dry deposition - temporary - move to output 
    real(RKIND), dimension(ims:ime, kms:kme, jms:jme, 1:num_chem) :: vg     ! gravitational settling velocity
    real(RKIND), dimension(ims:ime, kms:kme, jms:jme)             :: thetav, dz8w_flip
!> -- other
    real(RKIND)    :: theta
    real(RKIND)    :: curr_secs
    integer        :: nbegin, nv
    integer        :: i, j, k, kp, n, ii
    character(100) :: errmsg
    integer        :: errflg
    logical        :: do_plumerise
! FRP/plumerise related thresholds
    real(RKIND), parameter :: frp_min        = 1.e+7     ! Minimum FRP (Watts) to distribute smoke in PBL, 10MW
    real(RKIND), parameter :: frp_max        = 2.e+10    ! Maximum FRP over 3km Pixel, 20,000 MW
    real(RKIND), parameter :: fre_min        = -999.     ! Minimum FRE (Watt seconds) to distrubute smoke in PBL, TODO
    real(RKIND), parameter :: fre_max        = -999.     ! Maximumm FRE (Watt seconds) "                       ", TODO     
    real(RKIND), parameter :: zpbl_threshold = 2.e+3     ! Minimum PBL depth to have plume rise 
    real(RKIND), parameter :: uspd_threshold = 5.        ! Wind speed averaged across PBL depth to control smoke release levels 
    real(RKIND), parameter :: frp_wthreshold = 1.e+9     ! Minimum FRP (Watts) to have plume rise in windy conditions
    real(RKIND), parameter :: fre_wthreshold = 1.e+9     ! Minimum FRE (Watt-seconds) to have plume rise in windy conditions
    real(RKIND), parameter :: ebb_min        = 1.e-3     ! Minimum smoke emissions (ug/m2/s)
    logical, parameter :: do_timing = .false.
!=============================================================
! Mie optics local variables (wrapper-level, NOT dummy args)
!=============================================================
    real(RKIND), dimension(ims:ime, kms:kme, jms:jme, 1:NSWBANDS), intent(inout) :: tauaer_sw_p
    real(RKIND), dimension(ims:ime, kms:kme, jms:jme, 1:NSWBANDS), intent(inout) :: ssaaer_sw_p
    real(RKIND), dimension(ims:ime, kms:kme, jms:jme, 1:NSWBANDS), intent(inout) :: asyaer_sw_p
    real(RKIND), dimension(ims:ime, kms:kme, jms:jme, 1:NLWBANDS), intent(inout) :: tauaer_lw_p
    real(RKIND), allocatable :: &
         tauaersw(:,:,:,:), extaersw(:,:,:,:), gaersw(:,:,:,:), &
         waersw(:,:,:,:), bscoefsw(:,:,:,:)
    real(RKIND), allocatable :: &
         l2aer(:,:,:,:), l3aer(:,:,:,:), l4aer(:,:,:,:), &
         l5aer(:,:,:,:), l6aer(:,:,:,:), l7aer(:,:,:,:)
    real(RKIND), allocatable :: &
         tauaerlw(:,:,:,:), extaerlw(:,:,:,:)
    logical :: do_mie, call_mie, call_aod
    integer,intent(in) :: mie_frq
    real(RKIND) :: mie_interval_secs
!=============================================================

    real(RKIND), dimension(ims:ime, jms:jme):: em_dust, em_fire_oc, em_antho_oc, em_seas

    errmsg = ''
    errflg = 0
 
    call mpas_log_write( ' Beginning Aerosol Driver')

  ! If not simulating smoke or pollen, get outta here...
    if ( (.not. do_mpas_smoke) .and. (.not. do_mpas_pollen) .and. &
         (.not. do_mpas_dust ) .and. (.not. do_mpas_anthro) .and. &
         (.not. do_mpas_ssalt) .and. (.not. do_mpas_sna)    .and. &
         (.not. do_mpas_soa  ) .and. &
         (.not. do_mpas_methane) .and. (.not. do_mpas_hab)  .and. &
         (.not. do_mpas_rwc) )  return
! 
   if (ktau == 1) then
!   Reorder chemistry indices
      call set_scalar_indices(chemistry_start,                                     &
                    index_smoke_ultrafine, index_smoke_fine, index_smoke_coarse,   &
                    index_soa, index_bbsoa, index_antsoa, index_bbvoc,index_antvoc,&
                    index_biovoc, index_biosoa, &
                    index_dust_ultrafine, index_dust_fine, index_dust_coarse,      &
                    index_polp_tree, index_polp_grass, index_polp_weed,            &
                    index_pols_tree, index_pols_grass, index_pols_weed,            &
                    index_pols_all,  index_polp_all,                               &
                    index_ISOP, index_TERP, index_SESQ,                            &
                    index_unspc_ultrafine, index_unspc_fine, index_unspc_coarse,   &
                    index_ssalt_fine, index_ssalt_coarse,                          &
                    index_no3_a_fine, index_so4_a_fine, index_nh4_a_fine,          &
                    index_so2, index_nh3, index_ch4, index_nox, index_co,          &
                    index_bact_fine, index_bc, index_oc, index_brc                 )
                                                                          
      call mpas_log_write( ' Initializing dry deposition parameterss ')
      call aero_dry_dep_init()
      call gas_dry_dep_init()
      call mpas_log_write( ' Initializing wet deposition parameterss ')
      call aero_wet_dep_init()
      call mpas_log_write( ' Initializing radiation feedback parameterss ')
      call aero_rad_init()
      if ( config_lightning_option .ne. 'off' ) then
         call lightning_init( &
                              dt,   &
                            ! Namelist control options
                             config_convection_scheme,config_microp_scheme,      &
                             config_lightning_option, lightning_dt,           &
                             lightning_start_seconds,                  &
                             lightning_activation_time,                              &
                             iccg_prescribed_num, iccg_prescribed_den, &
                             lightning_cellcount_method,                        &
                            ! Order dependent args for domain, mem, and tile dims
                             ids, ide, jds, jde, kds, kde,             &
                             ims, ime, jms, jme, kms, kme,             &
                             its, ite, jts, jte, kts, kte,             &
                            ! IC and CG flash rates and accumulated flash count
                             ic_flashcount, ic_flashrate,              &
                             cg_flashcount, cg_flashrate              &
                            )
     endif
   endif
!

    e_ss_out    = 0._RKIND
    em_dust     = 0._RKIND
    em_seas     = 0._RKIND
    em_fire_oc  = 0._RKIND
    em_antho_oc = 0._RKIND

    uspdavg2d   = 0._RKIND
    windgustpot = 0._RKIND
    hpbl2d      = 0._RKIND
    peak_hr     = 0._RKIND
    flam_frac   = 0._RKIND
    fire_type   = 0

    curr_secs = ktau * dt
    julday = int(julian)

    call mpas_log_write( ' Calling smoke prep')
    if  (do_timing) call mpas_timer_start('smoke_prep')
    !>- get ready for chemistry run
    call mpas_smoke_prep(                                                   &
        do_mpas_smoke,                                                      &
        ktau, nlcat,cp,ebb_dcycle,EBB,ebb_min,                              & !JR added EBB
        xland,xlat,xlong,ivgtyp,isltyp,landusef,                            & ! JLS TODO LANDUSEF /= VEGFRA?
        snowh,u10,v10,wind10m,t2m,dpt2m,mavail,hwp,hwp_day_avg,             &
        hwp_method, totprcp_prev24, swdown, hpbl2d, curr_secs,               & ! SRB: added for HWP calcs 
        windgustpot, uspdavg2d,                                             & !SRB
        index_e_bb_in_smoke_fine,num_e_bb_in,kfire, & !e_bb_in,                 &
        t_phy,u_phy,v_phy,p_phy,pi_phy,z_at_w,                              &
        dz8w,dz8w_flip,                                                     &
        rho_phy,qv,relhum,rh2m,rri,                                         &
        wind_phy,theta_phy,zmid,kpbl,kpbl_thetav,                           &
        peak_hr,coef_bb_dc,fire_hist,                                       &
        lu_nofire, lu_qfire, lu_sfire, fire_type,                           &
        ids,ide, jds,jde, kds,kde,                                          &
        ims,ime, jms,jme, kms,kme,                                          &
        its,ite, jts,jte, kts,kte)
   if  (do_timing) call mpas_timer_stop('smoke_prep')

   
   if ( config_lightning_option .ne. 'off' ) then
       call lightning_driver ( &
                          ! Frequently used prognostics
                            curr_secs, dt, area,                  &
                            xlat, xlong, xland, ter,               &
                            t_phy, p_phy, rho_phy,                &
                            u_phy, v_phy, vvel,                   &
                            theta_phy, pi_phy,dz8w,                  &
                            zmid,                                 &
                            qv,qc_vis,qr_vis,qi_vis,qs_vis,qg_vis,   &
                          ! Scheme specific prognostics
                            ktop_deep,                            &
                            refl10cm,                             &
                          ! Mandatory namelist inputs
                            config_lightning_option,                     &
                            lightning_dt,                         &
                            lightning_start_seconds,              &
                            lightning_activation_time,                          &
                            flashrate_factor,                     &
                          ! IC:CG namelist settings
                            iccg_method,                          &
                            iccg_prescribed_num,                  &
                            iccg_prescribed_den,                  &
                          ! Scheme specific namelist inputs
                            lightning_cellcount_method,                     &
                            lightning_cldtop_adjustment,                    &
                          ! Order dependent args for domain, mem, and tile dims
                            ids, ide, jds, jde, kds, kde,         &
                            ims, ime, jms, jme, kms, kme,         &
                            its, ite, jts, jte, kts, kte,         &
                          ! Mandatory outputs for all quantitative schemes
                            ic_flashcount, ic_flashrate,          &
                            cg_flashcount, cg_flashrate,           &
                            lpi                                   &
                            )

   endif

        
   if ( do_mpas_smoke ) then
! Are we calculating emissions online?
      !JR st
      !if ( calc_bb_emis_online ) then
      ! Always initialize sparse BB emissions workspace
      ebu = 0.0_RKIND 
      if (EBB == 0 .or. ebb_dcycle == 0) then
         ebu = 0.0_RKIND
      elseif (EBB == 2 .or. EBB == 3 .or. (EBB == 1 .and. calc_bb_emis_online)) then      
         call mpas_log_write( ' Calling module wildfire smoke emissions ')
         ebu = 0.0_RKIND
         fmc_dummy = 0.0_RKIND
           ! Calculate the wildfire emission factors
           !JR st -> added: EBB legacy retro and persistence
           if (EBB == 1) then
             call compute_emission_factors( &
                  EFs_map_work, landusef, bb_beta, &
                  eco_id, efs_smold, efs_flam, efs_rsmold, &
                  fmc_dummy, mavail, &
                  .false., nlcat, dt, gmt, xlong, &
                  ids,ide,jds,jde,kds,kde, &
                  ims,ime,jms,jme,kms,kme, &
                  its,ite,jts,jte,kts,kte)    
           else if (EBB == 2) then
           ! Release: diurnal EF option deliberately inactive
             call compute_emission_factors( &
                  EFs_map_work, landusef, bb_beta, &
                  eco_id, efs_smold, efs_flam, efs_rsmold, &
                  fmc_dummy, mavail, &
                  .false., nlcat, dt, gmt, xlong, &
                  ids,ide,jds,jde,kds,kde, &
                  ims,ime,jms,jme,kms,kme, &
                  its,ite,jts,jte,kts,kte)
           
            else if (EBB == 3) then
             
             write(*,*) 'ERROR: EBB=3 is reserved and not implemented'
             stop 1
            endif   
         ! Map each inline gas to its own emission slot.
         gas_ebu_index(id_co)  = index_e_bb_in_co
         gas_ebu_index(id_ch4) = index_e_bb_in_ch4
         gas_ebu_index(id_nox) = index_e_bb_in_nox
         gas_ebu_index(id_nh3) = index_e_bb_in_nh3
         gas_ebu_index(id_so2) = index_e_bb_in_so2

         call compute_gas_emission_factors( &
              gas_EFs_map_work, landusef, bb_beta, eco_id, nlcat, &
              ids,ide,jds,jde,kds,kde, &
              ims,ime,jms,jme,kms,kme, &
              its,ite,jts,jte,kts,kte)

         if (ebb_dcycle == -1 .and. (EBB == 2 .or. EBB == 3)) then
         !JR ends        
           call calculate_smoke_emissions( &
                 dt, julday, nlcat, EFs_map_work, fre_avg, &
                ebb_dcycle, EBB, area, nblocks, ktau,      & !JR added EBB
                bb_input_prevh,ebu,num_e_bb_in,            &
                index_e_bb_in_smoke_fine,num_bb_pt,        &
                myrank,bb_pt_rank,bb_pt_local_cell_idx,    &
                ids, ide, jds, jde, kds, kde,              &
                ims, ime, jms, jme, kms, kme,              &
                its, ite, jts, jte, kts, kte)

           call calculate_gas_emissions( &
                dt, gas_EFs_map_work, fre_avg,             &
                ebb_dcycle, EBB, area, nblocks, ktau,      &
                bb_input_prevh, ebu, num_e_bb_in,          &
                gas_ebu_index, num_bb_pt,                  &
                myrank, bb_pt_rank, bb_pt_local_cell_idx,  &
                ids,ide,jds,jde,kds,kde,                   &
                ims,ime,jms,jme,kms,kme,                   &
                its,ite,jts,jte,kts,kte)
            
         else
           ! Used by --> EBB1 + calc_bb_emis_online=.true.
           ! EBB2 + ebb_dcycle=1
           ! Convert the current EBB1 hourly FRE field into a surface
           ! smoke_fine emission flux with units of ug m-2 s-1.      
           call calculate_smoke_emissions(  &
                   dt, julday, nlcat, EFs_map_work, fre_in,     &
                   ebb_dcycle, EBB, area, 1, ktau,              & !JR added EBB
                   1,ebu,num_e_bb_in,index_e_bb_in_smoke_fine,  &
                   num_bb_pt,                                   & 
                   myrank,bb_pt_rank,bb_pt_local_cell_idx,      &
                   ids, ide, jds, jde, kds, kde,                &
                   ims, ime, jms, jme, kms, kme,                &
                   its, ite, jts, jte, kts, kte)

           call calculate_gas_emissions( &
                dt, gas_EFs_map_work, fre_in,             &
                ebb_dcycle, EBB, area, 1, ktau,           &
                1, ebu, num_e_bb_in,                      &
                gas_ebu_index, num_bb_pt,                 &
                myrank, bb_pt_rank, bb_pt_local_cell_idx, &
                ids,ide,jds,jde,kds,kde,                  &
                ims,ime,jms,jme,kms,kme,                  &
                its,ite,jts,jte,kts,kte)

         endif
      else ! i
         if (ktau==1) then
           do ii = 1, num_bb_pt
           if (myrank /= bb_pt_rank(ii)) cycle
           do nv=1,num_e_bb_in
              ebu(ii,kts,nv)= e_bb_in(ii,kts,nv)
              
             do k=kts+1,kte
              ebu(ii,k,nv)= 0._RKIND
             enddo
           enddo
           enddo
         else
           j = 1
           do ii = 1, num_bb_pt
           ! Skip if we are on the wrong rank for this EGU
           if (myrank /= bb_pt_rank(ii)) cycle
           ! Otherwise the index is just the local index
           i = bb_pt_local_cell_idx(ii)
           ! Final check in case the cell wasn't actually on any rank
           if ( i .le. 0 .or. i .gt. ite ) cycle
           do nv=1,num_e_bb_in
           do k=kts,kte
           ! ebu is divided by coef_bb_dc since it is applied in the output
             ebu(ii,k,nv) = e_bb_out(i,k,j,nv) / MAX(1.E-4_RKIND,coef_bb_dc(i,j))
           enddo
           enddo
           enddo
         endif ! ktau = 1
      endif ! calc emis_online

    hfx_bb = 0._RKIND ! SRB: Initializing fire heat flux to 0's
  ! Compute the heat/moisture fluxes
    if ( add_fire_heat_flux ) then
     j = 1
     do ii = 1, num_bb_pt
     ! Skip if we are on the wrong rank for this EGU
     if (myrank /= bb_pt_rank(ii)) cycle
     ! Otherwise the index is just the local index
     i = bb_pt_local_cell_idx(ii)
     !JR st
     if (i <= 0 .or. i > ite) cycle
     ! Final check in case the cell wasn't actually on any rank
     !if ( i .le. 0 .or. i .gt. ite ) cycle
     !JR end
       if ( coef_bb_dc(i,j)*frp_in(ii) .ge. 1.E7_RKIND ) then
          hfx_bb(i,j)           = min(max(0._RKIND,0.88_RKIND * coef_bb_dc(i,j)*frp_in(ii) / &
                                  0.55_RKIND / area(i,j)) ,5000._RKIND) ! W m-2 [0 - 10,000]
          frac_grid_burned(i,j) = min(max(0._RKIND, 1.3_RKIND * 0.0006_RKIND * &
                                  coef_bb_dc(i,j)*frp_in(ii)/area(i,j) ), &
                                  1._RKIND)
       else
          hfx_bb(i,j)           = 0._RKIND
          frac_grid_burned(i,j) = 0._RKIND
       endif
     enddo
    endif
   ! JLS, input emissions or scale?
    if (add_fire_moist_flux) then
     j = 1
     do ii = 1, num_bb_pt
     ! Skip if we are on the wrong rank for this EGU
     if (myrank /= bb_pt_rank(ii)) cycle
     ! Otherwise the index is just the local index
     i = bb_pt_local_cell_idx(ii)
     ! Final check in case the cell wasn't actually on any rank
     if ( i .le. 0 .or. i .gt. ite ) cycle
        if ( coef_bb_dc(i,j)*frp_in(ii) .ge. 1.E7_RKIND ) then
           qfx_bb(i,j)           = 0._RKIND
        else
           qfx_bb(i,j)           = 0._RKIND
        endif
     enddo
    endif

    ! Apply the diurnal cycle coefficient to frp_out ()
    j = 1
    do ii = 1, num_bb_pt
     ! Skip if we are on the wrong rank for this EGU
     if (myrank /= bb_pt_rank(ii)) cycle
     ! Otherwise the index is just the local index
     i = bb_pt_local_cell_idx(ii)
     ! Final check in case the cell wasn't actually on any rank
     if ( i .le. 0 .or. i .gt. ite ) cycle
      if ( fire_type(i,j) .eq. 4 ) then ! only apply scaling factor to wildfires
         frp_out(i,j) = min(bb_emis_scale_factor*frp_in(ii)*coef_bb_dc(i,j),frp_max)
      else
         frp_out(i,j) = min(frp_in(ii)*coef_bb_dc(i,j),frp_max)
      endif
    enddo

    ! Deterimine if this is a plumerise timestep
    do_plumerise = .false.
    if (plumerise_opt .gt. 0 ) do_plumerise = .true.
    ! plumerise frequency in minutes set up by the namelist input
    call_plume       = (do_plumerise .and. (plumerisefire_frq > 0))
    if (call_plume) call_plume = (mod(int(curr_secs), max(1, 60*plumerisefire_frq)) == 0) .or. (ktau == 2)

    ! compute wild-fire plumes
    if  (do_timing) call mpas_timer_start('ebu_driver')
    if (call_plume) then
       ebu_plume_in = 0._RKIND
       if (present(e_bb_in)) ebu_plume_in = e_bb_in

       if (ebb_dcycle /= 0 .and. (EBB == 2 .or. EBB == 3 .or. &
         (EBB == 1 .and. calc_bb_emis_online))) then
         do nv = 1, num_e_bb_in
           if (nv == index_e_bb_in_smoke_fine .or. any(gas_ebu_index == nv)) then
             ebu_plume_in(:,1,nv) = ebu(:,kts,nv)
           endif
         enddo
       endif            
      call mpas_log_write( ' Calling ebu_driver')
      call ebu_driver (                                               &
                 flam_frac,kfire,                                     &
                 theta_phy,qv,                                        &
                 rho_phy,vvel,u_phy,v_phy,pi_phy,wind_phy,            &
                 z_at_w,zmid,g,cp,rd,                                 &
                 frp_out, min_bb_plume, max_bb_plume,                 &
                 plume_wind_eff,  plumerise_opt,                      &
                 do_plumerise,                                        &
                 kpbl_thetav,kpbl,curr_secs,                          &
                 xlat, xlong, uspdavg2d, hpbl2d, plume_alpha,         &
                 frp_min, frp_wthreshold,                             &
                 zpbl_threshold, uspd_threshold,                      &
                 ebu_plume_in, ebu, num_e_bb_in,num_bb_pt,            &
                 myrank,bb_pt_rank,bb_pt_local_cell_idx,              &
                 ids,ide, jds,jde, kds,kde,                           &
                 ims,ime, jms,jme, kms,kme,                           &
                 its,ite, jts,jte, kts,kte, errmsg, errflg )
      
      if(errflg/=0) return
    end if
    if  (do_timing) call mpas_timer_stop('ebu_driver')

    ! -- add biomass burning emissions at every timestep
    !JR st -> no fire = EBB 0/ebb_dcycle 0
    !if (addsmoke_flag == 1) then
    if (addsmoke_flag == 1 .and. EBB /= 0 .and. ebb_dcycle /= 0) then
    !JR ends        
    if  (do_timing) call mpas_timer_start('add_emiss_burn')
     call mpas_log_write( ' Calling add_emis_burn')
     call add_emis_burn(dt,dz8w,rho_phy,pi,ebb_min,                   &
                        chem,num_chem,                                &
                        julday,gmt,xlat,xlong,                        &
                        fire_end_hr, peak_hr,curr_secs,               &
                        coef_bb_dc,fire_hist,hwp,hwp_day_avg,         &
                        swdown,ebb_dcycle,EBB,ebu,num_e_bb_in,            & 
                        num_bb_pt,myrank,bb_pt_rank,bb_pt_local_cell_idx, &
                        fire_type,                                    &
                        qv, add_fire_moist_flux,                      &
                        do_mpas_sna,                                  &
                        bb_emis_scale_factor,                         &
                        index_e_bb_in_smoke_ultrafine,                &
                        index_e_bb_in_smoke_fine,                     &
                        index_e_bb_in_smoke_coarse,                   &
                        index_e_bb_in_co, index_e_bb_in_nh3,          &
                        index_e_bb_in_ch4,                            &
                        index_e_bb_in_nox, index_e_bb_in_so2,         &
                        index_e_bb_in_voc,                            &
                        ids,ide, jds,jde, kds,kde,                    &
                        ims,ime, jms,jme, kms,kme,                    &
                        its,ite, jts,jte, kts,kte                     )


    endif
    if  (do_timing) call mpas_timer_stop('add_emiss_burn')
  endif ! if do_mpas_smoke

    ! -- add pollen emissions at every timestep
    if ( do_mpas_pollen ) then
    if  (do_timing) call mpas_timer_start('pollen_driver')
    call mpas_log_write( ' Calling pollen driver')
    call  pollen_driver       (                                       &
       num_chem, chem,                                                &
       dt, u10, v10, rho_phy, dz8w, t_phy, z_at_w, ktop_deep,         &
       xland, raincv, rainncv, relhum, swdown,                        & 
       ic_flashrate, cg_flashrate,                                    & 
       cldfrac,                                                       &
       num_pols_per_polp,pollen_emis_scale_factor,                    &
       do_pollen_lightning_rupture, do_pollen_rh_rupture,              &
       tree_pollen_emis_scale_factor,                                 &
       grass_pollen_emis_scale_factor,                                &
       weed_pollen_emis_scale_factor,                                 &
       e_bio_in, e_bio_out, kbio,                                     &
       num_e_bio_in, num_e_bio_out,                                   &
       index_e_bio_in_polp_tree,                                      &
       index_e_bio_in_polp_grass,                                     &
       index_e_bio_in_polp_weed,                                      &
       index_e_bio_out_polp_tree,                                     &
       index_e_bio_out_polp_grass,                                    &
       index_e_bio_out_polp_weed,                                     &
       ids,ide, jds,jde, kds,kde,                                     &
       ims,ime, jms,jme, kms,kme,                                     &
       its,ite, jts,jte, kts,kte                                      )
    if  (do_timing) call mpas_timer_stop('pollen_driver')
    endif

  ! -- add sea salt emissions
  if (do_mpas_ssalt) then
   ! if (config_mp_aero_emission) then
    if  (do_timing) call mpas_timer_start('seasalt_driver')
     call gocart_seasalt_driver (                                     &
             dt,rri,t_phy,u_phy,v_phy,                                &
             num_chem,chem,rho_phy,dz8w,u10,v10,                      &
             ust,p8w,tskin,xland,xlat,xlong,area,g,                   &
             e_ss_out,num_e_ss_out,                                   &
             index_e_ss_out_ssalt_fine,                               &
             index_e_ss_out_ssalt_coarse,pi,                          &
             num_emis_seas,seas_opt,                                  &
             ids,ide, jds,jde, kds,kde,                               &
             ims,ime, jms,jme, kms,kme,                               &
             its,ite, jts,jte, kts,kte                                )
    if  (do_timing) call mpas_timer_stop('seasalt_driver')
  endif

  ! -- add sea salt emissions
  if (do_mpas_hab) then
    if  (do_timing) call mpas_timer_start('hab_driver')
       call mpas_log_write( ' Calling hab driver')
       call hab_bacteria_driver(dt, rho_phy, dz8w, u10, v10, xland,    &
                                   xice, tskin, t2m,               &
                                   bact_water_conc,                &
                                   chem,num_chem,                  &
                                   ids, ide, jds, jde, kds, kde,   &
                                   ims, ime, jms, jme, kms, kme,   &
                                   its, ite, jts, jte, kts, kte    )
    if  (do_timing) call mpas_timer_stop('hab_driver')
    endif
    


    if ( do_mpas_dust ) then
    if  (do_timing) call mpas_timer_start('dust_driver')
    call mpas_log_write( ' Calling dust driver')
      if ( dust_opt .eq. 1 ) then
         !-- compute dust (FENGSHA)
         call gocart_dust_fengsha_driver(dt,ktau,chem,rho_phy,          &
              smois,tslb,p8w,                                           &
              isltyp,snowh,xland,area,g,                                &
              ust,znt,                                                  &
              clayfrac_in,sandfrac_in,                                  &
              uthres_in, rdrag_in, ssm_in,                              &
              e_dust_out, num_e_dust_out,                               &
              index_e_dust_out_dust_fine,                               &
              index_e_dust_out_dust_coarse,                             &
              num_emis_dust,num_chem,nsoil,                             &
              dust_alpha, dust_gamma, dust_drylimit_factor,             &
              dust_moist_correction,                                    &
              ids,ide, jds,jde, kds,kde,                                &
              ims,ime, jms,jme, kms,kme,                                &
              its,ite, jts,jte, kts,kte                                 )
      else if ( dust_opt .eq. 2 ) then
         call mpas_log_write( ' GOCART Simple')
         call gocart_dust_simple_driver(dt,ktau,                    &
              u_phy,v_phy,chem,rho_phy,dz8w,smois,u10,v10,          &
              erod_in,isltyp,xland,area,g,                          &
              e_dust_out, num_e_dust_out,                           &
              dust_alpha,                                           &
              index_e_dust_out_dust_fine,                           &
              index_e_dust_out_dust_coarse,                         &
              num_emis_dust,num_chem,nsoil,num_soil_types,          &
              ids,ide, jds,jde, kds,kde,                            &
              ims,ime, jms,jme, kms,kme,                            &
              its,ite, jts,jte, kts,kte                             )
      end if
    if  (do_timing) call mpas_timer_stop('dust_driver')
    end if

    if ( do_mpas_anthro ) then
    if  (do_timing) call mpas_timer_start('anthro_driver')
       call mpas_log_write( ' Calling anthro emis driver')
       call mpas_smoke_anthro_emis_driver(dt,gmt,julday,kanthro,      &
            xlat,xlong, chem,num_chem,dz8w,t_phy,rho_phy,             &
            e_ant_in, e_ant_out, num_e_ant_in, num_e_ant_out,         &
            anthro_emis_scale_factor,                                 &
            index_e_ant_in_unspc_ultrafine,                           &
            index_e_ant_in_unspc_fine, index_e_ant_in_unspc_coarse,   &
            index_e_ant_in_no3_a_fine, index_e_ant_in_so4_a_fine,     &
            index_e_ant_in_nh4_a_fine,                                &
            index_e_ant_in_so2, index_e_ant_in_nh3,index_e_ant_in_ch4,&
            index_e_ant_in_nox, index_e_ant_in_co,                    &
            index_e_ant_in_voc,                                       &
            index_e_ant_out_unspc_ultrafine,                          &
            index_e_ant_out_unspc_fine, index_e_ant_out_unspc_coarse, &
            index_e_ant_out_no3_a_fine, index_e_ant_out_so4_a_fine,   &
            index_e_ant_out_nh4_a_fine,                               &
            index_e_ant_out_so2, index_e_ant_out_nh3,                 &
            index_e_ant_out_ch4, index_e_ant_out_nox,                 &
            index_e_ant_out_co,                                       &
            index_e_ant_out_voc,                                      &
            ids,ide, jds,jde, kds,kde,                                &
            ims,ime, jms,jme, kms,kme,                                &
            its,ite, jts,jte, kts,kte                                 )
       if ( do_mpas_anthro_pt .and. num_e_ant_pt_in .gt. 0 ) then
          call mpas_log_write( ' Calling anthro point source emis driver')
          call mpas_smoke_anthro_pt_emis_driver(dt,gmt,julday,ktau,                     &
                              xlat,xlong,xland, chem,num_chem,dz8w,t_phy,rho_phy,       &
                              z_at_w,zmid,hpbl2d,wind10m,area,                            &
                              e_ant_pt_in,num_anthro_pt,num_e_ant_pt_in,                &
                              e_ant_stack_groups_in, num_e_ant_stack_groups_in,         &
                              anthro_pt_emis_scale_factor,                              &
                              index_e_ant_pt_in_unspc_ultrafine,                           &
                              index_e_ant_pt_in_unspc_fine, index_e_ant_pt_in_unspc_coarse,   &
                              index_e_ant_pt_in_no3_a_fine, index_e_ant_pt_in_so4_a_fine,     &
                              index_e_ant_pt_in_nh4_a_fine,                                &
                              index_e_ant_pt_in_so2, index_e_ant_pt_in_nh3,index_e_ant_pt_in_ch4,&
                              index_e_ant_pt_in_nox, index_e_ant_pt_in_co,                    &
                              index_e_ant_pt_in_voc,                                       &
                              index_STKHT, index_STKDM, index_STKTK, index_STKVE,       &
                              ant_pt_local_cell_idx,ant_pt_rank,myrank,                 &
                              ids,ide, jds,jde, kds,kde,                                &
                              ims,ime, jms,jme, kms,kme,                                &
                              its,ite, jts,jte, kts,kte                                 )
       endif
    if  (do_timing) call mpas_timer_stop('anthro_driver')
    endif

    if ( do_mpas_rwc ) then
       call mpas_log_write( ' Calling online residential wood combustion driver')
       call mpas_smoke_rwc_emis_driver(ktau,dt,gmt,julday,            &
            xlat,xlong, xland, chem,num_chem,dz8w,t_phy,rho_phy,      &
            z_at_w,zmid,hpbl2d,wind10m,rwc_emis_scale_factor,           &
            max_rwc_plume, plumerise_opt_rwc,                         &
            RWC_denominator, RWC_annual_sum,                          &
            RWC_annual_sum_smoke_fine, RWC_annual_sum_smoke_coarse,   &
            RWC_annual_sum_unspc_fine, RWC_annual_sum_unspc_coarse,   &
            e_ant_out, num_e_ant_out,         &
            index_e_ant_in_unspc_fine, index_e_ant_in_unspc_coarse,   &
            index_e_ant_in_smoke_fine, index_e_ant_in_smoke_coarse,   &
            index_e_ant_out_unspc_fine, index_e_ant_out_unspc_coarse, &
            index_e_ant_out_smoke_fine, index_e_ant_out_smoke_coarse, &
            ids,ide, jds,jde, kds,kde,                                &
            ims,ime, jms,jme, kms,kme,                                &
            its,ite, jts,jte, kts,kte                                 )
    endif

    !>-- compute dry deposition, based on Emerson et al., (2020)
    if (drydep_opt == 1) then
    if  (do_timing) call mpas_timer_start('drydep_driver')
     ! Set up the arrays if this is the first time through
     call mpas_log_write( ' Calling dry_dep_driver_emerson')
     call dry_dep_driver_emerson(rmol,ust,znt,num_chem,ddvel,         &
        chem,dz8w,snowh,t_phy,p_phy,rho_phy,ivgtyp,g,dt,              &
        drydep_flux,tend_chem_settle,dbg_opt,                         &
        pm_settling,vg,                                               &
        ids,ide, jds,jde, kds,kde,                                    &
        ims,ime, jms,jme, kms,kme,                                    &
        its,ite, jts,jte, kts,kte, curr_secs                          )
    ! Check for gases - only a few now, will want to tie into namelist
    if (index_so2 .gt. 0 .or. index_nh3 .gt. 0  .or. &
        index_ch4 .gt. 0 .or. index_co .gt. 0 .or. &
        index_nox .gt. 0) then
        call calc_gas_dep_vel(                                         &
           num_chem,julday,                                            &
           ust, wind_phy, t_phy, p_phy, swdown, ivgtyp,                &
           ddvel,                                                      &
           ims, ime, jms, jme, its, ite, jts, jte                      )
    endif
    if  (do_timing) call mpas_timer_stop('drydep_driver')
    if  (do_timing) call mpas_timer_start('settling')
    if (pm_settling .gt. 0 ) then
     call particle_settling_wrapper(tend_chem_settle,chem,rho_phy,dz8w_flip,vg,   &
                 dt,kts,kte,its,ite,jts,jte,num_chem,ims,ime, jms,jme, kms,kme    )
    endif
    if  (do_timing) call mpas_timer_stop('settling')
    !>-- compute dry deposition based on simple parameterization (HRRR-Smoke)
    elseif (drydep_opt == 2) then
     call dry_dep_driver_simple(rmol,ust,ndvel,ddvel,                 &
        ids,ide, jds,jde, kds,kde,                                    &
        ims,ime, jms,jme, kms,kme,                                    &
        its,ite, jts,jte, kts,kte                                     )
    else
        call mpas_log_write( 'Not performing dry deposition')
    endif

 !>- large-scale wet deposition
    if (wetdep_ls_opt == 1) then
    if  (do_timing) call mpas_timer_start('wetdep_ls')
       call mpas_log_write( ' Calling wetdep_ls')
       call  wetdep_ls(dt,g,chem,rainncv,qv,                          &
                     rho_phy,num_chem,dz8w,vvel,p_phy,                &
                     wetdep_ls_alpha,                                 &
                     wetdep_resolved,                                 &
                     ids,ide, jds,jde, kds,kde,                       &
                     ims,ime, jms,jme, kms,kme,                       &
                     its,ite, jts,jte, kts,kte                        )
    if  (do_timing) call mpas_timer_stop('wetdep_ls')
    endif

    ! Simple AOD diagnostic at every chemistry timestep
    call mpas_aod_simple( &
         chem, aod3d_simple, rho_phy, relhum, dz8w, num_chem, &
         ims,ime, jms,jme, kms,kme,                           &
         its,ite, jts,jte, kts,kte )

    ! Mie calculation schedule
    do_mie   = (config_mie_aod_opt > 0)
    call_mie = do_mie .and. (mie_frq > 0)

    if (call_mie) then
      mie_interval_secs = 60.0_RKIND*real(mie_frq,RKIND)

      call_mie =                                         &
           (int((curr_secs - dt) / mie_interval_secs) <  &
            int(curr_secs / mie_interval_secs)) .or.    &
           (ktau == 1) .or. (ktau == 2)
    endif

    ! Use simple AOD when Mie is disabled
    ! This code written with its own purpose
    ! for UPP
    if (.not. do_mie) then
      aod3d(its:ite,kts:kte,jts:jte) = &
           aod3d_simple(its:ite,kts:kte,jts:jte)
    endif

    if (call_mie) then
      allocate(tauaersw(ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(gaersw  (ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(waersw  (ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(tauaerlw(ims:ime,kms:kme,jms:jme,1:NLWBANDS))
      allocate(extaersw(ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(bscoefsw(ims:ime,kms:kme,jms:jme,1:NSWBANDS))

      allocate(l2aer(ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(l3aer(ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(l4aer(ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(l5aer(ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(l6aer(ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(l7aer(ims:ime,kms:kme,jms:jme,1:NSWBANDS))
      allocate(extaerlw(ims:ime,kms:kme,jms:jme,1:NLWBANDS))

      tauaer_lw_p = 0.0_RKIND
      tauaer_sw_p = 0.0_RKIND
      ssaaer_sw_p = 1.0_RKIND
      asyaer_sw_p = 0.0_RKIND
      tauaersw = 0.0_RKIND
      extaersw = 0.0_RKIND
      gaersw   = 0.0_RKIND
      waersw   = 0.0_RKIND
      bscoefsw = 0.0_RKIND
      l2aer    = 0.0_RKIND
      l3aer    = 0.0_RKIND
      l4aer    = 0.0_RKIND
      l5aer    = 0.0_RKIND
      l6aer    = 0.0_RKIND
      l7aer    = 0.0_RKIND
      extaerlw = 0.0_RKIND

      call mpas_log_write(' Calling Aerosol Optical Properties Calculation')
      call mpas_aod_mie( config_mie_aod_opt, curr_secs, &
                    chem, aod3d, rho_phy, relhum, dz8w, num_chem, &
                    tauaer_sw_p, extaersw, asyaer_sw_p, ssaaer_sw_p, bscoefsw, &
                    l2aer, l3aer, l4aer, l5aer, l6aer, l7aer,      &
                    tauaer_lw_p, extaerlw,                         &
                    ids,ide, jds,jde, kds,kde,                     &
                    ims,ime, jms,jme, kms,kme,                     &
                    its,ite, jts,jte, kts,kte )

      deallocate(tauaersw)
      deallocate(extaersw)
      deallocate(gaersw)
      deallocate(waersw)
      deallocate(bscoefsw)
      deallocate(l2aer)
      deallocate(l3aer)
      deallocate(l4aer)
      deallocate(l5aer)
      deallocate(l6aer)
      deallocate(l7aer)
      deallocate(tauaerlw)
      deallocate(extaerlw)
    endif

    call mpas_log_write( ' Calculating VIS ')
    call mpas_visibility_diag(    qc_vis,qr_vis,qi_vis,qs_vis,qg_vis, &
                                  blcldw_vis,blcldi_vis,            &
                                  rho_phy,wind10m,wind_phy,         &
                                  rh2m,relhum,qv,                   &
                                  t2m,t_phy,                        &
                                  coszen,aod3d,dz8w, vis,           &
                                  ids,ide, jds,jde, kds,kde,        &
                                  ims,ime, jms,jme, kms,kme,        &
                                  its,ite, jts,jte, kts,kte         )
    

    if (do_mpas_smoke) then
    ! UPP/MPASSIT expects FRP in MW
    do ii = 1, num_bb_pt
     ! Skip if we are on the wrong rank for this EGU
     if (myrank /= bb_pt_rank(ii)) cycle
     ! Otherwise the index is just the local index
     i = bb_pt_local_cell_idx(ii)
     ! Final check in case the cell wasn't actually on any rank
     if ( i .le. 0 .or. i .gt. ite ) cycle
       if ( fire_type(i,j) .eq. 4 ) then ! only apply scaling factor to wildfires
          frp_out(i,j) = 1.e-6_RKIND * min(bb_emis_scale_factor*frp_in(ii)*coef_bb_dc(i,j),frp_max)
       else
          frp_out(i,j) = 1.e-6_RKIND * min(frp_in(ii)*coef_bb_dc(i,j),frp_max)
       endif
    enddo
    ! Assign the coef to the emissions on the way out
    ! JR: coef_bb_dc only applies to EBB2/3 forecast mode
    if (.not. (ebb_dcycle == -1 .and. (EBB == 2 .or. EBB == 3))) then
       coef_bb_dc(:,:) = 1.0_RKIND
    endif
    !JR ends

    do ii = 1, num_bb_pt
     ! Skip if we are on the wrong rank for this EGU
     if (myrank /= bb_pt_rank(ii)) cycle
     ! Otherwise the index is just the local index
     i = bb_pt_local_cell_idx(ii)
     ! Final check in case the cell wasn't actually on any rank
     if ( i .le. 0 .or. i .gt. ite ) cycle
    do nv=1,num_e_bb_in
    do k=kts,kte
          e_bb_out(i,k,j,nv)=ebu(ii,k,nv) * coef_bb_dc(i,j)
    enddo
    enddo
    enddo
    endif

    if (do_mpas_sna) then
      call mpas_log_write('Calling SNA driver')
      call mpas_smoke_tactic_sna_driver( &
           ktau, dt, chem, num_chem,     &
           relhum, t_phy, dz8w, rho_phy, &
           nifa, nwfa, hno3_bkgd,        &
           swdown, coszen,               &
           ids, ide, jds, jde, kds, kde, &
           ims, ime, jms, jme, kms, kme, &
           its, ite, jts, jte, kts, kte)
    endif

    ! Simple SOA scheme, 1 = total SOA only, 2 = BB-SOA, Anthropogenic-SOA
    !Minsu Choi CIRES/NOAA GSL
    if (config_soa_scheme > 0) then
       if (do_timing) call mpas_timer_start('soa_driver')
       select case (config_soa_scheme)
       case (1)
         call mpas_log_write('Calling simple SOA driver: Total SOA only')
         call simple_soa(dt, chem, num_chem, swdown, coszen, &
              ids, ide, jds, jde, kds, kde,                 &
              ims, ime, jms, jme, kms, kme,                 &
              its, ite, jts, jte, kts, kte                  )
       case (2)
         call mpas_log_write('Calling simple SOA driver: BB-SOA, Ant-SOA')
         call simple_soa_voc(dt, chem, num_chem, swdown, coszen,  &
              num_bb_pt,myrank,bb_pt_rank,bb_pt_local_cell_idx,   &
              xlat, area, rho_phy, dz8w,                          &
              ebu(:,:,index_e_bb_in_co),                          &
              e_ant_out(:,:,:,index_e_ant_out_co),                &               
              p_bbvoc, p_antvoc,                                  &
              p_bbsoa, p_antsoa,                                  &
              e_bio_in, kbio, num_e_bio_in,                       &
              index_e_bio_in_ISOP,                                &
              index_e_bio_in_TERP,                                &
              index_e_bio_in_SESQ,                                &
              p_biovoc, p_biosoa,                                 &
              julday,                                             &
              ids, ide, jds, jde, kds, kde,                       &
              ims, ime, jms, jme, kms, kme,                       &
              its, ite, jts, jte, kts, kte                              )
       case default
          call mpas_log_write('WARNING: unknown config_soa_scheme. SOA driver skipped.', &
                              messageType=MPAS_LOG_WARN)
       end select
       if (do_timing) call mpas_timer_stop('soa_driver')
    endif 

    if (config_mp_aero_emission .and. present(nwfa2d) .and. present(nifa2d)) then

    do j=jts,jte
    do i=its,ite
      em_dust     (i,j)=e_dust_out(i,kts,j,index_e_dust_out_dust_fine )*0.05     ! ug/m2/s
      em_seas     (i,j)=e_ss_out  (i,kts,j,index_e_ss_out_ssalt_fine  )          ! ug/m2/s
      em_fire_oc  (i,j)=e_bb_out  (i,kts,j,index_e_bb_out_smoke_fine  )          ! ug/m2/s
      em_antho_oc (i,j)=e_ant_out (i,kts,j,index_e_ant_out_unspc_fine )          ! ug/m2/s
      em_antho_oc (i,j)=min(em_antho_oc (i,j)*0.2*0.05,0.002)
      em_fire_oc  (i,j)=min(em_fire_oc  (i,j)*0.01,0.05)
      em_seas     (i,j)=em_seas     (i,j)*0.05
    enddo
    enddo

      call  mp_aero_emission(em_dust,em_fire_oc,em_antho_oc,em_seas,        &
            dt, xland, nwfa2d, nifa2d, rri, dz8w,                           &
            ids,ide, jds,jde, kds,kde,                                      &
            ims,ime, jms,jme, kms,kme,                                      &
            its,ite, jts,jte, kts,kte                                       )
    endif
    
 end subroutine mpas_smoke_driver

 subroutine mpas_smoke_prep(                                                &
        do_mpas_smoke,                                                      &
        ktau, nlcat,cp,ebb_dcycle,EBB,ebb_min,                              &!JR added EBB
        xland,xlat,xlong,ivgtyp,isltyp,landusef,                             &
        snowh,u10,v10,wind10m,t2m,dpt2m,wetness,hwp,hwp_day_avg,            &
        hwp_method, totprcp_prev24, swdown, hpbl2d, curr_secs,               & ! SRB: added for HWP calcs
        windgustpot, uspdavg2d,                                             & !SRB
        index_e_bb_in_smoke_fine,num_e_bb_in,kfire, & !e_bb_in,                 &
        t_phy,u_phy,v_phy,p_phy,pi_phy,z_at_w,                              &
        dz8w,dz8w_flip,                                                     &
        rho_phy,qv,relhum,rh2m,rri,                                         &
        wind_phy,theta_phy,zmid,kpbl,kpbl_thetav,                           &
        peak_hr,coef_bb_dc,fire_hist,                                       &
        lu_nofire, lu_qfire, lu_sfire, fire_type,                           &
        ids,ide, jds,jde, kds,kde,                                          &
        ims,ime, jms,jme, kms,kme,                                          &
        its,ite, jts,jte, kts,kte                                           )

    !intent arguments:
    integer,intent(in):: ids,ide,jds,jde,kds,kde,                           &
                         ims,ime,jms,jme,kms,kme,                           &
                         its,ite,jts,jte,kts,kte

    integer,intent(in)     :: ktau, nlcat,ebb_dcycle,                       &
                              kfire, num_e_bb_in, index_e_bb_in_smoke_fine
    !JR st
    integer, intent(in)     :: EBB  
    !JR ends  
    logical,intent(in)     :: do_mpas_smoke
    real(RKIND),intent(in) :: cp, ebb_min
    integer,intent(in), dimension(ims:ime, jms:jme) :: isltyp, ivgtyp
    real(RKIND),intent(in),   dimension(ims:ime, nlcat, jms:jme) :: landusef

    real(RKIND),intent(in),   dimension(ims:ime, jms:jme) :: xland, xlat, xlong,                   &
                                        snowh, u10, v10, t2m, dpt2m, wetness
    real(RKIND),intent(in),   dimension(ims:ime, jms:jme) :: swdown 
    real(RKIND),intent(in),   dimension(ims:ime, jms:jme) :: totprcp_prev24 ! SRB: added for HWP calcs
    integer,intent(in)                                    :: hwp_method
    real(RKIND)                                           :: curr_secs 
    real(RKIND),intent(in),   dimension(ims:ime, kms:kme, jms:jme) :: qv, z_at_w,                  &
                                        p_phy, t_phy, u_phy, v_phy, pi_phy, rho_phy, dz8w
    real(RKIND),intent(out),  dimension(ims:ime, kms:kme, jms:jme) :: zmid, wind_phy,theta_phy,   &
                                       relhum, rri, dz8w_flip
    integer    ,intent(out),  dimension(ims:ime, jms:jme) :: fire_type, kpbl_thetav
    integer    ,intent(in),   dimension(ims:ime, jms:jme) :: kpbl
    real(RKIND),intent(out),  dimension(ims:ime, jms:jme) :: lu_nofire, lu_qfire, lu_sfire
    real(RKIND),intent(out),  dimension(ims:ime, jms:jme) :: fire_hist, peak_hr, hwp_day_avg
    real(RKIND),intent(inout),dimension(ims:ime,jms:jme),optional :: hwp, coef_bb_dc
    real(RKIND),intent(out),  dimension(ims:ime, jms:jme) :: wind10m, rh2m
!    real(RKIND),intent(in),   dimension(ims:ime,1:kfire,jms:jme,1:num_e_bb_in),optional :: e_bb_in
    real(RKIND),intent(out),  dimension(ims:ime, jms:jme) :: hpbl2d

    !local variables
    real(RKIND), parameter :: delta_theta4gust = 0.5
    real(RKIND) :: theta, wdgust, snoweq, term2, term3
    real(RKIND) :: SFCWIND,WIND,DELWIND,DZ
!    real(RKIND), dimension(ims:ime, jms:jme) :: 
    real(RKIND), dimension(ims:ime, kms:kme, jms:jme) :: thetav

    integer :: i, j, k, k1, nv, hour_int, kpbl2
    real(RKIND) :: precip_factor, wet_fact, precip_tot
    real(RKIND), dimension(ims:ime, jms:jme) ::  totprcp, ter ! SRB: placeholder for now
    real(RKIND), intent(out), dimension(ims:ime, jms:jme) ::  windgustpot, uspdavg2d
  

    if ( do_mpas_smoke ) then
       if (ktau==1) then
         do j=jts,jte
         do i=its,ite
           fire_hist   (i,j) = 1._RKIND
           coef_bb_dc  (i,j) = 1._RKIND
           if (xlong(i,j)<230.) then
               peak_hr(i,j)= 0.0* 3600.     ! peak at 24 UTC, fires in Alaska
           elseif(xlong(i,j)<245.) then
               peak_hr(i,j)= 23.0* 3600.
           elseif (xlong(i,j)<260.) then
               peak_hr(i,j)= 22.0* 3600.    ! peak at 22 UTC, fires in the western US
           elseif (xlong(i,j)<275.) then
               peak_hr(i,j)= 21.0* 3600.
           elseif (xlong(i,j)<290.) then    ! peak at 20 UTC, fires in the eastern US
               peak_hr(i,j)= 20.0* 3600.
           else
               peak_hr(i,j)= 19.0* 3600.
           endif
         enddo
         enddo
       endif
    endif

    do j=jts,jte
    do k=kts,kte
    do i=its,ite
      zmid(i,k,j)=z_at_w(i,k,j)
    enddo
    enddo
    enddo

    do j=jts,jte
    do k=kts,kte
    do i=its,ite
      theta_phy(i,k,j) = t_phy(i,k,j)/pi_phy(i,k,j)*cp
      wind_phy(i,k,j) = sqrt(u_phy(i,k,j)**2. + v_phy(i,k,j)**2.)
      rri(i,k,j) = 1._RKIND/rho_phy(i,k,j)
    enddo
    enddo
    enddo

    ! Calculate relative humidity [0.1 -- 0.95]
    do j=jts,jte
    do k=kts,kte
    do i=its,ite
         relhum(i,k,j) = max(.1_RKIND,MIN( .95_RKIND, qv(i,k,j) / &
               (3.80_RKIND*exp(17.27_RKIND*(t_phy(i,k,j)-273._RKIND)/ &
               (t_phy(i,k,j)-36._RKIND))/(.01_RKIND*p_phy(i,k,j)))))
    enddo
    enddo
    enddo

    ! JLS, TODO, lightning flashrate
    do j=jts,jte
    do i=its,ite
       rh2m(i,j) = relhum(i,1,j)
! TODO, JLS, check
!       rh2m(i,j) = EXP((17.625_RKIND*(dpt2m(i,j)+273.15_RKIND))/(243.04_RKIND+(dpt2m(i,j)+273.15_RKIND))) / &
!                   EXP((17.625_RKIND*(t2m(i,j)+273.15_RKIND))/(243.04_RKIND+(t2m(i,j)+273.15_RKIND)))
    enddo
    enddo
    

    !---- Calculate PBLH and K-PBL based on virtual potential temperature profile
    !---- First calculate THETAV
    do j = jts,jte
    do k = kts,kte
    do i = its,ite
       theta = t_phy(i,k,j) * (1.E5_RKIND/p_phy(i,k,j))**0.286_RKIND
       thetav(i,k,j) = theta * (1._RKIND + 0.61_RKIND * qv(i,k,j))
       dz8w_flip(i,k,j)   = dz8w(i,kte-k+kts,j)
    enddo
    enddo
    enddo
    !---- Now use the UPP code to deterimine the height and level
    do i = its, ite
    do j = jts, jte
       if ( thetav(i,kts+1,j) .lt. ( thetav(i,kts,j) + delta_theta4gust) ) then
          do k = kts+1, kte
             k1 = k
!--- give theta-v at the sfc a 0.5K boost in the PBLH definition
             if ( thetav(i,kts+k-1,j) .gt. ( thetav(i,kts,j) + delta_theta4gust) ) then
                exit
             endif
          enddo
          kpbl_thetav(i,j) = k1
       else
          kpbl_thetav(i,j) = kts + 1
       endif
   enddo
   enddo

    if (do_mpas_smoke) then
      !RAR: change this to the fractional LU type; fire_type: 0- no fires, 1- Ag
      ! or urban fires, 2- prescribed fires in wooded area, 3- wildfires
       !JR st
       !if (ebb_dcycle==2) then
       if (ebb_dcycle == -1 .and. (EBB == 2 .or. EBB == 3)) then
       !JR ends        
         do j=jts,jte
         do i=its,ite
!           if (e_bb_in(i,1,j,index_e_bb_in_smoke_fine)<ebb_min) then
!              fire_type(i,j) = 0
!              lu_nofire(i,j) = 1.0
!           else
             ! Permanent wetlands, snow/ice, water, barren tundra:
             lu_nofire(i,j)= landusef(i,11,j) + landusef(i,15,j) + landusef(i,17,j) + landusef(i,20,j)
             ! cropland, urban, cropland/natural mosaic, barren and sparsely
             ! vegetated and non-vegetation areas:
             lu_qfire(i,j) = lu_nofire(i,j) + landusef(i,12,j) + landusef(i,13,j) + landusef(i,14,j) + landusef(i,16,j)
             ! Savannas and grassland fires, these fires last longer than the Ag fires:
             lu_sfire(i,j) = lu_qfire(i,j) + landusef(i,8,j) + landusef(i,9,j) + landusef(i,10,j)
             if (lu_nofire(i,j)>0.95) then ! no fires
               fire_type(i,j) = 0
             else if (lu_qfire(i,j)>0.9) then   ! Ag. and urban fires
               fire_type(i,j) = 1
             else if (xlong(i,j)>260. .AND. xlat(i,j)>25. .AND. xlat(i,j)<41.) then
               fire_type(i,j) = 2    ! slash burn and wildfires in the east, eastern temperate forest ecosystem
             else if (lu_sfire(i,j)>0.8) then
               fire_type(i,j) = 3    ! savanna and grassland fires
             else
               fire_type(i,j) = 4    ! potential wildfires
             end if
!           end if
         end do
         end do
       endif ! ebb_dycycle == 2
   

! TODO - JLS add HWP options 
!---- Calculate wind gust potential and average boundary layer wind
       do i = its,ite
       do j = jts,jte
          ter(i,j) = z_at_w(i,kts,j)  ! SRB: placeholder for now
          SFCWIND          = sqrt(u10(i,j)**2+v10(i,j)**2)
          windgustpot(i,j) = SFCWIND
          uspdavg2d(i,j)   = SFCWIND
           ! SRB - Adding safeguard for kpbl for first timestep
           if (ktau==1) then
              kpbl2 = kpbl_thetav(i,j)
           else 
              kpbl2 = kpbl(i,j)
           endif

          if (kpbl2+1 .ge. kts+1 ) then
             do k=kts+1,kpbl2+1   ! Use kpbl from MYNN
                WIND = wind_phy(i,k,j) !sqrt(us3d(i,k,j)**2+vs3d(i,k,j)**2)
                uspdavg2d(i,j) = uspdavg2d(i,j) + WIND
                DELWIND = WIND - SFCWIND
                DZ = zmid(i,k,j) - ter(i,j)
                DELWIND = DELWIND*(1.0-MIN(0.5,DZ/2000.))
                windgustpot(i,j) = max(windgustpot(i,j),SFCWIND+DELWIND)
             enddo
          endif
          uspdavg2d(i,j)  =  uspdavg2d(i,j) / real(kpbl2)
          hpbl2d(i,j)     =  z_at_w(i,kpbl2,j) - z_at_w(i,kts,j) ! From MYNN
       enddo
       enddo

       hour_int = floor(curr_secs/3600._RKIND)
       precip_factor  = 2.5_RKIND + real(hour_int, kind=RKIND)*2.5_RKIND/24._RKIND

       !do i=its, ite
       !do j=jts, jte
           !totprcp_prev24 (i,j) = 0._RKIND
       totprcp = 0._RKIND  ! SRB: placeholder for now
       !enddo
       !enddo

       do i=its, ite
       do j=jts, jte
         if (xland(i,j) .eq. 0) then
            wet_fact=landusef(i,17,j)
         else
            wet_fact=1._RKIND
         endif

         wind10m(i,j) = sqrt(u10(i,j)**2.+v10(i,j)**2.)
         wdgust  = max(wind10m(i,j),3._RKIND) ! SRB: =SFCIWND2 in RRFSv1

         SELECT CASE (hwp_method)
         CASE(1)
           ! SRB: HWP calculation used in RRFSv1
           !JR st
           !if (ebb_dcycle .eq. 2) then
           if (ebb_dcycle == -1 .and. (EBB == 2 .or. EBB == 3)) then
           !JR ends        
              precip_tot = totprcp(i,j)+totprcp_prev24(i,j)
           else
              precip_tot = totprcp(i,j)
           endif
           hwp(i,j) =  0.022_RKIND*max(precip_factor-(precip_tot*1.e+3_RKIND),0._RKIND)/precip_factor * &
                       ((1._RKIND-wetness(i,j)*wet_fact)**0.51_RKIND) *                                                      &
                       (wdgust*hpbl2d(i,j))**0.57 *                                                                          &
                       MIN(25.0_RKIND,MAX(15._RKIND,t2m(i,j)-dpt2m(i,j)))**0.74 *                                            &
                       MIN(3._RKIND, 1._RKIND + swdown(i,j)/250._RKIND)**0.18
         CASE(2)
           
           snoweq  =max((25._RKIND - snowh(i,j))/25._RKIND,0._RKIND)
!         term2   = max(t2m(i,j)-dpt2m(i,j),15._RKIND)**1.03 ! TODO, floating point exception
           term2   = 15._RKIND
           term3   = (1._RKIND-wetness(i,j))**0.4
           hwp(i,j)= 0.177_RKIND * wdgust**0.97 * term2 * ((1._RKIND-wetness(i,j))**0.4) * snoweq

         CASE DEFAULT
         END SELECT
         hwp_day_avg(i,j)=hwp(i,j)

       enddo
       enddo
    endif ! do_mpas_smoke
   

  end subroutine mpas_smoke_prep
  end module mpas_smoke_wrapper
