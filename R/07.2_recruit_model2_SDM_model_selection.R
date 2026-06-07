# 07_recruit_SDM_covariates

# This script fits candidate recruit SDMs while incorporating the effect of 
# SSB and processed glorys covariates.

# First step is to source the 06 script to prepare the data inputs
source(here::here("R", "06_recruit_SDM_data_prep.R"))

#### Beyond optimal model ####
# You can't have a year effect along with all of the other fixed effects 
# that vary annually, otherwise you will get a system is computationally
# singular error
recruits_model2_beyond_optimal <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                       as.factor(Pass) +
                                       depth_scaled + 
                                         mean_temp +
                                       pre_conditioning_temp + 
                                       beutiSTI +
                                       # weighted_ln_deep +
                                         northward_transport_index:lat_scaled_cog,
                                       
                                         feb_may_mean_npp_surface +
                                         jun_sep_mean_npp_surface +
                                       female_SSB,
                                     data = recruits_model2,
                                     mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                     time = "year", # extra_time = c(2020),
                                     spatial = "off",
                                     spatiotemporal = "off",
                                     offset = log(recruits_model2$area_swept),
                                     # anisotropy = TRUE,
                                     family = Gamma(link = "log"))


####################### Random effects structure ################################

# Candidate models:
# Model 1: Spatial ON + Spatiotemporal iid (anisotropic)
# Model 2: Spatial ON + Spatiotemporal AR1 (anisotropic)
# Model 3: Spatial ON + Spatiotemporal AR1 (isotropic)
# Model 4: Spatial OFF + Spatiotemporal AR1 (isotropic)
# Model 5: Spatial OFF + Spatiotemporal AR1 (anisotropic)
# Model 6: Spatial OFF + Spatiotemporal iid (anisotropic)
# Model 7: Spatial OFF + Spatiotemporal iid (isotropic)
# Model 8: Spatial ON + Spatiotemporal OFF (isotropic)
# Model 9: Spatial ON + Spatiotemporal iid (isotropic)
# Model 10: Spatial ON + Spatiotemporal OFF (anisotropic)	
# Model 11: Spatial OFF + Spatiotemporal OFF



#### Model 1: Spatial ON + Spatiotemporal iid (anisotropic) ####
m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                   as.factor(Pass) +
                                                   depth_scaled + 
                                                   pre_conditioning_temp + 
                                                   beutiSTI + beutiTUMI +
                                                   mean_nor_cope + 
                                                   weighted_ln_deep +
                                                   
                                                   female_SSB,
                                                 data = recruits_model2,
                                                 mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                 time = "year", # extra_time = c(2020),
                                                 spatial = "on",
                                                 spatiotemporal = "iid",
                                                 share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                 anisotropy = TRUE,
                                                 family = Gamma(link = "log"))
# examine model summary
sanity(m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso) 
m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso_AIC <- AIC(m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso)

saveRDS(m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso, file = here::here("outputs", "recruits_model2_candidate_models", "m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso.rds"))

#### Model 2: Spatial ON + Spatiotemporal AR1 (anisotropic) ####

m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                   as.factor(Pass) +
                                                   depth_scaled + 
                                                   pre_conditioning_temp + 
                                                   beutiSTI + beutiTUMI +
                                                   mean_nor_cope + 
                                                   weighted_ln_deep +
                                                   
                                                   female_SSB,
                                                 data = recruits_model2,
                                                 mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                 time = "year", extra_time = c(2020),
                                                 spatial = "on",
                                                 spatiotemporal = "ar1",
                                                 share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                 anisotropy = TRUE,
                                                 family = Gamma(link = "log"))
# examine model summary
sanity(m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso)
m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso_AIC <- AIC(m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso)
saveRDS(m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso, file = here::here("outputs", "recruits_model2_candidate_models", "m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso.rds"))


#### Model 3: Spatial ON + Spatiotemporal AR1 (isotropic) ####
m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                 as.factor(Pass) +
                                                 depth_scaled + 
                                                 pre_conditioning_temp + 
                                                 beutiSTI + beutiTUMI +
                                                 mean_nor_cope + 
                                                 weighted_ln_deep +
                                                 
                                                 female_SSB,
                                               data = recruits_model2,
                                               mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                               time = "year", extra_time = c(2020),
                                               spatial = "on",
                                               spatiotemporal = "ar1",
                                               share_range = FALSE, offset = log(recruits_model2$area_swept),
                                               anisotropy = FALSE,
                                               family = Gamma(link = "log"))
# examine model summary
sanity(m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso) 
m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso_AIC <- AIC(m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso)
saveRDS(m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso, file = here::here("outputs", "recruits_model2_candidate_models", "m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso.rds"))

#### Model 4: Spatial OFF + Spatiotemporal AR1 (isotropic) ####
## issues! Maybe it's because I have share_range = FALSE with spatial off? ##
m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                  as.factor(Pass) +
                                                  depth_scaled + 
                                                  pre_conditioning_temp + 
                                                  beutiSTI + beutiTUMI +
                                                  mean_nor_cope + 
                                                  weighted_ln_deep +
                                                  
                                                  female_SSB,
                                                data = recruits_model2,
                                                mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                time = "year", extra_time = c(2020),
                                                spatial = "off",
                                                spatiotemporal = "ar1",
                                                share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                anisotropy = FALSE,
                                                family = Gamma(link = "log"))
# examine model summary
sanity(m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso) 
m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso_AIC <- AIC(m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso)

saveRDS(m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso, file = here::here("outputs", "recruits_model2_candidate_models", "m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso.rds"))

#### Model 5: Spatial OFF + Spatiotemporal AR1 (anisotropic) ####
m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                    as.factor(Pass) +
                                                    depth_scaled + 
                                                    pre_conditioning_temp + 
                                                    beutiSTI + beutiTUMI +
                                                    mean_nor_cope + 
                                                    weighted_ln_deep +
                                                    
                                                    female_SSB,
                                                  data = recruits_model2,
                                                  mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                  time = "year", extra_time = c(2020),
                                                  spatial = "off",
                                                  spatiotemporal = "ar1",
                                                  share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                  anisotropy = TRUE,
                                                  family = Gamma(link = "log"))
# examine model summary
sanity(m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso)
m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso_AIC <- AIC(m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso)

saveRDS(m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso, file = here::here("outputs", "recruits_model2_candidate_models", "m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso.rds"))

#### Model 6: Spatial OFF + Spatiotemporal iid (anisotropic) ####
## issues! Maybe it's because I have share_range = FALSE with spatial off? ##
m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                    as.factor(Pass) +
                                                    depth_scaled + 
                                                    pre_conditioning_temp + 
                                                    beutiSTI + beutiTUMI +
                                                    mean_nor_cope + 
                                                    weighted_ln_deep +
                                                    
                                                    female_SSB,
                                                  data = recruits_model2,
                                                  mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                  time = "year", # extra_time = c(2020),
                                                  spatial = "off",
                                                  spatiotemporal = "iid",
                                                  share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                  anisotropy = TRUE,
                                                  family = Gamma(link = "log"))
# examine model summary
sanity(m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso) 
m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso_AIC <- AIC(m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso)

saveRDS(m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso, file = here::here("outputs", "recruits_model2_candidate_models", "m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso.rds"))

#### Model 7: Spatial OFF + Spatiotemporal iid (isotropic) ####
m7_recruits_model2_spatial_off_spatiotemporal_iid_iso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                  as.factor(Pass) +
                                                  depth_scaled + 
                                                  pre_conditioning_temp + 
                                                  beutiSTI + beutiTUMI +
                                                  mean_nor_cope + 
                                                  weighted_ln_deep +
                                                  
                                                  female_SSB,
                                                data = recruits_model2,
                                                mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                time = "year", extra_time = c(2020),
                                                spatial = "off",
                                                spatiotemporal = "iid",
                                                share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                anisotropy = FALSE,
                                                family = Gamma(link = "log"))
# examine model summary
sanity(m7_recruits_model2_spatial_off_spatiotemporal_iid_iso) 
m7_recruits_model2_spatial_off_spatiotemporal_iid_iso_AIC <- AIC(m7_recruits_model2_spatial_off_spatiotemporal_iid_iso)

saveRDS(m7_recruits_model2_spatial_off_spatiotemporal_iid_iso, file = here::here("outputs", "recruits_model2_candidate_models", "m7_recruits_model2_spatial_off_spatiotemporal_iid_iso.rds"))

#### Model 8: Spatial ON + Spatiotemporal OFF (isotropic) ####
m8_recruits_model2_spatial_on_spatiotemporal_off_iso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                 as.factor(Pass) +
                                                 depth_scaled + 
                                                 pre_conditioning_temp + 
                                                 beutiSTI + beutiTUMI +
                                                 mean_nor_cope + 
                                                 weighted_ln_deep +
                                                 
                                                 female_SSB,
                                               data = recruits_model2,
                                               mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                               time = "year", # extra_time = c(2020),
                                               spatial = "on",
                                               spatiotemporal = "off",
                                               share_range = FALSE, offset = log(recruits_model2$area_swept),
                                               anisotropy = FALSE,
                                               family = Gamma(link = "log"))
# examine model summary
sanity(m8_recruits_model2_spatial_on_spatiotemporal_off_iso) 
m8_recruits_model2_spatial_on_spatiotemporal_off_iso_AIC <- AIC(m8_recruits_model2_spatial_on_spatiotemporal_off_iso)

saveRDS(m8_recruits_model2_spatial_on_spatiotemporal_off_iso, file = here::here("outputs", "recruits_model2_candidate_models", "m8_recruits_model2_spatial_on_spatiotemporal_off_iso.rds"))

#### Model 9: Spatial ON + Spatiotemporal iid (isotropic) ####
m9_recruits_model2_spatial_on_spatiotemporal_iid_iso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                 as.factor(Pass) +
                                                 depth_scaled + 
                                                 pre_conditioning_temp + 
                                                 beutiSTI + beutiTUMI +
                                                 mean_nor_cope + 
                                                 weighted_ln_deep +
                                                 
                                                 female_SSB,
                                               data = recruits_model2,
                                               mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                               time = "year", # extra_time = c(2020),
                                               spatial = "on",
                                               spatiotemporal = "iid",
                                               share_range = FALSE, offset = log(recruits_model2$area_swept),
                                               anisotropy = FALSE,
                                               family = Gamma(link = "log"))
# examine model summary
sanity(m9_recruits_model2_spatial_on_spatiotemporal_iid_iso) 
m9_recruits_model2_spatial_on_spatiotemporal_iid_iso_AIC <- AIC(m9_recruits_model2_spatial_on_spatiotemporal_iid_iso)

saveRDS(m9_recruits_model2_spatial_on_spatiotemporal_iid_iso, file = here::here("outputs", "recruits_model2_candidate_models", "m9_recruits_model2_spatial_on_spatiotemporal_iid_iso.rds"))

#### Model 10: Spatial ON + Spatiotemporal OFF (anisotropic)	###

## issues! Maybe it's because I have share_range = FALSE with spatial off? ##

m10_recruits_model2_spatial_on_spatiotemporal_off_aniso <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                                    as.factor(Pass) +
                                                    depth_scaled + 
                                                    pre_conditioning_temp + 
                                                    beutiSTI + beutiTUMI +
                                                    mean_nor_cope + 
                                                    weighted_ln_deep +
                                                    
                                                    female_SSB,
                                                  data = recruits_model2,
                                                  mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                  time = "year", # extra_time = c(2020),
                                                  spatial = "on",
                                                  spatiotemporal = "off",
                                                  share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                  anisotropy = TRUE,
                                                  family = Gamma(link = "log"))
# examine model summary
sanity(m10_recruits_model2_spatial_on_spatiotemporal_off_aniso) 
m10_recruits_model2_spatial_on_spatiotemporal_off_aniso_AIC <- AIC(m10_recruits_model2_spatial_on_spatiotemporal_off_aniso)

saveRDS(m10_recruits_model2_spatial_on_spatiotemporal_off_aniso, file = here::here("outputs", "recruits_model2_candidate_models", "m10_recruits_model2_spatial_on_spatiotemporal_off_aniso.rds"))

#### Model 11: Spatial OFF + Spatiotemporal OFF ###
m11_recruits_model2_spatial_off_spatiotemporal_off <- sdmTMB(total_recruits ~ 0 + # year_factor + 
                                               as.factor(Pass) +
                                               depth_scaled + 
                                               pre_conditioning_temp + 
                                               beutiSTI + beutiTUMI +
                                               mean_nor_cope + 
                                               weighted_ln_deep +
                                               
                                               female_SSB,
                                             data = recruits_model2,
                                             mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                             time = "year", # extra_time = c(2020),
                                             spatial = "off",
                                             spatiotemporal = "off",
                                             share_range = FALSE, offset = log(recruits_model2$area_swept),
                                             # anisotropy = FALSE,
                                             family = Gamma(link = "log"))
# examine model summary
sanity(m11_recruits_model2_spatial_off_spatiotemporal_off) 
m11_recruits_model2_spatial_off_spatiotemporal_off_AIC <- AIC(m11_recruits_model2_spatial_off_spatiotemporal_off)
saveRDS(m11_recruits_model2_spatial_off_spatiotemporal_off, file = here::here("outputs", "recruits_model2_candidate_models", "m11_recruits_model2_spatial_off_spatiotemporal_off.rds"))

#### Random Effects Model comparison table ####
recruits_model2_random_effects_model_comparison_table <- data.frame(model = c("Model 1: Spatial ON + Spatiotemporal iid (anisotropic)",
                                                                              "Model 2: Spatial ON + Spatiotemporal AR1 (anisotropic)",
                                                                              "Model 3: Spatial ON + Spatiotemporal AR1 (isotropic)",
                                                                              "Model 4: Spatial OFF + Spatiotemporal AR1 (isotropic)",
                                                                              "Model 5: Spatial OFF + Spatiotemporal AR1 (anisotropic)",
                                                                              "Model 6: Spatial OFF + Spatiotemporal iid (anisotropic)",
                                                                              "Model 7: Spatial OFF + Spatiotemporal iid (isotropic)",
                                                                              "Model 8: Spatial ON + Spatiotemporal OFF (isotropic)",
                                                                              "Model 9: Spatial ON + Spatiotemporal iid (isotropic)", 
                                                                              "Model 10: Spatial ON + Spatiotemporal OFF (anisotropic)", 
                                                                              "Model 11: Spatial OFF + Spatiotemporal OFF"),
                                                                    AIC = c(m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso_AIC,
                                                                            m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso_AIC,
                                                                            m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso_AIC,
                                                                            m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso_AIC,
                                                                            m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso_AIC,
                                                                            m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso_AIC,
                                                                            m7_recruits_model2_spatial_off_spatiotemporal_iid_iso_AIC,
                                                                            m8_recruits_model2_spatial_on_spatiotemporal_off_iso_AIC,
                                                                            m9_recruits_model2_spatial_on_spatiotemporal_iid_iso_AIC,
                                                                            m10_recruits_model2_spatial_on_spatiotemporal_off_aniso_AIC,
                                                                            m11_recruits_model2_spatial_off_spatiotemporal_off_AIC)) 
# cAIC = c(m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso_cAIC,
#          m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso_cAIC,
#          m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso_cAIC,
#          m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso_cAIC,
#          m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso_cAIC,
#          m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso_cAIC,
#          m7_recruits_model2_spatial_off_spatiotemporal_iid_iso_cAIC,
#          m8_recruits_model2_spatial_on_spatiotemporal_off_iso_cAIC,
#          m9_recruits_model2_spatial_on_spatiotemporal_iid_iso_cAIC,
#          m10_recruits_model2_spatial_on_spatiotemporal_off_aniso_cAIC,
#          NA))

write.csv(recruits_model2_random_effects_model_comparison_table, here::here("outputs", "recruits_model2_candidate_models", "recruits_sdm_RE_comp_table.csv"))

arrange(recruits_model2_random_effects_model_comparison_table, AIC)
# arrange(recruits_random_effects_model_comparison_table, cAIC)


#### Calculate cAIC ####

m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso_cAIC <- cAIC(m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso)
m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso_cAIC <- cAIC(m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso)
m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso_cAIC <- cAIC(m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso)
m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso_cAIC <- cAIC(m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso)
m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso_cAIC <- cAIC(m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso)
m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso_cAIC <- cAIC(m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso)
m7_recruits_model2_spatial_off_spatiotemporal_iid_iso_cAIC <- cAIC(m7_recruits_model2_spatial_off_spatiotemporal_iid_iso)
m8_recruits_model2_spatial_on_spatiotemporal_off_iso_cAIC <- cAIC(m8_recruits_model2_spatial_on_spatiotemporal_off_iso)
m9_recruits_model2_spatial_on_spatiotemporal_iid_iso_cAIC <- cAIC(m9_recruits_model2_spatial_on_spatiotemporal_iid_iso)
m10_recruits_model2_spatial_on_spatiotemporal_off_aniso_cAIC <- cAIC(m10_recruits_model2_spatial_on_spatiotemporal_off_aniso)
# m11_recruits_model2_spatial_off_spatiotemporal_off_cAIC <- cAIC(m11_recruits_model2_spatial_off_spatiotemporal_off)

recruits_model2_random_effects_model_comparison_table <- data.frame(model = c("Model 1: Spatial ON + Spatiotemporal iid (anisotropic)",
                                                                              "Model 2: Spatial ON + Spatiotemporal AR1 (anisotropic)",
                                                                              "Model 3: Spatial ON + Spatiotemporal AR1 (isotropic)",
                                                                              "Model 4: Spatial OFF + Spatiotemporal AR1 (isotropic)",
                                                                              "Model 5: Spatial OFF + Spatiotemporal AR1 (anisotropic)",
                                                                              "Model 6: Spatial OFF + Spatiotemporal iid (anisotropic)",
                                                                              "Model 7: Spatial OFF + Spatiotemporal iid (isotropic)",
                                                                              "Model 8: Spatial ON + Spatiotemporal OFF (isotropic)",
                                                                              "Model 9: Spatial ON + Spatiotemporal iid (isotropic)", 
                                                                              "Model 10: Spatial ON + Spatiotemporal OFF (anisotropic)", 
                                                                              "Model 11: Spatial OFF + Spatiotemporal OFF"),
                                                                    AIC = c(m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso_AIC,
                                                                            m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso_AIC,
                                                                            m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso_AIC,
                                                                            m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso_AIC,
                                                                            m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso_AIC,
                                                                            m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso_AIC,
                                                                            m7_recruits_model2_spatial_off_spatiotemporal_iid_iso_AIC,
                                                                            m8_recruits_model2_spatial_on_spatiotemporal_off_iso_AIC,
                                                                            m9_recruits_model2_spatial_on_spatiotemporal_iid_iso_AIC,
                                                                            m10_recruits_model2_spatial_on_spatiotemporal_off_aniso_AIC,
                                                                            m11_recruits_model2_spatial_off_spatiotemporal_off_AIC),
cAIC = c(m1_recruits_model2_spatial_on_spatiotemporal_iid_aniso_cAIC,
         m2_recruits_model2_spatial_on_spatiotemporal_ar1_aniso_cAIC,
         m3_recruits_model2_spatial_on_spatiotemporal_ar1_iso_cAIC,
         m4_recruits_model2_spatial_off_spatiotemporal_ar1_iso_cAIC,
         m5_recruits_model2_spatial_off_spatiotemporal_ar1_aniso_cAIC,
         m6_recruits_model2_spatial_off_spatiotemporal_iid_aniso_cAIC,
         m7_recruits_model2_spatial_off_spatiotemporal_iid_iso_cAIC,
         m8_recruits_model2_spatial_on_spatiotemporal_off_iso_cAIC,
         m9_recruits_model2_spatial_on_spatiotemporal_iid_iso_cAIC,
         m10_recruits_model2_spatial_on_spatiotemporal_off_aniso_cAIC,
         NA))

write.csv(recruits_model2_random_effects_model_comparison_table, here::here("outputs", "recruits_model2_candidate_models", "recruits_sdm_RE_comp_table.csv"))

#### Fixed effects model selection ####
model2_covariates <- c(
  "pre_conditioning_temp",
  "mean_temp",
  "feb_may_mean_npp_surface",
  "jun_sep_mean_npp_surface",
  "feb_may_mean_temp_surface",
  "jun_sep_mean_temp_surface",
  "northward_transport_index:lat_scaled_cog"
)

# generate all possible combinations
model2_combo_matrix <- expand.grid(rep(list(c(FALSE, TRUE)), length(model2_covariates)))
colnames(model2_combo_matrix) <- model2_covariates

# use this grid to build a list of formulas
## print four different versions for four different SSB hypotheses

# 1. no effect of SSB
model2_formulas_noSSB <- apply(model2_combo_matrix, 1, function(row) {
  selected <- model2_covariates[as.logical(row)]
  if (length(selected) == 0) {
    "total_recruits ~ 0 + as.factor(Pass) + depth_scaled" 
  } else {
    paste("total_recruits ~ 0 + as.factor(Pass) + depth_scaled + ", paste(selected, collapse = " + "))
  }
})

# 2. effect of SSB by biogeographic province
model2_formulas_SSBprovince <- apply(model2_combo_matrix, 1, function(row) {
  selected <- model2_covariates[as.logical(row)]
  if (length(selected) == 0) {
    "total_recruits ~ 0 + as.factor(Pass) + depth_scaled + female_SSB" 
  } else {
    paste("total_recruits ~ 0 + as.factor(Pass) + depth_scaled + female_SSB +", paste(selected, collapse = " + "))
  }
})

# 3. coastwide effect of SSB (uniform intercept)
model2_formulas_SSBcoastwide <- apply(model2_combo_matrix, 1, function(row) {
  selected <- model2_covariates[as.logical(row)]
  if (length(selected) == 0) {
    "total_recruits ~ 0 + as.factor(Pass) + depth_scaled + female_SSB_north_central" 
  } else {
    paste("total_recruits ~ 0 + as.factor(Pass) + depth_scaled + female_SSB_north_central +", paste(selected, collapse = " + "))
  }
})

# 4. SVC effect of SSB
model2_formulas_SSBsvc <- apply(model2_combo_matrix, 1, function(row) {
  selected <- model2_covariates[as.logical(row)]
  if (length(selected) == 0) {
    "total_recruits ~ 0 + as.factor(Pass) + depth_scaled + female_SSB_north_central" 
  } else {
    paste("total_recruits ~ 0 + as.factor(Pass) + depth_scaled + female_SSB_north_central +", paste(selected, collapse = " + "))
  }
})

# Convert to actual formula objects
model2_noSSB_formula_list <- lapply(model2_formulas_noSSB, as.formula)
model2_SSBprovince_formula_list <- lapply(model2_formulas_SSBprovince, as.formula)
model2_SSBcoastwide_formula_list <- lapply(model2_formulas_SSBcoastwide, as.formula)
model2_SSBsvc_formula_list <- lapply(model2_formulas_SSBsvc, as.formula)


### Fit all models in a loop for each SSB hypothesis

## No effect of SSB
model2_noSSB_candidate_FE_models <- vector(mode = "list", length = length(model2_noSSB_formula_list))
names(model2_noSSB_candidate_FE_models) <- as.character(model2_noSSB_formula_list)
model2_noSSB_candidate_FE_models_AIC_table <- data.frame(model = 1:length(model2_noSSB_candidate_FE_models),
                                                   formula = as.character(model2_noSSB_formula_list),
                                                   AIC = NA)

# create a table to store fixed effects estimates
model2_noSSB_candidate_FE_models_tidy <- vector(mode = "list", length = length(model2_noSSB_candidate_FE_models))

for (i in 1:length(model2_noSSB_candidate_FE_models)){
  print(paste0("Model ", i))
  
  model2_noSSB_candidate_FE_models[[i]] <- sdmTMB(model2_noSSB_formula_list[[i]],
                                                  data = recruits_model2,
                                                  mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                  time = "year", extra_time = c(2020),
                                                  spatial = "off",
                                                  spatiotemporal = "iid",
                                                  share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                  anisotropy = FALSE,
                                                  family = Gamma(link = "log"))
  
  model2_noSSB_candidate_FE_models_AIC_table$AIC[i] <- AIC(model2_noSSB_candidate_FE_models[[i]])
  
  # store the fixed effect estimates
  model2_noSSB_candidate_FE_models_tidy[[i]] <- tidy(model2_noSSB_candidate_FE_models[[i]], conf.int = TRUE)
  
  # store the AIC scores
  model2_noSSB_candidate_FE_models_AIC_table$AIC[i] <- AIC(model2_noSSB_candidate_FE_models[[i]])
  
  # Export the two tables to save progress
  saveRDS(model2_noSSB_candidate_FE_models_tidy, file = here::here("outputs", "recruits_model2_candidate_models", "model2_noSSB_candidate_FE_models_tidy.rds"))
  write.csv(model2_noSSB_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                                          "model2_noSSB_candidate_FE_models_AIC_table.csv"), row.names = FALSE)
  
}
write.csv(model2_noSSB_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                                       "model2_noSSB_candidate_FE_models_AIC_table.csv"), row.names = FALSE)


## SSB effect by province
model2_SSBprovince_candidate_FE_models <- vector(mode = "list", length = length(model2_SSBprovince_formula_list))
names(model2_SSBprovince_candidate_FE_models) <- as.character(model2_SSBprovince_formula_list)
model2_SSBprovince_candidate_FE_models_AIC_table <- data.frame(model = 1:length(model2_SSBprovince_candidate_FE_models),
                                                         formula = as.character(model2_SSBprovince_formula_list),
                                                         AIC = NA)
# create a table to store fixed effects estimates
model2_SSBprovince_candidate_FE_models_tidy <- vector(mode = "list", length = length(model2_SSBprovince_candidate_FE_models))

for (i in 1:length(model2_SSBprovince_candidate_FE_models)){
  print(paste0("Model ", i))
  
  model2_SSBprovince_candidate_FE_models[[i]] <- sdmTMB(model2_SSBprovince_formula_list[[i]],
                                                        data = recruits_model2,
                                                        mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                        time = "year", extra_time = c(2020),
                                                        spatial = "off",
                                                        spatiotemporal = "iid",
                                                        share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                        anisotropy = FALSE,
                                                        family = Gamma(link = "log"))
  
  # store the fixed effect estimates
  model2_SSBprovince_candidate_FE_models_tidy[[i]] <- tidy(model2_SSBprovince_candidate_FE_models[[i]], conf.int = TRUE)
  
  # store the AIC scores
  model2_SSBprovince_candidate_FE_models_AIC_table$AIC[i] <- AIC(model2_SSBprovince_candidate_FE_models[[i]])
  
  # Export the two tables to save progress
  saveRDS(model2_SSBprovince_candidate_FE_models_tidy, file = here::here("outputs", "recruits_model2_candidate_models", "model2_SSBprovince_candidate_FE_models_tidy.rds"))
  write.csv(model2_SSBprovince_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                                   "model2_SSBprovince_candidate_FE_models_AIC_table.csv"), row.names = FALSE)
  
}
write.csv(model2_SSBprovince_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                                        "model2_SSBprovince_candidate_FE_models_AIC_table.csv"), row.names = FALSE)

saveRDS(model2_SSBprovince_candidate_FE_models_tidy, file = here::here("outputs", "recruits_model2_candidate_models", "model2_SSBprovince_candidate_FE_models_tidy.rds"))

## Coastwide SSB effect
model2_SSBcoastwide_candidate_FE_models <- vector(mode = "list", length = length(model2_SSBcoastwide_formula_list))
names(model2_SSBcoastwide_candidate_FE_models) <- as.character(model2_SSBcoastwide_formula_list)
model2_SSBcoastwide_candidate_FE_models_AIC_table <- data.frame(model = 1:length(model2_SSBcoastwide_candidate_FE_models),
                                                         formula = as.character(model2_SSBcoastwide_formula_list),
                                                         AIC = NA)
# create a table to store fixed effects estimates
model2_SSBcoastwide_candidate_FE_models_tidy <- vector(mode = "list", length = length(model2_SSBcoastwide_candidate_FE_models))


for (i in 106:length(model2_SSBcoastwide_candidate_FE_models)){
  print(paste0("Model ", i))
  
  model2_SSBcoastwide_candidate_FE_models[[i]] <- sdmTMB(model2_SSBcoastwide_formula_list[[i]],
                                                  data = recruits_model2,
                                                  mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                  time = "year", extra_time = c(2020),
                                                  spatial = "off",
                                                  spatiotemporal = "iid",
                                                  share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                  anisotropy = FALSE,
                                                  family = Gamma(link = "log"))
  
  # store the fixed effect estimates
  model2_SSBcoastwide_candidate_FE_models_tidy[[i]] <- tidy(model2_SSBcoastwide_candidate_FE_models[[i]], conf.int = TRUE)
  
  # store the AIC scores
  model2_SSBcoastwide_candidate_FE_models_AIC_table$AIC[i] <- AIC(model2_SSBcoastwide_candidate_FE_models[[i]])
  
  # Export the two tables to save progress
  saveRDS(model2_SSBcoastwide_candidate_FE_models_tidy, file = here::here("outputs", "recruits_model2_candidate_models", "model2_SSBcoastwide_candidate_FE_models_tidy.rds"))
  write.csv(model2_SSBcoastwide_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                             "model2_SSBcoastwide_candidate_FE_models_AIC_table.csv"), row.names = FALSE)
}
write.csv(model2_SSBcoastwide_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                                  "model2_SSBcoastwide_candidate_FE_models_AIC_table.csv"), row.names = FALSE)

### SVC SSB effect
model2_SSBsvc_candidate_FE_models <- vector(mode = "list", length = length(model2_SSBsvc_formula_list))
names(model2_SSBsvc_candidate_FE_models) <- as.character(model2_SSBsvc_formula_list)
model2_SSBsvc_candidate_FE_models_AIC_table <- data.frame(model = 1:length(model2_SSBsvc_candidate_FE_models),
                                                         formula = as.character(model2_SSBsvc_formula_list),
                                                         AIC = NA)
# create a table to store fixed effects estimates
model2_SSBsvc_candidate_FE_models_tidy <- vector(mode = "list", length = length(model2_SSBsvc_candidate_FE_models))

for (i in 1:length(model2_SSBsvc_candidate_FE_models)){
  print(paste0("Model ", i))
  
  model2_SSBsvc_candidate_FE_models[[i]] <- sdmTMB(model2_SSBsvc_formula_list[[i]],
                                                  data = recruits_model2, spatial_varying = ~ 0 + female_SSB_north_central,
                                                  mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                  time = "year", extra_time = c(2020),
                                                  spatial = "off",
                                                  spatiotemporal = "iid",
                                                  share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                  anisotropy = FALSE,
                                                  family = Gamma(link = "log"))
  
  # store the fixed effect estimates
  model2_SSBsvc_candidate_FE_models_tidy[[i]] <- tidy(model2_SSBsvc_candidate_FE_models[[i]], conf.int = TRUE)
  
  # store the AIC scores
  model2_SSBsvc_candidate_FE_models_AIC_table$AIC[i] <- AIC(model2_SSBsvc_candidate_FE_models[[i]])
  
  # Export the two tables to save progress
  saveRDS(model2_SSBsvc_candidate_FE_models_tidy, file = here::here("outputs", "recruits_model2_candidate_models", "model2_SSBsvc_candidate_FE_models_tidy.rds"))
  write.csv(model2_SSBsvc_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                                         "model2_SSBsvc_candidate_FE_models_AIC_table.csv"), row.names = FALSE)
}

write.csv(model2_SSBsvc_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                                  "model2_SSBsvc_candidate_FE_models_AIC_table.csv"), row.names = FALSE)
# Load all parameter estimate tables and join them
model2_noSSB_candidate_FE_models_tidy <- readRDS(here::here("outputs", "recruits_model2_candidate_models", "model2_noSSB_candidate_FE_models_tidy.rds"))
model2_SSBprovince_candidate_FE_models_tidy <- readRDS(here::here("outputs", "recruits_model2_candidate_models", "model2_SSBprovince_candidate_FE_models_tidy.rds"))
model2_SSBcoastwide_candidate_FE_models_tidy <- readRDS(here::here("outputs", "recruits_model2_candidate_models", "model2_SSBcoastwide_candidate_FE_models_tidy.rds"))
model2_SSBsvc_candidate_FE_models_tidy <- readRDS(here::here("outputs", "recruits_model2_candidate_models", "model2_SSBsvc_candidate_FE_models_tidy.rds"))
model2_candidate_FE_models_tidy <- c(model2_noSSB_candidate_FE_models_tidy,
                                        model2_SSBprovince_candidate_FE_models_tidy,
                                        model2_SSBcoastwide_candidate_FE_models_tidy,
                                        model2_SSBsvc_candidate_FE_models_tidy)

# load all AIC tables
model2_noSSB_candidate_FE_models_AIC_table <- read.csv(here::here("outputs", "recruits_model2_candidate_models",
                                                        "model2_noSSB_candidate_FE_models_AIC_table.csv"))
model2_SSBprovince_candidate_FE_models_AIC_table <- read.csv(here::here("outputs", "recruits_model2_candidate_models",
                                                                   "model2_SSBprovince_candidate_FE_models_AIC_table.csv"))
model2_SSBcoastwide_candidate_FE_models_AIC_table <- read.csv(here::here("outputs", "recruits_model2_candidate_models",
                                                                   "model2_SSBcoastwide_candidate_FE_models_AIC_table.csv"))
model2_SSBsvc_candidate_FE_models_AIC_table <- read.csv(here::here("outputs", "recruits_model2_candidate_models",
                                                                   "model2_SSBsvc_candidate_FE_models_AIC_table.csv"))

# Keep track of SSB covariates
model2_SSBprovince_candidate_FE_models_AIC_table %>% 
  mutate(formula = gsub("female_SSB", "SSBprovince", formula)) -> model2_SSBprovince_candidate_FE_models_AIC_table
model2_SSBcoastwide_candidate_FE_models_AIC_table %>% 
  mutate(formula = gsub("female_SSB_north_central", "SSBcoastwide", formula)) -> model2_SSBcoastwide_candidate_FE_models_AIC_table
model2_SSBsvc_candidate_FE_models_AIC_table %>% 
  mutate(formula = gsub("female_SSB_north_central", "SSBsvc", formula)) -> model2_SSBsvc_candidate_FE_models_AIC_table



model2_noSSB_candidate_FE_models_AIC_table %>% 
  bind_rows(model2_SSBprovince_candidate_FE_models_AIC_table) %>% 
  bind_rows(model2_SSBcoastwide_candidate_FE_models_AIC_table) %>% 
  bind_rows(model2_SSBsvc_candidate_FE_models_AIC_table) -> model2_candidate_FE_models_AIC_table

write.csv(model2_candidate_FE_models_AIC_table, here::here("outputs", "recruits_model2_candidate_models",
                                                           "model2_candidate_FE_models_AIC_table.csv"), row.names = FALSE)

arrange(model2_candidate_FE_models_AIC_table, AIC)

### Models with just a year effect? And ignoring SSB?
# model2_yearonly <- sdmTMB(total_recruits ~ 0 + as.factor(Pass) + depth_scaled + year_factor,
#                                                  data = recruits_model2, 
#                                                  mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
#                                                  time = "year", extra_time = c(2020),
#                                                  spatial = "off",
#                                                  spatiotemporal = "iid",
#                                                  share_range = FALSE, offset = log(recruits_model2$area_swept),
#                                                  anisotropy = FALSE,
#                                                  family = Gamma(link = "log"))
# AIC(model2_yearonly)


#### Calculate AIC weights ####

# calculate delta AIC
model2_candidate_FE_models_AIC_table$deltaAIC <- model2_candidate_FE_models_AIC_table$AIC - min(model2_candidate_FE_models_AIC_table$AIC)

# get denominator
w_denom_model2 <- sum(exp(-0.5*model2_candidate_FE_models_AIC_table$deltaAIC))

# calculate weights
model2_candidate_FE_models_AIC_table %>% 
  mutate(w_i = exp(-0.5*deltaAIC)/w_denom_model2) -> model2_candidate_FE_models_AIC_table

# reformat for paper
model2_candidate_FE_models_AIC_table %>% 
  dplyr::select(-c(model, AIC)) %>% 
  mutate(deltaAIC = round(deltaAIC, 2),
         w_i = round(w_i, 3)) %>% 
  mutate(formula = gsub("total_recruits ~ ", "", formula, fixed = TRUE)) %>% 
  mutate(formula = gsub("as.factor(Pass)", "Pass", formula, fixed = TRUE)) %>% 
  mutate(formula = gsub("depth_scaled", "Depth", formula)) %>% 
  mutate(formula = gsub("pre_conditioning_temp", "BTpre", formula)) %>% 
  mutate(formula = gsub("feb_may_mean_npp_surface", "NPPlarv", formula)) %>% 
  mutate(formula = gsub("jun_sep_mean_npp_surface", "NPPpjuv", formula)) %>% 
  mutate(formula = gsub("feb_may_mean_temp_surface", "STlarv", formula)) %>%
  mutate(formula = gsub("jun_sep_mean_temp_surface", "STpjuv", formula)) %>%
  mutate(formula = gsub("mean_temp", "BTrec", formula)) %>% 
  mutate(formula = gsub("northward_transport_index:lat_scaled_cog", "LSTegglarv", formula)) %>% 
  dplyr::rename("Candidate Model" = "formula",
                "AIC Weight" = "w_i") %>% 
  arrange(deltaAIC) -> model2_candidate_FE_models_AIC_table_for_paper

write.csv(model2_candidate_FE_models_AIC_table_for_paper, here::here("outputs", "recruits_model2_candidate_models",
                                                                     "model2_candidate_FE_models_AIC_table_for_paper.csv"), row.names = FALSE)

# reformat this table for calculating variable importance
model2_candidate_FE_models_AIC_table %>% 
  mutate(pre_conditioning_temp = ifelse(grepl("pre_conditioning_temp", formula), 1, 0)) %>% 
  mutate(feb_may_mean_npp_surface = ifelse(grepl("feb_may_mean_npp_surface", formula), 1, 0)) %>% 
  mutate(jun_sep_mean_npp_surface = ifelse(grepl("jun_sep_mean_npp_surface", formula), 1, 0)) %>% 
  mutate(feb_may_mean_temp_surface = ifelse(grepl("feb_may_mean_temp_surface", formula), 1, 0)) %>% 
  mutate(jun_sep_mean_temp_surface = ifelse(grepl("jun_sep_mean_temp_surface", formula), 1, 0)) %>% 
  mutate(mean_temp = ifelse(grepl("mean_temp", formula), 1, 0)) %>% 
  mutate(`northward_transport_index:lat_scaled_cog` = ifelse(grepl("northward_transport_index:lat_scaled_cog", formula), 1, 0)) %>% 
  mutate(SSBcoastwide = ifelse(grepl("SSBcoastwide", formula), 1, 0)) %>% 
  mutate(SSBprovince = ifelse(grepl("SSBprovince", formula), 1, 0)) %>% 
  mutate(SSBsvc = ifelse(grepl("SSBsvc", formula), 1, 0)) %>% 
  dplyr::select(-c(formula, AIC, deltaAIC, model)) %>% 
  relocate(w_i, .after = SSBsvc) -> model2_candidate_FE_models_variables_table

# calculate variable importance for each
pre_conditioning_temp_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, pre_conditioning_temp == 1)$w_i)
feb_may_mean_npp_surface_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, feb_may_mean_npp_surface == 1)$w_i)
jun_sep_mean_npp_surface_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, jun_sep_mean_npp_surface == 1)$w_i)
feb_may_mean_temp_surface_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, feb_may_mean_temp_surface == 1)$w_i)
jun_sep_mean_temp_surface_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, jun_sep_mean_temp_surface == 1)$w_i)
mean_temp_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, mean_temp == 1)$w_i)
northward_transport_index_lat_scaled_cog_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, `northward_transport_index:lat_scaled_cog` == 1)$w_i)
SSBcoastwide_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, SSBcoastwide == 1)$w_i)
SSBprovince_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, SSBprovince == 1)$w_i)
SSBsvc_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, SSBsvc == 1)$w_i)

#### Calculate parameter estimates ####
param_estimates_model2 <- data.frame(model = 1:nrow(model2_candidate_FE_models_AIC_table),
                                     pre_conditioning_temp = NA,
                                     feb_may_mean_npp_surface = NA,
                                     jun_sep_mean_npp_surface = NA,
                                     feb_may_mean_temp_surface = NA,
                                     jun_sep_mean_temp_surface = NA,
                                     mean_temp = NA,
                                     `northward_transport_index:lat_scaled_cog` = NA,
                                     SSBcoastwide = NA,
                                     SSBprovince = NA,
                                     SSBsvc = NA)

for (i in 1:nrow(param_estimates_model2)){
  
  if ("pre_conditioning_temp" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "pre_conditioning_temp"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "pre_conditioning_temp")$estimate
  } else {
    param_estimates_model2[i, "pre_conditioning_temp"] <- 0
  }
  
  if ("feb_may_mean_npp_surface" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "feb_may_mean_npp_surface"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "feb_may_mean_npp_surface")$estimate
  } else {
    param_estimates_model2[i, "feb_may_mean_npp_surface"] <- 0
  }
  
  if ("jun_sep_mean_npp_surface" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "jun_sep_mean_npp_surface"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "jun_sep_mean_npp_surface")$estimate
  } else {
    param_estimates_model2[i, "jun_sep_mean_npp_surface"] <- 0
  }
  
  if ("feb_may_mean_temp_surface" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "feb_may_mean_temp_surface"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "feb_may_mean_temp_surface")$estimate
  } else {
    param_estimates_model2[i, "feb_may_mean_temp_surface"] <- 0
  }
  
  if ("jun_sep_mean_temp_surface" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "jun_sep_mean_temp_surface"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "jun_sep_mean_temp_surface")$estimate
  } else {
    param_estimates_model2[i, "jun_sep_mean_temp_surface"] <- 0
  }
  
  if ("mean_temp" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "mean_temp"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "mean_temp")$estimate
  } else {
    param_estimates_model2[i, "mean_temp"] <- 0
  }
  
  if ("northward_transport_index:lat_scaled_cog" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "northward_transport_index:lat_scaled_cog"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "northward_transport_index:lat_scaled_cog")$estimate
  } else {
    param_estimates_model2[i, "northward_transport_index:lat_scaled_cog"] <- 0
  }
  
  if ("SSBcoastwide" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "SSBcoastwide"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "SSBcoastwide")$estimate
  } else {
    param_estimates_model2[i, "SSBcoastwide"] <- 0
  }
  
  if ("SSBprovince" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "SSBprovince"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "SSBprovince")$estimate
  } else {
    param_estimates_model2[i, "SSBprovince"] <- 0
  }
  
  if ("SSBsvc" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_estimates_model2[i, "SSBsvc"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "SSBsvc")$estimate
  } else {
    param_estimates_model2[i, "SSBsvc"] <- 0
  }
  
}

param_SE_model2 <- data.frame(model = 1:nrow(model2_candidate_FE_models_AIC_table),
                                     pre_conditioning_temp = NA,
                                     feb_may_mean_npp_surface = NA,
                                     jun_sep_mean_npp_surface = NA,
                                     feb_may_mean_temp_surface = NA,
                                     jun_sep_mean_temp_surface = NA,
                                     mean_temp = NA,
                                     `northward_transport_index:lat_scaled_cog` = NA,
                                     SSBcoastwide = NA,
                                     SSBprovince = NA,
                                     SSBsvc = NA)

for (i in 1:nrow(param_SE_model2)){
  
  if ("pre_conditioning_temp" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "pre_conditioning_temp"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "pre_conditioning_temp")$std.error
  } else {
    param_SE_model2[i, "pre_conditioning_temp"] <- 0
  }
  
  if ("feb_may_mean_npp_surface" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "feb_may_mean_npp_surface"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "feb_may_mean_npp_surface")$std.error
  } else {
    param_SE_model2[i, "feb_may_mean_npp_surface"] <- 0
  }
  
  if ("jun_sep_mean_npp_surface" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "jun_sep_mean_npp_surface"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "jun_sep_mean_npp_surface")$std.error
  } else {
    param_SE_model2[i, "jun_sep_mean_npp_surface"] <- 0
  }
  
  if ("feb_may_mean_temp_surface" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "feb_may_mean_temp_surface"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "feb_may_mean_temp_surface")$std.error
  } else {
    param_SE_model2[i, "feb_may_mean_temp_surface"] <- 0
  }
  
  if ("jun_sep_mean_temp_surface" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "jun_sep_mean_temp_surface"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "jun_sep_mean_temp_surface")$std.error
  } else {
    param_SE_model2[i, "jun_sep_mean_temp_surface"] <- 0
  }
  
  if ("mean_temp" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "mean_temp"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "mean_temp")$std.error
  } else {
    param_SE_model2[i, "mean_temp"] <- 0
  }
  
  if ("northward_transport_index:lat_scaled_cog" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "northward_transport_index:lat_scaled_cog"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "northward_transport_index:lat_scaled_cog")$std.error
  } else {
    param_SE_model2[i, "northward_transport_index:lat_scaled_cog"] <- 0
  }
  
  if ("SSBcoastwide" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "SSBcoastwide"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "SSBcoastwide")$std.error
  } else {
    param_SE_model2[i, "SSBcoastwide"] <- 0
  }
  
  if ("SSBprovince" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "SSBprovince"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "SSBprovince")$std.error
  } else {
    param_SE_model2[i, "SSBprovince"] <- 0
  }
  
  if ("SSBsvc" %in% model2_candidate_FE_models_tidy[[i]]$term){
    param_SE_model2[i, "SSBsvc"] <- subset(model2_candidate_FE_models_tidy[[i]], term == "SSBsvc")$std.error
  } else {
    param_SE_model2[i, "SSBsvc"] <- 0
  }
  
}


### Full model averaging for parameter estimates
pre_conditioning_temp_avg_model2 <- sum(param_estimates_model2$pre_conditioning_temp * model2_candidate_FE_models_AIC_table$w_i)
feb_may_mean_npp_surface_avg_model2 <- sum(param_estimates_model2$feb_may_mean_npp_surface * model2_candidate_FE_models_AIC_table$w_i)
jun_sep_mean_npp_surface_avg_model2 <- sum(param_estimates_model2$jun_sep_mean_npp_surface * model2_candidate_FE_models_AIC_table$w_i)
feb_may_mean_temp_surface_avg_model2 <- sum(param_estimates_model2$feb_may_mean_temp_surface * model2_candidate_FE_models_AIC_table$w_i)
jun_sep_mean_temp_surface_avg_model2 <- sum(param_estimates_model2$jun_sep_mean_temp_surface * model2_candidate_FE_models_AIC_table$w_i)
mean_temp_avg_model2 <- sum(param_estimates_model2$mean_temp * model2_candidate_FE_models_AIC_table$w_i)
northward_transport_index_lat_scaled_cog_avg_model2 <- sum(param_estimates_model2$`northward_transport_index:lat_scaled_cog` * model2_candidate_FE_models_AIC_table$w_i)
SSBcoastwide_avg_model2 <- sum(param_estimates_model2$SSBcoastwide * model2_candidate_FE_models_AIC_table$w_i)
SSBprovince_avg_model2 <- sum(param_estimates_model2$SSBprovince * model2_candidate_FE_models_AIC_table$w_i)
SSBsvc_avg_model2 <- sum(param_estimates_model2$SSBsvc * model2_candidate_FE_models_AIC_table$w_i)


### Estimated standard error for each parameter
pre_conditioning_temp_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$pre_conditioning_temp^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$pre_conditioning_temp - pre_conditioning_temp_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

feb_may_mean_npp_surface_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$feb_may_mean_npp_surface^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$feb_may_mean_npp_surface - feb_may_mean_npp_surface_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

jun_sep_mean_npp_surface_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$jun_sep_mean_npp_surface^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$jun_sep_mean_npp_surface - jun_sep_mean_npp_surface_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

feb_may_mean_temp_surface_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$feb_may_mean_temp_surface^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$feb_may_mean_temp_surface - feb_may_mean_temp_surface_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

jun_sep_mean_temp_surface_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$jun_sep_mean_temp_surface^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$jun_sep_mean_temp_surface - jun_sep_mean_temp_surface_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

mean_temp_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$mean_temp^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$mean_temp - mean_temp_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

northward_transport_index_lat_scaled_cog_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$northward_transport_index_lat_scaled_cog^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$northward_transport_index_lat_scaled_cog - northward_transport_index_lat_scaled_cog_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

SSBcoastwide_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$SSBcoastwide^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$SSBcoastwide - SSBcoastwide_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

SSBprovince_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$SSBprovince^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$SSBprovince - SSBprovince_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))

SSBsvc_model2_SE = sum(model2_candidate_FE_models_AIC_table$w_i * # the weights
                                        sqrt(
                                          param_SE_model2$SSBsvc^2 + # the variance of the parameter (this is the SE squared)
                                            (param_estimates_model2$SSBsvc - SSBsvc_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                                        ))


#### Table for export for paper ####

model2_parameter_table <- data.frame(covariate = c("BTpre", 
                                                   "NPPlarv",
                                                   "NPPpjuv", 
                                                   "STlarv",
                                                   "STpjuv",
                                                   "BTrec",
                                                   "LSTegglarv", 
                                                   "SSBcoastwide",
                                                  "SSBprovince", 
                                                  "SSBsvc"),
                                     rel_importance = c(pre_conditioning_temp_RVI_model2,
                                                        feb_may_mean_npp_surface_RVI_model2,
                                                        jun_sep_mean_npp_surface_RVI_model2,
                                                        feb_may_mean_temp_surface_RVI_model2,
                                                        jun_sep_mean_temp_surface_RVI_model2,
                                                        mean_temp_RVI_model2,
                                                        northward_transport_index_lat_scaled_cog_RVI_model2,
                                                        SSBcoastwide_RVI_model2,
                                                        SSBprovince_RVI_model2,
                                                        SSBsvc_RVI_model2),
                                     coef = c(pre_conditioning_temp_avg_model2,
                                              feb_may_mean_npp_surface_avg_model2,
                                              jun_sep_mean_npp_surface_avg_model2,
                                              feb_may_mean_temp_surface_avg_model2,
                                              jun_sep_mean_temp_surface_avg_model2,
                                              mean_temp_avg_model2,
                                              northward_transport_index_lat_scaled_cog_avg_model2,
                                              SSBcoastwide_avg_model2,
                                              SSBprovince_avg_model2,
                                              SSBsvc_avg_model2),
                                     SE = c(pre_conditioning_temp_model2_SE,
                                            feb_may_mean_npp_surface_model2_SE,
                                            jun_sep_mean_npp_surface_model2_SE,
                                            feb_may_mean_temp_surface_model2_SE,
                                            jun_sep_mean_temp_surface_model2_SE,
                                            mean_temp_model2_SE,
                                            northward_transport_index_lat_scaled_cog_model2_SE,
                                            SSBcoastwide_model2_SE,
                                            SSBprovince_model2_SE,
                                            SSBsvc_model2_SE))

model2_parameter_table$rel_importance <- round(model2_parameter_table$rel_importance, 3)
model2_parameter_table$coef <- round(model2_parameter_table$coef, 3)
model2_parameter_table$SE <- round(model2_parameter_table$SE, 3)

model2_parameter_table <- arrange(model2_parameter_table, desc(rel_importance))

write.csv(model2_parameter_table, here::here("outputs", "recruits_model2_candidate_models",
                                             "model2_parameter_table_for_paper.csv"), row.names = FALSE)






































#### OLD CODE ####
#### Calculate AIC weights ####

# load our AIC tables
model2_noSSB_candidate_FE_models_AIC_table <- read.csv(here::here("outputs", "recruits_model2_candidate_models",
                                                        "model2_noSSB_candidate_FE_models_AIC_table.csv"))

model2_SSBprovince_candidate_FE_models_AIC_table <- read.csv(here::here("outputs", "recruits_model2_candidate_models",
                                                                   "model2_SSBprovince_candidate_FE_models_AIC_table.csv"))

model2_SSBprovince_candidate_FE_models_AIC_table$formula <- gsub("female_SSB", "SSBprovince", model2_SSBprovince_candidate_FE_models_AIC_table$formula)

model2_SSBcoastwide_candidate_FE_models_AIC_table <- read.csv(here::here("outputs", "recruits_model2_candidate_models",
                                                                   "model2_SSBcoastwide_candidate_FE_models_AIC_table.csv"))

model2_SSBcoastwide_candidate_FE_models_AIC_table$formula <- gsub("female_SSB_north_central", "SSBcoastwide", model2_SSBcoastwide_candidate_FE_models_AIC_table$formula)

model2_SSBsvc_candidate_FE_models_AIC_table <- read.csv(here::here("outputs", "recruits_model2_candidate_models",
                                                                   "model2_SSBsvc_candidate_FE_models_AIC_table.csv"))

model2_SSBsvc_candidate_FE_models_AIC_table$formula <- gsub("female_SSB_north_central", "SSBsvc", model2_SSBsvc_candidate_FE_models_AIC_table$formula)

model2_noSSB_candidate_FE_models_AIC_table %>% 
  bind_rows(model2_SSBprovince_candidate_FE_models_AIC_table) %>% 
  bind_rows(model2_SSBcoastwide_candidate_FE_models_AIC_table) %>% 
  bind_rows(model2_SSBsvc_candidate_FE_models_AIC_table) -> model2_candidate_FE_models_AIC_table

arrange(model2_candidate_FE_models_AIC_table, AIC)

# calculate delta AIC
model2_candidate_FE_models_AIC_table$deltaAIC <- model2_candidate_FE_models_AIC_table$AIC - min(model2_candidate_FE_models_AIC_table$AIC)

# get denominator
w_denom_model2 <- sum(exp(-0.5*model2_candidate_FE_models_AIC_table$deltaAIC))

# calculate weights
model2_candidate_FE_models_AIC_table %>% 
  mutate(w_i = exp(-0.5*deltaAIC)/w_denom_model2) -> model2_candidate_FE_models_AIC_table

# reformat for paper
model2_candidate_FE_models_AIC_table %>% 
  dplyr::select(-c(model, AIC)) %>% 
  mutate(deltaAIC = round(deltaAIC, 2),
         w_i = round(w_i, 3)) %>% 
  mutate(formula = gsub("total_recruits ~ ", "", formula, fixed = TRUE)) %>% 
  mutate(formula = gsub("as.factor(Pass)", "Pass", formula, fixed = TRUE)) %>% 
  mutate(formula = gsub("depth_scaled", "Depth", formula)) %>% 
  mutate(formula = gsub("pre_conditioning_temp", "BTpre", formula)) %>% 
  mutate(formula = gsub("weighted_ln_deep", "LSTegglarv", formula)) %>% 
  mutate(formula = gsub("mean_nor_cope", "NCOPlarv", formula)) %>% 
  dplyr::rename("Candidate Model" = "formula",
                "AIC Weight" = "w_i") %>% 
  arrange(deltaAIC) -> model2_candidate_FE_models_AIC_table_for_paper

write.csv(model2_candidate_FE_models_AIC_table_for_paper, here::here("outputs", "recruits_model2_candidate_models",
                                                                     "model2_candidate_FE_models_AIC_table_for_paper.csv"), row.names = FALSE)

# reformat this table for calculating variable importance
model2_candidate_FE_models_AIC_table %>% 
  mutate(beutiSTI = ifelse(grepl("beutiSTI", formula), 1, 0)) %>% 
  mutate(beutiTUMI = ifelse(grepl("beutiTUMI", formula), 1, 0)) %>% 
  mutate(pre_conditioning_temp = ifelse(grepl("pre_conditioning_temp", formula), 1, 0)) %>% 
  mutate(weighted_ln_deep = ifelse(grepl("weighted_ln_deep", formula), 1, 0)) %>% 
  mutate(mean_temp = ifelse(grepl("mean_temp", formula), 1, 0)) %>% 
  mutate(mean_nor_cope = ifelse(grepl("mean_nor_cope", formula), 1, 0)) %>% 
  mutate(SSBcoastwide = ifelse(grepl("SSBcoastwide", formula), 1, 0)) %>% 
  mutate(SSBprovince = ifelse(grepl("SSBprovince", formula), 1, 0)) %>% 
  mutate(SSBsvc = ifelse(grepl("SSBsvc", formula), 1, 0)) %>% 
  dplyr::select(-c(formula, AIC, deltaAIC, model)) %>% 
  relocate(w_i, .after = SSBsvc) -> model2_candidate_FE_models_variables_table

# calculate variable importance for each
beutiSTI_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, beutiSTI == 1)$w_i)
beutiTUMI_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, beutiTUMI == 1)$w_i)
pre_conditioning_temp_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, pre_conditioning_temp == 1)$w_i)
weighted_ln_deep_index_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, weighted_ln_deep == 1)$w_i)
mean_nor_cope_index_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, mean_nor_cope == 1)$w_i)
mean_temp_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, mean_temp == 1)$w_i)
SSBcoastwide_index_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, SSBcoastwide == 1)$w_i)
SSBprovince_index_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, SSBprovince == 1)$w_i)
SSBsvc_index_RVI_model2 = sum(subset(model2_candidate_FE_models_variables_table, SSBsvc == 1)$w_i)

#### Export models with delta AIC < 2 ####

# save the bestfit model
models_deltaAIC_under2 <- which(model2_candidate_FE_models_AIC_table$AIC <= min(model2_candidate_FE_models_AIC_table$AIC)+2)

# calculate the indices of these models
noSSB_model_indices <- vector(length = 0)
SSBprovince_model_indices <- vector(length = 0)
SSBcoastwide_model_indices <- vector(length = 0)
SSBsvc_model_indices <- vector(length = 0)

for (i in 1:length(models_deltaAIC_under2)){
  if (models_deltaAIC_under2[i]/64 < 1){
    noSSB_model_indices <- c(noSSB_model_indices, models_deltaAIC_under2[i])
    
  } else if (models_deltaAIC_under2[i]/64 < 2){
    SSBprovince_model_indices <- c(SSBprovince_model_indices, models_deltaAIC_under2[i]-64)
    
  } else if (models_deltaAIC_under2[i]/64 < 3){
    SSBcoastwide_model_indices <- c(SSBcoastwide_model_indices, models_deltaAIC_under2[i]-128)
    
  } else if (models_deltaAIC_under2[i]/64 < 4){
    SSBsvc_model_indices <- c(SSBsvc_model_indices, models_deltaAIC_under2[i]-192)
    
  }
}


### Fit the models ###

model2_SSBprovince_top_models <- vector(mode = "list", length = length(SSBprovince_model_indices))

for (i in 1:length(SSBprovince_model_indices)){
  print(paste0("Model ", i))
  
  model2_SSBprovince_top_models[[i]] <- sdmTMB(model2_SSBprovince_formula_list[[SSBprovince_model_indices[i]]],
                                                        data = recruits_model2,
                                                        mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                                        time = "year", extra_time = c(2020),
                                                        spatial = "off",
                                                        spatiotemporal = "iid",
                                                        share_range = FALSE, offset = log(recruits_model2$area_swept),
                                                        anisotropy = FALSE,
                                                        family = Gamma(link = "log"))
}



saveRDS(model2_SSBprovince_top_models, file = here::here("outputs", "recruits_model2_candidate_models", "model2_SSBprovince_top_models.rds"))

#### Export models with delta AIC < 4 ####

# save the bestfit model
models_deltaAIC_under4 <- which(model2_candidate_FE_models_AIC_table$AIC <= min(model2_candidate_FE_models_AIC_table$AIC)+4)

# calculate the indices of these models
noSSB_model_indices_deltaAIC_under4 <- vector(length = 0)
SSBprovince_model_indices_deltaAIC_under4 <- vector(length = 0)
SSBcoastwide_model_indices_deltaAIC_under4 <- vector(length = 0)
SSBsvc_model_indices_deltaAIC_under4 <- vector(length = 0)

for (i in 1:length(models_deltaAIC_under4)){
  if (models_deltaAIC_under4[i]/64 <= 1){
    noSSB_model_indices_deltaAIC_under4 <- c(noSSB_model_indices_deltaAIC_under4, models_deltaAIC_under4[i])
    
  } else if (models_deltaAIC_under4[i]/64 <= 2){
    SSBprovince_model_indices_deltaAIC_under4 <- c(SSBprovince_model_indices_deltaAIC_under4, models_deltaAIC_under4[i]-64)
    
  } else if (models_deltaAIC_under4[i]/64 <= 3){
    SSBcoastwide_model_indices_deltaAIC_under4 <- c(SSBcoastwide_model_indices_deltaAIC_under4, models_deltaAIC_under4[i]-128)
    
  } else if (models_deltaAIC_under4[i]/64 <= 4){
    SSBsvc_model_indices_deltaAIC_under4 <- c(SSBcoastwide_model_indices_deltaAIC_under4, models_deltaAIC_under4[i]-192)
    
  }
}


### Fit the models ###

model2_SSBprovince_top_models_deltaAIC_under4 <- vector(mode = "list", length = length(SSBprovince_model_indices_deltaAIC_under4))

for (i in 1:length(SSBprovince_model_indices_deltaAIC_under4)){
  print(paste0("Model ", i))
  
  model2_SSBprovince_top_models_deltaAIC_under4[[i]] <- sdmTMB(model2_SSBprovince_formula_list[[SSBprovince_model_indices_deltaAIC_under4[i]]],
                                               data = recruits_model2,
                                               mesh = inla_mesh_pos_catch_cutoff15_sdmTMB,
                                               time = "year", extra_time = c(2020),
                                               spatial = "off",
                                               spatiotemporal = "iid",
                                               share_range = FALSE, offset = log(recruits_model2$area_swept),
                                               anisotropy = FALSE,
                                               family = Gamma(link = "log"))
}



saveRDS(model2_SSBprovince_top_models_deltaAIC_under4, file = here::here("outputs", "recruits_model2_candidate_models", "model2_SSBprovince_deltaAIC_under4.rds"))

#### Calculate parameter estimates ####
model2_SSBprovince_top_models_deltaAIC_under4_tidy <- vector(mode = "list", length = length(model2_SSBprovince_top_models_deltaAIC_under4))

for (i in 1:length(model2_SSBprovince_top_models_deltaAIC_under4)){
  model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]] <- tidy(model2_SSBprovince_top_models_deltaAIC_under4[[i]], conf.int = TRUE)
}

param_estimates_model2 <- data.frame(model = 1:length(model2_SSBprovince_top_models_deltaAIC_under4),
                              beutiSTI = NA,
                              beutiTUMI = NA,
                              female_SSB = NA,
                              pre_conditioning_temp = NA,
                              mean_temp = NA,
                              mean_nor_cope = NA,
                              weighted_ln_deep = NA)

for (i in 1:nrow(param_estimates_model2)){
  if ("beutiSTI" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "beutiSTI"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "beutiSTI")$estimate
  } else {
    param_estimates_model2[i, "beutiSTI"] <- 0
  }
  
  if ("beutiTUMI" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "beutiTUMI"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "beutiTUMI")$estimate
  } else {
    param_estimates_model2[i, "beutiTUMI"] <- 0
  }
  
  if ("female_SSB" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "female_SSB"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "female_SSB")$estimate
  } else {
    param_estimates_model2[i, "female_SSB"] <- 0
  }
  
  if ("pre_conditioning_temp" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "pre_conditioning_temp"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "pre_conditioning_temp")$estimate
  } else {
    param_estimates_model2[i, "pre_conditioning_temp"] <- 0
  }
  
  if ("mean_temp" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "mean_temp"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "mean_temp")$estimate
  } else {
    param_estimates_model2[i, "mean_temp"] <- 0
  }
  
  if ("mean_nor_cope" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "mean_nor_cope"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "mean_nor_cope")$estimate
  } else {
    param_estimates_model2[i, "mean_nor_cope"] <- 0
  }
  
  if ("weighted_ln_deep" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "weighted_ln_deep"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "weighted_ln_deep")$estimate
  } else {
    param_estimates_model2[i, "weighted_ln_deep"] <- 0
  }
  
}

param_SE_model2 <- data.frame(model = 1:length(model2_SSBprovince_top_models_deltaAIC_under4),
                       beutiSTI = NA,
                       beutiTUMI = NA,
                       female_SSB = NA,
                       pre_conditioning_temp = NA,
                       mean_temp = NA,
                       mean_nor_cope = NA,
                       weighted_ln_deep = NA)

for (i in 1:nrow(param_SE_model2)){
  if ("beutiSTI" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "beutiSTI"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "beutiSTI")$std.error
  } else {
    param_SE_model2[i, "beutiSTI"] <- 0
  }
  
  if ("beutiTUMI" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "beutiTUMI"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "beutiTUMI")$std.error
  } else {
    param_SE_model2[i, "beutiTUMI"] <- 0
  }
  
  if ("female_SSB" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "female_SSB"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "female_SSB")$std.error
  } else {
    param_SE_model2[i, "female_SSB"] <- 0
  }
  
  if ("pre_conditioning_temp" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "pre_conditioning_temp"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "pre_conditioning_temp")$std.error
  } else {
    param_SE_model2[i, "pre_conditioning_temp"] <- 0
  }
  
  if ("mean_temp" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "mean_temp"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "mean_temp")$std.error
  } else {
    param_SE_model2[i, "mean_temp"] <- 0
  }
  
  if ("mean_nor_cope" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "mean_nor_cope"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "mean_nor_cope")$std.error
  } else {
    param_SE_model2[i, "mean_nor_cope"] <- 0
  }
  
  if ("weighted_ln_deep" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "weighted_ln_deep"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "weighted_ln_deep")$std.error
  } else {
    param_SE_model2[i, "weighted_ln_deep"] <- 0
  }
  
}

### Full model averaging for parameter estimates
beutiSTI_avg_model2 <- sum(param_estimates_model2$beutiSTI * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
beutiTUMI_avg_model2 <- sum(param_estimates_model2$beutiTUMI * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
female_SSB_avg_model2 <- sum(param_estimates_model2$female_SSB * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
pre_conditioning_temp_avg_model2 <- sum(param_estimates_model2$pre_conditioning_temp * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
mean_temp_avg_model2 <- sum(param_estimates_model2$mean_temp * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
mean_nor_cope_avg_model2 <- sum(param_estimates_model2$mean_nor_cope * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
weighted_ln_deep_avg_model2 <- sum(param_estimates_model2$weighted_ln_deep * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)

### Estimated standard error for each parameter
beutiSTI_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                    sqrt(
                      param_SE_model2$beutiSTI^2 + # the variance of the parameter (this is the SE squared)
                        (param_estimates_model2$beutiSTI - beutiSTI_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                    ))

beutiTUMI_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                     sqrt(
                       param_SE_model2$beutiTUMI^2 + # the variance of the parameter (this is the SE squared)
                         (param_estimates_model2$beutiTUMI - beutiTUMI_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                     ))

female_SSB_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$female_SSB^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$female_SSB - female_SSB_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))

pre_conditioning_temp_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$pre_conditioning_temp^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$pre_conditioning_temp - pre_conditioning_temp_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))

mean_temp_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$mean_temp^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$mean_temp - mean_temp_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))

mean_nor_cope_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$mean_nor_cope^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$mean_nor_cope - mean_nor_cope_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))


weighted_ln_deep_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$weighted_ln_deep^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$weighted_ln_deep - weighted_ln_deep_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))

#### Table for export for paper ####

model2_parameter_table <- data.frame(covariate = c("beutiTUMI", "beutiSTI",
                                                   "SSBprovince", "BTpre",
                                                   "BTrec","NCOPlarv",
                                                   "LSTegglarv"),
                                     rel_importance = c(beutiTUMI_RVI_model2,
                                                        beutiSTI_RVI_model2,
                                                        SSBprovince_index_RVI_model2,
                                                        pre_conditioning_temp_RVI_model2,
                                                        mean_temp_RVI_model2,
                                                        mean_nor_cope_index_RVI_model2,
                                                        weighted_ln_deep_index_RVI_model2),
                                     coef = c(beutiTUMI_avg_model2,
                                              beutiSTI_avg_model2,
                                              female_SSB_avg_model2,
                                              pre_conditioning_temp_avg_model2,
                                              mean_temp_avg_model2,
                                              mean_nor_cope_avg_model2,
                                              weighted_ln_deep_avg_model2),
                                     SE = c(beutiTUMI_model2_SE,
                                            beutiSTI_model2_SE,
                                            female_SSB_model2_SE,
                                            pre_conditioning_temp_model2_SE,
                                            mean_temp_model2_SE,
                                            mean_nor_cope_model2_SE,
                                            weighted_ln_deep_model2_SE))

model2_parameter_table$rel_importance <- round(model2_parameter_table$rel_importance, 3)
model2_parameter_table$coef <- round(model2_parameter_table$coef, 3)
model2_parameter_table$SE <- round(model2_parameter_table$SE, 3)

model2_parameter_table <- arrange(model2_parameter_table, desc(rel_importance))

write.csv(model2_parameter_table, here::here("outputs", "recruits_model2_candidate_models",
                                             "model2_parameter_table_for_paper.csv"), row.names = FALSE)





#### Calculate parameter estimates ####
model2_SSBprovince_top_models_deltaAIC_under4_tidy <- vector(mode = "list", length = length(model2_SSBprovince_top_models_deltaAIC_under4))

for (i in 1:length(model2_SSBprovince_top_models_deltaAIC_under4)){
  model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]] <- tidy(model2_SSBprovince_top_models_deltaAIC_under4[[i]], conf.int = TRUE)
}

param_estimates_model2 <- data.frame(model = 1:length(model2_SSBprovince_top_models_deltaAIC_under4),
                              beutiSTI = NA,
                              beutiTUMI = NA,
                              female_SSB = NA,
                              pre_conditioning_temp = NA,
                              mean_temp = NA,
                              mean_nor_cope = NA,
                              weighted_ln_deep = NA)

for (i in 1:nrow(param_estimates_model2)){
  if ("beutiSTI" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "beutiSTI"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "beutiSTI")$estimate
  } else {
    param_estimates_model2[i, "beutiSTI"] <- 0
  }
  
  if ("beutiTUMI" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "beutiTUMI"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "beutiTUMI")$estimate
  } else {
    param_estimates_model2[i, "beutiTUMI"] <- 0
  }
  
  if ("female_SSB" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "female_SSB"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "female_SSB")$estimate
  } else {
    param_estimates_model2[i, "female_SSB"] <- 0
  }
  
  if ("pre_conditioning_temp" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "pre_conditioning_temp"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "pre_conditioning_temp")$estimate
  } else {
    param_estimates_model2[i, "pre_conditioning_temp"] <- 0
  }
  
  if ("mean_temp" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "mean_temp"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "mean_temp")$estimate
  } else {
    param_estimates_model2[i, "mean_temp"] <- 0
  }
  
  if ("mean_nor_cope" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "mean_nor_cope"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "mean_nor_cope")$estimate
  } else {
    param_estimates_model2[i, "mean_nor_cope"] <- 0
  }
  
  if ("weighted_ln_deep" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_estimates_model2[i, "weighted_ln_deep"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "weighted_ln_deep")$estimate
  } else {
    param_estimates_model2[i, "weighted_ln_deep"] <- 0
  }
  
}

param_SE_model2 <- data.frame(model = 1:length(model2_SSBprovince_top_models_deltaAIC_under4),
                       beutiSTI = NA,
                       beutiTUMI = NA,
                       female_SSB = NA,
                       pre_conditioning_temp = NA,
                       mean_temp = NA,
                       mean_nor_cope = NA,
                       weighted_ln_deep = NA)

for (i in 1:nrow(param_SE_model2)){
  if ("beutiSTI" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "beutiSTI"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "beutiSTI")$std.error
  } else {
    param_SE_model2[i, "beutiSTI"] <- 0
  }
  
  if ("beutiTUMI" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "beutiTUMI"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "beutiTUMI")$std.error
  } else {
    param_SE_model2[i, "beutiTUMI"] <- 0
  }
  
  if ("female_SSB" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "female_SSB"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "female_SSB")$std.error
  } else {
    param_SE_model2[i, "female_SSB"] <- 0
  }
  
  if ("pre_conditioning_temp" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "pre_conditioning_temp"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "pre_conditioning_temp")$std.error
  } else {
    param_SE_model2[i, "pre_conditioning_temp"] <- 0
  }
  
  if ("mean_temp" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "mean_temp"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "mean_temp")$std.error
  } else {
    param_SE_model2[i, "mean_temp"] <- 0
  }
  
  if ("mean_nor_cope" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "mean_nor_cope"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "mean_nor_cope")$std.error
  } else {
    param_SE_model2[i, "mean_nor_cope"] <- 0
  }
  
  if ("weighted_ln_deep" %in% model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]]$term){
    param_SE_model2[i, "weighted_ln_deep"] <- subset(model2_SSBprovince_top_models_deltaAIC_under4_tidy[[i]], term == "weighted_ln_deep")$std.error
  } else {
    param_SE_model2[i, "weighted_ln_deep"] <- 0
  }
  
}

### Full model averaging for parameter estimates
beutiSTI_avg_model2 <- sum(param_estimates_model2$beutiSTI * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
beutiTUMI_avg_model2 <- sum(param_estimates_model2$beutiTUMI * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
female_SSB_avg_model2 <- sum(param_estimates_model2$female_SSB * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
pre_conditioning_temp_avg_model2 <- sum(param_estimates_model2$pre_conditioning_temp * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
mean_temp_avg_model2 <- sum(param_estimates_model2$mean_temp * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
mean_nor_cope_avg_model2 <- sum(param_estimates_model2$mean_nor_cope * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)
weighted_ln_deep_avg_model2 <- sum(param_estimates_model2$weighted_ln_deep * model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i)

### Estimated standard error for each parameter
beutiSTI_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                    sqrt(
                      param_SE_model2$beutiSTI^2 + # the variance of the parameter (this is the SE squared)
                        (param_estimates_model2$beutiSTI - beutiSTI_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                    ))

beutiTUMI_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                     sqrt(
                       param_SE_model2$beutiTUMI^2 + # the variance of the parameter (this is the SE squared)
                         (param_estimates_model2$beutiTUMI - beutiTUMI_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                     ))

female_SSB_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$female_SSB^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$female_SSB - female_SSB_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))

pre_conditioning_temp_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$pre_conditioning_temp^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$pre_conditioning_temp - pre_conditioning_temp_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))

mean_temp_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$mean_temp^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$mean_temp - mean_temp_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))

mean_nor_cope_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$mean_nor_cope^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$mean_nor_cope - mean_nor_cope_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))


weighted_ln_deep_model2_SE = sum(model2_candidate_FE_models_AIC_table[models_deltaAIC_under4,]$w_i * # the weights
                           sqrt(
                             param_SE_model2$weighted_ln_deep^2 + # the variance of the parameter (this is the SE squared)
                               (param_estimates_model2$weighted_ln_deep - weighted_ln_deep_avg_model2)^2 # parameter estimate minus the model-averaged estimate
                           ))

#### Table for export for paper ####

model2_parameter_table <- data.frame(covariate = c("beutiTUMI", "beutiSTI",
                                                   "SSBprovince", "BTpre",
                                                   "BTrec","NCOPlarv",
                                                   "LSTegglarv"),
                                     rel_importance = c(beutiTUMI_RVI_model2,
                                                        beutiSTI_RVI_model2,
                                                        SSBprovince_index_RVI_model2,
                                                        pre_conditioning_temp_RVI_model2,
                                                        mean_temp_RVI_model2,
                                                        mean_nor_cope_index_RVI_model2,
                                                        weighted_ln_deep_index_RVI_model2),
                                     coef = c(beutiTUMI_avg_model2,
                                              beutiSTI_avg_model2,
                                              female_SSB_avg_model2,
                                              pre_conditioning_temp_avg_model2,
                                              mean_temp_avg_model2,
                                              mean_nor_cope_avg_model2,
                                              weighted_ln_deep_avg_model2),
                                     SE = c(beutiTUMI_model2_SE,
                                            beutiSTI_model2_SE,
                                            female_SSB_model2_SE,
                                            pre_conditioning_temp_model2_SE,
                                            mean_temp_model2_SE,
                                            mean_nor_cope_model2_SE,
                                            weighted_ln_deep_model2_SE))

model2_parameter_table$rel_importance <- round(model2_parameter_table$rel_importance, 3)
model2_parameter_table$coef <- round(model2_parameter_table$coef, 3)
model2_parameter_table$SE <- round(model2_parameter_table$SE, 3)

model2_parameter_table <- arrange(model2_parameter_table, desc(rel_importance))

write.csv(model2_parameter_table, here::here("outputs", "recruits_model2_candidate_models",
                                             "model2_parameter_table_for_paper.csv"), row.names = FALSE)





