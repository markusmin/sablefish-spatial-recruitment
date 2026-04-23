# 02_spawners_SDM

# this fits the SDM for spawners
# note that there is a bunch of repeated info right now with the 02 script.
# will want to trim that in the future

library(here)
library(tidyverse)
library(nwfscSurvey)
library(ggrepel)
library(ggpubr)
library(sf)
library(viridis)
library(ncdf4)
library(sdmTMB)
library(fmesher)
source("R/functions/make_anisotropy_spde.R")

source(here::here("R", "functions", "load_reformat_spatial_data.R"))
source(here::here("R", "functions", "create_prediction_grid.R"))

#### Load trawl data ####
spawners <- read.csv(here::here("data_processed", "spawners_density.csv"))

# to create a mesh, we just need the sample locations - so it doesn't matter which of the above we use
# convert to sf then to UTM zone 10
st_as_sf(spawners, coords = c("Longitude_dd", "Latitude_dd"), crs = 4326) -> spawners_sf
sf::st_transform(spawners_sf, crs = UTM_zone_10_crs) -> spawners_sf_proj

# convert to km
spawners_sf_proj_km <- spawners_sf_proj
spawners_sf_proj_km$geometry <- spawners_sf_proj$geometry/1000

spawners_sf_proj_km <- st_set_crs(spawners_sf_proj_km, UTM_zone_10_crs)

# add these X Y coordinates back to the original spawners df
spawners$X <- st_coordinates(spawners_sf_proj_km)[,1]
spawners$Y <- st_coordinates(spawners_sf_proj_km)[,2]

#### Make mesh ####

# extract only coordinates from trawl survey
survey_coords <- as.data.frame(st_coordinates(spawners_sf_proj_km))
colnames(survey_coords) <- c("X", "Y")

# bind together our static grid and our samples
dplyr::select(survey_coords, X, Y) %>% 
  bind_rows(dplyr::select(glorys_static_survey_df, X, Y)) -> survey_glorys_allpoints

# use a boundary to ensure that our mesh matches our survey grid
bnd <- INLA::inla.nonconvex.hull(cbind(survey_coords$X, survey_coords$Y), convex = -0.1)
plot(bnd)
inla_mesh_cutoff15 <- fmesher::fm_mesh_2d_inla(
  loc = cbind(survey_glorys_allpoints$X, survey_glorys_allpoints$Y),
  cutoff = 15,
  boundary = bnd
)
plot(inla_mesh_cutoff15)
ggplot(survey_glorys_allpoints, aes(x = X, y = Y)) +
  geom_point()
# seems reasonable

#### Fit SDM ####
#### Create SPDE object

trawl_spde <- fm_fem( inla_mesh_cutoff15, 
                      order = 2 )

# create projection matrix from vertices to samples
trawl_is = fm_evaluator(inla_mesh_cutoff15, loc = as.matrix(data.frame(X = survey_coords$X, Y = survey_coords$Y)))$proj$A

# create projection matrix from vertices to prediction grid
trawl_gs = fm_evaluator( inla_mesh_cutoff15, loc= as.matrix(data.frame(X = glorys_static_survey_df$X, Y = glorys_static_survey_df$Y)))$proj$A

# prep anisotropy input
# note that spatial list replaces the M0, M1, M2 objects 
spatial_list <- make_anisotropy_spde( inla_mesh_cutoff15 )

#### Fit model
# workaround to get sdmTMB to use a mesh that was created using a different df
# than the data you're fitting to
# make the same mesh using sdmTMB for compatibility with sdmTMB() function
inla_mesh_cutoff15_sdmTMB <- make_mesh(
  data = survey_glorys_allpoints,
  xy_cols = c("X", "Y"),
  cutoff = 15,
  boundary = bnd
)

inla_mesh_cutoff15_sdmTMB$loc_xy <- as.matrix(dplyr::select(survey_coords, X, Y))

#### Version 1: Spatial on ####
spawners_sdmTMB <- sdmTMB(n_per_km2 ~ 0 + as.factor(year),
                          data = spawners,
                          mesh = inla_mesh_cutoff15_sdmTMB,
                          time = "year",
                          # spatial = "on",
                          spatiotemporal = "IID",
                          family = tweedie(link = "log"))
# examine model summary
sanity(spawners_sdmTMB) # looks good yay
spawners_sdmTMB
spawners_sdmTMB_cAIC <- cAIC(spawners_sdmTMB)
spawners_sdmTMB_AIC <- AIC(spawners_sdmTMB)

# save this file for later examination
saveRDS(spawners_sdmTMB, file = here::here("outputs", "spawners_sdmTMB.rds"))

#### Visualize SDM ####

grid_yrs <- replicate_df(glorys_static_survey_df, "year", unique(spawners$year))

spawners_predictions <- predict(spawners_sdmTMB, newdata = grid_yrs)
spawners_predictions_TMB <- predict(spawners_sdmTMB, newdata = grid_yrs, return_tmb_object = TRUE)
saveRDS(spawners_predictions_TMB, file = here::here("outputs", "spawners_predictions_TMB.rds"))

spawners_predict_map <- survey_area_basemap_km +
  geom_tile(data = spawners_predictions, aes(x = X, y = Y, fill = exp(est)),
            width = 10, height = 10) +
  scale_fill_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "yellow", limits = c(0, quantile(exp(spawners_predictions$est), 0.995)),
                        name = "Predicted\ndensity\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "SDMs", "spawners_predict_map.png"), spawners_predict_map, height = 12, width = 12)


#### Version 2 - spatial off ####

spawners_sdmTMB_spatial_off <- sdmTMB(n_per_km2 ~ 0 + as.factor(year),
                                      data = spawners,
                                      mesh = inla_mesh_cutoff15_sdmTMB,
                                      time = "year",
                                      # spatial = "on",
                                      spatial = "off",
                                      spatiotemporal = "IID",
                                      family = tweedie(link = "log"))
# examine model summary
sanity(spawners_sdmTMB_spatial_off) # looks good yay
spawners_sdmTMB_spatial_off_cAIC <- cAIC(spawners_sdmTMB_spatial_off)
spawners_sdmTMB_spatial_off_AIC <- AIC(spawners_sdmTMB_spatial_off)

# save this file for later examination
saveRDS(spawners_sdmTMB_spatial_off, file = here::here("outputs", "spawners_sdmTMB_spatial_off.rds"))

#### Visualize SDM ####

grid_yrs <- replicate_df(glorys_static_survey_df, "year", unique(spawners$year))

spawners_predictions_spatial_off <- predict(spawners_sdmTMB_spatial_off, newdata = grid_yrs)
spawners_predictions_spatial_off_TMB <- predict(spawners_sdmTMB_spatial_off, newdata = grid_yrs, return_tmb_object = TRUE)
saveRDS(spawners_predictions_spatial_off_TMB, file = here::here("outputs", "spawners_predictions_spatial_off_TMB.rds"))

spawners_predict_map_spatial_off <- survey_area_basemap_km +
  geom_tile(data = spawners_predictions_spatial_off, aes(x = X, y = Y, fill = exp(est)),
            width = 10, height = 10) +
  scale_fill_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "yellow", limits = c(0, quantile(exp(spawners_predictions_spatial_off$est), 0.995)),
                        name = "Predicted\ndensity\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "SDMs", "spawners_predict_map_spatial_off.png"), spawners_predict_map_spatial_off, height = 12, width = 12)

#### Model comparison ####
spawners_sdmTMB_cAIC
spawners_sdmTMB_spatial_off_cAIC

spawners_sdmTMB_AIC
spawners_sdmTMB_spatial_off_AIC