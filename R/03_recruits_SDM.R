# 03_recruits_SDM

# this fits the SDM for recruits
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
recruits <- read.csv(here::here("data_processed", "recruits_density.csv"))

# to create a mesh, we just need the sample locations - so it doesn't matter which of the above we use
# convert to sf then to UTM zone 10
st_as_sf(recruits, coords = c("Longitude_dd", "Latitude_dd"), crs = 4326) -> recruits_sf
sf::st_transform(recruits_sf, crs = UTM_zone_10_crs) -> recruits_sf_proj

# convert to km
recruits_sf_proj_km <- recruits_sf_proj
recruits_sf_proj_km$geometry <- recruits_sf_proj$geometry/1000

recruits_sf_proj_km <- st_set_crs(recruits_sf_proj_km, UTM_zone_10_crs)

# add these X Y coordinates back to the original recruits df
recruits$X <- st_coordinates(recruits_sf_proj_km)[,1]
recruits$Y <- st_coordinates(recruits_sf_proj_km)[,2]

#### Make mesh ####

# extract only coordinates from trawl survey
survey_coords <- as.data.frame(st_coordinates(recruits_sf_proj_km))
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

#### Version 1: spatial on ####

recruits_sdmTMB <- sdmTMB(n_per_km2 ~ 0 + as.factor(year),
                              data = recruits,
                              mesh = inla_mesh_cutoff15_sdmTMB,
                              time = "year",
                              # spatial = "on",
                              spatiotemporal = "IID",
                              family = tweedie(link = "log"))
# examine model summary
sanity(recruits_sdmTMB) # looks good yay
recruits_sdmTMB
recruits_sdmTMB_cAIC <- cAIC(recruits_sdmTMB)
recruits_sdmTMB_AIC <- AIC(recruits_sdmTMB)

# save this file for later examination
saveRDS(recruits_sdmTMB, file = here::here("outputs", "recruits_sdmTMB.rds"))

#### Visualize SDM ####

grid_yrs <- replicate_df(glorys_static_survey_df, "year", unique(recruits$year))

recruits_predictions <- predict(recruits_sdmTMB, newdata = grid_yrs)
recruits_predictions_TMB <- predict(recruits_sdmTMB, newdata = grid_yrs, return_tmb_object = TRUE)
saveRDS(recruits_predictions_TMB, file = here::here("outputs", "recruits_predictions_TMB.rds"))

recruits_predict_map <- survey_area_basemap_km +
  geom_tile(data = recruits_predictions, aes(x = X, y = Y, fill = exp(est)),
            width = 10, height = 10) +
  scale_fill_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "yellow", limits = c(0, quantile(exp(recruits_predictions$est), 0.995)),
                        name = "Predicted\ndensity\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "SDMs", "recruits_predict_map.png"), recruits_predict_map, height = 12, width = 12)


#### Version 2 - spatial off, year on ####
recruits_sdmTMB_spatial_off <- sdmTMB(n_per_km2 ~ 0 + as.factor(year),
                          data = recruits,
                          mesh = inla_mesh_cutoff15_sdmTMB,
                          time = "year",
                          # spatial = "on",
                          spatial = "off",
                          spatiotemporal = "IID",
                          family = tweedie(link = "log"))
# examine model summary
sanity(recruits_sdmTMB_spatial_off) # looks good yay
recruits_sdmTMB_spatial_off_cAIC <- cAIC(recruits_sdmTMB_spatial_off)
recruits_sdmTMB_spatial_off_AIC <- AIC(recruits_sdmTMB_spatial_off)

# save this file for later examination
saveRDS(recruits_sdmTMB_spatial_off, file = here::here("outputs", "recruits_sdmTMB_spatial_off.rds"))

#### Visualize SDM ####

grid_yrs <- replicate_df(glorys_static_survey_df, "year", unique(recruits$year))

recruits_predictions_spatial_off <- predict(recruits_sdmTMB_spatial_off, newdata = grid_yrs)
recruits_predictions_spatial_off_TMB <- predict(recruits_sdmTMB_spatial_off, newdata = grid_yrs, return_tmb_object = TRUE)
saveRDS(recruits_predictions_spatial_off_TMB, file = here::here("outputs", "recruits_predictions_spatial_off_TMB.rds"))

recruits_predict_map_spatial_off <- survey_area_basemap_km +
  geom_tile(data = recruits_predictions_spatial_off, aes(x = X, y = Y, fill = exp(est)),
            width = 10, height = 10) +
  scale_fill_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "yellow", limits = c(0, quantile(exp(recruits_predictions_spatial_off$est), 0.995)),
                        name = "Predicted\ndensity\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "SDMs", "recruits_predict_map_spatial_off.png"), recruits_predict_map_spatial_off, height = 12, width = 12)


#### Version 3 - spatial on, year off ####
recruits_sdmTMB_year_off <- sdmTMB(n_per_km2 ~ 0, # + as.factor(year),
                                      data = recruits,
                                      mesh = inla_mesh_cutoff15_sdmTMB,
                                      time = "year",
                                      spatial = "on",
                                      spatiotemporal = "IID",
                                      family = tweedie(link = "log"))
# examine model summary
sanity(recruits_sdmTMB_year_off) # looks good yay
recruits_sdmTMB_spatial_off_cAIC <- cAIC(recruits_sdmTMB_year_off)
recruits_sdmTMB_year_off_AIC <- AIC(recruits_sdmTMB_year_off)

# save this file for later examination
saveRDS(recruits_sdmTMB_year_off, file = here::here("outputs", "recruits_sdmTMB_year_off.rds"))

#### Visualize SDM ####

grid_yrs <- replicate_df(glorys_static_survey_df, "year", unique(recruits$year))

recruits_predictions_year_off <- predict(recruits_sdmTMB_year_off, newdata = grid_yrs)
recruits_predictions_year_off_TMB <- predict(recruits_sdmTMB_year_off, newdata = grid_yrs, return_tmb_object = TRUE)
saveRDS(recruits_predictions_year_off_TMB, file = here::here("outputs", "recruits_predictions_year_off_TMB.rds"))

recruits_predict_map_year_off <- survey_area_basemap_km +
  geom_tile(data = recruits_predictions_year_off, aes(x = X, y = Y, fill = exp(est)),
            width = 10, height = 10) +
  scale_fill_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "yellow", limits = c(0, quantile(exp(recruits_predictions_year_off$est), 0.995)),
                        name = "Predicted\ndensity\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "SDMs", "recruits_predict_map_year_off.png"), recruits_predict_map_year_off, height = 12, width = 12)


#### Model comparison ####
recruits_sdmTMB_cAIC
recruits_sdmTMB_spatial_off_cAIC
recruits_sdmTMB_spatial_off_year_off_cAIC

recruits_sdmTMB_AIC
recruits_sdmTMB_spatial_off_AIC
recruits_sdmTMB_spatial_off_year_off_AIC



#### Load mixed layer depth ####

# load MLD (queried earlier)
glorys_mld_path <- here::here("data", "GLORYS", "glorys-data-2026-04-15", "glorys-monthly-MLD-1993-01-01-2026-03-24-1200m.nc")
glorys_mld_nc <- nc_open(glorys_mld_path)

# get the lat lon values out of the file
lon <- ncvar_get(glorys_mld_nc, "longitude")
lat <- ncvar_get(glorys_mld_nc, "latitude")
# get the time out of the file
time <- ncvar_get(glorys_mld_nc, "time")

# get the depth values out
# FOR now - just get one time slice
mld <- ncvar_get(glorys_mld_nc, "mlotst")[,,398]

# assemble these into a grid
mld_grid <- as.data.frame(mld)
colnames(mld_grid) <- lat
rownames(mld_grid) <- lon
mld_grid %>% 
  rownames_to_column("lon") %>% 
  pivot_longer(cols = -c("lon"), values_to = "mld", names_to = "lat") %>% 
  mutate(lon = as.numeric(lon), lat = as.numeric(lat)) -> glorys_mld_long


# convert to sf then to UTM zone 10
st_as_sf(glorys_mld_long, coords = c("lon", "lat"), crs = 4326) -> glorys_mld_long_sf
sf::st_transform(glorys_mld_long_sf, crs = UTM_zone_10_crs) -> glorys_mld_long_sf_proj

# convert to km
glorys_mld_long_sf_proj_km <- glorys_mld_long_sf_proj
glorys_mld_long_sf_proj_km$geometry <- glorys_mld_long_sf_proj$geometry/1000

glorys_mld_long_sf_proj_km <- st_set_crs(glorys_mld_long_sf_proj_km, UTM_zone_10_crs)

# subset this to only ocean
glorys_mld_long_sf_proj_km$dist_shore <- as.numeric(st_distance(glorys_mld_long_sf_proj_km, US_west_coast_proj_km))
# glorys_mld_long_sf_proj_km %>% 
#   # filter(dist_shore <= 100 & dist_shore >= 0.5) -> glorys_mld_long_sf_proj_km
#   filter(dist_shore >= 0.5) -> glorys_mld_long_sf_proj_km

# visualize current grid - looks pretty cool, but doesn't match survey depths
ggplot(glorys_mld_long_sf_proj_km, aes(color = mld)) +
  geom_sf() +
  scale_color_viridis_c() +
  ggtitle("Mixed layer depth in February 2024") +
  theme(axis.text = element_blank(),
        axis.title = element_blank())
# geom_sf(data = recruits_sf_proj_km, color = "red")

# filter to only survey
glorys_mld_survey_depths <- subset(glorys_mld_long_sf_proj_km, depth <= 1280)

ggplot(glorys_mld_survey_depths, aes(color = mld)) +
  geom_sf() +
  scale_color_viridis_c()


#### Load transport ####

# load transport (queried earlier)
glorys_crossshelf_path <- here::here("data", "GLORYS", "glorys-data-2026-04-15", "glorys-monthly-crossshelf-eastward-1993-01-01-2021-06-30-4705.35400390625m.nc")
glorys_crossshelf_nc <- nc_open(glorys_crossshelf_path)

# get the lat lon values out of the static file
lon <- ncvar_get(glorys_bathy_nc, "longitude")
lat <- ncvar_get(glorys_bathy_nc, "latitude")
# get the depth values out
depth <- ncvar_get(glorys_bathy_nc, "deptho")

# assemble these into a grid
bathy_grid <- as.data.frame(depth)
colnames(bathy_grid) <- lat
rownames(bathy_grid) <- lon
bathy_grid %>% 
  rownames_to_column("lon") %>% 
  pivot_longer(cols = -c("lon"), values_to = "depth", names_to = "lat") %>% 
  mutate(lon = as.numeric(lon), lat = as.numeric(lat)) -> glorys_bathy_long


# convert to sf then to UTM zone 10
st_as_sf(glorys_bathy_long, coords = c("lon", "lat"), crs = 4326) -> glorys_bathy_long_sf
sf::st_transform(glorys_bathy_long_sf, crs = UTM_zone_10_crs) -> glorys_bathy_long_sf_proj

# convert to km
glorys_bathy_long_sf_proj_km <- glorys_bathy_long_sf_proj
glorys_bathy_long_sf_proj_km$geometry <- glorys_bathy_long_sf_proj$geometry/1000

glorys_bathy_long_sf_proj_km <- st_set_crs(glorys_bathy_long_sf_proj_km, UTM_zone_10_crs)

# subset this to only ocean
glorys_bathy_long_sf_proj_km$dist_shore <- as.numeric(st_distance(glorys_bathy_long_sf_proj_km, US_west_coast_proj_km))
# glorys_bathy_long_sf_proj_km %>% 
#   # filter(dist_shore <= 100 & dist_shore >= 0.5) -> glorys_bathy_long_sf_proj_km
#   filter(dist_shore >= 0.5) -> glorys_bathy_long_sf_proj_km

# visualize current grid - looks pretty cool, but doesn't match survey depths
ggplot(glorys_bathy_long_sf_proj_km, aes(color = depth)) +
  geom_sf() +
  scale_color_viridis_c()
# geom_sf(data = recruits_sf_proj_km, color = "red")

# filter to only survey
glorys_bathy_survey_depths <- subset(glorys_bathy_long_sf_proj_km, depth <= 1280)

ggplot(glorys_bathy_survey_depths, aes(color = depth)) +
  geom_sf() +
  scale_color_viridis_c()