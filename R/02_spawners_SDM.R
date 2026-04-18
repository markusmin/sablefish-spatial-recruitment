# 02_spawners_SDM

# this fits the SDM for spawners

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

#### Load and reformat spatial data ####
usa_spdf <- st_read(here::here("Data", "map_files", "USA_adm0.shp"))
# load BC
CAN_spdf <- st_read(here::here("Data", "map_files", "canada", "lpr_000b16a_e.shp"))
BC_spdf <- filter(CAN_spdf, PRENAME == "British Columbia")
BC_proj <- st_transform(BC_spdf, crs = 4326)


# crop them to our desired area
US_west_coast <- sf::st_crop(usa_spdf,
                             c(xmin = -126, ymin = 44, xmax = -123, ymax = 48.5))

BC_coast <- sf::st_crop(BC_proj,
                        c(xmin = -126, ymin = 44, xmax = -123, ymax = 48.5))



# convert both shapefiles to a different projection (UTM zone 10) so that they can be plotted with the sdmTMB output
UTM_zone_10_crs <- 32610

US_west_coast_proj <- sf::st_transform(US_west_coast, crs = UTM_zone_10_crs)
BC_coast_proj <- sf::st_transform(BC_coast, crs = UTM_zone_10_crs)

# make this projection into kilometers
US_west_coast_proj_km <- st_as_sf(US_west_coast_proj$geometry/1000, crs = UTM_zone_10_crs)
BC_coast_proj_km <- st_as_sf(BC_coast_proj$geometry/1000, crs = UTM_zone_10_crs)


#### create base map for visualizing data
survey_area_basemap <- ggplot(US_west_coast) +
  geom_sf() +
  geom_sf(data = BC_coast) +
  coord_sf(ylim = c(44,48.5),  xlim = c(-126, -123)) +
  scale_x_continuous(breaks = c(124,125,126)) +
  ylab("Latitude")+
  xlab("Longitude")+
  theme(plot.background = element_rect(fill = "white"),
        panel.background = element_rect(fill="white", color = "black"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = c(0.14, 0.2),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12))

survey_area_basemap_km <- ggplot(US_west_coast_proj_km) +
  geom_sf() +
  geom_sf(data = BC_coast_proj_km) + 
  ylab("Latitude")+
  xlab("Longitude")+
  theme(plot.background = element_rect(fill = "white"),
        panel.background = element_rect(fill="white", color = "black"),
        panel.border = element_rect(colour = "black", fill=NA, linewidth=1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = c(0.14, 0.2),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank())





#### Load trawl data ####
spawners <- read.csv(here::here("data_processed", "spawners_density.csv"))
recruits <- read.csv(here::here("data_processed", "recruits_density.csv"))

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


#### Load covariates ####

# load bathymetry (queried earlier)
glorys_bathy_path <- here::here("data", "GLORYS", "glorys-data-2026-04-15", "glorys-bathymetry.nc")
glorys_bathy_nc <- nc_open(glorys_bathy_path)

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
  # geom_sf(data = spawners_sf_proj_km, color = "red")

# filter to only survey
glorys_bathy_survey_depths <- subset(glorys_bathy_long_sf_proj_km, depth <= 1280)

ggplot(glorys_bathy_survey_depths, aes(color = depth)) +
  geom_sf() +
  scale_color_viridis_c()

# add trawl points on top
ggplot(glorys_bathy_survey_depths, aes(color = depth)) +
  geom_sf() +
  scale_color_viridis_c() +
  geom_sf(data = spawners_sf_proj_km, color = "red", size = 0.25, alpha = 0.5)


#### Make mesh ####

# extract coordinates from bathy
# extract only coordinates from glorys
projection_coords <- as.data.frame(st_coordinates(glorys_bathy_survey_depths))
colnames(projection_coords) <- c("X", "Y")

# extract only coordinates from trawl survey
survey_coords <- as.data.frame(st_coordinates(spawners_sf_proj_km))
colnames(survey_coords) <- c("X", "Y")

# bind together our grid from bathymetry and our samples
# combine the samples and the projection grid
dplyr::select(survey_coords, X, Y) %>% 
  bind_rows(projection_coords) -> survey_glorys_allpoints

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
trawl_gs = fm_evaluator( inla_mesh_cutoff15, loc= as.matrix(data.frame(X = projection_coords$X, Y = projection_coords$Y)))$proj$A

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

spawners_sdmTMB <- sdmTMB(n_per_km2 ~ 0 + as.factor(year),
                              data = spawners,
                              mesh = inla_mesh_cutoff15_sdmTMB,
                              time = "year",
                              spatial = "on",
                              spatiotemporal = "IID",
                              family = tweedie(link = "log"))
# examine model summary
sanity(spawners_sdmTMB) # looks good yay
spawners_sdmTMB

# save this file for later examination
saveRDS(spawners_sdmTMB, file = here::here("outputs", "spawners_sdmTMB.rds"))

#### Visualize SDM ####

grid_yrs <- replicate_df(projection_coords, "year", unique(spawners$year))

spawners_predictions <- predict(spawners_sdmTMB, newdata = grid_yrs)
spawners_predictions_TMB <- predict(spawners_sdmTMB, newdata = grid_yrs, return_tmb_object = TRUE)
saveRDS(spawners_predictions_TMB, file = here::here("outputs", "spawners_predictions_TMB.rds"))

plot_map <- function(dat, column) {
  ggplot(dat, aes(X, Y, fill = {{ column }})) +
    geom_tile() +
    coord_fixed()
}

spawners_predict_map <- plot_map(spawners_predictions, exp(est)) +
  scale_fill_viridis_c(
    trans = "sqrt",
    # trim extreme high values to make spatial variation more visible:
    na.value = "yellow", limits = c(0, quantile(exp(spawners_predictions$est), 0.995))
  ) +
  facet_wrap(~year) +
  ggtitle("Prediction (fixed effects + all random effects)",
          subtitle = paste("maximum estimated biomass density =", round(max(exp(spawners_predictions$est))))
  )

ggsave(here::here("figures", "SDMs", "spawners_predict_map.png"), spawners_predict_map, height = 12, width = 12)

spawners_predict_map <- ggplot(spawners_predictions) +
  geom_tile(aes(x = X, y = Y, fill = exp(est)),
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


spawners_predict_map_2016_2024 <- ggplot(subset(spawners_predictions, year >= 2016)) +
  geom_tile(aes(x = X, y = Y, fill = exp(est)),
            width = 10, height = 10) +
  scale_fill_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "yellow", limits = c(0, quantile(exp(spawners_predictions$est), 0.995)),
                        name = "Predicted\ndensity\n(N per km^2)") +
  facet_wrap(~year, nrow = 2) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "SDMs", "spawners_predict_map_2016_2024.png"), spawners_predict_map_2016_2024, height = 7, width = 8)

spawners_predict_map_2016_2024_new <- survey_area_basemap_km +
  geom_tile(data = subset(spawners_predictions, year >= 2016),
            aes(x = X, y = Y, fill = exp(est)),
            width = 10, height = 10) +
  scale_fill_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "yellow", limits = c(0, quantile(exp(spawners_predictions$est), 0.995)),
                        name = "Predicted\ndensity\n(N per km^2)") +
  facet_wrap(~year, nrow = 2) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "SDMs", "spawners_predict_map_2016_2024_new.png"), spawners_predict_map_2016_2024_new, height = 7, width = 8)

