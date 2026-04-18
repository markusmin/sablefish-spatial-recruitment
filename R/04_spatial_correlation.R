# 04_spatial_correlation

# this script takes the fitted SDMs for spawners and recruits and extracts indices
# while looking at spatial correlations in the abundance of spawners and recruits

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
library(r4ss)

# load the recruitment estimates from the 2025 assessment for comparison
sablefish_2025 <- SS_output(here::here("2025_sablefish_assessment"), verbose = FALSE, printstats = FALSE, hidewarn = TRUE)
sablefish_2025$timeseries %>% 
  dplyr::select(Yr, SpawnBio, Recruit_0) -> sablefish_2025_SSB_recruitment
sablefish_2025$recruit -> sablefish_2025_recruit_detail

# only keep the years overlapping with the WCGBTS
sablefish_2025_SSB_recruitment <- subset(sablefish_2025_SSB_recruitment, Yr >= 2003 & Yr <= 2024)
sablefish_2025_recruit_detail <- subset(sablefish_2025_recruit_detail, Yr >= 2003 & Yr <= 2024)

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

#### Load covariates and create a grid ####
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

### visualize the grid
survey_area_basemap_km +
  geom_point(data = projection_coords, aes(x = X, y = Y))

### create separate grids by latitudinal bin
# first, convert to an sf so we can deal with the projections
st_as_sf(projection_coords, coords = c("X", "Y"), crs = UTM_zone_10_crs) %>% 
  mutate(geometry = geometry * 1000) %>% 
  st_set_crs(UTM_zone_10_crs) %>% 
  sf::st_transform(., crs = 4326) -> projection_coords_lat_lon

# break this into latitudinal bins from 31 to 48
projection_coords_lat_lon %>% 
  # first, assign to bins
  mutate(lat_band = paste0(floor(st_coordinates(.)[, "Y"]), "-", ceiling(st_coordinates(.)[, "Y"]))) %>% 
  filter(lat_band != "48-48") -> projection_coords_lat_lon

# now split into named list of separate sf objects for each bin
projection_coords_lat_strips <- split(projection_coords_lat_lon, projection_coords_lat_lon$lat_band)

### replicate these grids across all years
grid_yrs_31_32 <- replicate_df(projection_coords_lat_strips[["31-32"]], "year", unique(spawners$year))
grid_yrs_32_33 <- replicate_df(projection_coords_lat_strips[["32-33"]], "year", unique(spawners$year))
grid_yrs_33_34 <- replicate_df(projection_coords_lat_strips[["33-34"]], "year", unique(spawners$year))
grid_yrs_34_35 <- replicate_df(projection_coords_lat_strips[["34-35"]], "year", unique(spawners$year))
grid_yrs_35_36 <- replicate_df(projection_coords_lat_strips[["35-36"]], "year", unique(spawners$year))
grid_yrs_36_37 <- replicate_df(projection_coords_lat_strips[["36-37"]], "year", unique(spawners$year))
grid_yrs_37_38 <- replicate_df(projection_coords_lat_strips[["37-38"]], "year", unique(spawners$year))
grid_yrs_38_39 <- replicate_df(projection_coords_lat_strips[["38-39"]], "year", unique(spawners$year))
grid_yrs_39_40 <- replicate_df(projection_coords_lat_strips[["39-40"]], "year", unique(spawners$year))
grid_yrs_40_41 <- replicate_df(projection_coords_lat_strips[["40-41"]], "year", unique(spawners$year))
grid_yrs_41_42 <- replicate_df(projection_coords_lat_strips[["41-42"]], "year", unique(spawners$year))
grid_yrs_42_43 <- replicate_df(projection_coords_lat_strips[["42-43"]], "year", unique(spawners$year))
grid_yrs_43_44 <- replicate_df(projection_coords_lat_strips[["43-44"]], "year", unique(spawners$year))
grid_yrs_44_45 <- replicate_df(projection_coords_lat_strips[["44-45"]], "year", unique(spawners$year))
grid_yrs_45_46 <- replicate_df(projection_coords_lat_strips[["45-46"]], "year", unique(spawners$year))
grid_yrs_46_47 <- replicate_df(projection_coords_lat_strips[["46-47"]], "year", unique(spawners$year))
grid_yrs_47_48 <- replicate_df(projection_coords_lat_strips[["47-48"]], "year", unique(spawners$year))



#### Load sdmTMB models and predict for different grids ####

# load the two sdmTMB models
recruits_sdmTMB <- readRDS(file = here::here("outputs", "recruits_sdmTMB.rds"))
spawners_sdmTMB <- readRDS(file = here::here("outputs", "spawners_sdmTMB.rds"))

recruits_predictions_TMB <- readRDS(here::here("outputs", "recruits_predictions_TMB.rds"))
spawners_predictions_TMB <- readRDS(here::here("outputs", "spawners_predictions_TMB.rds"))

# predict to each of our grids







# get the indices
# for now, turn bias correct off just for speed
recruits_coastwide_index <- get_index(recruits_predictions_TMB, bias_correct = FALSE)
spawners_coastwide_index <- get_index(spawners_predictions_TMB, bias_correct = FALSE)

# join with assessment 
recruits_coastwide_index %>% 
  left_join(sablefish_2025_SSB_recruitment, join_by(year == Yr)) -> recruits_coastwide_index

ggplot(recruits_coastwide_index, aes(x = est, y = Recruit_0)) +
  geom_point()
cor(recruits_coastwide_index$est, recruits_coastwide_index$Recruit_0)
# they're highly correlated



