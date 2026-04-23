# 02_ocean_processing

# This script processes the GLORYS outputs we previously queried from Copernicus.

library(here)
library(tidyverse)
library(ggpubr)
library(sf)
library(viridis)
library(ncdf4)
library(reshape2)
library(metR)

source(here::here("R", "functions", "load_reformat_spatial_data.R"))





#### Load the ncdf files ####
# load the cell dimensions
glorys_cell_dim_path <- here::here("data", "GLORYS", "glorys-data-2026", "glorys-cell-dimensions-meters.nc")
glorys_cell_dim_nc <- nc_open(glorys_cell_dim_path)

# get the lat lon values out of the 2d file
lon_cd <- ncvar_get(glorys_cell_dim_nc, "longitude")
lat_cd <- ncvar_get(glorys_cell_dim_nc, "latitude")
depth_cd <- ncvar_get(glorys_cell_dim_nc, "depth")
# get the values for the variables
x_dim <- ncvar_get(glorys_cell_dim_nc, "e1t")
y_dim <- ncvar_get(glorys_cell_dim_nc, "e2t")
z_dim <- ncvar_get(glorys_cell_dim_nc, "e3t")
# how different are the cells?
summary(as.vector(x_dim))
summary(as.vector(y_dim))
summary(as.vector(z_dim))
# y is all the same. x is a bit different, z is very different - much higher resolution
# (smaller z) near the surface


# define function to load variables
load_glorys_2d <- function(ncdf_file_name, variable_name_glorys, variable_name){
  ## load file
  glorys_path <- here::here("data", "GLORYS", "glorys-data-2026", ncdf_file_name)
  glorys_nc <- nc_open(glorys_path)
  
  # get the lat lon values out of the 2d file
  lon <- ncvar_get(glorys_nc, "longitude")
  lat <- ncvar_get(glorys_nc, "latitude")
  # get the values for the variable
  variable <- ncvar_get(glorys_nc, variable_name_glorys)
  
  # assemble these into a grid
  grid <- as.data.frame(variable)
  colnames(grid) <- lat
  rownames(grid) <- lon
  grid %>% 
    rownames_to_column("lon") %>% 
    pivot_longer(cols = -c("lon"), values_to = variable_name, names_to = "lat") %>% 
    mutate(lon = as.numeric(lon), lat = as.numeric(lat)) -> glorys_long
  
  return(glorys_long)
}

load_glorys_3d <- function(ncdf_file_name, variable_name_glorys, variable_name){
  ## load file
  glorys_path <- here::here("data", "GLORYS", "glorys-data-2026", ncdf_file_name)
  glorys_nc <- nc_open(glorys_path)
  
  # get the lat lon values out of the 2d file
  lon <- ncvar_get(glorys_nc, "longitude")
  lat <- ncvar_get(glorys_nc, "latitude")
  # get the time out of the file
  time <- ncvar_get(glorys_nc, "time")
  
  # get the values for the variable
  variable <- ncvar_get(glorys_nc, variable_name_glorys)
  
  # assign lat, lon, and time to the dimnames
  dimnames(variable) <- list(lon = lon, lat = lat, time = time)
  
  # use melt to turn it into long form
  glorys_long <- reshape2::melt(variable, value.name = variable_name)
  
  # convert time into a date
  origin <- as.POSIXct("1950-01-01 00:00:00", tz = "UTC")
  glorys_long$time <- as.POSIXct(glorys_long$time * 3600, origin = origin, tz = "UTC")
  
  return(glorys_long)
}

load_glorys_4d <- function(ncdf_file_name, variable_name_glorys, variable_name){
  ## load file
  glorys_path <- here::here("data", "GLORYS", "glorys-data-2026", ncdf_file_name)
  glorys_nc <- nc_open(glorys_path)
  
  # get the lat lon values out of the 2d file
  lon <- ncvar_get(glorys_nc, "longitude")
  lat <- ncvar_get(glorys_nc, "latitude")
  # get the time out of the file
  time <- ncvar_get(glorys_nc, "time")
  # get the depth out of the file
  depth <- ncvar_get(glorys_nc, "depth")
  
  # get the values for the variable
  variable <- ncvar_get(glorys_nc, variable_name_glorys)
  
  # assign lat, lon, and time to the dimnames
  dimnames(variable) <- list(lon = lon, lat = lat, depth = depth, time = time)
  
  # use melt to turn it into long form
  glorys_long <- reshape2::melt(variable, value.name = variable_name)
  
  # convert time into a date
  origin <- as.POSIXct("1950-01-01 00:00:00", tz = "UTC")
  glorys_long$time <- as.POSIXct(glorys_long$time * 3600, origin = origin, tz = "UTC")
  
  return(glorys_long)
}

## static variables  
# load bathymetry
glorys_bathy <- load_glorys_2d(ncdf_file_name = "glorys-bathymetry.nc", 
                                   variable_name_glorys = "deptho", 
                                   variable_name = "depth")

# add distance from shore to this, call it static
# Calculate distance to shore
st_as_sf(glorys_bathy, coords = c("lon", "lat"), crs = 4326) -> glorys_bathy_sf
st_distance(glorys_bathy_sf, US_west_coast) -> glorys_bathy_dist_shore
glorys_bathy_sf$dist_shore_km <- as.numeric(glorys_bathy_dist_shore)/1000
glorys_bathy_sf$dist_shore_nm <- glorys_bathy_sf$dist_shore_km/1.852
# convert back to data frame
as.tibble(st_coordinates(glorys_bathy_sf)) %>% 
  dplyr::rename(lon = X, lat = Y) -> glorys_bathy_coords
st_drop_geometry(glorys_bathy_sf) -> glorys_static
glorys_static <- cbind(glorys_static, glorys_bathy_coords)
glorys_static$coords <- paste0(glorys_static$lat, ", ", glorys_static$lon)
glorys_static <- dplyr::rename(glorys_static, bottom_depth = depth)

## monthly variables, 2d in ocean plus time

# # Load MLD
glorys_mld <- load_glorys_3d(ncdf_file_name = "glorys-monthly-MLD-2002-01-01-2026-03-24.nc",
                             variable_name_glorys = "mlotst",
                             variable_name = "mld")

# Load bottomT
glorys_bottom_temp <- load_glorys_3d(ncdf_file_name = "glorys-monthly-bottomT-2002-01-01-2026-03-24.nc",
                             variable_name_glorys = "bottomT",
                             variable_name = "bottom_temp")

# Load SSH
glorys_bottom_temp <- load_glorys_3d(ncdf_file_name = "glorys-monthly-sea-surface-height-2002-01-01-2026-03-24-1200m.nc",
                                     variable_name_glorys = "zos",
                                     variable_name = "SSH")


## monthly variables, 3d in ocean plus time
# Load cross-shore transport
glorys_xshelf_east <- load_glorys_4d(ncdf_file_name = "glorys-monthly-crossshelf-eastward-2002-01-01-2026-03-24-1200m.nc", 
                             variable_name_glorys = "uo",
                             variable_name = "xshelf_eastward")

# Load long-shore transport
glorys_longshore_north <- load_glorys_4d(ncdf_file_name = "glorys-monthly-longshore-northward-2002-01-01-2026-03-24-1200m.nc", 
                                     variable_name_glorys = "vo",
                                     variable_name = "longshore_northward")

# No daily variables for now, the files are too big
# ## daily variables, no depth (2d plus time)
# # Load MLD
glorys_mld_daily <- load_glorys_3d(ncdf_file_name = "glorys-daily-MLD-2002-01-01-2026-03-24.nc",
                             variable_name_glorys = "mlotst",
                             variable_name = "mld")
# 
# # Load bottomT
# glorys_bottom_temp <- load_glorys_3d(ncdf_file_name = "glorys-daily-bottomT-2002-01-01-2026-03-24.nc", 
#                              variable_name_glorys = "bottomT",
#                              variable_name = "bottom_temp")
# 
# # Load SSH
# glorys_bottom_temp <- load_glorys_3d(ncdf_file_name = "glorys-daily-sea-surface-height-2002-01-01-2026-03-24-1200m.nc", 
#                                      variable_name_glorys = "zos",
#                                      variable_name = "SSH")


#### Transform into hypotheses and export ####

#### Cross-shelf transport ####

### CSTpjuv:
# Time: Apr-Nov
# Depth: Surface waters
# Longitudinal extent: 0-150 nmi

# Step 1: Extract only surface waters
subset(glorys_xshelf_east, depth < 1)  %>% 
  dplyr::select(-depth) %>% 
  mutate(month = month(time),
         year = year(time)) -> glorys_xshelf_east_surface

# Let's visualize this... with arrows!
xshelf_surface_april_2023_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_xshelf_east_surface, time == ymd("2023-04-01")), aes(x = lon, y = lat, dx = xshelf_eastward, dy = 0, color = xshelf_eastward), skip = 1)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = c(0.75, 0.8))


ggsave(here::here("figures", "glorys", "xshelf_surface_april_2023_map.png"), xshelf_surface_april_2023_map, height = 8, width = 6)

# visualize by month leading up to survey - april, may, june, july, august
# Compare 2023 (boom recruitment) and 2022 (bust recruitment)
xshelf_surface_2023_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_xshelf_east_surface, month %in% c(4:8) & year == 2023), aes(x = lon, y = lat, dx = xshelf_eastward, dy = 0, color = xshelf_eastward), skip = 2)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = "bottom") +
  facet_wrap(~month, nrow = 1)

ggsave(here::here("figures", "glorys", "xshelf_surface_2023_map.png"), xshelf_surface_2023_map, height = 6, width = 16)

xshelf_surface_2022_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_xshelf_east_surface, month %in% c(4:8) & year == 2022), aes(x = lon, y = lat, dx = xshelf_eastward, dy = 0, color = xshelf_eastward), skip = 2)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = "bottom") +
  facet_wrap(~month, nrow = 1)

ggsave(here::here("figures", "glorys", "xshelf_surface_2022_map.png"), xshelf_surface_2022_map, height = 6, width = 16)

# get mean across those months
subset(glorys_xshelf_east_surface, month %in% 4:8) %>% 
  dplyr::select(-time) %>% 
  group_by(lon, lat, year) %>% 
  summarise(mean_xshelf_eastward = mean(xshelf_eastward)) -> glorys_xshelf_east_surface_apr_aug_mean

xshelf_surface_mean_2022_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_xshelf_east_surface_apr_aug_mean, year == 2022), aes(x = lon, y = lat, dx = mean_xshelf_eastward, dy = 0, color = mean_xshelf_eastward), skip = 1)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = c(0.75, 0.8))

ggsave(here::here("figures", "glorys", "xshelf_surface_mean_2022_map.png"), xshelf_surface_mean_2022_map, height = 8, width = 6)

xshelf_surface_mean_2023_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_xshelf_east_surface_apr_aug_mean, year == 2023), aes(x = lon, y = lat, dx = mean_xshelf_eastward, dy = 0, color = mean_xshelf_eastward), skip = 1)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = c(0.75, 0.8))

ggsave(here::here("figures", "glorys", "xshelf_surface_mean_2023_map.png"), xshelf_surface_mean_2023_map, height = 8, width = 6)

### LSTpjuv
# Time: Apr-Nov
# Depth: Surface waters
# Longitudinal extent: 0-150 nmi

# Step 1: Extract only surface waters
subset(glorys_longshore_north, depth < 1) %>% 
  dplyr::select(-depth) %>% 
  mutate(month = month(time),
         year = year(time)) -> glorys_longshore_north_surface

# Let's visualize this... with arrows!
longshore_surface_april_2023_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_longshore_north_surface, time == ymd("2023-04-01")), aes(x = lon, y = lat, dx = 0, dy = longshore_northward, color = longshore_northward), skip = 1)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = c(0.75, 0.8))


ggsave(here::here("figures", "glorys", "longshore_surface_april_2023_map.png"), longshore_surface_april_2023_map, height = 8, width = 6)

# visualize by month leading up to survey - april, may, june, july, august
# Compare 2023 (boom recruitment) and 2022 (bust recruitment)
longshore_surface_2023_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_longshore_north_surface, month %in% c(4:8) & year == 2023), aes(x = lon, y = lat, dx = 0, dy = longshore_northward, color = longshore_northward), skip = 2)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = "bottom") +
  facet_wrap(~month, nrow = 1)

ggsave(here::here("figures", "glorys", "longshore_surface_2023_map.png"), longshore_surface_2023_map, height = 6, width = 16)

longshore_surface_2022_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_longshore_north_surface, month %in% c(4:8) & year == 2022), aes(x = lon, y = lat, dx = 0, dy = longshore_northward, color = longshore_northward), skip = 2)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = "bottom") +
  facet_wrap(~month, nrow = 1)

ggsave(here::here("figures", "glorys", "longshore_surface_2022_map.png"), longshore_surface_2022_map, height = 6, width = 16)

# get mean across those months
subset(glorys_longshore_north_surface, month %in% 4:8) %>% 
  dplyr::select(-time) %>% 
  group_by(lon, lat, year) %>% 
  summarise(mean_longshore_northward = mean(longshore_northward)) -> glorys_longshore_north_surface_apr_aug_mean

longshore_surface_mean_2022_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_longshore_north_surface_apr_aug_mean, year == 2022), aes(x = lon, y = lat, dx = 0, dy = mean_longshore_northward, color = mean_longshore_northward), skip = 1)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = c(0.75, 0.8))

ggsave(here::here("figures", "glorys", "longshore_surface_mean_2022_map.png"), longshore_surface_mean_2022_map, height = 8, width = 6)

longshore_surface_mean_2023_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_longshore_north_surface_apr_aug_mean, year == 2023), aes(x = lon, y = lat, dx = 0, dy = mean_longshore_northward, color = mean_longshore_northward), skip = 1)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = c(0.75, 0.8))

ggsave(here::here("figures", "glorys", "longshore_surface_mean_2023_map.png"), longshore_surface_mean_2023_map, height = 8, width = 6)


### Visualize CST and LST on the same plot

glorys_xshelf_east_surface %>% 
  left_join(glorys_longshore_north_surface, by = c("lon", "lat", "time", "month", "year")) -> glorys_surface_transport

# Let's visualize this... with arrows!
surface_transport_april_2023_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_surface_transport, time == ymd("2023-04-01")), aes(x = lon, y = lat, dx = xshelf_eastward, dy = longshore_northward), skip = 1)+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = c(0.75, 0.8))


ggsave(here::here("figures", "glorys", "surface_transport_april_2023_map.png"), surface_transport_april_2023_map, height = 8, width = 6)


### CSTbjuv:
# Time: Aug-Nov (note that this is during or after pass 2)
  # let's update this to June - September... better aligned with survey?
# Depth: 0-250 m
# Longitudinal extent: 0-250 m isobath

# Step 1: Create a static df based on the longitudinal extent
bjuv_static <- subset(glorys_static, bottom_depth <= 250)

# Step 2: Subset by bjuv_static and time
glorys_xshelf_east$month <- month(glorys_xshelf_east$time)
glorys_xshelf_east$year <- year(glorys_xshelf_east$time)
glorys_xshelf_east$coords <- paste0(glorys_xshelf_east$lat, ", ", glorys_xshelf_east$lon)
subset(glorys_xshelf_east, month %in% c(6,7,8,9) & coords %in% bjuv_static$coords) %>% 
  left_join(bjuv_static, by = c("lon", "lat", "coords")) -> glorys_xshelf_bjuv

# Step 3: Calculate values in the water column for each lat/lon
glorys_xshelf_bjuv %>% 
  # dplyr::select(lon, lat, xshelf_eastward, year) %>%
  group_by(lon, lat, year) %>% 
  # there are tons of NAs, because the array representing the ocean has far deeper depths than 250 m
  summarise(mean_xshelf_eastward = mean(xshelf_eastward, na.rm = T)) -> glorys_xshelf_bjuv_annual_means

xshelf_bjuv_jun_sep_2023_map <- survey_area_basemap +
  geom_arrow(data = subset(glorys_xshelf_bjuv_annual_means, year == 2023), aes(x = lon, y = lat, dx = mean_xshelf_eastward, dy = 0, color = mean_xshelf_eastward))+
  scale_color_viridis_c(option = "magma") +
  theme(legend.position = c(0.75, 0.8))

ggsave(here::here("figures", "glorys", "xshelf_bjuv_jun_sep_2023_map.png"), xshelf_bjuv_jun_sep_2023_map, height = 8, width = 6)




#### MLD: mean value from Jan-Apr #####

glorys_mld$month <- month(glorys_mld$time)
glorys_mld$year <- year(glorys_mld$time)
subset(glorys_mld, month %in% c(1,2,3,4) & year != 2026) %>% 
  dplyr::select(-c(time, month)) %>%
  summarise(mean_mld = mean(mld), .by = c(year, lon, lat)) -> mld_jan_apr_annual_means

write.csv(mld_jan_apr_annual_means, here::here("data_processed", "glorys_covariates", "mld_jan_apr_annual_means.csv"), row.names = FALSE)



#### recreate indices from sablefish assessment
# Let's see if we can re-create some of the time series from the 2025 assessment
# Note that they only used values from 40-48 N
# Mixed layer depth:
# Time: Jan-Apr
# Depth: 300-835 m (I don't think this is relevant here; I think it's for the transport variables)
# Longitudinal extent: 500 m bottom depth; seaward to 170 nmi

# Step 1: Create a static df based on the longitudinal extent
# mld_static <- subset(glorys_static, depth >= 500 & dist_shore_nm <= 170 & lat <= 48 & lat >= 40)
mld_static <- subset(glorys_static, bottom_depth >= 500 & dist_shore_nm <= 170)

# check what this looks like
survey_area_basemap +
  geom_point(data = mld_static, aes(x = lon, y = lat))


# Step 2: Subset by mld_static and time
glorys_mld$month <- month(glorys_mld$time)
glorys_mld$coords <- paste0(glorys_mld$lat, ", ", glorys_mld$lon)
subset(glorys_mld, month %in% c(1,2,3,4) & coords %in% mld_static$coords) %>% 
  left_join(mld_static, by = c("lon", "lat", "coords")) -> glorys_mld_for_cov

# Step 3: summarize annual means
glorys_mld_for_cov$year <- year(glorys_mld_for_cov$time)
glorys_mld_for_cov %>% 
  group_by(year) %>% 
  summarise(mean_mld = mean(mld)) -> mld_annual_means


mld_monthly_annual_means_plot <- ggplot(mld_annual_means, aes(x = year, y = mean_mld)) +
  geom_line() +
  theme_bw()

# Do this the way they did for the assessment - change how things are subset

# 1. Subsetted data by bottom depth, mixed-layer depth, and distance from shore as relevant (Table 43).
subset(glorys_mld, coords %in% mld_static$coords) %>% 
  left_join(mld_static, by = c("lon", "lat", "coords")) -> glorys_mld_for_cov

# 2. Calculated the daily average across the depth and latitude frames.
glorys_mld_for_cov$year <- year(glorys_mld_for_cov$time)
glorys_mld_for_cov %>% 
  group_by(month, year) %>% 
  summarise(mean_mld = mean(mld)) -> mld_monthly_means

# 3. Subsetted #2 by the relevant monthly/seasonal time periods.  
# 4. Calculated the annual average for 1993-2024 for each potential predictor.
subset(mld_monthly_means, month %in% c(1,2,3,4)) %>% 
  group_by(year) %>% 
  summarise(mean_mld = mean(mean_mld)) -> mld_annual_means_assessment


mld_annual_means_assessment_plot <- ggplot(mld_annual_means_assessment, aes(x = year, y = mean_mld)) +
  geom_line() +
  theme_bw()

# doesn't matter!

## re-run with the daily values for mld to see if it's different


# Step 2: Subset by mld_static and time
glorys_mld_daily$month <- month(glorys_mld_daily$time)
glorys_mld_daily$coords <- paste0(glorys_mld_daily$lat, ", ", glorys_mld_daily$lon)
subset(glorys_mld_daily, month %in% c(1,2,3,4) & coords %in% mld_static$coords) %>% 
  left_join(mld_static, by = c("lon", "lat", "coords")) -> glorys_mld_daily_for_cov

# Step 3: summarize annual means
glorys_mld_daily_for_cov$year <- year(glorys_mld_daily_for_cov$time)
glorys_mld_daily_for_cov %>% 
  group_by(year) %>% 
  summarise(mean_mld = mean(mld)) -> mld_daily_annual_means


mld_daily_annual_means_plot <- ggplot(mld_daily_annual_means, aes(x = year, y = mean_mld)) +
  geom_line() +
  theme_bw()

mld_monthly_annual_means_plot
mld_daily_annual_means_plot

# It's essentially a 1:1. This isn't why they're different
plot(x = subset(mld_annual_means, year != 2026)$mean_mld, y = subset(mld_daily_annual_means, year != 2026)$mean_mld)
