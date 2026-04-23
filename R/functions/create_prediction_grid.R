# create_prediction_grid

library(here)
library(tidyverse)
library(sf)
library(ncdf4)
library(nwfscSurvey)

source(here::here("R", "functions", "load_reformat_spatial_data.R"))
#### Load trawl data
spawners <- read.csv(here::here("data_processed", "spawners_density.csv"))
recruits <- read.csv(here::here("data_processed", "recruits_density.csv"))


# visualize the cells available to the survey - this is the region we want to predict to
survey_area_basemap +
  geom_point(data = availablecells, aes(x = Cent.Long, y = Cent.Lat, color = Depth.Range))

# take available cells to create a grid
# convert to sf then to UTM zone 10
st_as_sf(availablecells, coords = c("Cent.Long", "Cent.Lat"), crs = 4326) -> trawl_cells_sf
sf::st_transform(trawl_cells_sf, crs = UTM_zone_10_crs) -> trawl_cells_sf_proj

# convert to km
trawl_cells_sf_proj_km <- trawl_cells_sf_proj
trawl_cells_sf_proj_km$geometry <- trawl_cells_sf_proj$geometry/1000

trawl_cells_sf_proj_km <- st_set_crs(trawl_cells_sf_proj_km, UTM_zone_10_crs)

# visualize grid
survey_area_basemap_km +
  geom_sf(data = trawl_cells_sf_proj_km, aes(color = Depth.Range))
  
  
  
  
  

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

# convert to sf then to UTM zone 10
st_as_sf(glorys_static, coords = c("lon", "lat"), crs = 4326) -> glorys_static_sf
sf::st_transform(glorys_static_sf, crs = UTM_zone_10_crs) -> glorys_static_sf_proj

# convert to km
glorys_static_sf_proj_km <- glorys_static_sf_proj
glorys_static_sf_proj_km$geometry <- glorys_static_sf_proj$geometry/1000

glorys_static_sf_proj_km <- st_set_crs(glorys_static_sf_proj_km, UTM_zone_10_crs)

# visualize current grid - looks pretty cool, but doesn't match survey
ggplot(glorys_static_sf_proj_km, aes(color = depth)) +
  geom_sf() +
  scale_color_viridis_c()

# filter to only survey
# instead of going by depth, use the availablecells from the nwfscsurvey package (trawl_cells_sf_proj_km)
# glorys_static_survey_depths <- subset(glorys_static_sf_proj_km, depth <= 1280)

# get the cell size from glorys
glorys_cell_dim_path <- here::here("data", "GLORYS", "glorys-data-2026", "glorys-cell-dimensions-meters.nc")
glorys_cell_dim_nc <- nc_open(glorys_cell_dim_path)
x_dim <- ncvar_get(glorys_cell_dim_nc, "e1t")
y_dim <- ncvar_get(glorys_cell_dim_nc, "e2t")
# these are in m so need to convert to km

# Use half the diagonal of a cell as the search distance to capture partial overlap
search_dist <- sqrt((min(x_dim)/1000 / 2)^2 + (min(y_dim)/1000 / 2)^2)

# Find glorys points within that distance of any trawl point
keep_idx <- st_is_within_distance(
  glorys_static_sf_proj_km,
  trawl_cells_sf_proj_km,
  dist = search_dist,
  sparse = TRUE
)

# Subset: keep glorys points that matched at least one trawl point
glorys_static_survey <- glorys_static_sf_proj_km[lengths(keep_idx) > 0, ]
# also drop any cells that aren't glorys cells (super nearshore/on land)
glorys_static_survey <- subset(glorys_static_survey, !(is.na(depth)))

# inspect
ggplot(glorys_static_survey, aes(color = depth)) +
  geom_sf() +
  scale_color_viridis_c()

### turn this into a prediction grid

# extract only coordinates from static
glorys_static_coords <- as.data.frame(st_coordinates(glorys_static_survey))
colnames(glorys_static_coords) <- c("X", "Y")
st_drop_geometry(glorys_static_survey) -> glorys_static_no_coords
cbind(glorys_static_no_coords, glorys_static_coords) %>% 
  dplyr::select(-coords) -> glorys_static_survey_df


### replicate these grids across all years
grid_yrs <- replicate_df(glorys_static_survey_df, "year", unique(spawners$year))



