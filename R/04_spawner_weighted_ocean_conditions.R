# 04_spawner_weighted_ocean_conditions

# In this script we combine the fitted spawners SDM with the oceanographic modeling covariates
# to estimate the conditions directly experienced by the spawners

library(here)
library(tidyverse)
library(ggpubr)
library(sf)
library(viridis)
library(ncdf4)
library(reshape2)
library(ggrepel)
library(sdmTMB)
library(fmesher)

source(here::here("R", "functions", "load_reformat_spatial_data.R"))
source(here::here("R", "functions", "create_prediction_grid.R"))

#### Load SDM and predict ####

# load the two sdmTMB models
spawners_sdmTMB <- readRDS(file = here::here("outputs", "spawners_sdmTMB.rds"))
spawners_predictions_TMB <- readRDS(here::here("outputs", "spawners_predictions_TMB.rds"))
spawners_pred <- spawners_predictions_TMB$data

# load processed trawl data
spawners <- read.csv(here::here("data_processed", "spawners_density.csv"))

# load the recruitment estimates from the 2025 assessment for comparison
sablefish_2025 <- SS_output(here::here("2025_sablefish_assessment"), verbose = FALSE, printstats = FALSE, hidewarn = TRUE)
sablefish_2025$timeseries %>% 
  dplyr::select(Yr, SpawnBio, Recruit_0) -> sablefish_2025_SSB_recruitment
sablefish_2025$recruit -> sablefish_2025_recruit_detail

# only keep the years overlapping with the WCGBTS
sablefish_2025_SSB_recruitment <- subset(sablefish_2025_SSB_recruitment, Yr >= 2003 & Yr <= 2024)
sablefish_2025_recruit_detail <- subset(sablefish_2025_recruit_detail, Yr >= 2003 & Yr <= 2024)

#### Compute weighted average for MLD ####

mld_jan_apr_annual_means <- read.csv(here::here("data_processed", "glorys_covariates", "mld_jan_apr_annual_means.csv"))

mld_jan_apr_annual_means %>% 
  left_join(glorys_static, by = c("lat", "lon")) %>% 
  filter(depth <= 1280) -> mld_survey_grid

# convert to UTM zone 10
# convert to sf then to UTM zone 10
st_as_sf(mld_survey_grid, coords = c("lon", "lat"), crs = 4326) %>% 
  sf::st_transform(., crs = UTM_zone_10_crs) -> mld_survey_grid_sf_proj

# convert to km
mld_survey_grid_sf_proj_km <- mld_survey_grid_sf_proj
mld_survey_grid_sf_proj_km$geometry <- mld_survey_grid_sf_proj$geometry/1000

mld_survey_grid_sf_proj_km <- st_set_crs(mld_survey_grid_sf_proj_km, UTM_zone_10_crs)

mld_survey_grid_coords <- as.data.frame(st_coordinates(mld_survey_grid_sf_proj_km))
colnames(mld_survey_grid_coords) <- c("X", "Y")
st_drop_geometry(mld_survey_grid_sf_proj_km) -> mld_survey_grid_no_coords
cbind(mld_survey_grid_no_coords, mld_survey_grid_coords) %>% 
  dplyr::select(-coords) -> mld_survey_grid_df


### combine predictions and covariate, use est density of spawners as weight
mld_survey_grid_df %>%
  filter(year %in% unique(spawners_pred$year)) %>% 
  left_join(dplyr::select(spawners_pred, X, Y, year, est), by = c("X", "Y", "year")) -> mld_spawners_weighted

### calculate density-weighted covariate value
mld_spawners_weighted %>% 
  mutate(density = exp(est)) -> mld_spawners_weighted

# get denominator for each year
mld_spawners_weighted %>% 
  group_by(year) %>% 
  summarise(total_density = sum(density)) -> total_density_by_year

# alculate density-weighted covariate value
mld_spawners_weighted %>% 
  left_join(total_density_by_year, by = "year") %>% 
  mutate(mld_weights = mean_mld * density / total_density) %>% 
  group_by(year) %>% 
  summarise(weighted_mld = sum(mld_weights)) -> mld_weighted_by_year

mld_weighted_plot <- ggplot(mld_weighted_by_year, aes(x = year, y = weighted_mld)) +
  geom_line() +
  theme_bw()

ggarrange(mld_monthly_annual_means_plot, mld_weighted_plot, nrow = 2)

# they're positively correlated, but 0.58 - so not so much that you'd have to drop one for multicollinearity
cor(mld_weighted_by_year$weighted_mld, subset(mld_annual_means, year %in% unique(mld_weighted_by_year$year))$mean_mld)
plot(x = subset(mld_annual_means, year %in% unique(mld_weighted_by_year$year))$mean_mld,
     y = mld_weighted_by_year$weighted_mld)



#### Cross-shelf transport ####
