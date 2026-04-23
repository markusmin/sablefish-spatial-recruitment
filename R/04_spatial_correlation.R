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
library(corrplot)

source(here::here("R", "functions", "load_reformat_spatial_data.R"))
source(here::here("R", "functions", "create_prediction_grid.R"))

# load the two sdmTMB models
recruits_sdmTMB <- readRDS(file = here::here("outputs", "recruits_sdmTMB.rds"))
spawners_sdmTMB <- readRDS(file = here::here("outputs", "spawners_sdmTMB.rds"))

recruits_predictions_TMB <- readRDS(here::here("outputs", "recruits_predictions_TMB.rds"))
spawners_predictions_TMB <- readRDS(here::here("outputs", "spawners_predictions_TMB.rds"))

# load processed trawl data
spawners <- read.csv(here::here("data_processed", "spawners_density.csv"))
recruits <- read.csv(here::here("data_processed", "recruits_density.csv"))

# load the recruitment estimates from the 2025 assessment for comparison
sablefish_2025 <- SS_output(here::here("2025_sablefish_assessment"), verbose = FALSE, printstats = FALSE, hidewarn = TRUE)
sablefish_2025$timeseries %>% 
  dplyr::select(Yr, SpawnBio, Recruit_0) -> sablefish_2025_SSB_recruitment
sablefish_2025$recruit -> sablefish_2025_recruit_detail

# only keep the years overlapping with the WCGBTS
sablefish_2025_SSB_recruitment <- subset(sablefish_2025_SSB_recruitment, Yr >= 2003 & Yr <= 2024)
sablefish_2025_recruit_detail <- subset(sablefish_2025_recruit_detail, Yr >= 2003 & Yr <= 2024)


#### Make projection grids in space ####

### create separate grids by latitudinal bin
# first, convert to an sf so we can deal with the projections
st_as_sf(glorys_static_survey_df, coords = c("X", "Y"), crs = UTM_zone_10_crs) %>% 
  mutate(geometry = geometry * 1000) %>% 
  st_set_crs(UTM_zone_10_crs) %>% 
  sf::st_transform(., crs = 4326) -> projection_coords_lat_lon

# break this into latitudinal bins from 31 to 48
projection_coords_lat_lon %>% 
  # first, assign to bins
  mutate(lat_band = paste0(floor(st_coordinates(.)[, "Y"]), "-", ceiling(st_coordinates(.)[, "Y"]))) %>% 
  filter(lat_band != "48-48") -> projection_coords_lat_lon

# turn it back into UTM zone 10 by km
projection_coords_lat_lon %>% 
  sf::st_transform(., crs = UTM_zone_10_crs) %>% 
  mutate(geometry = geometry/1000) %>% 
  st_set_crs(UTM_zone_10_crs) -> projection_coords_km

# now split into named list of separate sf objects for each bin
projection_coords_lat_strips <- split(projection_coords_km, projection_coords_lat_lon$lat_band)

### replicate these grids across all years
grid_yrs <- replicate_df(projection_coords_km, "year", unique(spawners$year))
grid_yrs_31_32 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["31-32"]])), "year", unique(spawners$year))
grid_yrs_32_33 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["32-33"]])), "year", unique(spawners$year))
grid_yrs_33_34 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["33-34"]])), "year", unique(spawners$year))
grid_yrs_34_35 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["34-35"]])), "year", unique(spawners$year))
grid_yrs_35_36 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["35-36"]])), "year", unique(spawners$year))
grid_yrs_36_37 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["36-37"]])), "year", unique(spawners$year))
grid_yrs_37_38 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["37-38"]])), "year", unique(spawners$year))
grid_yrs_38_39 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["38-39"]])), "year", unique(spawners$year))
grid_yrs_39_40 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["39-40"]])), "year", unique(spawners$year))
grid_yrs_40_41 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["40-41"]])), "year", unique(spawners$year))
grid_yrs_41_42 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["41-42"]])), "year", unique(spawners$year))
grid_yrs_42_43 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["42-43"]])), "year", unique(spawners$year))
grid_yrs_43_44 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["43-44"]])), "year", unique(spawners$year))
grid_yrs_44_45 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["44-45"]])), "year", unique(spawners$year))
grid_yrs_45_46 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["45-46"]])), "year", unique(spawners$year))
grid_yrs_46_47 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["46-47"]])), "year", unique(spawners$year))
grid_yrs_47_48 <- replicate_df(as.data.frame(st_coordinates(projection_coords_lat_strips[["47-48"]])), "year", unique(spawners$year))


#### Designate recruitment hotspots across years ####
rec_pred <- recruits_predictions_TMB$data
# distribution of our estimated densities
hist(rec_pred$est)
### let's take the mean estimate by cell, across all years
rec_pred %>% 
  group_by(X, Y) %>% 
  summarise(mean_est = mean(est)) -> rec_pred_cell_means

# find cells that are in the top 10%
quantile(rec_pred_cell_means$mean_est, 0.9) -> perc_90th
quantile(rec_pred_cell_means$mean_est, 0.95) -> perc_95th
quantile(rec_pred_cell_means$mean_est, 0.99) -> perc_99th

rec_pred_cell_means %>% 
  mutate(hotspot = ifelse(mean_est > perc_99th, "99th perc.", 
                          ifelse(mean_est > perc_95th, "95th perc.", 
                                 ifelse(mean_est > perc_90th, "90th perc.", 
                                        " ")))) -> rec_pred_cell_means

hotspot_colors = c("99th perc." = "#d7191c",
                   "95th perc." = "#fdae61",
                   "90th perc." = "#ffffbf",
                   " " = "#abd9e9")

# hotspots_map <- ggplot(rec_pred_cell_means, aes(x = X, y = Y, fill = hotspot)) +
#   geom_tile(width = 10, height = 10, aes(fill = hotspot)) +
hotspots_map <- survey_area_basemap_km +
  geom_tile(data = rec_pred_cell_means, width = 10, height = 10, aes(x = X, y = Y, fill = hotspot)) +
  scale_fill_manual(values = hotspot_colors) +
  ggtitle("Hotspots - mean values across all years")

### let's take the mean estimate by cell, divide by pre-blob (2003-2013) and post-blob (2014-2024)
rec_pred %>% 
  filter(year <= 2013) %>% 
  group_by(X, Y) %>% 
  summarise(mean_est = mean(est)) -> rec_pred_cell_means_pre_blob

# find cells that are in the top 10%
quantile(rec_pred_cell_means_pre_blob$mean_est, 0.9) -> perc_90th
quantile(rec_pred_cell_means_pre_blob$mean_est, 0.95) -> perc_95th
quantile(rec_pred_cell_means_pre_blob$mean_est, 0.99) -> perc_99th

rec_pred_cell_means_pre_blob %>% 
  mutate(hotspot = ifelse(mean_est > perc_99th, "99th perc.", 
                          ifelse(mean_est > perc_95th, "95th perc.", 
                                 ifelse(mean_est > perc_90th, "90th perc.", 
                                        " ")))) -> rec_pred_cell_means_pre_blob

hotspot_colors = c("99th perc." = "#d7191c",
                   "95th perc." = "#fdae61",
                   "90th perc." = "#ffffbf",
                   " " = "#abd9e9")

# pre_blob_hotspots_map <- ggplot(rec_pred_cell_means_pre_blob, aes(x = X, y = Y, fill = hotspot)) +
#   geom_tile(width = 10, height = 10, aes(fill = hotspot)) +
pre_blob_hotspots_map <- survey_area_basemap_km +
  geom_tile(data = rec_pred_cell_means_pre_blob, width = 10, height = 10, aes(x = X, y = Y, fill = hotspot)) +
  scale_fill_manual(values = hotspot_colors) +
  ggtitle("Hotspots - mean values (2003-2013)")

rec_pred %>% 
  filter(year > 2013) %>% 
  group_by(X, Y) %>% 
  summarise(mean_est = mean(est)) -> rec_pred_cell_means_post_blob

# find cells that are in the top 10%
quantile(rec_pred_cell_means_post_blob$mean_est, 0.9) -> perc_90th
quantile(rec_pred_cell_means_post_blob$mean_est, 0.95) -> perc_95th
quantile(rec_pred_cell_means_post_blob$mean_est, 0.99) -> perc_99th

rec_pred_cell_means_post_blob %>% 
  mutate(hotspot = ifelse(mean_est > perc_99th, "99th perc.", 
                          ifelse(mean_est > perc_95th, "95th perc.", 
                                 ifelse(mean_est > perc_90th, "90th perc.", 
                                        " ")))) -> rec_pred_cell_means_post_blob

hotspot_colors = c("99th perc." = "#d7191c",
                   "95th perc." = "#fdae61",
                   "90th perc." = "#ffffbf",
                   " " = "#abd9e9")

# post_blob_hotspots_map <- ggplot(rec_pred_cell_means_post_blob, aes(x = X, y = Y, fill = hotspot)) +
#   geom_tile(width = 10, height = 10, aes(fill = hotspot)) +
post_blob_hotspots_map <- survey_area_basemap_km +
  geom_tile(data = rec_pred_cell_means_post_blob, width = 10, height = 10, aes(x = X, y = Y, fill = hotspot)) +
  scale_fill_manual(values = hotspot_colors) +
  ggtitle("Hotspots - mean values (2014-2024)")


hotspots_comp_map <- ggarrange(pre_blob_hotspots_map, post_blob_hotspots_map, hotspots_map,
                               common.legend = TRUE, legend = "bottom", nrow = 1)
ggsave(here::here("figures", "spatial_patterns", "hotspots_comparison_map.png"), hotspots_comp_map, width = 12, height = 8)

#### Designate potential recruitment hotspots ####
# Here, we're looking at cells that ever had high recruitment. Instead of mean values
# across years, take the value from each year

### let's look at the maximum value taken by each cell
rec_pred %>% 
  group_by(X, Y) %>% 
  summarise(max_est = max(est)) -> rec_pred_cell_maxima

# find cells that are in the top 10%
quantile(rec_pred_cell_maxima$max_est, 0.9) -> perc_90th
quantile(rec_pred_cell_maxima$max_est, 0.95) -> perc_95th
quantile(rec_pred_cell_maxima$max_est, 0.99) -> perc_99th

rec_pred_cell_maxima %>% 
  mutate(hotspot = ifelse(max_est > perc_99th, "99th perc.", 
                          ifelse(max_est > perc_95th, "95th perc.", 
                                 ifelse(max_est > perc_90th, "90th perc.", 
                                        " ")))) -> rec_pred_cell_maxima

hotspot_colors = c("99th perc." = "#d7191c",
                   "95th perc." = "#fdae61",
                   "90th perc." = "#ffffbf",
                   " " = "#abd9e9")

# max_hotspots_map <- ggplot(rec_pred_cell_maxima, aes(x = X, y = Y, fill = hotspot)) +
#   geom_tile(width = 10, height = 10, aes(fill = hotspot)) +
max_hotspots_map <- survey_area_basemap_km +
  geom_tile(data = rec_pred_cell_maxima, width = 10, height = 10, aes(x = X, y = Y, fill = hotspot)) +
  scale_fill_manual(values = hotspot_colors) +
  ggtitle("Hotspots - max values across all years")

ggsave(here::here("figures", "spatial_patterns", "max_hotspots_map.png"), max_hotspots_map, width = 5, height = 8)

### what if we look at the values by year

# quantiles of individual values
quantile(rec_pred$est, 0.9) -> perc_90th
quantile(rec_pred$est, 0.95) -> perc_95th
quantile(rec_pred$est, 0.99) -> perc_99th

rec_pred %>% 
  mutate(hotspot = ifelse(est > perc_99th, "99th perc.", 
                          ifelse(est > perc_95th, "95th perc.", 
                                 ifelse(est > perc_90th, "90th perc.", 
                                        " ")))) -> rec_pred

hotspot_colors = c("99th perc." = "#d7191c",
                   "95th perc." = "#fdae61",
                   "90th perc." = "#ffffbf",
                   " " = "#abd9e9")

# any_year_hotspots_map <- ggplot(arrange(rec_pred, est), aes(x = X, y = Y, fill = hotspot)) +
#   geom_tile(width = 10, height = 10, aes(fill = hotspot)) +
any_year_hotspots_map <- survey_area_basemap_km +
  geom_tile(data = arrange(rec_pred, est), width = 10, height = 10, aes(x = X, y = Y, fill = hotspot)) +
  scale_fill_manual(values = hotspot_colors) +
  ggtitle("Hotspots - values by year")

ggsave(here::here("figures", "spatial_patterns", "any_year_hotspots_map.png"), any_year_hotspots_map, width = 5, height = 8)

#### Predict densities for different grids ####

# predict to each of our grids
recruits_predictions_31_32 <- predict(recruits_sdmTMB, newdata = grid_yrs_31_32, return_tmb_object = TRUE)
recruits_predictions_32_33 <- predict(recruits_sdmTMB, newdata = grid_yrs_32_33, return_tmb_object = TRUE)
recruits_predictions_33_34 <- predict(recruits_sdmTMB, newdata = grid_yrs_33_34, return_tmb_object = TRUE)
recruits_predictions_34_35 <- predict(recruits_sdmTMB, newdata = grid_yrs_34_35, return_tmb_object = TRUE)
recruits_predictions_35_36 <- predict(recruits_sdmTMB, newdata = grid_yrs_35_36, return_tmb_object = TRUE)
recruits_predictions_36_37 <- predict(recruits_sdmTMB, newdata = grid_yrs_36_37, return_tmb_object = TRUE)
recruits_predictions_37_38 <- predict(recruits_sdmTMB, newdata = grid_yrs_37_38, return_tmb_object = TRUE)
recruits_predictions_38_39 <- predict(recruits_sdmTMB, newdata = grid_yrs_38_39, return_tmb_object = TRUE)
recruits_predictions_39_40 <- predict(recruits_sdmTMB, newdata = grid_yrs_39_40, return_tmb_object = TRUE)
recruits_predictions_40_41 <- predict(recruits_sdmTMB, newdata = grid_yrs_40_41, return_tmb_object = TRUE)
recruits_predictions_41_42 <- predict(recruits_sdmTMB, newdata = grid_yrs_41_42, return_tmb_object = TRUE)
recruits_predictions_42_43 <- predict(recruits_sdmTMB, newdata = grid_yrs_42_43, return_tmb_object = TRUE)
recruits_predictions_43_44 <- predict(recruits_sdmTMB, newdata = grid_yrs_43_44, return_tmb_object = TRUE)
recruits_predictions_44_45 <- predict(recruits_sdmTMB, newdata = grid_yrs_44_45, return_tmb_object = TRUE)
recruits_predictions_45_46 <- predict(recruits_sdmTMB, newdata = grid_yrs_45_46, return_tmb_object = TRUE)
recruits_predictions_46_47 <- predict(recruits_sdmTMB, newdata = grid_yrs_46_47, return_tmb_object = TRUE)
recruits_predictions_47_48 <- predict(recruits_sdmTMB, newdata = grid_yrs_47_48, return_tmb_object = TRUE)

spawners_predictions_31_32 <- predict(spawners_sdmTMB, newdata = grid_yrs_31_32, return_tmb_object = TRUE)
spawners_predictions_32_33 <- predict(spawners_sdmTMB, newdata = grid_yrs_32_33, return_tmb_object = TRUE)
spawners_predictions_33_34 <- predict(spawners_sdmTMB, newdata = grid_yrs_33_34, return_tmb_object = TRUE)
spawners_predictions_34_35 <- predict(spawners_sdmTMB, newdata = grid_yrs_34_35, return_tmb_object = TRUE)
spawners_predictions_35_36 <- predict(spawners_sdmTMB, newdata = grid_yrs_35_36, return_tmb_object = TRUE)
spawners_predictions_36_37 <- predict(spawners_sdmTMB, newdata = grid_yrs_36_37, return_tmb_object = TRUE)
spawners_predictions_37_38 <- predict(spawners_sdmTMB, newdata = grid_yrs_37_38, return_tmb_object = TRUE)
spawners_predictions_38_39 <- predict(spawners_sdmTMB, newdata = grid_yrs_38_39, return_tmb_object = TRUE)
spawners_predictions_39_40 <- predict(spawners_sdmTMB, newdata = grid_yrs_39_40, return_tmb_object = TRUE)
spawners_predictions_40_41 <- predict(spawners_sdmTMB, newdata = grid_yrs_40_41, return_tmb_object = TRUE)
spawners_predictions_41_42 <- predict(spawners_sdmTMB, newdata = grid_yrs_41_42, return_tmb_object = TRUE)
spawners_predictions_42_43 <- predict(spawners_sdmTMB, newdata = grid_yrs_42_43, return_tmb_object = TRUE)
spawners_predictions_43_44 <- predict(spawners_sdmTMB, newdata = grid_yrs_43_44, return_tmb_object = TRUE)
spawners_predictions_44_45 <- predict(spawners_sdmTMB, newdata = grid_yrs_44_45, return_tmb_object = TRUE)
spawners_predictions_45_46 <- predict(spawners_sdmTMB, newdata = grid_yrs_45_46, return_tmb_object = TRUE)
spawners_predictions_46_47 <- predict(spawners_sdmTMB, newdata = grid_yrs_46_47, return_tmb_object = TRUE)
spawners_predictions_47_48 <- predict(spawners_sdmTMB, newdata = grid_yrs_47_48, return_tmb_object = TRUE)

# get the indices
# for now, turn bias correct off just for speed



# for each bin
recruits_31_32_index <- get_index(recruits_predictions_31_32, bias_correct = FALSE)
rm(recruits_predictions_31_32)
recruits_32_33_index <- get_index(recruits_predictions_32_33, bias_correct = FALSE)
rm(recruits_predictions_32_33)
recruits_33_34_index <- get_index(recruits_predictions_33_34, bias_correct = FALSE)
rm(recruits_predictions_33_34)
recruits_34_35_index <- get_index(recruits_predictions_34_35, bias_correct = FALSE)
rm(recruits_predictions_34_35)
recruits_35_36_index <- get_index(recruits_predictions_35_36, bias_correct = FALSE)
rm(recruits_predictions_35_36)
recruits_36_37_index <- get_index(recruits_predictions_36_37, bias_correct = FALSE)
rm(recruits_predictions_36_37)
recruits_37_38_index <- get_index(recruits_predictions_37_38, bias_correct = FALSE)
rm(recruits_predictions_37_38)
recruits_38_39_index <- get_index(recruits_predictions_38_39, bias_correct = FALSE)
rm(recruits_predictions_38_39)
recruits_39_40_index <- get_index(recruits_predictions_39_40, bias_correct = FALSE)
rm(recruits_predictions_39_40)
recruits_40_41_index <- get_index(recruits_predictions_40_41, bias_correct = FALSE)
rm(recruits_predictions_40_41)
recruits_41_42_index <- get_index(recruits_predictions_41_42, bias_correct = FALSE)
rm(recruits_predictions_41_42)
recruits_42_43_index <- get_index(recruits_predictions_42_43, bias_correct = FALSE)
rm(recruits_predictions_42_43)
recruits_43_44_index <- get_index(recruits_predictions_43_44, bias_correct = FALSE)
rm(recruits_predictions_43_44)
recruits_44_45_index <- get_index(recruits_predictions_44_45, bias_correct = FALSE)
rm(recruits_predictions_44_45)
recruits_45_46_index <- get_index(recruits_predictions_45_46, bias_correct = FALSE)
rm(recruits_predictions_45_46)
recruits_46_47_index <- get_index(recruits_predictions_46_47, bias_correct = FALSE)
rm(recruits_predictions_46_47)
recruits_47_48_index <- get_index(recruits_predictions_47_48, bias_correct = FALSE)
rm(recruits_predictions_47_48)

spawners_31_32_index <- get_index(spawners_predictions_31_32, bias_correct = FALSE)
rm(spawners_predictions_31_32)
spawners_32_33_index <- get_index(spawners_predictions_32_33, bias_correct = FALSE)
rm(spawners_predictions_32_33)
spawners_33_34_index <- get_index(spawners_predictions_33_34, bias_correct = FALSE)
rm(spawners_predictions_33_34)
spawners_34_35_index <- get_index(spawners_predictions_34_35, bias_correct = FALSE)
rm(spawners_predictions_34_35)
spawners_35_36_index <- get_index(spawners_predictions_35_36, bias_correct = FALSE)
rm(spawners_predictions_35_36)
spawners_36_37_index <- get_index(spawners_predictions_36_37, bias_correct = FALSE)
rm(spawners_predictions_36_37)
spawners_37_38_index <- get_index(spawners_predictions_37_38, bias_correct = FALSE)
rm(spawners_predictions_37_38)
spawners_38_39_index <- get_index(spawners_predictions_38_39, bias_correct = FALSE)
rm(spawners_predictions_38_39)
spawners_39_40_index <- get_index(spawners_predictions_39_40, bias_correct = FALSE)
rm(spawners_predictions_39_40)
spawners_40_41_index <- get_index(spawners_predictions_40_41, bias_correct = FALSE)
rm(spawners_predictions_40_41)
spawners_41_42_index <- get_index(spawners_predictions_41_42, bias_correct = FALSE)
rm(spawners_predictions_41_42)
spawners_42_43_index <- get_index(spawners_predictions_42_43, bias_correct = FALSE)
rm(spawners_predictions_42_43)
spawners_43_44_index <- get_index(spawners_predictions_43_44, bias_correct = FALSE)
rm(spawners_predictions_43_44)
spawners_44_45_index <- get_index(spawners_predictions_44_45, bias_correct = FALSE)
rm(spawners_predictions_44_45)
spawners_45_46_index <- get_index(spawners_predictions_45_46, bias_correct = FALSE)
rm(spawners_predictions_45_46)
spawners_46_47_index <- get_index(spawners_predictions_46_47, bias_correct = FALSE)
rm(spawners_predictions_46_47)
spawners_47_48_index <- get_index(spawners_predictions_47_48, bias_correct = FALSE)
rm(spawners_predictions_47_48)



# coastwide
recruits_coastwide_index <- get_index(recruits_predictions_TMB, bias_correct = FALSE)
spawners_coastwide_index <- get_index(spawners_predictions_TMB, bias_correct = FALSE)

# plot these indices
ggplot(recruits_coastwide_index, aes(year, est)) + geom_line() +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.4) +
  xlab('Year') +
  ylab("Recruits estimate") +
  scale_x_continuous(limits = c(2000, 2025))

ggplot(spawners_coastwide_index, aes(year, est)) + geom_line() +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.4) +
  xlab('Year') +
  ylab("Spawners estimate") +
  scale_x_continuous(limits = c(2000, 2025))


# join with assessment
recruits_coastwide_index %>%
  left_join(sablefish_2025_SSB_recruitment, join_by(year == Yr)) -> recruits_coastwide_index

ggplot(recruits_coastwide_index, aes(x = est, y = Recruit_0, label = year)) +
  geom_point() +
  geom_text_repel() +
  xlab("Age-0 coastwide index of abundance") +
  ylab("Age-0 recruits (1,000s) from stock assessment")
cor(recruits_coastwide_index$est, recruits_coastwide_index$Recruit_0)
# [1] 0.7329884
# they're highly correlated, but 2010 is a major outlier.
cor(subset(recruits_coastwide_index, year != 2010)$est, 
    subset(recruits_coastwide_index, year != 2010)$Recruit_0)
# [1] 0.9177989
# correlation is incredibly strong if you drop 2010. Interesting!

# Join our indices together
dplyr::select(recruits_31_32_index, year, est) %>% 
  dplyr::rename(est_rec_31_32 = est) -> recruits_31_32_forjoin
dplyr::select(recruits_32_33_index, year, est) %>% 
  dplyr::rename(est_rec_32_33 = est) -> recruits_32_33_forjoin
dplyr::select(recruits_33_34_index, year, est) %>% 
  dplyr::rename(est_rec_33_34 = est) -> recruits_33_34_forjoin
dplyr::select(recruits_34_35_index, year, est) %>% 
  dplyr::rename(est_rec_34_35 = est) -> recruits_34_35_forjoin
dplyr::select(recruits_35_36_index, year, est) %>% 
  dplyr::rename(est_rec_35_36 = est) -> recruits_35_36_forjoin
dplyr::select(recruits_36_37_index, year, est) %>% 
  dplyr::rename(est_rec_36_37 = est) -> recruits_36_37_forjoin
dplyr::select(recruits_37_38_index, year, est) %>% 
  dplyr::rename(est_rec_37_38 = est) -> recruits_37_38_forjoin
dplyr::select(recruits_38_39_index, year, est) %>% 
  dplyr::rename(est_rec_38_39 = est) -> recruits_38_39_forjoin
dplyr::select(recruits_39_40_index, year, est) %>% 
  dplyr::rename(est_rec_39_40 = est) -> recruits_39_40_forjoin
dplyr::select(recruits_40_41_index, year, est) %>% 
  dplyr::rename(est_rec_40_41 = est) -> recruits_40_41_forjoin
dplyr::select(recruits_41_42_index, year, est) %>% 
  dplyr::rename(est_rec_41_42 = est) -> recruits_41_42_forjoin
dplyr::select(recruits_42_43_index, year, est) %>% 
  dplyr::rename(est_rec_42_43 = est) -> recruits_42_43_forjoin
dplyr::select(recruits_43_44_index, year, est) %>% 
  dplyr::rename(est_rec_43_44 = est) -> recruits_43_44_forjoin
dplyr::select(recruits_44_45_index, year, est) %>% 
  dplyr::rename(est_rec_44_45 = est) -> recruits_44_45_forjoin
dplyr::select(recruits_45_46_index, year, est) %>% 
  dplyr::rename(est_rec_45_46 = est) -> recruits_45_46_forjoin
dplyr::select(recruits_46_47_index, year, est) %>% 
  dplyr::rename(est_rec_46_47 = est) -> recruits_46_47_forjoin
dplyr::select(recruits_47_48_index, year, est) %>% 
  dplyr::rename(est_rec_47_48 = est) -> recruits_47_48_forjoin

# recruits_31_32_forjoin %>% 
#   left_join(recruits_32_33_forjoin, by = "year") %>% 
  # left_join(recruits_33_34_forjoin, by = "year") %>% 
recruits_33_34_forjoin %>% 
  left_join(recruits_34_35_forjoin, by = "year") %>% 
  left_join(recruits_35_36_forjoin, by = "year") %>% 
  left_join(recruits_36_37_forjoin, by = "year") %>% 
  left_join(recruits_37_38_forjoin, by = "year") %>% 
  left_join(recruits_38_39_forjoin, by = "year") %>% 
  left_join(recruits_39_40_forjoin, by = "year") %>% 
  left_join(recruits_40_41_forjoin, by = "year") %>% 
  left_join(recruits_41_42_forjoin, by = "year") %>% 
  left_join(recruits_42_43_forjoin, by = "year") %>% 
  left_join(recruits_43_44_forjoin, by = "year") %>% 
  left_join(recruits_44_45_forjoin, by = "year") %>% 
  left_join(recruits_45_46_forjoin, by = "year") %>% 
  left_join(recruits_46_47_forjoin, by = "year") %>% 
  left_join(recruits_47_48_forjoin, by = "year") %>% 
  column_to_rownames("year") -> recruit_indices_by_lat

dplyr::select(spawners_31_32_index, year, est) %>% 
  dplyr::rename(est_spa_31_32 = est) -> spawners_31_32_forjoin
dplyr::select(spawners_32_33_index, year, est) %>% 
  dplyr::rename(est_spa_32_33 = est) -> spawners_32_33_forjoin
dplyr::select(spawners_33_34_index, year, est) %>% 
  dplyr::rename(est_spa_33_34 = est) -> spawners_33_34_forjoin
dplyr::select(spawners_34_35_index, year, est) %>% 
  dplyr::rename(est_spa_34_35 = est) -> spawners_34_35_forjoin
dplyr::select(spawners_35_36_index, year, est) %>% 
  dplyr::rename(est_spa_35_36 = est) -> spawners_35_36_forjoin
dplyr::select(spawners_36_37_index, year, est) %>% 
  dplyr::rename(est_spa_36_37 = est) -> spawners_36_37_forjoin
dplyr::select(spawners_37_38_index, year, est) %>% 
  dplyr::rename(est_spa_37_38 = est) -> spawners_37_38_forjoin
dplyr::select(spawners_38_39_index, year, est) %>% 
  dplyr::rename(est_spa_38_39 = est) -> spawners_38_39_forjoin
dplyr::select(spawners_39_40_index, year, est) %>% 
  dplyr::rename(est_spa_39_40 = est) -> spawners_39_40_forjoin
dplyr::select(spawners_40_41_index, year, est) %>% 
  dplyr::rename(est_spa_40_41 = est) -> spawners_40_41_forjoin
dplyr::select(spawners_41_42_index, year, est) %>% 
  dplyr::rename(est_spa_41_42 = est) -> spawners_41_42_forjoin
dplyr::select(spawners_42_43_index, year, est) %>% 
  dplyr::rename(est_spa_42_43 = est) -> spawners_42_43_forjoin
dplyr::select(spawners_43_44_index, year, est) %>% 
  dplyr::rename(est_spa_43_44 = est) -> spawners_43_44_forjoin
dplyr::select(spawners_44_45_index, year, est) %>% 
  dplyr::rename(est_spa_44_45 = est) -> spawners_44_45_forjoin
dplyr::select(spawners_45_46_index, year, est) %>% 
  dplyr::rename(est_spa_45_46 = est) -> spawners_45_46_forjoin
dplyr::select(spawners_46_47_index, year, est) %>% 
  dplyr::rename(est_spa_46_47 = est) -> spawners_46_47_forjoin
dplyr::select(spawners_47_48_index, year, est) %>% 
  dplyr::rename(est_spa_47_48 = est) -> spawners_47_48_forjoin

# spawners_31_32_forjoin %>% 
#   left_join(spawners_32_33_forjoin, by = "year") %>% 
#   left_join(spawners_33_34_forjoin, by = "year") %>% 
spawners_33_34_forjoin %>% 
  left_join(spawners_34_35_forjoin, by = "year") %>% 
  left_join(spawners_35_36_forjoin, by = "year") %>% 
  left_join(spawners_36_37_forjoin, by = "year") %>% 
  left_join(spawners_37_38_forjoin, by = "year") %>% 
  left_join(spawners_38_39_forjoin, by = "year") %>% 
  left_join(spawners_39_40_forjoin, by = "year") %>% 
  left_join(spawners_40_41_forjoin, by = "year") %>% 
  left_join(spawners_41_42_forjoin, by = "year") %>% 
  left_join(spawners_42_43_forjoin, by = "year") %>% 
  left_join(spawners_43_44_forjoin, by = "year") %>% 
  left_join(spawners_44_45_forjoin, by = "year") %>% 
  left_join(spawners_45_46_forjoin, by = "year") %>% 
  left_join(spawners_46_47_forjoin, by = "year") %>% 
  left_join(spawners_47_48_forjoin, by = "year") %>% 
  column_to_rownames("year") -> spawner_indices_by_lat

# export our indices
write.csv(spawner_indices_by_lat, here::here("outputs", "spawner_indices_by_lat.csv"))
write.csv(recruit_indices_by_lat, here::here("outputs", "recruit_indices_by_lat.csv"))
spawner_indices_by_lat <- read.csv(here::here("outputs", "spawner_indices_by_lat.csv"), row.names = 1)
recruit_indices_by_lat <- read.csv(here::here("outputs", "recruit_indices_by_lat.csv"), row.names = 1)

#### Calculate correlations ####
# correlations between recruit indices and spawner indices
# lag spawners by one year
spawner_recruit_cor_matrix <- cor(spawner_indices_by_lat[1:(nrow(spawner_indices_by_lat)-1),], 
                                  recruit_indices_by_lat[2:nrow(recruit_indices_by_lat),], 
                                  use = "pairwise.complete.obs", method = "pearson")

corrplot(spawner_recruit_cor_matrix)
range(spawner_recruit_cor_matrix)
# the correlations are very weak and most correlations within the same latitude are negative

# correlation matrix for recruit indices
colnames(recruit_indices_by_lat) <- gsub("est_rec_", "", colnames(recruit_indices_by_lat))
recruit_cor_matrix <- cor(recruit_indices_by_lat, use = "pairwise.complete.obs", method = "pearson")

corrplot(recruit_cor_matrix)

# correlation matrix for spawner indices
colnames(spawner_indices_by_lat) <- gsub("est_spa_", "", colnames(spawner_indices_by_lat))
spawner_cor_matrix <- cor(spawner_indices_by_lat, use = "pairwise.complete.obs", method = "pearson")

corrplot(spawner_cor_matrix)

# what about with the coastwide index for the spawners?
coastwide_spawners_index_lagged <- as.matrix(spawners_coastwide_index$est[1:(nrow(spawners_coastwide_index)-1)])
colnames(coastwide_spawners_index_lagged) <- "spawners\ncoastwide"
coastwide_spawner_recruit_cor_matrix <- cor(coastwide_spawners_index_lagged,
                                            recruit_indices_by_lat[2:nrow(recruit_indices_by_lat),], 
                                            use = "pairwise.complete.obs", method = "pearson")
corrplot(coastwide_spawner_recruit_cor_matrix)




