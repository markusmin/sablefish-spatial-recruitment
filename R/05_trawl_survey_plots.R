# 05_trawl_survey_plots

# this script generates plots of the data from the trawl survey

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

source(here::here("R", "functions", "load_reformat_spatial_data.R"))

# load processed trawl data
spawners <- read.csv(here::here("data_processed", "spawners_density.csv"))
recruits <- read.csv(here::here("data_processed", "recruits_density.csv"))

spawners$Date <- ymd(spawners$Date)
spawners$doy <- yday(spawners$Date)
recruits$Date <- ymd(recruits$Date)
recruits$doy <- yday(recruits$Date)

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

#### Plot spawners ####
spawners %>% 
  mutate(any_catch = ifelse(n_per_km2 == 0, "no", "yes")) -> spawners
spawners_by_year_plot <- survey_area_basemap_km +
  geom_point(data = spawners,  aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
# spawners_by_year_plot <- ggplot(spawners, aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
#   geom_point() +
  scale_shape_manual(values = c(21, 19)) +
  # scale_fill_manual(values = c("white", "black")) +
  # scale_color_viridis_c() +
  scale_color_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "yellow", limits = c(0, quantile(spawners$n_per_km2, 0.995)),
                        name = "Density\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "trawl_survey", "spawners_by_year_plot.png"), spawners_by_year_plot, height = 12, width = 12)

# there's probably a pass field in the original data, but since we can't access that right now we can use a date cutoff. 212 is August 1, seems safe
# Pass 1 only

spawners_by_year_plot_pass1 <- survey_area_basemap_km +
  geom_point(data = subset(spawners, doy < 212),  aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  # spawners_by_year_plot <- ggplot(spawners, aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  #   geom_point() +
  scale_shape_manual(values = c(21, 19)) +
  # scale_fill_manual(values = c("white", "black")) +
  # scale_color_viridis_c() +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "yellow", limits = c(0, quantile(spawners$n_per_km2, 0.995)),
                         name = "Density\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "trawl_survey", "spawners_by_year_plot_pass1.png"), spawners_by_year_plot_pass1, height = 12, width = 12)

spawners_by_year_plot_pass2 <- survey_area_basemap_km +
  geom_point(data = subset(spawners, doy >= 212),  aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  # spawners_by_year_plot <- ggplot(spawners, aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  #   geom_point() +
  scale_shape_manual(values = c(21, 19)) +
  # scale_fill_manual(values = c("white", "black")) +
  # scale_color_viridis_c() +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "yellow", limits = c(0, quantile(spawners$n_per_km2, 0.995)),
                         name = "Density\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "trawl_survey", "spawners_by_year_plot_pass2.png"), spawners_by_year_plot_pass2, height = 12, width = 12)

#### Plot recruits ####
recruits %>% 
  mutate(any_catch = ifelse(n_per_km2 == 0, "no", "yes")) -> recruits
recruits_by_year_plot <- survey_area_basemap_km +
  geom_point(data = recruits,  aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  # recruits_by_year_plot <- ggplot(recruits, aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  #   geom_point() +
  scale_shape_manual(values = c(21, 19)) +
  # scale_fill_manual(values = c("white", "black")) +
  # scale_color_viridis_c() +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "yellow", limits = c(0, quantile(recruits$n_per_km2, 0.995)),
                         name = "Density\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "trawl_survey", "recruits_by_year_plot.png"), recruits_by_year_plot, height = 12, width = 12)

# Save the distribution of trawls by date
tows_by_day_of_year_plot <- ggplot(recruits, aes(x = doy)) +
  geom_histogram() +
  xlab("Day of Year") +
  ylab("Number of Tows")

ggsave(here::here("figures", "trawl_survey", "tows_by_day_of_year_plot.png"), tows_by_day_of_year_plot, height = 6, width = 8)

# there's probably a pass field in the original data, but since we can't access that right now we can use a date cutoff. 212 is August 1, seems safe
# Pass 1 only

recruits_by_year_plot_pass1 <- survey_area_basemap_km +
  geom_point(data = subset(recruits, doy < 212),  aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  # recruits_by_year_plot <- ggplot(recruits, aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  #   geom_point() +
  scale_shape_manual(values = c(21, 19)) +
  # scale_fill_manual(values = c("white", "black")) +
  # scale_color_viridis_c() +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "yellow", limits = c(0, quantile(recruits$n_per_km2, 0.995)),
                         name = "Density\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "trawl_survey", "recruits_by_year_plot_pass1.png"), recruits_by_year_plot_pass1, height = 12, width = 12)

recruits_by_year_plot_pass2 <- survey_area_basemap_km +
  geom_point(data = subset(recruits, doy >= 212),  aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  # recruits_by_year_plot <- ggplot(recruits, aes(x = X, y = Y, shape = any_catch, color = n_per_km2, size = n_per_km2)) +
  #   geom_point() +
  scale_shape_manual(values = c(21, 19)) +
  # scale_fill_manual(values = c("white", "black")) +
  # scale_color_viridis_c() +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "yellow", limits = c(0, quantile(recruits$n_per_km2, 0.995)),
                         name = "Density\n(N per km^2)") +
  facet_wrap(~year, nrow = 3) +
  theme(axis.text = element_blank(),
        legend.position = c(0.96, 0.20),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.spacing.y = unit(0.01, 'cm'))

ggsave(here::here("figures", "trawl_survey", "recruits_by_year_plot_pass2.png"), recruits_by_year_plot_pass2, height = 12, width = 12)



# Pass 2 only