# 01_trawl_data_formatting

# this script pulls the WCGBTS data using the nwfscSurvey package and reformats it for later analysis.

library(here)
library(tidyverse)
library(nwfscSurvey)
library(ggrepel)
library(ggpubr)
library(sf)
library(viridis)



#### load the spatial data and create a basemap ####
usa_spdf <- st_read(here::here("data", "map_files", "USA_adm0.shp"))
# load BC
CAN_spdf <- st_read(here::here("data", "map_files", "canada", "lpr_000b16a_e.shp"))
BC_spdf <- filter(CAN_spdf, PRENAME == "British Columbia")
BC_proj <- st_transform(BC_spdf, crs = 4326)


# crop them to our desired area
US_west_coast <- sf::st_crop(usa_spdf,
                             c(xmin = -134, ymin = 30, xmax = -115.5, ymax = 48))

BC_coast <- sf::st_crop(BC_proj,
                        c(xmin = -134, ymin = 30, xmax = -115.5, ymax = 48))



# convert both shapefiles to a different projection (UTM zone 10) so that they can be plotted with the sdmTMB output
UTM_zone_10_crs <- 32610

US_west_coast_proj <- sf::st_transform(US_west_coast, crs = UTM_zone_10_crs)
BC_coast_proj <- sf::st_transform(BC_coast, crs = UTM_zone_10_crs)

# make this projection into kilometers
US_west_coast_proj_km <- st_as_sf(US_west_coast_proj$geometry/1000, crs = UTM_zone_10_crs)
BC_coast_proj_km <- st_as_sf(BC_coast_proj$geometry/1000, crs = UTM_zone_10_crs)


#### create base map for visualizing data
west_coast_basemap <- ggplot(US_west_coast) +
  geom_sf() +
  geom_sf(data = BC_coast) +
  coord_sf(ylim = c(32, 48),  xlim = c(-128, -115.5)) +
  # scale_x_continuous(breaks = c(124,125,126)) +
  ylab("Latitude")+
  xlab("Longitude")+
  theme(plot.background = element_rect(fill = "white"),
        panel.background = element_rect(fill="white", color = "black"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = c(0.14, 0.2),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12),
        axis.text = element_text(size = 8))


#### Pull the biological (age, length, sex) data ####
sablefish_bio = pull_bio(common_name = "sablefish",
                             survey = "NWFSC.Combo")

#### Pull the catch data ####

sablefish_catch = pull_catch(common_name = "sablefish",
                       survey = "NWFSC.Combo")


#### Expand length/age comps ####
# create standardized strata (these aren't used in later analysis but are needed
# to run the expansion code)
strata <- create_strata(
  names = paste(
    sep = "_",
    rep(times = 4, c("55m-183m", "183m-549m", "549m-900m", "900m-1280m")),
    rep(each = 4, c("32-34.5", "34.5-40.5", "40.5-45", "45-49"))
  ),
  depths_shallow = rep(times = 4, x = c(55, 183, 549, 900)),
  depths_deep = rep(times = 4, x = c(183, 549, 900, 1280)),
  lats_south = rep(each = 4, x = c(32, 34.5, 40.5, 45)),
  lats_north = rep(each = 4, x = c(34.5, 40.5, 45, 49))
)

# expand lengths to the tow level only
sablefish_tow_length_comps <- get_expanded_comps(
  bio_data = sablefish_bio,
  catch_data = sablefish_catch,
  strata = strata,
  comp_bins = seq(20, 70, 4), 
  comp_column_name = "length_cm",
  output = "tow_expansion_only"
)

# expand ages to the tow level only
sablefish_tow_age_comps <- get_expanded_comps(
  bio_data = sablefish_bio,
  catch_data = sablefish_catch,
  strata = strata,
  comp_bins = seq(0, 10, 1), # all fish older than age 10 will be in the max age bin
  comp_column_name = "age_years",
  output = "tow_expansion_only"
)


# let's investigate how the expansion function is working
# > dim(subset(sablefish_bio, !(is.na(Age))))
# [1] 27533    29
# > dim(subset(sablefish_bio, !(is.na(Length_cm))))
# [1] 106948     29
# > dim(sablefish_bio)
# [1] 107009     29
# so it's basically all biological data includes lengths, only some have ages. 
# Makes sense given sampling protocols



subset(sablefish_bio, Trawl_id == 200303003009) # the bio input
subset(sablefish_catch, Trawl_id == 200303003009) # the catch input
subset(sablefish_tow_age_comps, trawl_id == 200303003009) # the output (age)
subset(sablefish_tow_length_comps, trawl_id == 200303003009) # the output (length)

# investigate for a tow where they caught a lot
subset(sablefish_bio, Trawl_id == 201803020029) # the bio input
subset(sablefish_catch, Trawl_id == 201803020029) # the catch input
subset(sablefish_tow_age_comps, trawl_id == 201803020029) # the output (age)
subset(sablefish_tow_length_comps, trawl_id == 201803020029) # the output (length)



# get all the tows in a df
sablefish_tow_age_comps %>% 
  dplyr::select(trawl_id, year, area_swept) %>% 
  filter(!(duplicated(trawl_id))) -> sablefish_tows



#### Investigate age-0 and age-1 fish ####

# reformat this to look into age-0 fish only
# the calculation figures out how many fish are in this bin, divides it by the total
# number of fish sampled (all_fish) and multiplies it by the multiplier to expand up
# to the total number of fish in that tow
subset(sablefish_tow_age_comps, comp_column == 0) %>% 
  mutate(age0_fish_count = (n_female + n_male + n_unsexed) * multiplier) -> sablefish_age_0_tows

# left join with all tows and some of the catch data to get effort + info on tows
sablefish_tows %>% 
  left_join(sablefish_age_0_tows, by = c("trawl_id", "year", "area_swept")) %>% 
  left_join(dplyr::select(sablefish_catch, Trawl_id, Depth_m, Longitude_dd, Latitude_dd, Date), join_by(trawl_id == Trawl_id)) %>% 
  mutate(age0_fish_count = ifelse(is.na(age0_fish_count), 0, age0_fish_count)) %>% 
  arrange(year, age0_fish_count) -> sablefish_age_0

# summarize by year
sablefish_age_0 %>% 
  group_by(year) %>% 
  summarise(age0 = sum(age0_fish_count)) -> sablefish_age_0_by_year

sablefish_age0_plot <- west_coast_basemap +
  geom_point(data = subset(sablefish_age_0, year <= 2023), aes(x = Longitude_dd, y = Latitude_dd, color = age0_fish_count, size = age0_fish_count)) +
  scale_size_continuous(name = "age 0 fish in tow") +
  scale_color_viridis_c( trans = "sqrt",
                        # trim extreme high values to make spatial variation more visible
                        na.value = "gray90", limits = c(0.1, max(sablefish_age_0$age0_fish_count)),
                        name = "age 0 fish in tow") +
  facet_wrap(~year) +
  theme(legend.position = "right")

ggsave(here::here("figures", "trawl_survey", "sablefish_age0_plot.png"), sablefish_age0_plot, height = 10, width = 12)

# reformat this to look into age-1 fish only
# the calculation figures out how many fish are in this bin across all sexes
# andmultiplies it by the multiplier to expand up
# to the total number of fish in that tow
subset(sablefish_tow_age_comps, comp_column == 1) %>% 
  mutate(age1_fish_count = (n_female + n_male + n_unsexed) * multiplier) -> sablefish_age_1_tows

# left join with all tows and some of the catch data to get effort + info on tows
sablefish_tows %>% 
  left_join(sablefish_age_1_tows, by = c("trawl_id", "year", "area_swept")) %>% 
  left_join(dplyr::select(sablefish_catch, Trawl_id, Depth_m, Longitude_dd, Latitude_dd, Date), join_by(trawl_id == Trawl_id)) %>% 
  mutate(age1_fish_count = ifelse(is.na(age1_fish_count), 0, age1_fish_count)) %>% 
  arrange(year, age1_fish_count) -> sablefish_age_1

# summarize by year
sablefish_age_1 %>% 
  group_by(year) %>% 
  summarise(age1 = sum(age1_fish_count)) %>% 
  mutate(rec_year = year - 1)-> sablefish_age_1_by_year

sablefish_age1_plot <- west_coast_basemap +
  geom_point(data = subset(sablefish_age_1, year <= 2023), aes(x = Longitude_dd, y = Latitude_dd, color = age1_fish_count, size = age1_fish_count)) +
  scale_size_continuous(name = "age 1 fish in tow") +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "gray90", limits = c(0.1, max(sablefish_age_1$age1_fish_count)),
                         name = "age 1 fish in tow") +
  facet_wrap(~year) +
  theme(legend.position = "right")

ggsave(here::here("figures", "trawl_survey", "sablefish_age1_plot.png"), sablefish_age1_plot, height = 10, width = 12)

#### Investigate distribution of age 7+ (likely spawners) ####
# reformat this to look into age-7plus fish only
# the calculation figures out how many fish are in this bin across all sexes
# andmultiplies it by the multiplier to expand up
# to the total number of fish in that tow
subset(sablefish_tow_age_comps, comp_column >= 7) %>% 
  mutate(age7plus_fish_count = (n_female + n_male + n_unsexed) * multiplier) %>% 
  group_by(trawl_id) %>% 
  summarise(age7plus_fish_count = sum(age7plus_fish_count)) -> sablefish_age_7plus_tows

# left join with all tows and some of the catch data to get effort + info on tows
sablefish_tows %>% 
  left_join(sablefish_age_7plus_tows, by = c("trawl_id")) %>% 
  left_join(dplyr::select(sablefish_catch, Trawl_id, Depth_m, Longitude_dd, Latitude_dd, Date), join_by(trawl_id == Trawl_id)) %>% 
  mutate(age7plus_fish_count = ifelse(is.na(age7plus_fish_count), 0, age7plus_fish_count)) %>% 
  arrange(year, age7plus_fish_count) -> sablefish_age_7plus

# summarize by year
sablefish_age_7plus %>% 
  group_by(year) %>% 
  summarise(age7plus = sum(age7plus_fish_count)) -> sablefish_age_7plus_by_year

sablefish_age7plus_plot <- west_coast_basemap +
  geom_point(data = subset(sablefish_age_7plus, year <= 2023), aes(x = Longitude_dd, y = Latitude_dd, color = age7plus_fish_count, size = age7plus_fish_count)) +
  scale_size_continuous(name = "age 7+ fish in tow") +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "gray90", limits = c(0.1, max(sablefish_age_7plus$age7plus_fish_count)),
                         name = "Likely spawners (age 7+) fish in tow") +
  facet_wrap(~year) +
  theme(legend.position = "right")

ggsave(here::here("figures", "trawl_survey", "sablefish_age7plus_plot.png"), sablefish_age7plus_plot, height = 10, width = 12)

#### Plot length histograms ####

# Sablefish growth seems to vary by year - in the ESR, it is noted that in 2022,
# growth was slower, likely due to density-dependence due to a large year class.

sablefish_bio %>% 
  filter(!(is.na(Age))) -> sablefish_bio_ages

sablefish_length_hist_by_year <- ggplot(sablefish_bio_ages, aes(x = Length_cm)) +
  geom_histogram(binwidth = 1) + 
  facet_wrap(~Year)

ggsave(here::here("figures", "trawl_survey", "sablefish_length_hist.png"), sablefish_length_hist_by_year, height = 8, width = 12)

# version of plot with only fish < 35 cm to match plot in 2023-2024 ESR

sablefish_length_hist_sub35cm <- ggplot(subset(sablefish_bio_ages, Length_cm < 35), aes(x = Length_cm)) +
  geom_histogram(binwidth = 1) + 
  facet_wrap(~Year)

ggsave(here::here("figures", "trawl_survey", "sablefish_length_hist_sub35cm.png"), sablefish_length_hist_sub35cm, height = 8, width = 12)

#### Plot growth ####

## plot growth
sablefish_growth <- ggplot(sablefish_bio_ages, aes(x = Age, y = Length_cm)) +
  geom_point() +
  facet_wrap(~Year)

ggsave(here::here("figures", "trawl_survey", "sablefish_growth.png"), sablefish_growth, height = 8, width = 12)

sablefish_growth_sub10yr <- ggplot(subset(sablefish_bio_ages, Age < 10), aes(x = Age, y = Length_cm)) +
  geom_point() +
  facet_wrap(~Year)

ggsave(here::here("figures", "trawl_survey", "sablefish_growth_sub10yr.png"), sablefish_growth_sub10yr, height = 8, width = 12)

# plot age-0 and age-1 fish on a combined histogram

sablefish_age0_age1_hist <- ggplot(subset(sablefish_bio_ages, Age <= 1), aes(x = Length_cm, fill = as.factor(Age))) +
  geom_histogram(binwidth = 1, position = "dodge") + 
  facet_wrap(~Year) +
  labs(fill = "Age") +
  scale_fill_manual(values = c("#a6cee3", "#1f78b4")) +
  xlim(15, 35) +
  # scale_color_manual(values = c("#a6cee3", "#1f78b4")) +
  guides(color = "none")

ggsave(here::here("figures", "trawl_survey", "sablefish_age0_age1_hist.png"), sablefish_age0_age1_hist, height = 8, width = 12)

# figure out what the size cutoffs are for age-0 vs. age-1 by year
subset(sablefish_bio_ages, Age == 0) %>% 
  group_by(Length_cm, Year) %>% 
  summarise(age0_count = n()) -> sablefish_age0_length_by_year_table

subset(sablefish_bio_ages, Age == 1) %>% 
  group_by(Length_cm, Year) %>% 
  summarise(age1_count = n()) -> sablefish_age1_length_by_year_table

sablefish_age0_length_by_year_table %>% 
  full_join(sablefish_age1_length_by_year_table, by = c("Length_cm", "Year")) %>% 
  mutate(across(everything(), ~replace_na(.x, 0))) %>% 
  mutate(dominant_age_class = ifelse(age0_count > age1_count, 0,
                                     ifelse(age0_count == age1_count, NA, 1))) %>% 
  arrange(Year, Length_cm) -> sablefish_age0_age1_comps

sablefish_age0_age1_comps %>% 
  ungroup() %>% 
  filter(dominant_age_class == 1) %>% 
  group_by(Year) %>% 
  summarise(age1_cutoff = min(Length_cm)) %>% 
  mutate(age0_cutoff = floor(age1_cutoff - 0.5)) %>% 
  mutate(label = paste0(Year, ": ", age0_cutoff, " cm")) -> age1_size_cutoffs_by_year

facet_labels <- setNames(age1_size_cutoffs_by_year$label, age1_size_cutoffs_by_year$Year)

sablefish_age0_age1_hist <- ggplot(subset(sablefish_bio_ages, Age <= 1), aes(x = Length_cm, fill = as.factor(Age))) +
  geom_histogram(binwidth = 1, position = "dodge") + 
  facet_wrap(~Year, labeller = labeller(Year = facet_labels)) +
  labs(fill = "Age") +
  scale_fill_manual(values = c("#a6cee3", "#1f78b4")) +
  # scale_color_manual(values = c("#a6cee3", "#1f78b4")) +
  guides(color = "none") +
  xlim(15, 36) +
  geom_vline(data = age1_size_cutoffs_by_year, aes(xintercept = age0_cutoff),
             color = "red", linetype = "dashed")

ggsave(here::here("figures", "trawl_survey", "sablefish_age0_age1_hist.png"), sablefish_age0_age1_hist, height = 8, width = 12)

## Plot length histograms by year for fish < 40 cm
sablefish_sub35cm_hist <- ggplot(subset(sablefish_bio, Length_cm <= 35), aes(x = Length_cm)) +
  geom_histogram(binwidth = 1, position = "dodge") + 
  facet_wrap(~Year) +
  xlim(15, 36) +
  geom_vline(data = age1_size_cutoffs_by_year, aes(xintercept = age0_cutoff),
             color = "red", linetype = "dashed")

ggsave(here::here("figures", "trawl_survey", "sablefish_sub35cm_hist.png"), sablefish_sub35cm_hist, height = 8, width = 12)

#### Logistic regression to model age-0 vs. age-1 ####
subset(sablefish_bio_ages, Age <= 1) %>% 
  dplyr::select(Length_cm, Age, Year) %>% 
  mutate(Age = as.factor(Age)) -> age0_age1_fish

age0_age1_fish %>% 
  nest_by(Year) %>% 
  mutate(
    model = list(glm(Age ~ Length_cm, data = data, family = binomial)),
    tidy  = list(broom::tidy(model, conf.int = TRUE))
  ) -> age0_age1_logreg

age0_age1_logreg %>% 
  unnest(tidy) %>% 
  dplyr::select(Year, term, estimate, std.error, conf.low, conf.high, p.value) -> age0_age1_logreg_results

# this model is not converging because there is perfect
# separation for some years
library(logistf)
tidy_logistf <- function(m) {
  tibble(
    term      = m$terms,
    estimate  = m$coefficients,
    se        = sqrt(diag(m$var)),
    conf.low  = m$ci.lower,
    conf.high = m$ci.upper,
    p.value   = m$prob
  )
}

age0_age1_fish %>%
  nest_by(Year) %>%
  mutate(
    model = list(logistf(Age ~ Length_cm, data = data)),
    tidy  = list(tidy_logistf(model))
  ) -> age0_age1_logreg

# Extract coefficients
age0_age1_logreg %>%
  unnest(tidy) %>%
  select(Year, term, estimate, se, conf.low, conf.high, p.value)

age0_age1_logreg %>%
  mutate(
    intercept = model$coefficients[1],
    slope     = model$coefficients[2],
    L50       = -intercept / slope
  ) %>%
  select(Year, L50) -> L50_logreg


sablefish_age0_age1_hist <- ggplot(subset(sablefish_bio_ages, Age <= 1), aes(x = Length_cm, fill = as.factor(Age))) +
  geom_histogram(binwidth = 1, position = "dodge") + 
  facet_wrap(~Year, labeller = labeller(Year = facet_labels)) +
  labs(fill = "Age") +
  scale_fill_manual(values = c("#a6cee3", "#1f78b4")) +
  # scale_color_manual(values = c("#a6cee3", "#1f78b4")) +
  guides(color = "none") +
  xlim(15, 36) +
  geom_vline(data = age1_size_cutoffs_by_year, aes(xintercept = age0_cutoff),
             color = "red", linetype = "dashed") +
  geom_vline(data = L50_logreg, aes(xintercept = L50),
             color = "green", linetype = "dashed")


ggsave(here::here("figures", "trawl_survey", "sablefish_age0_age1_hist_new.png"), sablefish_age0_age1_hist, height = 8, width = 12)

sablefish_sub35cm_hist <- ggplot(subset(sablefish_bio, Length_cm <= 35), aes(x = Length_cm)) +
  geom_histogram(binwidth = 1, position = "dodge") + 
  facet_wrap(~Year) +
  xlim(15, 36) +
  geom_vline(data = age1_size_cutoffs_by_year, aes(xintercept = age0_cutoff),
             color = "red", linetype = "dashed") +
  geom_vline(data = L50_logreg, aes(xintercept = L50),
             color = "green", linetype = "dashed")

ggsave(here::here("figures", "trawl_survey", "sablefish_sub35cm_hist_new.png"), sablefish_sub35cm_hist, height = 8, width = 12)

#### Logistic regression to model age-1 vs. age-2 ####
subset(sablefish_bio_ages, Age >= 1 & Age <= 2) %>% 
  dplyr::select(Length_cm, Age, Year) %>% 
  mutate(Age = as.factor(Age)) -> age1_age2_fish

library(logistf)
tidy_logistf <- function(m) {
  tibble(
    term      = m$terms,
    estimate  = m$coefficients,
    se        = sqrt(diag(m$var)),
    conf.low  = m$ci.lower,
    conf.high = m$ci.upper,
    p.value   = m$prob
  )
}

age1_age2_fish %>%
  nest_by(Year) %>%
  mutate(
    model = list(logistf(Age ~ Length_cm, data = data)),
    tidy  = list(tidy_logistf(model))
  ) -> age1_age2_logreg

# Extract coefficients
age1_age2_logreg %>%
  unnest(tidy) %>%
  select(Year, term, estimate, se, conf.low, conf.high, p.value)

age1_age2_logreg %>%
  mutate(
    intercept = model$coefficients[1],
    slope     = model$coefficients[2],
    L50       = -intercept / slope
  ) %>%
  select(Year, L50) %>% 
  mutate(label = paste0(Year, ": ", round(L50, 1), " cm"))-> L50_age1_age2_logreg

facet_labels_age1_age2 <- setNames(L50_age1_age2_logreg$label, L50_age1_age2_logreg$Year)

sablefish_age1_age2_hist <- ggplot(subset(sablefish_bio_ages, Age >= 1 & Age <= 2), aes(x = Length_cm, fill = as.factor(Age))) +
  geom_histogram(binwidth = 1, position = "dodge") + 
  facet_wrap(~Year, labeller = labeller(Year = facet_labels_age1_age2)) +
  labs(fill = "Age") +
  scale_fill_manual(values = c("#1f78b4", "#74c476")) +
  # scale_color_manual(values = c("#a6cee3", "#1f78b4")) +
  guides(color = "none") +
  # xlim(15, 36) +
  geom_vline(data = L50_age1_age2_logreg, aes(xintercept = L50),
             color = "green", linetype = "dashed")

# NOTE THAT THIS DOESNT WORK FOR 2023. the size distributions overlap too much due to that density-dependent growth inhibition
ggsave(here::here("figures", "trawl_survey", "sablefish_age1_age2_hist.png"), sablefish_age1_age2_hist, height = 8, width = 12)


#### Length investigations ####

#### age-0 fish
# use a flexible length cutoff by year
# the calculation figures out how many fish are in this bin across all sexes
# and multiplies it by the multiplier to expand up
# to the total number of fish in that tow
sablefish_tow_length_comps %>% 
  # left_join(dplyr::select(age1_size_cutoffs_by_year, Year, age0_cutoff), join_by(year == Year)) %>% 
  left_join(dplyr::select(L50_logreg, Year, L50), join_by(year == Year)) %>% # use L50 from logistic regression
  filter(comp_column <= L50) %>% 
  mutate(age0_fish_count = (n_female + n_male + n_unsexed) * multiplier) %>% 
  dplyr::select(trawl_id, year, area_swept, age0_fish_count) %>% 
  group_by(trawl_id, year, area_swept) %>% 
  # collapse all lengths together
  summarise(total_recruits = sum(age0_fish_count)) -> sablefish_age0_tows


# left join with all tows and some of the catch data to get effort + info on tows
sablefish_tows %>% 
  left_join(sablefish_age0_tows, by = c("trawl_id", "year", "area_swept")) %>% 
  left_join(dplyr::select(sablefish_catch, Trawl_id, Depth_m, Longitude_dd, Latitude_dd, Date), join_by(trawl_id == Trawl_id)) %>% 
  mutate(total_recruits = ifelse(is.na(total_recruits), 0, total_recruits)) %>% 
  arrange(year, total_recruits) -> sablefish_age0

# summarize by year
sablefish_age0 %>% 
  group_by(year) %>% 
  summarise(age0 = sum(total_recruits)) -> sablefish_age0_by_year

sablefish_age0_plot <- west_coast_basemap +
  geom_point(data = subset(sablefish_age0, year <= 2023), aes(x = Longitude_dd, y = Latitude_dd, color = total_recruits, size = total_recruits)) +
  scale_size_continuous(name = "Length-based age 0 fish in tow") +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "gray90", limits = c(0.1, max(sablefish_age0$total_recruits)),
                         name = "Length-based age 0 fish in tow") +
  facet_wrap(~year) +
  theme(legend.position = "right")

ggsave(here::here("figures", "trawl_survey", "sablefish_age0_by_length_plot.png"), sablefish_age0_plot, height = 10, width = 12)

#### age-1 fish
# use a flexible length cutoff by year
# the calculation figures out how many fish are in this bin across all sexes
# and multiplies it by the multiplier to expand up
# to the total number of fish in that tow
sablefish_tow_length_comps %>% 
  # left_join(dplyr::select(age1_size_cutoffs_by_year, Year, age0_cutoff), join_by(year == Year)) %>% 
  left_join(dplyr::select(dplyr::rename(L50_logreg, L50_age0.5 = L50), Year, L50_age0.5), join_by(year == Year)) %>% # use L50 from logistic regression
  left_join(dplyr::select(dplyr::rename(L50_age1_age2_logreg, L50_age1.5 = L50), Year, L50_age1.5), join_by(year == Year)) %>% # use L50 from logistic regression
  filter(comp_column >= L50_age0.5 & comp_column <= L50_age1.5) %>% 
  mutate(age1_fish_count = (n_female + n_male + n_unsexed) * multiplier) %>% 
  dplyr::select(trawl_id, year, area_swept, age1_fish_count) %>% 
  group_by(trawl_id, year, area_swept) %>% 
  # collapse all lengths together
  summarise(total_age1 = sum(age1_fish_count)) -> sablefish_age1_tows


# left join with all tows and some of the catch data to get effort + info on tows
sablefish_tows %>% 
  left_join(sablefish_age1_tows, by = c("trawl_id", "year", "area_swept")) %>% 
  left_join(dplyr::select(sablefish_catch, Trawl_id, Depth_m, Longitude_dd, Latitude_dd, Date), join_by(trawl_id == Trawl_id)) %>% 
  mutate(total_age1 = ifelse(is.na(total_age1), 0, total_age1)) %>% 
  arrange(year, total_age1) -> sablefish_age1

# summarize by year
sablefish_age1 %>% 
  group_by(year) %>% 
  summarise(age1 = sum(total_age1)) -> sablefish_age1_by_year

sablefish_age1_plot <- west_coast_basemap +
  geom_point(data = subset(sablefish_age1, year <= 2023), aes(x = Longitude_dd, y = Latitude_dd, color = total_age1, size = total_age1)) +
  scale_size_continuous(name = "Length-based age 1 fish in tow") +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "gray90", limits = c(0.1, max(sablefish_age1$total_age1)),
                         name = "Length-based age 1 fish in tow") +
  facet_wrap(~year) +
  theme(legend.position = "right")

ggsave(here::here("figures", "trawl_survey", "sablefish_age1_by_length_plot.png"), sablefish_age1_plot, height = 10, width = 12)



#### spawners
# Investigate sablefish >= 55 cm (L50 in Head et al. 2014)
# the calculation figures out how many fish are in this bin across all sexes
# and multiplies it by the multiplier to expand up
# to the total number of fish in that tow
subset(sablefish_tow_length_comps, comp_column >= 55) %>% 
  mutate(cutoff_55cm_fish_count = (n_female + n_male + n_unsexed) * multiplier) %>% 
  dplyr::select(trawl_id, year, area_swept, cutoff_55cm_fish_count) %>% 
  group_by(trawl_id, year, area_swept) %>% 
  # collapse all lengths together
  summarise(total_spawners = sum(cutoff_55cm_fish_count)) -> sablefish_55cm_tows

# left join with all tows and some of the catch data to get effort + info on tows
sablefish_tows %>% 
  left_join(sablefish_55cm_tows, by = c("trawl_id", "year", "area_swept")) %>% 
  left_join(dplyr::select(sablefish_catch, Trawl_id, Depth_m, Longitude_dd, Latitude_dd, Date), join_by(trawl_id == Trawl_id)) %>% 
  mutate(total_spawners = ifelse(is.na(total_spawners), 0, total_spawners)) %>% 
  arrange(year, total_spawners) -> sablefish_55cm

# summarize by year
sablefish_55cm %>% 
  group_by(year) %>% 
  summarise(total_spawners = sum(total_spawners)) -> sablefish_55cm_by_year

sablefish_55cm_plot <- west_coast_basemap +
  geom_point(data = subset(sablefish_55cm, year <= 2023), aes(x = Longitude_dd, y = Latitude_dd, color = total_spawners, size = total_spawners)) +
  scale_size_continuous(name = ">=55cm fish in tow") +
  scale_color_viridis_c( trans = "sqrt",
                         # trim extreme high values to make spatial variation more visible
                         na.value = "gray90", limits = c(0.1, max(sablefish_55cm$total_spawners)),
                         name = ">=55cm fish in tow") +
  facet_wrap(~year) +
  theme(legend.position = "right")

ggsave(here::here("figures", "trawl_survey", "sablefish_55cm_plot.png"), sablefish_55cm_plot, height = 10, width = 12)


#### Export spawner and recruit density estimates for SDM modeling ####

sablefish_age0 %>% 
  mutate(n_per_km2 = total_recruits/area_swept) -> sablefish_age0

sablefish_55cm %>% 
  mutate(n_per_km2 = total_spawners/area_swept) -> sablefish_55cm

write.csv(sablefish_age0, here::here("data_processed", "recruits_density.csv"), row.names = FALSE)
write.csv(sablefish_55cm, here::here("data_processed", "spawners_density.csv"), row.names = FALSE)

summary(sablefish_age0$n_per_km2)
hist(sablefish_age0$n_per_km2)
summary(sablefish_55cm$n_per_km2)
hist(sablefish_55cm$n_per_km2)
# age-0 fish are wildly zero-inflated

