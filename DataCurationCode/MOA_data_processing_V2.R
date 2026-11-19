
#Setup: combine and read in raw data ----------------------------------

### Load necessary packages ###

library(here)
library(conflicted)
library(tidyverse)
library(lubridate)

# Prefer dplyr for common conflicts
conflict_prefer("filter", "dplyr")
conflict_prefer("select", "dplyr")
conflict_prefer("rename", "dplyr")
conflict_prefer("mutate", "dplyr")
conflict_prefer("summarize", "dplyr")
conflict_prefer("arrange", "dplyr")
conflict_prefer("count", "dplyr")
conflict_prefer("lag", "dplyr")

#all data for tides are available to upload at: https://tidesandcurrents.noaa.gov/waterlevels.html?id=9413450
#all data for wave metrics are available to upload at: https://www.ndbc.noaa.gov/station_history.php?station=46042

# read in tide data
tide_data_clean <- read_csv(here("IntermediateData", "tide_data_processed.csv"), show_col_types = FALSE)

# read in wave data
wave_data_clean <- read_csv(here("IntermediateData", "wave_data_processed.csv"), show_col_types = FALSE)

# read in seal density data
seal_density_data <- read_csv(here("IntermediateData", "seal_density.csv"), show_col_types = FALSE)

# read in wean mass data
weaner_data <- read_csv(here("IntermediateData", "wean_mass_data_with_sex.csv"), show_col_types = FALSE)

# read in raw resight data
raw_data <- read_csv(here("IntermediateData", "resight_data.csv"), show_col_types = FALSE)

# Resight data processing -----------------------------------

##how many individuals/sightings are in the sample pre-filtering
raw_data %>%
  mutate(date = as.Date(date)) %>%
  summarise(n_seals = n_distinct(animalID), n_sightings = n())

##clean raw data
raw_data <- raw_data %>%
  mutate(date = as.Date(date)) %>%
  filter(withpup %in% c(0, 1)) %>% # remove uncertain pup-status observations
  group_by(animalID, date) %>%
  mutate(withpup = as.integer(any(withpup == 1))) %>% #day = withpup 1 if seen with pup at least once on a day (was associated on that day)
  slice(1) %>% # keep one representative row per female-day
  ungroup()

### Calculate previous pupping experience from the raw data ###

pupping_experience <- raw_data %>%
  group_by(animalID, season) %>%
  summarize(had_pup = as.integer(any(withpup == 1)), #any observation of 1 pup counts as pupping experience
            .groups = "drop") %>%
  group_by(animalID) %>%
  arrange(season, .by_group = TRUE) %>%  #make sure season is chronological
  mutate(pupping_exp = lag(cumsum(had_pup == 1), default = 0)) %>% #calculate prior pup experience
  ungroup()

##join with raw data to include previous pupping experience
raw_data <- raw_data %>%
  left_join(pupping_experience, by = c("animalID", "season"))

#filter metadata so it only includes precise birth_dates and removes weird animals
metadata <- raw_data %>%
  filter(!is.na(birth_date)) %>% # only known birth_date moms
  filter(precision <= 7) %>% # pup birth_date precision within a week
  filter(age <= 24) # removes animals outside of normal age range

### Resight effort and set up for calculating mother-offspring association ###

metadata <- metadata %>%
  mutate(date = as.Date(date), 
         birth_date = as.Date(birth_date)) %>% #ensure both are dates
  group_by(season, animalID) %>%
  mutate(total_resights = sum(date >= birth_date, na.rm = TRUE), # total post-birth resights
         count_1_pup = sum(withpup == 1 & date >= birth_date, na.rm = TRUE)) %>% # post-birth 1-pup sightings
  filter(total_resights >= 14) %>% # keep only animals with ≥14 observations post birth
  ungroup()

#### *Calculate mother-offspring association* ####

# mother-offspring association = 
# count_1_pup (number of days observed with 1 pup during lactation) / total_resights (total days observed during lactation)

metadata <- metadata %>%
  mutate(MOA_proportion = count_1_pup / total_resights) %>%
  mutate(date = as.Date(date),
         birth_date = as.Date(birth_date)) %>%
  filter(!is.na(MOA_proportion), MOA_proportion>0) #ensure valid association values

### Assigning each female pupping beach locations ###

# 1) Count sightings for each female in each area 
area_counts <- metadata %>%
  group_by(animalID, season, area) %>%
  summarize(count = n(), .groups = "drop") #count number of times each animal was seen in each area

## 2) for each animal, find the area with the maximum count
harem_assignment <- area_counts %>%
  group_by(animalID, season) %>%
  filter(count == max(count)) %>% #these are assigned areas for each female
  ungroup() %>%
  select(animalID, season, dominant_area = area) #call dominant area to avoid confusion

# Calculate lactation duration for each animal in our dataset
metadata <- metadata %>%
  group_by(animalID, season) %>%
  mutate(birth_date = first(birth_date),
         last_date = max(date, na.rm = TRUE),
         lactation_duration = as.numeric(last_date - birth_date)) %>%
  ungroup()

# Wave and tide processing -----------------------------------

# 1) Rebuild date/time columns from CSV
tide_data_clean <- tide_data_clean %>%
  mutate(Date = as.Date(as.character(Date)),
         tide_datetime = as.POSIXct(paste(Date, time_GMT),
                                    format = "%Y-%m-%d %H:%M",
                                    tz = "UTC"))

wave_data_clean <- wave_data_clean %>%
  mutate(wave_datetime = as.POSIXct(sprintf("%04d-%02d-%02d %02d:00:00",
                                            YY, MM, DD, hh),
                                    format = "%Y-%m-%d %H:%M:%S",
                                    tz = "UTC"))

# 2) Join the data sets by season
tide_wave <- left_join(wave_data_clean,
                       tide_data_clean,
                       by = c("wave_datetime" = "tide_datetime", 
                              "season")) %>%
  filter(!is.na(tide_height))

# 3) Calculate percentile thresholds
quantile(tide_wave$wave_power,
         probs = c(0.9, 0.95, 0.975, 0.99),
         na.rm = TRUE)

quantile(tide_wave$tide_height,
         probs = c(0.9, 0.95, 0.975, 0.99),
         na.rm = TRUE)

# 4) Flag and categorize extreme events based on 90th percentile
extreme_wave_threshold <- 110.8388
extreme_tide_threshold <- 5.03

tide_wave_flagged <- tide_wave %>%
  mutate(extreme_wave = wave_power >= extreme_wave_threshold,
         extreme_tide = tide_height >= extreme_tide_threshold,
         extreme_both = extreme_wave & extreme_tide) %>%
  group_by(season) %>%
  summarize(n_extreme_both = sum(extreme_both),
            n_extreme_tide = sum(extreme_tide),
            n_extreme_wave = sum(extreme_wave))

# 5) Plot extreme tide and wave events per season
ggplot(tide_wave_flagged, aes(x = season, y = n_extreme_both)) +
  geom_line(linewidth = 1.2, color = "#1f78b4") +
  geom_point(color = "darkblue") +
  scale_x_continuous(n.breaks = 28) +
  labs(title = "Extreme Tide and Storm Events (1996–2025)",
       x = "Year", 
       y = "Number of Extreme Events") +
  theme_minimal()

# Seal density data processing -----------------------------------------

# 1a) Calculate average density per area-season for modeling, then link to assigned harems
area_density <- seal_density_data %>%
  rename(dominant_area = Beach) %>%
  group_by(dominant_area, season) %>%
  summarize(avg_density = mean(density)) %>% #calculate mean density per area in each season 
  ungroup() %>%
  left_join(harem_assignment, by = c("season", "dominant_area")) %>% #join with location info per animal
  filter(!is.na(animalID)) #only keep animals observed in the 2016-2025 dataset to match the drone data

# 1b) Data for plot below (one row per beach x season)
area_density_plot <- area_density %>%
  group_by(dominant_area, season) %>%
  summarize(avg_density = first(avg_density),
            n_animals = n_distinct(animalID), 
            .groups = "drop")

##Quick check: area density per-season at each location
ggplot(area_density_plot, aes(x = dominant_area,
                              y = avg_density,
                              fill = avg_density)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ season, scales = "free_x") +
  scale_fill_gradient(low  = "#DEEBF7",
                      high = "navy") +
  labs(x = "Beach",
       y = "Average Density",
       fill = "Average Density") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 2) Clean up the area density data
# Identify animal-season cases with multiple locations (ties)
location_duplicates <- area_density %>%
  group_by(season, animalID) %>%
  filter(n() > 1) %>%
  arrange(animalID, season)

# 3) Break ties for the 17 duplicates by selecting the location with higher average density
area_density <- area_density %>%
  group_by(season, animalID) %>%
  slice_max(avg_density, with_ties = FALSE) %>%
  ungroup()

# Pup weaning mass data processing -------------------------------------------------

##necessary filtering
weaner_data <- weaner_data %>%
  filter(!is.na(animalID)) %>% #only known moms
  filter(!is.na(season)) #only known years

##what does the sample size look like?
n_distinct(weaner_data$animalID)
n_distinct(weaner_data$season)

##are there duplicates (1 mom with 2 pup weight measurements in the same year)
wean_dup_cases <- weaner_data %>%
  count(animalID, season) %>%
  filter(n > 1)

##why are there duplicates (weighed same pup twice? 2 different pups?)
wean_dup_rows <- weaner_data %>%
  semi_join(wean_dup_cases, by = c("animalID", "season")) %>%
  arrange(animalID, season)

# 3) filter wean weight data
weaner_data <- weaner_data %>%
  mutate(weighingdate = as.Date(weighingdate),
         weandate = as.Date(weandate),
         days_post_wean = as.numeric(weighingdate - weandate)) %>% #calculate the number of days between weaning and weighing
  filter(days_post_wean >= 0) %>% #only animals weighed as actual weans
  filter(days_post_wean <= 71) %>% #excluding wildly wrong wean dates
  mutate(Wt_wean_corrected = Wt * exp(0.00596 * days_post_wean)) #back-correction for wean mass based on fasting rate (Le Boeuf & Crocker, 2005)

##check the remaining duplicates (all the same pup weighed twice post-weaning)
final_wean_duplicates <- weaner_data %>%
  group_by(animalID, season) %>%
  filter(n() > 1)

# 4) for these 12 remaining duplicates select the weight measurement closest to the weaning date
weaner_data <- weaner_data %>%
  group_by(animalID, season) %>%
  slice_min(days_post_wean, n = 1, with_ties = FALSE) %>% #break ties by the weight closer to the weandate
  ungroup()

# Build final modeling data frame ---------------------------------------------------

##make table with all necessary variables for analyses and figures
processed_data <- metadata %>%
  select(animalID, season, age, birth_date, lactation_duration, pupping_exp, total_resights, count_1_pup, MOA_proportion) %>%
  distinct(animalID, season, .keep_all = TRUE) %>% #only 1 row per animalID-season
  mutate(birth_date = as.Date(birth_date)) %>%
  left_join(area_density %>% select(animalID, season, dominant_area, avg_density), by = c("animalID", "season")) %>%
  left_join(tide_wave_flagged %>% select(season, n_extreme_both), by = "season") %>%
  left_join(weaner_data %>% select(animalID, pupID, sex, season, Wt, Wt_wean_corrected, days_post_wean), by = c("animalID", "season"))

##write final CSV for all modeling variables
write.csv(processed_data, here("IntermediateData", "MOA_data_pull.csv"), row.names = FALSE, na = "NA")

# Build sensitivity analysis data frame (3-day birth date precision) ---------------

##repeat processing using a stricter birth date precision threshold
metadata_3day <- raw_data %>%
  filter(!is.na(birth_date)) %>% #only known birth_date moms
  filter(precision <= 3) %>% #birth_date estimated within 3 days
  filter(age <= 24) %>% #remove animals outside normal age range
  mutate(date = as.Date(date),
         birth_date = as.Date(birth_date)) %>%
  group_by(season, animalID) %>%
  mutate(total_resights = sum(date >= birth_date, na.rm = TRUE), #total post-birth resights
         count_1_pup = sum(withpup == 1 & date >= birth_date, na.rm = TRUE)) %>% #post-birth 1-pup sightings
  filter(total_resights >= 14) %>% #keep only animals with sufficient observations
  ungroup() %>%
  mutate(MOA_proportion = count_1_pup / total_resights) %>% #calculate mother-offspring association
  filter(!is.na(MOA_proportion),
         MOA_proportion > 0)

##assign dominant pupping area for the 3-day dataset
area_counts_3day <- metadata_3day %>%
  group_by(animalID, season, area) %>%
  summarise(count = n(), .groups = "drop")

harem_assignment_3day <- area_counts_3day %>%
  group_by(animalID, season) %>%
  filter(count == max(count)) %>%
  ungroup() %>%
  select(animalID, season, dominant_area = area)

##assign seal density to each female
area_density_3day <- seal_density_data %>%
  rename(dominant_area = Beach) %>%
  group_by(dominant_area, season) %>%
  summarise(avg_density = mean(density),
            .groups = "drop") %>%
  left_join(harem_assignment_3day,
            by = c("season", "dominant_area")) %>%
  filter(!is.na(animalID)) %>%
  group_by(season, animalID) %>%
  slice_max(avg_density, with_ties = FALSE) %>%
  ungroup()

##make final sensitivity dataframe
processed_data_3day <- metadata_3day %>%
  select(animalID, season, age, birth_date, pupping_exp,
         total_resights, count_1_pup, MOA_proportion) %>%
  distinct(animalID, season, .keep_all = TRUE) %>% #one row per female-year
  mutate(birth_date = as.Date(birth_date)) %>%
  left_join(area_density_3day %>% select(animalID, season, dominant_area, avg_density), by = c("animalID", "season")) %>%
  left_join(tide_wave_flagged %>% select(season, n_extreme_both), by = "season") %>%
  left_join(weaner_data %>% select(animalID, pupID, sex, season, Wt_wean_corrected), by = c("animalID", "season"))

##write sensitivity dataframe
write.csv(processed_data_3day, here("IntermediateData", "MOA_data_pull_3day.csv"), row.names = FALSE, na = "NA")

# Build sensitivity analysis data frame (possible pup mortality or permanent separation) ---------------

# 1. Identify terminal absences for each female-season
##this df will give the sequence of 0s and 1s for each mother to manually inspect a cutoff for pup loss
possible_separation <- metadata %>%
  filter(date >= birth_date) %>%
  arrange(animalID, season, date) %>%
  group_by(animalID, season) %>%
  summarise(sequence = paste0(withpup, collapse = ""),
            n_terminal_zeros = if (any(withpup == 1)) {
              n() - max(which(withpup == 1))
              } else {
                NA_integer_
                },
            .groups = "drop") %>%
  mutate(possible_permanent_separation = !is.na(n_terminal_zeros) & n_terminal_zeros >= 5) #cutoff based on manual checking of the sequence of 0s and 1s for mothers with possible permanent separation

# 2. Identify female-seasons to exclude for possible permanent separation
exclude_moms <- possible_separation %>%
  filter(possible_permanent_separation) %>%
  select(animalID, season)

# View excluded female-seasons
View(exclude_moms)

# 3. Exclude these female-seasons from the MOA dataset
processed_data_no_mortality <- processed_data %>%
  anti_join(exclude_moms,
            by = c("animalID", "season"))

# 5. Export sensitivity dataset
write.csv(processed_data_no_mortality, here("IntermediateData", "MOA_data_possible_mortality.csv"), row.names = FALSE, na = "NA")

# Build sensitivity analysis data frame (weaning mass measured <= 31 days post-weaning) ---------------

# Determine cutoff based on the 90th percentile
cutoff_90 <- quantile(model_variables$days_post_wean, probs = 0.9, na.rm = TRUE)
cutoff_90

# Plot distribution with cutoff
ggplot(model_variables, aes(x = days_post_wean)) +
  geom_histogram(binwidth = 1, fill = "blue", color = "white") +
  geom_vline(xintercept = cutoff_90, color = "red",
             linetype = "dashed", linewidth = 1) +
  annotate("text", x = cutoff_90, y = Inf,
           label = paste0("90th percentile = ", round(cutoff_90, 1)),
           color = "red", hjust = -0.1, vjust = 1.5) +
  labs(x = "Days post-weaning",
       y = "Frequency") +
  theme_classic()

# 1. Exclude pups weighed 31 or more days after weaning
processed_data_31day <- processed_data %>%
  filter(!is.na(days_post_wean),
         days_post_wean <= 31)

# 2. View number of observations retained
nrow(processed_data_31day)
summary(processed_data_31day$days_post_wean)

# 3. Export sensitivity dataset
write.csv(processed_data_31day, here("IntermediateData", "MOA_data_pull_31day.csv"), row.names = FALSE, na = "NA")

