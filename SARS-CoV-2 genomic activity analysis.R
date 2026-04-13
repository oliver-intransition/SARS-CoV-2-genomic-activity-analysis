# SARS-CoV-2 Assignment
# Date: 2025-03-03

# ------------------------------------------------------------------------------
# Introduction
# ------------------------------------------------------------------------------

# The relevance of epidemiology has never been more evident than in the context
# of the humanitarian impact of COVID-19. Now, with the significant volume of
# data available, we are able to gain insights into the interactions and
# proliferation of the various lineages of SARS-CoV-2. This information is
# crucial not only in the context of vaccination policy and development, but
# also in improving preparedness and response measurements taken by local and
# international entities in the context of future potential epidemics.
#
# In this assignment, I investigate the genomic dynamics of SARS-CoV-2 using
# both COG-UK and ONS-CIS data. I identify the major lineages, forming stacked
# area plots, before quantifying the selective advantages of each lineage
# through time. Furthermore, I analyse the spread of the variant 'Delta'
# through different regions within the UK, and estimate its incidence and
# reproduction number.

# ------------------------------------------------------------------------------
# Question 1
# An investigation of the 'Genomes_per_week_in_England' data set
# ------------------------------------------------------------------------------

library(tidyverse) ###This package contains the tools needed to make my code organised and reproducible

data <- read.csv('C:/Users/olive/Downloads/Genomes_per_week_in_England (1).csv')

###Classifying major lineages
###Here, I create a vector containing all of the major lineages
major_lineages <- c("B.1.1.7", "B.1.617.2", "BA.1", "BA.2", "BA.2.75", "BA.4", "BA.5", "BA.5.3", "XBB")

###Now I update the variable in order to classify the lineages so
###that I can partition all of the major ones, whilst all others
###become "Other"
data <- data %>%
  mutate(LineageClass = if_else(data$lineage %in% major_lineages, data$lineage, "Other"))

# With the data now appropriately partitioned into the major lineages and those
# that we are not interested in understanding individually, we can create a
# stacked area plot to show the total count of each lineage through time.

###Stacked area plot for total counts over time
data <- data %>%
  mutate(date = as.Date(date, format = "%Y-%m-%d")) ###This turns
###the character 'data' into a data format, so that it can be plotted appropriately

###I use ggplot() to show the stacked area plot
ggplot(data, aes(x = date, y = count, fill = LineageClass)) +
  geom_area() +
  labs(title = "Total Counts of Major Lineages Over Time",
       x = "Date",
       y = "Count",
       fill = "Lineage") +
  theme_minimal()

# We can see an obvious pattern of sequential changes in count through time.
# The first lineage in our data set to appear is B.1.1.7, or Alpha, and reaches
# relatively low counts compared to later lineages. In April/May of 2021, a
# second lineage, Delta, supersedes Alpha, and reaches a count almost five
# times larger. Delta is prevalent until late 2021, when its count is reduced,
# likely as a result of national isolation efforts. In early 2022, two other
# lineages, BA.1 BA.2, also appear, both reaching similar counts of around
# 40000, but not reaching the same numbers that Delta did. Finally, in 2022 Q2,
# total SARS-CoV-2 counts massively reduced and other lineages do not reach any
# significant counts.
#
# Beyond the creation of total counts of each lineage through time, the
# comparison of different lineages with each other is facilitated using the
# relative proportions of each lineage at a given time. This is done below:

###Stacked area plot for frequencies (proportions) over time
###In order to do this, I first have to calculate the weekly totals,
###before generating proportions as counts relative to the total for each lineage
data_freq <- data %>%
  group_by(date, LineageClass) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  group_by(date) %>%
  mutate(Total = sum(count)) %>%
  ungroup() %>% ###This creates a total count for each date
  mutate(Frequency = count / Total)

ggplot(data_freq, aes(x = date, y = Frequency, fill = LineageClass)) +
  geom_area() + ###This allows me to create a stacked area plot
  labs(title = "Frequencies (proportions) of Major Lineages Over Time",
       x = "Date",
       y = "Frequency",
       fill = "Lineage") +
  theme_minimal()

# In this plot, we see that the proportion of each lineage rapidly changed
# through time, with several dominant in sequence. We observe that Alpha and
# then Delta reach 1 in frequency, followed by other lineages which do not last
# as long. Importantly, this pattern shows how changes in the selective
# landscape as well as the appearance of new mutations influences sequential
# lineage changes through time.

# ------------------------------------------------------------------------------
# Question 2
# Analysing the frequency trajectory of BA.2 using two different data
# (ONS-CIS and COG-UK)
# ------------------------------------------------------------------------------

###Downloading the data
url <- "https://raw.githubusercontent.com/mg878/variant_fitness_practical/main/lineage_data.csv"
lineage_data_ONSCIS <- read.csv(url)

# ONS-CIS

##Calculate daily counts by collection_date and lineage
daily_summary_ONS <- aggregate(
  lineage_data_ONSCIS$major_lineage,
  by = list(
    collection_date = lineage_data_ONSCIS$collection_date,
    major_lineage   = lineage_data_ONSCIS$major_lineage
  ),
  FUN = length
)

colnames(daily_summary_ONS) <- c("collection_date", "major_lineage", "lineage_count")

ba2_ONS_total_counts <- aggregate(daily_summary_ONS$lineage_count, by = list(collection_date = daily_summary_ONS$collection_date), FUN = sum)
colnames(ba2_ONS_total_counts) <- c("collection_date", "total_count")

daily_summary_ONS <- merge(daily_summary_ONS, ba2_ONS_total_counts, by = 'collection_date')

daily_summary_ONS$lineage_frequency <- daily_summary_ONS$lineage_count / daily_summary_ONS$total_count

daily_summary_ONS$collection_date <- as.Date(
  floor(as.numeric(as.Date(daily_summary_ONS$collection_date))/10) * 10, origin = "1970-01-01"
)

# Creating a combined plot with the COG-UK and ONS-CIS data

ba2_COG <- subset(
  data_freq, LineageClass == "BA.2"
)
ba2_COG$dataset <- "COG"

daily_summary_ONS$collection_date <- as.Date(
  floor(as.numeric(as.Date(daily_summary_ONS$collection_date)) / 10) * 10, origin = "1970-01-01"
)

# Aggregate lineage counts for each 10-day bin
daily_summary_ONS_binned <- aggregate(
  lineage_count ~ collection_date + major_lineage,
  data = daily_summary_ONS,
  FUN = sum
)

# Calculate total counts within each bin
daily_summary_ONS_total_counts <- aggregate(
  lineage_count ~ collection_date,
  data = daily_summary_ONS_binned,
  FUN = sum
)
colnames(daily_summary_ONS_total_counts) <- c("collection_date", "total_count")  # Rename for clarity

# Merge total counts back into the binned data
daily_summary_ONS_binned <- merge(daily_summary_ONS_binned, daily_summary_ONS_total_counts, by = "collection_date")

# Recalculate frequencies
daily_summary_ONS_binned$lineage_frequency <- daily_summary_ONS_binned$lineage_count / daily_summary_ONS_binned$total_count

daily_summary_ONS_binned$dataset <- "ONS"

colnames(ba2_COG) <- c("collection_date", "major_lineage", "lineage_count", "total_count", "lineage_frequency", "dataset")

ba2_ONS <- subset(
  daily_summary_ONS_binned, major_lineage == "BA.2"
)
ba2_ONS$dataset <- "ONS"

summary_ba2 <- rbind(ba2_COG, ba2_ONS)

ggplot(summary_ba2, aes(x = collection_date, y = lineage_frequency, color = dataset, group = dataset)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2, alpha = 0.7) +
  scale_color_manual(
    values = c("COG" = "cyan", "ONS" = "red4"),
    labels = c("COG", "ONS")) +
  labs(
    title = "Daily frequency trajectories of BA.2",
    x = "Collection date",
    y = "Proportion",
    color = "Major Lineage") +
  scale_x_date(limits = as.Date(c("2021-08-01", "2022-08-01"))) +
  theme_minimal()

# The red plot represents the daily proportion trajectory of the BA.2 lineage,
# generated using the ONS-CIS data. The blue plot represents the same
# trajectory, but the COG-UK data has been used instead. We observe that there
# is a sharp increase in frequency from late January to early/mid April, where
# the lineage reaches fixation before declining steeply back to very low
# proportions. The observed increase is likely the result of changes in
# selection pressure and/or new mutations giving the lineage a selective
# advantage. The decrease is likely the result of another lineage enjoying this
# advantage, out-competing the BA.2 lineage. The two trajectories are broadly
# similar with respect to their pattern. Both show a sharp increase proportion
# at similar times, with a brief period at fixation, before a sharp decline
# towards 0. Perhaps the most apparent difference between the trajectories is
# the delayed growth time of the COG data, before a rapid increase to 'catch
# up' with the ONS data, as well as the longer period of time at fixation for
# the COG data. A further difference in the trajectories is the lower gradient
# of proportion decline in the ONS curve relative to the COG curve, which might
# be the result of sampling bias, and the requirement of the Sanger lab to
# process tests which might delay the release of data. The differences between
# the two frequency trajectories is principally driven by distinctions in
# sampling strategy and biases associated with the timing and geography of data
# collection.

# ------------------------------------------------------------------------------
# Question 3
# Investigating the selective advantages of 3 lineages
# (B.1.617.2, BA.1, and BA.2)
# ------------------------------------------------------------------------------

## This method is repeated for the other two lineages, BA.1 and B.1.617.2.
ggplot(ba2_COG, aes(x = collection_date, y = lineage_frequency)) +
  geom_line(color = "orange", linewidth = 1) +
  geom_point(size = 2, alpha = 0.7, color = "orange") +
  labs(
    title = "Daily Frequency Trajectories of BA.2",
    x = "Collection Date",
    y = "Proportion"
  ) +
  theme_minimal()

##Subset data to only include the increasing trajectory for Delta
ba2_growth_phase <- ba2_COG[
  ba2_COG$collection_date >= as.Date("2022-01-01") & ba2_COG$collection_date <= as.Date("2022-04-02"),
]

###defining logistic growth
logistic_growth <- function(t, s, f0) {
  f0 * exp(s *t) / (1 + f0 * (exp(s * t) - 1))
}

##Fit the logistic model using nls
nls_fit_ba2 <- nls(
  lineage_frequency ~ logistic_growth(as.numeric(collection_date - min(collection_date)), s, f0),
  data = ba2_growth_phase,
  start = list(s = 0.1, f0 = min(ba2_growth_phase$lineage_frequency))
)
##Extract fitted growth rate
growth_rate_ba2 <- coef(nls_fit_ba2)["s"]
print(growth_rate_ba2)

###smooth date sequence to assist plotting
ba2_smooth_dates <- seq(min(ba2_growth_phase$collection_date),
                          max(ba2_growth_phase$collection_date), by = "1 day")

###now we need smooth predictions
ba2_predictions <- data.frame(
  collection_date = ba2_smooth_dates,
  predicted_frequency = logistic_growth(as.numeric(ba2_smooth_dates - min(ba2_growth_phase$collection_date)),
                                        coef(nls_fit_ba2)["s"], coef(nls_fit_ba2)["f0"])
)

ggplot(ba2_growth_phase, aes(x = collection_date)) +
  geom_point(aes(y = lineage_frequency), color = "black", size = 2, alpha = 0.7) +
  geom_line(data = ba2_predictions, aes(x = collection_date, y = predicted_frequency), color = "orange", size = 1) +
  labs(
    x = "Collection date",
    y = "Frequency"
  ) +
  annotate(
    "text",
    x = as.Date("2021-04-03"),
    y = 0.8,
    label = paste0("s = ", round(growth_rate_ba2, 4)),
    colour = "black",
    size = 5
  ) +
  theme_minimal()

ba1_COG <- subset(
  data_freq, LineageClass == "BA.2"
)
ba1_COG$dataset <- "COG"
colnames(ba1_COG) <- c("collection_date", "major_lineage", "lineage_count", "total_count", "lineage_frequency", "dataset")

ggplot(ba1_COG, aes(x = collection_date, y = lineage_frequency)) +
  geom_line(color = "moccasin", linewidth = 1) +  ##Static color assigned outside aes()
  geom_point(size = 2, alpha = 0.7, color = "moccasin") +  ##Static color for points
  labs(
    title = "Daily Frequency Trajectories of BA.2",
    x = "Collection Date",
    y = "Proportion"
  ) +
  theme_minimal()

##Subset data to only include the increasing trajectory for Delta
ba1_growth_phase <- ba1_COG[
  ba1_COG$collection_date >= as.Date("2021-12-25") & ba1_COG$collection_date <= as.Date("2022-04-02"),
]

##Fit the logistic model using nls
nls_fit_ba1 <- nls(
  lineage_frequency ~ logistic_growth(as.numeric(collection_date - min(collection_date)), s, f0),
  data = ba1_growth_phase,
  start = list(s = 0.1, f0 = min(ba1_growth_phase$lineage_frequency))  ##Initial guesses
)
##Extract fitted growth rate
growth_rate_ba1 <- coef(nls_fit_ba1)["s"]
print(growth_rate_ba1)

###smooth date sequence to assist plotting
ba1_smooth_dates <- seq(min(ba1_growth_phase$collection_date),
                          max(ba1_growth_phase$collection_date), by = "1 day")

###now we need smooth predictions
ba1_predictions <- data.frame(
  collection_date = ba1_smooth_dates,
  predicted_frequency = logistic_growth(as.numeric(ba1_smooth_dates - min(ba1_growth_phase$collection_date)),
                                        coef(nls_fit_ba1)["s"], coef(nls_fit_ba1)["f0"])
)

ggplot(ba1_growth_phase, aes(x = collection_date)) +
  geom_point(aes(y = lineage_frequency), color = "black", size = 2, alpha = 0.7) +
  geom_line(data = ba1_predictions, aes(x = collection_date, y = predicted_frequency), color = "moccasin", size = 1) +
  labs(
    x = "Collection date",
    y = "Frequency"
  ) +
  annotate(
    "text",
    x = as.Date("2021-04-03"),
    y = 0.8,
    label = paste0("s = ", round(growth_rate_ba1, 4)),
    colour = "black",
    size = 5
  ) +
  theme_minimal()

b.617_COG <- subset(
  data_freq, LineageClass == "B.1.617.2"
)
b.617_COG$dataset <- "COG"
colnames(b.617_COG) <- c("collection_date", "major_lineage", "lineage_count", "total_count", "lineage_frequency", "dataset")

ggplot(b.617_COG, aes(x = collection_date, y = lineage_frequency)) +
  geom_line(color = "aquamarine3", linewidth = 1) +  ##Static color assigned outside aes()
  geom_point(size = 2, alpha = 0.7, color = "aquamarine3") +  ##Static color for points
  labs(
    title = "Daily Frequency Trajectories of Delta",
    x = "Collection Date",
    y = "Proportion"
  ) +
  theme_minimal()

##Subset data to only include the increasing trajectory for Delta
b.617_growth_phase <- b.617_COG[
  b.617_COG$collection_date >= as.Date("2021-04-03") & b.617_COG$collection_date <= as.Date("2021-06-12"),
]

##Fit the logistic model using nls
nls_fit_b.617 <- nls(
  lineage_frequency ~ logistic_growth(as.numeric(collection_date - min(collection_date)), s, f0),
  data = b.617_growth_phase,
  start = list(s = 0.1, f0 = min(b.617_growth_phase$lineage_frequency))  ##Initial guesses
)
##Extract fitted growth rate
growth_rate_b.617 <- coef(nls_fit_b.617)["s"]
print(growth_rate_b.617)

###smooth date sequence to assist plotting
b.617_smooth_dates <- seq(min(b.617_growth_phase$collection_date),
                          max(b.617_growth_phase$collection_date), by = "1 day")

###now we need smooth predictions
b.617_predictions <- data.frame(
  collection_date = b.617_smooth_dates,
  predicted_frequency = logistic_growth(as.numeric(b.617_smooth_dates - min(b.617_growth_phase$collection_date)),
                                        coef(nls_fit_b.617)["s"], coef(nls_fit_b.617)["f0"])
)

ggplot(b.617_growth_phase, aes(x = collection_date)) +
  geom_point(aes(y = lineage_frequency), color = "black", size = 2, alpha = 0.7) +
  geom_line(data = b.617_predictions, aes(x = collection_date, y = predicted_frequency), color = "aquamarine3", size = 1) +
  labs(
    x = "Collection date",
    y = "Frequency"
  ) +
  annotate(
    "text",
    x = as.Date("2021-04-03"),
    y = 0.8,
    label = paste0("s = ", round(growth_rate_b.617, 4)),
    colour = "black",
    size = 5
  ) +
  theme_minimal()

# The variant of these three which reached fixation the fastest is Delta, with
# a selection coefficient of 0.1269. BA.1 and BA.2. The selection coefficient
# is derived from fitting a logistic model to the growth phase of each variant
# as it reaches fixation. This makes assumptions of the pattern of growth,
# which might not hold, although this provides an effective proxy for
# understanding the selective advantage that each variant enjoyed to reach
# fixation. Delta is the most virulent strain.

# ------------------------------------------------------------------------------
# Question 4
# Regional analysis of the Delta variant
# ------------------------------------------------------------------------------

Delta_data_raw <- readRDS("C:/Users/olive/Downloads/Delta-d2.rds")

##Remove rows with no associated region
Delta_data <- subset(Delta_data_raw, phecname != "")

##Aggregate by region and by week (using the floor_date() function from lubridate)
data_agg <- Delta_data %>%
  group_by(phecname, week = floor_date(date, unit = "week")) %>%
  summarise(total_cases = n(),
            Delta_cases = sum(Delta),
            .groups = "drop") %>%
  mutate(Delta_freq = Delta_cases / total_cases)

##Plot frequency trajectories using distinct colours
ggplot(data_agg, aes(x = week, y = Delta_freq, color = phecname)) +
  geom_line(linewidth = 1) +
  labs(x = "Week", y = "Delta Frequency",
       title = "Delta Frequency over Time by Region",
       color = "Region") +
  theme_minimal()

##For each region, compute time (in days) relative to its first observation
data_agg <- data_agg %>%
  group_by(phecname) %>%
  mutate(t = as.numeric(week - min(week))) %>%
  ungroup()

##Fit logistic models for each region
models <- data_agg %>%
  group_by(phecname) %>%
  do(model = glm(cbind(Delta_cases, total_cases - Delta_cases) ~ t,
                 data = .,
                 family = binomial))

##Generate predictions using the fitted models
data_preds <- data_agg %>%
  group_by(phecname) %>%
  do({
    region_model <- models$model[models$phecname == unique(.$phecname)][[1]]
    ##Create a sequence of time points for a smooth curve
    newdata <- data.frame(t = seq(min(.$t), max(.$t), length.out = 100))
    newdata$week <- min(.$week) + newdata$t
    newdata$pred_freq <- predict(region_model, newdata = newdata, type = "response")
    newdata
  }) %>%
  ungroup()

##Plot the observed trajectories with the fitted curves
ggplot() +
  geom_line(data = data_agg, aes(x = week, y = Delta_freq, color = phecname), size = 1) +
  geom_line(data = data_preds, aes(x = week, y = pred_freq, color = phecname), linetype = "dashed", size = 1) +
  labs(x = "Week", y = "Delta Frequency",
       title = "Delta Frequency Trajectories with Fitted Logistic Growth Curves",
       color = "Region") +
  theme_minimal()

model_coef <- models %>%
  rowwise() %>%  ##Process each row individually
  mutate(
    intercept = coef(model)[1],
    slope     = coef(model)[2],
    f0        = exp(intercept) / (1 + exp(intercept))
  ) %>%
  ungroup() %>%
  select(phecname, intercept, slope, f0)

print(model_coef)

# The region which has the most rapidly growing outbreak of Delta is the North
# West, whilst the region where Delta had the earliest rise in frequency (f0)
# is London, with an f0 value of 0.0274, likely due to the high population size
# and density. There is a difference in the timing of Delta's emergence between
# regions because for several reasons. Firstly, the spread of this lineage
# might be influenced by factors specific to each region such as population
# density, levels of urbanisation, and the connectivity of the region to
# others. Secondly, regions that have a more effective healthcare and
# containment system might have caused a slower spread of the virus to
# neighbouring regions. Thirdly, the patterns of domestic travel, including the
# intensity and average distance of travel might influence the introduction of
# the lineage to different regions. Finally, there are dynamics of Delta with
# other, pre-existing variants. If Alpha or another lineage was present in the
# region prior to the introduction of Delta, there might have been a delay in
# the emergence and fixation of the lineage.
#
# A founder effect is the establishment of a new population comprising few
# individuals leading to a reduced pool of genetic diversity, which might cause
# the population to evolve in unique ways relative to the source pool. In the
# context of Delta, growth patterns and the genome of the variant might be very
# different in regions where only a small number of individuals was infected.
# The data refutes the hypothesis that Delta's growth across regions is
# associated with a founder effect because there is highly parallel emergence
# and growth of the variant in multiple populations at the same time, suggesting
# the variant spread to multiple regions at the same time or in quick
# succession. For example, the variant begun growing in frequency in London and
# the South West at the same time, closely followed by a rapid growth of the
# variant in East England, East Midlands, and South East all at functionally
# adjacent times.

# ------------------------------------------------------------------------------
# Question 5
# In-depth analysis of Delta
# ------------------------------------------------------------------------------

# The true incidence of Delta

###Multiplying the proportion of Delta sequences in England by the daily
###case counts in England to provide a more representative estimate of
###the true number of Delta infections.
###Downloading the daily new confirmed covid-19 cases dataset:
daily_data <- read.csv("C:/Users/olive/Downloads/daily-new-confirmed-covid-19-cases.csv")
daily_data$date <- as.Date(daily_data$date)

assign_week_to_daily <- function(b.617, daily_data) {
  b.617_COG <- b.617_COG %>%
    mutate(collection_week = floor_date(collection_date, unit = "week"))

  daily_data <- daily_data %>%
    mutate(date_daily = as.Date(date),
           week_start = floor_date(date_daily, unit = "week"))
  print("Unique weeks in COG_Delta:")
  print(unique(b.617_COG$collection_week))

  print("Unique weeks in daily_data:")
  print(unique(daily_data$week_start))

    ##Merge datasets and keep `cases_sevendayaveraged`
  combined_data <- daily_data %>%
    left_join(b.617_COG, by = c("week_start" = "collection_week")) %>%
    select(week = week_start, date_daily, lineage_frequency, total_count, cases_sevendayaveraged) %>%
    mutate(lineage_frequency = replace_na(lineage_frequency, 0),
           total_count = replace_na(total_count, 0),
           cases_sevendayaveraged = replace_na(cases_sevendayaveraged, 0))  ##Fill missing values with 0

  return(combined_data)
}

###Applying the function to merge the daily new confirmed Covid-19 cases
###with the Delta subset of the COG-UK data
combined_data <- assign_week_to_daily(b.617_COG, daily_data)

###Multiplying the proportion of Delta on a given day by the daily case counts
combined_data <- combined_data %>%
  mutate(estimated_Delta_cases = lineage_frequency * cases_sevendayaveraged) %>%
  mutate(week = floor_date(week, unit = "week"))
ggplot() +
  geom_line(data = b.617_COG, aes(x = collection_date, y = lineage_count, color = "COG-UK"), size = 1.2) +
  geom_point(data = b.617_COG, aes(x = collection_date, y = lineage_count, color = "COG-UK"), size = 1) +
  geom_line(data = combined_data, aes(x = date_daily, y = estimated_Delta_cases, color = "Daily estimate"), size = 1.2) +
  geom_point(data = combined_data, aes(x = date_daily, y = estimated_Delta_cases, color = "Daily estimate"), size = 1) +
  labs(
    title = "National Delta Trends: COG-UK (orange) versus Estimated Daily Cases (blue)",
    x = "Collection Date",
    y = "Count"
  ) +
  scale_color_manual(values = c("COG-UK" = "maroon3",
                                "Daily estimate" = "turquoise3")) +
  theme_minimal()

# There is a difference between the true incidence of Delta infections in
# England and the number of PCR-positive tests sent to the Sanger Institute for
# testing. Importantly, this data can contribute to our understanding of the
# different lineages, but does not capture all the new infections in England.
# Whilst true incidence refers to every new infection, including both
# symptomatic and asymptomatic cases, the Sanger data only includes cases that
# were tested by PCR, which would inevitably fail to include the cases that
# were never tested, or those who showed no symptoms and thus did not get
# tested. Furthermore, the timing and detailed location of the cases comprising
# the samples within the Sanger data might not correspond with the true
# locality or time of the actual infection. Indeed, the incubation period might
# conceal the precise location of infection, even if detailed knowledge of the
# location of the test is available. Therefore, this analysis which uses the
# Sanger data is unlikely to reflect the true incidence of Delta infections in
# England.
#
# The two counts might differ from each other for a variety of reasons.
# Firstly, we expect the estimated daily cases to be higher than the Delta case
# count per day derived from the COG-UK data since this involved only sampling
# positive PCR tests that were sent to the lab to be tested. Moreover, only
# those strains which were above a given virulence threshold were tested,
# creating a scenario where a much lower estimate of cases is generated. In the
# graph we notice a period of lag where the COG data remains at a constant
# value for a prolonged period of time, which is not reflected in the other
# line, which continues growing. This might be the result of strain on
# sequencing within the lab, although the high virulence of the strain (above
# the threshold) meant that estimates coalesced at similar values after this
# period. Finally, only symptomatic individuals would have tested for the virus,
# and thus this data might miss out on a significant proportion of the
# population who were asymptomatic.

# Plotting estimated daily cases of Delta and weekly number of Delta cases
# (as recorded in the Sanger data set)

###Plotting the daily counts
ggplot(combined_data, aes(x = date_daily, y = estimated_Delta_cases)) +
  geom_bar(stat = "identity", fill = "springgreen4", alpha = 0.7) +
  labs(
    title = "Daily Delta Counts",
    x = "Date",
    y = "Count"
  ) +
  theme_minimal()

# Calculating and comparing the reproduction number of Delta
# (using both the COG-UK and ONS-CIS datasets)

###Loading necessary packages
library(MCMCpack)
library(EpiEstim)
library(incidence)

start_date <- as.Date("2021-04-23")
end_date <- as.Date("2021-11-01")

###Filtering for the specified date range
b.617_counts_filtered <- subset(
  combined_data,
  date_daily >= start_date & date_daily <= end_date
)
###Preparing the filtered data to measure Rt
incidence_data <- data.frame(
  dates = b.617_counts_filtered$date_daily,
  I = b.617_counts_filtered$estimated_Delta_cases
)

###Defining serial interval parameters (example values)
serial_interval <- list(mean_si = 4.1, std_si = 2.8)

###Estimating Rt
rt_results <- estimate_R(
  incid = incidence_data,
  method = "parametric_si",
  config = make_config(serial_interval)
)

###Plotting the R_t estimates
plot(rt_results, what = "R", legend = FALSE) +
  labs(
    title = expression("Time-varying reproduction number" ~ (R[t]) ~ "for Delta"),
    x = "Date",
    y = expression("Reproduction number" ~ (R[t]))
  )

# The reproduction number at t = 0 for Delta is roughly 2.05. Using the
# equation s ≈ log(Rt)/Tg where Tg = 4.7, we can calculate that the selection
# coefficient is 0.1527, which is significantly larger than the selection
# calculated using the ONS-CIS data in the practical (roughly 0.13). I would
# consider the ONS Rt estimate to be more reliable than that derived from the
# Sanger data set. This is likely due to differences in sampling strategy which
# make this Rt value more reliable. Rt is often estimated using the average
# duration of contagiousness per individual, the likelihood of infection at
# contact with a susceptible person, and the frequency of such contact events.
#
# The Sanger data relies on positive PCR tests being sent to a lab to determine
# the characteristics of the variant which infected the person of the test. In
# this way, the period of contagiousness cannot be determined. Secondly, given
# the delays in testing, the proportion of the population that is susceptible
# might not be accurately estimated for a given period of time. Finally, the
# Sanger data is not a random sample of population (rather it comprises a
# biased sample of symptomatic individuals who tested positive using PCR test),
# and doesn't have the ability to account for the number of asymptomatic
# individuals in the population. As a result, there is likely a tendency for
# the Sanger data to overestimate the Rt number of Delta in the population at
# any given time. Conversely, the ONS-CIS data is collected randomly from a
# wide sample of households, regardless of infection as well as asymptomatic
# individuals. This gives a more representative value for Rt across the
# population and controls for factors such as individuals who might be
# asymptomatic.
