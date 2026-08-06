library(dplyr)
library(tidyverse)
library(ggplot2)
library(performance)

setwd("~/Documents/ORCAS/Github/FoRAGE Trophic Level/tl_d15N_code/data")

## Import the CSV that has Fpc
fpc <- read.csv("forage_2024_fpc.csv")

## Import the CSV with trophic-level data
tl <- read.csv("potapov_data_trophicest.csv")

## Rename the species column in the Fpc dataset & remove records without a predator species name
fpc <- fpc %>%
  rename(species = Predator.scientific.name) %>%
  mutate(
    species = trimws(species),
    species = na_if(species, "")
  ) %>%
  filter(!is.na(species))

## Clean species names in the trophic-level dataset
## Removes parentheses and all information after them
tl <- tl %>%
  mutate(
    species = sub("\\s*\\(.*$", "", species),
    species = trimws(species)
  )

## Calculate mean values from the Fpc dataset for each species
fpc_mean <- fpc %>%
  group_by(species) %>%
  summarise(
    
    ## Average numeric columns for each species
    across(
      c(
        Fpc,
        Predator.mass.mg,
        Prey.mass.mg,
        Fitted.a,
        Fitted.h,
        size.ratio,
        log.size.ratio
      ),
      ~ {
        if (all(is.na(.x))) {
          NA_real_
        } else {
          mean(.x, na.rm = TRUE)
        }
      }
    ),
    
    ## Keep the first non-missing categorical value for each species
    across(
      c(
        Major.grouping.1,
        Habitat,
        Dim
      ),
      ~ first(.x[!is.na(.x) & .x != ""], default = NA)
    ),
    
    .groups = "drop"
  ) %>%
  rename(mean_fpc = Fpc)

##Because Fpc is so strongly skewed, one extreme study can dominate a species mean, so comparing the mean and median:
fpc_summary <- fpc %>%
  group_by(species) %>%
  summarise(
    n_observations = sum(!is.na(Fpc)),
    mean_Fpc = mean(Fpc, na.rm = TRUE),
    median_Fpc = median(Fpc, na.rm = TRUE),
    min_Fpc = min(Fpc, na.rm = TRUE),
    max_Fpc = max(Fpc, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_Fpc))

View(fpc_summary)


## Calculate one mean trophic-level value per species
tl_mean <- tl %>%
  group_by(species) %>%
  summarise(
    mean_trophic_level = if (all(is.na(tl_mean_analyt))) NA_real_ else mean(tl_mean_analyt, na.rm = TRUE),
    .groups = "drop"
  )

## Combine the datasets, keeping only species found in BOTH
combined_data <- inner_join(
  fpc_mean,
  tl_mean,
  by = "species"
)

## View the combined dataset
View(combined_data)

## Save the combined dataset as a new CSV
write.csv(
  combined_data,
  "combined_fpc_trophic_level.csv",
  row.names = FALSE
)


##Plots
# Fpc by trophic level in forage
ggplot(combined_data, aes(y = mean_fpc, x = mean_trophic_level, color = Habitat)) + 
  geom_point() + 
  geom_smooth(method = lm) + 
  scale_color_manual(values = c("darkseagreen4", "deepskyblue3", "orchid3")) +
  theme_classic()

# log Fpc by trophic level in forage
ggplot(combined_data, aes(y = log(mean_fpc), x = mean_trophic_level, color = Habitat)) + 
  geom_point() + 
  geom_smooth(method = lm) + 
  scale_color_manual(values = c("darkseagreen4", "deepskyblue3", "orchid3")) +
  theme_classic()

# log Fpc by trophic level in forage (as boxplot, easier to interpret)
ggplot(combined_data, aes(y = log(mean_fpc), x = factor(mean_trophic_level), color = Habitat)) + 
  geom_boxplot(show.legend = FALSE) + 
  scale_color_manual(values = c("darkseagreen4", "deepskyblue3", "orchid3")) +
  facet_grid(.~Habitat)


##What taxa is in the data?
## Number of species per habitat
ggplot(combined_data, aes(x = Habitat)) +
  geom_bar() +
  labs(
    x = "Habitat",
    y = "Number of species",
    title = "Number of species represented by habitat"
  ) +
  theme_classic()

##Number of species per major grouping
ggplot(combined_data, aes(x = Major.grouping.1)) +
  geom_bar() +
  labs(
    x = "Major grouping",
    y = "Number of species",
    title = "Number of species represented by major grouping"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )


## Count unique species in each major grouping in the original Fpc dataset
original_group_counts <- fpc %>%
  filter(
    !is.na(species),
    species != "",
    !is.na(Major.grouping.1),
    Major.grouping.1 != ""
  ) %>%
  distinct(species, Major.grouping.1) %>%
  count(
    Major.grouping.1,
    name = "original_species"
  )

## Count unique species in each major grouping in the combined dataset
combined_group_counts <- combined_data %>%
  filter(
    !is.na(species),
    species != "",
    !is.na(Major.grouping.1),
    Major.grouping.1 != ""
  ) %>%
  distinct(species, Major.grouping.1) %>%
  count(
    Major.grouping.1,
    name = "combined_species"
  )

## Combine the counts and calculate coverage
group_coverage <- full_join(
  original_group_counts,
  combined_group_counts,
  by = "Major.grouping.1"
) %>%
  mutate(
    original_species = replace_na(original_species, 0),
    combined_species = replace_na(combined_species, 0),
    
    missing_species = original_species - combined_species,
    
    percent_represented = if_else(
      original_species > 0,
      100 * combined_species / original_species,
      NA_real_
    )
  ) %>%
  arrange(percent_represented)

## View the summary
View(group_coverage)


##Plot original versus combined species counts
##First, reshpae data
group_counts_long <- group_coverage %>%
  select(
    Major.grouping.1,
    original_species,
    combined_species
  ) %>%
  pivot_longer(
    cols = c(original_species, combined_species),
    names_to = "dataset",
    values_to = "number_species"
  ) %>%
  mutate(
    dataset = recode(
      dataset,
      original_species = "Original Fpc dataset",
      combined_species = "Combined dataset"
    )
  )

##Side by side bar plot
ggplot(
  group_counts_long,
  aes(
    x = reorder(Major.grouping.1, number_species),
    y = number_species,
    fill = dataset
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  coord_flip() +
  labs(
    x = "Major grouping",
    y = "Number of unique species",
    fill = "Dataset",
    title = "Species representation by major grouping"
  ) +
  theme_classic()

##Plot percentage 
ggplot(
  group_coverage,
  aes(
    x = reorder(Major.grouping.1, percent_represented),
    y = percent_represented
  )
) +
  geom_col() +
  geom_text(
    aes(
      label = paste0(
        combined_species,
        "/",
        original_species,
        " (",
        round(percent_represented, 1),
        "%)"
      )
    ),
    hjust = -0.05,
    size = 3
  ) +
  coord_flip() +
  scale_y_continuous(
    limits = c(
      0,
      max(group_coverage$percent_represented, na.rm = TRUE) * 1.25
    ),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "Major grouping",
    y = "Percentage of original species represented",
    title = "Coverage of trophic-level data by major grouping"
  ) +
  theme_classic()





## Create master species list with species, major grouping, and habitat only
master_species_list <- fpc %>%
  filter(
    !is.na(species),
    species != ""
  ) %>%
  group_by(species) %>%
  summarise(
    Major.grouping.1 = paste(
      sort(unique(Major.grouping.1[!is.na(Major.grouping.1) &
                                     Major.grouping.1 != ""])),
      collapse = "; "
    ),
    Habitat = paste(
      sort(unique(Habitat[!is.na(Habitat) &
                            Habitat != ""])),
      collapse = "; "
    ),
    .groups = "drop"
  ) %>%
  arrange(species)

View(master_species_list)








##Identify priority groups
priority_groups <- group_coverage %>%
  arrange(desc(missing_species), percent_represented)

View(priority_groups)

##Groups with less than 50% covereage
underrepresented_groups <- group_coverage %>%
  filter(percent_represented < 50) %>%
  arrange(percent_represented)

View(underrepresented_groups)

##Generate the exact species list needing trophic-level data
species_needing_trophic_level <- fpc %>%
  filter(
    !is.na(species),
    species != "",
    !is.na(Major.grouping.1),
    Major.grouping.1 != ""
  ) %>%
  distinct(species, Major.grouping.1) %>%
  anti_join(
    combined_data %>%
      distinct(species),
    by = "species"
  ) %>%
  arrange(Major.grouping.1, species)

View(species_needing_trophic_level)

##count missing species by grouping
species_needing_trophic_level %>%
  count(
    Major.grouping.1,
    name = "species_needing_data",
    sort = TRUE
  )


##Save target list with habitat and major grouping with species
species_needing_trophic_level <- fpc %>%
  filter(
    !is.na(species),
    species != "",
    !is.na(Major.grouping.1),
    Major.grouping.1 != "",
    !is.na(Habitat),
    Habitat != ""
  ) %>%
  distinct(
    species,
    Major.grouping.1,
    Habitat
  ) %>%
  anti_join(
    combined_data %>%
      distinct(species),
    by = "species"
  ) %>%
  arrange(
    Major.grouping.1,
    Habitat,
    species
  )

View(species_needing_trophic_level)

##Save target list as csv
write.csv(
  species_needing_trophic_level,
  "species_needing_trophic_level_data.csv",
  row.names = FALSE
)

##a few species show up in more than one habitat
species_needing_trophic_level %>%
  count(species) %>%
  filter(n > 1)
