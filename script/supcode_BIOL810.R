Faville$plot <- paste(Faville$Row, Faville$`Plot Number`, sep = "")
names(Faville)[names(Faville) == "Plot Number"] <- "number"
names(Faville)[names(Faville) == "Species ("] <- "number"

Faville$subregion <- NA

for (i in 1:nrow(Faville)) {
  match_index <- which(Faville$plot[i] == Faville_plots$ID)
  
  # Corrected 'if' statement with the closing parenthesis
  if (Faville$plot[i] == Faville_plots$ID[match_index]) {
    # Your code to execute when the condition is true
  }
}

matched_indices <- match(Faville$plot, Faville_plots$ID)

# Copy subregion from Faville_plots to Faville based on matched indices
Faville$subregion <- Faville_plots$subregion[matched_indices]

table(Complete_Faville_plant$plot)
library(dplyr)
library(tidyr)

abundance_conversion <- c("<1" = 1, "1-5" = 2, "6-25" = 4, "26-50" = 6, "51-75" = 8, "76-100" = 10)
df <- Faville_22_plant_data_2_03_23 
df$Species_Abundance_Numeric <- abundance_conversion[df$`Species Abundance`]

community_matrix <- df %>%
  select(Plot, `Species (Scientific)`, Species_Abundance_Numeric) %>%
  pivot_wider(
    names_from = `Species (Scientific)`, 
    values_from = Species_Abundance_Numeric, 
    values_fill = 0  # Use a direct numeric value instead of a list
  )

community_matrix_Faville_ab <- Faville_abundance %>%
  select(`plot`, `Species`,) %>%  # Select relevant columns
  # Assign presence as 1
  distinct() %>%  # Remove duplicates (in case species appear multiple times in the same plot)
  pivot_wider(names_from = `Species`, values_from = Presence, values_fill = 0)  # Convert to wide format


community_matrix_Faville_ab <- dcast(Faville_abundance, Plot ~ Species, value.var = "Species_Abundance_Num", fun.aggregate = sum, fill = 0)

Faville_matrix_count_df <- as.data.frame(Faville_matrix_count)
rownames(Faville_matrix_count_df) <- Faville_matrix_count_df$subregion
Faville_matrix_count_df$subregion <- NULL

library(reshape2)

dcast(df, plot~'Species (Scientific)', length)

colnames(Faville_22_plant_data_2_03_23)[5] <- "Species"
community_matrix_Faville <- community_matrix_Faville[, -1]
rownames(community_matrix_Faville) <- community_matrix$Plot  
FM_sub <- FM_sub[, -1]



# subset to get the top 20 species
df_binary <- community_matrix_Faville > 0
species_counts <- colSums(df_binary)
top_20_species <- names(sort(species_counts, decreasing = TRUE)[1:20])
FM_sub <- community_matrix_Faville[, top_20_species]
rownames(FM_sub) <- FM_sub_1$...1 

write.csv(FM_sub, "FaM_sub.csv")

library(tidyverse)
abundance_conversion <- c("<1" = 1, "1-5" = 2, "6-25" = 4, "26-50" = 6, "51-75" = 8, "76-100" = 10)
df <- Faville_22_plant_data_2_03_23 
df$Species_Abundance_Numeric <- abundance_conversion[df$`Species Abundance`]

df <- df %>%
  mutate(`Species Abundance` = as.character(`Species Abundance`)) %>%
  mutate(Species_Abundance_Numeric = abundance_conversion[`Species Abundance`])
df$Species_Abundance_Numeric[is.na(df$Species_Abundance_Numeric)] <- 0

community_matrix_Faville <- df %>%
  select(Plot, `Species (Scientific)`, Species_Abundance_Numeric) %>%
  group_by(Plot, `Species (Scientific)`) %>%
  summarise(Abundance = sum(Species_Abundance_Numeric, na.rm = TRUE), .groups = 'drop') %>%
  pivot_wider(names_from = `Species (Scientific)`, values_from = Abundance, values_fill = 0)

# Read the CSV file (replace 'FM_sub.csv' with your actual file name)
FM_sub <- read.csv("FaM_sub.csv", row.names = 1)  # Setting first column as row names
FM_full <- read.csv("community_matrix_Faville.csv", row.names = 1)  # Setting first column as row names
write.csv2(community_matrix_Faville, "FM_full.csv")
