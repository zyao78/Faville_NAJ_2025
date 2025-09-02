rm(list=ls())
#####################################
#Load libraries
#####################################
library(vegan)
library(labdsv)
library(MASS)
library(ggfortify)
library(ggplot2)
library(dplyr)
library(ggrepel)


#####################################
#Load Data - CHANGE YOUR WORKING DIRECTORY
#####################################
setwd("C:/Users/Keith/Desktop/AEG2025/Data and code")


#Site by species matrix for fish collected from Fox Creek on the Tallgrass Prairie Preserve
community<-read.csv(file="grasshopper_subset_community.csv", header = TRUE, sep = ",", row.names = c(1))
FM <- read.csv("FM_sub.csv", row.names = 1)  # For CSV files
FV <- read.csv("Faville_plots.csv", row.names = 1)  # For CSV files
FV_subset <- FV[rownames(FM), , drop = FALSE]
FM_full <- read.csv("FM_full.csv", row.names = 1)  # For CSV files


rownames(Faville_elevations_2) <- FV_subset$plot
FV_subset$plot_elevation <- Faville_elevations_2[rownames(Faville_elevations_2), "plot_elevation"]

# Remove the first two columns
Faville_elevations_1 <- Faville_elevations[, -c(1:2)]
Faville_elevations_2 <- Faville_elevations_1[rownames(FM), , drop = FALSE]


#Factors describing the collections, the rows here have to match the rows in the community data
factors<-read.csv(file="grasshopper_subset_factors.csv", header = TRUE, sep = ",", row.names = c(1))
factors<-read.csv(file="Faville_plots.csv", header = TRUE, sep = ",", row.names = c(1))

as.factor (factors$Watershed)
as.factor (factors$Burn)
as.factor (factors$Graze)
as.factor (factors$Year)       

#No subsetting data this time so we can look at all our variables

community_sub <- community

#Take care of species with no occurrence across
#sites. Those can cause problems in the analysis, so they need to be removed.
num_occur_species <- apply(community_sub>0,2, sum) 
num_occur_species

num_occur_species <- apply(FM_full>0,2, sum) 
num_occur_species

community_sub <- FM_full[,num_occur_species>10]
community_sub

#no subsetting factors
factors_sub <- FV_subset

# For all analyses we will sqrt transform the community data; log gives negative numbers 
#that don't work for some functions
community_sqrt<-sqrt(community_sub)
row_sums <- rowSums(community_sqrt)
community_sqrt <- community_sqrt[row_sums > 0, ]

# Run a CA - basically a CCA with no environemtal constraints
ca<-cca(community_sqrt)
summary(ca)

# Produce a full triplot of the ordination


ordiplot(ca, type="p")

# Run a CCA with all environmental variables (this is always a bad idea)
# A period in the model (~ .) tells the analysis to include all variables in the dataset.
base_cca<-cca(community_sqrt ~ factors_sub$Moisture_Mean_averaged + factors_sub$sd_value_averaged_1 + factors_sub$plot_elevation )
factors_sub <- factors_sub[rownames(community_sqrt), , drop = FALSE]
summary(base_cca) # 12% variance explained by constrained (environmental factors), pretty good for ecology

# Look at the variance inflation factors, values > 10 indicate there is redundancy in the model.
vif.cca(base_cca)

#All have low VIFs, all less than 3 ---> include all variable

# Produce a full triplot of the ordination
ordiplot(base_cca, type="t")

#draw a convex hull around sites
fig <- ordiplot(base_cca, type="p")
ordihull(base_cca, factors_sub$Graze, scaling = 2, label = TRUE)  # grazing is the dominant factor (long arrow)

# Perform an overal permutive ANOVA of the CCA
# Note that the order of variables in the model makes a difference here
anova(base_cca)
# Test the significance of each variable in the model
anova(base_cca, by = "terms", perm = 1000)
# Test the significance of each axis
anova(base_cca, by = "axis", perm = 1000)

# Use "step" a variable selection function based on AIC 

# Stepwise selection (forward from an empty model "community ~ 1")
# Variables are not added unless their addition decreases the AIC value
# Rembmer AIC is lower if a variable explains variation in the data, but increases with 
# then number of variables in the model.
step(cca(community_sqrt ~ 1, factors_sub), scope = formula(base_cca))

# ANOVA: tested top models
base_cca<-cca(community_sqrt ~ factors_sub$plot_elevation + factors_sub$Moisture_Mean_averaged, permut=1000, by = "terms")
summary(base_cca)
anova(base_cca, permut=1000, by = "terms")

fig <- ordiplot(base_cca, type="t")
ordihull(base_cca, factors_sub$Graze, scaling = 2, label = TRUE)

# Run an RDA - similar to CCA but assumes linear association of objects
# Run a PCA - ordination with no environemtal constraints
rda<-rda(community_sqrt)
summary(rda)

biplot(rda)

#ggfortify might make a cleaner graphic

autoplot(prcomp(community_sqrt), data = factors_sub, loadings = TRUE, loadings.colour = 'blue',
         loadings.label = TRUE, loadings.label.size = 3)

# Run a RDA with all environmental variables (this is always a bad idea)
# A period in the model (~ .) tells the analysis to include all variables in the dataset.
base_rda<-rda(community_sqrt ~ factors_sub$Graze + factors_sub$Burn + factors_sub$tsb + factors_sub$HQ_spring_ppt + factors_sub$HQ_summer_ppt)
summary(base_rda)

# Look at the variance inflation factors, values > 10 indicate there is redundancy in the model.
vif.cca(base_rda)

#same as before

ordiplot(base_rda, type = "t")

#JUMP TO BOTTOM TO FIND CODE TO MAKE PRETTY RDA PLOT

# Perform an overal permutive ANOVA of the RDA
# Note that the order of variables in the model makes a difference here
anova(base_rda)
# Test the significance of each variable in the model
anova(base_rda, by = "terms", perm = 1000)
# Test the significance of each axis
anova(base_rda, by = "axis", perm = 1000)

# Stepwise selection (forward from an empty model "community ~ 1")
step(rda(community_sqrt ~ 1, factors_sub), scope = formula(base_rda))
# ANOVA: test top model
base_rda<-rda(community_sqrt ~ factors_sub$Graze + factors_sub$Burn + factors_sub$HQ_spring_ppt + factors_sub$HQ_summer_ppt)
summary(base_rda)

anova(base_rda, permut=1000, by = "terms")

fig <- ordiplot(base_rda, type="p")
ordihull(base_rda, factors_sub$Graze, scaling = 2, label = TRUE)

#Constrainted analysis of principal coordinates or distance-based RDA
#Allows you to do direct ordination with any resemblance matrix
#Note that by using the original matrix and specifying "distance = bray" species 
#scores are generated.  Otherwise, must indicate where species scores are.

community.cap <- capscale(community_sqrt ~ factors_sub$Moisture_Mean_averaged + factors_sub$plot_elevation, dist="bray")
summary(community.cap)
plot(community.cap, scaling=2, display=c("sp","lc","cn"))
ordiplot(community.cap, type = "t")

anova (community.cap)

# Stepwise selection (forward from an empty model "community ~ 1")
step(capscale(community_sqrt ~ 1, factors_sub), scope = formula(community.cap))

# ANOVA: tested top model

community.cap <- capscale(community_sqrt ~ factors_sub$Graze +
                            factors_sub$HQ_spring_ppt + factors_sub$HQ_summer_ppt + factors_sub$Burn, dist="bray")
community.cap

fig <- ordiplot(community.cap, type="p")
ordihull(community.cap, factors_sub$Graze, scaling = 2, label = TRUE)
fig <- ordiplot(community.cap, type="p")
ordihull(community.cap, factors_sub$Burn, scaling = 2, label = TRUE)

anova(community.cap)
anova(community.cap, by = "terms", perm = 1000)
anova(community.cap, by = "axis", perm = 1000)



# Custom triplot code provided by Rachel Rusten

# Extract CAP sample scores
site_scores <- as.data.frame(community.cap$CCA$u)
site_scores$Graze <- factors_sub$Graze  # Add grouping info

# Extract CAP species scores
species_scores <- as.data.frame(community.cap$CCA$v)
species_scores$Species <- rownames(species_scores)  # Add species labels

# Extract CAP environmental vectors
env_scores <- as.data.frame(community.cap$CCA$biplot)
env_scores$Variable <- rownames(env_scores)  # Add variable labels

ggplot() +
  # Plot sample points colored by group
  geom_point(data = site_scores, aes(x = CAP1, y = CAP2,  size = 5, alpha = 0.8)) +
  
  # Plot species scores as points, Note, maybe have to remove rare species to make this work best
  geom_text_repel(data = species_scores, aes(x = CAP1, y = CAP2, label = Species), color = "blue", size = 2) +
  
  # Plot environmental vectors (arrows)
  geom_segment(data = env_scores, aes(x = 0, y = 0, xend = CAP1, yend = CAP2), 
               arrow = arrow(length = unit(0.2, "inches")), color = "red") +
  
  # Add environmental variable labels
  geom_text_repel(data = env_scores, aes(x = CAP1, y = CAP2, label = Variable), color = "red", size = 5) 

# export this as metafile, load onto ppt, and ungroup
