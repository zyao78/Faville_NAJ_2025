rm(list=ls())
#####################################
#Load libraries
#####################################
library(vegan)
library(labdsv)
library(MASS)
library(ggplot2)

#####################################
#Load Data - CHANGE YOUR WORKING DIRECTORY
#####################################
setwd("C:/Users/Keith/Desktop/AEG2025/Data and code")


#Site by species matrix for fish collected from Fox Creek on the Tallgrass Prairie Preserve
community<-read.csv(file="grasshopper_subset_community.csv", header = TRUE, sep = ",", row.names = c(1))

#Factors describing the collections, the rows here have to match the rows in the community data
factors<-read.csv(file="grasshopper_subset_factors.csv", header = TRUE, sep = ",", row.names = c(1))
as.factor (factors$Watershed)
as.factor (factors$Burn)
as.factor (factors$Graze)
as.factor (factors$Year)       

#No subsetting data this time so we can look at all our variables

community_sub <- community

#Take care of species with no occurrence across
#sites. Those can cause problems in the analysis, so they need to be removed.
num_occur_species <- apply(community_F >0,2, sum) 
num_occur_species
community_F <- community_F[,num_occur_species>10]
community_sub

#no subsetting factors
factors_sub <- factors

# For all analyses we will sqrt transform the community data
community_sub<-sqrt(community_sub)

# Do a standard CA, plot samples on first two axes
ca<-cca(community_sub)
ca
ordiplot(ca, type="t")

# A simple CCA with all factors with VIF < 10 as constrainging variables.
base_cca<-cca(community_sub ~ factors_sub$Graze + factors_sub$Burn 
  + factors_sub$tsb + factors_sub$HQ_spring_ppt + factors_sub$HQ_summer_ppt)
summary(base_cca)

anova(base_cca)
anova(base_cca, by = "term", permut = 1000) 
anova(base_cca, by = "axis", perm = 1000)

ordiplot(base_cca, type="t")

# Partial out the effect of Grazing
base_pcca<-cca(community_sub ~ factors_sub$Burn + factors_sub$tsb 
    + factors_sub$HQ_spring_ppt + factors_sub$HQ_summer_ppt + Condition (factors_sub$Graze))
base_pcca
anova(base_pcca)
anova(base_pcca, by = "term", perm = 1000) 
anova(base_pcca, by = "axis", perm = 1000)

ordiplot(base_pcca, type="t")

# Do the same thing with redundancy analysis
base_prda<-rda(community_sub ~ factors_sub$Burn + factors_sub$tsb 
  + factors_sub$HQ_spring_ppt + factors_sub$HQ_summer_ppt + Condition (factors_sub$Graze))
base_prda
anova(base_prda)
anova(base_prda, by = "term", perm = 1000) 
anova(base_prda, by = "axis", perm = 1000)

ordiplot(base_prda, type="t")

#varpart function is likely a better method for partitioning variation based on adjusted R2.  Can do up to 4 sets of variables.  
mod <- varpart(community_sub, ~ factors_sub$HQ_spring_ppt 
  + factors_sub$HQ_summer_ppt, ~ factors_sub$Graze, ~ factors_sub$Burn + factors_sub$tsb) # 2 sets of independent variables

#output provide adjusted R2 for individual models as well as residual models
mod

showvarparts(3)
#venn diagram showing relative contribution of variable sets
plot (mod, digits = 2, Xnames = c('ppt', 'graze', 'burn'), bg = c('lightblue', 'green', 'orange'))

#run rda on burn component to show adjusted r-square
base_rda<-rda(community_sub ~ factors_sub$Burn + factors_sub$tsb)
base_rda

#trying a new package to plot rda

# Enable the r-universe repo
options(repos = c(
  fawda123 = 'https://fawda123.r-universe.dev',
  CRAN = 'https://cloud.r-project.org'))

# Install ggord
install.packages('ggord')

library(ggord)
ggord(base_rda, as.factor(factors_sub$Graze), pt.size = 2, kind = c("se"))  
# this is plotting the 'wa scores', the blue dots are different species.  Needs work!
biplot(base_rda)
