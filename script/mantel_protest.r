rm(list=ls())
#####################################
#Load libraries
#####################################
library(cluster)
library(vegan)
library(labdsv)

#####################################
#Load Data - CHANGE YOUR WORKING DIRECTORY
#####################################
setwd("F:/Class/Eco Gradient/matrix comparison")

community_F <- read.csv("F:/Class/Eco Gradient/matrix comparison/FM_full.csv", row.names = c(1))
factors_F <- read.csv("F:/Class/Eco Gradient/matrix comparison/FV_subset.csv", row.names = c(1))
community_F_transpose <- t(community_F)
num_occur_species <- apply(community_F >0,2, sum) 
num_occur_species
community_F <- community_F[,num_occur_species>10]
"F:\Class\Eco Gradient\matrix comparison"
#Site by species matrix for fish collected from the Big Blue River basin
community<-read.csv(file="Texoma_fish.csv", header = TRUE, sep = ",", row.names = c(1))
head(community)

#Factors describing the collections, the rows here have to match the rows in the community data
factors<-read.csv(file="Texoma_env.csv", header = TRUE, sep = ",", row.names = c(1))
head(factors)

#Distance matrix representing the geographic distance between sites
distance<-read.csv(file="Texoma_dist.csv", header = TRUE, sep = ",", row.names = c(1))

distance<-as.dist(distance)
distance

#####################################
# Data Transformations
#####################################

#log+1 transform our community data
community <- log(community+1)       
community_F <- log(community_F+1)       

#Use Bray Curtis similarity to represent community similarity among sites
bray_curt <- vegdist(community,method='bray')
bray_curt 

bray_curt <- vegdist(community_F,method='bray')
bray_curt 
#Run PCA to capture variation in habitat among sites and then calculate Euclidean
#distance among sites in PCA space to get resemblance
factors_F[,colnames(factors_F)%in% c("Moisture_mean_May", "Moisture_mean_June","Moisture_mean_July", "Moisture_mean_Aug", "
                                     Moisture_Mean_averaged","sd_value_May","sd_value_June","sd_value_July","sd_value_Aug",
                                     "sd_value_averaged_1","plot_elevation")]

factors_F <- factors_F[, colnames(factors_F) %in% c(
  "Moisture_mean_May", "Moisture_mean_June", "Moisture_mean_July", "Moisture_mean_Aug",
  "Moisture_Mean_averaged", "sd_value_May", "sd_value_June", "sd_value_July",
  "sd_value_Aug", "sd_value_averaged_1", "plot_elevation"
)]

prin_comp<-prcomp(factors, scale=TRUE)
prin_comp<-prcomp(factors_F, scale=TRUE)


summary(prin_comp)
prin_comp
biplot(prin_comp)
pca_euclidean <- vegdist (prin_comp$x, method='euclidean')
pca_euclidean

#plot relationship of "unfolded" distance/similarity matrices
plot(bray_curt,distance)      # bray-curtis: community similarity,   pca_euclidean: similarity in habitat (environments)
plot (bray_curt,pca_euclidean)
plot (pca_euclidean,distance)
plot(distance,bray_curt)

#mantel test to evaluate significance of the above relationships
#add method = "spearman" to perform rank correlations
mantel(bray_curt,distance)
mantel(bray_curt, pca_euclidean, na.rm = TRUE)
# mantel r: correlation coefficients
mantel (bray_curt,pca_euclidean)
mantel (pca_euclidean,distance) 

# Compute Mantel correlogram with cutoff, Pearson statistic
fish.correlog <- mantel.correlog(bray_curt, XY=distance, cutoff=FALSE, nperm=499)
summary(fish.correlog)
fish.correlog   
plot(fish.correlog)

#partial mantel test using distance matrix as covariate
mantel.partial (bray_curt,pca_euclidean,distance)
mantel.partial (bray_curt,distance,pca_euclidean)#does distance matter?

#Procrustes rotates a configuration to maximum similarity with another configuration
community <- community[rowSums(community) > 0, ]
factors <- factors[rownames(community),]

community_F_no_na <- na.omit(community_F)  # replace with your actual data name
bray_curt_2 <- vegdist(community_F_filtered, method = "bray")

pco_community <-pco(bray_curt_2)  
plot(pco_community)

#compare community data with habitat data
prin_comp_matched <- prin_comp$x[rownames(pco_community$points), 1:2]
procrust <- procrustes(pco_community$points, prin_comp_matched)

procrust <-procrustes(pco_community$points,prin_comp$x[,1:2])   # grabbing the first 2 axes 
procrust
summary(procrust)
plot(procrust)
plot(procrust, kind=2)
residuals(procrust)

#function protest tests the significance of association between configurations
protest (pco_community$points,prin_comp_matched[,1:2])

#compare habitat data with distances....should be stronger relationship
pco_dist <-pco(distance)
plot(pco_dist)
procrust <-procrustes(pco_dist$points,prin_comp$x[,1:2])
procrust
summary(procrust)
plot(procrust)
plot(procrust, kind=2)
residuals(procrust)

#function protest tests the significance of association between configurations
protest (pco_dist$points,prin_comp$x[,1:2], permutations = how(nperm = 999))

