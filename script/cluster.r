rm(list=ls())
#####################################
#Load libraries
#####################################
library(vegan)
library(car)
library(labdsv)
library(cluster)
library(pvclust)

#####################################
#Load Data - CHANGE YOUR WORKING DIRECTORY
#####################################
setwd("C:/Users/Keith/Desktop/AEG2025/Data and code")

#Site by species matrix
#only using 1 year burn treatments for this analysis for simplicity
community<-read.csv(file="grasshopper_subset_community.csv", header = TRUE, sep = ",", row.names = c(1))

#Factors describing the collections, the rows here have to match the rows in the community data
factors<-read.csv(file="grasshopper_subset_factors.csv", header = TRUE, sep = ",", row.names = c(1))
as.factor (factors$Watershed)
as.factor (factors$Burn)
as.factor (factors$Graze)
as.factor (factors$Year)   

#subset data so only included 1 year burn watersheds
#this will keep clutter out of graphs
community_sub <- subset(community, factors$Burn == "1")

# Remove columns (species) where the sum is zero
community_sub <- community_sub[, colSums(community_sub) != 0]

#for nominal data, use function daisy() for distance, use dist() for numeric data.

#####################################
#Run cluster with agnes
#Agnes computes a coefficient, called Agglomerative Coefficient, which measures 
#the clustering structure of the data set. Agglomerative coefficient is defined 
#as follows:  Let d(i) denote the dissimilarity of object i to the first cluster 
#it is merged with, divided by the dissimilarity of the merger in the last step 
#of the algorithm.  The agglomerative coefficient (AC) is defined as the average 
#of all [ 1-d(i)]. 

#####################################
#other methods "single", "complete",  "ward",  "weighted", "flexible"
cluster<-agnes(community_sub, diss=FALSE, metric="euclidian", stand=TRUE, method="average", keep.diss=TRUE)
summary(cluster)
plot(cluster)

#pvclust provides two types of p-values: AU (Approximately Unbiased:Red on graph) p-value and BP (Bootstrap Probabilit: Blue on graphy) value. 
#AU p-value, which is computed by multiscale bootstrap resampling, 
#is a better approximation to unbiased p-value than BP value computed by normal bootstrap resampling.
#Probably want to do at least 1000 reps...I used 100 to speed it up.
#Have to transpose matrix for Q-mode analysis (i.e., among objects), which is weird
#Note imbedded "hclust" function could be used in isolation

#Clustering by sites (Q mode)
community_transpose <- t(community_sub)

cluster.pv <- pvclust(community_transpose, method.hclust="average",method.dist="correlation",nboot=100)
plot(cluster.pv)
pvrect(cluster.pv) #Identifies clusters with high AU p-values > 95%
seplot(cluster.pv) #identify outliers

#Clustering by species (R mode)

species_abundance <- apply(community_transpose,1, sum)
species_abundance

#remove species that have not occurrences in this subset
community_transpose<-community_transpose[species_abundance>0,]
community_transpose

community_t2 <- t(community_transpose)


cluster.pv <- pvclust(community_t2, method.hclust="average",method.dist="correlation",nboot=100)
plot(cluster.pv)
pvrect(cluster.pv, max.only=FALSE) #Identifies clusters with high AU p-values > 95%; max.only=TRUE only returns largest cluster
seplot(cluster.pv)#identify outliers

#The cophenetic distance between two observations that have been clustered is 
#defined to be the intergroup dissimilarity at which the two observations are 
#first combined into a single cluster. 
tree_dist<-cophenetic(cluster)
#produces two plots
plot(tree_dist, cluster$diss)
cor(tree_dist, cluster$diss)

#####################################
#Run cluster with diana (DIvisive ANAlysis Clustering)
#####################################
cluster<-diana(community_sub, diss=FALSE, metric="euclidian", stand=TRUE, keep.diss=TRUE)
summary(cluster)
plot(cluster)

tree_dist<-cophenetic(cluster)
#produces two plots
plot(tree_dist, cluster$diss)
cor(tree_dist, cluster$diss)

#cut tree into 1 - 10 groups; change k= 1:? to change the number of groups
cut_tree<-cutree(cluster,k=1:3)
cut_result <- data.frame(rownames(community_sub),cut_tree)
cut_result

#####################################
#Run cluster with kmeans and pam, specifying 3 cluster result
#I had problems running with rectangular matrix so I'm using distace matrix
###################################

bray_curt <- vegdist(community_sub,method='bray')
bray_curt

cluster_k <- kmeans(bray_curt, 3)
cluster_k

plot(silhouette(cluster_k$cluster,bray_curt))

cluster_pam <- pam (bray_curt, 3, diss = TRUE)
cluster_pam

plot(cluster_pam)

#cascadeKM evaluates different numbers of clusters and evaluates the significance of those
#clusters.  x-axis on comparisons graph represents observation number.

cal_clus <- cascadeKM(bray_curt,2,10, iter = 25, criterion = 'calinski')
cal_clus_plot <- plot(cal_clus)
cal_clus <- cascadeKM(bray_curt,2,10, iter = 25, criterion = 'ssi')
cal_clus_plot <- plot(cal_clus)


# how do the actual sights align with these clusters?
split(rownames(community_sub), cluster_pam$clustering)

# Use a little programming to run through a number of possible k values and determine which is best
# make an array to hold silhouette values
mean_silhouette <- numeric(10)
# run a loop, specifying a different k at each loop, saving the mean silhouette
for (k in 2:10)
mean_silhouette[k] <- pam (bray_curt, k, diss = TRUE) $ silinfo $ avg.width
# get the best value - run with the larges mean silhouette
k.best <- which.max(mean_silhouette)
cat("silhouette-optimal number of clusters:", k.best, "\n")

clus_num = 1:10
plot(clus_num,mean_silhouette)


# since 10 is supposedly the most efficient, run it and look at group membership
cluster<-pam(bray_curt, 10, diss=TRUE)
summary(cluster)
plot(cluster)

#Try again after removing rare species

# Get the total abundance of each species
species_abundance <- apply(community_sub,2, sum)
species_abundance
# a number of them are <10, rare species are problematic so
# delete any species from the matrix with an abundance less than 2
community_subset<-community_sub[,species_abundance>=20]
head(community_subset, 5)

# Try pam with reduced data
bray_curt <- vegdist(community_subset,method='bray')
bray_curt

#clusters.  x-axis on comparisons graph represents observation number.

cal_clus <- cascadeKM(bray_curt,2,10, iter = 25, criterion = 'calinski')
cal_clus_plot <- plot(cal_clus)
cal_clus <- cascadeKM(bray_curt,2,10, iter = 25, criterion = 'ssi')
cal_clus_plot <- plot(cal_clus)

# Use a little programming to run through a number of possible k values and determine which is best
# make an array to hold silhouette values
mean_silhouette <- numeric(10)
# run a loop, specifying a different k at each loop, saving the mean silhouette
for (k in 2:10)
  mean_silhouette[k] <- pam (bray_curt, k, diss = TRUE) $ silinfo $ avg.width
# get the best value - run with the larges mean silhouette
k.best <- which.max(mean_silhouette)
cat("silhouette-optimal number of clusters:", k.best, "\n")

clus_num = 1:10
plot(clus_num,mean_silhouette)#Four is now the optimal cluster

#Plot of silhouette width with sample names to identify outliers
si <- silhouette(cluster)
plot(si)
summary(si)
dotchart(si[,3], labels = rownames(si), xlab = "silhouette width", cex = 0.5)

# Here are some new packages that help visualize the number of clusters
# load required packages
library(factoextra)
library(NbClust)

# Elbow method
fviz_nbclust(community_subset, kmeans, method = "wss") +
  geom_vline(xintercept = 4, linetype = 2) + # add line for better visualisation
  labs(subtitle = "Elbow method") # add subtitle

# Silhouette method
fviz_nbclust(community_subset, kmeans, method = "silhouette") +
  labs(subtitle = "Silhouette method")

# Gap statistic
set.seed(42)
fviz_nbclust(community_subset, kmeans,
             nstart = 25,
             method = "gap_stat",
             nboot = 500
) + # reduce it for lower computation time (but less precise results)
  labs(subtitle = "Gap statistic method")

#consensus method
#This function doen't like if you have more variables than samples
nbclust_out <- NbClust(
  data = community_subset,
  distance = "euclidean",
  min.nc = 2, # minimum number of clusters
  max.nc = 10, # maximum number of clusters
  method = "kmeans" # one of: "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid", "kmeans"
)

# create a dataframe of the optimal number of clusters
nbclust_plot <- data.frame(clusters = nbclust_out$Best.nc[1, ])
# select only indices which select between 2 and 5 clusters
nbclust_plot <- subset(nbclust_plot, clusters >= 2 & clusters <= 9)

# create plot
ggplot(nbclust_plot) +
  aes(x = clusters) +
  geom_histogram(bins = 30L, fill = "#0c4c8a") +
  labs(x = "Number of clusters", y = "Frequency among all indices", title = "Optimal number of clusters") +
  theme_minimal()

