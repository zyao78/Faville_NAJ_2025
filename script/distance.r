rm(list=ls())
#####################################
#Load libraries
#####################################
library(vegan)
library(car)
library(labdsv)
library(cluster)

#####################################
#Load Data - CHANGE YOUR WORKING DIRECTORY
#####################################
setwd("C:/Users/Keith/Desktop/AEG2025/Data and code")

#Site by species matrix 
community<-read.csv(file="grasshopper_subset_community.csv", header = TRUE, sep = ",", row.names = c(1))

#Factors describing the collections, the rows here have to match the rows in the community data
factors<-read.csv(file="grasshopper_subset_factors.csv", header = TRUE, sep = ",", row.names = c(1))
as.factor (factors$Watershed)
as.factor (factors$Burn)
as.factor (factors$Graze)
as.factor (factors$Year)                                       

#####################################
# Data Transformations
#####################################

# Can't take log of zero so must add a constant. We use 1 so all values are positive
community_log <- log(community+1)

# Create a presence/absence matrix

community_pa <- as.data.frame(lapply(community, function(x) ifelse(x > 0, 1, 0)))
rownames(community_pa) <- rownames(community)


# Transform by converting all species abundances to percentages
community_profile <- as.data.frame(t(apply(community, 1, function(x) x / sum(x))))

#####################################
# Similarity matrices
# function vegdist - vegan package
# methods- manhattan, euclidean, canberra, bray, 
# kulczynski, jaccard, gower, morisita, horn, 
# mountford, raup , binomial or chao.
#
# function dsvdis - labdsv package
# qualitative methods - steinhaus, sorensen, ochiai 
# quantitative methods - ruzicka (commonly called PSI), bray, 
# roberts, chisqr
#
# function daisy - cluster package
# methods - euclidian, manhattan, gower
#####################################

#Qualitative indices

jaccard <- vegdist(community_pa, method='jaccard')
jaccard

#heatmap of matrix; must first convert to numeric matrix# 
jaccard_m <- as.matrix(jaccard)

#subsetting so heatmap matrix is easy to read, should include 1 and 4 yr burns
jaccard_m_subset <- jaccard_m[1:38, 1:38]

library(pheatmap) # For creating heatmaps

# Generate a heatmap of the Jaccard distance matrix
pheatmap(jaccard_m_subset,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         labels_row = rownames(community_pa), 
         labels_col = rownames(community_pa),
         fontsize_row = 5,                      # Make row labels smaller
         fontsize_col = 5,                      # Make column labels smaller
         color = colorRampPalette(c("white", "blue", "red"))(100),
         main = "Jaccard Distance Heatmap")

sorensen <- dsvdis (community_pa, index='sorensen')
sorensen

# plot some of the similarity indices against each other
plot(jaccard,sorensen)

#transpose matrix to look at patterns of species cooccurrences
community_pa_transpose <- t(community_pa)

#Qualitative indices of species 

jaccard_spp <- vegdist(community_pa_transpose, method='jaccard')
jaccard_spp

#heatmap of matrix; must first convert to numeric matrix# 
jaccard_spp_m <- as.matrix(jaccard_spp)

# Generate a heatmap of the Jaccard distance matrix
pheatmap(jaccard_spp_m,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         fontsize_row = 5,                      # Make row labels smaller
         fontsize_col = 5,                      # Make column labels smaller
         color = colorRampPalette(c("white", "blue", "red"))(100),
         main = "Jaccard Distance Heatmap")

#If you want to make a cool network plot, try qgraph.....
library(qgraph)
jpeg('species_network.jpg', width=1000, height=1000, unit='px')
qgraph(jaccard_spp, layout='spring', vsize=3)
dev.off()

sorensen_spp <- dsvdis (community_pa_transpose, index='sorensen')
sorensen_spp

# plot some of the similarity indices against each other
plot(jaccard_spp,sorensen_spp)


#Quantitative indices

ruzicka <- dsvdis(community, index="ruzicka")
ruzicka

euclidean <- vegdist (community, method='euclidean')
euclidean

euclidean_log <- vegdist (community_log, method='euclidean')
euclidean_log

bray_curt <- vegdist(community,method='bray')
bray_curt

bray_curt_log <- vegdist(community_log,method='bray')
bray_curt_log

# compare transformations and indices
# plot some of the similarity indices against each other
# two very mathematically similar quantitiative indices
summary (bray_curt)
summary (bray_curt_log)
plot (bray_curt,bray_curt_log)
plot(ruzicka,euclidean)

# one quantititative vs one qualitative
plot(bray_curt,jaccard)
     
# look at the distribution of any one of these similarity matrices
hist(jaccard)
hist(bray_curt)

# save a dissimilarity matrix to an csv file, since it's a triangular matrix
# you need to specify the number of rows (it won't hurt to specify more than you
#need). It will be saved as a square matrix with identical upper and lower halves
write.csv(as.matrix(bray_curt),file="bray_curtis.csv")

# subset the data using a factor (year), compute similarity indices for each 
# year and summarize them.
community_grazed <- subset(community, factors$Graze==1)
community_ungrazed <- subset(community, factors$Graze==0)

bray_curt_grazed <- vegdist(community_grazed,method='bray')
bray_curt_ungrazed <- vegdist(community_ungrazed,method='bray')
summary(bray_curt_grazed)
summary(bray_curt_ungrazed)
hist(bray_curt_grazed)
hist(bray_curt_ungrazed)

# Convert distance objects to numeric vectors for plotting
bray_values1 <- as.numeric(bray_curt_grazed)
bray_values2 <- as.numeric(bray_curt_ungrazed)

# Combine data into a single dataframe for comparison
hist_data <- data.frame(
  Distance = c(bray_values1, bray_values2),
  Group = rep(c("Matrix 1", "Matrix 2"), c(length(bray_values1), length(bray_values2)))
)

library(ggplot2)
# Create histograms with ggplot2
ggplot(hist_data, aes(x = Distance, fill = Group)) +
  geom_histogram(position = "identity", alpha = 0.6, bins = 30, color = "black") +
  scale_fill_manual(values = c("Matrix 1" = "blue", "Matrix 2" = "red")) +
  theme_minimal() +
  labs(
    title = "Comparison of Bray-Curtis Distance Histograms",
    x = "Bray-Curtis Distance",
    y = "Frequency",
    fill = "Group"
  )

#HOMEWORK
par(mfrow=c(2,2))
plot(bray_curt,euclidean, pch = 20, col = "red", cex.lab = 2)
plot(bray_curt,euclidean_log, pch = 20, col = "red", cex.lab = 2)
plot(bray_curt_log,euclidean, pch = 20, col = "red", cex.lab = 2)
plot(bray_curt_log,euclidean_log, pch = 20, col = "red", cex.lab = 2)

 