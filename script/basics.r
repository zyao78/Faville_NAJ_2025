rm(list=ls())
#####################################
#Load libraries
#####################################
library(vegan)
library(QuantPsyc)
library(car)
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
# View the matrix and some properties
#####################################
# to view something, just enter the name 
head(community, 3)
# dimensions (rows x columns)
dim(community)
# total sum
sum(community)

# column and row names
colnames(community)
rownames(community)

#####################################
#Data Manipulation
#####################################

#log transform community data
#other tranformation methods methods - "hellinger", "chord", "profiles", "chi.square", "log", "square" or "pa"
community_log <- log(community+1)#adds 1 to all values because you can't log zeros
head(community_log,3)

#z-score transformation
community_z <- data.frame(Make.Z(community))
head(community_z, n=3)

plot(community_z$HYPALB,community_log$HYPALB)

#Give proportaions (divides by margin total; Margin 1 = rowlibrary)
community_total<-decostand(community, MARGIN=1, method="total")
head(community_total, n=3)

#transpose matrix
community_transpose <- t(community)
head(community_transpose, n=5)

#attach the dataframes so the program knows where to find the variables within
attach(community)
attach(factors)

#list variable names in each dataframe
names(community)
names(factors)

# You can also search and only display what you want in the same way
# Note where the commas are in the brackets, without those in the right place this doens't work!
# show Sample n20b_16
community[rownames(community)=="n20b_16",]
# show CAMOLI
community[,colnames(community)=="CAMOLI"]

# Use subset function to select sites based on species abundances
# select sites where CAMOLI occured
community_CAMOLI_present<-subset(community,CAMOLI>0)
head(community_CAMOLI_present,10)
# select sites with either CAMOLI or ORPSPE
community_CAMOLIorORPSPE_present<-subset(community,CAMOLI + ORPSPE>0)
head(community_CAMOLIorORPSPE_present, n=10)

#summary abundance and histogram for a given species
summary(HYPALB)
hist(HYPALB)

#summary of a categorical variable
summary(Year)

#min, max and sum
max(HYPALB)
min(HYPALB)
sum(HYPALB)

#get the total abundance by site
sum_abundance <- apply(community,1, sum)
sum_abundance

#get the total abundance by species
species_abundance <- apply(community,2, sum)
species_abundance

#get the mean abundance by species
mean_abundance <- apply(community,2, mean)
mean_abundance

#Get the number of species for each sample
sample_diversity <- apply(community>0,1, sum) 
sample_diversity

#get the number of occurances for each species
num_occur_species <- apply(community>0,2, sum) 
num_occur_species

#plot species abundance by # of occurances
plot(num_occur_species, mean_abundance)

#patterns of co occurence among species
plot(HYPALB,MELBIV)

#sort species by number of occurances, scatterplot matrix of abundance of most abundant species
sorted_abundance<-sort(num_occur_species)
sorted_abundance
scatterplotMatrix(~PHONEB + ORPSPE + MELKEE + MERSPP, reg.line=FALSE, smooth=FALSE, span=0.5, diagonal = 'none', data=community)
#Matrix linking precip and drought index.
scatterplotMatrix(~HQ_spring_ppt + HQ_summer_ppt + PDSI_Riley, reg.line=FALSE, smooth=FALSE, span=0.5, diagonal = 'hist', data=factors)

#simple ANOVA testing for differences among grazing treatments

aov.graze = aov(PHONEB~Graze,data=community_log)  #do the analysis of variance
summary(aov.graze)                                    #show the summary table
print(model.tables(aov.graze,"means"),digits=3)       #report the means and the number of subjects/cell
boxplot(PHONEB~Graze,data=community_log)        #graphical summary appears in graphics window

#simple regression between two varaibles
model1 = lm(PHONEB~tsb)  #simple regression using linear model
summary(model1)   # basic statistical summary
plot (PHONEB~tsb)


