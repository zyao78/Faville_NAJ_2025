rm(list=ls())
#####################################
#Load libraries
#####################################
library(vegan)
library(MASS)
library(labdsv)
#library(ggvegan)
library(mvabund)
library(reshape2)
library(boral)
library(ggplot2)
#####################################
#Load Data - CHANGE YOUR WORKING DIRECTORY
#####################################
setwd("F:/Class/Eco Gradient/hypothesis testing")

#Site by species matrix for fish collected from Fox Creek on the Tallgrass Prairie Preserve
community<-read.csv(file="FM_full.csv", header = TRUE, sep = ",", row.names = c(1))

#Factors describing the collections, the rows here have to match the rows in the community data
factors<-read.csv(file="FV_subset.csv", header = TRUE, sep = ",", row.names = c(1))

attach(factors)
as.factor (Watershed)
as.factor (Burn)
as.factor (Graze)
as.factor (Year)

#remove rare species; but note and advantage is that manyGLM should work for rare species
num_occur_species <- apply(community>0,2, sum) 
num_occur_species
community <- community[,num_occur_species>20]#could try all spp, but it will take longer to run models
head(community)
community <- community[rowSums(community) > 0, ]
factors <- factors[rownames(community),]

#rounding to whole numbers b/c glm neg binomial needs counts
community <- round(community)
#Preprocess community data
hopper.com<-mvabund(community)

#Plot abundance distribution plot
#par(mar=c(2,10,2,2)) # adjusts the margins
#default is to use log transformation log(y/min+1)
boxplot(hopper.com,horizontal = TRUE,las=2, main="Abundance")

#Visualize relationship between mean and variance
meanvar.plot(hopper.com)
plot(hopper.com, as.factor(Graze))
plot(hopper.com, Moisture_Mean_averaged)

#Run model with a negative binomial (default) distribution
mod1 <- manyglm(hopper.com ~ Moisture_Mean_averaged + plot_elevation + sd_value_averaged_1, data=factors)

#Look for change in residuals as a function of linear predictor value
#A wedge shape would suggest you need another distribution
#Differnt species are plotted as different colors
plot(mod1) #no patter suggests fit (e.g, neg binomial) is plausible 


#Predict abundance with model and compare to observed abundance
#If this doesn't converge, it only means at least one of the species didn't have a good fit
mod1_pred <- predict(mod1, type = "response")
MELSPE_predict <- mod1_pred[,"Helianthus.grosseserratus"]
MELSPE_observed <- community$Helianthus.grosseserratus
colors <- c("red", "blue")
plot(MELSPE_observed,MELSPE_predict,
     xlab="Observed abundance ", ylab="Predicted abundance", pch=19)
lines(lowess(MELSPE_observed,MELSPE_predict), col="blue") # lowess line (x,y)
legend("topleft", legend = levels(as.factor(factors$Graze)), 
       col = colors, pch = 19)

#try another species
PHONEB_predict <- mod1_pred[,"PHONEB"]
PHONEB_observed <- community$PHONEB
colors <- c("red", "blue")
plot(PHONEB_observed,PHONEB_predict,
     xlab="Observed abundance ", ylab="Predicted abundance", col = colors[as.factor(factors$Graze)], pch=19)
lines(lowess(PHONEB_observed,PHONEB_predict), col="blue") # lowess line (x,y)
legend("topleft", legend = levels(as.factor(factors$Graze)), 
       col = colors, pch = 19)

#Test the importance of variables in the model, won't run to save time
#Adding p.uni="adjusted" provides post hoc test for all species

results <- anova(mod1, p.uni="adjusted", resamp = "pit.trap", nBoot = 99)
summary(results)


#Extract deviance values and plot for independent variables to see how
#each species responds to the different variables
#log-likelihood ratio statistics are the output
out <- as.data.frame(results$uni.test)
out_t <- as.data.frame(t(out))
attach(out_t)
head(out_t)
out_t <- out_t[,-1]
#Response to grazing
p <-ggplot(data=out_t, aes(x=row.names(out_t), y=Moisture_Mean_averaged)) +       # not the direction. Only looks at the significance of response
  geom_bar(stat="identity")
p + coord_flip()
#Response to burn treatment
p <-ggplot(data=out_t, aes(x=row.names(out_t), y=plot_elevation)) +
  geom_bar(stat="identity")
p + coord_flip()
#Response to spring ppt treatment
p <-ggplot(data=out_t, aes(x=row.names(out_t), y=sd_value_averaged_1        )) +
  geom_bar(stat="identity")
p + coord_flip()
#Response to drought index
p <-ggplot(data=out_t, aes(x=row.names(out_t), y=PDSI_Riley)) +
  geom_bar(stat="identity")
p + coord_flip()

#Compare results to PERMANOVA

community_bray<-vegdist(community, method="bray")
adonis2(community_bray ~ Moisture_Mean_averaged + plot_elevation + sd_value_averaged_1, data=factors, permutations=100,by ="term")

#Plot abundance by grazing treatment to compare

community$Moisture_Mean_averaged <- factors$Moisture_Mean_averaged
head(community)
hopper.long <- melt(community, id.vars=c("Moisture_Mean_averaged"))
head(hopper.long)

ggplot(hopper.long, aes(x=variable, y=sqrt(value))) + 
  geom_boxplot() +
  theme(axis.text.x = element_text(angle = 90))


####Latent variable 
community <- community[,1:26]#get rid of grazing treatment
# Fit a latent variable model with 2 latent variables (ordination axes)
##This model takes a while to run (I adjusted mcmc.control numbers)
###It still take ~ 15 min
lv_model <- boral(y = community,
                  family = "tweedie",   # assumes many zeros and other positive values, not only counts
                  lv.control = list(num.lv = 2),
                  mcmc.control = list(n.burnin = 5000, n.iteration = 10000, n.thin = 10),
                  save.model = TRUE)

lv_scores <- lv_model$lv.mean

# Put into dataframe for plotting
lv_df <- as.data.frame(lv_scores)
colnames(lv_df) <- c("LV1", "LV2")
lv_df$Sample <- 1:nrow(lv_df)

# Plot the ordination
ggplot(lv_df, aes(x = LV1, y = LV2, )) +
  geom_point(size = 3) +
  labs(title = "Latent Variable Ordination",
       x = "Latent Variable 1",
       y = "Latent Variable 2") +
  theme_minimal()

##Compare LV model with PCA using mantel and procrustes analysis
bray_curt <- vegdist(community,method='bray')
pco_community <-pco(bray_curt)  
plot(pco_community)
LV_euclid <- vegdist(lv_scores, method ='euclidean')
PCOA_euclid <- vegdist(pco_community$points, method = 'euclidean')
plot (LV_euclid,PCOA_euclid)
mantel(LV_euclid,PCOA_euclid)

procrust <-procrustes(pco_community$points,lv_scores)
procrust
summary(procrust)
plot(procrust)

#function protest tests the significance of association between configurations
protest (pco_community$points,lv_scores)
