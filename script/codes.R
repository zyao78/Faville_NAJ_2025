library(ggplot2)
library(lattice)
library(agricolae)
library(leaps)
library(car)
library(magrittr)
library(dplyr)
install.packages("mosaic")
install.packages("lubridate")
install.packages("corrplot")
install.packages("photosynthesis")

# left join
GrowingSeasonAveraged <- GrowingSeasonAveraged %>%
  left_join(plant.occurance.by.plot, by = "plot")

# make a new field that shows plot names
Complete_Faville_plant$Row <- as.factor(Complete_Faville_plant$Row)

Complete_Faville_plant$Plot.Number <- as.factor(Complete_Faville_plant$Plot.Number)

Complete_Faville_plant_1 <- Complete_Faville_plant %>% 
  mutate(plot = paste(Row,Plot.Number, sep = ""))

PlantOccurence1$Plot <- paste(PlantOccurence1$Row, PlantOccurence1$`Plot.Number`, sep="")

# histogram
ggplot(GrowingSeasonAveraged, aes(x = Moisture_Mean_averaged)) +
  geom_histogram() +
  labs(title = "plot elevations",
       x = "Soil Moisture",
       y = "",) 

# calculate plot means and sd

JulyMeanM <- JulyData %>%
  group_by(plot) %>%
  summarize(Moisture_mean = mean(Moisture.content..ppt.m3.m3.))
  
sd_values_averaged <- growingseasonData %>%
  group_by(plot) %>%
  summarize(sd_value_averaged = sd(Moisture.content..ppt.m3.m3.))

GrowingSeasonMoist <- GrowingSeasonMoist %>%
   left_join(Faville_elevations, by = "plot") 

JulyMeanM_withAnt <- JulyMeanM %>%
  left_join(Ant_locations, by = "plot")
  
# export as csv

write.csv(FavillePlantOcc, "HN_analysis.csv", row.names = FALSE)

#barchart (values over bar), ranking high to low
ggplot(GrowingSeasonAveraged, aes(x = reorder(plot, -Moisture_Mean_averaged), y = Moisture_Mean_averaged)) +
  geom_bar(stat="identity")  +
  labs(title = " plot level soil moisture content (growing season means)",
       x = "plot",
       y = "soil moisture content (‰ m3/m3)") +
  scale_x_discrete(guide = guide_axis(n.dodge = 2)) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, margin = margin(t = 10, b = 10)))

#barchart
ggplot(subset_data4, aes(x = plot, y = sd_value_averaged)) +
  geom_bar(stat="identity")  +
  labs(title = " plot level SD (growing season) ",
       x = "plot",
       y = "standard deviation") +

  theme(axis.text.x = element_text(angle = 90, hjust = 1, margin = margin(t = 10, b = 10)))

#make chart wider
ggsave(plot1, width = 10, height = 4, units = "in")

# subset dataframe
subset_data1 <- GrowingSeasonAveraged[1:45, ]
subset_data2 <- GrowingSeasonAveraged[46:90, ]
subset_data3 <- GrowingSeasonAveraged[91:135, ]
subset_data4 <- GrowingSeasonAveraged[136:180, ]
#ant mound


means <- aggregate(Moisture_Mean_averaged ~ Antmound_within_2m, data = GrowingSeasonAveraged, FUN = mean)

ggplot(data = means, aes(x = Antmound_within_2m, y = Moisture_Mean_averaged, fill = Antmound_within_2m)) +
  geom_bar(stat = "identity") +
  labs(x = "Near an Ant mound (Y/N)", y = "Moisture") +
  theme_minimal()

ant <- aov(Moisture_Mean_averaged ~ Antmound_within_2m, data = GrowingSeasonAveraged)
summary(ant)

#merge dataframes verticallym keep common cols only
fast.rbind <- function(...,method=c("fill","common"),value=NA){
  if("fill"==method[1]) {
    fun1 <- function(x,y,value=NA){
      x[setdiff(colnames(y),colnames(x))] <- value
      
      y[setdiff(colnames(x),colnames(y))] <- value
      
      return(rbind(x,y))
    }
  }
  
  if("common"==method[1]) {
    fun1 <- function(x,y,value=NULL){
      common_cols <- intersect(colnames(x), colnames(y))
      return(rbind(x[, common_cols,drop=F],y[, common_cols,drop=F]))
    }
  }
  return(Reduce(function(x,y){fun1(x=x,y=y,value=value)},list(...)))
}

Allmeasurements <- fast.rbind(aug,July,June,May,method="common")

#change column names
colnames(Faville_elevations)[2] <- "plot"

#favstats
favstats(~Moisture_mean_May, data=GrowingSeasonAveraged)

# making scatterplot
reg<-lm(formula = Moisture_mean~most.recent.prec,  
        data=Faville_prec)
summary(reg)

coeff<-coefficients(reg)           
intercept<-coeff[1] 
slope<- coeff[2]



ggplot(Faville_prec, aes(x = prec.in.last.10.days , y = Moisture_mean)) +
  geom_point(stat="identity")  +
  geom_abline(intercept = intercept, slope = slope,color="green",  
              linetype="solid", size=1.5)
  labs(title = " plot level soil moisture content (growing season means)",
       x = "flow accumulation",
       y = "soil moisture content (‰ m3/m3)") 
  
ggplot(Faville_prec, aes(x = most.recent.prec , y = Moisture_mean)) +
    geom_point(stat="identity")  +
  labs(title = " average soil moisture ~ sd",
       x = "most recent precipitation",
       y = "soil moisture content (‰ m3/m3), monthly averages") 

#extract month and year from dates
prec_63to93$month <- month(ymd(prec_63to93$DATE))
prec_63to93$year <- year(ymd(prec_63to93$DATE))

GS_2023$month <- as.factor(GS_2023$month)
annual_cum_prec_63$year <- as.factor(annual_cum_prec_63$year)

# make field that shows Julian Dates
Prec2023$JulianDate <- yday(Prec2023$V3)

# summarize yearly cum prec, include Null values

annual_cum_prec_63 <- prec_63to93 %>%
  group_by(year) %>%
  summarize(annual_precipitation_cumulative = sum(PRCP,na.rm=TRUE))

  

annual_cum_prec <-annual_cum_prec[-c(12), ]



ggplot(annual_cum_prec_30years, aes(x = year, y = annual_precipitation_cumulative)) +
  geom_bar(stat="identity") +
  labs(title = "Annual cumulative precipitation from 1993 to 2023",
       x = "Year",
       y = "Annual cumulative precipitation (inches)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 8)) +
  geom_text(aes(label = annual_precipitation_cumulative), position = position_dodge(width = 1), vjust = -0.6, color = "blue",size = 2.5) +
  scale_x_discrete(breaks = annual_cum_prec_30years$year)+
  scale_y_continuous(limits=c(0, 60))

# subset growing seasons and then calculate annual GS prec
prec_63to93$month <- as.numeric(as.character(prec_63to93$month))

Prec_2023 <- last30yearsprec %>% filter(year == "2023")


GS_prec_last30years_M <- GS_prec_93to23_MY %>%
  group_by(month) %>%
  summarize(mean_growingseason_monthly_prec = mean(annual_precipitation_cumulative,na.rm=TRUE))

ggplot(GS_2023, aes(x = month, y = annual_precipitation_cumulative)) +
  geom_bar(stat="identity") +
  labs(title = "monthly cumulative precipitation in 2023",
       x = "month",
       y = "monthly cumulative precipitation (inches)") +
  theme(axis.text.x = element_text(angle = 0, hjust = 1,size = 8)) +
  geom_text(aes(label = annual_precipitation_cumulative), position = position_dodge(width = 1), vjust = -0.6, color = "blue",size = 2.5) +
  scale_x_discrete(breaks = GS_2023$month)
  

#calculate monthly cum prec in a year 
Prec_2005 <- last30yearsprec %>% filter(year == "2005")

Prec_2005 <- Prec_2005 %>%
  group_by(month) %>%
  summarize(monthly_prec = sum(PRCP,na.rm=TRUE))

Prec_2005$month <- as.factor(Prec_2005$month)

ggplot(Prec_2005, aes(x = month, y = monthly_prec)) +
  geom_bar(stat="identity") +
  labs(title = "monthly cumulative precipitation in 2005",
       x = "month",
       y = "monthly cumulative precipitation (inches)") +
  theme(axis.text.x = element_text(angle = 0, hjust = 1,size = 8)) +
  geom_text(aes(label = monthly_prec), position = position_dodge(width = 1), vjust = -0.6, color = "blue",size = 2.5) +
  scale_x_discrete(breaks = Prec_2005$month)

# hydrological niche test
populus <- aggregate(Moisture_Mean_averaged ~ P.tremuloides, data = GrowingSeasonAveraged, FUN = mean)

ggplot(data = populus, aes(x = P.tremuloides, y = Moisture_Mean_averaged, fill = P.tremuloides)) +
  geom_bar(stat = "identity") +
  labs(x = "Presence of Populus tremuloides", y = "Moisture") +
  geom_text(aes(label = Moisture_Mean_averaged), position = position_dodge(width = 1), vjust = -0.6, color = "black",size = 2.5) +
  theme_minimal()

aov_result <- aov(Moisture_Mean_averaged ~ P.tremuloides, data = GrowingSeasonAveraged)

summary(aov_result)

t.test(Moisture_Mean_averaged~P.tremuloides, data = GrowingSeasonAveraged,paired = F)

FavillePlantOcc <- FavillePlantOcc %>%
  left_join(phalaris_arundinacea_presence, by = "plot")

Hydroindices <- Allmeasurements %>%
  group_by(plot) %>%
  summarize(Moisture_min = min(Moisture_mean), Moisture_max = max(Moisture_mean), Moisture_range = max(Moisture_mean)-min(Moisture_mean))

ggplot(FavillePlantOcc, aes(x = Moisture_range)) + 
       geom_histogram() + 
       ggtitle("Histogram of Moisture Mean Averaged") +
       xlab("Moisture Mean Averaged") + 
       ylab("Frequency")

FavillePlantOcc$log_min <- log(FavillePlantOcc$Moisture_min)

t.test(Moisture_min~Phalaris.arundinacea, data = FavillePlantOcc,paired = F)

install.packages("boot")
library(boot)

# plot covariates
cor_matrix <- cor(cormatrix)
corrplot(cor_matrix, method = "circle")




#finding daily precipitation peaks
Prec2023 <- Prec2023 %>%
     mutate(peak_precipitation = prec_mm > 12.7)

ggplot(Prec2023, aes(x = Julian_Date, y = prec_mm)) +
  geom_line() +  
  geom_text(aes(label = label), na.rm = TRUE, vjust = -0.5, check_overlap = TRUE) +  
  labs(x = "Julian Date", y = "Precipitation", title = "Daily Precipitation Over the Year") +
  theme_minimal()

Prec2023 <- Prec2023 %>%
  mutate(GS = Julian_Date >= 121 & Julian_Date <= 243)

ggplot(Prec2023, aes(x = Julian_Date, y = prec_mm)) +
  geom_line(aes(color = GS)) +  # Group by GS so only same GS values are connected
  geom_text(aes(label = label), vjust = -0.5, check_overlap = TRUE, na.rm = TRUE) +
  scale_color_manual(values = c("TRUE" = "green", "FALSE" = "black")) +
  labs(x = "Julian Date", y = "Precipitation", title = "Daily Precipitation Over the Year", color = "Growing Season") +
  theme_minimal()

ggplot(Prec2023, aes(x = Julian_Date, y = prec_mm, color = GS)) +
  geom_line() +  # Draw the line and color by GS
  geom_text(aes(label = prec_mm), vjust = -0.5, check_overlap = TRUE, na.rm = TRUE) +  # Add peak labels
  scale_color_manual(values = c("TRUE" = "green", "FALSE" = "black")) +  # Specify colors for GS
  labs(x = "Julian Date", y = "Precipitation", title = "Daily Precipitation Over the Year", color = "Growing Season") +
  theme_minimal() +
  guides(color = guide_legend(override.aes = list(color = c("black", "green"))))

ggplot(Prec2023, aes(x = Julian_Date, y = prec_mm,color = GS)) +
  geom_line() +  # Draw the line and color by GS
  geom_text(data = subset(Prec2023, peak_precipitation == TRUE), aes(label = prec_mm), vjust = -0.5, check_overlap = TRUE, na.rm = TRUE) +  # Add labels only where peak_precipitation is TRUE
  scale_color_manual(values = c("TRUE" = "green", "FALSE" = "black")) +  # Specify colors for GS
  labs(x = "Julian Date", y = "Precipitation", title = "Daily Precipitation Over the Year", color = "Growing Season") +
  theme_minimal() 




# bootstrapping (compared Y/N)
# Define the bootstrap statistic function
# This function computes the difference in mean moisture levels between two groups
bootstrap_statistic <- function(data, indices) {
  with_sample <- data_with_phalaris[sample(nrow(data_with_phalaris), replace = TRUE), ]
  without_sample <- data_without_phalaris[sample(nrow(data_without_phalaris), replace = TRUE), ]
  
  mean_difference <- mean(with_sample$Moisture_Mean_averaged) - mean(without_sample$Moisture_Mean_averaged)
  return(mean_difference)
}

# Perform the bootstrap
bootstrap_results <- boot(data = FavillePlantOcc, statistic = bootstrap_statistic, R = 1000)

# Calculate and print the 95% confidence interval for the difference in means
boot.ci(bootstrap_results, type = "bca")

# bootstrapping (random resample of N)
# Load necessary library
library(boot)

observed_MM <- mean(FavillePlantOcc[FavillePlantOcc$`Andropogon.gerardi` == "Y",]$Moisture_range)

random_sampling_function <- function(data, indices) {
  sampled_data <- data[sample(1:nrow(data), 65, replace = FALSE), ]
  mean(sampled_data$Moisture_range)
}
set.seed(123)

random_MM_distribution <- replicate(10000, random_sampling_function(FavillePlantOcc, NULL))
extreme_lower <- sum(random_MM_distribution <= observed_MM) / length(random_MM_distribution)
extreme_upper <- sum(random_MM_distribution >= observed_MM) / length(random_MM_distribution)

p_value <- 2 * min(extreme_lower, extreme_upper)
print(p_value)



# t test Presence vs absence 
t.test(sd_value_averaged~Andropogon.gerardi, data = FavillePlantOcc,paired = F)



#favstats comparing Y/N
favstats(~Moisture_Mean_averaged, data=FavillePlantOcc, groups=Andropogon.gerardi)


#bwplot, showing average soil moisture over the landscape
data_long <- GrowingSeasonAveraged %>%
  select(plot, Moisture_mean_May, Moisture_mean_June, Moisture_mean_July, Moisture_mean_Aug) %>%
  pivot_longer(cols = starts_with("Moisture_mean"), names_to = "Month", values_to = "Moisture") %>%
  mutate(Month = gsub("Moisture_mean_", "", Month))

ggplot(data_long, aes(x = Month, y = Moisture)) +
  geom_boxplot() +
  stat_summary(fun = mean, geom = "point", fill = "red") + 
  geom_text(data = min_max_values, aes(x = Month, y = min_val - 10, label = paste("Min:", round(min_val, 2), "‰")), color = "blue") +
  geom_text(data = min_max_values, aes(x = Month, y = max_val + 10, label = paste("Max:", round(max_val, 2), "‰")), color = "blue") +
  geom_text(data = mean_values, aes(x = Month, y = mean_val, label = paste("mean:", round(mean_val, 1), "‰")), color = "black")
  labs(title = "mean soil moisture across all plots", x = "Month", y = "soil moisture (‰)")

min_max_values <- data_long %>%
  group_by(Month) %>%
  summarise(min_val = min(Moisture, na.rm = TRUE), max_val = max(Moisture, na.rm = TRUE))

mean_values <- data_long %>%
  group_by(Month) %>%
  summarise(mean_val = mean(Moisture, na.rm = TRUE))

# try to convert inches into mm

install.packages("officer")
library(officer)
library(stringr)

# Load the document
doc_path <- "path_to_your_file/thesis_draft_3.docx"
doc <- read_docx(doc_path)

# convert inches to mm

annual_cum_prec_63 <- annual_cum_prec_63 %>%
  mutate(prec_mm = annual_precipitation_cumulative * 25.4)

