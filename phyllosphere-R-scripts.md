`##################
#Alpha diversity
##############################################################
# title: "Alpha diversity in R - qiime2 output"
# author: "ANSC595"
# date: "March 16, 2021"
##############################################################

#The first step is very important. You need to set your working 
#directory. Just like in unix we have to `cd` to where our data is, the 
#same thing is true for R.
##############################################

#So where `~/Desktop/ANSC595/moving-pictures` is in the code below, you 
#need to enter the path to where you saved the tutorial or your data.

rm(list = ls())


setwd("C:/Users/Andresito/OneDrive - Universidad Nacional de Colombia/Documentos/Grad classes/SPRING 2024/ANSC 51600/Assignments/Nature-paper-project")
list.files()


# core-metrics-results/evenness_vector.qza (alpha diversity)
# core-metrics-results/faith_pd_vector.qza (alpha diversity)
# core-metrics-results/observed_features_vector.qza (alpha diversity)
# core-metrics-results/shannon_vector.qza (alpha diversity)
# sample-metadata.tsv (metadata)


# Data manipulation
## Load Packages

library(tidyverse)
library(qiime2R)
library(ggpubr)
library(ggplot2)

##Load Data
# In the code, the text before = is what the file will be called in R. 
# Make this short but unique as this is how you will tell R to use this 
# file in later commands.

# header: tells R that the first row is column names, not data
# row.names: tells R that the first column is row names, not data
# sep: tells R that the data are tab-delimited. 
# If you had a comma-delimited file, you would us sep=","

# Load data

meta<-read_q2metadata("metadata.txt")
str(meta)

#Renaming column names, not necessary in my porject case
#colnames(meta)[3] <- "body.site"
#colnames(meta)[8] <- "reported.antibiotic.usage"
#colnames(meta)[9] <- "days.since.experiment.start"
str(meta)
colnames(meta)[1] <- "sample-id"


evenness = read_qza("core-metrics-results/evenness_vector.qza")
evenness<-evenness$data %>% rownames_to_column("sample-id") # this moves the sample names to a new column that matches the metadata and allows them to be merged

observed_features = read_qza("core-metrics-results/observed_features_vector.qza")
observed_features<-observed_features$data %>% rownames_to_column("sample-id") # this moves the sample names to a new column that matches the metadata and allows them to be merged

shannon = read_qza("core-metrics-results/shannon_vector.qza")
shannon<-shannon$data %>% rownames_to_column("sample-id") # this moves the sample names to a new column that matches the metadata and allows them to be merged

faith_pd = read_qza("core-metrics-results/faith_pd_vector.qza")
faith_pd<-faith_pd$data %>% rownames_to_column("sample-id") # this moves the sample names to a new column that matches the metadata and allows them to be merged\

chao1 = read_qza("core-metrics-results/chao1_vector.qza")
chao1<-chao1$data %>% rownames_to_column("sample-id") # this moves the sample names to a new column that matches the metadata and allows them to be merged\


colnames(faith_pd)[1] <- "number"
colnames(faith_pd)[2] <- "sample-id"
colnames(faith_pd)[3] <- "faith_pd"
faith_pd <- faith_pd[, -1]

## Clean up the data
# You can look at your data by clicking on it in the upper-right 
# quadrant "Environment"

# You always need to check the data types in your tables to make 
# sure they are what you want. We will now change some data types 
# in the meta now

str(meta)
#observed_features$observed_features_num <- lapply(observed_features$observed_features, as.numeric)
#observed_features$observed_features <- as.numeric(observed_features$observed_features)
str(observed_features)



###Alpha Diversity tables
# These tables will be merged for convenience and added to the 
# metadata table as the original tutorial was organized.

alpha_diversity = merge(x=faith_pd, y=evenness, by.x = "sample-id", by.y = "sample-id")
alpha_diversity = merge(alpha_diversity, observed_features, by.x = "sample-id", by.y = "sample-id")
alpha_diversity = merge(alpha_diversity, shannon, by.x = "sample-id", by.y = "sample-id")

meta = merge(meta, alpha_diversity, by.x = "sample-id", by.y = "sample-id")
row.names(meta) <- meta$`sample-id`
#meta = meta[,-1]
str(meta)


#Alpha-diversity
# Alpha-diversity is within sample diversity. It is how many 
# different species (OTUs) are in each sample (richness) and how 
# evenly they are distributed (evenness), which together are diversity. 
# Each sample has one value for each metric.


##Explore alpha metrics
# Now we will start to look at our data. We will first start with 
# alpha-diversity and richness. 
#
# You want the data to be roughly normal so that you can run ANOVA 
# or t-tests. If it is not normally distributed, you will need to 
# consider if you should normalize the data or usenon-parametric 
# tests such as Kruskal-Wallis.

# Here, we see that none of the data are normally distributed, 
# with the exception of "Shannon".


#Plots
hist(meta$shannon_entropy, main="Shannon diversity", xlab="", breaks=10)
hist(meta$faith_pd, main="Faith phylogenetic diversity", xlab="", breaks=10)
hist(meta$pielou_e, main="Evenness", xlab="", breaks=10)
hist(as.numeric(meta$observed_features), main="Observed Features", xlab="", breaks=10)

#Plots the qq-plot for residuals. This ggqqplot in R is based in the library ggpubr
par(mfrow = c(2, 2))
ggqqplot(meta$shannon_entropy, title = "Shannon")
ggqqplot(meta$faith_pd, title = "Faith PD")
ggqqplot(meta$pielou_e, title = "Evenness")
ggqqplot(meta$observed_features, title = "Observed Features")


# To test for normalcy statistically, we can run the Shapiro-Wilk 
# test of normality.

shapiro.test(meta$shannon) #Normal
shapiro.test(meta$faith_pd) #Not normal
shapiro.test(meta$pielou_evenness) #Not normal
shapiro.test(meta$observed_features) #Not normal

# The null hypothesis of these tests is that “sample distribution 
# is normal”. If the test is significant, the distribution is non-normal.

# We see that, as expected from the graphs, shannon  
# is normally distributed.

meta <- mutate(meta, `sqrt faith_pd` = sqrt(`faith_pd`+0.5))
meta <- mutate(meta, `sqrt pielou_evenness` = sqrt(`pielou_evenness`+0.5))
meta <- mutate(meta, `sqrt observed_features` = sqrt(`observed_features`+0.5))


shapiro.test(meta$'sqrt faith_pd')
shapiro.test(meta$'sqrt pielou_evenness')
shapiro.test(meta$'sqrt observed_features') 


#Overall, for alpha-diversity:

# ANOVA, t-test, or general linear models with the normal distribution 
# are used when the data is roughly normal. Transforming the data to 
# achieve a normal distribution could also be completed.
#
# Kruskal-Wallis, Wilcoxon rank sum test, or general linear models 
# with another distribution are used when the data is not normal or if 
# the n is low, like less than 30.

# Our main variables of interest are

# host: tomato, pepper, bean
# neighbor: tomato,pepper, bean, none 
# harvest: 1, 2, 3

## Categorical variables
# Now that we know which tests can be used, let's run them. 

## Normally distributed metrics

# Since it's the closest to normalcy, we will use **Evenness** as an 
#example. First, we will test body site, which is a categorical variable 
# with more than 2 levels. Thus, we run ANOVA. If age were only two 
# levels, we could run a t-test

# Does Host impact the Shannon alpha diversity of the microbiota?

#Run the ANOVA and save it as an object
aov.shannon.host = aov(shannon_entropy ~ Host, data=meta)
#Call for the summary of that ANOVA, which will include P-values
summary(aov.shannon.host)

#To do all the pairwise comparisons between groups and correct for multiple comparisons, we run Tukey's honest significance test of our ANOVA.

TukeyHSD(aov.shannon.host)

# We clearly see that the shannon hosts are not different. 
# When we plot the data, we see that evenness decreases in the gut 
# compared to palms.


kruskal.test(pielou_evenness ~ Host, data = meta)
kruskal.test(faith_pd ~ Host, data = meta)
kruskal.test(observed_features ~ Host, data = meta)

levels(meta$Host)
#Re-order the groups because the default is alphabetical order
meta$Host.ord = factor(meta$Host, c("Bean", "Pepper", "Tomato", "D ExtractionControl" , " "))
levels(meta$Host.ord)

#Plot host
myColors <- c("red", "blue", "green", "orange")
par(mfrow = c(2, 2))
boxplot(pielou_evenness ~ Host.ord, data=meta, ylab="Peilou evenness" , col=myColors)
boxplot(faith_pd ~ Host.ord, data=meta, ylab="Faith pd", col=myColors)
boxplot(observed_features~ Host.ord, data=meta, ylab="Observed features", col=myColors)
boxplot(shannon_entropy ~ Host.ord, data=meta, ylab="Shannon Index", col=myColors)


#Neighbor

metad_filtered <- subset(meta, Neighbor != " ")



aov.shannon.neighbor = aov(shannon_entropy ~ Neighbor, data=metad_filtered)
summary(aov.shannon.neighbor)

TukeyHSD(aov.shannon.neighbor)

kruskal.test(pielou_evenness ~ Neighbor, data = metad_filtered)
pairwise.wilcox.test(metad_filtered$pielou_evenness, metad_filtered$Neighbor, p.adjust.method="BH")

kruskal.test(faith_pd ~ Neighbor, data = metad_filtered)
pairwise.wilcox.test(metad_filtered$faith_pd, metad_filtered$Neighbor, p.adjust.method="BH")

kruskal.test(observed_features ~ Neighbor, data = metad_filtered)
pairwise.wilcox.test(metad_filtered$observed_features, metad_filtered$Neighbor, p.adjust.method="BH")


levels(metad_filtered$Neighbor.ord)
metad_filtered$Neighbor.ord = factor(metad_filtered$Host, c("Bean", "Pepper", "Tomato", "NoNeighbor"))
levels(metad_filtered$Neighbor.ord)


boxplot(pielou_evenness ~ Neighbor, data=metad_filtered, ylab="Peilou evenness", col=myColors)
boxplot(faith_pd ~ Neighbor, data=metad_filtered, ylab="Faith pd", col=myColors)
boxplot(observed_features~ Neighbor, data=metad_filtered, ylab="Observed features", col=myColors)
boxplot(shannon_entropy ~ Neighbor, data=metad_filtered, ylab="Shannon Index", col=myColors)


#Harvest
meta_filtered <- subset(meta, Harvest != " ")

aov.shannon.harvest = aov(shannon_entropy ~ Harvest, data=meta_filtered)
summary(aov.shannon.harvest)

TukeyHSD(aov.shannon.harvest)

kruskal.test(pielou_evenness ~ Harvest, data = meta_filtered)
pairwise.wilcox.test(meta$pielou_evenness, meta$Harvest, p.adjust.method="BH")


kruskal.test(faith_pd ~ Harvest, data = meta_filtered)
pairwise.wilcox.test(meta$faith_pd, meta$Harvest, p.adjust.method="BH")

kruskal.test(observed_features ~ Harvest, data = meta_filtered)
pairwise.wilcox.test(meta_filtered$observed_features, meta_filtered$Harvest, p.adjust.method="BH")


levels(meta$Harvest)
meta$Harvest.ord = factor(meta$Harvest, c("1", "2", "3", " "))
levels(meta$Harvest.ord)

par(mfrow = c(2, 2))
boxplot(pielou_evenness ~ Harvest.ord, data=meta, ylab="Peilou evenness", col=myColors)
boxplot(faith_pd ~ Harvest.ord, data=meta, ylab="Faith pd", col=myColors)
boxplot(observed_features~ Harvest.ord, data=meta, ylab="Observed features", col=myColors)
boxplot(shannon_entropy ~ Harvest.ord, data=meta, ylab="Shannon Index", col=myColors)




##################################
#Beta diversity 


rm(list = ls())
#Install the packages, IF YOU NEED TO :)
install.packages("tidyverse")
install.packages("vegan")
install.packages("devtools")
library(devtools)
devtools::install_github("jbisanz/qiime2R")

#Load the packages. Everyone needs to do this.
library(tidyverse)
library(vegan)
library(qiime2R)


##############################################
#Set UP
#
#These are the things that  we need from Qiime:
#
#sample-metadata.tsv
#core-metrics-results/bray_curtis_pcoa_results.qza
#core-metrics-results/weighted_unifrac_pcoa_results.qza
#core-metrics-results/rarefied_table.qza
#rooted-tree.qza
#taxonomy.qza
#core-metrics-results/evenness_vector.qza
#core-metrics-results/faith_pd_vector.qza
#core-metrics-results/observed_otus_vector.qza
#core-metrics-results/shannon_vector.qza
#
# These files are already in the ANSC516-repo
##############################################

getwd()
###Set your working directory path/to/ANSC516/ANSC-repo/ANSC516/data/moving-pictures
setwd("C:/Users/Andresito/OneDrive - Universidad Nacional de Colombia/Documentos/Grad classes/SPRING 2024/ANSC 51600/Assignments/Nature-paper-project")

list.files()

if(!dir.exists("output"))
  dir.create("output")

#How to load a file into R
metadata <- read.delim("metadata.txt", sep = "\t", header = T, quote = "", stringsAsFactors = F)
#metadata2[1,]
#metadata2[,1]
# When subsetting, the first number is the row and after the comma is the column
#metadata2 <- metadata2[-1,]

#Now the qiime2R method
#metadata<-read_q2metadata("sample-metadata.tsv")
#str(metadata)
#levels(metadata$`body-site`)
#colnames(metadata)[3] <- "body.site"
#colnames(metadata)[8] <- "reported.antibiotic.usage"
#colnames(metadata)[9] <- "days.since.experiment.start"
#str(metadata)

metadata <- metadata[-1, ]
row.names(metadata) <- metadata[,1]
row.names(metadata) <- metadata$sample.id
#colnames(metadata)[1] <- "sample-id"


#metadata <- metadata[,-1]
row.names(metadata)

bc_PCoA<-read_qza("core-metrics-results/bray_curtis_pcoa_results.qza")
wUF_PCoA <- read_qza("core-metrics-results/weighted_unifrac_pcoa_results.qza")
jaccard_PCoA <- read_qza("core-metrics-results/jaccard_pcoa_results.qza")
UwUF_PCoA <- read_qza("core-metrics-results/unweighted_unifrac_pcoa_results.qza")

colors <- c("Orange", "Purple", "Red", "Blue", "Green")
# Now we are going to make our code a little more re-usable
my_column <- "Harvest"
#my_column <- "Neighbor"



metadata_filtered <- subset(metadata, Harvest != " ")
#metadata_filtered <- subset(metadata_filtered, Host != "D ExtractionControl")

#metadata_filtered <- subset(metadata, Neighbor != " ")

bc_meta <- bc_PCoA$data$Vectors %>%
  select(SampleID, PC1, PC2, PC3) %>%
  inner_join(metadata_filtered, by = c("SampleID" = "sample.id"))

centroids <- aggregate(cbind(PC1,PC2)~get(my_column),bc_meta,mean)
colnames(centroids)[1] <- "Harvest"

ggplot(bc_meta, aes(x=PC1, y=PC2, color=get(my_column))) +
  geom_point() + #alpha controls transparency and helps when points are overlapping
  geom_point(data=centroids, size = 3) +
  theme_q2r() +
  stat_ellipse(level = 0.95, type = "t") +
  xlab(paste0("PC1 (", round(100*bc_PCoA$data$ProportionExplained[1], digits = 2), "%)")) +
  ylab(paste0("PC2 (", round(100*bc_PCoA$data$ProportionExplained[2], digits = 2), "%)")) +
  scale_color_manual(values=colors, name = my_column)+labs(title = "Bray Curtis PCoA")

#########
##  Pairwise adonis function

pairwise.adonis2 <- function(x, data, strata = NULL, nperm=999, ... ) {
  
  #describe parent call function 
  ststri <- ifelse(is.null(strata),'Null',strata)
  fostri <- as.character(x)
  #list to store results
  
  #copy model formula
  x1 <- x
  # extract left hand side of formula
  lhs <- x1[[2]]
  # extract factors on right hand side of formula 
  rhs <- x1[[3]]
  # create model.frame matrix  
  x1[[2]] <- NULL   
  rhs.frame <- model.frame(x1, data, drop.unused.levels = TRUE) 
  
  # create unique pairwise combination of factors 
  co <- combn(unique(as.character(rhs.frame[,1])),2)
  
  # create names vector   
  nameres <- c('parent_call')
  for (elem in 1:ncol(co)){
    nameres <- c(nameres,paste(co[1,elem],co[2,elem],sep='_vs_'))
  }
  #create results list  
  res <- vector(mode="list", length=length(nameres))
  names(res) <- nameres
  
  #add parent call to res 
  res['parent_call'] <- list(paste(fostri[2],fostri[1],fostri[3],', strata =',ststri, ', permutations',nperm ))
  
  
  #start iteration trough pairwise combination of factors  
  for(elem in 1:ncol(co)){
    
    #reduce model elements  
    if(inherits(eval(lhs),'dist')){	
      xred <- as.dist(as.matrix(eval(lhs))[rhs.frame[,1] %in% c(co[1,elem],co[2,elem]),
                                           rhs.frame[,1] %in% c(co[1,elem],co[2,elem])])
    }else{
      xred <- eval(lhs)[rhs.frame[,1] %in% c(co[1,elem],co[2,elem]),]
    }
    
    mdat1 <-  data[rhs.frame[,1] %in% c(co[1,elem],co[2,elem]),] 
    
    # redefine formula
    if(length(rhs) == 1){
      xnew <- as.formula(paste('xred',as.character(rhs),sep='~'))	
    }else{
      xnew <- as.formula(paste('xred' , 
                               paste(rhs[-1],collapse= as.character(rhs[1])),
                               sep='~'))}
    
    #pass new formula to adonis
    if(is.null(strata)){
      ad <- adonis2(xnew,data=mdat1, ... )
    }else{
      perm <- how(nperm = nperm)
      setBlocks(perm) <- with(mdat1, mdat1[,ststri])
      ad <- adonis2(xnew,data=mdat1,permutations = perm, ... )}
    
    res[nameres[elem+1]] <- list(ad[1:5])
  }
  #names(res) <- names  
  class(res) <- c("pwadstrata", "list")
  return(res)
} 


#PERMANOVA BC
str(metadata_sub)
metadata_sub$Harvest <- as.factor(metadata_sub$Harvest)
bc_dist_mat<-read_qza("core-metrics-results/braycurtis_distance_matrix.qza")
bc_dm <- as.matrix(bc_dist_mat$data) 
rownames(bc_dm) == metadata$sample.id ## all these values need to be "TRUE"
metadata_sub <- metadata[match(rownames(bc_dm),metadata$sample.id),]
rownames(bc_dm) == metadata_sub$sample.id ## all these values need to be "TRUE"

#Host
PERMANOVA_out <- adonis2(bc_dm ~ Host, data = metadata_sub)

write.table(PERMANOVA_out,"output/Host_Adonis_overall.csv",sep=",", row.names = TRUE) 

Host_Pair <- pairwise.adonis2(bc_dm ~ Host, data = metadata_sub)
write.table(Host_Pair,"output/Host_bc_Adonis_pairwise.csv",sep=",", row.names = TRUE) 

#Neighbor
PERMANOVA_out <- adonis2(bc_dm ~ Neighbor, data = metadata_sub)

write.table(PERMANOVA_out,"output/Neighbor_bc_Adonis_overall.csv",sep=",", row.names = TRUE) 

Neighbor_Pair <- pairwise.adonis2(bc_dm ~ Neighbor, data = metadata_sub)
write.table(Neighbor_Pair,"output/Neighbor_bc_Adonis_pairwise.csv",sep=",", row.names = TRUE) 

#Harvest
PERMANOVA_out <- adonis2(bc_dm ~ Harvest, data = metadata_sub)

write.table(PERMANOVA_out,"output/Harvest_bc_Adonis_overall.csv",sep=",", row.names = TRUE) 

Harvest_Pair <- pairwise.adonis2(bc_dm ~ Harvest, data = metadata_sub)
write.table(Harvest_Pair,"output/Harvest_bc_Adonis_pairwise.csv",sep=",", row.names = TRUE) 

#######Jaccard

levels(metadata_sub$Harvest)

jaccard_meta <- jaccard_PCoA$data$Vectors %>%
  select(SampleID, PC1, PC2, PC3) %>%
  inner_join(metadata_filtered, by = c("SampleID" = "sample.id"))

centroids <- aggregate(cbind(PC1,PC2)~get(my_column),jaccard_meta,mean)
colnames(centroids)[1] <- "Harvest"

ggplot(jaccard_meta, aes(x=PC1, y=PC2, color=get(my_column))) +
  geom_point() + #alpha controls transparency and helps when points are overlapping
  geom_point(data=centroids, size = 3) +
  theme_q2r() +
  stat_ellipse(level = 0.95, type = "t") +
  xlab(paste0("PC1 (", round(100*bc_PCoA$data$ProportionExplained[1], digits = 2), "%)")) +
  ylab(paste0("PC2 (", round(100*bc_PCoA$data$ProportionExplained[2], digits = 2), "%)")) +
  scale_color_manual(values=colors, name = my_column)+labs(title = "Jaccard PCoA")


#PERMANOVA HOST JACCARD
jaccard_dist_mat<-read_qza("core-metrics-results/jaccard_distance_matrix.qza")
jaccard_dm <- as.matrix(jaccard_dist_mat$data) 
rownames(jaccard_dm) == metadata$sample.id ## all these values need to be "TRUE"
metadata_sub <- metadata[match(rownames(jaccard_dm),metadata$sample.id),]
rownames(jaccard_dm) == metadata_sub$sample.id ## all these values need to be "TRUE"

#Host
PERMANOVA_out <- adonis2(jaccard_dm ~ Host, data = metadata_sub)

write.table(PERMANOVA_out,"output/Host_Jaccard_Adonis_overall.csv",sep=",", row.names = TRUE) 

Host_Pair <- pairwise.adonis2(jaccard_dm ~ Host, data = metadata_sub)
write.table(Host_Pair,"output/Host_jaccard_Adonis_pairwise.csv",sep=",", row.names = TRUE) 

#Neighbor
PERMANOVA_out <- adonis2(jaccard_dm ~ Neighbor, data = metadata_sub)

write.table(PERMANOVA_out,"output/Neighbor_Jaccard_Adonis_overall.csv",sep=",", row.names = TRUE) 

Neighbor_Pair <- pairwise.adonis2(jaccard_dm ~ Neighbor, data = metadata_sub)
write.table(Neighbor_Pair,"output/Neighbor_jaccard_Adonis_pairwise.csv",sep=",", row.names = TRUE)

#Harvest
PERMANOVA_out <- adonis2(jaccard_dm ~ Harvest, data = metadata_sub)

write.table(PERMANOVA_out,"output/Harvest_Jaccard_Adonis_overall.csv",sep=",", row.names = TRUE) 

Neighbor_Pair <- pairwise.adonis2(jaccard_dm ~ Harvest, data = metadata_sub)
write.table(Harvest_Pair,"output/Harvest_jaccard_Adonis_pairwise.csv",sep=",", row.names = TRUE)


#WEIGHTED UNIFRAC
wUF_meta <- wUF_PCoA$data$Vectors %>%
  select(SampleID, PC1, PC2, PC3) %>%
  inner_join(metadata_filtered, by = c("SampleID" = "sample.id"))

centroids <- aggregate(cbind(PC1,PC2)~get(my_column),wUF_meta,mean)
colnames(centroids)[1] <- "Harvest"

ggplot(wUF_meta, aes(x=PC1, y=PC2, color=get(my_column))) +
  geom_point() + #alpha controls transparency and helps when points are overlapping
  geom_point(data=centroids, size = 3) +
  theme_q2r() +
  stat_ellipse(level = 0.95, type = "t") +
  xlab(paste0("PC1 (", round(100*bc_PCoA$data$ProportionExplained[1], digits = 2), "%)")) +
  ylab(paste0("PC2 (", round(100*bc_PCoA$data$ProportionExplained[2], digits = 2), "%)")) +
  scale_color_manual(values=colors, name = my_column)+labs(title = "Weighted Unifrac PCoA")

#PERMANOVA

# WuF
wuf_dist_mat<-read_qza("core-metrics-results/weighted_unifrac_distance_matrix.qza")
wuf_dm <- as.matrix(wuf_dist_mat$data) 
rownames(wuf_dm) == metadata$sample.id ## all these values need to be "TRUE"
metadata_sub <- metadata[match(rownames(wuf_dm),metadata$sample.id),]
rownames(wuf_dm) == metadata_sub$sample.id ## all these values need to be "TRUE"

#Host
PERMANOVA_out <- adonis2(wuf_dm ~ Host, data = metadata_sub)

write.table(PERMANOVA_out,"output/Host_wuf_Adonis_overall.csv",sep=",", row.names = TRUE) 

Host_Pair <- pairwise.adonis2(wuf_dm ~ Host, data = metadata_sub)
write.table(Host_Pair,"output/Host_wuf_Adonis_pairwise.csv",sep=",", row.names = TRUE) 

#Neighbor WuF
PERMANOVA_out <- adonis2(wuf_dm ~ Neighbor, data = metadata_sub)
write.table(PERMANOVA_out,"output/Neighbor_wuf_Adonis_overall.csv",sep=",", row.names = TRUE) 

Neighbor_Pair <- pairwise.adonis2(wuf_dm ~ Neighbor, data = metadata_sub)
write.table(Neighbor_Pair,"output/Neighbor_wuf_Adonis_pairwise.csv",sep=",", row.names = TRUE) 

#Harvest WuF
PERMANOVA_out <- adonis2(wuf_dm ~ Harvest, data = metadata_sub)
write.table(PERMANOVA_out,"output/Harvest_wuf_Adonis_overall.csv",sep=",", row.names = TRUE) 

Harvest_Pair <- pairwise.adonis2(wuf_dm ~ Harvest, data = metadata_sub)
write.table(Harvest_Pair,"output/Harvest_wuf_Adonis_pairwise.csv",sep=",", row.names = TRUE) 



#PERMANOVA UNWEIGH

UwUF_meta <- UwUF_PCoA$data$Vectors %>%
  select(SampleID, PC1, PC2, PC3) %>%
  inner_join(metadata_filtered, by = c("SampleID" = "sample.id"))


centroids <- aggregate(cbind(PC1,PC2)~get(my_column),UwUF_meta,mean)
#colnames(centroids)[1] <- "Host"
colnames(centroids)[1] <- "Harvest"


ggplot(UwUF_meta, aes(x=PC1, y=PC2, color=get(my_column))) +
  geom_point() + #alpha controls transparency and helps when points are overlapping
  geom_point(data=centroids, size = 3) +
  theme_q2r() +
  stat_ellipse(level = 0.95, type = "t") +
  xlab(paste0("PC1 (", round(100*bc_PCoA$data$ProportionExplained[1], digits = 2), "%)")) +
  ylab(paste0("PC2 (", round(100*bc_PCoA$data$ProportionExplained[2], digits = 2), "%)")) +
  scale_color_manual(values=colors, name = my_column)+labs(title = "Unweighted Unifrac PCoA")

# UWUF
UWUF_dist_mat<-read_qza("core-metrics-results/unweighted_unifrac_distance_matrix.qza")
UWUF_dm <- as.matrix(UWUF_dist_mat$data) 
rownames(UWUF_dm) == metadata$sample.id ## all these values need to be "TRUE"
metadata_sub <- metadata[match(rownames(UWUF_dm),metadata$sample.id),]
rownames(UWUF_dm) == metadata_sub$sample.id ## all these values need to be "TRUE"

#Host
PERMANOVA_out <- adonis2(UWUF_dm ~ Host, data = metadata_sub)

write.table(PERMANOVA_out,"output/Host_uwuf_Adonis_overall.csv",sep=",", row.names = TRUE) 

Host_Pair <- pairwise.adonis2(UWUF_dm ~ Host, data = metadata_sub)
write.table(Host_Pair,"output/Host_uwuf_Adonis_pairwise.csv",sep=",", row.names = TRUE) 

#Neighbor
PERMANOVA_out <- adonis2(UWUF_dm ~ Neighbor, data = metadata_sub)

write.table(PERMANOVA_out,"output/Neighbor_uwuf_Adonis_overall.csv",sep=",", row.names = TRUE) 

Neighbor_Pair <- pairwise.adonis2(UWUF_dm ~ Neighbor, data = metadata_sub)
write.table(Neighbor_Pair,"output/Neighbor_uwuf_Adonis_pairwise.csv",sep=",", row.names = TRUE) 

#Harvest
PERMANOVA_out <- adonis2(UWUF_dm ~ Harvest, data = metadata_sub)

write.table(PERMANOVA_out,"output/Harvest_uwuf_Adonis_overall.csv",sep=",", row.names = TRUE) 

Harvest_Pair <- pairwise.adonis2(UWUF_dm ~ Harvest, data = metadata_sub)
write.table(Harvest_Pair,"output/Harvest_uwuf_Adonis_pairwise.csv",sep=",", row.names = TRUE)

######################################################################
########################Taxonomy##################################


## This script goes through making a taxa bar plot and then running
## DESeq2 to find differentially abundant ASVs


# for help installing phyloseq, see this website
# https://bioconductor.org/packages/release/bioc/html/phyloseq.html

# to install phyloseq:
# if (!requireNamespace("BiocManager", quietly = TRUE))
# install.packages("BiocManager")
#BiocManager::install("phyloseq")

rm(list=ls())

#to install DESeq2
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2")

rm(list=ls())

library(qiime2R)
library(phyloseq)
library(zoo)
library(tidyverse)
library(DESeq2)

##############################################
#Set UP
#
#These are the things that  we need from Qiime:
#
#sample-metadata.tsv
#core-metrics-results/rarefied_table.qza
#rooted-tree.qza
#taxonomy.qza
##############################################

setwd('C:/Users/Andresito/OneDrive - Universidad Nacional de Colombia/Documentos/Grad classes/SPRING 2024/ANSC 51600/Assignments/Nature-paper-project')
list.files()

if(!dir.exists("output/taxa"))
  dir.create("output/taxa")

##Qiime2r method of reading in the taxonomy files
#taxonomy<-read_qza("taxonomy.qza")
#head(taxonomy$data)
#tax.clean<-parse_taxonomy(taxonomy$data)

##Qiime2R method of creating a phyloseq object
physeq <- qza_to_phyloseq(
  features="core-metrics-results/rarefied_table.qza",
  tree="rooted-tree.qza",
  taxonomy = "taxonomy.qza",
  metadata = "metadata.txt"
)

asv_table <- data.frame(otu_table(physeq), check.names = F)
metadata <- data.frame(sample_data(physeq), check.names = F)
taxonomy <- data.frame(tax_table(physeq), check.names = F)

#Clean up metadata, slightly

levels(metadata$Neighbor)
metadata_neighbor_filtered <- subset(metadata, Neighbor != " ")
#metadata_host_filtered <- subset(metadata_host_filtered, Host != "D ExtractionControl")
metadata_neighbor_filtered$Neighbor.ord = factor(metadata_neighbor_filtered$Neighbor, c("NoNeighbor", "Bean", "Pepper", "Tomato"))
levels(metadata_neighbor_filtered$Neighbor.ord)

#Clean up taxonomy
head(taxonomy)
tax.clean <- taxonomy

#All this is OK except that in future use of the taxonomy table, 
#these ASVs designated as NA will be ignored because they are not classified. 
#Why are ASVs not classified? Its because there is not a close enough 
#match in the database. Just because there is not a good match in 
#the database does not mean they don’t exist, so I wanted to make 
#sure this data was not lost. So in my new code, from lines 200 – 224 
#I make it so that ASVs that are unclassified at any level are 
#classified as the lowest taxonomic level for which there is a 
#classification.


tax.clean[is.na(tax.clean)] <- ""
for (i in 1:nrow(tax.clean)){
  if (tax.clean[i,2] == ""){
    kingdom <- paste("uncl_", tax.clean[i,1], sep = "")
    tax.clean[i, 2:7] <- kingdom
  } else if (tax.clean[i,3] == ""){
    phylum <- paste("uncl_", tax.clean[i,2], sep = "")
    tax.clean[i, 3:7] <- phylum
  } else if (tax.clean[i,4] == ""){
    class <- paste("uncl_", tax.clean[i,3], sep = "")
    tax.clean[i, 4:7] <- class
  } else if (tax.clean[i,5] == ""){
    order <- paste("uncl_", tax.clean[i,4], sep = "")
    tax.clean[i, 5:7] <- order
  } else if (tax.clean[i,6] == ""){
    family <- paste("uncl_", tax.clean[i,5], sep = "")
    tax.clean[i, 6:7] <- family
  } else if (tax.clean[i,7] == ""){
    tax.clean$Species[i] <- paste("uncl_",tax.clean$Genus[i], sep = "_")
  }
}



#################################################################
##Taxa barplot
#################################################################


#Assign our edited and formatted tables as variables to be feed into phyloseq
OTU.physeq = otu_table(as.matrix(asv_table), taxa_are_rows=TRUE)
tax.physeq = tax_table(as.matrix(tax.clean))    
meta.physeq = sample_data(metadata_neighbor_filtered)

#We then merge these into an object of class phyloseq.
physeq_bar_plot = phyloseq(OTU.physeq, tax.physeq, meta.physeq)


# Set colors for plotting
my_colors <- c(
  '#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c',
  '#fdbf6f','#ff7f00','#cab2d6','#6a3d9a','#ffff99','#b15928', 
  "#CBD588", "#5F7FC7", "orange","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248", 
  "#8569D5", "#5E738F","#D1A33D", "#8A7C64", "#599861", "gray", "black"
)

#If you want different taxonomic level, find and replace the taxonomic level listed here
my_level <- c("Phylum", "Family", "Order", "Genus")
my_column <- "Harvest"  #this is the metadata column that we will use in the taxa barplot

rm(taxa.summary)

abund_filter <- 0.05  # Our abundance threshold
#ml ="Genus"

for(ml in my_level){
  print(ml)
  
  taxa.summary <- physeq_bar_plot %>%
    tax_glom(taxrank = ml, NArm = FALSE) %>%  # agglomerate at `ml` level
    transform_sample_counts(function(x) {x/sum(x)} ) %>% # Transform to rel. abundance
    psmelt()  %>%                               # Melt to long format
    group_by(get(my_column), get(ml)) %>%
    summarise(Abundance.average=mean(Abundance)) 
  taxa.summary <- as.data.frame(taxa.summary)
  colnames(taxa.summary)[1] <- my_column
  colnames(taxa.summary)[2] <- ml
  
  physeq.taxa.max <- taxa.summary %>% 
    group_by(get(ml)) %>%
    summarise(overall.max=max(Abundance.average))
  
  physeq.taxa.max <- as.data.frame(physeq.taxa.max)
  colnames(physeq.taxa.max)[1] <- ml
  
  # merging the phyla means with the metadata #
  physeq_meta <- merge(taxa.summary, physeq.taxa.max)
  
  
  physeq_meta_filtered <- filter(physeq_meta, overall.max>abund_filter)
  #str(physeq_meta_filtered)
  
  physeq_meta_filtered$Harvest = factor(physeq_meta_filtered$Harvest, c("1", "2", "3"))
  
  # Plot 
  ggplot(physeq_meta_filtered, aes(x = get(my_column), y = Abundance.average, fill = get(ml))) + 
    #facet_grid(.~LitterTreatment) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = my_colors) +
    # Remove x axis title
    #theme(axis.title.x = element_blank()) + 
    ylim(c(0,1)) +
    guides(fill = guide_legend(reverse = F, keywidth = .5, keyheight = .5, ncol = 1)) +
    theme(legend.text=element_text(size=8)) +
    #theme(legend.position="bottom") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    theme(legend.title = element_blank()) +
    ylab("Relative Abundance") +
    xlab(my_column) +
    ggtitle(paste0(ml, " (>", abund_filter * 100,"%) in at least 1 sample")) 
  ggsave(paste0("output/taxa/", ml, "BarPlot_", my_column, ".png"), height = 5, width = 4)
}

#################################################################
###Differential Abundance with DESeq2
#################################################################


#Adapted from https://joey711.github.io/phyloseq-extensions/DESeq2.html

#First load DESeq2.
#If you need help  with DESeq2 install, see this website
# https://bioconductor.org/packages/release/bioc/html/DESeq2.html

#To use DESeq, we need no zeros in our OTU table. So we will edit the table by multiplying by 2 and + 1

#First get the OTU table from physeq
physeq_otu_table <- data.frame(otu_table(physeq), check.names = FALSE)

OTU.clean2 <- physeq_otu_table + 1


#Now make the phyloseq object:


OTU.physeq = otu_table(as.matrix(OTU.clean2), taxa_are_rows=TRUE)



#We then merge these into an object of class phyloseq.


physeq_deseq = phyloseq(OTU.physeq, tax.physeq, meta.physeq)

#The following two lines actually do all the complicated DESeq2 work. The function phyloseq_to_deseq2 converts your phyloseq-format microbiome data into a DESeqDataSet with dispersions estimated, using the experimental design formula, also shown (the ~body.site term). The DESeq function does the rest of the testing, in this case with default testing framework, but you can actually use alternatives.


diagdds = phyloseq_to_deseq2(physeq_deseq, ~ Host)
diagdds = DESeq(diagdds, test="Wald", fitType="parametric")
#the test type of "Wald" tests for significance of coefficients in a Negative Binomial GLM. This is generally a pretty good assumption for sequencing experiments. This was designed with RNA-seq in mind, but also pretty good for 16S sequencing.


###Investigate test results table

#The following results function call creates a table of the results of the tests. Very fast. The hard work was already stored with the rest of the DESeq2-related data in our latest version of the diagdds object (see above). I then order by the adjusted p-value, removing the entries with an NA value. The rest of this example is just formatting the results table with taxonomic information for nice(ish) display in the HTML output.

#Contrast: this argument specifies what comparison to extract from the object to build a results table. There are exactly three elements:

#  1. the name of a factor in the design formula, 
#  2. the name of the numerator level for the fold change, and 
#  3. the name of the denominator level for the fold change (simplest case)

alpha = 0.05


run_deseq2 <- function(my_factor, x, y){
  
  my_contrast <- c(my_factor, x, y)
  res = results(diagdds, contrast = my_contrast, cooksCutoff = FALSE)
  
  sigtab = res[which(res$padj < alpha), ]
  sigtab = cbind(as(sigtab, "data.frame"), as(tax_table(physeq_deseq)[rownames(sigtab), ], "matrix"))
  
  
  #  ###Volcano Plot
  
  #  with(res, plot(log2FoldChange, -log10(padj), pch=20, main="Volcano plot", xlim=c(-15,15)))
  
  # Add colored points: blue if padj<0.01, red if log2FC>1 and padj<0.05)
  #  with(subset(res, padj<.01 ), points(log2FoldChange, -log10(pvalue), pch=20, col="blue"))
  #  with(subset(res, padj<.01 & abs(log2FoldChange)>2), points(log2FoldChange, -log10(pvalue), pch=20, col="red"))
  
  
  #Let's look at the OTUs that were significantly different between the two treatment groups. The following makes a nice ggplot2 summary of the results.
  
  
  theme_set(theme_bw())
  scale_fill_discrete <- function(palname = "Set1", ...) {
    scale_fill_brewer(palette = palname, ...)
  }
  # Genus order
  x = tapply(sigtab$log2FoldChange, sigtab$Genus, function(x) max(x))
  x = sort(x, TRUE)
  sigtab$Genus = factor(as.character(sigtab$Genus), levels=names(x))
  DESeq_fig = ggplot(sigtab, aes(x=Genus, y = log2FoldChange, color=Phylum)) + 
    geom_point(size=3) + 
    ylab(paste0("(", my_contrast[2], "/", my_contrast[3], ")\n", "log2FoldChange")) +
    scale_color_manual(values = my_colors[c(4,6,8,10,12,14,16,18,20)]) +
    #ylim(0,8) +
    geom_text(color="black", x=length(unique(sigtab$Genus))-1, y=max(sigtab$log2FoldChange)-1, label=my_contrast[2], show_guide = F) +
    geom_text(color="black", x=3, y=min(sigtab$log2FoldChange)+1, label=my_contrast[3], show_guide = F) +
    theme(axis.text.x = element_text(angle = -90, hjust = 0, vjust=0.5))
  
  ggsave(paste0("output/taxa/DESeq2-", my_contrast[2], "-", my_contrast[3], ".png"), DESeq_fig, height = 5, width = 10)
}


run_deseq2("Host", "Tomato", "Pepper")
run_deseq2("Host", "Tomato", "Bean")
run_deseq2("Host", "Bean", "Pepper")


#####################Taxonomy neighbor################################

## This script goes through making a taxa bar plot and then running
## DESeq2 to find differentially abundant ASVs


# for help installing phyloseq, see this website
# https://bioconductor.org/packages/release/bioc/html/phyloseq.html

# to install phyloseq:
# if (!requireNamespace("BiocManager", quietly = TRUE))
# install.packages("BiocManager")
#BiocManager::install("phyloseq")

#to install DESeq2
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2")

rm(list=ls())

library(qiime2R)
library(phyloseq)
library(zoo)
library(tidyverse)
library(DESeq2)

##############################################
#Set UP
#
#These are the things that  we need from Qiime:
#
#sample-metadata.tsv
#core-metrics-results/rarefied_table.qza
#rooted-tree.qza
#taxonomy.qza
##############################################

setwd('C:/Users/Andresito/OneDrive - Universidad Nacional de Colombia/Documentos/Grad classes/SPRING 2024/ANSC 51600/Assignments/Nature-paper-project')
list.files()

if(!dir.exists("output/taxa"))
  dir.create("output/taxa")

##Qiime2r method of reading in the taxonomy files
#taxonomy<-read_qza("taxonomy.qza")
#head(taxonomy$data)
#tax.clean<-parse_taxonomy(taxonomy$data)

##Qiime2R method of creating a phyloseq object
physeq <- qza_to_phyloseq(
  features="core-metrics-results/rarefied_table.qza",
  tree="rooted-tree.qza",
  taxonomy = "taxonomy.qza",
  metadata = "metadata.txt"
)

asv_table <- data.frame(otu_table(physeq), check.names = F)
metadata <- data.frame(sample_data(physeq), check.names = F)
taxonomy <- data.frame(tax_table(physeq), check.names = F)

#Clean up metadata, slightly

levels(metadata$Neighbor)
metadata_neighbor_filtered <- subset(metadata, Neighbor != " ")
levels(metadata_neighbor_filtered$Neighbor)

#Clean up taxonomy
head(taxonomy)
tax.clean <- taxonomy

#All this is OK except that in future use of the taxonomy table, 
#these ASVs designated as NA will be ignored because they are not classified. 
#Why are ASVs not classified? Its because there is not a close enough 
#match in the database. Just because there is not a good match in 
#the database does not mean they don’t exist, so I wanted to make 
#sure this data was not lost. So in my new code, from lines 200 – 224 
#I make it so that ASVs that are unclassified at any level are 
#classified as the lowest taxonomic level for which there is a 
#classification.


tax.clean[is.na(tax.clean)] <- ""
for (i in 1:nrow(tax.clean)){
  if (tax.clean[i,2] == ""){
    kingdom <- paste("uncl_", tax.clean[i,1], sep = "")
    tax.clean[i, 2:7] <- kingdom
  } else if (tax.clean[i,3] == ""){
    phylum <- paste("uncl_", tax.clean[i,2], sep = "")
    tax.clean[i, 3:7] <- phylum
  } else if (tax.clean[i,4] == ""){
    class <- paste("uncl_", tax.clean[i,3], sep = "")
    tax.clean[i, 4:7] <- class
  } else if (tax.clean[i,5] == ""){
    order <- paste("uncl_", tax.clean[i,4], sep = "")
    tax.clean[i, 5:7] <- order
  } else if (tax.clean[i,6] == ""){
    family <- paste("uncl_", tax.clean[i,5], sep = "")
    tax.clean[i, 6:7] <- family
  } else if (tax.clean[i,7] == ""){
    tax.clean$Species[i] <- paste("uncl_",tax.clean$Genus[i], sep = "_")
  }
}



#################################################################
##Taxa barplot
#################################################################


#Assign our edited and formatted tables as variables to be feed into phyloseq
OTU.physeq = otu_table(as.matrix(asv_table), taxa_are_rows=TRUE)
tax.physeq = tax_table(as.matrix(tax.clean))    
meta.physeq = sample_data(metadata_neighbor_filtered)

#We then merge these into an object of class phyloseq.
physeq_bar_plot = phyloseq(OTU.physeq, tax.physeq, meta.physeq)


# Set colors for plotting
my_colors <- c(
  '#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c',
  '#fdbf6f','#ff7f00','#cab2d6','#6a3d9a','#ffff99','#b15928', 
  "#CBD588", "#5F7FC7", "orange","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248", 
  "#8569D5", "#5E738F","#D1A33D", "#8A7C64", "#599861", "gray", "black"
)

#If you want different taxonomic level, find and replace the taxonomic level listed here
my_level <- c("Phylum", "Family", "Genus")
my_column <- "Neighbor"  #this is the metadata column that we will use in the taxa barplot

rm(taxa.summary)

abund_filter <- 0.05  # Our abundance threshold
#ml ="Genus"

for(ml in my_level){
  print(ml)
  
  taxa.summary <- physeq_bar_plot %>%
    tax_glom(taxrank = ml, NArm = FALSE) %>%  # agglomerate at `ml` level
    transform_sample_counts(function(x) {x/sum(x)} ) %>% # Transform to rel. abundance
    psmelt()  %>%                               # Melt to long format
    group_by(get(my_column), get(ml)) %>%
    summarise(Abundance.average=mean(Abundance)) 
  taxa.summary <- as.data.frame(taxa.summary)
  colnames(taxa.summary)[1] <- my_column
  colnames(taxa.summary)[2] <- ml
  
  physeq.taxa.max <- taxa.summary %>% 
    group_by(get(ml)) %>%
    summarise(overall.max=max(Abundance.average))
  
  physeq.taxa.max <- as.data.frame(physeq.taxa.max)
  colnames(physeq.taxa.max)[1] <- ml
  
  # merging the phyla means with the metadata #
  physeq_meta <- merge(taxa.summary, physeq.taxa.max)
  
  
  physeq_meta_filtered <- filter(physeq_meta, overall.max>abund_filter)
  #str(physeq_meta_filtered)
  
  physeq_meta_filtered$Neighbor = factor(physeq_meta_filtered$Neighbor, c("NoNeighbor", "Tomato", "Pepper", "Bean"))
  
  # Plot 
  ggplot(physeq_meta_filtered, aes(x = get(my_column), y = Abundance.average, fill = get(ml))) + 
    #facet_grid(.~LitterTreatment) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = my_colors) +
    # Remove x axis title
    #theme(axis.title.x = element_blank()) + 
    ylim(c(0,1)) +
    guides(fill = guide_legend(reverse = F, keywidth = .5, keyheight = .5, ncol = 1)) +
    theme(legend.text=element_text(size=8)) +
    #theme(legend.position="bottom") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    theme(legend.title = element_blank()) +
    ylab("Relative Abundance") +
    xlab(my_column) +
    ggtitle(paste0(ml, " (>", abund_filter * 100,"%) in at least 1 sample")) 
  ggsave(paste0("output/taxa/", ml, "BarPlot_", my_column, ".png"), height = 5, width = 4)
}

#################################################################
###Differential Abundance with DESeq2
#################################################################


#Adapted from https://joey711.github.io/phyloseq-extensions/DESeq2.html

#First load DESeq2.
#If you need help  with DESeq2 install, see this website
# https://bioconductor.org/packages/release/bioc/html/DESeq2.html

#To use DESeq, we need no zeros in our OTU table. So we will edit the table by multiplying by 2 and + 1

#First get the OTU table from physeq
physeq_otu_table <- data.frame(otu_table(physeq), check.names = FALSE)

OTU.clean2 <- physeq_otu_table + 1


#Now make the phyloseq object:


OTU.physeq = otu_table(as.matrix(OTU.clean2), taxa_are_rows=TRUE)



#We then merge these into an object of class phyloseq.


physeq_deseq = phyloseq(OTU.physeq, tax.physeq, meta.physeq)

#The following two lines actually do all the complicated DESeq2 work. The function phyloseq_to_deseq2 converts your phyloseq-format microbiome data into a DESeqDataSet with dispersions estimated, using the experimental design formula, also shown (the ~body.site term). The DESeq function does the rest of the testing, in this case with default testing framework, but you can actually use alternatives.


diagdds = phyloseq_to_deseq2(physeq_deseq, ~ Neighbor)
diagdds = DESeq(diagdds, test="Wald", fitType="parametric")
#the test type of "Wald" tests for significance of coefficients in a Negative Binomial GLM. This is generally a pretty good assumption for sequencing experiments. This was designed with RNA-seq in mind, but also pretty good for 16S sequencing.


###Investigate test results table

#The following results function call creates a table of the results of the tests. Very fast. The hard work was already stored with the rest of the DESeq2-related data in our latest version of the diagdds object (see above). I then order by the adjusted p-value, removing the entries with an NA value. The rest of this example is just formatting the results table with taxonomic information for nice(ish) display in the HTML output.

#Contrast: this argument specifies what comparison to extract from the object to build a results table. There are exactly three elements:

#  1. the name of a factor in the design formula, 
#  2. the name of the numerator level for the fold change, and 
#  3. the name of the denominator level for the fold change (simplest case)

alpha = 0.05


run_deseq2 <- function(my_factor, x, y){
  
  my_contrast <- c(my_factor, x, y)
  res = results(diagdds, contrast = my_contrast, cooksCutoff = FALSE)
  
  sigtab = res[which(res$padj < alpha), ]
  sigtab = cbind(as(sigtab, "data.frame"), as(tax_table(physeq_deseq)[rownames(sigtab), ], "matrix"))
  
  
  #  ###Volcano Plot
  
  #  with(res, plot(log2FoldChange, -log10(padj), pch=20, main="Volcano plot", xlim=c(-15,15)))
  
  # Add colored points: blue if padj<0.01, red if log2FC>1 and padj<0.05)
  #  with(subset(res, padj<.01 ), points(log2FoldChange, -log10(pvalue), pch=20, col="blue"))
  #  with(subset(res, padj<.01 & abs(log2FoldChange)>2), points(log2FoldChange, -log10(pvalue), pch=20, col="red"))
  
  
  #Let's look at the OTUs that were significantly different between the two treatment groups. The following makes a nice ggplot2 summary of the results.
  
  
  theme_set(theme_bw())
  scale_fill_discrete <- function(palname = "Set1", ...) {
    scale_fill_brewer(palette = palname, ...)
  }
  # Genus order
  x = tapply(sigtab$log2FoldChange, sigtab$Genus, function(x) max(x))
  x = sort(x, TRUE)
  sigtab$Genus = factor(as.character(sigtab$Genus), levels=names(x))
  DESeq_fig = ggplot(sigtab, aes(x=Genus, y = log2FoldChange, color=Phylum)) + 
    geom_point(size=3) + 
    ylab(paste0("(", my_contrast[2], "/", my_contrast[3], ")\n", "log2FoldChange")) +
    scale_color_manual(values = my_colors[c(4,6,8,10,12,14,16,18,20)]) +
    #ylim(0,8) +
    geom_text(color="black", x=length(unique(sigtab$Genus))-1, y=max(sigtab$log2FoldChange)-1, label=my_contrast[2], show_guide = F) +
    geom_text(color="black", x=3, y=min(sigtab$log2FoldChange)+1, label=my_contrast[3], show_guide = F) +
    theme(axis.text.x = element_text(angle = -90, hjust = 0, vjust=0.5))
  
  ggsave(paste0("output/taxa/DESeq2-", my_contrast[2], "-", my_contrast[3], ".png"), DESeq_fig, height = 5, width = 10)
}


run_deseq2("Neighbor", "Tomato", "Pepper")
run_deseq2("Neighbor", "Tomato", "Bean")
run_deseq2("Neighbor", "Bean", "Pepper")
run_deseq2("Neighbor", "Bean", "NoNeighbor")
run_deseq2("Neighbor", "Tomato", "NoNeighbor")
run_deseq2("Neighbor", "Pepper", "NoNeighbor")

#####################Taxonomy harvest################################

## This script goes through making a taxa bar plot and then running
## DESeq2 to find differentially abundant ASVs


# for help installing phyloseq, see this website
# https://bioconductor.org/packages/release/bioc/html/phyloseq.html

# to install phyloseq:
# if (!requireNamespace("BiocManager", quietly = TRUE))
# install.packages("BiocManager")
#BiocManager::install("phyloseq")

#to install DESeq2
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2")

rm(list=ls())

library(qiime2R)
library(phyloseq)
library(zoo)
library(tidyverse)
library(DESeq2)

##############################################
#Set UP
#
#These are the things that  we need from Qiime:
#
#sample-metadata.tsv
#core-metrics-results/rarefied_table.qza
#rooted-tree.qza
#taxonomy.qza
##############################################

setwd('C:/Users/Andresito/OneDrive - Universidad Nacional de Colombia/Documentos/Grad classes/SPRING 2024/ANSC 51600/Assignments/Nature-paper-project')
list.files()

if(!dir.exists("output/taxa"))
  dir.create("output/taxa")

##Qiime2r method of reading in the taxonomy files
#taxonomy<-read_qza("taxonomy.qza")
#head(taxonomy$data)
#tax.clean<-parse_taxonomy(taxonomy$data)

##Qiime2R method of creating a phyloseq object
physeq <- qza_to_phyloseq(
  features="core-metrics-results/rarefied_table.qza",
  tree="rooted-tree.qza",
  taxonomy = "taxonomy.qza",
  metadata = "metadata.txt"
)

asv_table <- data.frame(otu_table(physeq), check.names = F)
metadata <- data.frame(sample_data(physeq), check.names = F)
taxonomy <- data.frame(tax_table(physeq), check.names = F)

#Clean up metadata, slightly

levels(metadata$Harvest)
metadata_harvest_filtered <- subset(metadata, Harvest != " ")
levels(metadata_harvest_filtered$Harvest)

#Clean up taxonomy
head(taxonomy)
tax.clean <- taxonomy

#All this is OK except that in future use of the taxonomy table, 
#these ASVs designated as NA will be ignored because they are not classified. 
#Why are ASVs not classified? Its because there is not a close enough 
#match in the database. Just because there is not a good match in 
#the database does not mean they don’t exist, so I wanted to make 
#sure this data was not lost. So in my new code, from lines 200 – 224 
#I make it so that ASVs that are unclassified at any level are 
#classified as the lowest taxonomic level for which there is a 
#classification.


tax.clean[is.na(tax.clean)] <- ""
for (i in 1:nrow(tax.clean)){
  if (tax.clean[i,2] == ""){
    kingdom <- paste("uncl_", tax.clean[i,1], sep = "")
    tax.clean[i, 2:7] <- kingdom
  } else if (tax.clean[i,3] == ""){
    phylum <- paste("uncl_", tax.clean[i,2], sep = "")
    tax.clean[i, 3:7] <- phylum
  } else if (tax.clean[i,4] == ""){
    class <- paste("uncl_", tax.clean[i,3], sep = "")
    tax.clean[i, 4:7] <- class
  } else if (tax.clean[i,5] == ""){
    order <- paste("uncl_", tax.clean[i,4], sep = "")
    tax.clean[i, 5:7] <- order
  } else if (tax.clean[i,6] == ""){
    family <- paste("uncl_", tax.clean[i,5], sep = "")
    tax.clean[i, 6:7] <- family
  } else if (tax.clean[i,7] == ""){
    tax.clean$Species[i] <- paste("uncl_",tax.clean$Genus[i], sep = "_")
  }
}



#################################################################
##Taxa barplot
#################################################################


#Assign our edited and formatted tables as variables to be feed into phyloseq
OTU.physeq = otu_table(as.matrix(asv_table), taxa_are_rows=TRUE)
tax.physeq = tax_table(as.matrix(tax.clean))    
meta.physeq = sample_data(metadata_harvest_filtered)

#We then merge these into an object of class phyloseq.
physeq_bar_plot = phyloseq(OTU.physeq, tax.physeq, meta.physeq)


# Set colors for plotting
my_colors <- c(
  '#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c',
  '#fdbf6f','#ff7f00','#cab2d6','#6a3d9a','#ffff99','#b15928', 
  "#CBD588", "#5F7FC7", "orange","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248", 
  "#8569D5", "#5E738F","#D1A33D", "#8A7C64", "#599861", "gray", "black"
)

#If you want different taxonomic level, find and replace the taxonomic level listed here
my_level <- c("Phylum", "Family", "Genus")
my_column <- "Harvest"  #this is the metadata column that we will use in the taxa barplot

rm(taxa.summary)

abund_filter <- 0.05  # Our abundance threshold
#ml ="Genus"

for(ml in my_level){
  print(ml)
  
  taxa.summary <- physeq_bar_plot %>%
    tax_glom(taxrank = ml, NArm = FALSE) %>%  # agglomerate at `ml` level
    transform_sample_counts(function(x) {x/sum(x)} ) %>% # Transform to rel. abundance
    psmelt()  %>%                               # Melt to long format
    group_by(get(my_column), get(ml)) %>%
    summarise(Abundance.average=mean(Abundance)) 
  taxa.summary <- as.data.frame(taxa.summary)
  colnames(taxa.summary)[1] <- my_column
  colnames(taxa.summary)[2] <- ml
  
  physeq.taxa.max <- taxa.summary %>% 
    group_by(get(ml)) %>%
    summarise(overall.max=max(Abundance.average))
  
  physeq.taxa.max <- as.data.frame(physeq.taxa.max)
  colnames(physeq.taxa.max)[1] <- ml
  
  # merging the phyla means with the metadata #
  physeq_meta <- merge(taxa.summary, physeq.taxa.max)
  
  
  physeq_meta_filtered <- filter(physeq_meta, overall.max>abund_filter)
  #str(physeq_meta_filtered)
  
  physeq_meta_filtered$Harvest = factor(physeq_meta_filtered$Harvest, c("1", "2", "3"))
  
  # Plot 
  ggplot(physeq_meta_filtered, aes(x = get(my_column), y = Abundance.average, fill = get(ml))) + 
    #facet_grid(.~LitterTreatment) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = my_colors) +
    # Remove x axis title
    #theme(axis.title.x = element_blank()) + 
    ylim(c(0,1)) +
    guides(fill = guide_legend(reverse = F, keywidth = .5, keyheight = .5, ncol = 1)) +
    theme(legend.text=element_text(size=8)) +
    #theme(legend.position="bottom") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    theme(legend.title = element_blank()) +
    ylab("Relative Abundance") +
    xlab(my_column) +
    ggtitle(paste0(ml, " (>", abund_filter * 100,"%) in at least 1 sample")) 
  ggsave(paste0("output/taxa/", ml, "BarPlot_", my_column, ".png"), height = 5, width = 4)
}

#################################################################
###Differential Abundance with DESeq2
#################################################################


#Adapted from https://joey711.github.io/phyloseq-extensions/DESeq2.html

#First load DESeq2.
#If you need help  with DESeq2 install, see this website
# https://bioconductor.org/packages/release/bioc/html/DESeq2.html

#To use DESeq, we need no zeros in our OTU table. So we will edit the table by multiplying by 2 and + 1

#First get the OTU table from physeq
physeq_otu_table <- data.frame(otu_table(physeq), check.names = FALSE)

OTU.clean2 <- physeq_otu_table + 1


#Now make the phyloseq object:


OTU.physeq = otu_table(as.matrix(OTU.clean2), taxa_are_rows=TRUE)



#We then merge these into an object of class phyloseq.


physeq_deseq = phyloseq(OTU.physeq, tax.physeq, meta.physeq)

#The following two lines actually do all the complicated DESeq2 work. The function phyloseq_to_deseq2 converts your phyloseq-format microbiome data into a DESeqDataSet with dispersions estimated, using the experimental design formula, also shown (the ~body.site term). The DESeq function does the rest of the testing, in this case with default testing framework, but you can actually use alternatives.


diagdds = phyloseq_to_deseq2(physeq_deseq, ~ Harvest)
diagdds = DESeq(diagdds, test="Wald", fitType="parametric")
#the test type of "Wald" tests for significance of coefficients in a Negative Binomial GLM. This is generally a pretty good assumption for sequencing experiments. This was designed with RNA-seq in mind, but also pretty good for 16S sequencing.


###Investigate test results table

#The following results function call creates a table of the results of the tests. Very fast. The hard work was already stored with the rest of the DESeq2-related data in our latest version of the diagdds object (see above). I then order by the adjusted p-value, removing the entries with an NA value. The rest of this example is just formatting the results table with taxonomic information for nice(ish) display in the HTML output.

#Contrast: this argument specifies what comparison to extract from the object to build a results table. There are exactly three elements:

#  1. the name of a factor in the design formula, 
#  2. the name of the numerator level for the fold change, and 
#  3. the name of the denominator level for the fold change (simplest case)

alpha = 0.05


run_deseq2 <- function(my_factor, x, y){
  
  my_contrast <- c(my_factor, x, y)
  res = results(diagdds, contrast = my_contrast, cooksCutoff = FALSE)
  
  sigtab = res[which(res$padj < alpha), ]
  sigtab = cbind(as(sigtab, "data.frame"), as(tax_table(physeq_deseq)[rownames(sigtab), ], "matrix"))
  
  
  #  ###Volcano Plot
  
  #  with(res, plot(log2FoldChange, -log10(padj), pch=20, main="Volcano plot", xlim=c(-15,15)))
  
  # Add colored points: blue if padj<0.01, red if log2FC>1 and padj<0.05)
  #  with(subset(res, padj<.01 ), points(log2FoldChange, -log10(pvalue), pch=20, col="blue"))
  #  with(subset(res, padj<.01 & abs(log2FoldChange)>2), points(log2FoldChange, -log10(pvalue), pch=20, col="red"))
  
  
  #Let's look at the OTUs that were significantly different between the two treatment groups. The following makes a nice ggplot2 summary of the results.
  
  
  theme_set(theme_bw())
  scale_fill_discrete <- function(palname = "Set1", ...) {
    scale_fill_brewer(palette = palname, ...)
  }
  # Genus order
  x = tapply(sigtab$log2FoldChange, sigtab$Genus, function(x) max(x))
  x = sort(x, TRUE)
  sigtab$Genus = factor(as.character(sigtab$Genus), levels=names(x))
  DESeq_fig = ggplot(sigtab, aes(x=Genus, y = log2FoldChange, color=Phylum)) + 
    geom_point(size=3) + 
    ylab(paste0("(", my_contrast[2], "/", my_contrast[3], ")\n", "log2FoldChange")) +
    scale_color_manual(values = my_colors[c(4,6,8,10,12,14,16,18,20)]) +
    #ylim(0,8) +
    geom_text(color="black", x=length(unique(sigtab$Genus))-1, y=max(sigtab$log2FoldChange)-1, label=my_contrast[2], show_guide = F) +
    geom_text(color="black", x=3, y=min(sigtab$log2FoldChange)+1, label=my_contrast[3], show_guide = F) +
    theme(axis.text.x = element_text(angle = -90, hjust = 0, vjust=0.5))
  
  ggsave(paste0("output/taxa/DESeq2-", my_contrast[2], "-", my_contrast[3], ".png"), DESeq_fig, height = 5, width = 10)
}


run_deseq2("Harvest", "1", "2")
run_deseq2("Harvest", "1", "3")
run_deseq2("Harvest", "2", "3")
`