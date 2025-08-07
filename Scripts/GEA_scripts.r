#############################################
### Genome Environment Association Analyzes
## created by Josue Azevedo and modified by Renata Pirani - jan/2025
#############################################

# script following file:///Users/renatapirani/Documents/UCLA/Project/D.elegans_GEA/RDA-landscape-genomics/RDA_landscape_genomics.html
# inputs from Dendropsophus elegans data (Pirani et al. 2022)

## 1.Loaning the packages #####

## Alternatives for installation
# WMDB
#library(devtools)
#devtools::install_github("cran/WMDB") 
#qvalue
#if (!requireNamespace("remotes", quietly = TRUE))
#  install.packages("remotes")
#remotes::install_github("jdstorey/qvalue")
## alternatives for rgdal and rgeos
#install.packages("sf")
#install.packages("terra")
#LEA
#devtools::install_github("bcm-uga/LEA")

# required libraries
library(pegas)
library(ggplot2)
library(raster)
library(sf)
library(terra)
library(LEA)
library(rnaturalearth)
library(rnaturalearthdata)
library(RColorBrewer)
library(ggpubr)
library(vegan)
library(qvalue)
library(robust)
library(WMDB)
library(ggVennDiagram)
library(cowplot)
library(corrplot)
library(dplyr) 
library(tibble)
#install.packages("ggsn")
library(ggplot2)
#install.packages("scatterpie", dependencies=TRUE)
library(scatterpie)
#install.packages("remotes")  # If not already installed
#remotes::install_github("oswaldosantos/ggsn")
library(ggsn) #

## Genomic input data
# Deleg_pruned_final.012 (snps)
# Deleg_pruned_final.012.indv (ind name per line)
# Deleg_pruned_final.012.pos (nome dos SNPS)
# samples_locality.txt (samples Geographic coordinates)  

####.####

## 2. Set WD and defining general objects ----
setwd("~/Documents/UCLA/Project/D.elegans_GEA/scripts/inputs")

sp = "D_eleg"
sp_name = "Dendropsophus elegans"

# Define path for analysis (same as in getwd())
path = "~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables"
outputs_path = paste(path,sp,"outputs",sep="/")
dir.create(outputs_path)

####.####

## 3.Loading genetic dataset #####

# each line corresponds to one snp with one column per sample, output from ipyrad
Genotypes <- read.table("Deleg_pruned_final.012", header = F)

# exclude the first column of the Genotype data (extra)
Genotypes <- Genotypes[, -1]

## Including the ind name column on the data
Ind_names <- read.table("Deleg_pruned_final.012.indv", header = F)
Genotypes <- Genotypes %>%
  mutate(Ind_names = Ind_names[[1]]) %>%
  relocate(Ind_names) %>%
  column_to_rownames(var = "Ind_names") # Ind_name column as the index column
Genotypes[1:10,1:10]

## include the name of the Genotypes
SNP_names <- read.table("Deleg_pruned_final.012.pos", header = F)
names(SNP_names) = c("locus.name", "SNP.position") # add column names
SNP_names$Scaffolds <- paste(SNP_names$locus.name, SNP_names$SNP.position, sep = "_") #combined the 2 columns to know the name and position of the SNPs
SNP_names$SNP.number = 1:nrow(SNP_names) # adding a column with consecutive numbers to the loci object
#loci # list loci
length(unique(SNP_names$locus.name)) # How many loci? 23
length(unique(SNP_names$Scaffolds)) # How many SNPs? 4766

# Extract the Chromossoms column from SNP_names and convert it to a character vector
new_header <- as.character(SNP_names[, 3])
colnames(Genotypes) <- new_header # Set the column names of Genotypes
Genotypes[1:10,1:10]

## changing missing data as 9 for NA
Genotypes[Genotypes == 9] <- NA
Genotypes[1:10,1:10]
dim(Genotypes)

## Removing spp with lots of missing data 
# % of missing data per individuals
as.data.frame(sort(apply(Genotypes, 1, function(x) sum(is.na(x)))/ncol(Genotypes)),col.names=c("sp","%")) 
summary(apply(Genotypes, 1, function(x) sum(is.na(x)))/ncol(Genotypes))

# Checking % per SNP
sum(apply(Genotypes, 2, function(x) sum(is.na(x))/nrow(Genotypes)) <=0.2)
summary(apply(Genotypes, 2, function(x) sum(is.na(x)))/nrow(Genotypes))

# Removing SNPs with more than 20% of missing data
SNP_to_remove = which(apply(Genotypes, 2, function(x) sum(is.na(x))/nrow(Genotypes)) <=0.2)

Genotypes_t = Genotypes[,SNP_to_remove]
dim(Genotypes)
dim(Genotypes_t) # Final dataset is 29 ind and 3657 SNPs with less than 20% of missing

# Check again missing data per individuals
as.data.frame(sort(apply(Genotypes_t, 1, function(x) sum(is.na(x)))/ncol(Genotypes_t)),col.names=c("sp","%"))

## Species Geographic Coordinates file ####
Deleg_RAD_coor = read.csv(file = "samples_locality.csv")

## Check if the genetic data matches the taxon ID 
rownames(Genotypes_t) %in% Deleg_RAD_coor$Taxon_ID
sum(rownames(Genotypes_t) %in% Deleg_RAD_coor$Taxon_ID)

setdiff(rownames(Genotypes_t),Deleg_RAD_coor$Taxon_ID)
setdiff(Deleg_RAD_coor$Taxon_ID,rownames(Genotypes_t))
Genotypes_t[1:3,1:3]


#####.####

## 4.Run sNMF  #####
# Create a directory to place resulting SNMF
dir.create(paste(path, sp, "SNMF", sep = "/"), recursive = TRUE)
dir.exists(paste(path,sp, "SNMF",sep = "/"))

# Change to the new directory
setwd(paste(path,sp, "SNMF",sep = "/"))

# Saving and/or loading data. Important, SNFM generally crashes with minor mistakes of formatting
save.image(file= paste(path,sp, sep = "/","rdata_beggining_var_sel.rdata"))
#load(file = paste(path,sp, sep = "/","rdata_beggining_var_sel.rdata"))

# Check genetic data, change back NA to 9
Genotypes_t[is.na(Genotypes_t)] = 9
Genotypes_t[1:10,1:10]

# Write down data in LFMM format (LEA saves it all outside R, instead of as objects)
write.lfmm(Genotypes_t, paste0(sp, "_genotypes_2.lfmm"))
dim(Genotypes_t)

#####.####

## 4.Running genetic clustering analyses - try for 1000 repetitions
project.snmf_2 = snmf(paste0(sp, "_genotypes_2.lfmm"), K = 1:10, entropy = TRUE, repetitions = 1000, project = "new", CPU = 6, alpha = 10)

# If you need to read it in later
#project.snmf_2 = load.snmfProject("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/D_eleg/SNMF/D_eleg_genotypes_3.lfmm")

plot(project.snmf_2, cex = 1.2, col = "blue", pch = 19)

# plot cross-entropy criterion of all runs of the project
pdf(paste0(outputs_path, "/cross_entropy.pdf"))
plot(project.snmf_2, cex = 1.2, col = "blue", pch = 19)
dev.off() # saving plot as .png image

# Set best K based on the plot
bestK = 4

# get the cross-entropy of the 10 runs for K = best K
ce = cross.entropy(project.snmf_2, K = bestK)
ce

# select the run with the lowest cross-entropy for K = best K
bestrun = which.min(ce)
bestrun
median(ce)

# Entropy value corresponding to best run for best K
e = round(ce[bestrun], digits = 3) # rounding to four digits
e

#.####

## 6.SNMF bar plot and maps ####
# Plotting ancestry coefficients as a bar plot based on the Q matrix estimated by SNMF
# get the Q matrix, for the best run and K
qmatrix = LEA::Q(project.snmf_2, K = bestK, run = bestrun)
dim(qmatrix)
qmatrix = as.data.frame(qmatrix)
colnames(qmatrix) = c(paste0(rep("cluster", bestK), 1:bestK)) # change column names for cluster name. Will repeat "cluster" K times, then paste0 with second element from 1 to K times
head(qmatrix)
dim(qmatrix)

# Adding ID names for plotting
rownames(qmatrix) = rownames(Genotypes_t) # change row names to sample IDs
write.csv(qmatrix, file = paste0("qmatrix_", sp, ".csv"), quote = FALSE, row.names = FALSE)
head(qmatrix)
dim(qmatrix)

my.colors <- c('#ff7f00','#984ea3','#e41a1c','#4daf4a')
indi = gsub("Deleg-","", rownames(Genotypes_t))

LEA::barchart(project.snmf_2, K = bestK, run = bestrun, 
              border = TRUE, space = 0, col = my.colors, 
              xlab = , ylab = "Ancestry proportions", 
              main = "Ancestry matrix") -> bp

axis(1, at = 1:length(bp$order), 
     labels = indi[bp$order], las = 3, 
     cex.axis = .4)

# Save as pdf
pdf(paste0(outputs_path,"/barplot_admixture.pdf"),paper = "a4r",width = 15)
LEA::barchart(project.snmf_2, K = bestK, run = bestrun, 
              border = TRUE, space = 0, col = my.colors, 
              xlab = , ylab = "Ancestry proportions", 
              main = "Ancestry matrix") -> bp

axis(1, at = 1:length(bp$order), 
     labels = indi[bp$order], las = 3, 
     cex.axis = .4)
dev.off()

#.####

# 7.SNMF Map of genomic clustering with kernel density ####
source("http://membres-timc.imag.fr/Olivier.Francois/Conversion.R")
source("http://membres-timc.imag.fr/Olivier.Francois/POPSutilities.R")

source("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/D_eleg/mapsMethodMax_raster.R") # I modified the above functions to get rasters from the interpolation to plot in ggplot

# Produce asc raster from the background area for plotting predicted admixture/clustering

library(raster)
MA_raster = raster::mask(preds[[1]],atlantic_forest)
MA_raster[MA_raster>=0]=1


# Set up limits
MA_raster = crop(MA_raster, c(-60, -30,-35, 0))
plot(MA_raster)
writeRaster(MA_raster,paste0(outputs_path,"/MA_raster.asc"),overwrite=TRUE)

# Indicate path
asc.raster=paste0(outputs_path,"/MA_raster.asc")
grid = createGridFromAsciiRaster(asc.raster)
constraints = getConstraintsFromAsciiRaster(asc.raster, cell_value_min = 1)
constraints = as.data.frame(constraints)
class(constraints)

# Set Qmatrix order as the same in the bp$order
qmatrix_ordered = qmatrix[bp$order,]
dim(qmatrix_ordered)
head(qmatrix_ordered)

# Check the order
Deleg_RAD_coor$Taxon_ID == rownames(qmatrix_ordered)
rownames(qmatrix_ordered) = gsub("-","_",rownames(qmatrix_ordered)) # change the _  to have the same name

rownames(qmatrix_ordered) = gsub("H_","H-",rownames(qmatrix_ordered)) # changed the names 

# Check name compatibility
setdiff(rownames(qmatrix_ordered),Deleg_RAD_coor$Taxon_ID)
# Reorder Deleg_RAD_coor
Deleg_RAD_coor = Deleg_RAD_coor[order(match(Deleg_RAD_coor$Taxon_ID,rownames(qmatrix_ordered))),]
# Check the order
Deleg_RAD_coor$Taxon_ID == rownames(qmatrix_ordered)

# Now add the coords
head(Deleg_RAD_coor)

# Changing the object to a data.frame to run the function maps 
#coord.at = Deleg_RAD_coor[,c("Longitude","Latitude")]
coord.at = as.data.frame(Deleg_RAD_coor)
coord.at = coord.at[,c("Longitude","Latitude")] #

####.####

## 7. Plot the map
# This one has to be in the same order as my.colors from ColourBrewer
c('#ff7f00','#984ea3','#e41a1c','#4daf4a')


## MODIFIQUEI ABAIXO PARA TER O MESMO NÚMERO DE CORES E NA MESMA ORDEM. NÃO PODE MUDAR O NÚMERO NOVE ALI TAMBÉM
lColorGradients = list(
  c("gray95", brewer.pal(9, "Oranges")),
  c("gray95", brewer.pal(9, "Purples")),
  c("gray95", brewer.pal(9, "Reds")),
  c("gray95", brewer.pal(9, "Greens"))  # This palette was in your original list, but not in the colors you've provided.
)


#pdf("/Users/josue/Library/CloudStorage/Dropbox/Mac/Downloads/admixtureMAP.pdf")
maps(matrix = qmatrix_ordered, coord.at, grid, constraints,colorGradientsList=lColorGradients, method = "max",
     main = "Ancestry coefficients", xlab = "Longitude", ylab = "Latitude", cex = .5)
#lines(rivers,col="dodgerblue3")
points(Deleg_RAD_coor$Longitude,Deleg_RAD_coor$Latitude, pch = 21, cex=1, col="black", bg="white", lwd=1)
#map(add = T, interior = F)

###.### 

### 8. Plot the SNMF Map of genomic clustering with the Atlantic Forest raster #### 

## change the work directory where the .tif files are (they are saved in the same dir we are working now - SNMF)
## Preparing for ggplot. The modified maps function writes the raster in the current directory

setwd("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/D_eleg/SNMF")

# convert the object to a data.frame
raster_to_plot =  stack(list.files(pattern =  paste0("cluster_"),full.names = TRUE))

# Convert raster to a data frame
RDA_proj <- as.data.frame(rasterToPoints(raster_to_plot))
head(RDA_proj)

# Define the breaks
breaks <- c(-200, .1, seq(.2, .9, .1), +200)

# Get the column names of layer columns
layer_cols <- grep("cluster", names(RDA_proj), value = TRUE)
length(layer_cols) 

# Loop over the layer columns
for (k in 1:length(layer_cols)) {
  # Discretize the col values
  RDA_proj[[layer_cols[k]]] <- cut(RDA_proj[[layer_cols[k]]], breaks = breaks, labels = FALSE, include.lowest = TRUE)
  # Get the number of colors in the current gradient
  ncolors <- length(lColorGradients[[k]])
  # Assign colors to these categories based on color gradient list
  RDA_proj[[layer_cols[k]]] <- lColorGradients[[k]][(ncolors - 9):ncolors][RDA_proj[[layer_cols[k]]]]
}

head(RDA_proj)

# Always checking the order of barplot with 
rownames(qmatrix_ordered) == Deleg_RAD_coor$Taxon_ID
RAD_seq_selector = cbind.data.frame(qmatrix_ordered,Deleg_RAD_coor[,c("Longitude","Latitude")])
head(RAD_seq_selector)

# Initialize the base plot
p <- ggplot() +
  geom_sf(data=atlantic_forest,  fill="white",col=NA) +
  coord_sf(xlim = st_bbox(atlantic_forest)[c(1,3)], ylim = st_bbox(atlantic_forest)[c(2,4)])
# Loop over layer columns and add raster layers to the plot
for (k in seq_along(layer_cols)) {
  p <- p + annotate("raster", x = RDA_proj$x, y = RDA_proj$y, fill = RDA_proj[[layer_cols[k]]])
}
# Add remaining layers and modifications to the plot
p <- p +
  #geom_path(data=rivers, aes(long, lat, group=group), col="dodgerblue3") +
  geom_sf(data=atlantic_forest,  fill=NA, col="grey20", size = .2) +
  geom_point(data=RAD_seq_selector,aes(x=Longitude ,y=Latitude), col="black", fill="white", size=4, shape=21,height= 0.4,width=0.4)+
  
  #ggsn::scalebar(x.min=-67, x.max=-34, y.min=-17.5, y.max=7,dist = 250,dist_unit = "km", model = 'WGS84',st.size = 2.5, location="topright",transform=TRUE, border.size=.5) +
  theme_classic() +
  theme(panel.grid.major = element_line(colour = 'grey75',size = .1),
        panel.background = element_rect(fill = 'white')) +
  theme(axis.title.x=element_blank(), axis.title.y=element_blank()) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(panel.border = element_rect(colour = 'black', fill=NA, size=.5))
# Print the plot
print(p)

# Saving plot
pdf(paste0(outputs_path,"/cont_geographical_admixture.pdf"),paper = "a4r",width = 15)
print(p)
dev.off()

####.#####

## 9.Pie-charts plot ####

# Always checking the order of barplot with 
rownames(qmatrix_ordered) == Deleg_RAD_coor$Taxon_ID

RAD_seq_selector = cbind.data.frame(qmatrix_ordered,Deleg_RAD_coor$Longitude,Deleg_RAD_coor$Latitude)

colnames(RAD_seq_selector) = c(colnames(RAD_seq_selector)[1:ncol(qmatrix_ordered)],"Longitude","Latitude")

# Creating a column to designate which cluster each individual was classified (based in the maximum value of in each cluster)
RAD_seq_selector$class = colnames(RAD_seq_selector[1:bestK])[max.col(RAD_seq_selector[1:bestK],ties.method="first")]

head(RAD_seq_selector)

# Then, to match colors in the pie chart, you have to change the order from the qmatrix/RAD_seq_selector to go from cluster1 to cluster 3 in order
RAD_seq_selector = RAD_seq_selector[order(RAD_seq_selector$class),]
head(RAD_seq_selector) #check it


# This one has to be in the same colors as in the barplot (right-to-left)
adx_geo_plot = ggplot()+
  geom_sf(data=atlantic_forest, fill="#c7e9c0",col=NA)+
  geom_sf(data=SAshp, fill=NA,col="grey20",size = .2)+
  geom_scatterpie(aes(x=Longitude, y=Latitude, group = Longitude, r =.8),col = 'grey25', size = .2,
                  data = RAD_seq_selector, cols = colnames(RAD_seq_selector[,c(1:bestK)])) +
  scale_fill_manual(values=my.colors)+
  coord_sf(xlim = st_bbox(atlantic_forest)[c(1,3)], ylim = st_bbox(atlantic_forest)[c(2,4)])+
  theme_classic()+
  theme(panel.grid.major = element_line(colour = 'grey75',size = .1),
        panel.background = element_rect(fill = 'white'))+
  theme(axis.title.x=element_blank(),axis.title.y=element_blank())+
  #ggtitle(my_title)+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(panel.border = element_rect(colour = 'black', fill=NA, size=.5));print(adx_geo_plot)

# Saving plot
pdf(paste0(outputs_path,"/geographical_admixture.pdf"),paper = "a4r",width = 15)
print(adx_geo_plot)
dev.off()

####.####

# 9.Impute missing data ####
#Now we can impute our missing date based on the number of clusters using LEA instead of just using the most common value for each SNP as in the RDA tutorials #

# As always, save everything when running anything with the LEA package, one mistake and R will abort
save.image(file= paste(path,sp, sep = "/","rdata_beggining_var_sel.rdata"))

setwd("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/D_eleg/SNMF")
genotipes_impute = impute(object=project.snmf_2, input.file=paste0(sp, "_genotypes_2.lfmm"), K=bestK, run=bestrun) 


# Now I will convert the newly imputed genotype to geno
output = lfmm2geno(paste0(sp, "_genotypes_2.lfmm","_imputed.lfmm"), paste0(sp, "_genotypes_imputed_1.geno"))

# Now I will read back my imputed genotypes list
AllFreq = read.geno(paste0(sp, "_genotypes_imputed_1.geno"))

# SE DER ERRO NO LFMM2 POR CONTA DE NA, RODA A OPÇÃO ABAIXO DE IMPUTAÇÃO - pode rodar pq deu erro lá embaixo
Genotypes_t[Genotypes_t == 9] <- NA
AllFreq = Genotypes_t
# TESTE PARA RODAR O LFMM2
for (i in 1:ncol(AllFreq)){
  AllFreq[which(is.na(AllFreq[,i])),i] <- median(AllFreq[-which(is.na(AllFreq[,i])),i], na.rm=TRUE)}

rownames(AllFreq) = rownames(Genotypes_t)
colnames(AllFreq) = colnames(Genotypes_t)
AllFreq[1:10,1:10]

###.####

## 10.Match coordinates x genomic data ####

## I will keep the objects with the same name as in the tutorial
Coordinates <- Deleg_RAD_coor[,c("Taxon_ID","Latitude","Longitude")]
colnames(Coordinates) <- c("Taxon_ID", "Latitude", "Longitude")

# Coordinates is indeed a spatial object
class(Coordinates)
Coordinates <- as.data.frame(Coordinates)

# Do not forget changing row names order in these kinds of datasets. Coordinates should always match with gendata 
Coordinates = Coordinates[order(match(Coordinates$Taxon_ID, rownames(AllFreq))),]
Coordinates$Taxon_ID == rownames(AllFreq)
head(Coordinates)

dev.off() # clean graphics

#  Checking the order here again here
Deleg_RAD_coor = Deleg_RAD_coor[order(match(Deleg_RAD_coor$Taxon_ID,rownames(AllFreq))),]

Deleg_RAD_coor$Taxon_ID == rownames(AllFreq)


###.####

## 11.Extracting environmental values from the species points ####

# Lets manually drop some layers that might not be interesting in GEA, such as annual means (Bio1, Bio12)
# You can go beyond and select either monthly or quarter bioclimatic variables depending on what you think is more relevant for your group (generally unkown)

names(preds)

## I run it 2 times to check with variables could be removed (bio14 and 18 should high values of vif.cca)
preds_selected = dropLayer(preds,c("bio_1","bio_12"))

Env = raster::extract(preds_selected, Coordinates[,c("Longitude","Latitude")])

## Add Latitude as a new variable in the extracted environmental data - SPECIES WITH STRONG IBD 
Env <- cbind(Env, Latitude = Coordinates$Latitude)

# Plot and check bioclimatic layers variation. If a layer do not present variation for your species, better remove now. 

# Convert the data frame from wide to long format
Env_long <- tidyr::gather(as.data.frame(Env), variable, value)

# Plot with ggplot2
p <- ggplot(Env_long, aes(x = factor(1), y = value)) +  # Set x to a constant
  geom_violin() +
  facet_wrap(~ variable, scales = "free_y") +
  theme_minimal() +
  labs(x = "", y = "Value") +
  theme(axis.ticks.x = element_blank(),  # Remove x-axis ticks
        axis.text.x  = element_blank())  # Remove x-axis text

print(p)

# Check correlation among all variables
cor(Env)

# check for NAs. If the sum is 0, you're good to go!
sum(is.na(Env) == TRUE) 
head(Env)
dim(Env)

## VIF analysis ####
# Different from the original RDA tutorial, I will select some variable of interest and run a VIF test

# BIO1 = Annual Mean Temperature
# BIO2 = Mean Diurnal Range (Mean of monthly (max temp - min temp))
# BIO3 = Isothermality (BIO2/BIO7) (×100)
# BIO4 = Temperature Seasonality (standard deviation ×100)
# BIO5 = Max Temperature of Warmest Month
# BIO6 = Min Temperature of Coldest Month
# BIO7 = Temperature Annual Range (BIO5-BIO6)
# BIO8 = Mean Temperature of Wettest Quarter
# BIO9 = Mean Temperature of Driest Quarter
# BIO10 = Mean Temperature of Warmest Quarter
# BIO11 = Mean Temperature of Coldest Quarter
# BIO12 = Annual Precipitation
# BIO13 = Precipitation of Wettest Month
# BIO14 = Precipitation of Driest Month
# BIO15 = Precipitation Seasonality (Coefficient of Variation)
# BIO16 = Precipitation of Wettest Quarter
# BIO17 = Precipitation of Driest Quarter
# BIO18 = Precipitation of Warmest Quarter
# BIO19 = Precipitation of Coldest Quarter

###.###

#12.Run variation inflaction factor (VIF) for the bioclim variables and prioritise selecting max temperatures ####

# VIF only for the selected points
general_vif = usdm::vifstep(Env,th=5) # better with 5
general_vif

# ---------- VIFs of the remained variables -------- 
#     Variables      VIF
# 1    bio_13 1.395909
# 2    bio_19 1.817035
# 3     bio_4 1.591342
# 4     bio_5 2.538837
# 5     bio_8 2.952426

# If needed to run variable selection with non correlated variables only
#selected_bio_var = general_vif@results$Variables

# Finally, selecting only variables that do not present collinearity problems
selected_bio_var = setdiff(general_vif@variables, general_vif@excluded)
selected_bio_var

###.###

## 13.Preparing data for RDA ####

# Now, transform selected variables to the same scale 
Env <- scale(Env[,selected_bio_var], center=TRUE, scale=TRUE)
head(Env)

## Recovering scaling coefficients
scale_env <- attr(Env, 'scaled:scale')
center_env <- attr(Env, 'scaled:center')

## Climatic table
Env <- as.data.frame(Env)
row.names(Env) <- Coordinates$Taxon_ID
head(Env)
#

## Running a PCA on neutral genetic markers ##
pca <- rda(AllFreq, scale=TRUE) # PCA in vegan uses the rda() call without any predictors

#PC1 and PC2 explains the most variation
screeplot(pca, type = "barplot", npcs=10, main="PCA Eigenvalues")
sum_pc = summary(pca)
round(sum_pc$cont$importance[,1:10],2) # First three seems to encompass most of the variation

# PARECEU PARA MIM SÓ O PRIMEIRO, NO MÁXIMO O SEGUNDO, NÃO?

#.                     PC1    PC2    PC3    PC4    PC5    PC6    PC7    PC8    PC9   PC10
#Eigenvalue            459.36 335.06 277.69 223.43 193.34 165.17 156.17 152.57 141.03 132.05
#Proportion Explained    0.13   0.10   0.08   0.06   0.06   0.05   0.05   0.04   0.04   0.04
#Cumulative Proportion   0.13   0.23   0.31   0.38   0.43   0.48   0.53   0.57   0.61   0.65

## Neutral population structure table
PCs <- scores(pca, choices=c(1,2), display="sites", scaling=0) # I changed it for PC1 and 2 only
PopStruct <- data.frame(Population = rownames(AllFreq), PCs)
colnames(PopStruct) <- c("Population", "PC1","PC2")
#
## Table gathering all variables ##
#
Variables <- data.frame(Coordinates, PopStruct[,-1], Env)
head(Variables)

## Administrative boundaries
admin = st_as_sf(SAshp)

## Species range shapefile 
range = st_as_sf(atlantic_forest)


###.####

# 14.RDA Variable selection: forward model building procedure ####

## Null model ###
RDA0 <- rda(AllFreq ~ 1 ,  Variables) 

## Full model = Non correlated selected variables VIF ####
selected_bio_var

# Running with all variables
RDAfull <- rda(formula(paste0("AllFreq","~",paste0(selected_bio_var,collapse=" + "))), Variables) 
RsquareAdj(RDAfull)

## Stepwise procedure with ordiR2step function ###
mod <- ordiR2step(RDA0, RDAfull, Pin = 0.01, R2permutations = 1000, R2scope = T)

# Table with variable importance
mod$anova

vif.cca(RDAfull)

#Results:
#> mod$anova
#                   R2.adj  Df  AIC  F.      Pr(>F)   
#+ bio_4         0.15644  1 206.85 6.1926  0.002 **
#  + bio_19        0.20789  1 205.93 2.7537  0.002 **
#  + bio_13        0.23507  1 205.78 1.9239  0.010 **
#  <All variables> 0.25525   
          
#bio_13   bio_19    bio_4    bio_5    bio_8 
#1.395909 1.817035 1.591342 2.538837 2.952426  


#.####

# 15.RDA Variance partitioning: disentangling the drivers of genetic variation ####

## Full model #
pRDAfull <- rda(formula(paste0("AllFreq","~",paste0(selected_bio_var,collapse=" + ")," + PC1 + PC2 + Longitude + Latitude ")),  Variables)
RsquareAdj(pRDAfull)
pRDAfull_anova = anova(pRDAfull)
pRDAfull_anova
## results: explains 59% of the genetic variation in our case and highly significant: 0.001

## Pure climate model ##
pRDAclim <- rda(formula(paste0("AllFreq","~",paste0(selected_bio_var,collapse=" + ")," + Condition(Longitude + Latitude + PC1 + PC2)")),  Variables)
RsquareAdj(pRDAclim)
pRDAclim_anova = anova(pRDAclim)
pRDAclim_anova


## Pure neutral population structure model ##
pRDAstruct <- rda(formula(paste0("AllFreq","~","PC1 + PC2"," + Condition(Longitude + Latitude +", paste0(selected_bio_var,collapse=" + "),")")),  Variables)
RsquareAdj(pRDAstruct)
pRDAstruct_anova = anova(pRDAstruct)
pRDAstruct_anova

##Pure geography model ##
pRDAgeog <- rda(formula(paste0("AllFreq","~","Longitude + Latitude"," + Condition(PC1 + PC2 +", paste0(selected_bio_var,collapse=" + "),")")),  Variables)
RsquareAdj(pRDAgeog)
pRDAgeog_anova = anova(pRDAgeog)
pRDAgeog_anova
# $adj.r.squared = 0.02696289

# Check the RsquaredAdj above among models to understand the importance of geography, climate and neutral genomic variation explaining the data.
# If some variable was not important in mod$anova, you could remove it before proceeding, example: 
#selected_bio_var = c("bio01"...etc, etc)

## Correlogram ###
# check how many PCs you need at the graphic
M<-cor(Variables[,c("PC1","PC2","Latitude", "Longitude",selected_bio_var)])

# correlogram with hclust reordering
corrplot(M, type="upper", order="hclust", tl.col="black", tl.srt=45)


#.#### 

# 16.Genotype-Environment Associations RDA Part 1: identifying loci under selection ####
RDA_env=NULL
# Run RDA
RDA_env <- rda(formula(paste0("AllFreq","~",paste0(selected_bio_var,collapse=" + ")," + Condition(PC1+PC2)")),  Variables)
RsquareAdj(RDA_env)
screeplot(RDA_env, main="Eigenvalues of constrained axes")
summary(RDA_env)$concont

# $importance
# Importance of components:
#                         RDA1    RDA2    RDA3    RDA4    RDA5
#Eigenvalue            124.0409 56.5548 40.2025 33.2187 31.9706
#Proportion Explained    0.4337  0.1978  0.1406  0.1162  0.1118
#Cumulative Proportion   0.4337  0.6315  0.7721  0.8882  1.0000

# Using >80% of explanation rule 
# Run to check axis importance (needs to be in a good computer)
# signif.axis <- anova.cca(wolf.rda, by="axis", parallel=getOption("mc.cores"))

###.###

## 17.Function rdadapt ###
source("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/RDA-landscape-genomics/src/rdadapt.R")


## Running the function with K = 6
rdadapt_env<-rdadapt(RDA_env, 4) # 4 axis to get at least >80% of the variation in this case. See summary(RDA_env)$concont
sum(rdadapt_env$q.values < 0.1) # FDR of 5% = 349 ## Na literatura eu vejo em 10%

## P-values threshold after Bonferroni correction
thres_env <- 0.01/length(rdadapt_env$p.values)
#thres_env = 0.000002734482 (pi value is highly significant)

## Identifying the loci that are below the p-value threshold
outliers_RDA_swiss <- data.frame(Loci = colnames(AllFreq)[which(rdadapt_env$p.values<thres_env)], p.value = rdadapt_env$p.values[which(rdadapt_env$p.values<thres_env)], contig = unlist(lapply(strsplit(colnames(AllFreq)[which(rdadapt_env$p.values<thres_env)], split = "_"), function(x) x[1])))
outliers_RDA_swiss # Final list of candidate 12 SNPs
#write.csv(outliers_RDA_swiss, "outliers_SNPs.csv", row.names = FALSE) # save it

# Or using a false discovery rate! FAZ MAIS SENTIDO USAR ESSE, POIS É MAIS COMPARÁVEL COM O LFMM
outliers_FDR_RDA = colnames(AllFreq)[which(rdadapt_env$q.values < 0.1)]

## Top hit outlier per contig
outliers_r <- outliers_RDA_swiss[order(outliers_RDA_swiss$contig, outliers_RDA_swiss$p.value),]

## List of outlier names
outliers_rdadapt_env <- as.character(outliers_r$Loci[!duplicated(outliers_r$contig)])

## Formatting table for ggplot
locus_scores <- scores(RDA_env, choices=c(1:2), display="species", scaling="none") # vegan references "species", here these are the loci
TAB_loci <- data.frame(names = row.names(locus_scores), locus_scores)
TAB_loci$type <- "Neutral"
TAB_loci$type[TAB_loci$names%in%outliers_r$Loci] <- "Outliers"
#TAB_loci$type[TAB_loci$names%in%outliers_rdadapt_env] <- "Top outliers"
TAB_loci$type <- factor(TAB_loci$type, levels = c("Neutral", "Outliers"))
TAB_loci <- TAB_loci[order(TAB_loci$type),]
TAB_var <- as.data.frame(scores(RDA_env, choices=c(1,2), display="bp")) # pull the biplot scores

head(TAB_loci)
unique(TAB_loci$type)
unique(TAB_var)

library(extrafont)

## Plot biplot
ggplot() +
  geom_hline(yintercept=0, linetype="dashed", color = gray(.80), size=0.6) +
  geom_vline(xintercept=0, linetype="dashed", color = gray(.80), size=0.6) +
  #geom_point(data = TAB_sites, aes(x=RDA1*2, y=RDA3*2, colour = cluster_name), size = 4) +
  #scale_color_manual(values = c(c('#e41a1c','#377eb8','#4daf4a','#737373','#ff7f00','#984ea3'))) +
  geom_point(data = TAB_loci, aes(x=RDA1*20, y=RDA2*20, colour = type), size = 1.4) +
  scale_color_manual(values = c("gray90", "#F9A242FF")) +
  geom_segment(data = TAB_var*2, aes(xend=RDA1, yend=RDA2, x=0, y=0), colour="black", size=0.7, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
  geom_text(data = TAB_var, aes(x=2.5*RDA1, y=2.5*RDA2, label = selected_bio_var), size = 4.5, family = "Times") +
  xlab("RDA 1") + ylab("RDA 2")+
  #facet_wrap(~"RDA space") +
  guides(color=guide_legend(title="Locus type")) +
  theme_classic(base_size = 12, base_family = "Arial")

#################################################
## Running LFMM  ####
###################################################
# Preparing data (PCA + testing function)

# CONSEGUI FAZER RODAR O LFMM2, VOU PULAR A PARTE ABAIXO

AllFreq[1:20,1:20]

# Ajustando o modelo com todas as variáveis ambientais
lfmm2.mod <- lfmm2(input = AllFreq, env = Variables[, selected_bio_var], K = 6)

# Testando as associações
lfmm2.res <- lfmm2.test(object = lfmm2.mod, input = AllFreq, env = Variables[, selected_bio_var], linear = TRUE)

# lfmm2.res deve conter, por exemplo, p-values e z-scores para cada SNP

# Calculando o GIF a partir dos z-scores:
z.scores <- lfmm2.res$zscore
# A fórmula abaixo usa a mediana dos z^2 e a mediana da distribuição qui-quadrado (df=1)
gif_value <- median(z.scores^2) / qchisq(0.5, df = 1)

cat("Genomic Inflation Factor (GIF):", gif_value, "\n")
# Genomic Inflation Factor (GIF): 1.621776

# Histograma dos p-values brutos
hist(lfmm2.res$pvalue, 
     main = "Histograma dos p-valores (raw)", 
     xlab = "p-value", col = "lightblue", border = "white")

# Ajustando os p-valores com o GIF calculado:
adj.p <- pchisq(z.scores^2 / gif_value, df = 1, lower.tail = FALSE)
hist(adj.p, 
     main = paste("Histograma dos p-valores ajustados (GIF =", round(gif_value, 2),")"), 
     xlab = "p-value ajustado", col = "lightgreen", border = "white")

# Opcional: QQ-plot dos z-scores para verificar a calibração
qqnorm(z.scores, main = "QQ-plot dos z-scores")
qqline(z.scores, col = "red")

# Calcula os qvalues
lfmm.qv.adj = qvalue(adj.p)$qvalues

# Faz a seleção dos SNPs
lfmm.FDR.adj.pc2 <- colnames(AllFreq)[which(lfmm.qv.adj <  0.1)] # 
length(na.exclude(lfmm.FDR.adj.pc2)) # how many SNPs have an FDR na RDA < 10%? 116 SNPs
#wolf.FDR.adj.pc2[!duplicated(wolf.FDR.adj.pc2)]

# Final candidate SNPs list
cand_snp_lfmm_rda = intersect(lfmm.FDR.adj.pc2, outliers_FDR_RDA)
cand_snp_lfmm_rda = cand_snp_lfmm_rda[!duplicated(cand_snp_lfmm_rda)]
cand_snp_lfmm_rda

## FINAL LIST OF SNPS LFMM AND RDA
write.csv(cand_snp_lfmm_rda, "cand_snp_lfmm_rda.csv", row.names = FALSE) # save it


#.####
# Checking distribution of candidate SNPs across space (following close Brenda Forester's tutorial) ####

## Adaptively enriched RDA
 
# Getting candidate SNPs from the SNP dataframe
imputed_genotipes_RDA_LFMM = as.data.frame(AllFreq[,cand_snp_lfmm_rda])
#head(imputed_genotipes_RDA_LFMM,3)
colnames(imputed_genotipes_RDA_LFMM) %in% cand_snp_lfmm_rda
ncol(imputed_genotipes_RDA_LFMM)
write.csv(imputed_genotipes_RDA_LFMM, "imputed_genotipes_RDA_LFMM", row.names = T) # save it

# Some SNPs represent exactly the same variation. Depending on your goals you may want to remove repeated patterns. I do not know the implications, I realized it after several months
#imputed_genotipes_RDA_LFMM <- imputed_genotipes_RDA_LFMM[!duplicated(as.list(imputed_genotipes_RDA_LFMM))]
#ncol(imputed_genotipes_RDA_LFMM)


RDA_outliers = rda(formula(paste0("imputed_genotipes_RDA_LFMM","~",paste0(selected_bio_var,collapse=" + "))),data=Env)

p_RDA1 = round(100*(summary(RDA_env)$concont$importance[2,1]),1)
p_RDA1
p_RDA2 = round(100*(summary(RDA_env)$concont$importance[2,2]),1)
p_RDA2

## RDA biplot
TAB_loci <- as.data.frame(scores(RDA_outliers, choices=c(1:2), display="species", scaling="none"))
TAB_var <- as.data.frame(scores(RDA_outliers, choices=c(1:2), display="bp"))
ggplot() +
  geom_hline(yintercept=0, linetype="dashed", color = gray(.80), size=0.6) +
  geom_vline(xintercept=0, linetype="dashed", color = gray(.80), size=0.6) +
  geom_point(data = TAB_loci, aes(x=RDA1, y=RDA2), colour = "#EB8055FF", size = 2, alpha = 0.8) + #"#F9A242FF"
  geom_segment(data = TAB_var, aes(xend=RDA1, yend=RDA2, x=0, y=0), colour="black", size=0.4, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
  geom_text(data = TAB_var, aes(x=1.1*RDA1, y=1.1*RDA2, label = row.names(TAB_var)), size = 4, family = "Times") +
  xlab(paste0("RDA 1 ","(", p_RDA1,"%)")) + # AJUSTEI AQUI PARA IR AUTOMÁTICO
  ylab(paste0("RDA 2 ","(", p_RDA2,"%)")) +
  facet_wrap(~"Adaptively enriched RDA space") +
  guides(color=guide_legend(title="Locus type")) +
  theme_bw(base_size = 11, base_family = "Times") +
  theme(panel.grid = element_blank(), plot.background = element_blank(), panel.background = element_blank(), strip.text = element_text(size=11))

# check the percentage of the RDA 1 and 2 before the biplot
RsquareAdj(RDA_env)
screeplot(RDA_env, main="Eigenvalues of constrained axes")
summary(RDA_env)$concont


## Function to predict the adaptive index across the landscape
source("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/RDA-landscape-genomics/src/adaptive_index.R")

## Running the function for all the climatic pixels of lodgepole pine distribution range
res_RDA_proj_current <- adaptive_index(RDA = RDA_outliers, K = 3, env_pres = preds[[selected_bio_var]], range = range, method = "loadings", scale_env = scale_env, center_env = center_env)

## Vectorization of the climatic rasters for ggplot
RDA_proj <- list(res_RDA_proj_current$RDA1, res_RDA_proj_current$RDA2)
RDA_proj <- lapply(RDA_proj, function(x) rasterToPoints(x))

for(i in 1:length(RDA_proj)){
  RDA_proj[[i]][,3] <- (RDA_proj[[i]][,3]-min(RDA_proj[[i]][,3]))/(max(RDA_proj[[i]][,3])-min(RDA_proj[[i]][,3]))
}

## Adaptive genetic turnover projected across lodgepole pine range for RDA1 and RDA2 indexes
TAB_RDA <- as.data.frame(do.call(rbind, RDA_proj[1:2]))
colnames(TAB_RDA)[3] <- "value"
TAB_RDA$variable <- factor(c(rep("RDA1", nrow(RDA_proj[[1]])), rep("RDA2", nrow(RDA_proj[[2]]))), levels = c("RDA1","RDA2"))

adaptive_index_plot = ggplot(data = TAB_RDA) + 
  geom_sf(data = admin, fill=gray(.9), size=0) +
  geom_raster(aes(x = x, y = y, fill = cut(value, breaks=seq(0, 1, length.out=10), include.lowest = T))) + 
  scale_fill_viridis_d(alpha = 0.8, direction = -1, option = "A", labels = c("Negative scores","","","","Intermediate scores","","","","Positive scores")) +
  geom_sf(data = admin, fill=NA, size=0.1) +
  coord_sf(xlim = extent(atlantic_forest)[1:2], ylim = extent(atlantic_forest)[3:4], expand = FALSE) +
  xlab("Longitude") + ylab("Latitude") +
  guides(fill=guide_legend(title="Adaptive index")) +
  facet_grid(~ variable) +
  theme_bw(base_size = 11, base_family = "Times") +
  theme(panel.grid = element_blank(), plot.background = element_blank(), panel.background = element_blank(), strip.text = element_text(size=11));adaptive_index_plot


# Saving plot
pdf(paste0(outputs_path,"/adaptive_index_plot.pdf"),paper = "a4r",width = 15)
print(adaptive_index_plot)
dev.off()

# PLOTANDO OS 3 PRIMEIROS EIXOS COMO UM ÚNICO VALOR

## Suppose you extract eigenvalues from your RDA model (adjust the extraction depending on your object)
eig <- eigenvals(RDA_outliers)    # or use RDA_outliers$CCA$eig if available
weights <- eig[1:3] / sum(eig[1:3])

## Executa a função com K = 3
res_RDA_proj_current <- adaptive_index(RDA = RDA_outliers, K = 3, 
                                       env_pres = preds[[selected_bio_var]], 
                                       range = range, 
                                       method = "loadings", 
                                       scale_env = scale_env, 
                                       center_env = center_env)

## Convert each raster to points
points_RDA1 <- rasterToPoints(res_RDA_proj_current$RDA1)
points_RDA2 <- rasterToPoints(res_RDA_proj_current$RDA2)
points_RDA3 <- rasterToPoints(res_RDA_proj_current$RDA3)

## Weight the scores by their eigenvalue-based weights
weighted_RDA1 <- points_RDA1[,3] * weights[1]
weighted_RDA2 <- points_RDA2[,3] * weights[2]
weighted_RDA3 <- points_RDA3[,3] * weights[3]

## Joint normalization across all weighted scores
all_weighted <- c(weighted_RDA1, weighted_RDA2, weighted_RDA3)
min_val <- min(all_weighted)
max_val <- max(all_weighted)

norm_RDA1 <- (weighted_RDA1 - min_val) / (max_val - min_val)
norm_RDA2 <- (weighted_RDA2 - min_val) / (max_val - min_val)
norm_RDA3 <- (weighted_RDA3 - min_val) / (max_val - min_val)

## Combine points into a single dataframe (assuming coordinates are identical)
TAB_RDA <- data.frame(
  x = points_RDA1[,1],
  y = points_RDA1[,2],
  RDA1 = norm_RDA1,
  RDA2 = norm_RDA2,
  RDA3 = norm_RDA3
)

## Create the RGB composite using the weighted and jointly normalized values
TAB_RDA$rgb <- with(TAB_RDA, rgb(RDA1, RDA2, RDA3))

## Plot the weighted RGB composite map
adaptive_index_plot <- ggplot(data = TAB_RDA) +
  geom_sf(data = admin, fill = gray(0.9), size = 0) +
  geom_raster(aes(x = x, y = y, fill = rgb), interpolate = TRUE) +
  scale_fill_identity() +
  geom_sf(data = admin, fill = NA, size = 0.1) +
  coord_sf(xlim = extent(atlantic_forest)[1:2],
           ylim = extent(atlantic_forest)[3:4],
           expand = FALSE) +
  xlab("Longitude") + ylab("Latitude") +
  ggtitle("Adaptive Genetic Turnover (Weighted RGB Composite)") +
  theme_bw(base_size = 11, base_family = "Times") +
  theme(panel.grid = element_blank(),
        plot.background = element_blank(),
        panel.background = element_blank())

### NO PLOT, VAMOS TER A CONTRIBUIÇÃO DE TODOS OS EIXOS DA RDA RESUMIDOS EM UM MAPA AO INVÉS DE TER UM MAPA POR EIXO (INCLUÍ TAMBÉM O PESO DOS EIXOS, JÁ QUE POSSUEM CONTRIBUIÇOES DIFERENTES)
adaptive_index_plot


# VAMOS AGRUPAR ESSES VALORES (TALVEZ AJUDE NA INTERPRETAÇÃO)

library(NbClust)
library(dplyr)
library(ggplot2)

# Weight the RDA scores
raw_scores = summary(RDA_outliers)$sites[,1:3] 
x = summary(RDA_outliers)$sites[,1:3] 

x = as.matrix(cbind.data.frame(RDA1 = x[,1]*summary(RDA_outliers)$concont[[1]][2,1],
                               RDA2 = x[,2]*summary(RDA_outliers)$concont[[1]][2,2],
                               RDA3 = x[,3]*summary(RDA_outliers)$concont[[1]][2,3]))

# Run NbClust to determine the optimal number of clusters using kmeans. PODE DEMORAR
res <- NbClust(x, distance = "euclidean", min.nc = 2, max.nc = 6, 
               method = "kmeans", index = "all")

# Use the best partition from NbClust:
best_part <- res$Best.partition  # vector of cluster assignments
k <- max(best_part)              # optimal number of clusters

# Run kmeans for the landscape
# 'x' contains the normalized values for the three axes.
Y <- TAB_RDA[, c("RDA1", "RDA2", "RDA3")]

cl <- kmeans(Y, centers = k)

# Add the cluster assignments to your data (using best_part here)
TAB_RDA$cluster <- factor(cl$cluster)

# Compute average (R, G, B) for each cluster
cluster_colors <- TAB_RDA %>%
  group_by(cluster) %>%
  summarize(R = mean(RDA1), 
            G = mean(RDA2), 
            B = mean(RDA3)) %>%
  mutate(rgb = rgb(R, G, B))

# Create a named vector for the color mapping:
color_mapping <- setNames(cluster_colors$rgb, cluster_colors$cluster)

# Plot the clusters with discrete colors similar to the original RGB composite
clustered_plot <- ggplot(data = TAB_RDA) +
  geom_sf(data = admin, fill = gray(0.9), size = 0) +
  geom_raster(aes(x = x, y = y, fill = cluster), interpolate = TRUE) +
  #scale_fill_manual(values = color_mapping) + # depois vc mude de volta
  geom_sf(data = admin, fill = NA, size = 0.1) +
  geom_point(data=Deleg_RAD_coor,aes(x=Longitude ,y=Latitude), col="black", fill="white", size=2, shape=21,height= 0.4,width=0.4)+ ## ADIOCIONEI OS PONTOS AQUI
  coord_sf(xlim = extent(atlantic_forest)[1:2],
           ylim = extent(atlantic_forest)[3:4],
           expand = FALSE) +
  xlab("Longitude") + ylab("Latitude") +
  ggtitle("Adaptive Genetic Turnover Clusters") +
  theme_bw(base_size = 11, base_family = "Times") +
  theme(panel.grid = element_blank(),
        plot.background = element_blank(),
        panel.background = element_blank())

clustered_plot


## Function to predict genomic offset from a RDA model
source("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/RDA-landscape-genomics/src/genomic_offset.R")

# Preparing rasters for the future
future_rasters = list.files("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/Climatic_future/clipped", full.names = TRUE, pattern = "ssp")

#future_rasters = list.files("/Users/josue/Library/CloudStorage/Dropbox/scripts_GEA_Renata/Climate_variables/Climatic_future/clipped", full.names = TRUE, pattern = "ssp")

print(future_rasters)

# Get the directory path
folder_path <- dirname(future_rasters[1])
# List .tif files in the folder
list.files(folder_path, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)

library(raster)
library(magrittr)

# Function to average a list of raster stacks (averaging each layer cell-by-cell)
average_raster_stacks <- function(stack_list) {
  # Assuming all raster stacks have the same number and order of layers
  n_layers <- nlayers(stack_list[[1]])
  
  # Adjust layer names: remove leading zeros and add underscore
  layer_names <- names(stack_list[[1]])
  layer_names <- sub("^bio0*([0-9]+)$", "bio_\\1", layer_names)
  
  averaged_layers <- vector("list", n_layers)
  for(i in 1:n_layers){
    # Extract the i-th layer from each stack
    layers <- lapply(stack_list, function(x) x[[i]])
    # Create a raster stack from these layers and compute the cell-wise mean
    averaged_layers[[i]] <- mean(stack(layers))
  }
  
  averaged_stack <- stack(averaged_layers)
  names(averaged_stack) <- layer_names
  
  return(averaged_stack)
}

# Create a list to group the raster stacks by emission scenario and time period
raster_stacks_by_group <- list()

# Loop through each file in future_rasters
for(file in future_rasters){
  # Read the raster stack (each file contains all bioclimatic variables)
  r_stack <- stack(file)
  
  # Extract a grouping key from the file name: "ssp370_2041-2060" for example.
  key <- sub(".*_(ssp\\d+)_(\\d+-\\d+)_clipped\\.tif$", "\\1_\\2", basename(file))
  
  # Group the raster stacks by the extracted key
  if (!is.null(raster_stacks_by_group[[key]])) {
    raster_stacks_by_group[[key]] <- c(raster_stacks_by_group[[key]], list(r_stack))
  } else {
    raster_stacks_by_group[[key]] <- list(r_stack)
  }
}

# Average the raster stacks for each group (across models for the same emission and time period)
averaged_raster_stacks <- lapply(raster_stacks_by_group, average_raster_stacks)

# Check the names; now you can access, for example:
# averaged_raster_stacks$`ssp370_2081-2100`
names(averaged_raster_stacks)
averaged_raster_stacks$`ssp370_2041-2060`

####################################

# VER SE VAI USAR K=2 OU K=3 (ESSE K AQUI É O NÚMERO DE EIXOS DA RDA ADAPTATIVA, NÃO TEM A VER COM O NÚMERO DE CLUSTERS ANTERIOR OU DO SNMF)

# ----- Compute genomic offset objects for each scenario (as before) -----

# Moderated scenario (ssp370)
res_RDA_proj2080_ssp370 <- genomic_offset(RDA_outliers, K = 3, 
                                          env_pres = preds[[selected_bio_var]], 
                                          env_fut = averaged_raster_stacks$`ssp370_2081-2100`, 
                                          range = range, 
                                          method = "loadings", 
                                          scale_env = scale_env, 
                                          center_env = center_env)

res_RDA_proj2050_ssp370 <- genomic_offset(RDA_outliers, K = 3, 
                                          env_pres = preds[[selected_bio_var]], 
                                          env_fut = averaged_raster_stacks$`ssp370_2041-2060`, 
                                          range = range, 
                                          method = "loadings", 
                                          scale_env = scale_env, 
                                          center_env = center_env)

# Get values for plotting
offset2050_ssp370 <- rasterToPoints(res_RDA_proj2050_ssp370$Proj_offset_global)
offset2080_ssp370 <- rasterToPoints(res_RDA_proj2080_ssp370$Proj_offset_global)

# Merge both periods
RDA_proj_offset_ssp370 <- data.frame(
  rbind(offset2050_ssp370, offset2080_ssp370),
  Date = c(rep("2041-2060", nrow(offset2050_ssp370)),
           rep("2081-2100", nrow(offset2080_ssp370)))
)

colnames(RDA_proj_offset_ssp370)[3] <- "Global_offset"


# Extreme scenario (ssp585)
res_RDA_proj2080_ssp585 <- genomic_offset(RDA_outliers, K = 3, 
                                          env_pres = preds[[selected_bio_var]], 
                                          env_fut = averaged_raster_stacks$`ssp585_2081-2100`, 
                                          range = range, 
                                          method = "loadings", 
                                          scale_env = scale_env, 
                                          center_env = center_env)

res_RDA_proj2050_ssp585 <- genomic_offset(RDA_outliers, K = 3, 
                                          env_pres = preds[[selected_bio_var]], 
                                          env_fut = averaged_raster_stacks$`ssp585_2041-2060`, 
                                          range = range, 
                                          method = "loadings", 
                                          scale_env = scale_env, 
                                          center_env = center_env)

offset2050_ssp585 <- rasterToPoints(res_RDA_proj2050_ssp585$Proj_offset_global)
offset2080_ssp585 <- rasterToPoints(res_RDA_proj2080_ssp585$Proj_offset_global)

RDA_proj_offset_ssp585 <- data.frame(
  rbind(offset2050_ssp585, offset2080_ssp585),
  Date = c(rep("2041-2060", nrow(offset2050_ssp585)),
           rep("2081-2100", nrow(offset2080_ssp585)))
)
colnames(RDA_proj_offset_ssp585)[3] <- "Global_offset"


max(RDA_proj_offset_ssp370$Global_offset)
max(RDA_proj_offset_ssp585$Global_offset)

# ----- Compute a unified scale based on all genomic offset values -----
all_offsets <- c(RDA_proj_offset_ssp370$Global_offset, RDA_proj_offset_ssp585$Global_offset)
global_max_val <- ceiling(max(all_offsets))
breaks_seq <- seq(0, global_max_val, by = 0.3)
labels_seq <- c("0-0.3", paste(breaks_seq[2:(length(breaks_seq)-1)], 
                               breaks_seq[3:length(breaks_seq)], sep = "-"))


# ----- Plotting moderated scenario (ssp370) using the global scale -----
colors <- c(colorRampPalette(brewer.pal(11, "Spectral")[8:7])(3), 
            colorRampPalette(brewer.pal(11, "Spectral")[6:5])(3),
            colorRampPalette(brewer.pal(11, "Spectral")[4:3])(3),
            colorRampPalette(brewer.pal(11, "Spectral")[2:1])(3))

## if the top colors is giving a error you need to run this code
#colors <- colorRampPalette(brewer.pal(11, "Spectral"))(20)

genomic_offset_moderate <- ggplot(data = RDA_proj_offset_ssp370) + 
  geom_sf(data = admin, fill = gray(0.9), size = 0) +
  geom_tile(aes(x = x, y = y, fill = cut(Global_offset, 
                                         breaks = breaks_seq, include.lowest = TRUE)), alpha = 1) + 
  scale_fill_manual(values = colors, labels = labels_seq, 
                    guide = guide_legend(title = "Genomic offset", 
                                         title.position = "top", 
                                         title.hjust = 0.5, 
                                         ncol = 1, 
                                         label.position = "right"),
                    na.translate = FALSE) +
  geom_sf(data = admin, fill = NA, size = 0.1) +
  coord_sf(xlim = extent(atlantic_forest)[1:2], 
           ylim = extent(atlantic_forest)[3:4], 
           expand = FALSE) +
  xlab(NULL) + ylab(NULL) +
  facet_grid(~ Date) +
  theme_bw(base_size = 11, base_family = "Times") +
  theme(panel.grid = element_blank(), 
        plot.background = element_blank(), 
        panel.background = element_blank(), 
        strip.text = element_text(size = 11))

pdf(paste0(outputs_path, "/genomic_offset_ssp370.pdf"))
print(genomic_offset_moderate)
dev.off()


# ----- Plotting extreme scenario (ssp585) using the same global scale -----
genomic_offset_extreme <- ggplot(data = RDA_proj_offset_ssp585) + 
  geom_sf(data = admin, fill = gray(0.9), size = 0) +
  #geom_raster(aes(x = x, y = y, fill = cut(Global_offset, 
                                           #breaks = breaks_seq, include.lowest = TRUE)), alpha = 1)
  geom_tile(aes(x = x, y = y, fill = cut(Global_offset, 
                                       breaks = breaks_seq, include.lowest = TRUE)), alpha = 1) + 
  scale_fill_manual(values = colors, labels = labels_seq, 
                    guide = guide_legend(title = "Genomic offset", 
                                         title.position = "top", 
                                         title.hjust = 0.5, 
                                         ncol = 1, 
                                         label.position = "right"),
                    na.translate = FALSE) +
  geom_sf(data = admin, fill = NA, size = 0.1) +
  coord_sf(xlim = extent(atlantic_forest)[1:2], 
           ylim = extent(atlantic_forest)[3:4], 
           expand = FALSE) +
  xlab(NULL) + ylab(NULL) +
  facet_grid(~ Date) +
  theme_bw(base_size = 11, base_family = "Times") +
  theme(panel.grid = element_blank(), 
        plot.background = element_blank(), 
        panel.background = element_blank(), 
        strip.text = element_text(size = 11))

pdf(paste0(outputs_path, "/genomic_offset_ssp585.pdf"))
print(genomic_offset_extreme)
dev.off()


# Save the workspace image if needed
save.image(file = paste0("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/",  sp, "rdata_beggining_var_sel.rdata"))


#### END ####

