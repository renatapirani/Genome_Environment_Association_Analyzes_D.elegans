#############################################
### Download Climatic Variables Atlantic Forest
## by Josué Azevedo/Renata Pirani - jan/2025
#############################################

# Loading libraries ####
library(cowplot)     # Arrange ggplots
library(dplyr)       # Data manipulation
library(ggplot2)     # Data visualization
library(magrittr)    # Pipe operator
library(plyr)        # Data manipulation
library(tidyr)       # Data tidying
library(ggpubr)      # Publication-ready plots
library(vioplot)     # Violin plots
library(dismo)       # Species distribution modeling
library(sf)
library(terra)
library(progress)
library(maptools)    # Tools for reading and handling spatial objects
library(SDMTools)    # Species Distribution Modeling tools
library(spdep)       # Spatial dependence analysis
library(sdm)         # Species distribution modeling
library(raster)      # Raster data manipulation
library(igraph)      # Network analysis
library(scatterpie)  # Scatterpie plots for categorical data
library(sf)          # Simple features for spatial data
library(ggnewscale)  # Multiple scales in one plot
library(psych)       # Statistical analysis
library(usdm)        # Species distribution modeling
library(pegas)       # Population and Evolutionary Genetics Analysis System
library(LEA)         # Landscape and Ecological Association Studies
library(rnaturalearth)       # Natural Earth map data
library(rnaturalearthdata)   # Natural Earth map data
library(RColorBrewer)        # Color palettes
library(robust)      # Robust statistical methods
library(WMDB)        # World Mangrove Database
library(corrplot)    # Correlation plots
library(maps)        # Cartographic quality maps
library(MASS)        # Statistical analysis
library(vegan)       # Ecological analysis
library(lfmm)        # Latent factor mixed models
library(qvalue)      # Storey's q-value estimation
library(viridis)     # Color scales
library(devtools)    # Development tools
library(NbClust)     # Cluster analysis
library(ClimDatDownloadR)   # Climate data download


#####--#####

# 1. Data projections ----
oldproj <- paste0(" +init=epsg:4326") #this is WGS84 most commonly used for google earth etc. in decimal degrees
behrmannCRS <- CRS('+proj=cea +lat_ts=30') # This is an equal area projection, i.e., cells have the same area

# Defining background area for cropping the rasters from worldclim ####
atlantic_forest = st_read("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/Atlantic_Forest/Mata_Atlantica.shp")
plot(atlantic_forest)
st_crs(atlantic_forest) <- 4326

# Fix any geometry issues, if needed:
atlantic_forest <- st_make_valid(atlantic_forest)


####.####

## 2. Download the bioclimatic data for the present ----

# Define the resolution (10m, 5m, 2.5m, or 30s) and Download the data
resolution <- 5 
bioclim_data <- worldclim_global(var = "bio", res = resolution, path = "bioclim_data")

####.###

# 3. Importing Species points and some bioclimatic data ----
preds.test <- list.files(path='~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/bioclim_data/climate/wc2.1_5m',pattern='tif',full.names = T) 

# preds.test the 19 variables
preds <- stack(preds.test) # Include all variables
names(preds)

names(preds) = sub(".*_(bio_[0-9]+)$", "\\1", names(preds))
names(preds)

# test the data
plot(preds[[1]], main = "Annual Mean Temperature (BIO1)")


###.###

# 4. Reading species points ---
Deleg_RAD_coor = read.csv(paste0("~/Documents/UCLA/Project/D.elegans_GEA/scripts/inputs/samples_locality.csv"), header = TRUE)
Deleg_RAD_coor = Deleg_RAD_coor[,c("id1","Taxon_ID","Population","Longitude","Latitude")]
head(Deleg_RAD_coor)

# Getting the needed columns
colnames(Deleg_RAD_coor)= c("id1","Taxon_ID","Population","Longitude","Latitude")
coordinates(Deleg_RAD_coor) = Deleg_RAD_coor[,c("Longitude","Latitude")]
head(Deleg_RAD_coor)

# Convert SpatialPointsDataFrame to sf object
Deleg_RAD_coor <- st_as_sf(Deleg_RAD_coor)
# Set CRS (example using EPSG:4326 for WGS84)
st_crs(Deleg_RAD_coor) <- 4326

# Ensure both objects are sf objectsand Assign a CRS (e.g., WGS84, EPSG:4326)
#Deleg_RAD_coor <- st_set_crs(Deleg_RAD_coor, 4326)
atlantic_forest <- st_set_crs(atlantic_forest, 4326)

# Check the CRS
print(st_crs(Deleg_RAD_coor)) # Should show EPSG:4326
print(st_crs(atlantic_forest)) # Should show EPSG:4326
plot(Deleg_RAD_coor)

# This method keeps your data in lat/lon (EPSG:4326) 
sf_use_s2(TRUE)
inside_indices <- st_within(Deleg_RAD_coor, atlantic_forest, sparse = FALSE)
inside_indices <- apply(inside_indices, 1, any)

Deleg_RAD_coor <- Deleg_RAD_coor[inside_indices, ]

plot(atlantic_forest)


###.###

## 5. Download Future variables 

# Set your parameters
var <- "bioc"
models <- c("IPSL-CM6A-LR", "MPI-ESM1-2-HR", "MRI-ESM2-0", "UKESM1-0-LL")
ssp <- c("370", "585")
time_periods <- c("2041-2060", "2061-2080","2081-2100")
download_path <- "~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/Climatic_future/"

# Define folder for storing clipped rasters
clipped_folder <- file.path(download_path, "clipped")
if(!dir.exists(clipped_folder)) {
  dir.create(clipped_folder)
}

# Define your extent for cropping (xmin, xmax, ymin, ymax) ~ Atlantic Forest limits
clip.extent <- c(-60, -33, -31, -3)
  
# Set up progress bar
total_iterations <- length(models) * length(ssp) * length(time_periods)
pb <- progress_bar$new(total = total_iterations)
warning.messages <- character(0)
  
for(model in models) {
    for(s in ssp) {
      for(t in time_periods) {
        
        message_text <- paste("Downloading", var, "for", model, s, t)
        print(message_text)
        
        result <- tryCatch({
          # Download the full global raster using geodata's cmip6_world
          r <- cmip6_world(
            model = model,
            ssp = s,
            time = t,
            var = var,
            res = 5,
            path = download_path
          )
          
          # Crop the global raster to your study area using terra::crop()
          r_cropped <- crop(r, ext(clip.extent))
          
          # Define an output filename for the clipped raster in the distinct folder
          out_file <- file.path(clipped_folder, 
                                paste0("cmip6_", var, "_", model, "_", s, "_", t, "_clipped.tif"))
          
          # Write the clipped raster to disk
          writeRaster(r_cropped, filename = out_file, overwrite = TRUE)
          
          # Return the file path as confirmation
          out_file
        },
        error = function(e) {
          msg <- paste("Error encountered while processing", model, s, t, "\n", e)
          msg
        },
        warning = function(w) {
          msg <- paste("Warning encountered while processing", model, s, t, "\n", w)
          msg
        })
        
        # Log any warnings or errors
        if (inherits(result, "character")) {
          warning.messages <- c(warning.messages, result)
        }
        
        pb$tick()
      }
    }
}
  
# Print any warning/error messages for review
print(warning.messages)

###.###  
## 6. Test if it worked
  
# Read the downloaded (clipped) raster - choose a randow raster
clipped_raster <- rast("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/Climatic_future/clipped/cmip6_bioc_IPSL-CM6A-LR_ssp370_2041-2060_clipped.tif")

# Fix any geometry issues, if needed:
atlantic_forest <- st_make_valid(atlantic_forest)
# Reproject to the CRS of your raster:
atlantic_forest <- st_transform(atlantic_forest, crs(clipped_raster))
  
# Get country boundaries from rnaturalearth
countries <- ne_countries(scale = "medium", returnclass = "sf")
# Reproject countries to the same CRS as the raster/biome layer:
countries <- st_transform(countries, st_crs(atlantic_forest))
  
# Plot the raster and overlay the borders
plot(clipped_raster[[1]], main = "Clipped CMIP6 Data with Biome & Country Borders")
plot(st_geometry(countries), add = TRUE, border = "black", lwd = 1)
plot(st_geometry(atlantic_forest), add = TRUE, border = "red", lwd = 2)
#plot(Deleg_RAD_coor,add=TRUE)
plot(Deleg_RAD_coor, add=TRUE, pch=21, bg="blue", col="black", cex=1.5)

  
###.###

## 7. Detailed South America map - download from: https://gadm.org
SAshp <- st_read("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/Atlantic_Forest/SA/South_America.shp")
  

########## END #######


