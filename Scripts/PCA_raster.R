#############################################
### PCA raster for the Worldclim variables
## created by Renata Pirani - july/2025
#############################################


# Load required libraries
library(raster)
library(sf)
library(ggplot2)
library(RStoolbox)  # for raster PCA
library(terra)


# 1. Load the raster stack of WorldClim BIO variables
# Assume the files are named bio1.tif, bio2.tif, ..., bio19.tif
bio_files <- list.files(path = "~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/bioclim_data/climate/wc2.1_5m",
                        pattern = "wc2\\.1_5m_bio_[0-9]+\\.tif$", full.names = TRUE)
bio_stack <- stack(bio_files)


# 2. Load the Atlantic Forest shapefile (e.g., .shp of the biome)
atlantic_forest <- st_read("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/Atlantic_Forest/Mata_Atlantica.shp")

# First, check the CRS of your raster stack
crs(bio_stack)
# Example output: "+proj=longlat +datum=WGS84 +no_defs"

# Assign the CRS to the shapefile (replace with correct CRS if known)
st_crs(atlantic_forest) <- crs(bio_stack)

# Now you can transform it safely (only needed if bio_stack is in a different CRS)
atlantic_forest <- st_transform(atlantic_forest, crs(bio_stack))

# 3. Crop and mask the raster to Atlantic Forest
bio_crop <- crop(bio_stack, extent(atlantic_forest))
bio_masked <- mask(bio_crop, atlantic_forest)

# 4. Perform PCA using RStoolbox
pca_result <- rasterPCA(bio_masked, nSamples = 10000, spca = TRUE)  # spca = scaled PCA

# 5. Extract the first principal component
pc1 <- pca_result$map[[1]]

# 6. Plot PC1 using base plot
plot(pc1, main = "First Principal Component (PC1) - Atlantic Forest")

# Optional: ggplot version (convert raster to dataframe)
pc1_df <- as.data.frame(pc1, xy = TRUE, na.rm = TRUE)
ggplot(pc1_df, aes(x = x, y = y, fill = PC1)) +
  geom_raster() +
  scale_fill_viridis_c() +
  coord_fixed() +
  labs(title = "First Principal Component (PC1) - Atlantic Forest",
       fill = "PC1") +
  theme_minimal()

## save as a raster to use at Qgis
writeRaster(pc1,
            filename = "~/Documents/UCLA/Project/D.elegans_GEA/scripts/Climate_variables/bioclim_data/pc1_atlantic_forest.tif",
            filetype = "GTiff",
            overwrite = TRUE)


