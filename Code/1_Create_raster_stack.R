# Create land cover raster stack

library(dplyr)
library(ggplot2)
library(sf)
library(raster)
library(terra)
library(rnaturalearth)
library(dismo)            
library(maxnet)          
library(rgdal)
library(RColorBrewer)
library(colorspace)
library(readr)

# read in the land cover data
# this file is not provided in the repository because it is too large to push to GitHub
lulc <- raster('Spatial_files/Spatial_Covariates/fl_nlcd.tif')

# read in population data
# this file is not provided in the repository because it is too large to push to GitHub
popnew <- raster('Spatial_files/Spatial_Covariates/popnew.tif')

# extract forest, crops, and urban layers form the lulc raster
lulc <- as.factor(lulc) #convert to factors
land_cover <- levels(lulc)[[1]]
land_cover[,"landcover"] <- c("water","urban","urban","urban","urban",
                              "bare","forest","forest","forest","shrub","herbs","pasture","crops",
                              "wetlandveg","wetlandveg")

# forest
reclass.vector <- c(rep(0,1), rep(0,1), rep(0,1), rep(0,1), rep(0,1),
                    rep(0,1), rep(1,1),rep(1,1), rep(1,1), rep(0,1),rep(0,1),rep(0,1),rep(0,1),
                    rep(0,1),rep(0,1))

lulc.levels <- levels(lulc)[[1]]
reclass.mat <- cbind(lulc.levels, reclass.vector)
reclass.mat

forest <- reclassify(lulc, reclass.mat)
plot(forest)

# shrub/scrub
reclass.vector_sh <-  c(rep(0,1), rep(0,1), rep(0,1), rep(0,1), rep(0,1),
                        rep(0,1), rep(0,1),rep(0,1), rep(0,1), rep(1,1),rep(0,1),rep(0,1),rep(0,1),
                        rep(0,1),rep(0,1))

lulc.levels_sh <- levels(lulc)[[1]]
reclass.mat_sh <- cbind(lulc.levels_sh, reclass.vector_sh)
reclass.mat_sh

shrubs <- reclassify(lulc, reclass.mat_sh)
plot(shrubs)

# water
reclass.vector_w <- c(rep(1,1), rep(0,1), rep(0,1), rep(0,1), rep(0,1),
                      rep(0,1), rep(0,1),rep(0,1), rep(0,1), rep(0,1),rep(0,1),rep(0,1),rep(0,1),
                      rep(0,1),rep(0,1)) 

lulc.levels_w <- levels(lulc)[[1]]
reclass.mat_w <- cbind(lulc.levels_w, reclass.vector_w)
reclass.mat_w

water <- reclassify(lulc, reclass.mat_w)
plot(water)

# builts areas
reclass.vector_built <- c(rep(0,1), rep(1,1), rep(1,1), rep(1,1), rep(1,1),
                          rep(0,1), rep(0,1),rep(0,1), rep(0,1), rep(0,1),rep(0,1),rep(0,1),rep(0,1),
                          rep(0,1),rep(0,1))


lulc.levels_built <- levels(lulc)[[1]]
reclass.mat_built <- cbind(lulc.levels_built, reclass.vector_built)
reclass.mat_built

built_areas <- reclassify(lulc, reclass.mat_built)
plot(built_areas)

# crops
reclass.vector1 <- c(rep(0,1), rep(0,1), rep(0,1), rep(0,1), rep(0,1),
                     rep(0,1), rep(0,1),rep(0,1), rep(0,1), rep(0,1),rep(0,1),rep(0,1),rep(1,1),
                     rep(0,1),rep(0,1))

lulc.levels1 <- levels(lulc)[[1]]
reclass.mat1 <- cbind(lulc.levels1, reclass.vector1)
reclass.mat1

crops <- reclassify(lulc, reclass.mat1)
plot(crops)

# pasture/called 'grassland' in the stack
reclass.vector2 <- c(rep(0,1), rep(0,1), rep(0,1), rep(0,1), rep(0,1),
                     rep(0,1), rep(0,1),rep(0,1), rep(0,1), rep(0,1),rep(0,1),rep(1,1),rep(0,1),
                     rep(0,1),rep(0,1))

lulc.levels2 <- levels(lulc)[[1]]
reclass.mat2 <- cbind(lulc.levels2, reclass.vector2)
reclass.mat2

pasture <- reclassify(lulc, reclass.mat2)
plot(pasture)

# wetland veg
reclass.vector_wet <- c(rep(0,1), rep(0,1), rep(0,1), rep(0,1), rep(0,1),
                        rep(0,1), rep(0,1),rep(0,1), rep(0,1), rep(0,1),rep(0,1),rep(0,1),rep(0,1),
                        rep(1,1),rep(1,1)) 

lulc.levels_wet <- levels(lulc)[[1]]
reclass.mat_wet <- cbind(lulc.levels_wet, reclass.vector_wet)
reclass.mat_wet

wetland <- reclassify(lulc, reclass.mat_wet)
plot(wetland)

# Re-sampling layers so they have the same resolution
# We will use the population raster as a reference 

trees_layer <- resample(x=forest, y=popnew, "ngb")
shrub_layer <- resample(x=shrubs, y=popnew, "ngb")
water_layer <- resample(x=water, y=popnew, "ngb")
built_layer <- resample(x=built_areas, y=popnew, "ngb")
crop_layer <- resample(x=crops, y=popnew, "ngb")
grassland_layer <- resample(x=pasture, y=popnew, "ngb")
evi_layer <- resample(x=evinew, y=popnew, "bilinear")
wetland_layer <- resample(x=wetland, y=popnew, "ngb")

# create a raster stack/brick

compareRaster(tree_layer, shrub_layer, built_layer, crop_layer, grassland_layer, water_layer, evi_layer, pop_layer,wetland_layer)#true

cov_layers <- stack(tree_layer, shrub_layer, built_layer, crop_layer, grassland_layer, water_layer, evi_layer, pop_layer, wetland_layer)
names(cov_layers) <- c("forest", "shrub", "urban","crops","grassland","water","evi","popDensity", "wetland")

# next, incorporate elevation and climatic variables into the raster stack

# read in elevation file
# this file is not provided as it is too large to push to GitHub
elevation <- raster("Spatial_files/Spatial_Covariates/elevation.tif")

# read in weather variables
temp <- raster("Spatial_files/Spatial_Covariates/meantempfl.tif")
precip <- raster("Spatial_files/Spatial_Covariates/meanprecipfl.tif")

elevation <- crop(elevation, extent(precip))

temp <- projectRaster(temp, crs=crs(cov_layer))
precip <- projectRaster(precip, crs=crs(cov_layer))
elev <- projectRaster(elevation, crs=crs(cov_layer))

# resample the data to map the cov_layer
temp_aligned <- resample(temp, cov_layer, method="bilinear")
precip_aligned <- resample(precip, cov_layer, method="bilinear")
elevation_aligned <- resample(elev, cov_layer, method="bilinear")

cov_layer <- addLayer(cov_layer, temp_aligned, precip_aligned)
cov_layer <- addLayer(cov_layer, temp_aligned, precip_aligned, elevation_aligned)

# check to make sure the layers are integrated into the cov_layer
plot(cov_layer)

# combine the elevation and wetland map
wetland_elevation <- mask(cov_layer[[12]], cov_layer[[9]], maskvalue=NA)
cov_layer[[12]][cov_layer[[9]] == 0] <- 0

# crop to florida
us_states <- ne_states(country = "united states of america", returnclass = "sf")
FL <- us_states[us_states$name == "Florida",]
FL <- FL$geometry[1]
FL <- st_transform(FL, CRS("+proj=aea +lat_0=24 +lon_0=-84 +lat_1=24 +lat_2=31.5 +x_0=400000 +y_0=0 +datum=NAD83 +units=m +no_defs "))
FL <- as(FL, "Spatial")

wetlandcropped <- mask(cov_layer[[12]], FL)

plot(wetlandcropped)

# now update cov_layer 
cov_layer_updated <- addLayer(cov_layer, wetlandcropped)

cov_layer_updated <- subset(cov_layer_updated, c(1:8,10,13))

plot(cov_layer_updated)

# save the raster
terra::writeRaster(cov_layer_updated, "Spatial_files/Spatial_Covariates/cov_NLCDstack_20240820.tif", overwrite=TRUE)