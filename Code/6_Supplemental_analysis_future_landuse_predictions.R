# Supplemental analysis testing the affect of future urbanization scenario on wild turkey occupancy

library(tidyverse)
library(raster)
library(sf)
library(terra)
library(rnaturalearth)
library(viridis)
library(spOccupancy)
library(stars)

# read in current covariate raster
cov_layer <- rast("Spatial_files/Spatial_Covariates/cov_NLCDstack_20240820.tif")#read in raster satck
names(cov_layer) <- c("forest", "shrub", "urban","crops","grassland","water","evi","popDensity","temperature","wetland+elevation")

# read in wildlife corridor data
flwc <- st_read("Spatial_files/Florida Wildlife Corridor/Florida Wildlife Corridor 2021.shp")
wcorrid <- st_transform(flwc, 4326)

cov_layer_proj <- project(cov_layer, "+proj=longlat +ellps=WGS84", method = 'near')
plot(cov_layer_proj)

projection <- "+proj=longlat +ellps=WGS84 +no_defs" 

# now read in land use prediction
pred_2100 <- raster("Shapefiles/Predicted_land_use_change/ICLUS_v2_1_1_land_use_conus_2100.tif")

# read in land cover codes data frame
landcover_codes <- read_csv("Shapefiles/Predicted_land_use_change/land_cover_codes.csv")

# get Florida land cover to crop the prediction surfaces
us_states <- ne_states(country = "United States of America", returnclass = "sf")
FL <- us_states[us_states$name == "Florida", ]

# crop prediction to Florida
pred_terra <- rast(pred_2100)
FL_vect <- vect(FL)
FL_vect_proj <- project(FL_vect, crs(pred_terra))
pred_FL_crop <- crop(pred_terra, FL_vect_proj)

# Working/production codes from the landcover table
working_codes <- c(4, 5, 6, 7, 8)

# Create binary rasters
working_raster   <- ifel(pred_FL_crop %in% working_codes, 1, 0)

# now let's clean it up so we can bind it to our covariate layers
pred_FL_crop_reproj <- project(working_raster, cov_layer_proj, method = "near") 

# resample to pixel size of cov_layer_proj
pred_FL_crop_resampled <- resample(pred_FL_crop_reproj, cov_layer_proj[[1]], method = "near")

# Now mask with cov_layer_proj to set outside Florida to NA
pred_FL_crop_final <- mask(pred_FL_crop_resampled, cov_layer_proj[[1]])
plot(pred_FL_crop_final)

# now repeat for development
# Working/production codes from your landcover table
dev_codes <- c(11, 12, 13, 14, 15, 16, 17, 18)

# Create binary rasters
dev_raster   <- ifel(pred_FL_crop %in% dev_codes, 1, 0)

# now let's clean it up so we can bind it to our covariate layers
# Step 1: Reproject to match cov_layer_proj
pred_FL_dev_reproj <- project(dev_raster, cov_layer_proj, method = "near") 
# use "near" since it's categorical

# Use just the geometry of cov_layer_proj (first layer is fine as template)
pred_FL_dev_resampled <- resample(pred_FL_dev_reproj, cov_layer_proj[[1]], method = "near")

# Now mask with cov_layer_proj to set outside Florida to NA
pred_FL_dev_final <- mask(pred_FL_dev_resampled, cov_layer_proj[[1]])
plot(pred_FL_dev_final)
plot(cov_layer_proj[[3]])

# now let's mask out the Florida Wildlife Corridor
# Make sure raster and polygon have the same CRS
wcorrid <- st_transform(wcorrid, crs = crs(cov_layer_proj))

# Rasterize polygon for masking
mask_r <- terra::rasterize(vect(wcorrid), cov_layer_proj[[4]], field=1)

# Replace only outside polygon
cov_layer_proj[[4]] <- ifel(is.na(mask_r), pred_FL_crop_final, cov_layer_proj[[4]])

plot(cov_layer_proj[[4]])

# do the same for development
# Rasterize polygon for masking
mask_r <- terra::rasterize(vect(wcorrid), cov_layer_proj[[3]], field=1)

# Replace only outside polygon
cov_layer_proj[[3]] <- ifel(is.na(mask_r), pred_FL_dev_final, cov_layer_proj[[3]])

plot(cov_layer_proj[[3]])
plot(pred_FL_dev_final)

# let's rename the layers 
names(cov_layer_proj)[4] <- "crop"
names(cov_layer_proj)[3] <- "urban"
plot(cov_layer_proj)

# for the natural land cover types, we have to change pixels that are 1 to 0 because they are assumed to 
# be taken over by crop/urban
cov_layer_proj[[1]] <- ifel(cov_layer_proj[[1]] == 1 & cov_layer_proj[[4]] == 1, 0, cov_layer_proj[[1]])
cov_layer_proj[[2]] <- ifel(cov_layer_proj[[2]] == 1 & cov_layer_proj[[4]] == 1, 0, cov_layer_proj[[2]])
cov_layer_proj[[5]] <- ifel(cov_layer_proj[[5]] == 1 & cov_layer_proj[[4]] == 1, 0, cov_layer_proj[[5]])
cov_layer_proj[[6]] <- ifel(cov_layer_proj[[6]] == 1 & cov_layer_proj[[4]] == 1, 0, cov_layer_proj[[6]])
cov_layer_proj[[10]] <- ifel(cov_layer_proj[[10]] > 0 & cov_layer_proj[[4]] == 1, 0, cov_layer_proj[[10]])

# now let's repeat for population density
pop_den <- raster("Shapefiles/Predicted_land_use_change/SSP5_2100.tif")

# crop prediction to Florida
pop_terra <- rast(pop_den)
FL_vect_proj <- project(FL_vect, crs(pop_terra))
pred_FL_pop <- crop(pop_terra, FL_vect_proj)

# now let's clean it up so we can bind it to our covariate layers
pred_FL_pop_reproj <- project(pred_FL_pop, cov_layer_proj, method = "near") 

# resample to pixel size of cov_layer_proj
pred_FL_pop_resampled <- resample(pred_FL_pop_reproj, cov_layer_proj[[1]], method = "near")

# Now mask with cov_layer_proj to set outside Florida to NA
pred_FL_pop_final <- mask(pred_FL_pop_resampled, cov_layer_proj[[1]])
plot(pred_FL_pop_final)

# now let's mask out the Florida Wildlife Corridor
# Rasterize polygon for masking
mask_r <- terra::rasterize(vect(wcorrid), cov_layer_proj[[8]], field=1)

# Replace only outside polygon
cov_layer_proj[[8]] <- ifel(is.na(mask_r), pred_FL_pop_final, cov_layer_proj[[8]])

plot(cov_layer_proj[[8]])
plot(pred_FL_pop_final)

# now add it to the covariate layer
names(cov_layer_proj)[8] <- "popDensity"

plot(cov_layer_proj)

# Model predictions -------------------------------------------------------

# Extract all covariates at once
all_covs <- as.data.frame(cov_layer_proj, xy = TRUE)

# Standardize
# Function to scale but keep NAs
scale_keep_na <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

forest.01    <- scale_keep_na(all_covs$forest)
shrub.01     <- scale_keep_na(all_covs$shrub)
popden.01    <- scale_keep_na(all_covs$popDensity)
crops.01     <- scale_keep_na(all_covs$crop)
evi.01       <- scale_keep_na(all_covs$evi)
urban.01     <- scale_keep_na(all_covs$urban)
grassland.01 <- scale_keep_na(all_covs$grassland)
water.01     <- scale_keep_na(all_covs$water)
temp.01      <- scale_keep_na(all_covs$temp)
wetland.01   <- scale_keep_na(all_covs$wetland)

# Combine
lay1 <- cbind(1, forest.01, shrub.01, popden.01, crops.01, evi.01,
              urban.01, grassland.01, water.01, temp.01, wetland.01)
dim(lay1)

# apply mean imputation to the layers
# Function to impute NA values with the mean of the layer
impute_mean <- function(x) {
  na_mean <- mean(x, na.rm = TRUE)
  x[is.na(x)] <- na_mean
  return(x)
}

cov_matrix_no1 <- apply(lay1, 2, impute_mean)
dim(cov_matrix_no1)

# get coordinates
all_covs <- as.data.frame(cov_layer_proj, xy = TRUE, na.rm = FALSE)
coords0 <- all_covs[, c("x", "y")]
dim(coords0)

# read in occupancy model
out_sp_noIncident <- readRDS("Data/Intermediate_data/out_sp_noIncident.rds")

out.pred1_ne15 <- predict(out_sp_noIncident, cov_matrix_no1, coords0)

# create data frame
plot.dat1_ne15 <- data.frame(x = coords0[,1], 
                             y = coords0[,2], 
                             mean.psi = apply(out.pred1_ne15$psi.0.samples, 2, mean), 
                             sd.psi = apply(out.pred1_ne15$psi.0.samples, 2, sd), 
                             stringsAsFactors = FALSE)

saveRDS(plot.dat1_ne15, file = "Data/Intermediate_data/future_landuse_2.rds")


# Visualize the data ------------------------------------------------------

## Occupancy map ------------------------------------------------------

# create shapefile object
spatial_brit <- st_as_sf(plot.dat1_ne15, 
                         coords = c("x", "y"),  # specify coordinate columns
                         crs = 4326)   

# Get US states at high resolution
us_states <- ne_states(country = "United States of America", returnclass = "sf")
FL <- us_states[us_states$name == "Florida", ]
plot(st_geometry(FL))
FL <- st_transform(FL, crs = st_crs(spatial_brit))

bri_within <- spatial_brit[st_intersects(spatial_brit, FL, sparse = FALSE)[,1], ]

bri_final <- as.data.frame(bri_within)

# Extract coordinates
coords <- st_coordinates(bri_within)

# Combine coordinates with attribute(s)
df <- cbind(coords, bri_within[, c("mean.psi", "sd.psi")])

# Convert to stars object
dat.stars_brit <- st_as_stars(df, dims = c("X", "Y"))

# dissolve the wate shapefile
water <- as.data.frame(cov_layer_proj[[6]], xy=TRUE)
water1 <- na.omit(water)
water2 <- water1[water1$water>0,]
water_sp <- st_as_sf(water2, coords=c("x", "y"), crs=4326)

water_dissolved <- water_sp %>%
  mutate(variable=1) %>%
  group_by(variable) %>%
  summarize(geometry = st_union(geometry), .groups = "drop")

# read in FWC regions
fwc_regions <- st_read("Shapefiles/FWC_Regions/dividing_line.shp")
fwc_regions <- st_transform(fwc_regions, crs = 4326)


ggplot() +
  geom_stars(data = dat.stars_brit, aes(x = X, y = Y, fill = mean.psi)) +
  scale_fill_viridis(option="B", na.value='transparent') +
  geom_sf(data=water_sp$geometry, col="grey80", size=0.0005)+
  labs(x = 'Easting', y = 'Northing', fill = '')+
  # FWC polygons
  geom_sf(data = fwc_regions, color = "white", lwd = 2) +
  geom_sf(data = fwc_regions, fill = NA, lwd = 1.2) +
  
  #theme_bw()+
  theme(panel.background = element_blank())+
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15, color = "black"),
        axis.title.x = element_text(size = 20, vjust = 0.2),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15))

ggsave('Figures/FigS6A.png', height = 7, width = 8, dpi=400,
       units = 'in')

bri_final <- dat.stars_brit
summary(bri_final$sd.psi)#multiplied sd.psi 2.581977795 to scale it between 0 & 1
#sd occupancy
ggplot() +
  geom_stars(data = dat.stars_brit, aes(x = X, y = Y, fill =sd.psi*2.581977795)) +
  scale_fill_viridis(option="B", na.value='transparent') +
  geom_sf(data=water_sp$geometry, col="grey80", size=0.0005)+
  labs(x = 'Easting', y = 'Northing', fill = '')+
  
  # FWC polygons
  geom_sf(data = fwc_regions, color = "white", lwd = 2) +
  geom_sf(data = fwc_regions, fill = NA, lwd = 1.2) +
  
  theme(panel.background = element_blank())+
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15, color = "black"),
        axis.title.x = element_text(size = 20, vjust = 0.2),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15))

ggsave('Figures/Additional_Figures/FigureS6_sd_plot.png', height = 7, width = 8, dpi=400,
       units = 'in')

## Compare - Inside versus Outside ------------------------------------------------------

flwc <- st_read("Spatial_files/Florida Wildlife Corridor/Florida Wildlife Corridor 2021.shp")
wcorrid <- st_transform(flwc, 4326)

# state-wide occupancy variation inside versus outside the FLWC
us_states <- ne_states(country = "United States of America", returnclass = "sf")
FL <- us_states[us_states$name == "Florida", ]
plot(st_geometry(FL))
FL <- st_transform(FL, crs = st_crs(spatial_brit))

bri_final <- as.data.frame(bri_within)
pred.sfbrit <- st_as_sf(bri_final) 
pred.sfbrit1 <- pred.sfbrit %>%
  st_set_crs(4326)

dim(bri_final)

#inside corridor
wcorrid <- st_make_valid(wcorrid)
incorr <- lengths(st_intersects(pred.sfbrit1,wcorrid))>0
incor_occ <- as.data.frame(bri_final[incorr,])
dim(incor_occ)

incor_occ$wcorrid <- "Inside"

#outside corridor
outcorr <- lengths(st_intersects(pred.sfbrit1,wcorrid))==0
outcor_occ <- as.data.frame(bri_final[outcorr,])
dim(outcor_occ)

outcor_occ$wcorrid <- "Outside"

#combine
allpreds <- rbind(incor_occ, outcor_occ)
allpreds$wcorrid <- as.factor(allpreds$wcorrid)

preds_sumary <- allpreds %>% 
  dplyr::group_by(wcorrid) %>% 
  dplyr::summarise(mean=mean(mean.psi), sd=mean(sd.psi))

# compute CI for the means
dim(allpreds)
n <- 167557

xbar_in <- 0.404
sd_in <- 0.252

xbar_out <- 0.190
sd_out <- 0.161

margin_in <- qt(0.975,df=n-1)*sd_in/sqrt(n)
lower_in <- xbar_in - margin_in
upper_in <- xbar_in + margin_in

margin_out <- qt(0.975,df=n-1)*sd_out/sqrt(n)
lower_out <- xbar_out - margin_out
upper_out <- xbar_out + margin_out

allpreds$wcorrid <- factor(allpreds$wcorrid, levels=c("Outside", "Inside"))

mean.psi.mod <- glm(mean.psi~wcorrid, family = gaussian(), data = allpreds)
summary(mean.psi.mod)
AIC(mean.psi.mod)
r2(mean.psi.mod)
sim_res <- simulateResiduals(mean.psi.mod)
plot(sim_res)

allpreds$wcorrid <- factor(allpreds$wcorrid, levels=c("Inside", "Outside"))

viol_occup <- ggplot(allpreds, aes(x=wcorrid, y=mean.psi, color=wcorrid, fill = wcorrid)) + 
  geom_violin(trim=TRUE)+
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  scale_color_manual(values = c("Inside" = "grey10", "Outside" = "grey10"))+
  geom_boxplot(width=0.2, fill="white")+
  labs(title="",x="FLWC", y = "Occupancy")+
  theme_bw() 

viol_occup + theme(axis.text = element_text(size = 20, colour = 'black'),
                   axis.title = element_text(size=24),
                   legend.position = "none") 

ggsave("Figures/FigS6B.png", height = 7, width = 7)
