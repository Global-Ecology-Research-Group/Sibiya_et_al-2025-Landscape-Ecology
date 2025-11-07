# Using an integrated model to model wild turkey abundance using three data sources.

#for manual installation: install.packages("INLA_23.09.09.zip", repos=NULL, type="win.binary")
#install.packages("INLA",repos=c(getOption("repos"),INLA="https://inla.r-inla-download.org/R/stable"), dep=TRUE)
#remotes::install_github("ropensci/USAboundaries")
#library("devtools")
library(INLA)
library(rnaturalearth)
library(sf)
library(terra)
library(PointedSDMs)
library(tidyr)
library(dplyr)
library(purrr)
library(ggplot2)
library(scales)
library(viridis)
library(readr)
library(lubridate)
library(raster)
library(dggridR)
library(inlabru)
library(patchwork)
library(leaflet)
library(intSDM)
library(pROC)
library(tibble)
library(MLmetrics)

# read in land cover raster stack
cov_layer <- rast("Spatial_files/Spatial_Covariates/cov_NLCDstack_20240820.tif")
names(cov_layer) <- c("forest", "shrub", "urban","crops","grassland","water","evi","popDensity","temperature","wetland+elevation")

# project data to WGS 84
cov_layer_proj <- project(cov_layer, "+proj=longlat +ellps=WGS84", method = 'near')
plot(cov_layer_proj)

projection <- "+proj=longlat +ellps=WGS84 +no_defs" 

# rescale evi, popDensity, temp, and wetland+elevation so they are on similar scales
cov_layer_proj[[7]] <- terra::app(cov_layer_proj[[7]], function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))
cov_layer_proj[[8]] <- terra::app(cov_layer_proj[[8]], function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))
cov_layer_proj[[9]] <- terra::app(cov_layer_proj[[9]], function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))
cov_layer_proj[[10]] <- terra::app(cov_layer_proj[[10]], function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))

# add names back
names(cov_layer_proj) <- c("forest", "shrub", "urban","crops","grassland","water","evi","popDensity","temperature","wetland_elevation")

plot(cov_layer_proj)

# Prep Occupancy Data -------------------------------------------------------------------

## eBird -------------------------------------------------------------------

# read in data - ebird with covariates and WITU_presence_data
presence <- readRDS("Data/eBird_data/WITU_Presence_data_US-FL.RDS")
allebird <- readRDS("Data/eBird_data/WITU_Checklists_data_US-FL.RDS")

# add an integer field for Wild Turkey observed yes (1) or no (0)
ebird_w_turkey <- left_join(allebird, 
                            presence %>% 
                              dplyr::select(sampling_event_identifier, common_name, scientific_name, observation_count), 
                            by=c("sampling_event_identifier"))
ebird_w_turkey$species_observed <- as.integer(ifelse(is.na(ebird_w_turkey$common_name), 0, 1))

# filter the ebird data
ebird_w_turkey <- ebird_w_turkey %>%
  mutate(date=ymd(ebird_w_turkey$observation_date),
         year=year(date),
         month=month(date)) %>%
  filter(number_observers <= 5,
         year %in% c(2020,2021,2022,2023),
         month %in% c(6, 7, 8),
         protocol_type %in% c("Stationary", "Traveling"),
         duration_minutes < 300,
         effort_distance_km < 5)


# convert time_observations_started to decimal hours since midnight
ebird_w_turkey$time_observations_started <- hms(ebird_w_turkey$time_observations_started)
ebird_w_turkey$TIME_OBSERVATIONS_STARTED_TSM <- lubridate::hour(ebird_w_turkey$time_observations_started) + lubridate::minute(ebird_w_turkey$time_observations_started) / 
  60 + lubridate::second(ebird_w_turkey$time_observations_started) / 3600

# convert data to julian date
ebird_w_turkey$julian <- ymd(ebird_w_turkey$observation_date)
ebird_w_turkey$julian <- yday(as.Date(ebird_w_turkey$julian))

ebird_filtered <- filter(ebird_w_turkey,
                         complete.cases(TIME_OBSERVATIONS_STARTED_TSM),
                         complete.cases(duration_minutes),
                         complete.cases(effort_distance_km),
                         complete.cases(number_observers),
                         complete.cases(julian))

# select relevant data columns
ebird_filtered <- ebird_filtered %>%
  dplyr::select(pres, julian, effort_distance_km, duration_minutes,
                number_observers, TIME_OBSERVATIONS_STARTED_TSM, latitude, longitude)

# get counts of presence and absence data
nrow(ebird_filtered)
ebird_filtered %>%
  group_by(species_observed) %>%
  dplyr::summarise(count=n())

# covert to shapefile
ebird_sf <- st_as_sf(ebird_filtered, coords=c("longitude", "latitude"), crs=4326)

# subsample to 5km hexagon grid
dggs <- dgconstruct(spacing = 5)

sf_points <- st_sfc(ebird_sf$geometry, crs = 4326) # Create an sf geometry column

#Convert to sf object
sf_point_obj <- st_sf(geometry = sf_points)

#Extract coordinates
coord <- st_coordinates(sf_point_obj)
longitude <- coord[1:nrow(coord), "X"]
latitude <- coord[1:nrow(coord), "Y"]

ebird_data <- cbind(ebird_sf, longitude, latitude)

#get hexagonal cell id for each site
count_cell <- ebird_data %>% 
  mutate(cell = dgGEO_to_SEQNUM(dggs, longitude, latitude)$seqnum)

#check distribution of observations per cell
count_cell$pres <- 1        
obs_per_cell <- as.data.frame(count_cell %>% 
                                group_by(cell) %>% 
                                summarise(obs=sum(pres)))

summary(obs_per_cell$obs)
ggplot(obs_per_cell, aes( x= obs ) ) + 
  geom_histogram( bins=100)

#get one samples per year/Month/cell of absence points
count_cell_abs <- count_cell %>%
  filter(species_observed==0)

count_year_abs <-as.data.frame(count_cell_abs %>% 
                             group_by(year,month,cell) %>% 
                             sample_n(size = 1, replace = TRUE) %>% 
                             ungroup())

# bind with presence checklists
count_cell_pres <- count_cell %>%
  filter(species_observed==1)

count_year <- rbind(count_year_abs, count_cell_pres)

# let's see how much data this removed
nrow(count_year)/nrow(ebird_sf)*100
# this removed ~80% of the data

ebird_sf_f <- st_as_sf(count_year, coords=c("longitude", "latitude"), crs=4326)
plot(ebird_sf_f)

# remove points outside the FL boundary
us_states <- ne_states(country = "United States of America", returnclass = "sf")
FL <- us_states[us_states$name == "Florida", ]
plot(st_geometry(FL))
FL_sf <- st_transform(FL, crs = st_crs(ebird_sf_f))

ebird_sf <- st_intersection(ebird_sf_f, FL_sf)
plot(ebird_sf)

# clean the data
ebird_sf <- ebird_sf %>%
  dplyr::select(-effort_area_ha) %>%
  dplyr::select(species_observed, julian, effort_distance_km, duration_minutes,
                number_observers, TIME_OBSERVATIONS_STARTED_TSM)

# let's get a count of presence/absence
ebird_df <- as.data.frame(ebird_sf)
ebird_df %>%
  group_by(species_observed) %>%
  dplyr::summarise(count=n())

# Assume ebird_sf is an sf object with POINT geometries
coords <- st_coordinates(ebird_sf)

# Combine coordinates with attributes
ebird_df <- ebird_sf %>%
  st_drop_geometry() %>%         # drop the geometry column
  bind_cols(as.data.frame(coords))  # add X/Y columns

# Rename columns if you like
colnames(ebird_df)[(ncol(ebird_df)-1):ncol(ebird_df)] <- c("longitude", "latitude")

# Check
head(ebird_df)

write_csv(ebird_df %>% filter(species_observed==1), "data/Intermediate_data/ebird_subsampled.csv")

## iNaturalist -------------------------------------------------------------

# read in iNaturalist data
inat <- read_tsv("Data/iNaturalist_data/iNaturalist_Wild_Turkey_Observations.csv")

# remove coordinates with high uncertainty and select months Jun-Aug
inat <- inat %>% 
  filter(coordinateUncertaintyInMeters < 1000,
         month %in% c(6,7,8))
nrow(inat)

inaturalist <- inat[, c(22,23,30)]
names(inaturalist)[c(1,2,3)] <- c("lat","lon", "date")
iNat <- inaturalist[,c(2,1,3)]
head(iNat)

# format date as numeric - Julian Day
iNat <- iNat %>%
  mutate(
    date = case_when(
      date == "2022-07-11 00:00:00" ~ "2022-07-11 01:00:00",
      date == "2022-06-04 00:00:00" ~ "2022-06-04 01:00:00",
      TRUE ~ as.character(date)  # Convert other dates to character if necessary
    )
  )

iNat$julianday <- yday(ymd_hms(iNat$date))
iNat$julianday2 <- yday(ymd(iNat$date))
iNat <- iNat %>%
  mutate(julianday = coalesce(julianday, julianday2)) %>%
  dplyr::select(-julianday2)
iNat$Month <- month(iNat$date)
iNat$Year <- year(iNat$date)

inat_sf <- st_as_sf(iNat, coords=c("lon", "lat"), crs=4326)
plot(inat_sf)

# resample iNaturalist points so there is only one location per 5km grid
dggs <- dgconstruct(spacing = 5)

sf_points <- st_sfc(inat_sf$geometry, crs = 4326) # Create an sf geometry column

#Convert to sf object
sf_point_obj <- st_sf(geometry = sf_points)

#Extract coordinates
coord <- st_coordinates(sf_point_obj)
longitude <- coord[1:nrow(coord), "X"]
latitude <- coord[1:nrow(coord), "Y"]

inat_data <- cbind(inat_sf, longitude, latitude)

#get hexagonal cell id for each site
count_cell <- inat_data %>% 
  mutate(cell = dgGEO_to_SEQNUM(dggs, longitude, latitude)$seqnum)

#check distribution of observations per cell
count_cell$pres <- 1        
obs_per_cell <- as.data.frame(count_cell %>% 
                                group_by(cell) %>% 
                                summarise(obs=sum(pres)))

summary(obs_per_cell$obs)
ggplot(obs_per_cell, aes( x= obs ) ) + 
  geom_histogram( bins=50)
# most points are in a unique cell

#get one samples per year/Month/cell
count_year <-as.data.frame(count_cell %>% 
                             group_by(Year,Month,cell) %>% 
                             sample_n(size = 1, replace = TRUE) %>% 
                             ungroup())

# let's see how much data this removed
nrow(count_year)/nrow(iNat)*100
# just 10% of the data

# julianday to julian
count_year <- count_year %>%
  rename(julian=julianday)

write_csv(count_year, "Data/Intermediate_data/iNat_subsampled.csv")

inat_sf <- st_as_sf(count_year, coords=c("longitude", "latitude"), crs=4326)
plot(inat_sf)

## FWC ---------------------------------------------------------------------

#fwc with scaled distance to road and road density
fwc_samp_wthroad <- read.csv("Data/FWC_data/fwc_data.csv", header = TRUE)
head(fwc_samp_wthroad)

# clean the data
fwcsamp <- fwc_samp_wthroad %>%
  dplyr::select(X, Y, road_values, Date, count) %>%
  rename(lon=X, lat=Y) %>%
  filter(complete.cases(road_values))
dim(fwcsamp)

# chnage date to Julian Day
fwcsamp$julian <- yday(mdy(fwcsamp$Date))

# remove counts of 0 and 200 
fwcsamp <- fwcsamp %>%
  filter(count > 0 & count < 200)

# save the data
write_csv(fwcsamp, "Data/Intermediate_data/fwc_cleaned.csv")

# convert to shapefile
fwc_samp_sf <- st_as_sf(fwcsamp, coords=c("lon", "lat"), crs=4326)
plot(fwc_samp_sf)

data_list_points <- list(ebird = ebird_sf, fwc = fwc_samp_sf, inat = inat_sf)
str(data_list_points)

# Create a Mesh -----------------------------------------------------------

#create mesh based on state boundary

FL <- USAboundaries::us_states(states = "Florida")
FL <- FL$geometry[1]
FL <- as(FL, "Spatial")
FL_sf <- st_as_sf(FL)
FL_sf <- st_transform(FL_sf, crs="+proj=longlat +ellps=WGS84")

maxedge = c(0.1, 0.24)
cutoff = 0.2

mesh <- inla.mesh.2d(boundary = inla.sp2segment(FL_sf),
                         cutoff = cutoff/10, #prevent mesh from place each point in distinct triangles
                         max.edge = maxedge*1.5,#controls triangle size
                         offset = c(0.05, 0.1), #controls extension of the domain in or outwards
                         crs = st_crs(FL_sf)) 

ggplot() +
  gg(mesh) +
  theme_classic()

# Examine the raw data ----------------------------------------------------

# ebird based on presence/absence
ebird_sf_pres <- ebird_sf %>%
  mutate(PA=ifelse(ebird_sf$species_observed==0, "Absent", "Present")) %>%
  mutate(as.factor(species_observed))

(ebird_plot <- ggplot() +
  geom_sf(data = FL_sf, fill = NA, color = "black") +  
  geom_sf(data = ebird_sf_pres, aes(color = as.factor(PA))) +      
  scale_color_viridis_d(name="Presence") +                        
  theme_minimal() +                                 
  ggtitle("eBird") +
  theme(plot.title = element_text(hjust = 0.5),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank()))

# iNaturalist
(inat_plot <- ggplot() +
  geom_sf(data = FL_sf, fill = NA, color = "black") +  
  geom_sf(data = inat_sf, color="darkgreen") +                          
  theme_minimal() +                                 
  ggtitle("iNaturalist") +
  theme(plot.title = element_text(hjust = 0.5),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank()))

# FWC sampling
fwc_samp_sf <- fwc_samp_sf %>% arrange(count)
(fwc_plot <- ggplot() +
  geom_sf(data = FL_sf, fill = NA, color = "black") +  
  geom_sf(data = fwc_samp_sf, aes(color = count)) +  # Keep count as continuous
  scale_color_viridis_c(name = "Count", trans="log10") +            # Use continuous scale
  theme_minimal() +  
  ggtitle("FWC") +
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  ))

combined_plot <- ebird_plot + inat_plot + fwc_plot +
  plot_layout(ncol=2)
combined_plot

ggsave('Figures/Additional_Figures/data_used_in_abundance_calculation.png', height = 6, width = 8,
       units = 'in')  

# Fit the model -----------------------------------------------------------

# to fit the model, we used the following tutorial: https://cran.r-project.org/web/packages/PointedSDMs/vignettes/Setophaga.html

data_mesh <- startISDM(data_list_points, 
                          Projection = projection,
                          Mesh = mesh,
                          responsePA = 'species_observed',
                          Boundary=FL_sf$geometry,
                          responseCounts = 'count',
                          pointCovariates = c("ebird$TIME_OBSERVATIONS_STARTED_TSM",
                                              "ebird$effort_distance_km",
                                              "ebird$duration_minutes",
                                              "ebird$number_observers",
                                              "ebird$julian",
                                              "fwc$julian",
                                              "inat$julian"), 
                          spatialCovariates = cov_layer_proj)
saveRDS(data_mesh, "Data/Intermediate_data/data_mesh_1.5_raw.RDS")
data_mesh <- readRDS("Data/Intermediate_data/data_mesh_1.5_raw.RDS")

data_mesh$changeComponents()

#running a second spatial field for iNat and FWC data to account for spatial bias 
data_mesh$addBias(datasetNames = c('fwc', 'inat'))# poor prediction without specifying FWC bias

data_mesh$specifySpatial(Bias=TRUE,
                            prior.sigma=c(5,0.05),
                            prior.range=c(0.05,0.05)) 


# add s shared sptial effect to speed up calculations
data_mesh$specifyRandom(copyModel = list(beta = list(fixed = TRUE)))

model_mesh <- fitISDM(data_mesh, options = list(control.inla = list(int.strategy = 'eb'),
                                                      safe = TRUE))
summary(model_mesh)

saveRDS(data_mesh, "Data/Intermediate_data/data_mesh_1.5.RDS")
saveRDS(model_mesh, "Data/Intermediate_data/model_mesh_1.5_up.RDS")

data_mesh <- readRDS("Data/Intermediate_data/data_mesh_1.5.RDS")
model_mesh <- readRDS("Data/Intermediate_data/model_mesh_1.5_up.RDS")

pred_mesh <- predict(model_mesh,
                       mesh = mesh,
                       mask = FL_sf,
                       predictor = TRUE,
                       fun = 'linear',
                       n.samples = 1000)

saveRDS(pred_mesh, "Data/Intermediate_data/predict_mesh_1.5.RDS")
pred_mesh <- readRDS("Data/Intermediate_data/predict_mesh_1.5.RDS")

pred_coods <- st_coordinates(pred_mesh$predictions$geometry)
longitude <- pred_coods[1:nrow(pred_coods), "X"]
latitude <- pred_coods[1:nrow(pred_coods), "Y"]

cods <- data.frame(longitude=longitude, latitude=latitude)
two_pred <- cbind(pred_mesh, cods)


#_______scale estimates
two_pred$Intensity_mean <- rescale(two_pred$predictions.mean)
two_pred$Intensity_sd <- rescale(two_pred$predictions.sd)

#____mean intensity

# get water to overlay the map
# Convert the water raster to a data frame
water_points <- as.data.frame(cov_layer_proj[[6]], xy = TRUE)

# Filter points where water == 1
water_points_filtered <- water_points %>%
  filter(water == 1)

ggplot() + 
  geom_raster(data = two_pred, 
              aes(x = longitude, y = latitude, fill = Intensity_mean)) +
  scale_fill_viridis(option="B", na.value = 'transparent', name = "Mean") +  # Change legend title
  theme_bw(base_size = 18) + 
  geom_point(data = water_points_filtered, 
             aes(x = x, y = y), 
             color = "grey", alpha = 0.5, size = 0.1) +
  theme(
    panel.grid = element_blank(),  # Remove grid lines
    axis.text = element_blank(),  # Remove axis text
    axis.ticks = element_blank(), # Remove axis ticks
    axis.title = element_blank(),  # Remove axis titles
    panel.border = element_blank()
  ) +
  labs(title = 'Relative Abundance')


ggsave('Figures/Figure2B.png', height = 6, width = 8,
       units = 'in')  

#_____sd intensity
ggplot() + 
  geom_raster(data = two_pred, 
              aes(x = longitude, y = latitude, fill = Intensity_sd)) +
  scale_fill_viridis(option="B", na.value = 'transparent', name = "SD") +  # Change legend title
  theme_bw(base_size = 18) + 
  geom_point(data = water_points_filtered, 
             aes(x = x, y = y), 
             color = "grey", alpha = 0.5, size = 0.1) +
  theme(
    panel.grid = element_blank(),  # Remove grid lines
    axis.text = element_blank(),  # Remove axis text
    axis.ticks = element_blank(), # Remove axis ticks
    axis.title = element_blank(),  # Remove axis titles
    panel.border = element_blank()
  ) +
  labs(title = 'Relative Abundance')

ggsave('Figures/FigS3B.png', height = 6, width = 8,
       units = 'in')

# Model Evaluation --------------------------------------------------------

# set up a spatial blocked cross-validation
data_mesh$spatialBlock(k = 5, rows_cols = c(10, 10), seed=123, plot = TRUE) + theme_bw()

spatialBlocked <- blockedCV(data_mesh)

spatialBlocked

# Use dataset out to see the effect of each dataset on the model results
dataset_out <- datasetOut(model=model_mesh, dataset=c('ebird','fwc','inat'), predictions=TRUE)
dataset_out

saveRDS(dataset_out, "Data/Intermediate_data/dataset_out_1.5.RDS")

dataset_out <- readRDS("Data/Intermediate_data/dataset_out_1.5.RDS")


# let's examine area under the curve for each dataset
pred_mesh$predictions$rescaled_mean <- rescale(pred_mesh$predictions$mean)

# run the model without eBird data, then use eBird to test the model predictions
data_list_points_noebird <- list(fwc = fwc_samp_sf, inat = inat_sf)

data_mesh_noeBird <- startISDM(data_list_points_noebird, 
                          Projection = projection,
                          Mesh = mesh,
                          Boundary=FL_sf$geometry,
                          responseCounts = 'count',
                          pointCovariates = c("fwc$julian",
                                              "inat$julian"), 
                          spatialCovariates = cov_layer_proj)

data_mesh_noeBird$changeComponents()

#running a second spatial field for iNat and FWC data to account for spatial bias 
data_mesh_noeBird$addBias(datasetNames = c('fwc', 'inat'))# poor prediction without specifying FWC bias

data_mesh_noeBird$specifySpatial(Bias=TRUE,
                            prior.sigma=c(5,0.05),
                            prior.range=c(0.05,0.05))


# add s shared sptial effect to speed up calculations
data_mesh_noeBird$specifyRandom(copyModel = list(beta = list(fixed = TRUE)))

model_mesh_noebird <- fitISDM(data_mesh_noeBird, options = list(control.inla = list(int.strategy = 'eb'),
                                                      safe = TRUE))
summary(model_mesh_noebird)

pred_mesh_noebird <- predict(model_mesh_noebird,
                        mesh = mesh,
                        mask = FL_sf,
                        predictor = TRUE,
                        fun = 'linear',
                        n.samples = 1000)

# Ensure both layers use the same CRS
st_crs(data_list_points$ebird) <- st_crs(pred_mesh_noebird$predictions)

pred_mesh_noebird$predictions$rescaled_mean <- rescale(pred_mesh_noebird$predictions$mean)

# Find nearest prediction point for each eBird observation
ebird_with_preds <- st_join(
  data_list_points$ebird,
  pred_mesh_noebird$predictions %>% dplyr::select(rescaled_mean),  # or select(mean, sd, median, etc.)
  join = st_nearest_feature
)

roc_obj_ebird <- pROC::roc(response = ebird_with_preds$species_observed, 
                           predictor = ebird_with_preds$rescaled_mean)
pROC::auc(roc_obj_ebird)

predicted_labels <- ifelse(ebird_with_preds$rescaled_mean >= 0.5, 1, 0)

Precision(y_pred = predicted_labels, y_true = ebird_with_preds$species_observed)
Recall(y_pred = predicted_labels, y_true = ebird_with_preds$species_observed)
F1_Score(y_pred = predicted_labels, y_true = ebird_with_preds$species_observed)

# Compare Mesh Sizes ------------------------------------------------------

# this section cannot be run because the model files are too large to store on GitHub
# to repate this analysis, users my rerun previous code, specifying mesh sizes as 2.5 and 2, respecitively

model2.5 <- readRDS("Data/Intermediate_data/model_mesh_2.5.RDS")
model2 <- readRDS("Data/Intermediate_data/model_meshTwo.RDS")
model1.5 <- readRDS("Data/Intermediate_data/model_mesh_1.5.RDS")

# create a data frame with the mean, lower and upper quantile
fixed_effects2.5 <- data.frame(variables=model2.5$names.fixed, mean=model2.5$summary.fixed$mean,
                            lower=model2.5$summary.fixed$`0.025quant`, upper=model2.5$summary.fixed$`0.975quant`,
                            mesh="2.5")

fixed_effects2 <- data.frame(variables=model2$names.fixed, mean=model2$summary.fixed$mean,
                               lower=model2$summary.fixed$`0.025quant`, upper=model2$summary.fixed$`0.975quant`,
                               mesh="2")

fixed_effects1.5 <- data.frame(variables=model1.5$names.fixed, mean=model1.5$summary.fixed$mean,
                             lower=model1.5$summary.fixed$`0.025quant`, upper=model1.5$summary.fixed$`0.975quant`,
                             mesh="1.5")

fixed_effects_comb <- rbind(fixed_effects2.5, fixed_effects2, fixed_effects1.5)

# clean up the data
fixed_effects_comb <- fixed_effects_comb %>%
  filter(!variables %in% c("fwc_intercept", "inat_intercept", "ebird_intercept")) %>%
  mutate(variables=case_when(
    variables == "shrub" ~ "Shrub",
    variables == "crops" ~ "Crops",
    variables == "urban" ~ "Urban",
    variables == "evi" ~ "EVI",
    variables == "wetland_elevation" ~ "Wetland and Elevation",
    variables == "forest" ~ "Forest",
    variables == "grassland" ~ "Grassland",
    variables == "water" ~ "Water",
    variables == "temperature" ~ "Temperature",
    variables == "popDensity" ~ "Population Density"
  ))

fixed_effects_comb$mesh <- factor(fixed_effects_comb$mesh, levels=c("2.5", "2", "1.5"))

ggplot(fixed_effects_comb, aes(x = mesh, y = mean, color = mesh)) +
  geom_point(size = 4) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, size = 1.5) +
  coord_flip() +
  labs(
    x = "Mesh Size",
    y = "Estimate"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", size = 1.5) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 24, face = "bold"),        # Title text size
    axis.title = element_text(size = 22),                      # Axis titles text size
    axis.text = element_text(size = 20),                       # Axis labels text size
    strip.text = element_text(size = 20, face = "bold"),       # Facet title size
    axis.ticks.y = element_blank(),                             # Remove y-axis ticks
    legend.position = "none"
  ) +
  facet_wrap(
    ~ variables, 
    nrow = 4
  ) +
  scale_color_manual(values = c("red", "blue", "purple"))

ggsave("Figures/Additional_Figures/Fixed_Effects_multiple_mesh.jpeg", height=8, width=12, units="in")


# Test different priors ---------------------------------------------------

# read in different combinations of priors to test
priors <- read_csv("Data/Intermediate_data/priors_to_test.csv")

results <- list()

for (i in seq_len(nrow(priors))) {
  p <- priors[i, ]
  
  data_mesh <- readRDS("Data/Intermediate_data/data_mesh_1.5_raw.RDS")
  data_mesh$changeComponents()
  data_mesh$addBias(datasetNames = c('fwc', 'inat'))
  
  data_mesh$specifySpatial(
    Bias = TRUE,
    prior.sigma = c(p$sig_val, p$sig_prob),
    prior.range = c(p$range_val, p$range_prob)
  )
  
  data_mesh$specifyRandom(copyModel = list(beta = list(fixed = TRUE)))
  
  fit <- fitISDM(
    data_mesh,
    options = list(control.inla = list(int.strategy = 'eb'),
                   safe = TRUE)
  )
  
  result <- list(
    priors = p,
    fit = fit,
    summary = summary(fit)
  )
  
  # unique filename based on i or priors
  saveRDS(
    result, 
    file = paste0(
      "Data/Intermediate_data/different_priors/sensitivity_result_", 
      i, "_sigma", p$sig_val, "_range", p$range_val, ".rds"
    )
  )
  
  message(
    "Saved model ", i, " of ", nrow(priors), 
    " (sigma=", p$sig_val, ", range=", p$range_val, ")"
  )
}

# read in results
# these results are not provided in the repository because they are too large to push
priors_files <- list.files("Data/Intermediate_data/different_priors", full.name=TRUE)

results <- lapply(priors_files, readRDS)

# pull out model results
fixed_effects_all <- purrr::map_dfr(seq_along(results), function(i) {
  res <- results[[i]]
  fe <- as.data.frame(res$summary$fixed)
  fe$variables <- rownames(res$summary$fixed)
  
  fe %>%
    dplyr::select(variables,
                  mean,
                  lower = `0.025quant`,
                  upper = `0.975quant`) %>%
    mutate(
      model_id = paste0("M", i),   # unique model ID
      sig_val = res$priors$sig_val,
      sig_prob = res$priors$sig_prob,
      range_val = res$priors$range_val,
      range_prob = res$priors$range_prob
    )
})

# clean up variable names
fixed_effects_all <- fixed_effects_all %>%
  filter(!grepl("intercept", variables)) %>%
  mutate(variables = case_when(
    variables == "shrub" ~ "Shrub",
    variables == "crops" ~ "Crops",
    variables == "urban" ~ "Urban",
    variables == "evi" ~ "EVI",
    variables == "wetland_elevation" ~ "Wetland",
    variables == "forest" ~ "Forest",
    variables == "grassland" ~ "Grassland",
    variables == "water" ~ "Water",
    variables == "temperature" ~ "Temperature",
    variables == "popDensity" ~ "Human Population",
    TRUE ~ variables
  ))

# plot the data
ggplot(fixed_effects_all, aes(x = mean, y = model_id)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.3, color = "black", alpha = 0.7) +
  geom_point(size = 2, color = "black") +
  facet_wrap(~ variables, scales = "free_x") +
  theme_bw() +
  xlab("Mean (95% CRI)") +
  ylab("Model ID") +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10, colour = 'black'),
    axis.title = element_text(size = 12),
    axis.text.y = element_blank(),      # remove tick labels
    axis.ticks.y = element_blank()     # remove tick marks
  )

ggsave("Figures/FigS2.jpeg", height=8, width=8, units="in")
