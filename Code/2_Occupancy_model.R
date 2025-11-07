# Calculate Wild Turkey occupancy using eBird data

# load libraries
library(tidyverse)
library(auk)
library(lubridate)
library(sf)
library(dggridR)
library(unmarked)
library(raster)
library(ebirdst)
library(MuMIn)
library(AICcmodavg)
library(fields)
library(mapdata)
library(spOccupancy)
library(bayesplot)
library(stars)
library(coda)
library(MCMCvis)
library(data.table)
library(viridis)
library(rnaturalearth)

# define functions
select <- dplyr::select
projection <- raster::projection

# read in eBird data
presence <- readRDS("Data/eBird_data/WITU_Presence_data_US-FL.RDS")
allebird <- readRDS("Data/eBird_data/WITU_Checklists_data_US-FL.RDS")

# add an integer field for Wild Turkey observed yes (1) or no (0)
ebird_w_turkey <- left_join(allebird, 
                            presence %>% 
                              select(sampling_event_identifier, common_name, scientific_name, observation_count), 
                            by=c("sampling_event_identifier"))

ebird_w_turkey$species_observed <- as.integer(ifelse(is.na(ebird_w_turkey$common_name), 0, 1))

# let's see how many species presence data we have
nrow(ebird_w_turkey[ebird_w_turkey$species_observed==1,])/nrow(ebird_w_turkey[ebird_w_turkey$species_observed==0,])*100
# only 1.83%!

# add year column
ebird_w_turkey$year <- year(ymd(ebird_w_turkey$observation_date))
ebird_w_turkey$month <- month(ymd(ebird_w_turkey$observation_date))

# convert time_observations_started to decimal hours since midnight
ebird_w_turkey$time_observations_started <- hms(ebird_w_turkey$time_observations_started)
ebird_w_turkey$time_observations_started_tsm <- lubridate::hour(ebird_w_turkey$time_observations_started) + lubridate::minute(ebird_w_turkey$time_observations_started) / 
  60 + lubridate::second(ebird_w_turkey$time_observations_started) / 3600

# convert data to julian date
ebird_w_turkey$julian <- ymd(ebird_w_turkey$observation_date)
ebird_w_turkey$julian <- julian(ebird_w_turkey$julian)
ebird_w_turkey$week <- week(ebird_w_turkey$observation_date)

# read in prediction surfaces
cov_layer <- stack("Spatial_files/Spatial_Covariates/cov_NLCDstack_20240820.tif")#read in raster satck
names(cov_layer) <- c("forest", "shrub", "urban","crops",
                      "grassland","water","evi","popDensity",
                      "temp", "wetland")

plot(cov_layer)


# Data Preparation --------------------------------------------------------

# get habitat values
ebird_sp1 <- st_as_sf(ebird_w_turkey, coords=c("longitude", "latitude"), crs=4326)
cov_raster1 <- projectRaster(cov_layer, crs = st_crs(ebird_sp1)$proj4string)

coords <- st_coordinates(ebird_sp1)
cov_values <- extract(cov_raster1, coords)

# Add the extracted values to the sf data frame
binded_ebird <- cbind(ebird_sp1, cov_values)
ebird_filtered1 <- filter(binded_ebird,
                          number_observers <= 5,
                          year %in% c(2020,2021,2022,2023),
                          month %in% c(6, 7, 8),
                          protocol_type %in% c("Stationary", "Traveling"))

ebird_filtered1 <- as.data.frame(ebird_filtered1)
save(ebird_filtered1, file = "ebird_no_incidental_filtered_muziNLCD.rds")

# subset data for occupancy modeling using the filter_repeat_visits() function in the auk package
# to document presence/absence, we want to only examine eBird lists where the same observer visited a site at least twice within a yera
occ_1 <- filter_repeat_visits(ebird_filtered1, 
                              min_obs = 2, max_obs = 10, 
                              annual_closure = TRUE,
                              date_var = "observation_date",
                              site_vars = c("geometry", "observer_id"))

# get only data with complete cases of all covariates
occ11 <- occ_1 %>%  
  filter(complete.cases(forest),
         complete.cases(shrub),
         complete.cases(urban),
         complete.cases(crops),
         complete.cases(grassland),
         complete.cases(water),
         complete.cases(evi),
         complete.cases(popDensity),
         complete.cases(wetland),
         complete.cases(temp),
         complete.cases(n_observations),
         complete.cases(time_observations_started_tsm),
         complete.cases("duration_minutes"),
         complete.cases("effort_distance_km"),
         complete.cases("number_observers"),
         complete.cases("julian"))

# subsample checklists using a hexagonal grid
# to do this, we are following this example: https://cornelllabofornithology.github.io/ebird-best-practices/encounter.html

set.seed(123)

# generate hexagonal grid with ~ 5 km betweeen cells
dggs <- dgconstruct(spacing = 5)

sf_point11 <- st_sfc(occ11$geometry, crs = 4326) # Create an sf geometry column

#Convert to sf object
sf_point_obj11 <- st_sf(geometry = sf_point11)

#Extract coordinates
coords11 <- st_coordinates(sf_point_obj11)
longitude <- coords11[1:nrow(coords11), "X"]
latitude <- coords11[1:nrow(coords11), "Y"]

occ11_data <- cbind(occ11, longitude, latitude)

#get hexagonal cell id for each site
occ_cell1 <- occ11_data %>% 
  mutate(cell = dgGEO_to_SEQNUM(dggs, longitude, latitude)$seqnum,
         Year = year(observation_date),
         Week = week(observation_date))

#sample one checklist per grid cell per year
#sample detection/non-detection independently
ebird_year1 <- occ_cell1 %>% 
  filter(species_observed==0) %>%
  group_by(Year,Week, cell) %>% 
  sample_n(size = 1) %>% 
  ungroup()%>%
  group_by(geometry) %>%
  sample_n(size=1) %>%
  ungroup()

ebird_year1 <- rbind(ebird_year1,(occ_cell1 %>% filter(species_observed==1)))

ebird_year1 <- ebird_year1 %>%
  group_by(geometry) %>%
  sample_n(size=1) %>%
  select(-cell) %>%
  ungroup()


# now lets see the percentage of presence checklists
nrow(ebird_year1[ebird_year1$species_observed==1,])/nrow(ebird_year1[ebird_year1$species_observed==0,])*100

# create a site id for each row of data 
ebird_year1$site_id <- 1:nrow(ebird_year1)

# format the data for occupancy modeling
occ_wide_year1 <- format_unmarked_occu(ebird_year1, 
                                       site_id="site",
                                       response="species_observed",
                                       site_covs=c("n_observations", 
                                                   "geometry", "forest", "shrub",
                                                   "urban","crops","grassland","water",
                                                   "evi","popDensity","temp",
                                                   "wetland"),
                                       obs_covs=c("time_observations_started_tsm",
                                                  "duration_minutes", 
                                                  "effort_distance_km", 
                                                  "number_observers", 
                                                  "julian"))


occ_umyear1 <- formatWide(occ_wide_year1, type="unmarkedFrameOccu")
str(occ_umyear1)


# determine the covariates
impute_mean <- function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE)
  return(x)
}

det.covs_year <- apply(occ_umyear1@obsCovs, 2, impute_mean)
dim(det.covs_year)

occ.covs_year <- occ_umyear1@siteCovs[,3:12]
dim(occ.covs_year)

# get the coordinates
coor_year <- st_coordinates(occ_umyear1@siteCovs$geometry)
longitude1 <- coor_year[1:nrow(coor_year), "X"]
latitude1 <- coor_year[1:nrow(coor_year), "Y"]

coords_year <- data.frame(longitude=longitude1, latitude=latitude1)
dim(coords_year)


# combine data
data_year_list1 <- list(y=occ_umyear1@y, occ.covs=occ.covs_year, 
                        det.covs=as.data.frame(det.covs_year),coords=coords_year
)

# Convert coordinates to numeric and remove site
data_year_list1$coords <- as.data.frame(lapply(data_year_list1$coords[,1:2], as.numeric))

saveRDS(data_year_list1, "Data/Intermediate_data/data_year_noIncidental_list.rds")


# set up occupancy and detection formulas
occ.formula <- ~ scale(forest) + scale(shrub) + scale(popDensity) + scale(crops) + 
  scale(evi) + scale(urban) + scale(grassland) + scale(water) +
  scale(temp) + scale(wetland)
det.formula <- ~ scale(julian) + I(scale(julian)^2) + scale(time_observations_started_tsm) + scale(duration_minutes) + 
  scale(effort_distance_km) + scale(number_observers)

# run the occupancy model
out_sp_noIncident <- spPGOcc(occ.formula = occ.formula, 
                             det.formula = det.formula, 
                             data = data_year_list1, 
                             n.batch=500,
                             batch.length = 25,
                             NNGP = TRUE, 
                             n.neighbors = 5, 
                             n.thin = 10, 
                             n.burn = 5000, 
                             n.chains = 3,
                             n.report = 100)

saveRDS(out_sp_noIncident, "Data/Intermediate_data/out_sp_noIncident.rds")
summary(out_sp_noIncident)
out_sp_noIncident$rhat$beta

# plot the data
color_scheme_set("red")
mcmc_intervals(out_sp_noIncident$beta.samples, pars = c("scale(forest)","scale(shrub)","scale(popDensity)",
                                                     "scale(crops)","scale(evi)","scale(urban)","scale(grassland)",
                                                     "scale(water)", "scale(temp)", "scale(wetland)"),
               prob = 0.9, 
               prob_outer = 0.9725, 
               point_est = "mean",
               inner_size = 1.5,
               outer_size = 0.5)

plot(out_sp_noIncident$beta.samples, density=FALSE)
plot(out_sp_noIncident$alpha.samples, density=FALSE)

# test different nearest neighbor values
# n.neighbor=10
out_sp_n.nei10 <- spPGOcc(occ.formula = occ.formula, 
                              det.formula = det.formula, 
                              data = data_year_list1, 
                              n.batch=500,
                              batch.length = 25,
                              NNGP = TRUE, 
                              n.neighbors = 10, 
                              n.thin = 10, 
                              n.burn = 5000, 
                              n.chains = 3,
                              n.report = 100)
summary(out_sp_n.nei10)
out_sp_n.nei10$rhat$beta
 
# n.neighbor=15
out_sp_n.nei15 <- spPGOcc(occ.formula = occ.formula, 
                           det.formula = det.formula, 
                           data = data_year_list1, 
                           n.batch=500,
                           batch.length = 25,
                           NNGP = TRUE, 
                           n.neighbors = 15, 
                           n.thin = 10, 
                           n.burn = 5000, 
                           n.chains = 3,
                           n.report = 100)
summary(out_sp_n.nei15)
out_sp_n.nei15$rhat$beta

# check occupancy parameters
plot(out_sp_n.nei15$beta.samples, density=FALSE)
plot(out_sp_n.nei15$alpha.samples, density=FALSE)
 
# Examine model predictions
# get each cov layer and transform into a data frame
set.seed(123)
evi <- as.data.frame(cov_raster1[[7]], xy=TRUE)
forest <- as.data.frame(cov_raster1[[1]], xy=TRUE)
grassland <- as.data.frame(cov_raster1[[5]], xy=TRUE)
wetland <- as.data.frame(cov_raster1[[10]], xy=TRUE)
popDensity <- as.data.frame(cov_raster1[[8]], xy=TRUE)
crops <- as.data.frame(cov_raster1[[4]], xy=TRUE)
shrub <- as.data.frame(cov_raster1[[2]], xy=TRUE)
urban <- as.data.frame(cov_raster1[[3]], xy=TRUE)
water <- as.data.frame(cov_raster1[[6]], xy=TRUE)
temp <- as.data.frame(cov_raster1[[9]], xy=TRUE)

coords0 <- water[,c(1:2)]
dim(coords0)

forest1 <- semi_join(forest, coords0, by = c("x", "y"))
crops1 <- semi_join(crops, coords0, by = c("x", "y"))
poDensity1 <- semi_join(popDensity, coords0, by = c("x", "y"))
evi1 <- semi_join(evi, coords0, by = c("x", "y"))
urban1 <- semi_join(urban, coords0, by = c("x", "y"))
shrub1 <- semi_join(shrub, coords0, by = c("x", "y"))
grassland1 <- semi_join(grassland, coords0, by = c("x", "y"))
water1 <- semi_join(water, coords0, by = c("x", "y"))
wetland1 <- semi_join(wetland, coords0, by = c("x", "y"))
temp1 <- semi_join(temp, coords0, by = c("x", "y"))

# standardize values
forest.01 <- (forest1 - mean(data_year_list1$occ.covs[,1]))/sd(data_year_list1$occ.covs[,1])
shrub.01 <- (shrub1 - mean(data_year_list1$occ.covs[,2]))/sd(data_year_list1$occ.covs[,2])
popden.01 <- (poDensity1 - mean(data_year_list1$occ.covs[,8]))/sd(data_year_list1$occ.covs[,8])
crops.01 <- (crops1 - mean(data_year_list1$occ.covs[,4]))/sd(data_year_list1$occ.covs[,4])
evi.01 <- (evi1 - mean(data_year_list1$occ.covs[,7]))/sd(data_year_list1$occ.covs[,7])
urban.01 <- (urban1 - mean(data_year_list1$occ.covs[,3]))/sd(data_year_list1$occ.covs[,3])
grassland.01 <- (grassland1 - mean(data_year_list1$occ.covs[,5]))/sd(data_year_list1$occ.covs[,5])
water.01 <- (water1 - mean(data_year_list1$occ.covs[,6]))/sd(data_year_list1$occ.covs[,6])
wetland.01 <- (wetland1 - mean(data_year_list1$occ.covs[,10]))/sd(data_year_list1$occ.covs[,10])
temp.01 <- (temp1 - mean(data_year_list1$occ.covs[,9]))/sd(data_year_list1$occ.covs[,9])

# combine layers
lay1 <- cbind(1, forest.01$forest, shrub.01$shrub, popden.01$popDensity, crops.01$crops, evi.01$evi,
              urban.01$urban, grassland.01$grassland, water.01$water,
              temp.01$temp, wetland.01$wetland)

# apply mean imputation to the layers
# Function to impute NA values with the mean of the layer
impute_mean <- function(x) {
  na_mean <- mean(x, na.rm = TRUE)
  x[is.na(x)] <- na_mean
  return(x)
}

cov_matrix_no1 <- apply(lay1, 2, impute_mean)
dim(cov_matrix_no1)

# predict values
out.pred1_ne15 <- predict(out_sp_noIncident, cov_matrix_no1, coords0)

# make into a data frame
plot.dat1_ne15 <- data.frame(x = coords0$x, 
                             y = coords0$y, 
                             mean.psi = apply(out.pred1_ne15$psi.0.samples, 2, mean), 
                             sd.psi = apply(out.pred1_ne15$psi.0.samples, 2, sd), 
                             stringsAsFactors = FALSE)

save(plot.dat1_ne15, file = "Data/Intermediate_data/occ_temp_wetland_elev.rds")

# make into a stars object for plotting
allpredata2 <- plot.dat1_ne15
pred.star2 <- st_as_stars(allpredata2, dims = c('x', 'y'))

# remove prediction points outside Florida boundary
spatial_df2 <- st_as_sf(
  allpredata2,
  coords = c("x", "y"),
  crs = 4326  # EPSG code for WGS84
)

# get map of Florida
us_states <- ne_states(country = "united states of america", returnclass = "sf")
FL <- us_states[us_states$name == "Florida",]
FL <- FL$geometry[1]
FL <- st_transform(FL, CRS("+proj=longlat +ellps=WGS84 +towgs84=0,0,0,0,0,0,0 +no_defs"))
FL <- as(FL, "Spatial")
plot(FL)

pre_within <- spatial_df2[!is.na(over(spatial_df2, as(FL, "SpatialPolygons"))), ]

pre_final <- as.data.frame(pre_within)
head(pre_final)

# plotting trimmed prediction as the star object
dat.stars <- st_as_stars(pre_final, dims = c('x', 'y'))

# occupancy map
ggplot() +
  geom_stars(data = dat.stars, aes(x = x, y = y, fill = mean.psi)) +
    scale_fill_viridis(option="B", na.value='transparent') +
  labs(x = 'Easting', y = 'Northing', fill = '',
       title = 'Occupancy Estimate') +
  theme_bw()+
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20, vjust = -0.5),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15))



ggsave('Fig2A.png', height = 7, width = 8,
       units = 'in')

# sd occupancy map
ggplot() +
  geom_stars(data = dat.stars, aes(x = x, y = y, fill = sd.psi)) +
   scale_fill_viridis(option="B", na.value='transparent') +
  labs(x = 'Easting', y = 'Northing', fill = '',
       title = 'SD') +
  theme_bw()+
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20, vjust = -0.5),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15))

ggsave('FigS3B.png', height = 7, width = 8,
       units = 'in')


