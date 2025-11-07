# create figures presented in article 
# additionally, compare occupancy, relative abundance, and productivity inside and outside the corridor

library(ggplot2)
library(sp)
library(viridis)
library(sf)
library(ggspatial)
library(terra)
library(stars)
library(raster)
library(dplyr)
library(glmmTMB)
library(lme4)
library(AER)
library(performance)
library(DHARMa)
library(tidyr)
library(rnaturalearth)
library(scales)
library(coda)
library(MCMCvis)

# Figure 1 ----------------------------------------------------------------

## Figure 1A ----------------------------------------------------------------

# Fig 1: data/ hypotheses figure
FL_state <- st_read("Spatial_files/FL_state_shapefile/Florida_counties.shp")
corridor <- st_read("Spatial_files/Florida Wildlife Corridor/Florida Wildlife Corridor 2021.shp")
corrid <- st_transform(corridor, 4326)
plot(corrid$geometry, col='grey60')

# a portion of the observations,included in Fig 1.

# ebird
pa_ebird <- read.csv("Data/Intermediate_data/ebird_all_obs.csv") #prepared in excel, using eBird_data from eBird occupancy model
dim(pa_ebird)

pa_ebird <- pa_ebird %>% 
  rename(longitude=LONGITUDE, latitude=LATITUDE)

#grab a portion of eBird points
s_ebird <- sample(1:4,size=nrow(pa_ebird),replace=TRUE,prob=c(0.25,0.25,0.25,0.25))
cods1_eb <- pa_ebird[s_ebird==1,]
dim(cods1_eb)

cods1_eb$Source <- 'eBird'

# iNaturalist
inat <- read.csv("Data/Intermediate_data/inat_all_obs.csv")
names(inat)
names(inat)[c(22,23)] <- c("latitude","longitude")


inat$Source <- 'iNaturalist'
dim(inat)

# fwc
fwc <- read.csv("Data/Intermediate_data/fwc_brood_subsampled_corrid.csv", header = TRUE)
dim(fwc)

# there are too many fwc points to neatly display on a map, so we will grab a subset to map
s_fwc <- sample(1:4,size=nrow(fwc),replace=TRUE,prob=c(0.25,0.25,0.25,0.25))
cods1_fwc <- fwc[s_fwc==1,]
head(cods1_fwc)

cods1_fwc$Source <- 'FWC'
dim(cods1_fwc)

colnames(cods1_eb)
all_cods <- rbind(cods1_eb[,c(3,4,20)], cods1_fwc[,c(8,9,13)], inat[,c(22,23,51)])
tail(all_cods)

coordinates(all_cods) <- ~longitude+latitude
all_cods <- st_as_sf(all_cods)
all_cods <- st_set_crs(all_cods, 4326)

# read in FWC regions
fwc_regions <- st_read("Spatial_files/FWC_Regions/dividing_line.shp")
fwc_regions <- st_transform(fwc_regions, crs = 4326)

all_cods %>% 
  ggplot() + 
  geom_sf(data = FL_state, aes(fill = "FL")) +
  geom_sf(data = corrid$geometry, aes(fill = "FLWC")) +
  scale_fill_manual(values = c("FL"="white","FLWC"="darkolivegreen4")) + 
  labs(x = 'Easting', y = 'Northing', fill = '')+
  geom_sf(aes(fill = Source, col=Source), size=0.6)+
  scale_color_manual(values =c("skyblue","darkorchid4","goldenrod2"))+ 
  
  # FWC polygons
  geom_sf(data = fwc_regions, color="white", lwd = 2.3) +
  geom_sf(data = fwc_regions, color="black", lwd = 1.2) +
  
  theme_bw()+
  
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15, color = "black"),
        axis.title.x = element_text(size = 20, vjust = -0.5),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  
  ggspatial::annotation_scale(
    location = "bl",
    bar_cols = c("grey20", "white"),
    line_width = 1,
    height = unit(0.25, "cm"),
    pad_x = unit(0.25, "cm"),
    pad_y = unit(0.25, "cm"),
    text_pad = unit(0.15, "cm"),
    text_cex = 1.0,
    tick_height = 0.6
  ) +
  ggspatial::annotation_north_arrow(
    location = "tr", which_north = "true",
    pad_x = unit(0.4, "in"), pad_y = unit(0.4, "in"),
    style = ggspatial::north_arrow_minimal(
      fill = c("grey20"),
      line_col = "grey20",
      text_col = "black",
      text_size = 20,
      text_family = ""
    )
  )

ggsave('Figures/Fig1A.png', height = 6, width = 8, dpi=400,
       units = 'in')


## Figure 1B ---------------------------------------------------------------

# Calculate proportion of landcover and human population as part of Figure 1

# read in landcover raster stack
covlayer_clim <- rast("Spatial_files/Spatial_Covariates/cov_NLCDstack_20240820.tif")
names(covlayer_clim) <- c("forest", "shrub", "urban","crops","grassland","water","evi","popDensity","temp","wetland_elev")
cov_layer_proj <- project(covlayer_clim, "epsg: 4326", method = 'near')
plot(cov_layer_proj)

#change sf object to spatial object
corrid_sp <- sf:::as_Spatial(corrid$geometry)
plot(corrid_sp)

# crop and mask
rall <- crop(cov_layer_proj, corrid_sp)
r1all <- mask(rall, vect(corrid_sp))
plot(r1all)

#forest
m_forest <- global(r1all$forest, "sum", na.rm=TRUE)
cov_forest <- global(cov_layer_proj$forest, "sum", na.rm=TRUE)
for_prop <- m_forest/cov_forest*100

#shrub
m_shrub <- global(r1all$shrub, "sum", na.rm=TRUE)
cov_shrub <- global(cov_layer_proj$shrub, "sum", na.rm=TRUE)
shrub_prop <- m_shrub/cov_shrub*100

#urban
m_urban <- global(r1all$urban, "sum", na.rm=TRUE)
cov_urban <- global(cov_layer_proj$urban, "sum", na.rm=TRUE)
urban_prop <- m_urban/cov_urban*100

#crops
m_crops <- global(r1all$crops, "sum", na.rm=TRUE)
cov_crops <- global(cov_layer_proj$crops, "sum", na.rm=TRUE)
crops_prop <- m_crops/cov_crops*100

#grassland
m_grass <- global(r1all$grassland, "sum", na.rm=TRUE)
cov_grass <- global(cov_layer_proj$grassland, "sum", na.rm=TRUE)
grass_prop <- m_grass/cov_grass*100

#water
m_water <- global(r1all$water, "sum", na.rm=TRUE)
cov_water <- global(cov_layer_proj$water, "sum", na.rm=TRUE)
water_prop <- m_water/cov_water*100

#evi
m_evi <- global(r1all$evi, "sum", na.rm=TRUE)
cov_evi <- global(cov_layer_proj$evi, "sum", na.rm=TRUE)
evi_prop <- m_evi/cov_evi*100

#population
m_pop <- global(r1all$popDensity, "sum", na.rm=TRUE)
cov_pop <- global(cov_layer_proj$popDensity, "sum", na.rm=TRUE)
pop_prop <- m_pop/cov_pop*100

# for wetland, we can get a count of it's presence instead of wetland+elevation
m_wetl <- global(r1all$wetland_elev, fun = function(x, ...) sum(!is.na(x)), na.rm = FALSE)
cov_wetl <- global(cov_layer_proj$wetland_elev, fun = function(x, ...) sum(!is.na(x)), na.rm = FALSE)
pop_wetl <- m_wetl / cov_wetl * 100

#temp
m_temp <- global(r1all$temp, "sum", na.rm=TRUE)
cov_temp <- global(cov_layer_proj$temp, "sum", na.rm=TRUE)
pop_temp <- m_temp/cov_temp*100

# make a landcover_percent data frame 
landcover_percent <- data.frame(Covariate=c("Forest", "Forest", "Water", "Water", "Urban", "Urban", "Shrub", "Shrub", 
                                            "Human Population", "Human Population", "Grassland", "Grassland", "EVI",
                                            "EVI", "Crops", "Crops", "Temperature", "Temperature", "Wetland", "Wetland"),
                                FLWC=c("Inside", "Outside", "Inside", "Outside", "Inside", "Outside", "Inside", "Outside",
                                       "Inside", "Outside", "Inside", "Outside", "Inside", "Outside", "Inside", "Outside",
                                       "Inside", "Outside", "Inside", "Outside"),
                                Percent=c(for_prop$sum, 100-for_prop$sum, water_prop$sum, 100-water_prop$sum, urban_prop$sum,
                                          100-urban_prop$sum, shrub_prop$sum, 100-shrub_prop$sum, pop_prop$sum, 100-pop_prop$sum,
                                          grass_prop$sum, 100-grass_prop$sum, evi_prop$sum, 100-evi_prop$sum, crops_prop$sum, 
                                          100-crops_prop$sum, pop_temp$sum, 100-pop_temp$sum, pop_wetl$global, 100-pop_wetl$global))

# plot the data
landcover_percent$Covariate <- as.factor(landcover_percent$Covariate)
landcover_percent$FLWC <- as.factor(landcover_percent$FLWC)

group.colors <- c(Inside="darkolivegreen4",Outside = "grey80")

cover.fig <- ggplot(landcover_percent, aes(x = Covariate, y = Percent/100, fill = FLWC)) + 
  geom_bar(stat = "identity") +
  guides(fill = guide_legend(title = "FLWC")) +
  scale_fill_manual(values = group.colors) +
  theme_bw()

cover.fig + coord_flip() +
  xlab("") + ylab("Proportion") +
  theme(axis.text = element_text(size = 20),
        axis.title = element_text(size=20),
        legend.text=element_text(size=20), 
        legend.title=element_text(size=20),
        axis.line = element_line(colour = "black"))

ggsave("Figures/Fig1B.png", height = 4, width = 10, units="in")

# Figure 2 ----------------------------------------------------------------

# Fig 2: effects of covariates 

## Figure 2A ----------------------------------------------------------------

load("Data/Intermediate_Data/out_sp_wetland_temp.rds")

beta.samples <- mcmc.list(out_sp_noIncident$beta.samples)
beta.names <- colnames(out_sp_noIncident$beta.samples)

beta.for.samples <- MCMCchains(beta.samples, param = 'forest', exact = FALSE)
beta.pop.samples <- MCMCchains(beta.samples, param = 'popDensity', exact = FALSE)
beta.crop.samples <- MCMCchains(beta.samples, param = 'crops', exact = FALSE)
beta.evi.samples <- MCMCchains(beta.samples, param = 'evi', exact = FALSE)
beta.shrub.samples <- MCMCchains(beta.samples, param = 'shrub', exact = FALSE)
beta.urban.samples <- MCMCchains(beta.samples, param = 'urban', exact = FALSE)
beta.grassland.samples <- MCMCchains(beta.samples, param = 'grassland', exact = FALSE)
beta.water.samples <- MCMCchains(beta.samples, param = 'water', exact = FALSE)
beta.wetland.samples <- MCMCchains(beta.samples, param = 'wetland', exact = FALSE)
beta.temp.samples <- MCMCchains(beta.samples, param = 'temp', exact = FALSE)

dim(beta.crop.samples)

for.plot.df <- data.frame(mean = apply(beta.for.samples, 2, mean),
                          ci.low = apply(beta.for.samples, 2, quantile, 0.10),
                          ci.lowest = apply(beta.for.samples, 2, quantile, 0.025),
                          ci.high = apply(beta.for.samples, 2, quantile, 0.90),
                          ci.highest = apply(beta.for.samples, 2, quantile, 0.975))

pop.plot.df <- data.frame(mean = apply(beta.pop.samples, 2, mean),
                          ci.low = apply(beta.pop.samples, 2, quantile, 0.10),
                          ci.lowest = apply(beta.pop.samples, 2, quantile, 0.025),
                          ci.high = apply(beta.pop.samples, 2, quantile, 0.90),
                          ci.highest = apply(beta.pop.samples, 2, quantile, 0.975))

crop.plot.df <- data.frame(mean = apply(beta.crop.samples, 2, mean),
                           ci.low = apply(beta.crop.samples, 2, quantile, 0.10),
                           ci.lowest = apply(beta.crop.samples, 2, quantile, 0.025),
                           ci.high = apply(beta.crop.samples, 2, quantile, 0.90),
                           ci.highest = apply(beta.crop.samples, 2, quantile, 0.975))

evi.plot.df <-  data.frame(mean = apply(beta.evi.samples, 2, mean),
                           ci.low = apply(beta.evi.samples, 2, quantile, 0.10),
                           ci.lowest = apply(beta.evi.samples, 2, quantile, 0.025),
                           ci.high = apply(beta.evi.samples, 2, quantile, 0.90),
                           ci.highest = apply(beta.evi.samples, 2, quantile, 0.975))


shrub.plot.df <-  data.frame(mean = apply(beta.shrub.samples, 2, mean),
                             ci.low = apply(beta.shrub.samples, 2, quantile, 0.10),
                             ci.lowest = apply(beta.shrub.samples, 2, quantile, 0.025),
                             ci.high = apply(beta.shrub.samples, 2, quantile, 0.90),
                             ci.highest = apply(beta.shrub.samples, 2, quantile, 0.975))

urban.plot.df <-  data.frame(mean = apply(beta.urban.samples, 2, mean),
                             ci.low = apply(beta.urban.samples, 2, quantile, 0.10),
                             ci.lowest = apply(beta.urban.samples, 2, quantile, 0.025),
                             ci.high = apply(beta.urban.samples, 2, quantile, 0.90),
                             ci.highest = apply(beta.urban.samples, 2, quantile, 0.975))

grassland.plot.df <-  data.frame(mean = apply(beta.grassland.samples, 2, mean),
                                 ci.low = apply(beta.grassland.samples, 2, quantile, 0.10),
                                 ci.lowest = apply(beta.grassland.samples, 2, quantile, 0.025),
                                 ci.high = apply(beta.grassland.samples, 2, quantile, 0.90),
                                 ci.highest = apply(beta.grassland.samples, 2, quantile, 0.975))

water.plot.df <-  data.frame(mean = apply(beta.water.samples, 2, mean),
                             ci.low = apply(beta.water.samples, 2, quantile, 0.10),
                             ci.lowest = apply(beta.water.samples, 2, quantile, 0.025),
                             ci.high = apply(beta.water.samples, 2, quantile, 0.90),
                             ci.highest = apply(beta.water.samples, 2, quantile, 0.975))

wetland.plot.df <-  data.frame(mean = apply(beta.wetland.samples, 2, mean),
                               ci.low = apply(beta.wetland.samples, 2, quantile, 0.10),
                               ci.lowest = apply(beta.wetland.samples, 2, quantile, 0.025),
                               ci.high = apply(beta.wetland.samples, 2, quantile, 0.90),
                               ci.highest = apply(beta.wetland.samples, 2, quantile, 0.975))


temp.plot.df <-  data.frame(mean = apply(beta.temp.samples, 2, mean),
                            ci.low = apply(beta.temp.samples, 2, quantile, 0.10),
                            ci.lowest = apply(beta.temp.samples, 2, quantile, 0.025),
                            ci.high = apply(beta.temp.samples, 2, quantile, 0.90),
                            ci.highest = apply(beta.temp.samples, 2, quantile, 0.975))

for.plot.df$signif <- ifelse((for.plot.df$ci.lowest > 0 & for.plot.df$ci.highest > 0) |
                               (for.plot.df$ci.lowest < 0 & for.plot.df$ci.highest < 0), 1, 0) 

pop.plot.df$signif <- ifelse((pop.plot.df$ci.lowest > 0 & pop.plot.df$ci.highest > 0) |
                               (pop.plot.df$ci.lowest < 0 & pop.plot.df$ci.highest < 0), 1, 0) 

crop.plot.df$signif <- ifelse((crop.plot.df$ci.lowest > 0 & crop.plot.df$ci.highest > 0) |
                                (crop.plot.df$ci.lowest < 0 & crop.plot.df$ci.highest < 0), 1, 0) 

evi.plot.df$signif <- ifelse((evi.plot.df$ci.lowest > 0 & evi.plot.df$ci.highest > 0) |
                               (evi.plot.df$ci.lowest < 0 & evi.plot.df$ci.highest < 0), 1, 0) 

shrub.plot.df$signif <- ifelse((shrub.plot.df$ci.lowest > 0 & shrub.plot.df$ci.highest > 0) |
                                 (shrub.plot.df$ci.lowest < 0 & shrub.plot.df$ci.highest < 0), 1, 0)

urban.plot.df$signif <- ifelse((urban.plot.df$ci.lowest > 0 & urban.plot.df$ci.highest > 0) |
                                 (urban.plot.df$ci.lowest < 0 & urban.plot.df$ci.highest < 0), 1, 0)

grassland.plot.df$signif <- ifelse((grassland.plot.df$ci.lowest > 0 & grassland.plot.df$ci.highest > 0) |
                                     (grassland.plot.df$ci.lowest < 0 & grassland.plot.df$ci.highest < 0), 1, 0)

water.plot.df$signif <- ifelse((water.plot.df$ci.lowest > 0 & water.plot.df$ci.highest > 0) |
                                 (water.plot.df$ci.lowest < 0 & water.plot.df$ci.highest < 0), 1, 0)

wetland.plot.df$signif <- ifelse((wetland.plot.df$ci.lowest > 0 & wetland.plot.df$ci.highest > 0) |
                                   (wetland.plot.df$ci.lowest < 0 & wetland.plot.df$ci.highest < 0), 1, 0) 


temp.plot.df$signif <- ifelse((temp.plot.df$ci.lowest > 0 & temp.plot.df$ci.highest > 0) |
                                (temp.plot.df$ci.lowest < 0 & temp.plot.df$ci.highest < 0), 1, 0) 


cov.plot.df <- rbind(for.plot.df, pop.plot.df,crop.plot.df,evi.plot.df,shrub.plot.df,urban.plot.df,
                     grassland.plot.df,water.plot.df,wetland.plot.df,temp.plot.df)
dim(cov.plot.df)
cov.plot.df$covariate <- c('Forest','Human Population','Crops','EVI','Shrub','Urban','Grassland','Water','Wetland+Elevation', 'Temperature')
head(cov.plot.df)

ggplot(cov.plot.df, aes(x=covariate, y=mean,col=as.factor(signif),
                        fill=as.factor(signif)))+
  geom_point(size=4) +
  geom_hline(yintercept = 0, linetype = "dashed") + 
  geom_errorbar(aes(ymin = ci.lowest, ymax = ci.highest), width = 0, alpha=0.7, color="black")+
  scale_color_manual(values =c("darkorchid4","goldenrod2"))+ 
  ylab("Mean(95% CRI)")+
  xlab("Covariates")+
  scale_x_discrete(limits=rev)+
  coord_flip()+
  theme_bw()+
  theme(legend.position="none")+
  
  theme(axis.text = element_text(size = 15, colour = 'black'),
        axis.title = element_text(size=15),
        legend.text=element_text(size=15), 
        legend.title=element_text(size=15))

ggsave('Figures/Fig4.png', height = 5, width = 5.5,
       dpi = 400)


## Figure 2B ----------------------------------------------------------------

# Using relative abundance results from modified eBird data
# create a data frame with the mean, lower and upper quantile
model_MeshTwo <- readRDS("Data/Intermediate_data/model_mesh_1.5_up.RDS")
fixed_effects <- data.frame(variables=model_MeshTwo$names.fixed, mean=model_MeshTwo$summary.fixed$mean,
                            lower=model_MeshTwo$summary.fixed$`0.025quant`, upper=model_MeshTwo$summary.fixed$`0.975quant`)

# let's remove the intercepts
fixed_effects <- fixed_effects %>%
  filter(!variables %in% c("fwc_intercept", "inat_intercept", "ebird_intercept")) %>%
  mutate(variables=case_when(
    variables == "shrub" ~ "Shrub",
    variables == "crops" ~ "Crops",
    variables == "urban" ~ "Urban",
    variables == "evi" ~ "EVI",
    variables == "wetland_elevation" ~ "Wetland",
    variables == "forest" ~ "Forest",
    variables == "grassland" ~ "Grassland",
    variables == "water" ~ "Water",
    variables == "temperature" ~ "Temperature",
    variables == "popDensity" ~ "Human Population"
  ))

fixed_effects$signif <- c(1,0,1,0,1,1,0,1,1,0) 

ggplot(fixed_effects, aes(x=variables, y=mean,col=as.factor(signif),
                          fill=as.factor(signif)))+
  geom_point(size=4) +
  scale_color_manual(values =c("darkorchid4","goldenrod2"))+ 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, alpha=0.7, color="black")+
  ylab("Mean(95% CRI)")+
  xlab("Covariates")+
  scale_x_discrete(limits=rev)+
  coord_flip()+
  theme_bw()+
  theme(legend.position="none")+
  
  theme(axis.text = element_text(size = 15, colour = 'black'),
        axis.title = element_text(size=15),
        legend.text=element_text(size=15), 
        legend.title=element_text(size=15))



ggsave('Figures/Fig4B.png', height = 5, width = 5.5,
       dpi = 400)


ggplot(fixed_effects, aes(x=variables, y=mean,col=as.factor(signif),
                          fill=as.factor(signif)))+
  geom_point(size=4) +
  scale_color_manual(values =c("darkorchid4","goldenrod2"))+ 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, alpha=0.7, color="black")+
  ylab("Mean(95% CRI)")+
  xlab("Covariates")+
  scale_x_discrete(limits=rev)+
  coord_flip()+
  theme_bw()+
  
  theme(axis.text = element_text(size = 15, colour = 'black'),
        axis.title = element_text(size=15),
        legend.text=element_text(size=15), 
        legend.title=element_text(size=15))


# Figure 3 ----------------------------------------------------------------

## Figure 3A ----------------------------------------------------------------

# Fig 3: ocucpancy and relative abundance
cov_layer <- stack("Spatial_files/Spatial_Covariates/cov_NLCDstack_20240820.tif")#read in raster satck
names(cov_layer) <- c("forest", "shrub", "urban","crops",
                      "grassland","water","evi","popDensity",
                      "temp", "wetland")


cov_raster1 <- projectRaster(cov_layer, crs = 4326)
plot(cov_raster1)

water <- as.data.frame(cov_raster1[[6]], xy=TRUE)
coords0 <- water[,c(1:2)]
water1 <- na.omit(water)
water2 <- water1[water1$water>0,]
water_sp <- st_as_sf(water2, coords=c("x", "y"), crs=4326)

brit_pred <- load("Data/Intermediate_Data/occ_temp_wetland_elev.rds")
dim(plot.dat1_ne15)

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

# dissolve the shapefile
water_dissolved <- water_sp %>%
  mutate(variable=1) %>%
  group_by(variable) %>%
  summarize(geometry = st_union(geometry), .groups = "drop")

# plot the data
ggplot() +
  geom_stars(data = dat.stars_brit, aes(x = X, y = Y, fill = mean.psi)) +
  scale_fill_viridis(option="B", na.value='transparent') +
  geom_sf(data=water_sp$geometry, col="grey80", size=0.0005)+
  labs(x = 'Easting', y = 'Northing', fill = '')+
  # FWC polygons
  geom_sf(data = fwc_regions, fill = NA, lwd = 1.2) +
  #theme_bw()+
  theme(panel.background = element_blank())+
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15, color = "black"),
        axis.title.x = element_text(size = 20, vjust = 0.2),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15))

ggsave('Fig2A.png', height = 7, width = 8, dpi=400,
       units = 'in')

bri_final <- dat.stars_brit
summary(bri_final$sd.psi)

#sd occupancy
ggplot() +
  geom_stars(data = dat.stars_brit, aes(x = X, y = Y, fill =sd.psi*2.581977795)) + #multiplied sd.psi 2.581977795 to scale it between 0 & 1
  scale_fill_viridis(option="B", na.value='transparent') +
  geom_sf(data=water_sp$geometry, col="grey80", size=0.0005)+
  labs(x = 'Easting', y = 'Northing', fill = '')+
  
  # FWC polygons
  geom_sf(data = fwc_regions, fill = NA, lwd = 1.2) +
  
  theme(panel.background = element_blank())+
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15, color = "black"),
        axis.title.x = element_text(size = 20, vjust = 0.2),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15))

ggsave('FigS3A.png', height = 7, width = 8, dpi=400,
       units = 'in')

## Figure 3B ----------------------------------------------------------------

# relative abundance
twopred <- readRDS("Data/Intermediate_Data/predict_mesh_1.5.RDS")

pred_cods <- st_coordinates(twopred$predictions$geometry)
longitude <- pred_cods[1:nrow(pred_cods), "X"]
latitude <- pred_cods[1:nrow(pred_cods), "Y"]

coods <- data.frame(longitude=longitude, latitude=latitude)
two_pred1 <- cbind(twopred, coods)

names(two_pred1)
summary(two_pred1$predictions.mean)
str(two_pred1)

# scale estimates
two_pred1$Intensity_mean <- rescale(two_pred1$predictions.mean)
two_pred1$Intensity_sd <- rescale(two_pred1$predictions.sd)

colnames(two_pred1)[20] <- 'x'
colnames(two_pred1)[21] <- 'y'

dat.stars_abund <- st_as_stars(two_pred1, dims = c('x', 'y'))

ggplot() +
  geom_stars(data = dat.stars_abund, aes(x = x, y = y, fill =Intensity_mean))+
  scale_fill_viridis(option="B", na.value='transparent') +
  geom_sf(data=water_sp$geometry, col="grey80", size=0.00000005)+
  labs(x = 'Easting', y = 'Northing', fill = '')+
  
  # FWC polygons
  geom_sf(data = fwc_regions, fill = NA, lwd = 1.2) +
  #theme_bw()+
  theme(panel.background = element_blank())+
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15, color = "black"),
        axis.title.x = element_text(size = 20, vjust = 0.2),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15))

ggsave('Fig2B.png', height = 7, width = 8, dpi=400,
       units = 'in')

# sd relative abundance
ggplot() +
  geom_stars(data = dat.stars_abund, aes(x = x, y = y, fill = rescale(Intensity_sd))) +
  scale_fill_viridis(option="B", na.value='transparent') +
  geom_sf(data=water_sp$geometry, col="grey80", size=0.00000005)+
  labs(x = 'Easting', y = 'Northing', fill = '')+
  
  # FWC polygons
  geom_sf(data = fwc_regions, fill = NA, lwd = 1.2) +
 
  theme(panel.background = element_blank())+
  theme(plot.title = element_text(size = 25, face = "bold"),
        legend.title = element_text(size = 15),
        axis.text = element_text(size = 15, color = "black"),
        axis.title.x = element_text(size = 20, vjust = 0.2),
        axis.title.y = element_text(size = 20, vjust = 0.2),
        legend.text = element_text(size = 15))

ggsave('FigS3B_up.png', height = 7, width = 8, dpi=400,
       units = 'in')


# Figure 4 ----------------------------------------------------------------
## Figure 4A ---------------------------------------------------------------

# state-wide occupancy variation inside versus outside the FLWC
us_states <- ne_states(country = "United States of America", returnclass = "sf")
FL <- us_states[us_states$name == "Florida", ]
plot(st_geometry(FL))
FL <- st_transform(FL, crs = st_crs(spatial_brit))

pred.sfbrit <- st_as_sf(bri_final) 
pred.sfbrit1 <- pred.sfbrit %>%
  st_set_crs(4326)

dim(bri_final)

#inside corridor
corrid <- st_make_valid(corrid)
incorr <- lengths(st_intersects(pred.sfbrit1,corrid))>0
incor_occ <- as.data.frame(bri_final[incorr,])
dim(incor_occ)

incor_occ$corrid <- "Inside"

#outside corridor
outcorr <- lengths(st_intersects(pred.sfbrit1,corrid))==0
outcor_occ <- as.data.frame(bri_final[outcorr,])
dim(outcor_occ)

outcor_occ$corrid <- "Outside"

#combine
allpreds <- rbind(incor_occ, outcor_occ)
allpreds$corrid <- as.factor(allpreds$corrid)

preds_sumary <- allpreds %>% 
  dplyr::group_by(corrid) %>% 
  dplyr::summarise(mean=mean(mean.psi), sd=mean(sd.psi))

#__compute CI for the means
dim(allpreds)
n <- 174544

xbar_in <- 0.635
sd_in <- 0.311

xbar_out <- 0.441
sd_out <- 0.282

margin_in <- qt(0.975,df=n-1)*sd_in/sqrt(n)
lower_in <- xbar_in - margin_in
upper_in <- xbar_in + margin_in

margin_out <- qt(0.975,df=n-1)*sd_out/sqrt(n)
lower_out <- xbar_out - margin_out
upper_out <- xbar_out + margin_out

allpreds$corrid <- factor(allpreds$corrid, levels=c("Outside", "Inside"))

mean.psi.mod <- glm(mean.psi~corrid, family = gaussian(), data = allpreds)
summary(mean.psi.mod)
AIC(mean.psi.mod)
r2(mean.psi.mod)
sim_res <- simulateResiduals(mean.psi.mod)
plot(sim_res)

allpreds$corrid <- factor(allpreds$corrid, levels=c("Inside", "Outside"))

viol_occup <- ggplot(allpreds, aes(x=corrid, y=mean.psi, color=corrid, fill = corrid)) + 
  geom_violin(trim=TRUE)+
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  scale_color_manual(values = c("Inside" = "grey10", "Outside" = "grey10"))+
  geom_boxplot(width=0.2, fill="white")+
  labs(title="",x="FLWC", y = "Occupancy")+
  theme_bw() 

viol_occup + theme(axis.text = element_text(size = 20, colour = 'black'),
                   axis.title = element_text(size=24),
                   legend.position = "none") 

ggsave("Figures/Fig4A.png", height = 5, width = 7)

#_____________check the upper Quartile

occ_percentiles <- quantile(allpreds$mean.psi, probs = c(0.25, 0.5, 0.75))
occ_extrem <- allpreds[allpreds$mean.psi>0.699,]
dim(occ_extrem)
head(occ_extrem)

preds_sumary1 <- occ_extrem %>% 
  dplyr::group_by(corrid) %>% 
  dplyr::summarise(mean=mean(mean.psi), sd=mean(sd.psi))

dim(occ_extrem)
n2 <- 44514

xbar_in2 <- 0.805
sd_in2 <- 0.268

xbar_out2 <- 0.807
sd_out2 <- 0.269

margin_in2 <- qt(0.975,df=n2-1)*sd_in2/sqrt(n2)
lower_in2 <- xbar_in2 - margin_in2
upper_in2 <- xbar_in2 + margin_in2

margin_out2 <- qt(0.975,df=n2-1)*sd_out2/sqrt(n2)
lower_out2 <- xbar_out2 - margin_out2
upper_out2 <- xbar_out2 + margin_out2

occ_extrem$corrid <- factor(occ_extrem$corrid, levels=c("Inside", "Outside"))

viol_occup_ext <- ggplot(occ_extrem, aes(x=corrid, y=mean.psi, color=corrid, fill = corrid)) + 
  geom_violin(trim=FALSE)+
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  scale_color_manual(values = c("Inside" = "grey10", "Outside" = "grey10"))+
  geom_boxplot(width=0.2, fill="white")+
  labs(title="",x="FLWC", y = "Mean occupancy")+
  theme_bw() 

viol_occup_ext + theme(axis.text = element_text(size = 15, colour = 'black'),
                       axis.title = element_text(size=20),
                       legend.text=element_text(size=20), 
                       legend.title=element_text(size=20),
                       legend.position = "none")

ggsave("Figures/FigS4A.png", height = 5, width = 5, dpi = 400)

## Figure 4B ---------------------------------------------------------------

#state-wide summaries of relative abundance
corrid <- st_make_valid(corrid)
incorr_ab <- lengths(st_intersects(pred.sfabund1,corrid))>0
incor_ab_ab <- as.data.frame(two_pred1[incorr_ab,])
dim(incor_ab_ab)

incor_ab_ab$corrid <- "Inside"
head(incor_ab_ab)

#outside corridor
pred.sfabund <- st_as_sf(two_pred1, coords = c('x', 'y')) 
pred.sfabund1 <- pred.sfabund %>%
  st_set_crs(4326)

outcorr_ab <- lengths(st_intersects(pred.sfabund1,corrid))==0
outcor_ab_ab <- as.data.frame(two_pred1[outcorr_ab,])
dim(outcor_ab_ab)

outcor_ab_ab$corrid <- "Outside"

#combine
ab_preds <- rbind(incor_ab_ab, outcor_ab_ab)
ab_preds$corrid <- as.factor(ab_preds$corrid)
names(ab_preds)

hist(ab_preds$Intensity_mean)

abu_sumary <- ab_preds %>% 
  dplyr::group_by(corrid) %>% 
  dplyr::summarise(mean=mean(Intensity_mean), sd=mean(Intensity_sd))

#compute CI for relative abundance
dim(ab_preds)
n1 <- 6367

xbar_in1 <- 0.411
sd_in1 <- 0.410

xbar_out1 <- 0.396
sd_out1 <- 0.272

margin_in1 <- qt(0.975,df=n1-1)*sd_in1/sqrt(n1)
lower_in1 <- xbar_in1 - margin_in1
upper_in1 <- xbar_in1 + margin_in1

margin_out1 <- qt(0.975,df=n1-1)*sd_out1/sqrt(n1)
lower_out1 <- xbar_out1 - margin_out1
upper_out1 <- xbar_out1 + margin_out1


hist(ab_preds$Intensity_mean)

ab_preds$corrid <- factor(ab_preds$corrid, levels=c("Outside", "Inside"))

ab.mod <- glm(Intensity_mean~corrid,family = gaussian(), data = ab_preds)
summary(ab.mod)
AIC(ab.mod)
r2(ab.mod)
sim_res <- simulateResiduals(ab.mod)
plot(sim_res)

ab_preds$corrid <- factor(ab_preds$corrid, levels=c("Inside", "Outside"))

viol_ab <- ggplot(ab_preds, aes(x=corrid, y=Intensity_mean, color=corrid, fill=corrid)) + 
  geom_violin(trim=TRUE)+
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  scale_color_manual(values = c("Inside" = "grey10", "Outside" = "grey10"))+
  geom_boxplot(width=0.2, fill="white")+
  labs(title="",x="FLWC", y = "Relative abundance")+
  theme_bw() 

viol_ab + theme(axis.text = element_text(size = 20, colour = 'black'),
                axis.title = element_text(size=24),
                legend.position="none")


ggsave("Figures/Fig3B.png", height = 5, width = 7, dpi = 400)

#______upper Quartile
ab_percentiles <- quantile(ab_preds$Intensity_mean, probs = c(0.25, 0.5, 0.75))
ab_extrem <- ab_preds[ab_preds$Intensity_mean>0.515,]
dim(ab_extrem)

preds_sumary2 <- ab_extrem %>% 
  dplyr::group_by(corrid) %>% 
  dplyr::summarise(mean=mean(Intensity_mean), sd=sd(Intensity_mean))

dim(ab_extrem)
n3 <- 1334

xbar_in3 <- 0.606
sd_in3 <- 0.0797

xbar_out3 <- 0.597
sd_out3 <- 0.0746

margin_in3 <- qt(0.975,df=n3-1)*sd_in3/sqrt(n3)
lower_in3 <- xbar_in3 - margin_in3
upper_in3 <- xbar_in3 + margin_in3

margin_out3 <- qt(0.975,df=n3-1)*sd_out3/sqrt(n3)
lower_out3 <- xbar_out3 - margin_out3
upper_out3 <- xbar_out3 + margin_out3


nwdata_ab <- ab_extrem[-(which(ab_extrem$Rel_abund>10)),]
dim(nwdata_ab)


viol_ab_ext <- ggplot(ab_extrem, aes(x=corrid, y=Intensity_mean, color=corrid, fill = corrid)) + 
  geom_violin(trim=FALSE)+
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  scale_color_manual(values = c("Inside" = "grey10", "Outside" = "grey10"))+
  geom_boxplot(width=0.2, fill="white")+
  labs(title="",x="FLWC", y = "Relative abundance")+
  theme_bw() 

viol_ab_ext + theme(axis.text = element_text(size = 15, colour = 'black'),
                    axis.title = element_text(size=20),
                    legend.text=element_text(size=20), 
                    legend.title=element_text(size=20),legend.position = "none")

ggsave("FigS4B.png", height = 5, width = 3.5, dpi = 400)

## Figure 4C ----------------------------------------------------------------

# Fig 3: Productivity: poult and poult per hen violin plots
data_subsampled <- read.csv("Data/Intermediate_data/fwc_brood_subsampled_corrid.csv")

head(data_subsampled)
dim(data_subsampled)
data_subsampled$Year <- as.factor(data_subsampled$Year)

# create a shapefile
poult_sf <- st_as_sf(data_subsampled, coords=c("longitude", "latitude"), crs=4326)
plot(poult_sf$geometry)

data_subsampled$Corridor <- as.factor(data_subsampled$Corridor)
hist(data_subsampled$Hens, breaks=50)
hist(data_subsampled$Poults, breaks=50)

na_counts_base <- lapply(data_subsampled, function(x) sum(is.na(x)))
print(na_counts_base)#11 rows with NA poults and 155 with NA hens

data_noNA <- na.omit(data_subsampled)
hist(data_noNA$Poults, breaks=50)

poultsum <- data_noNA %>% 
  dplyr::group_by(Corridor) %>% 
  dplyr::summarise(mean=mean(Poults), sd=sd(Poults)) 

hist(data_noNA$Poults, breaks=50)

data_noNA <- data_noNA %>%
  dplyr::mutate(Corridor = as.factor(Corridor),
                Year = as.factor(data_noNA$Year)) %>%
  dplyr::filter(complete.cases(Year),
         complete.cases(Poults),
         complete.cases(Corridor))

data_noNA$Corridor <- factor(data_noNA$Corridor, levels=c("Outside", "Inside"))

poult.mod1 <- glmmTMB(Poults~Corridor + Year,family = poisson(), ziformula = ~1, data = data_noNA)
summary(poult.mod1)
AIC(poult.mod1)
r2(poult.mod1)

dim(nwdata)
hist(nwdata$Poults, breaks=50)
hist(nwdata$Hens, breaks=50)

ymax <- quantile(data_noNA$Poults, 0.99, na.rm = TRUE)

data_noNA$Corridor <- factor(data_noNA$Corridor, levels=c("Inside", "Outside"))

viol_poult.fig <- ggplot(data_noNA, aes(x=Corridor, y= Poults, color=Corridor, fill = Corridor)) + 
  geom_violin(aes(y = pmax(Poults, 0)), trim = TRUE) +
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80")) +
  scale_color_manual(values = c("Inside" = "grey20", "Outside" = "grey20")) +
  geom_boxplot(width=0.2, fill="white", outlier.shape = NA) +  # hide outliers
  coord_cartesian(ylim = c(0, ymax)) +  # limits y-axis without removing data
  labs(title="", x="FLWC", y = "Number of poults") +
  theme_bw()

viol_poult.fig + theme(axis.text = element_text(size = 20, colour = 'black'),
                       axis.title = element_text(size=24),
                       legend.position = "none")


ggsave("Figures/Fig.3C.png", height = 5, width = 7, dpi = 400)

# let's make a plot with all data
viol_poult.fig_all <- ggplot(data_noNA, aes(x=Corridor, y= Poults, color=Corridor, fill = Corridor)) + 
  geom_violin(trim=TRUE) +
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80")) +
  scale_color_manual(values = c("Inside" = "grey20", "Outside" = "grey20")) +
  geom_boxplot(width=0.2, fill="white", outlier.shape = NA) +  # hide outliers
  labs(title="", x="FLWC", y = "Number of poults") +
  theme_bw()

viol_poult.fig_all + theme(axis.text = element_text(size = 20, colour = 'black'),
                            axis.title = element_text(size=24),
                            legend.position="none")


ggsave("Figures/Additional_figures/Fig3C_all_data.png", height = 5, width = 5, dpi = 400)


## Figure 4D ---------------------------------------------------------------

# poult per hen
data_noNA$poultperhen <- data_noNA$Poults/data_noNA$Hens
summary(data_noNA$poultperhen)#1346 NAs

clean_pph <- data_noNA[!is.na(data_noNA$poultperhen),]#remove NAs
clean_pph1 <- clean_pph[!is.infinite(clean_pph$poultperhen),]#remove Inf 
summary(clean_pph1$poultperhen)
hist(clean_pph1$poultperhen, breaks=50)

poultPHsum <- clean_pph1 %>% 
  dplyr::group_by(Corridor) %>% 
  dplyr::summarise(mean=mean(poultperhen),sds=sd(poultperhen))

clean_pph1$Corridor <- factor(clean_pph1$Corridor, levels=c("Outside", "Inside"))

pltperh.mod <- glmmTMB(poultperhen~Corridor + Year,family = poisson(), ziformula = ~1, data = clean_pph1)
#pltperh.mod <- glmmTMB(poultperhen+0.001~Corridor + (1|Year), data = clean_pph1,family=Gamma(link = log))
summary(pltperh.mod)
AIC(pltperh.mod)
r2(pltperh.mod)

clean_pph1$Corridor <- factor(clean_pph1$Corridor, levels=c("Inside", "Outside"))

ymax <- quantile(clean_pph1$poultperhen, 0.99, na.rm = TRUE)

viol_pph.fig <- ggplot(clean_pph1, aes(x=Corridor, y=poultperhen, color=Corridor, fill=Corridor)) + 
  geom_violin(trim=TRUE)+
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  scale_color_manual(values = c("Inside" = "grey20", "Outside" = "grey20"))+
  geom_boxplot(width=0.2, fill="white")+
  coord_cartesian(ylim = c(0, ymax)) +
  labs(title="",x="FLWC", y = "Poults per hen")+
  theme_bw() 

viol_pph.fig + theme(axis.text = element_text(size = 20, color = 'black'),
                     axis.title = element_text(size=24),
                     legend.position="none")


ggsave("Figures/Fig3D.png", height = 5, width = 7, dpi = 400)

# with outliers

viol_pph.fig_all <- ggplot(clean_pph1, aes(x=Corridor, y=poultperhen, color=Corridor, fill=Corridor)) + 
  geom_violin(trim=TRUE)+
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  scale_color_manual(values = c("Inside" = "grey20", "Outside" = "grey20"))+
  geom_boxplot(width=0.2, fill="white")+
  labs(title="",x="FLWC", y = "Poults per hen")+
  theme_bw() 


viol_pph.fig_all + theme(axis.text = element_text(size = 20, colour = 'black'),
                         axis.title = element_text(size=24),
                         legend.position="none")


ggsave("Figures/Additional_Figures/Fig3D_all_data.png", height = 5, width = 5, dpi = 400)


## Figure 4E ---------------------------------------------------------------

# Fig 3: Mean occupancy and rel abundance inside and outside corridor

flwc <- st_read("Spatial_files/Florida Wildlife Corridor/Florida Wildlife Corridor 2021.shp")
corrid <- st_transform(flwc, 4326)
sf::sf_use_s2(FALSE)#to prevent geometry issues

# get regions shapefile
regions <- st_read("Spatial_files/FWC_Regions/FWC_Regions.shp")

nw <- regions %>% filter(FWC_Region=="Northwest") %>% st_transform(4326)
nc <- regions %>% filter(FWC_Region=="North Central") %>% st_transform(4326)
ne <- regions %>% filter(FWC_Region=="Northeast") %>% st_transform(4326)
sw <- regions %>% filter(FWC_Region=="Southwest") %>% st_transform(4326)
s <- regions %>% filter(FWC_Region=="South") %>% st_transform(4326)

plot(s$geometry, col='grey40')
plot(corrid$geometry, col='green', add=TRUE)

#_____crop by NW
nw_corid <- st_crop(corrid, nw)
plot(nw$geometry)
plot(nw.sf$geometry, col='red', add=TRUE)
plot(nw_corid$geometry, col='green3', add=TRUE)

nw_poly <- as(nw, "Spatial")
crs(nw_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

nw_within <- spatial_brit[!is.na(over(spatial_brit, as(nw_poly, "SpatialPolygons"))), ]
nw_final <- as.data.frame(nw_within)
dim(nw_final)

nw.sf <- st_as_sf(nw_final, coords = c('x', 'y')) %>%
  st_set_crs(4326)

#inside nw corrid
incorr_nw <- lengths(st_intersects(nw.sf, nw_corid)) > 0
incor_occ_nw <- as.data.frame(nw_final[incorr_nw, ])
dim(incor_occ_nw)
incor_occ_nw$corrid <- "Inside"

#outside nw corrid
outcorr_nw <- lengths(st_intersects(nw.sf, nw_corid)) == 0
outcor_occ_nw <- as.data.frame(nw_final[outcorr_nw, ])
dim(outcor_occ_nw)
outcor_occ_nw$corrid <- "Outside"

nw_preds <- rbind(incor_occ_nw, outcor_occ_nw)
nw_preds$Region <- "Northwest"
nw_preds$Subspecies <- "Eastern WT"
head(nw_preds)

#____crop by NC
nc_corid <- st_crop(corrid, nc)
plot(nc_corid$geometry)

nc_poly <- as(nc, "Spatial")
crs(nc_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

nc_within <- spatial_brit[!is.na(over(spatial_brit, as(nc_poly, "SpatialPolygons"))), ]
nc_final <- as.data.frame(nc_within)
dim(nc_final)

nc.sf <- st_as_sf(nc_final, coords = c('x', 'y')) %>%
  st_set_crs(4326)

#inside nc corrid
incorr_nc <- lengths(st_intersects(nc.sf, nc_corid)) > 0
incor_occ_nc <- as.data.frame(nc_final[incorr_nc, ])
dim(incor_occ_nc)
incor_occ_nc$corrid <- "Inside"

#outside nc corrid
outcorr_nc <- lengths(st_intersects(nc.sf, nc_corid)) == 0
outcor_occ_nc <- as.data.frame(nc_final[outcorr_nc, ])
dim(outcor_occ_nc)
outcor_occ_nc$corrid <- "Outside"

nc_preds <- rbind(incor_occ_nc, outcor_occ_nc)
nc_preds$Region <- "North Central"
nc_preds$Subspecies <- "Eastern WT"
head(nc_preds)

#____crop by NE
ne_corid <- st_crop(corrid, ne)
plot(ne$geometry)
plot(ne_corid$geometry, col='green3', add=TRUE)

ne_poly <- as(ne, "Spatial")
crs(ne_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

ne_within <- spatial_brit[!is.na(over(spatial_brit, as(ne_poly, "SpatialPolygons"))), ]
ne_final <- as.data.frame(ne_within)
dim(ne_final)

ne.sf <- st_as_sf(ne_final, coords = c('x', 'y')) %>%
  st_set_crs(4326)

#inside ne corrid
incorr_ne <- lengths(st_intersects(ne.sf, ne_corid)) > 0
incor_occ_ne <- as.data.frame(ne_final[incorr_ne, ])
dim(incor_occ_ne)
incor_occ_ne$corrid <- "Inside"

#outside ne corrid
outcorr_ne <- lengths(st_intersects(ne.sf, ne_corid)) == 0
outcor_occ_ne <- as.data.frame(ne_final[outcorr_ne, ])
dim(outcor_occ_ne)
outcor_occ_ne$corrid <- "Outside"

ne_preds <- rbind(incor_occ_ne, outcor_occ_ne)
ne_preds$Region <- "Northeast"
ne_preds$Subspecies <- "Osceola"
head(ne_preds)

#____crop by SW
sw_corid <- st_crop(corrid, sw1) %>%
  st_set_crs("+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0")

plot(FL)
plot(s$geometry, add=TRUE, col='skyblue')
plot(sw1$geometry, add=TRUE)
plot(ne$geometry, add=TRUE, col='brown1')
plot(nc$geometry, add=TRUE, col='orange')
plot(nw$geometry, add=TRUE, col='violet')

plot(corrid$geometry, col='green', add=TRUE)
plot(sw_corid$geometry, col='grey90', add=TRUE)
plot(s_corid$geometry, col='grey20', add=TRUE)
plot(ne_corid$geometry, col='grey40', add=TRUE)
plot(nc_corid$geometry, col='grey20', add=TRUE)
plot(nw_corid$geometry, col='grey90', add=TRUE)

sw_poly <- as(sw, "Spatial")
crs(sw_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

sw_within <- spatial_brit[!is.na(over(spatial_brit, as(sw_poly, "SpatialPolygons"))), ]
sw_final <- as.data.frame(sw_within)
dim(sw_final)

sw.sf <- st_as_sf(sw_final, coords = c('x', 'y')) %>%
  st_set_crs(4326)

#inside sw corrid
incorr_sw <- lengths(st_intersects(sw.sf, sw_corid)) > 0
incor_occ_sw <- as.data.frame(sw_final[incorr_sw, ])
dim(incor_occ_sw)
incor_occ_sw$corrid <- "Inside"

#outside sw corrid
outcorr_sw <- lengths(st_intersects(sw.sf, sw_corid)) == 0
outcor_occ_sw <- as.data.frame(sw_final[outcorr_sw, ])
dim(outcor_occ_sw)
outcor_occ_sw$corrid <- "Outside"

sw_preds <- rbind(incor_occ_sw, outcor_occ_sw)
sw_preds$Region <- "Southwest"
sw_preds$Subspecies <- "Osceola"
head(sw_preds)

# crop by S
s_corid <- st_crop(corrid, s)
plot(s_corid$geometry)

s_poly <- as(s, "Spatial")
crs(s_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

s_within <- spatial_brit[!is.na(over(spatial_brit, as(s_poly, "SpatialPolygons"))), ]
s_final <- as.data.frame(s_within)
dim(s_final)

s.sf <- st_as_sf(s_final, coords = c('x', 'y')) %>%
  st_set_crs(4326)

#inside s corrid
incorr_s <- lengths(st_intersects(s.sf, s_corid)) > 0
incor_occ_s <- as.data.frame(s_final[incorr_s, ])
dim(incor_occ_s)
incor_occ_s$corrid <- "Inside"

#outside s corrid
outcorr_s <- lengths(st_intersects(s.sf, s_corid)) == 0
outcor_occ_s <- as.data.frame(s_final[outcorr_s, ])
dim(outcor_occ_s)
outcor_occ_s$corrid <- "Outside"

s_preds <- rbind(incor_occ_s, outcor_occ_s)
s_preds$Region <- "South"
s_preds$Subspecies <- "Osceola"
head(s_preds)

all_reg_preds <- rbind(nw_preds, nc_preds, ne_preds, sw_preds, s_preds)
head(all_reg_preds)

all_sumary <- all_reg_preds %>% 
  dplyr::group_by(corrid, Subspecies) %>% 
  dplyr::summarise(mean=mean(mean.psi), sd=mean(sd.psi))
#___eastern turkey
dim(all_reg_preds)

N <- 203199
xbar_in_ewt1 <- 0.706
sd_in_ewt1 <- 0.304
xbar_out_ewt1 <- 0.575
sd_out_ewt1 <- 0.322

margin_in_ewt1 <- qt(0.975,df=N-1)*sd_in_ewt1/sqrt(N)
lower_in_ewt1 <- xbar_in_ewt1 - margin_in_ewt1
upper_in_ewt1 <- xbar_in_ewt1 + margin_in_ewt1

margin_out_ewt1 <- qt(0.975,df=N-1)*sd_out_ewt1/sqrt(N)
lower_out_ewt1 <- xbar_out_ewt1 - margin_out_ewt1
upper_out_ewt1 <- xbar_out_ewt1 + margin_out_ewt1

#___osceola
xbar_in_osc1 <- 0.582
sd_in_osc1 <- 0.317
xbar_out_osc1 <- 0.390
sd_out_osc1 <- 0.279

margin_in_osc1 <- qt(0.975,df=N-1)*sd_in_osc1/sqrt(N)
lower_in_osc1 <- xbar_in_osc1 - margin_in_osc1
upper_in_osc1 <- xbar_in_osc1 + margin_in_osc1

margin_out_osc1 <- qt(0.975,df=N-1)*sd_out_osc1/sqrt(N)
lower_out_osc1 <- xbar_out_osc1 - margin_out_osc1
upper_out_osc1 <- xbar_out_osc1 + margin_out_osc1

#___Violin plot
all_reg_preds$corrid <- as.factor(all_reg_preds$corrid)
all_reg_preds$Region <- as.factor(all_reg_preds$Region)
all_reg_preds$Subspecies <- as.factor(all_reg_preds$Subspecies)
colnames(all_reg_preds)[7] <- "FLWC"

# let's start by examining the Osceola subspecies
all_reg_preds_osceola <- all_reg_preds %>%
  mutate(FLWC=factor(FLWC, levels=c("Outside", "Inside"))) %>%
  dplyr::filter(Subspecies=="Osceola")

hist(all_reg_preds_osceola$mean.psi)

osceolaocc.mod <- glm(mean.psi~FLWC,family = gaussian(), data = all_reg_preds_osceola)
summary(osceolaocc.mod)
AIC(osceolaocc.mod)
r2(osceolaocc.mod)

# Next, the Eastern subspecies
all_reg_preds_eastern <- all_reg_preds %>%
  mutate(FLWC=factor(FLWC, levels=c("Outside", "Inside"))) %>%
  dplyr::filter(Subspecies=="Eastern WT")

hist(all_reg_preds_eastern$mean.psi)

easternocc.mod <- glm(mean.psi~FLWC,family = gaussian(), data = all_reg_preds_eastern)
summary(easternocc.mod)
AIC(easternocc.mod)
r2(easternocc.mod)

all_reg_preds$FLWC <- factor(all_reg_preds$FLWC, levels=c("Inside", "Outside"))

sbsp_viol <- ggplot(all_reg_preds, aes(x = Subspecies, y = mean.psi, fill=FLWC))+
  geom_violin(position = position_dodge(width = 1)) +
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  geom_boxplot(data = all_reg_preds, 
               aes(x = Subspecies, y = mean.psi, col=FLWC), fill="white", 
               position = position_dodge(width = 1), width=0.2, outlier.shape = NA)+
  geom_boxplot(position = position_dodge(width = 1), alpha=0, width=0.2)+
  scale_color_manual(values = c("Inside" = "grey10", "Outside" = "grey10"))+
  labs(title="",x="Subspecies", y = "Occupancy")+
  theme_bw()


sbsp_viol + theme(axis.text = element_text(size = 20, colour = 'black'),
                  axis.title = element_text(size=24),
                  legend.position = "none")


ggsave("Figures/Fig3E.png", height = 5, width = 7, dpi = 400)

## Figure 4F ---------------------------------------------------------------

# Fig 3F: variation in subspecies relative abundance
# relative abundance inside-outside corridor
spatial_abu <- SpatialPointsDataFrame(coords = two_pred1[, c("x", "y")], data = two_pred1,
                                     proj4string = CRS("+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"))

pred.sfabund <- st_as_sf(two_pred1, coords = c('x', 'y')) 
pred.sfabund1 <- pred.sfabund %>%
   st_set_crs(4326)

#_____crop by NW
nw_corid <- st_crop(corrid, nw)

nw_poly <- as(nw, "Spatial")
crs(nw_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

nw_within1 <- spatial_abu[!is.na(over(spatial_abu, as(nw_poly, "SpatialPolygons"))), ]
nw_final1 <- as.data.frame(nw_within1)
dim(nw_final1)

nw.sf1 <- st_as_sf(nw_final1, coords = c('x', 'y')) %>%
  st_set_crs(4326) 

#inside nw corrid
incorr_nw1 <- lengths(st_intersects(nw.sf1, nw_corid)) > 0
incor_occ_nw1 <- as.data.frame(nw_final1[incorr_nw1, ])
dim(incor_occ_nw1)
incor_occ_nw1$corrid <- "Inside"

#outside nw corrid
outcorr_nw1 <- lengths(st_intersects(nw.sf1, nw_corid)) == 0
outcor_occ_nw1 <- as.data.frame(nw_final1[outcorr_nw1, ])
dim(outcor_occ_nw1)
outcor_occ_nw1$corrid <- "Outside"

nw_preds1 <- rbind(incor_occ_nw1, outcor_occ_nw1)
nw_preds1$Region <- "Northwest"
nw_preds1$Subspecies <- "Eastern WT"
head(nw_preds1)

#____crop by NC
nc_corid <- st_crop(corrid, nc)
plot(nc_corid$geometry)

nc_poly <- as(nc, "Spatial")
crs(nc_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

nc_within1 <- spatial_abu[!is.na(over(spatial_abu, as(nc_poly, "SpatialPolygons"))), ]
nc_final1 <- as.data.frame(nc_within1)
dim(nc_final1)

nc.sf1 <- st_as_sf(nc_final1, coords = c('x', 'y')) %>%
  st_set_crs(4326) 

#inside nc corrid
incorr_nc1 <- lengths(st_intersects(nc.sf1, nc_corid)) > 0
incor_occ_nc1 <- as.data.frame(nc_final1[incorr_nc1, ])
dim(incor_occ_nc1)
incor_occ_nc1$corrid <- "Inside"

#outside nc corrid
outcorr_nc1 <- lengths(st_intersects(nc.sf1, nc_corid)) == 0
outcor_occ_nc1 <- as.data.frame(nc_final1[outcorr_nc1, ])
dim(outcor_occ_nc1)
outcor_occ_nc1$corrid <- "Outside"

nc_preds1 <- rbind(incor_occ_nc1, outcor_occ_nc1)
nc_preds1$Region <- "North Central"
nc_preds1$Subspecies <- "Eastern WT"
head(nc_preds1)

#____crop by NE
ne_corid <- st_crop(corrid, ne)
plot(ne$geometry)
plot(ne_corid$geometry, col = 'green3', add = TRUE)

ne_poly <- as(ne, "Spatial")
crs(ne_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

ne_within1 <- spatial_abu[!is.na(over(spatial_abu, as(ne_poly, "SpatialPolygons"))), ]
ne_final1 <- as.data.frame(ne_within1)
dim(ne_final1)

ne.sf1 <- st_as_sf(ne_final1, coords = c('x', 'y')) %>%
  st_set_crs(4326) 

#inside ne corrid
incorr_ne1 <- lengths(st_intersects(ne.sf1, ne_corid)) > 0
incor_occ_ne1 <- as.data.frame(ne_final1[incorr_ne1, ])
dim(incor_occ_ne1)
incor_occ_ne1$corrid <- "Inside"

#outside ne corrid
outcorr_ne1 <- lengths(st_intersects(ne.sf1, ne_corid)) == 0
outcor_occ_ne1 <- as.data.frame(ne_final1[outcorr_ne1, ])
dim(outcor_occ_ne1)
outcor_occ_ne1$corrid <- "Outside"

ne_preds1 <- rbind(incor_occ_ne1, outcor_occ_ne1)
ne_preds1$Region <- "Northeast"
ne_preds1$Subspecies <- "Osceola"
head(ne_preds1)

#____crop by SW
sw_corid <- st_crop(corrid, sw) %>%
  st_set_crs("+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0") 

sw_poly <- as(sw, "Spatial") 
crs(sw_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

sw_within1 <- spatial_abu[!is.na(over(spatial_abu, as(sw_poly, "SpatialPolygons"))), ]
sw_final1 <- as.data.frame(sw_within1)
dim(sw_final1)

sw.sf1 <- st_as_sf(sw_final1, coords = c('x', 'y')) %>%
  st_set_crs(4326) 

#inside sw corrid
incorr_sw1 <- lengths(st_intersects(sw.sf1, sw_corid)) > 0
incor_occ_sw1 <- as.data.frame(sw_final1[incorr_sw1, ])
dim(incor_occ_sw1)
incor_occ_sw1$corrid <- "Inside"

#outside sw corrid
outcorr_sw1 <- lengths(st_intersects(sw.sf1, sw_corid)) == 0
outcor_occ_sw1 <- as.data.frame(sw_final1[outcorr_sw1, ])
dim(outcor_occ_sw1)
outcor_occ_sw1$corrid <- "Outside"

sw_preds1 <- rbind(incor_occ_sw1, outcor_occ_sw1)
sw_preds1$Region <- "Southwest"
sw_preds1$Subspecies <- "Osceola"
head(sw_preds1)

#____crop by S
s_corid <- st_crop(corrid, s)
plot(s_corid$geometry)

s_poly <- as(s, "Spatial") 
crs(s_poly) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0"

s_within1 <- spatial_abu[!is.na(over(spatial_abu, as(s_poly, "SpatialPolygons"))), ]
s_final1 <- as.data.frame(s_within1)
dim(s_final1)

s.sf1 <- st_as_sf(s_final1, coords = c('x', 'y')) %>%
  st_set_crs(4326) 

#inside s corrid
incorr_s1 <- lengths(st_intersects(s.sf1, s_corid)) > 0
incor_occ_s1 <- as.data.frame(s_final1[incorr_s1, ])
dim(incor_occ_s1)
incor_occ_s1$corrid <- "Inside"

#outside s corrid
outcorr_s1 <- lengths(st_intersects(s.sf1, s_corid)) == 0
outcor_occ_s1 <- as.data.frame(s_final1[outcorr_s1, ])
dim(outcor_occ_s1)
outcor_occ_s1$corrid <- "Outside"

s_preds1 <- rbind(incor_occ_s1, outcor_occ_s1)
s_preds1$Region <- "South"
s_preds1$Subspecies <- "Osceola"
head(s_preds1)

all_reg_preds1 <- rbind(nw_preds1, nc_preds1, ne_preds1, sw_preds1, s_preds1)

all_reg_preds1$corrid <- factor(all_reg_preds1$corrid, levels=c("Outside", "Inside"))
all_reg_preds1$Region <- as.factor(all_reg_preds1$Region)
all_reg_preds1$Subspecies <- as.factor(all_reg_preds1$Subspecies)

colnames(all_reg_preds1)[26] <- "FLWC"

all_sumary1 <- all_reg_preds1 %>% 
  dplyr::group_by(FLWC, Subspecies) %>% 
  dplyr::summarise(mean=mean(Intensity_mean), sd=mean(Intensity_sd))

#compute CI for relative abundance
dim(all_reg_preds1)
n11 <- 6365
#___eastern turkey
xbar_in_ewt <- 0.401
sd_in_ewt <- 0.409
xbar_out_ewt <- 0.424
sd_out_ewt <- 0.371

margin_in_ewt <- qt(0.975,df=n11-1)*sd_in_ewt/sqrt(n11)
lower_in_ewt <- xbar_in_ewt - margin_in_ewt
upper_in_ewt <- xbar_in_ewt + margin_in_ewt

margin_out_ewt <- qt(0.975,df=n11-1)*sd_out_ewt/sqrt(n11)
lower_out_ewt <- xbar_out_ewt - margin_out_ewt
upper_out_ewt <- xbar_out_ewt + margin_out_ewt

#___osceola
xbar_in_osc <- 0.419
sd_in_osc <- 0.410
xbar_out_osc <- 0.379
sd_out_osc <- 0.374

margin_in_osc <- qt(0.975,df=n11-1)*sd_in_osc/sqrt(n11)
lower_in_osc <- xbar_in_osc - margin_in_osc
upper_in_osc <- xbar_in_osc + margin_in_osc

margin_out_osc <- qt(0.975,df=n11-1)*sd_out_osc/sqrt(n11)
lower_out_osc <- xbar_out_osc - margin_out_osc
upper_out_osc <- xbar_out_osc + margin_out_osc

# Difference in intensity mean for Eastern WT
all_reg_preds1_eastern <- all_reg_preds1 %>%
  dplyr::filter(Subspecies == "Eastern WT")

hist(all_reg_preds1_eastern$Intensity_mean)

easternwdabund.mod <- glm(Intensity_mean~FLWC,family = gaussian(), data = all_reg_preds1_eastern)
summary(easternwdabund.mod)
AIC(easternwdabund.mod)
r2(easternwdabund.mod)

# Difference in intensity mean for Osceola WT
all_reg_preds1_osceola <- all_reg_preds1 %>%
  dplyr::filter(Subspecies == "Osceola")

hist(all_reg_preds1_osceola$Intensity_mean)

osceolawdabund.mod <- glm(Intensity_mean~FLWC,family = gaussian(), data = all_reg_preds1_osceola)
summary(osceolawdabund.mod)
AIC(osceolawdabund.mod)
r2(osceolawdabund.mod)

#plot violin
sbsp_viol1 <- ggplot(all_reg_preds1, aes(x = Subspecies, y = Intensity_mean, fill=FLWC))+
  geom_violin(position = position_dodge(width = 1)) +
  scale_fill_manual(values = c("Inside" = "darkolivegreen4", "Outside" = "grey80"))+
  geom_boxplot(data = all_reg_preds1,
               aes(x = Subspecies, y = Intensity_mean, col=FLWC), fill="white",
               position = position_dodge(width = 1), width=0.2, outlier.shape = NA)+
  geom_boxplot(position = position_dodge(width = 1), alpha=0, width=0.2)+
  scale_color_manual(values = c("Inside" = "grey10", "Outside" = "grey10"))+
  labs(title="",x="Subspecies", y = "Relative abundance")+
  theme_bw()


sbsp_viol1 + theme(axis.text = element_text(size = 20, colour = 'black'),
                   axis.title = element_text(size=24),
                   legend.position = "none")


ggsave("Figures/Fig3F.png", height = 5, width = 7, dpi = 400)




# Figure S1 ---------------------------------------------------------------

# Figure S1 showing FWC regions, for delineating subspecies ranges
regions <- st_read("Spatial_files/FWC_Regions/FWC_Regions.shp")
regions <- st_transform(regions, 4326)

fig_s1 <- ggplot() + 
  geom_sf(data = regions 
          ,aes(fill = FWC_Region))+
  geom_sf(data = corrid$geometry)+
  scale_fill_manual(values =c("South"="yellow","Southwest"="lightblue",
                              "Northeast"="green","North Central"="orange","Northwest"="violet"))+
  geom_sf(data=regions$geometry, color="black", alpha=0, lwd=1.0)+
  theme_bw()+
  theme(plot.title = element_text(size = 25, face = "bold"),
        axis.text = element_text(size = 15, color = "black"))

ggsave('FigS1.png', height = 6, width = 8, dpi=400,
       units = 'in')


