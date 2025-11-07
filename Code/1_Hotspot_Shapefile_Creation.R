# Code to create shapefiles of eBird hotspots

library(dplyr)
library(sf)
library(terra)
library(mapview)

# read in eBird data
all_cl <- readRDS("Data/eBird_data/WITU_Checklists_data_US-FL.RDS")

# following the recommendations of Hochachka et al. 2023, we will buffer each location by 1.5 km 
# which is sufficient for 5 km survey tracks and to get an idea of the habitat Wild Turkey's would 
# be using in the area. 

cl_buff <- all_cl %>% 
  group_by(LOCALITY_ID) %>%
  dplyr::summarise(LATITUDE=first(LATITUDE), LONGITUDE=first(LONGITUDE)) %>%
  st_as_sf(coords=c("LONGITUDE", "LATITUDE"), crs=4326) %>%
  st_transform(32617) %>% # transform to UTM so we can define buffer in meters
  st_buffer(1500) %>%
  st_transform(4326) # transform back to lat/long

# plot points to check the data
plot(cl_buff)

# save shapefile
st_write(cl_buff, "Data/eBird_Hotspot_Shapefile", driver="ESRI Shapefile")
# this file is not stored in this repository becauase it is too large to push to GitHub

# References

# Hochachka, W. M., Ruiz-Gutierrez, V., & Johnston, A. (2023). Considerations for fitting occupancy 
# models to data from eBird and similar volunteer-collected data. Ornithology, 140(4), ukad035.