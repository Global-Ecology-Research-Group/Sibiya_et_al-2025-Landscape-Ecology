This repository contains all the code and files used in the analyses reported in the "Data integration reveals that a statewide corridor initiative maintains greater wild turkey relative abundance and occupancy" article, which is published in Landscape Ecology.

# Code folder

This folder contains 5 R scripts which can be used to repeat the results presented in the article and supplemental material. Below is a description of each script:

**1_Create_raster_stack** – This script is used to make the environmental covariate raster stack, which is used the occupancy and relative abundance analyses. This script cannot be run because the raw raster files that are inputted are too large to push to GitHub. However, the output file is provided in the repository. To learn more about the environmental covariates that we used in this script, see Table S1 of the article.

**2_Occupancy_model** – This script uses the raster stack of environmental covariates and eBird data to run an occupancy model.

**3_Relative_abundance_claculation** – This script uses the raster stack of environmental variables and eBird data, FWC Wild Turkey count data, and iNaturalist data to calculate wild turkey relative abundance. In this code, several model outputs are saved to the repository, but these outputs are not shared to the repository because they are too large to push to GitHub. The outputs are: `out_sp_wetland_temp.RDS`, `dataset_out_1.5.RDS`, `model_mesh_1.5_up.RDS`, `model_mesh_2.5.RDS`, `model_meshTwo.RDS`, and `out_sp_noIncident.RDS`. Additionally, the model results from testing different priors were too large to store. Some of these outputs are used in the 4_Figure_creation_and_inside_outside_corridor_comparision code. Users may run this script to obtain the model outputs if desired.

**4_Figure_creation_and_inside_outside_corridor_comparison** – This script is used is to create the figures presented in the article. Additionally, statistical analyses are run to compare occupancy, relative abundance, and productivity measures inside and outside the Wildlife Corridor. Some portions of the code that require the model outputs from the relative abundance calculation will not work (see comment above).

**5_Supplemental_analysis_future_landuse_predictions** – This script is used to run a supplemental analysis to show that that the Florida Wildlife Corridor could become more beneficial to Wild Turkey occupancy and relative abundance under future urbanization and land use change scenarios. This script will not fully run because the land use prediction raster is not available in this repository because it was too large to push. However, if users want to retrieve this raster, it is available here: <https://catalog.data.gov/dataset/iclus-v2-1-1-land-use-projections-for-ssp2-and-rcp4-5-pathways13>. We used LCLUS v2.1.1 and the map titled "ICLUS_v2_1_1_land_use_conus_2100_ssp2_rcp45_giss_e2_r.tif".

# Data Folder

This folder contains the data used in the analyses. The raw data is all available in this repository, but some intermediate files cannot be stored due to their file size. The following is a description of data present in this repository:

**eBird_data** – This folder contains two files that were downloaded from eBird. The first is `WITU_Checklists_data_US-FL.RDS`, this contains data on all the checklists reported in Florida. The second is `WITU_Presence_data_US-FL.RDS`, this contains information on the checklists where Wild Turkeys were observed.

**FWC_data** – This folder contains Wild Turkey count data, provided by the Florida Fish and Wildlife Commission.

**iNaturalist_data** – This folder contains iNaturalist observations data of Wild Turkeys. **Data Citation:** GBIF.org 2023. GBIF Occurrence Download <https://doi.org/10.15468/dl.63caaa>

**Intermediate_data** – This folder contains all intermediate data files outputted from the code. Some files are not shared to this repository because they are too large to push.

# Figures Folder

This folder contains all the main figures and supplemental figures presented in the article.

# Spatial Files Folder

This folder contains the raster and shapefiles used in the R scripts. Following is a description of the data presented in this folder:

**FL_state_shapfile** – A shapefile of Florida.

**Florida Wildlife Corridor** – A shapefile of the Florida Wildlife Corridor.

**FWC_Regions** – A shapefile of FWC defined sub-regions which were used to distinguish the Eastern Wild Turkey and Osceola Wild Turkey subspecies' ranges. We additionally provide the dividing line between the subspecies' ranges for mapping purposes.

**Predicted_land_use_change** – This folder contains the land cover codes we used to map the projected influence of the Florida Wildlife Corridor on Wild Turkeys in 2100. The projection raster is too large to push to the repository, so it is not provided. If users want to retrieve this raster, it is available here: <https://catalog.data.gov/dataset/iclus-v2-1-1-land-use-projections-for-ssp2-and-rcp4-5-pathways13>. We used LCLUS v2.1.1 and the map titled "ICLUS_v2_1_1_land_use_conus_2100_ssp2_rcp45_giss_e2_r.tif".

**Spatial_Covariates** – This folder contains spatial covariates used to create the environmental covriate raster stack, and the resulting raster stack named `cov_NLCDstack_20240820.tif` which was used in the occupancy and relative abundance analyses. Some raw raster files are not provided because they are too large to push to the GitHub repository.
