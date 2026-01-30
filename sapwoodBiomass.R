#Written by Cindy Norton 2022
#install.packages('car')
library('ggplot2')
library(dplyr)
library(car)
library(reshape2)
library(gridExtra)
library(tidyverse)
library(mgcv)   # for GAMs



thermal_data_dry <- readxl::read_xlsx('//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/Figures_Metadata_sapwood_sampling_080222.xlsx', sheet = 1) %>% 
  filter(weather == 'dry') %>%
  mutate(
    # Ensure key columns are numeric
    across(c(Core_radius_cm, Sapwood_width_visual_cm, Sapwood_width_thermal_cm), as.numeric))%>%
  mutate(
    Heartwood_radius_thermal = as.numeric(Core_radius_cm) - as.numeric(Sapwood_width_thermal_cm),
    Heartwood_radius_visual = as.numeric(Core_radius_cm) - as.numeric(Sapwood_width_visual_cm),
    SH_ratio_thermal = as.numeric(Sapwood_width_thermal_cm) / Heartwood_radius_thermal,
    SH_ratio_visual = as.numeric(Sapwood_width_visual_cm) / Heartwood_radius_visual,
    Sapwood_area_thermal = pi * as.numeric(Core_radius_cm)^2 - pi * Heartwood_radius_thermal^2,
    Sapwood_area_visual = pi * as.numeric(Core_radius_cm)^2 - pi * Heartwood_radius_visual^2,
    Heartwood_area_thermal = pi * Heartwood_radius_thermal^2,
    Heartwood_area_visual = pi * Heartwood_radius_visual^2
  )%>%
  rename(DBH = DBH_cm)%>%
  group_by(Species, Tree_ID) %>%
  filter(!is.na(DBH) & !is.na(Sapwood_area_thermal) & DBH > 0 & Sapwood_area_thermal > 0)
# group by Species and TreeID
options("scipen" = 100, "digits" = 2)



library(mgcv)  # for GAM

windows()
ggplot(thermal_data_dry, aes(x = DBH, y = Sapwood_width_thermal_cm, color = Species)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "gam", formula = y ~ s(x), se = TRUE, linetype = "dashed", size = 1) +
  labs(
    x = "DBH (cm)",
    y = "Sapwood Width (cm)",
    title = "DBH vs Sapwood Width by Species (Nonlinear GAM)"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right")





library(mgcv)  # for GAM

windows()
ggplot(thermal_data_dry, aes(x = DBH, y = Sapwood_area_thermal, color = Species)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "gam", formula = y ~ s(x), se = TRUE, linetype = "dashed", size = 1) +
  labs(
    x = "DBH (cm)",
    y = "Sapwood Width (cm)",
    title = "DBH vs Sapwood Width by Species (Nonlinear GAM)"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right")





# Linear model: DBH vs Sapwood Width
windows()
ggplot(thermal_data_dry, aes(x = DBH, y = Sapwood_width_thermal_cm, color = Species)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, linetype = "dashed", size = 1) +
  labs(
    x = "DBH (cm)",
    y = "Sapwood Width (cm)",
    title = "DBH vs Sapwood Width by Species (Linear Model)"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right")


# Linear model: DBH vs Sapwood Area
windows()
ggplot(thermal_data_dry, aes(x = DBH, y = Sapwood_area_thermal, color = Species)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, linetype = "dashed", size = 1) +
  labs(
    x = "DBH (cm)",
    y = "Sapwood Area (cm²)",
    title = "DBH vs Sapwood Area by Species (Linear Model)"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right")


















library(dplyr)
library(broom) # for tidy regression results

# Fit log-log model per species
sapwood_constants <- thermal_data_dry %>%
  group_by(Species) %>%
  do({
    fit <- lm(log(Sapwood_area_thermal) ~ log(DBH), data = .)
    tibble(
      Species = unique(.$Species),
      B1 = coef(fit)[2],                  # slope
      B2 = exp(coef(fit)[1]),              # intercept back-transformed
      R2 = summary(fit)$r.squared,
      n = nrow(.)
    )
  })

sapwood_constants































#Written by Cindy Norton 2022
#Script segments a point cloud into clusters using watershed segmentation on rasterized point cloud
#install.packages('VoxR')
#remotes::install_github('bi0m3trics/spanner')
#install.packages("remotes")
#install.packages(c('spanner','readxl',"dplR","dplyr","tidyr", "geosphere", "lidR", "raster", "TreeLS", "rgdal", "rgeos", "sp","sf","tibble","ggplot2","tidyverse"),dependencies=TRUE)
#remotes::install_github("Jean-Romain/lidR", dependencies=TRUE)
#remotes::install_github('tiagodc/TreeLS',dependencies=TRUE)
#remotes::install_github('cszang/treeclim',dependencies=TRUE)
#install.packages("janitor")
gc()
#Packages <- c("dplyr", "ggplot2",  "httr", "rjson", "splitstackshape", "jsonlite", "curl","purrr","reshape2","tidyr","stringr","broom","modelr","lubridate")
#lapply(Packages, library, character.only = TRUE)
#library("pracma")
Packages <- c('cowplot','matrixStats','patchwork','treeclim','remotes','readxl',"dplR","dplyr","tidyr", "geosphere", "lidR", 'terra',"sf","tibble","ggplot2","tidyverse","lubridate","janitor")
lapply(Packages, library, character.only = TRUE)


setwd("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/")

options(scipen=999)

############################################ Tree Ring and Ground Fusion ####################################################
#SET the path for folder where you have the file stoblue, each function will load the data format
groundA =   readxl::read_excel('//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Metadata/MtBigelow_Metadata/metadata_MtBigelow_Spring_2022.xlsx', sheet=1)
groundC =   readxl::read_excel('//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Metadata/MtBigelow_Metadata/metadata_MtBigelow_Spring_2022.xlsx', sheet=2)
groundB =   readxl::read_excel('//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Metadata/MtBigelow_Metadata/metadata_MtBigelow_Spring_2022.xlsx', sheet=3)
MBA<- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Treerings/MtBigelow_Treerings/MBA_revised.rwl"
MBB<- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Treerings/MtBigelow_Treerings/MBB.rwl"
MBC<- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Treerings/MtBigelow_Treerings/MBC.rwl"

mtB_A_xyz <- "//snow/projects/Babst_Lidar_treering_CLNF/CLNorton/outputs/TLS_Bigelow_A_PCGR.xyz"
mtB_C_xyz <- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/outputs/TLS_Bigelow_C_GRPC.xyz"

drone <-  "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/outputs/Mt.Bigelow_lidarFlight/Mt_Bigelow_2022_Final.las"
climate <- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/outputs/Mt.bigelow_prism_metereological.xlsx"
#noaa_climate_csv <- read.csv("https://www.ncei.noaa.gov/access/services/data/v1?dataset=daily-summaries&dataTypes=PRCP,TMAX,TMIN&stations=USC00025737,USC00025734,USC00025735,USC00025733,USC00025732,USC00026202&startDate=1950-01-01&endDate=2022-12-19&format=csv&options=includeStationName:1&includeStationName=true&units=metric")
#rwl<-dplR::read.rwl(tree) #read file path of rwl


###FUNCTION 1 - tree ring data parse and formatting###
#raw tree ring data parsing and mean tree cores
treering_parse <- function(tree) {
  rwl<-dplR::read.rwl(tree) #read file path of rwl
  detrend.rwi <- dplR::detrend(rwl = rwl, method = "Spline") %>% #detrend rwl
    t() %>% #transpose years as columns and row as each core sample 
    as.data.frame() %>% #as data frame
    dplyr::rename_with( ~ paste0(.x)) %>% #adding "year_" to each year column name for unique identifiers
    tibble::rownames_to_column()%>% #converts sample row name into a column to be parsed
    tidyr::separate(rowname,
                    into = c("site", "coreID"),
                    sep = "(?<=[A-ZA-Z])(?=[0-9])") %>% ## separates column of site and treeID
    tidyr::separate(coreID,
                    into = c("treeID", "core"),
                    sep = "(?<=[0-9])(?=[A-ZA-Za-z])")
  return(detrend.rwi)}
MBA_parse <- treering_parse(MBA)
MBB_parse <- treering_parse(MBB)
MBC_parse <- treering_parse(MBC)

#write.csv(data.transpose, file = "datatranspose.csv")
















##RAW GROUND DATA
MBA_coor <-c(-110.72624,32.41585) 	
MBB_coor <-c(-110.72578,32.41596) 	
MBC_coor <-c(-110.72517,32.41548) 	


###FUNCTION 2 - ground data azimuth and distance to coordinates###
ground_parse <- function(coor, ground) { #read xlsx ground metadata file
  dist_azim <- ground
  coor_list <- list() #creates empty list for new coordinates
  
  for (i in 1:nrow(dist_azim)) { #for loop to create a lat long for each azimuth and distance from plot center lat and lon
    stemAzimuth <- dist_azim$Azimuth[i] #grab azimuth
    stemDistance <- dist_azim$Distance[i] #grab distance
    
    new_coordinates <- geosphere::destPoint(coor, stemAzimuth,  stemDistance) %>% #estimates new lat lon coordinate
      as.data.frame() %>% #make as data frame
      add_column(treeID = dist_azim$treeID[i]) %>% #add treeID column of that tree
      add_column(stemAzimuth = stemAzimuth) %>% #add Azimuth column of that tree
      add_column(stemDistance = stemDistance) %>% #add Distance column of that tree
      add_column(Species = dist_azim$Species[i]) %>% #add Species column of that tree
      add_column(Height = dist_azim$Height[i])%>% #add Height column of that tree
      add_column(DBH = dist_azim$DBH[i]) #add DBH column of that tree
    
    
    coor_list[[i]] <- new_coordinates #put result of loop in list
    
  }
  
  coor_df<- coor_list %>% bind_rows() %>% na.omit() #remove NA rows
  
  
  return(coor_df)
}

MBA_ground <- ground_parse(MBA_coor, groundA)%>%
  mutate(Species = case_when(
    Species == "ponderosa"    ~ "PIPO",
    Species == "strobiformis" ~ "PISF",
    Species == "menziesii"    ~ "PSME",
    TRUE                      ~ Species   # keep other Species unchanged
  ))

MBB_ground <- ground_parse(MBB_coor, groundB) %>%
  mutate(Species = case_when(
    Species == "ponderosa"    ~ "PIPO",
    Species == "strobiformis" ~ "PISF",
    Species == "menziesii"    ~ "PSME",
    TRUE                      ~ Species   # keep other Species unchanged
  ))

MBC_ground <- ground_parse(MBC_coor, groundC)  %>%
  mutate(Species = case_when(
    Species == "ponderosa"    ~ "PIPO",
    Species == "strobiformis" ~ "PISF",
    Species == "menziesii"    ~ "PSME",
    TRUE                      ~ Species   # keep other Species unchanged
  ))





all_ground<- MBA_ground%>%bind_rows(MBB_ground)%>%bind_rows(MBC_ground) 







###FUNCTION 3 -  tree ring and ground data merge###
###TREE rings and ground merge#####
treering_ground <- function (treering_parse, ground_parse, plot) {
  
  treering_ground_join <- treering_parse %>% 
    subset(site == plot) %>% #subsets to input plot
    lapply(as.numeric)%>% #makes numeric
    as.data.frame() %>% #makes into df
    group_by(treeID) %>% #groups data by the treeID
    summarise(across(-c(site, core), mean, na.rm = TRUE))%>% #a mean summary of multiple cores per tree
    left_join(ground_parse, by = "treeID") 
  #joins tree ring data with ground metadat using treeID
  colnames(treering_ground_join)<-gsub("X","",colnames(treering_ground_join))
  
  return(treering_ground_join)
}

MBA_treering_ground <- treering_ground(MBA_parse, MBA_ground, "MBA")
MBB_treering_ground <- treering_ground(MBB_parse, MBB_ground, "MBB")
MBC_treering_ground <- treering_ground(MBC_parse, MBC_ground, "MBC")


























###FUNCTION 4 - DBH and Percentage reconstruction###
###DBH RECONSTRUCTIONS
DBH_recon <- function(tree,ground_parse){
  
  rwl<-dplR::read.rwl(tree)%>%#read file path of rwl
    t() %>% #transpose years as columns and row as each core sample 
    as.data.frame() %>% #as data frame
    dplyr::rename_with( ~ paste0("year_",.x)) %>% #adding "year_" to each year column name for unique identifiers
    tibble::rownames_to_column()%>% #converts sample row name into a column to be parsed
    tidyr::separate(rowname,
                    into = c("site", "coreID"),
                    sep = "(?<=[A-ZA-Z])(?=[0-9])") %>% ## separates column of site and treeID
    tidyr::separate(coreID,
                    into = c("treeID", "core"),
                    sep = "(?<=[0-9])(?=[A-ZA-Za-z])")%>%
    rev()
  
  treering_tree <- rwl %>% 
    lapply(as.numeric)%>% #makes numeric
    as.data.frame() %>% #makes into df
    group_by(treeID) %>% #groups data by the treeID
    summarise(across(-c(site, core), mean, na.rm = TRUE))%>%
    left_join(ground_parse, by = "treeID") %>%
    as.data.frame()
  
  treering_tree[is.na(treering_tree)] <- 0  #zero all NA
  year_cols <- which(substr(x = colnames(treering_tree), start = 1, stop = 4) == "year")  # Identify the columns that have data of interest which are year columns
  treering_tree$sum <- rowSums(x = treering_tree[, year_cols], na.rm = TRUE)  #row sums all the years into column, removing NA 
  csum <- treering_tree  # Make a copy of that data frame that we will use for difference
  csum[, year_cols] <- sapply(1:ncol(csum[, year_cols]), function(col){rowSums(csum[, year_cols][1:col], na.rm = TRUE)}) #convert years to cumulative sum of year columns
  dif <- csum # Make a copy of that data frame that we will use for difference
  dif[, year_cols] <- (dif$sum) - (dif[, year_cols]) #calculate difference
  frac <- csum # Make a copy of that data frame that we will use for difference
  frac[, year_cols] <- dif[, year_cols]/dif$sum #calculate difference
  dbh <- csum # Make a copy of that data frame that we will use for difference
  dbh[, year_cols] <- as.numeric(frac$DBH)*frac[, year_cols] #calculate difference
  
  # Reality check to see that percentages add up to 100
  
  return(dbh)
}



MBA_DBH_recon_results <- DBH_recon(MBA, MBA_ground)%>%
  mutate(Species = case_when(
    Species == "ponderosa"    ~ "PIPO",
    Species == "strobiformis" ~ "PISF",
    Species == "menziesii"    ~ "PSME",
    TRUE                      ~ Species   # keep other Species unchanged
  ))
MBB_DBH_recon_results <- DBH_recon(MBB, MBB_ground)%>%
  mutate(Species = case_when(
    Species == "ponderosa"    ~ "PIPO",
    Species == "strobiformis" ~ "PISF",
    Species == "menziesii"    ~ "PSME",
    TRUE                      ~ Species   # keep other Species unchanged
  ))
MBC_DBH_recon_results <- DBH_recon(MBC, MBC_ground)%>%
  mutate(Species = case_when(
    Species == "ponderosa"    ~ "PIPO",
    Species == "strobiformis" ~ "PISF",
    Species == "menziesii"    ~ "PSME",
    TRUE                      ~ Species   # keep other Species unchanged
  ))





write.csv(MBA_DBH_recon_results, file = "MBA_DBH_recon_results.csv")
write.csv(MBB_DBH_recon_results, file = "MBB_DBH_recon_results.csv")
write.csv(MBC_DBH_recon_results, file = "MBC_DBH_recon_results.csv")















###DBH GROWTH RECONSTRUCITONS


####MERGE PLOTS AND SUBSET BY Species### format for treeclim ###
MBA_PIPO_growth = MBA_DBH_recon_results %>% filter(Species == "PIPO") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBA"))%>%
  rename(year = 1)
MBB_PIPO_growth = MBB_DBH_recon_results %>% filter(Species == "PIPO") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBB"))%>%
  rename(year = 1)
MBC_PIPO_growth = MBC_DBH_recon_results %>% filter(Species == "PIPO") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBC"))%>%
  rename(year = 1)


MB_all_PIPO_growth = MBB_PIPO_growth %>% left_join(MBA_PIPO_growth, by = "year") %>% 
  left_join(MBC_PIPO_growth, by = "year")%>%
  slice(-c(217:224))%>%
  mutate_at(c(2:46), as.numeric)%>%
  mutate(PIPO_mean = rowMeans(across(2:46), na.rm = TRUE))%>%
  apply(2,rev) %>%
  as.data.frame()%>%
  mutate_at(-1,as.numeric) %>%
  mutate_if(is.numeric, ~na_if(., 0))

#write.csv(MB_all_PIPO_growth, file = "MB_all_PIPO_growth_100323.csv")




MBA_PSME_growth = MBA_DBH_recon_results %>% filter(Species == "PSME") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBA"))%>%
  rename(year = 1)
MBB_PSME_growth = MBB_DBH_recon_results %>% filter(Species == "PSME") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBB"))%>%
  rename(year = 1)
MBC_PSME_growth = MBC_DBH_recon_results %>% filter(Species == "PSME") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBC"))%>%
  rename(year = 1)



MB_all_PSME_growth = MBB_PSME_growth %>% left_join(MBA_PSME_growth, by = "year")%>% 
  left_join(MBC_PSME_growth, by = "year") %>%
  slice(-c(217:224))%>%                                                           
  mutate_at(c(2:17), as.numeric) %>%
  mutate(PSME_mean = rowMeans(across(2:17), na.rm = TRUE))%>%
  apply(2,rev) %>%
  as.data.frame()%>%
  mutate_at(-1,as.numeric) %>%
  mutate_if(is.numeric, ~na_if(., 0)) 

#write.csv(MB_all_PSME_growth, file = "MB_all_PSME_growth_100323.csv")


MBA_PISF_growth = MBA_DBH_recon_results %>% filter(Species == "PISF") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBA"))%>%
  rename(year = 1)
MBB_PISF_growth = MBB_DBH_recon_results %>% filter(Species == "PISF") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBB"))%>%
  rename(year = 1)
MBC_PISF_growth = MBC_DBH_recon_results %>% filter(Species == "PISF") %>% t() %>% as.data.frame() %>% rownames_to_column() %>% rename(year = rowname)%>%
  row_to_names(1) %>%
  rename_at(vars(-treeID),function(x) paste0(x,"_MBC"))%>%
  rename(year = 1)


MB_all_PISF_growth = MBB_PISF_growth %>% left_join(MBA_PISF_growth, by = "year") %>% 
  left_join(MBC_PISF_growth, by = "year") %>%
  slice(-c(217:224)) %>%
  mutate_at(-c(1), as.numeric) %>%
  mutate(PISF_mean = rowMeans(across(2:42), na.rm = TRUE))%>%
  apply(2,rev) %>%
  as.data.frame()%>%
  mutate_at(-1,as.numeric)%>% 
  mutate_if(is.numeric, ~na_if(., 0))


#write.csv(MB_all_PISF_growth, file = "MB_all_PISF_growth_100323.csv")


MB_all_growth_recon <- MB_all_PIPO_growth %>% 
  left_join(MB_all_PSME_growth ,by = "year") %>% 
  left_join(MB_all_PISF_growth ,by = "year") %>% na.omit() %>%
  t()%>%
  as.data.frame()%>%
  purrr::set_names(as.character(slice(., 1))) %>%
  slice(-1) %>%
  mutate_all(as.numeric) %>% rev() %>%t()%>%
  as.data.frame()%>%
  slice(-c(1:7)) 
#write.csv(MB_all_growth_recon,'MB_all_growth_recon.csv')

#windows()
#plot(MB_all_PIPO_growth$PIPO_mean, type = 'l', lwd = 2, col = 'red')
#lines(MB_all_PSME_growth$PSME_mean, lwd = 2, col = 'green')
#lines(MB_all_PISF_growth$PISF_mean, lwd = 2, col = 'blue')
#legend("bottomright",legend=c("PIPO","PM","PISF"),lty=1, col = c('red','green','blue'),cex = 1,bty="n", lwd = 2)

#P. PIPO 	Pine, PIPO 	122 	0.38 	9 
#Pseudotsuga PSME 	Douglas-fir 	202 	0.45 	23 
#P. strobus 	Pine, eastern white 	129 	0.34 	14 

#Chojnacky et al. 2014 blanket group
#Group	Taxa	Median specific gravity	β0	β1	
#Conifer	Pseudotsuga	0.45	−2.4623	2.4852	
#Conifer	Pinus ≥ 0.45 spg	0.47	−30.1006	2.6465
#Conifer	Pinus < 0.45 spg	0.39	−2.6177	2.4638	

##PIPO
#Callaway et al. 1994 desert
#LM = -1.398 + 1.805(log dbh),
#ln(biomass) = β0 + β1 ln(dbh)

#kaye et al. 2005 flagstaff
#biomass = a × e^[b+ln(dbh)×c]
#1.0469e^(-4.1279+ln(DBH)2.2391)
#write.csv(MB_all,'MB_all.csv')
##biomass
#years
#3:48, 3:40



##basal increment
#years
#MB_all_PIPO_basal = read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PIPO_growth_100323_subset.csv")%>% 
#  mutate(across(3:48, ~ pi*((./2)^2)))%>%
#  #slice(-(1:144))%>%
#  mutate(PIPO_basal = rowMeans(dplyr::select(., 3:48),na.rm=TRUE), 
#         PIPO_basal_sdev = rowSds(as.matrix(.[3:48]),na.rm=TRUE))%>%
#  mutate(across(3:48, ~ (((.))-lag(.))))%>%
#  mutate(PIPO_increment = rowMeans(dplyr::select(., 3:48),na.rm=TRUE), 
#         PIPO_increment_sdev = rowSds(as.matrix(.[3:48]),na.rm=TRUE))

#MB_all_PISF_basal =  read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PISF_growth_100323_subset.csv")%>%
#  mutate(across(3:43, ~ pi*((./2)^2)))%>%
#  #slice(-(1:144))%>%
#  mutate(PISF_basal = rowMeans(dplyr::select(., 3:43),na.rm=TRUE), 
#         PISF_basal_sdev = rowSds(as.matrix(.[3:43]),na.rm=TRUE))%>%
#  mutate(across(3:43, ~ (((.))-lag(.))))%>%
#  mutate(PISF_increment = rowMeans(dplyr::select(., 3:43),na.rm=TRUE), 
#         PISF_increment_sdev = rowSds(as.matrix(.[3:43]),na.rm=TRUE))

#MB_all_PM_basal =  read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PSME_growth_100323.csv")%>%
#  mutate(across(3:18, ~ pi*((./2)^2)))%>%
#  #slice(-(1:144))%>%
#  mutate(PM_basal = rowMeans(dplyr::select(., 3:18),na.rm=TRUE), 
#         
#         PM_basal_sdev = rowSds(as.matrix(.[3:18]),na.rm=TRUE))%>%
#  mutate(across(3:18, ~ (((.))-lag(.))))%>%
#  mutate(PM_increment = rowMeans(dplyr::select(., 3:18),na.rm=TRUE), PM_increment_sdev = rowSds(as.matrix(.[3:18]),na.rm=TRUE))

#AGE
#BIOMASS
#age
MB_all_PIPO_biomass_age = read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PIPO_growth_100323_narm.csv")%>%
  mutate(PIPO_biomass = exp(-2.6177+2.4638 * log(as.numeric(PIPO))))%>%
  mutate(across(3:48, ~ exp((-2.6177+2.4638 * log(.)))))%>%
  #slice(-(50:216))%>%
  mutate(PIPO_biomass_age = rowMeans(dplyr::select(., 3:48),na.rm=TRUE), PIPO_biomass_age_sdev = rowSds(as.matrix(.[3:48]),na.rm=TRUE))%>%
  mutate(across(3:48, ~ (((.))-lag(.))))%>%
  mutate(PIPO_increment_age = rowMeans(dplyr::select(., 3:48),na.rm=TRUE), PIPO_increment_sdev_age = rowSds(as.matrix(.[3:48]),na.rm=TRUE))

MB_all_PISF_biomass_age =  read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PISF_growth_100323_narm.csv")%>% 
  mutate(PISF_biomass = exp(-2.6177+2.4638 * log(as.numeric(PISF)))) %>%
  mutate(across(3:43, ~ exp((-2.6177+2.4638 * log(.)))))%>%  
  #slice(-(50:216))%>%
  mutate(PISF_biomass_age = rowMeans(dplyr::select(., 3:43),na.rm=TRUE), PISF_biomass_age_sdev = rowSds(as.matrix(.[3:43]),na.rm=TRUE))%>%
  mutate(across(3:43, ~ (((.))-lag(.))))%>%
  mutate(PISF_increment_age = rowMeans(dplyr::select(., 3:43),na.rm=TRUE), PISF_increment_sdev_age = rowSds(as.matrix(.[3:43]),na.rm=TRUE))

MB_all_PM_biomass_age =  read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PSME_growth_100323_narm.csv")%>% 
  mutate(PSME_biomass = exp(-2.4623 + 2.4852 * log(as.numeric(PSME)))) %>%
  mutate(across(3:18, ~ exp((-2.4623+2.4852 * log(.)))))%>%
  #slice(-(50:216))%>%
  mutate(PM_biomass_age = rowMeans(dplyr::select(., 3:18),na.rm=TRUE), PM_biomass_age_sdev = rowSds(as.matrix(.[3:18]),na.rm=TRUE))%>%
  mutate(across(3:18, ~ (((.))-lag(.))))%>%
  mutate(PM_increment_age = rowMeans(dplyr::select(., 3:18),na.rm=TRUE), PM_increment_sdev_age = rowSds(as.matrix(.[3:18]),na.rm=TRUE))

MB_all_biomass_age <- MB_all_PIPO_biomass_age %>%
  select(c(PIPO = PIPO_biomass_age, PIPO_std = PIPO_biomass_age_sdev)) %>%
  mutate(PISF = MB_all_PISF_biomass_age$PISF_biomass_age,
         PISF_std = MB_all_PISF_biomass_age$PISF_biomass_age_sdev,
         PSME = MB_all_PM_biomass_age$PM_biomass_age,
         PSME_std = MB_all_PM_biomass_age$PM_biomass_age_sdev)%>% rownames_to_column()%>%
  filter(as.numeric(rowname) <= 75)



MB_all_biomass_age_loess <- MB_all_biomass_age %>% 
  mutate(ymin_PIPO = predict(loess(formula = (PIPO - PIPO_std) ~ row_number(), span = 0.2)),
         ymax_PIPO = predict(loess(formula = (PIPO + PIPO_std) ~ row_number(), span = 0.2)),
         ymin_PISF = predict(loess(formula = (PISF - PISF_std) ~ row_number(), span = 0.2)),
         ymax_PISF = predict(loess(formula = (PISF + PISF_std) ~ row_number(), span = 0.2)),
         ymin_PSME = predict(loess(formula = (PSME - PSME_std) ~ row_number(), span = 0.2)),
         ymax_PSME = predict(loess(formula = (PSME + PSME_std) ~ row_number(), span = 0.2)))

MB_all_biomass_age_long_biomass <- MB_all_biomass_age_loess %>%
  pivot_longer(cols = c(PIPO, PISF, PSME),
               names_to = "Species", values_to = "biomass") 
MB_all_biomass_age_long_ymax <- MB_all_biomass_age_loess %>%
  pivot_longer(cols = c(ymax_PIPO, ymax_PISF, ymax_PSME),
               names_to = "Species_ymax", values_to = "ymax") 
MB_all_biomass_age_long_ymin <- MB_all_biomass_age_loess %>%
  pivot_longer(cols = c(ymin_PIPO, ymin_PISF, ymin_PSME),
               names_to = "Species_ymin", values_to = "ymin") 



MB_all_biomass_age_long <- MB_all_biomass_age_long_biomass%>% cbind(MB_all_biomass_age_long_ymax)%>% cbind(MB_all_biomass_age_long_ymin)%>%
  select(c(1,Species, biomass, ymax, ymin))%>%
  rename(age=rowname)

Species_colors <- c("PIPO" = 'red', "PISF" = 'blue', "PSME" = 'green')
Species_labels <- c("PIPO" = "PIPO", "PISF" = "PISF", "PSME" = "PSME")



windows()

# Plotting
ggplot(MB_all_biomass_age_long, aes(x = as.numeric(age), y = biomass, color = Species)) +
  # Add ribbon for standard deviation
  geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = Species), alpha = 0.2, color = NA) +
  # Loess smoothing line
  geom_smooth(method = "loess", se = FALSE, linetype = "solid") +
  # Manual color scale
  scale_color_manual(values = Species_colors, labels = Species_labels) + 
  scale_fill_manual(values = Species_colors, labels = Species_labels) +  
  # Labels
  labs(y = "Biomass (kg)", x = "Years", color = "Species", fill = "Species") +
  # Theme modifications
  theme_minimal() +
  theme(
    legend.position = "left",
    axis.title = element_text(size = 36, face = "bold"),
    axis.text = element_text(size = 24, face = "bold"),
    axis.ticks = element_line(size = 3)
  )




































#Mitra et al. 2020

#PIPO B1 1.89 B2  0.61
#PISF B1 1.89 B2 0.61
#PSME B1 1.57  B2 1.81


#ln(As) = B1*ln(DBH)+ln(B2)
library(dplyr)
library(matrixStats)
library(tidyr)

# Load your DBH datasets
MB_all_PIPO <- read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PIPO_growth_100323_narm.csv")
MB_all_PISF <- read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PISF_growth_100323_narm.csv")
MB_all_PSME <- read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PSME_growth_100323_narm.csv")

# Sapwood area calculation function
calc_sapwood <- function(DBH, B1, B2){
  exp(B1 * log(as.numeric(DBH)) + log(B2))
}

# Apply for PIPO
MB_all_PIPO_sapwood <- MB_all_PIPO %>%
  mutate(across(3:48, ~ calc_sapwood(.x, 1.89, 0.61))) %>%
  mutate(PIPO_sapwood_age = rowMeans(select(., 3:48), na.rm = TRUE),
         PIPO_sapwood_sdev = rowSds(as.matrix(select(., 3:48)), na.rm = TRUE)) %>%
  mutate(across(3:48, ~ . - lag(.))) %>%
  mutate(PIPO_sapwood_increment = rowMeans(select(., 3:48), na.rm = TRUE),
         PIPO_sapwood_increment_sdev = rowSds(as.matrix(select(., 3:48)), na.rm = TRUE))

# Apply for PISF
MB_all_PISF_sapwood <- MB_all_PISF %>%
  mutate(across(3:43, ~ calc_sapwood(.x, 1.89, 0.61))) %>%
  mutate(PISF_sapwood_age = rowMeans(select(., 3:43), na.rm = TRUE),
         PISF_sapwood_sdev = rowSds(as.matrix(select(., 3:43)), na.rm = TRUE)) %>%
  mutate(across(3:43, ~ . - lag(.))) %>%
  mutate(PISF_sapwood_increment = rowMeans(select(., 3:43), na.rm = TRUE),
         PISF_sapwood_increment_sdev = rowSds(as.matrix(select(., 3:43)), na.rm = TRUE))

# Apply for PSME
MB_all_PSME_sapwood <- MB_all_PSME %>%
  mutate(across(3:18, ~ calc_sapwood(.x, 1.57, 1.81))) %>%
  mutate(PSME_sapwood_age = rowMeans(select(., 3:18), na.rm = TRUE),
         PSME_sapwood_sdev = rowSds(as.matrix(select(., 3:18)), na.rm = TRUE)) %>%
  mutate(across(3:18, ~ . - lag(.))) %>%
  mutate(PSME_sapwood_increment = rowMeans(select(., 3:18), na.rm = TRUE),
         PSME_sapwood_increment_sdev = rowSds(as.matrix(select(., 3:18)), na.rm = TRUE))



# Combine all species
MB_all_sapwood_age <- MB_all_PIPO_sapwood %>%
  select(PIPO=PIPO_sapwood_age, PIPO_sapwood_sdev) %>%
  mutate(PISF= MB_all_PISF_sapwood$PISF_sapwood_age,
         PISF_sapwood_sdev = MB_all_PISF_sapwood$PISF_sapwood_sdev,
         PSME= MB_all_PSME_sapwood$PSME_sapwood_age,
         PSME_sapwood_sdev = MB_all_PSME_sapwood$PSME_sapwood_sdev) %>%
  rownames_to_column() %>%
  rename(age = rowname)%>%
  filter(as.numeric(age) <= 75)


write.csv(MB_all_PIPO_sapwood,'//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/MB_all_PIPO_sapwood.csv')
write.csv(MB_all_PISF_sapwood,'//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/MB_all_PISF_sapwood.csv')
write.csv(MB_all_PSME_sapwood,'//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/MB_all_PSME_sapwood.csv')







library(ggplot2)
library(dplyr)
library(tidyr)

# Prepare loess-smoothed min/max for SD ribbons
MB_all_sapwood_loess <- MB_all_sapwood_age %>%
  mutate(
    ymin_PIPO = predict(loess((PIPO - PIPO_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymax_PIPO = predict(loess((PIPO + PIPO_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymin_PISF = predict(loess((PISF - PISF_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymax_PISF = predict(loess((PISF + PISF_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymin_PSME = predict(loess((PSME - PSME_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymax_PSME = predict(loess((PSME + PSME_sapwood_sdev) ~ row_number(), span = 0.2))
  )

# Pivot to long format for plotting
sapwood_long_biomass <- MB_all_sapwood_loess %>%
  pivot_longer(cols = c(PIPO, PISF, PSME),
               names_to = "Species", values_to = "sapwood_area") 

sapwood_long_ymax <- MB_all_sapwood_loess %>%
  pivot_longer(cols = c(ymax_PIPO, ymax_PISF, ymax_PSME),
               names_to = "Species_ymax", values_to = "ymax") 

sapwood_long_ymin <- MB_all_sapwood_loess %>%
  pivot_longer(cols = c(ymin_PIPO, ymin_PISF, ymin_PSME),
               names_to = "Species_ymin", values_to = "ymin") 

sapwood_long <- sapwood_long_biomass %>%
  cbind(sapwood_long_ymax) %>%
  cbind(sapwood_long_ymin) %>%
  select(1,Species, sapwood_area, ymax, ymin)

# Define colors
Species_colors <- c("PIPO" = 'red', "PISF" = 'blue', "PSME" = 'green')
Species_labels <- c("PIPO" = "PIPO", "PISF" = "PISF", "PSME" = "PSME")

# Plot
windows()
ggplot(sapwood_long, aes(x = as.numeric(age), y = sapwood_area, color = Species)) +
  geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = Species), alpha = 0.2, color = NA) +
  geom_smooth(method = "loess", se = FALSE, linetype = "solid") +
  scale_color_manual(values = Species_colors, labels = Species_labels) +
  scale_fill_manual(values = Species_colors, labels = Species_labels) +
  labs(y = "Sapwood Area (cm²)", x = "Years", color = "Species", fill = "Species") +
  theme_minimal() +
  theme(
    legend.position = "left",
    legend.text = element_text(size = 15, face = "bold"),   # legend labels bigger
    legend.title = element_text(size = 15, face = "bold"),  # legend title bigger
    legend.key.size = unit(1, "cm"),   
    axis.title = element_text(size = 36, face = "bold"),
    axis.text = element_text(size = 24, face = "bold"),
    axis.ticks = element_line(size = 3),
    panel.background = element_rect(fill = "white", color = NA),  # white background
    plot.background  = element_rect(fill = "white", color = NA),  # white outer area
    panel.grid.major = element_line(color = "grey80", size = 0.8), # major grid lines
    panel.grid.minor = element_line(color = "grey90", size = 0.5))+
  scale_color_manual(values = c("ponderosa" = "red", "menziesii" = "green", "strobiformis"="blue")) +
  scale_fill_manual(values = c("ponderosa" = "red", "menziesii" = "green", "strobiformis"="blue"))














#ln(As) = B1*ln(DBH)+ln(B2)
library(dplyr)
library(matrixStats)
library(tidyr)

# Load your DBH datasets
MB_all_PIPO <- read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PIPO_growth_100323_narm.csv")
MB_all_PISF <- read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PISF_growth_100323_narm.csv")
MB_all_PSME <- read.csv("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/MB_all_PSME_growth_100323_narm.csv")

# Sapwood area calculation function
calc_sapwood <- function(DBH, B1, B2){
  exp(B1 * log(as.numeric(DBH)) + log(B2))
}

# Apply for PIPO
MB_all_PIPO_sapwood <- MB_all_PIPO %>%
  mutate(across(3:48, ~ calc_sapwood(.x, 1.93, 0.458))) %>%
  mutate(PIPO_sapwood_age = rowMeans(select(., 3:48), na.rm = TRUE),
         PIPO_sapwood_sdev = rowSds(as.matrix(select(., 3:48)), na.rm = TRUE)) %>%
  mutate(across(3:48, ~ . - lag(.))) 
  mutate(PIPO_sapwood_increment = rowMeans(select(., 3:48), na.rm = TRUE),
         PIPO_sapwood_increment_sdev = rowSds(as.matrix(select(., 3:48)), na.rm = TRUE))

# Apply for PISF
MB_all_PISF_sapwood <- MB_all_PISF %>%
  mutate(across(3:43, ~ calc_sapwood(.x, 1.69, 0.759))) %>%
  mutate(PISF_sapwood_age = rowMeans(select(., 3:43), na.rm = TRUE),
         PISF_sapwood_sdev = rowSds(as.matrix(select(., 3:43)), na.rm = TRUE)) %>%
  mutate(across(3:43, ~ . - lag(.))) %>%
  mutate(PISF_sapwood_increment = rowMeans(select(., 3:43), na.rm = TRUE),
         PISF_sapwood_increment_sdev = rowSds(as.matrix(select(., 3:43)), na.rm = TRUE))

# Apply for PSME
MB_all_PSME_sapwood <- MB_all_PSME %>%
  mutate(across(3:18, ~ calc_sapwood(.x, 1.57, 1.36))) %>%
  mutate(PSME_sapwood_age = rowMeans(select(., 3:18), na.rm = TRUE),
         PSME_sapwood_sdev = rowSds(as.matrix(select(., 3:18)), na.rm = TRUE)) %>%
  mutate(across(3:18, ~ . - lag(.))) %>%
  mutate(PSME_sapwood_increment = rowMeans(select(., 3:18), na.rm = TRUE),
         PSME_sapwood_increment_sdev = rowSds(as.matrix(select(., 3:18)), na.rm = TRUE))

# Combine all species
MB_all_sapwood_age <- MB_all_PIPO_sapwood %>%
  select(PIPO = PIPO_sapwood_age, PIPO_sapwood_sdev) %>%
  mutate(PISF = MB_all_PISF_sapwood$PISF_sapwood_age,
         PISF_sapwood_sdev = MB_all_PISF_sapwood$PISF_sapwood_sdev,
         PSME = MB_all_PSME_sapwood$PSME_sapwood_age,
         PSME_sapwood_sdev = MB_all_PSME_sapwood$PSME_sapwood_sdev) %>%
  rownames_to_column() %>%
  rename(age = rowname)%>%
  filter(as.numeric(age) <= 75)








library(ggplot2)
library(dplyr)
library(tidyr)

# Prepare loess-smoothed min/max for SD ribbons
MB_all_sapwood_loess <- MB_all_sapwood_age %>%
  mutate(
    ymin_PIPO = predict(loess((PIPO - PIPO_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymax_PIPO = predict(loess((PIPO + PIPO_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymin_PISF = predict(loess((PISF - PISF_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymax_PISF = predict(loess((PISF + PISF_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymin_PSME = predict(loess((PSME - PSME_sapwood_sdev) ~ row_number(), span = 0.2)),
    ymax_PSME = predict(loess((PSME + PSME_sapwood_sdev) ~ row_number(), span = 0.2))
  )

# Pivot to long format for plotting
sapwood_long_biomass <- MB_all_sapwood_loess %>%
  pivot_longer(cols = c(PIPO, PISF, PSME),
               names_to = "Species", values_to = "sapwood_area") 

sapwood_long_ymax <- MB_all_sapwood_loess %>%
  pivot_longer(cols = c(ymax_PIPO, ymax_PISF, ymax_PSME),
               names_to = "Species_ymax", values_to = "ymax") 

sapwood_long_ymin <- MB_all_sapwood_loess %>%
  pivot_longer(cols = c(ymin_PIPO, ymin_PISF, ymin_PSME),
               names_to = "Species_ymin", values_to = "ymin") 

sapwood_long <- sapwood_long_biomass %>%
  cbind(sapwood_long_ymax) %>%
  cbind(sapwood_long_ymin) %>%
  select(1,Species, sapwood_area, ymax, ymin)

# Define colors
Species_colors <- c("PIPO" = 'red', "PISF" = 'blue', "PSME" = 'green')
Species_labels <- c("PIPO" = "PIPO", "PISF" = "PISF", "PSME" = "PSME")

# Plot
windows()
ggplot(sapwood_long, aes(x = as.numeric(age), y = sapwood_area, color = Species)) +
  geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = Species), alpha = 0.2, color = NA) +
  geom_smooth(method = "loess", se = FALSE, linetype = "solid") +
  scale_color_manual(values = Species_colors, labels = Species_labels) +
  scale_fill_manual(values = Species_colors, labels = Species_labels) +
  labs(y = "Sapwood Area (cm²)", x = "Years", color = "Species", fill = "Species") +
  theme_minimal() +
  theme(
    legend.position = "left",
    axis.title = element_text(size = 36, face = "bold"),
    axis.text = element_text(size = 24, face = "bold"),
    axis.ticks = element_line(size = 3)
  )#+  coord_cartesian( ylim = c(0, 300))   # <-- set both axes



































library(dplyr)
library(ggplot2)

# Merge datasets and rename ymin/ymax from biomass
biomass_sapwood <- sapwood_long %>%
  select(Species, age, sapwood_area) %>%           # keep sapwood info
  left_join(
    MB_all_biomass_age_long %>%
      select(Species, age, biomass, ymin, ymax) %>%
      rename(ymin_biomass = ymin, ymax_biomass = ymax),
    by = c("Species", "age")
  )

# Plot biomass vs sapwood area
windows()

ggplot(biomass_sapwood, aes(x = sapwood_area, y = biomass, color = Species)) +
  geom_ribbon(aes(ymin = ymin_biomass, ymax = ymax_biomass, fill = Species),
              alpha = 0.2, color = NA) +
  geom_smooth(method = "loess", se = FALSE, linetype = "solid") +
  scale_color_manual(values = Species_colors, labels = Species_labels) +
  scale_fill_manual(values = Species_colors, labels = Species_labels) +
  labs(y = "Biomass (kg)",
       x = "Sapwood Area (cm²)",
       color = "Species", fill = "Species") +
  coord_cartesian(xlim = c(0, 280), ylim = c(0, 900)) +  # <-- set both axes
  theme_minimal() +
  theme(
    legend.position = "left",
    legend.text = element_text(size = 15, face = "bold"),   # legend labels bigger
    legend.title = element_text(size = 15, face = "bold"),  # legend title bigger
    legend.key.size = unit(1, "cm"),  
    axis.title = element_text(size = 36, face = "bold"),
    axis.text = element_text(size = 24, face = "bold"),
    axis.ticks = element_line(size = 3)
  )
























##merged data
###sapwood area thermal with ground data
MBA_ground_thermal <- thermal_data_dry %>%
  mutate(DBH = as.numeric(DBH)) %>%
  inner_join(MBA_ground %>% mutate(DBH = as.numeric(DBH)),
             by = "Species") %>%
  filter(abs(DBH.x - DBH.y) <= 1) %>%
  group_by(Species, DBH.x) %>%
  slice_min(abs(DBH.x - DBH.y), n = 1, with_ties = FALSE) %>%
  rename(DBH.thermal = DBH.x, DBH.ground = DBH.y)%>%
  ungroup()


MBB_ground_thermal <- thermal_data_dry %>%
  mutate(DBH = as.numeric(DBH)) %>%
  inner_join(MBB_ground %>% mutate(DBH = as.numeric(DBH)),
             by = "Species") %>%
  filter(abs(DBH.x - DBH.y) <= 1) %>%
  group_by(Species, DBH.x) %>%
  slice_min(abs(DBH.x - DBH.y), n = 1, with_ties = FALSE) %>%
  rename(DBH.thermal = DBH.x, DBH.ground = DBH.y)%>%
  ungroup()



MBC_ground_thermal <- thermal_data_dry %>%
  mutate(DBH = as.numeric(DBH)) %>%
  inner_join(MBC_ground %>% mutate(DBH = as.numeric(DBH)),
             by = "Species") %>%
  filter(abs(DBH.x - DBH.y) <= 1) %>%
  group_by(Species, DBH.x) %>%
  slice_min(abs(DBH.x - DBH.y), n = 1, with_ties = FALSE) %>%
  rename(DBH.thermal = DBH.x, DBH.ground = DBH.y)%>%
  ungroup()










# Apply to each site
MBA_ground_thermal_treering <- MBA_ground_thermal%>% inner_join(MBA_DBH_recon_results %>% mutate(DBH = as.numeric(DBH)),
                                                                by = c("Species", "treeID"))
MBB_ground_thermal_treering <- MBB_ground_thermal%>% inner_join(MBB_DBH_recon_results %>% mutate(DBH = as.numeric(DBH)),
                                                                 by = c("Species", "treeID"))
MBC_ground_thermal_treering <- MBC_ground_thermal%>% inner_join(MBC_DBH_recon_results %>% mutate(DBH = as.numeric(DBH)),
                                                                 by = c("Species", "treeID"))

all_ground_thermal_treering<-MBA_ground_thermal_treering %>% 
  dplyr::bind_rows(MBB_ground_thermal_treering)%>%
  dplyr::bind_rows(MBC_ground_thermal_treering)







































































































































#Written by Cindy Norton 2022
#Script segments a point cloud into clusters using watershed segmentation on rasterized point cloud
#install.packages('VoxR')
#remotes::install_github('bi0m3trics/spanner')
#install.packages("remotes")
#install.packages(c('spanner','readxl',"dplR","dplyr","tidyr", "geosphere", "lidR", "raster", "TreeLS", "rgdal", "rgeos", "sp","sf","tibble","ggplot2","tidyverse"),dependencies=TRUE)
#remotes::install_github("Jean-Romain/lidR", dependencies=TRUE)
#remotes::install_github('tiagodc/TreeLS',dependencies=TRUE)
#remotes::install_github('cszang/treeclim',dependencies=TRUE)
#install.packages("janitor")
gc()
#Packages <- c("dplyr", "ggplot2",  "httr", "rjson", "splitstackshape", "jsonlite", "curl","purrr","reshape2","tidyr","stringr","broom","modelr","lubridate")
#lapply(Packages, library, character.only = TRUE)
#library("pracma")
Packages <- c('cowplot','matrixStats','patchwork','treeclim','remotes','readxl',"dplR","dplyr","tidyr", "geosphere", "lidR", 'terra',"sf","tibble","ggplot2","tidyverse","lubridate","janitor")
lapply(Packages, library, character.only = TRUE)


setwd("//snow/projects/Babst_Lidar_treering_CLN/CLNorton/Thermal/Results/")

options(scipen=999)

############################################ Tree Ring and Ground Fusion ####################################################
#SET the path for folder where you have the file stoblue, each function will load the data format
groundA =   readxl::read_excel('//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Metadata/MtBigelow_Metadata/metadata_MtBigelow_Spring_2022.xlsx', sheet=1)
groundC =   readxl::read_excel('//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Metadata/MtBigelow_Metadata/metadata_MtBigelow_Spring_2022.xlsx', sheet=2)
groundB =   readxl::read_excel('//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Metadata/MtBigelow_Metadata/metadata_MtBigelow_Spring_2022.xlsx', sheet=3)
MBA<- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Treerings/MtBigelow_Treerings/MBA_revised.rwl"
MBB<- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Treerings/MtBigelow_Treerings/MBB.rwl"
MBC<- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/data/NorthAmerica Data/MtBigelow_Treerings/MtBigelow_Treerings/MBC.rwl"

mtB_A_xyz <- "//snow/projects/Babst_Lidar_treering_CLNF/CLNorton/outputs/TLS_Bigelow_A_PCGR.xyz"
mtB_C_xyz <- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/outputs/TLS_Bigelow_C_GRPC.xyz"

drone <-  "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/outputs/Mt.Bigelow_lidarFlight/Mt_Bigelow_2022_Final.las"
climate <- "//snow/projects/Babst_Lidar_treering_CLN/CLNorton/TLiDAR/outputs/Mt.bigelow_prism_metereological.xlsx"
#noaa_climate_csv <- read.csv("https://www.ncei.noaa.gov/access/services/data/v1?dataset=daily-summaries&dataTypes=PRCP,TMAX,TMIN&stations=USC00025737,USC00025734,USC00025735,USC00025733,USC00025732,USC00026202&startDate=1950-01-01&endDate=2022-12-19&format=csv&options=includeStationName:1&includeStationName=true&units=metric")
#rwl<-dplR::read.rwl(tree) #read file path of rwl


###FUNCTION 1 - tree ring data parse and formatting###
#raw tree ring data parsing and mean tree cores
treering_parse <- function(tree) {
  rwl<-dplR::read.rwl(tree) #read file path of rwl
  detrend.rwi <- dplR::detrend(rwl = rwl, method = "Spline") %>% #detrend rwl
    t() %>% #transpose years as columns and row as each core sample 
    as.data.frame() %>% #as data frame
    dplyr::rename_with( ~ paste0(.x)) %>% #adding "year_" to each year column name for unique identifiers
    tibble::rownames_to_column()%>% #converts sample row name into a column to be parsed
    tidyr::separate(rowname,
                    into = c("site", "coreID"),
                    sep = "(?<=[A-ZA-Z])(?=[0-9])") %>% ## separates column of site and treeID
    tidyr::separate(coreID,
                    into = c("treeID", "core"),
                    sep = "(?<=[0-9])(?=[A-ZA-Za-z])")
  return(detrend.rwi)}
MBA_parse <- treering_parse(MBA)
MBB_parse <- treering_parse(MBB)
MBC_parse <- treering_parse(MBC)

#write.csv(data.transpose, file = "datatranspose.csv")
















##RAW GROUND DATA
MBA_coor <-c(-110.72624,32.41585) 	
MBB_coor <-c(-110.72578,32.41596) 	
MBC_coor <-c(-110.72517,32.41548) 	


###FUNCTION 2 - ground data azimuth and distance to coordinates###
ground_parse <- function(coor, ground) { #read xlsx ground metadata file
  dist_azim <- ground
  coor_list <- list() #creates empty list for new coordinates
  
  for (i in 1:nrow(dist_azim)) { #for loop to create a lat long for each azimuth and distance from plot center lat and lon
    stemAzimuth <- dist_azim$Azimuth[i] #grab azimuth
    stemDistance <- dist_azim$Distance[i] #grab distance
    
    new_coordinates <- geosphere::destPoint(coor, stemAzimuth,  stemDistance) %>% #estimates new lat lon coordinate
      as.data.frame() %>% #make as data frame
      add_column(treeID = dist_azim$treeID[i]) %>% #add treeID column of that tree
      add_column(stemAzimuth = stemAzimuth) %>% #add Azimuth column of that tree
      add_column(stemDistance = stemDistance) %>% #add Distance column of that tree
      add_column(species = dist_azim$Species[i]) %>% #add Species column of that tree
      add_column(Height = dist_azim$Height[i])%>% #add Height column of that tree
      add_column(DBH = dist_azim$DBH[i]) #add DBH column of that tree
    
    
    coor_list[[i]] <- new_coordinates #put result of loop in list
    
  }
  
  coor_df<- coor_list %>% bind_rows() %>% na.omit() #remove NA rows
  
  
  return(coor_df)
}

MBA_ground <- ground_parse(MBA_coor, groundA) 
MBB_ground <- ground_parse(MBB_coor, groundB) 
MBC_ground <- ground_parse(MBC_coor, groundC)  











###FUNCTION 3 -  tree ring and ground data merge###
###TREE rings and ground merge#####
treering_ground <- function (treering_parse, ground_parse, plot) {
  
  treering_ground_join <- treering_parse %>% 
    subset(site == plot) %>% #subsets to input plot
    lapply(as.numeric)%>% #makes numeric
    as.data.frame() %>% #makes into df
    group_by(treeID) %>% #groups data by the treeID
    summarise(across(-c(site, core), mean, na.rm = TRUE))%>% #a mean summary of multiple cores per tree
    left_join(ground_parse, by = "treeID") 
  #joins tree ring data with ground metadat using treeID
  colnames(treering_ground_join)<-gsub("X","",colnames(treering_ground_join))
  
  return(treering_ground_join)
}

MBA_treering_ground <- treering_ground(MBA_parse, MBA_ground, "MBA")
MBB_treering_ground <- treering_ground(MBB_parse, MBB_ground, "MBB")
MBC_treering_ground <- treering_ground(MBC_parse, MBC_ground, "MBC")


























###FUNCTION 4 - DBH and Percentage reconstruction###
###DBH RECONSTRUCTIONS
DBH_recon <- function(tree,ground_parse){
  
  rwl<-dplR::read.rwl(tree)%>%#read file path of rwl
    t() %>% #transpose years as columns and row as each core sample 
    as.data.frame() %>% #as data frame
    dplyr::rename_with( ~ paste0("year_",.x)) %>% #adding "year_" to each year column name for unique identifiers
    tibble::rownames_to_column()%>% #converts sample row name into a column to be parsed
    tidyr::separate(rowname,
                    into = c("site", "coreID"),
                    sep = "(?<=[A-ZA-Z])(?=[0-9])") %>% ## separates column of site and treeID
    tidyr::separate(coreID,
                    into = c("treeID", "core"),
                    sep = "(?<=[0-9])(?=[A-ZA-Za-z])")%>%
    rev()
  
  treering_tree <- rwl %>% 
    lapply(as.numeric)%>% #makes numeric
    as.data.frame() %>% #makes into df
    group_by(treeID) %>% #groups data by the treeID
    summarise(across(-c(site, core), mean, na.rm = TRUE))%>%
    left_join(ground_parse, by = "treeID") %>%
    as.data.frame()
  
  treering_tree[is.na(treering_tree)] <- 0  #zero all NA
  year_cols <- which(substr(x = colnames(treering_tree), start = 1, stop = 4) == "year")  # Identify the columns that have data of interest which are year columns
  treering_tree$sum <- rowSums(x = treering_tree[, year_cols], na.rm = TRUE)  #row sums all the years into column, removing NA 
  csum <- treering_tree  # Make a copy of that data frame that we will use for difference
  csum[, year_cols] <- sapply(1:ncol(csum[, year_cols]), function(col){rowSums(csum[, year_cols][1:col], na.rm = TRUE)}) #convert years to cumulative sum of year columns
  dif <- csum # Make a copy of that data frame that we will use for difference
  dif[, year_cols] <- (dif$sum) - (dif[, year_cols]) #calculate difference
  frac <- csum # Make a copy of that data frame that we will use for difference
  frac[, year_cols] <- dif[, year_cols]/dif$sum #calculate difference
  dbh <- csum # Make a copy of that data frame that we will use for difference
  dbh[, year_cols] <- as.numeric(frac$DBH)*frac[, year_cols] #calculate difference
  
  # Reality check to see that percentages add up to 100
  
  return(dbh)
}



MBA_DBH_recon_results <- DBH_recon(MBA, MBA_ground)
MBB_DBH_recon_results <- DBH_recon(MBB, MBB_ground)
MBC_DBH_recon_results <- DBH_recon(MBC, MBC_ground)


###DBH RECONSTRUCITONS















####MERGE PLOTS AND SUBSET BY SPECIES### format for treeclim ###
MBA_ponderosa = MBA_treering_ground %>% filter(species == "ponderosa") %>% t() %>% as.data.frame() %>% rownames_to_column() 
MBB_ponderosa = MBB_treering_ground %>% filter(species == "ponderosa") %>% t() %>% as.data.frame() %>% rownames_to_column() 
MBC_ponderosa = MBC_treering_ground %>% filter(species == "ponderosa") %>% t() %>% as.data.frame() %>% rownames_to_column() 
MB_all_ponderosa = MBA_ponderosa %>% left_join(MBB_ponderosa, by = "rowname") %>% 
  left_join(MBC_ponderosa, by = "rowname") %>%
  slice(-c(1,156:162)) %>% 
  `rownames<-`(.[,1]) %>% 
  subset(rowname >= 1930 & rowname < 2021)%>%
  dplyr::select(-rowname) %>%
  mutate_all(function(x) as.numeric(as.character(x))) 


MB_all_ponderosa_detrend.rwi.crn <- chron(MB_all_ponderosa)
#plot(MB_all_ponderosa_detrend.rwi.crn,xlab="Year",ylab="RWI")

MBA_menziesii = MBA_treering_ground %>% filter(species == "menziesii")%>% t() %>% as.data.frame() %>% rownames_to_column() 
MBB_menziesii = MBB_treering_ground %>% filter(species == "menziesii")%>% t() %>% as.data.frame() %>% rownames_to_column() 
MBC_menziesii = MBC_treering_ground %>% filter(species == "menziesii")%>% t() %>% as.data.frame() %>% rownames_to_column() 
MB_all_menziesii = MBA_menziesii %>% left_join(MBB_menziesii, by = "rowname") %>%
  left_join(MBC_menziesii, by = "rowname") %>% 
  slice(-c(1,156:162)) %>% 
  `rownames<-`(.[,1]) %>% 
  subset(rowname >= 1930 & rowname < 2021)%>%
  dplyr::select(-rowname)%>%
  mutate_all(function(x) as.numeric(as.character(x))) 


MB_all_menziesii_detrend.rwi.crn <- chron(MB_all_menziesii)
#plot(MB_all_menziesii_detrend.rwi.crn,xlab="Year",ylab="RWI")


MBA_strobiformis = MBA_treering_ground %>% filter(species == "strobiformis")%>% t() %>% as.data.frame() %>% rownames_to_column() 
MBB_strobiformis = MBB_treering_ground %>% filter(species == "strobiformis")%>% t() %>% as.data.frame() %>% rownames_to_column() 
MBC_strobiformis = MBC_treering_ground %>% filter(species == "strobiformis")%>% t() %>% as.data.frame() %>% rownames_to_column() 
MB_all_strobiformis = MBA_strobiformis %>% left_join(MBB_strobiformis, by = "rowname") %>% 
  left_join(MBC_strobiformis, by = "rowname") %>% 
  slice(-c(1,156:162)) %>% 
  `rownames<-`(.[,1])%>% 
  subset(rowname >= 1930 & rowname < 2021)%>%
  dplyr::select(-rowname)%>%
  mutate_all(function(x) as.numeric(as.character(x))) 

MB_all_strobiformis_detrend.rwi.crn <- chron(MB_all_strobiformis)
#plot(MB_all_strobiformis_detrend.rwi.crn,xlab="Year",ylab="RWI")
####MERGE PLOTS AND SUBSET BY SPECIES###



























#######MEAN BY species BY PLOT --- mean of mean species by plot######

MBA_mean_group <- MBA_treering_ground %>% as.data.frame() %>% dplyr::select(-c(treeID,lon,lat,stemAzimuth,stemDistance,DBH,Height)) %>% 
  group_by(species)  %>% summarise(across(everything(), list(mean), na.rm = TRUE))%>% filter(species == "menziesii" | species == "ponderosa" | species == "strobiformis")

MBA_mean_group_t <- t(MBA_mean_group) %>% as.data.frame() %>% rownames_to_column() 
names(MBA_mean_group_t) <- MBA_mean_group_t %>% slice(1) %>% unlist()
MBA_mean_group_t <- MBA_mean_group_t %>% slice(-1)
MBA_mean_group_t <- MBA_mean_group_t %>% rename(date = species)


MBB_mean_group <- MBB_treering_ground %>% as.data.frame() %>% dplyr::select(-c(treeID,lon,lat,stemAzimuth,stemDistance,DBH,Height)) %>% 
  group_by(species)  %>% summarise(across(everything(), list(mean), na.rm = TRUE))%>% filter(species == "menziesii" | species == "ponderosa" | species == "strobiformis")

MBB_mean_group_t <- t(MBB_mean_group) %>% as.data.frame() %>% rownames_to_column() 
names(MBB_mean_group_t) <- MBB_mean_group_t %>% slice(1) %>% unlist()
MBB_mean_group_t <- MBB_mean_group_t %>% slice(-1)
MBB_mean_group_t <- MBB_mean_group_t %>% rename(date = species)

MBC_mean_group <- MBC_treering_ground %>% as.data.frame() %>% dplyr::select(-c(treeID,lon,lat,stemAzimuth,stemDistance,DBH,Height)) %>%
  group_by(species) %>% summarise(across(everything(), list(mean), na.rm = TRUE)) %>% filter(species == "menziesii" | species == "ponderosa" | species == "strobiformis")

MBC_mean_group_t <- t(MBC_mean_group) %>% as.data.frame() %>% rownames_to_column() 
names(MBC_mean_group_t) <- MBC_mean_group_t %>% slice(1) %>% unlist()
MBC_mean_group_t <- MBC_mean_group_t %>% slice(-1)
MBC_mean_group_t <- MBC_mean_group_t %>% rename(date = species)


MB_all_rbind = rbind(MBA_mean_group_t,MBB_mean_group_t) %>% rbind(MBC_mean_group_t) %>%
  group_by(date)%>%
  mutate_at(c(2:4), as.numeric)%>%
  summarise_at(c("menziesii","ponderosa", "strobiformis"), mean, na.rm=TRUE)%>%
  rename("year" = "date" )%>%
  subset(year > 1930 & year < 2021)



MB_all_rbind$year<-gsub("_1","",as.character(MB_all_rbind$year))
MB_all_rbind$year<-gsub("X","",as.character(MB_all_rbind$year))



#######MEAN BY GROUP BY PLOT --- mean of mean group by plot######































#########CLIMATE##########
prism_met <- readxl::read_xlsx(climate)  %>% mutate(date = as.Date(date, format="%Y-%m-%d"))%>%
  mutate(month = month(date), year = year(date)) %>%
  relocate(year, .before = tmean) %>%
  relocate(month, .after = year) %>%
  subset(year >= 1930 & year < 2022) %>%
  rename(prec = ppt, temp = tmean) 


# converts to date format
prism_met$date <- date(prism_met$date)

# add in columns
# add in columns
prism_met <- mutate(prism_met,
                    season = case_when(
                      month(date) %in% c(7,8,9) ~ "prev_mons",
                      month(date) %in% c(10) ~ "prev_fall",
                      month(date) %in% c(11, 12,1, 2,3) ~ "winter",
                      month(date) %in% c(4,5,6) ~ "pre_mons",
                      T ~ NA_character_))
# add in columns
#WATERYEAR
wateryear_breaks <- seq(as.Date("1900-10-01"), length=122, by="year")  
years.wateryear.breaks = as.numeric(format(wateryear_breaks,"%Y"))
labels.wateryear = years.wateryear.breaks[2:length(wateryear_breaks)]  # Why are we leaving off the first year in the water years label?
prism_met$wateryear <- cut(prism_met$date, wateryear_breaks,labels=labels.wateryear)

wateryear <- prism_met %>% group_by(wateryear) %>% 
  summarise(wateryear_ppt=sum(prec), wateryear_tmean = mean(temp), wateryear_vpd = mean(vpdmax)) 


#seasons
#LAG weather
prev_mons <- prism_met %>% filter(season == 'prev_mons') %>% group_by(year) %>% 
  summarise(prev_mons_ppt=sum(prec), prev_mons_tmean = mean(temp), prev_mons_vpd = mean(vpdmax)) %>%
  mutate(prev_mons_ppt = lag(prev_mons_ppt, default = NA),
         prev_mons_tmean = lag(prev_mons_tmean, default = NA),
         prev_mons_vpd = lag(prev_mons_vpd, default = NA))%>%
  mutate(year = factor(year))
prev_fall <- prism_met %>% filter(season == 'prev_fall')  %>% group_by(year)%>% 
  summarise(prev_fall_ppt=sum(prec), prev_fall_tmean = mean(temp), prev_fall_vpd = mean(vpdmax)) %>%
  mutate(prev_fall_ppt = lag(prev_fall_ppt, default = NA),
         prev_fall_tmean = lag(prev_fall_tmean, default = NA),
         prev_fall_vpd = lag(prev_fall_vpd, default = NA))%>%
  mutate(year = factor(year))

#WINTER
winter <- prism_met %>% filter(season == 'winter')
winter_breaks <- seq(as.Date("1900-11-01"), length=122, by="year")  
years.winter.breaks = as.numeric(format(winter_breaks,"%Y"))
labels.winter = years.winter.breaks[2:length(winter_breaks)]  # Why are we leaving off the first year in the water years label?
winter$winter <- cut(winter$date, winter_breaks,labels=labels.winter)

winter <- winter %>% group_by(winter) %>% 
  summarise(winter_ppt=sum(prec), winter_tmean = mean(temp), winter_vpd = mean(vpdmax)) 


#CURRENT weather
pre_mons <- prism_met %>% filter(season == 'pre_mons') %>% group_by(year) %>% 
  summarise(pre_mons_ppt=sum(prec), pre_mons_tmean = mean(temp), pre_mons_vpd = mean(vpdmax)) %>%
  mutate(year = factor(year))

monsoon <- prism_met %>% filter(month >= 7 & month <= 9)  %>% group_by(year)%>% 
  summarise(monsoon_ppt=sum(prec), monsoon_tmean = mean(temp), monsoon_vpd = mean(vpdmax)) %>%
  mutate(year = factor(year))


#SUMMARISE PRISM
#coerce all as double
summarise_prism_met <- prev_mons %>%
  left_join(prev_fall)%>%
  left_join(winter,by = c("year" = "winter")) %>% 
  left_join(pre_mons) %>%
  left_join(monsoon) %>%
  left_join(prev_fall)%>%
  left_join(prev_mons)%>%
  left_join(wateryear,by = c("year" = "wateryear"))%>%
  left_join(MB_all_rbind)%>%
  mutate(year = as.numeric(year)) %>%  # Ensure the year column is numeric
  filter(year > 1930)




# 3. Check pivot_longer input
# 4. Try pivot_longer separately
MBA_treering_ground_long <- MBA_treering_ground %>% 
  select(-c(lat, lon, Height, DBH, stemAzimuth, stemDistance)) %>%
  pivot_longer(
    cols = -c(treeID, species),   # pivot all columns except treeID and species
    names_to = "year",
    values_to = "rw"
  ) %>%
  mutate(year = as.numeric(year)) %>%  # convert year to numeric
  filter(year >= 1931)                 # keep only years >= 1931


# 3. Check pivot_longer input
# 4. Try pivot_longer separately
MBB_treering_ground_long <- MBB_treering_ground %>%
  select(-c(lat, lon, Height, DBH, stemAzimuth, stemDistance)) %>%
  pivot_longer(
    cols = -c(treeID, species),   # pivot all columns except treeID and species
    names_to = "year",
    values_to = "rw"
  ) %>%
  mutate(year = as.numeric(year)) %>%  # convert year to numeric
  filter(year >= 1931)                 # keep only years >= 1931

# 3. Check pivot_longer input
# 4. Try pivot_longer separately
MBC_treering_ground_long <- MBC_treering_ground %>%
  select(-c(lat, lon, Height, DBH, stemAzimuth, stemDistance)) %>%
  pivot_longer(
    cols = -c(treeID, species),   # pivot all columns except treeID and species
    names_to = "year",
    values_to = "rw"
  ) %>%
  mutate(year = as.numeric(year)) %>%  # convert year to numeric
  filter(year >= 1931)                 # keep only years >= 1931

# Combine all three datasets
all_treering_long <- bind_rows(
  MBA_treering_ground_long %>% mutate(site = "MBA"),
  MBB_treering_ground_long %>% mutate(site = "MBB"),
  MBC_treering_ground_long %>% mutate(site = "MBC")
)

#ln(As) = B1*ln(DBH)+ln(B2)
library(dplyr)
library(matrixStats)
library(tidyr)

# Load your DBH datasets

# Sapwood area calculation function
calc_sapwood <- function(DBH, B1, B2){
  exp(B1 * log(as.numeric(DBH)) + log(B2))
}

# Apply for PIPO
MBA_sapwood_years <- MBA_DBH_recon_results %>%
  mutate(across(2:155, ~ calc_sapwood(.x, 1.93, 0.458)))

cols_to_pivot_MBA_sapwood <- setdiff(colnames(MBA_sapwood_years), c("treeID", "species"))
# 4. Try pivot_longer separately
MBA_sapwood_years_long <- MBA_sapwood_years %>% 
  pivot_longer(cols = cols_to_pivot_MBA_sapwood, names_to = "year", values_to = "sa")%>%   
  separate(year, into = c("prefix", "year_num"), sep = "_") %>%  # split at "_"
  mutate(year = as.numeric(year_num)) %>%                        # keep numeric part
  filter(year >= 1931) %>%                                       # filter years >= 1931
  select(-prefix, -year_num)    


# Apply for PISF
MBB_sapwood_years <- MBB_DBH_recon_results %>%
  mutate(across(3:217, ~ calc_sapwood(.x, 1.69, 0.759)))

cols_to_pivot_MBB_sapwood <- setdiff(colnames(MBB_sapwood_years), c("treeID", "species"))
# 4. Try pivot_longer separately
MBB_sapwood_years_long <- MBB_sapwood_years %>% 
  pivot_longer(cols = cols_to_pivot_MBB_sapwood, names_to = "year", values_to = "sa")%>%   
  separate(year, into = c("prefix", "year_num"), sep = "_") %>%  # split at "_"
  mutate(year = as.numeric(year_num)) %>%                        # keep numeric part
  filter(year >= 1931) %>%                                       # filter years >= 1931
  select(-prefix, -year_num)



# Apply for PSME
MBC_sapwood_years <- MBC_DBH_recon_results %>%
  mutate(across(3:160, ~ calc_sapwood(.x, 1.57, 1.36))) 

cols_to_pivot_MBC_sapwood <- setdiff(colnames(MBC_sapwood_years), c("treeID", "species"))
# 4. Try pivot_longer separately
MBC_sapwood_years_long <- MBC_sapwood_years %>% 
  pivot_longer(cols = cols_to_pivot_MBC_sapwood, names_to = "year", values_to = "sa")%>%   
  separate(year, into = c("prefix", "year_num"), sep = "_") %>%  # split at "_"
  mutate(year = as.numeric(year_num)) %>%                        # keep numeric part
  filter(year >= 1931) %>%                                       # filter years >= 1931
  select(-prefix, -year_num)


all_sapwood_long <- bind_rows(
  MBA_sapwood_years_long %>% mutate(site = "MBA"),
  MBB_sapwood_years_long %>% mutate(site = "MBB"),
  MBC_sapwood_years_long %>% mutate(site = "MBC")
)


















##linear mixd model

all_data_sapwood_growth <- all_sapwood_long %>% left_join(all_treering_long) %>%
left_join(summarise_prism_met, by ="year")%>%
  filter(!is.na(species), species != "0", species != "N/A", sa!="0")



library(ggplot2)
library(dplyr)
library(lme4)

# Sequence of sapwood values
sa_seq <- seq(min(all_data_sapwood_growth$sa, na.rm = TRUE),
              max(all_data_sapwood_growth$sa, na.rm = TRUE),
              length.out = 100)

# Compute marginal effects for both variables
effect_df <- do.call(rbind, lapply(unique(all_data_sapwood_growth$species), function(sp) {
  
  dat_sp <- all_data_sapwood_growth %>% filter(species == sp)
  
  mod_sp <- lmer(rw ~ winter_ppt + pre_mons_vpd + sa +
                   winter_ppt*sa + pre_mons_vpd*sa + (1 | treeID),
                 data = dat_sp)
  
  beta <- fixef(mod_sp)
  vcov_mat <- as.matrix(vcov(mod_sp))
  
  # Winter precipitation
  wppt_effect <- beta["winter_ppt"] + beta["winter_ppt:sa"] * sa_seq
  wppt_se <- sqrt(vcov_mat["winter_ppt","winter_ppt"] +
                    (sa_seq^2) * vcov_mat["winter_ppt:sa","winter_ppt:sa"] +
                    2 * sa_seq * vcov_mat["winter_ppt","winter_ppt:sa"])
  
  # Pre-monsoon VPD
  vpd_effect <- beta["pre_mons_vpd"] + beta["pre_mons_vpd:sa"] * sa_seq
  vpd_se <- sqrt(vcov_mat["pre_mons_vpd","pre_mons_vpd"] +
                   (sa_seq^2) * vcov_mat["pre_mons_vpd:sa","pre_mons_vpd:sa"] +
                   2 * sa_seq * vcov_mat["pre_mons_vpd","pre_mons_vpd:sa"])
  
  data.frame(
    sa = sa_seq,
    winter_ppt_effect = wppt_effect,
    winter_ppt_se = wppt_se,
    pre_mons_vpd_effect = vpd_effect,
    pre_mons_vpd_se = vpd_se,
    species = sp
  )
}))

# Scale VPD so effects are comparable
scale_factor <- max(abs(effect_df$winter_ppt_effect), na.rm = TRUE) /
  max(abs(effect_df$pre_mons_vpd_effect), na.rm = TRUE)

windows()
effect_df <- effect_df %>%
  mutate(
    pre_mons_vpd_scaled = pre_mons_vpd_effect * scale_factor,
    pre_mons_vpd_se_scaled = pre_mons_vpd_se * scale_factor
  )

# Plot combined effects
ggplot(effect_df, aes(x = sa, color = species, fill = species)) +
  # Winter PPT ribbon
  geom_ribbon(aes(ymin = winter_ppt_effect - winter_ppt_se,
                  ymax = winter_ppt_effect + winter_ppt_se),
              alpha = 0.2, color = NA) +
  # Pre-monsoon VPD ribbon (scaled)
  geom_ribbon(aes(ymin = pre_mons_vpd_scaled - pre_mons_vpd_se_scaled,
                  ymax = pre_mons_vpd_scaled + pre_mons_vpd_se_scaled),
              alpha = 0.2, color = NA, linetype = "dashed") +
  # Lines
  geom_line(aes(y = winter_ppt_effect), size = 1.2) +
  geom_line(aes(y = pre_mons_vpd_scaled), size = 1.2, linetype = "dashed") +
  labs(
    x = "Sapwood Area",
    y = "Effect on RWI (scaled units)",
    title = "Marginal Effects of Winter PPT (solid) and Pre-monsoon VPD (dashed)"
  ) +
  theme_minimal(base_size = 15) +
  scale_color_manual(values = c("ponderosa" = "red", "menziesii" = "green", "strobiformis"="blue")) +
  scale_fill_manual(values = c("ponderosa" = "red", "menziesii" = "green", "strobiformis"="blue")) +
  theme(
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14),
    panel.grid.major = element_line(color = "grey80"),
    panel.grid.minor = element_line(color = "grey90")
  )










library(lmerTest)  # extends lme4 with p-values
library(dplyr)

# Initialize an empty data frame to store slopes and p-values
slope_table <- data.frame()

for (sp in unique(all_data_sapwood_growth$species)) {
  
  dat_sp <- all_data_sapwood_growth %>% filter(species == sp)
  
  # Fit LME model with lmerTest to get p-values
  mod_sp <- lmer(rw ~ winter_ppt + pre_mons_vpd + sa +
                   winter_ppt:sa + pre_mons_vpd:sa + (1 | treeID),
                 data = dat_sp)
  
  # Extract fixed effect estimates and p-values
  mod_summary <- summary(mod_sp)$coefficients
  # mod_summary columns: Estimate, Std. Error, df, t value, Pr(>|t|)
  
  sp_table <- data.frame(
    species = sp,
    term = rownames(mod_summary),
    slope = mod_summary[, "Estimate"],
    p_value = mod_summary[, "Pr(>|t|)"]
  )
  
  slope_table <- rbind(slope_table, sp_table)
}

# Round for readability
slope_table <- slope_table %>%
  mutate(
    slope = round(slope, 3),
    p_value = signif(p_value, 3)
  )

# Save to CSV
write.csv(slope_table, "species_slopes_pvalues.csv", row.names = FALSE)

# View table
slope_table






