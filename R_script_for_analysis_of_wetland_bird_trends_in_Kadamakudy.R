#1. Getting started####

#> Set working directory. This is important for selecting input files and saving
#> outputs.In RStudio, you can simply click on the tab 'Session' on top and select 
#> 'Set Working Directory' and then 'Choose Directory' OR simply press Ctrl+Shift+H
#> Code for the doing the same:
#> setwd(filepath)
#> Filepath will look something like: "/home/paul/project/cnhs" in Linux or
#> "D:\\paul\\projects\\cnhs" in Windows.

setwd("/home/projects/cnhs")

#check if the intended directory/folder is correct:
getwd()

#> This coding project will makee use the documentation provided by Strimas-Mackey 
#> et al (2023) as a rough guide for some of the steps. 
#> https://ebird.github.io/ebird-best-practices/intro.html. 
#> So, download the bundled packages contained within ebird-best-practices in GitHub. 

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("ebird/ebird-best-practices")

#> The above code asks to avoid installing the "remotes" package (used for installing
#> packages from remote repositories including GitHub) and only installing if not
#> present in the R packages directory (different from the working directory in our
#> case).Use ?remotes or ? followed by a package name to learn about the package in
#> the help pane of R Studio. The installation of all the packages may time some time.
#> The ebirdbestpractices package will install the following (see details here:
#> https://github.com/ebird/ebird-best-practices/blob/main/DESCRIPTION):

# arrow,
# auk (>= 0.6.0),
# dplyr (>= 1.0.0),
# ebirdst (>= 3.2022.2),
# exactextractr,
# fields,
# ggplot2 (>= 3.4.0),
# gridExtra,
# knitr,
# landscapemetrics,
# lubridate,
# mccf1,
# precrec,
# PresenceAbsence,
# purrr,
# ranger (>= 0.11.2),
# readr,
# rlang (>= 0.4.1),
# rnaturalearth,
# scales,
# scam,
# sf (>= 1.0-0),
# smoothr,
# stringr,
# terra (>= 1.6-3),
# tibble,
# tidyr (>= 1.2.1),
# units,
# viridis

#> You won't need all of them. So, you can install only those that you require for
#> this excercise indvidually too if you want to save some space.
#> It is likely that a number of times, the installation of several packages will fail.
#> So, follow the instructions given. For example, if a certain dependenncy is not
#> available for a required package, it will probably be have to be downloaded using
#> the GitHub repository. Use the following command in that case:

install.packages(ebirdst)

#and if that doesn't work:

remotes:install_github("CornellLabofOrnithology/ebirdst")

#> This comes from the url https://github.com/CornellLabofOrnithology/ebirdst
#> Note that you most likely won't have any problem installing the "ebirdst" package
#> using install.packages(). It is just as an example.

#> Other issues can only be solved by installing packages like libudunits2-dev and
#> libgdal-dev as a root user. If you are using Linux (which you ideally should be),
#> open the terminal (ctrl+alt+t) and type the following and press enter (without
#> the hashes/#):

#>sudo apt-get install libudunits2-dev
#>sudo apt install libgdal-dev

#> To install only those packages used so far (use install.packages("packagename",
#>  dependencies = TRUE) to avoid issues regarding dependencies.
#> 
#> install.packages("auk")
#> install.packages("dplyr")
#> install.packages("osmdata")
#> install.packages("ggplot2")
#> install.packages("ggspatial")
#> install.packages("tibble")
#> install.packages("lubridate")
#> install.packages("flextable")


#2. Data preparation####

##i) Clipping EBD and SED to Polygon####

#Read the kml file for the study areas:
kk = st_read(dsn = "Kadamakudy Grama Panchayat - Boundaries.kml")
vp = st_read(dsn = "Varapuzha Grama Panchayat - Boundaries.kml")

#plot the pachayats/muncipalities (the study areas):
plot(vp)
plot(kk)

#convert to simple features in R (not to be confused with ESRI shapefiles):
kk <- st_as_sf(kk)
vp <- st_as_sf(vp)

#merge the two kmls while removing the overlapping portion:
merged <- st_union(kk, vp)
#See the structure of the file:
str(merged)
#Plot the merged file:
plot(merged)

#Save this merged vectors to the folder as a geojson. 
st_write(merged %>% st_geometry(), "merged.geojson")

#remove unwanted files from the Global Environment to save space in RAM:
remove(kk,vp)

#For clipping the EBD dataset to a bounding box ('library' loads the required package):
library(auk)
library(dplyr)

# Save the data falling within the bounding box:
f_out <- "ebd_kadamakduy_merged.txt"
auk_ebd("ebd_IN-KL-ER_smp_relSep-2024.txt") %>%
  # define filters
  auk_bbox(merged)%>%
  # compile and run filters
  auk_filter(f_out)

#> bbox is a rectangular bounding bxox which is necessary if the data is largely 
#> before the exact data is extracted using the "merged" polygon of the study area.

#> Here the ebd_IN-KL-ER_smp_relSep-2024.txt is the eBird Basic Dataset for the 
#> district Ernakulam in which Kadamakudy wetland is located. 
#> Download the EBD after making a request here:
#> https://science.ebird.org/en/use-ebird-data/download-ebird-data-products
#> The EBD used for this project contained data from January 1 to September 2024
#> for the district("county" in Ebird) Ernakulam (State = Kerala, Country = India).

# Paste the results from the Console below (use ctrl+shift+c to comment/add hashtag
# to the text)

#Input
#EBD: /home/paul/cnhs/ebd_IN-KL-ER_smp_relSep-2024.txt

#Output
#Filters not executed

#Filters
#Species: all
#Countries: all
#States: all
#Counties: all
#BCRs: all
#Bounding box: Lon 76.2 - 76.3; Lat 10 - 10.1
#Years: all
#Date: all
#Start time: all
#Last edited date: all
#Protocol: all
#Project code: all
#Duration: all
#Distance travelled: all
#Records with breeding codes only: no
#Exotic Codes: all
#Complete checklists only: no

# Importantly, it gives us the coordinates of the bounding box which will useful
# later on.

# Read the saved ebd_kadamakduy_merged.txt file from the working directory:

ebd <- read_ebd("ebd_kadamakduy_merged.txt")

#> The read_ebd does three things under the hood while reading the data:
#> Cleans up the label for use in R, taxonomic rollup (subspecies/intergrades etc
#> are rolled up to species level and individuals not identified to species levels 
#> are dropped), and only one checklist from the shared checklist
#> is kept to avoid pseudoreplicates. Read about the exact details here:
#> https://ebird.github.io/ebird-best-practices/ebird.html#sec-ebird-import

#subsetting to polygon

# convert to sf object
ebd_sf <- ebd %>%
  dplyr::select(longitude, latitude) %>%
  st_as_sf( coords = c("longitude", "latitude"), crs = 4326)

# put polygons in same crs
poly_ll <- st_transform(merged, crs = st_crs(ebd_sf))

# identify points in polygon
in_poly <- st_within(ebd_sf, poly_ll, sparse = FALSE)

# subset data frame
ebd_in_poly <- ebd[in_poly[, 1], ]

# look at the structure of ebd
str(ebd_in_poly)

# save the subsetted data:
write.table(ebd_in_poly,"ebd_in_poly.txt",sep="\t",row.names=FALSE)

#Do the same for the Sampling Event Data (SED)

f_sed <- "ebd_IN-KL-ER_smp_relSep-2024_sampling.txt"
checklists <- read_sampling(f_sed)
glimpse(checklists)

#clipping to study area polygon
f_out_sed <- "sed_kadamakduy_merged.txt"
auk_sampling("ebd_IN-KL-ER_smp_relSep-2024_sampling.txt") %>%
  # define filters
  auk_bbox(merged)%>%
  # compile and run filters
  auk_filter(f_out_sed)

# Input
# Sampling events: /home/paul/cnhs/ebd_IN-KL-ER_smp_relSep-2024_sampling.txt
#
# Output
# Sampling events: /home/paul/cnhs/sed_kadamakduy_merged.txt
#
# Filters
# Countries: all
# States: all
# Counties: all
# Bounding box: Lon 76.2 - 76.3; Lat 10 - 10.1
# Years: all
# Date: all
# Start time: all
# Last edited date: all
# Protocol: all
# Project code: all
# Duration: all
# Distance travelled: all
# Complete checklists only: no

sed <- read_sampling("sed_kadamakduy_merged.txt")

remove(kk,vp,g)

#subsetting to polygon

# convert to shapefile (sf) object
sed_sf <- sed %>%
  dplyr::select(longitude, latitude) %>%
  st_as_sf( coords = c("longitude", "latitude"), crs = 4326)

# put polygons in same crs
poly_ll <- st_transform(merged, crs = st_crs(sed_sf))

# identify points in polygon
in_poly <- st_within(sed_sf, poly_ll, sparse = FALSE)

# subset data frame
sed_in_poly <- sed[in_poly[, 1], ]

#Have a glimpse at the clipped data:
glimpse(sed_in_poly)

#Save to folder
write.table(sed_in_poly,"sed_in_poly.txt",sep="\t",row.names=FALSE)


## ii) Filtering for analysis####

# Other types of filtering needs to be done before it can be used for analysis:

# remove observations without matching checklists (due to editing of shared checklists)
observations <- semi_join(ebd_in_poly, sed_in_poly, by = "checklist_id")

# Filter out only complete observations:

# filter the checklist data
checklists <- sed_in_poly |>
  filter(all_species_reported)

# filter the observation data (do this before previous step - ideally)
observations <- observations |>
  filter(all_species_reported)

# Zero-filling
zf <- auk_zerofill(observations, checklists, collapse = TRUE)

# function to convert time observation to hours since midnight
time_to_decimal <- function(x) {
  x <- hms(x, quiet = TRUE)
  hour(x) + minute(x) / 60 + second(x) / 3600
}

str(zf)

# clean up and add more custom variables
zf <- zf |>
  mutate(
    # convert count to integer and X to NA
    # ignore the warning "NAs introduced by coercion"
    observation_count = as.integer(observation_count),
    # effort_distance_km to 0 for stationary counts
    effort_distance_km = if_else(protocol_type == "Stationary",
                                 0, effort_distance_km),
    # convert duration to hours
    effort_hours = duration_minutes / 60,
    # speed km/h
    effort_speed_kmph = effort_distance_km / effort_hours,
    # convert time to decimal hours since midnight
    hours_of_day = time_to_decimal(time_observations_started),
    # split date into year and day of year
    year = year(observation_date),
    day_of_year = yday(observation_date)
  )

#Accounting for variation in efforts

summarise(zf$effort_speed_kmph)

# additional filtering
zf_filtered <- zf |>
  filter(protocol_type %in% c("Stationary", "Traveling"),
         effort_hours <= 6,
         effort_distance_km <= 8, #Because anything more than 8 is likely longer
         #than the longest length of the study area
         effort_speed_kmph <= 50, #being generous here
         number_observers <= 10)

write.table(zf_filtered,"filtered_merged.txt",sep="\t",row.names=FALSE)
head(zf_filtered)
str(zf_filtered)

## iii) Open Street Maps####

#> For creating the study are map, it will look better if there is there are roads,
#> buildings etc in the backdrop to get a feel for the landscape. an Open Street 
#> Map API can be used using the "osmdata" package for this purpose. 

install.packages("osmdata")
library(osmdata)

#List the features available in OSM
available_features()
#Check sub-categories of these:
available_tags(feature = "water")

#>Manually define the latitude and longitude of the bounding box for OSM data extraction
#>Use the same as the bounding box using the bbox argument of auk (used earlier):
#> A 2x2 matrix
osm_kadamakudy <- matrix(data = c(76.2, 76.3, 10, 10.1),
                         nrow = 2,
                         byrow = TRUE)
# Update column and row names
colnames(osm_kadamakudy) <- c("min", "max")
rownames(osm_kadamakudy) <- c("x", "y")
# Print the matrix to the console
osm_kadamakudy

# Check available tags for highways (if you want something more specific than all
# roads):
available_tags(feature = "highway")

osm_k_roads <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "highway") %>% #,
  #value = c("motorway", "trunk", "primary", "secondary","tertiary",
  #         "residential","pedestrian","road","footway","unclassified",
  #        "busway","path"))
  osmdata_sf()

osm_k_roads
# Object of class 'osmdata' with:
# $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 37413 points
# $osm_lines : 'sf' Simple Features Collection with 5794 linestrings
# $osm_polygons : 'sf' Simple Features Collection with 7 polygons
# $osm_multilines : 'sf' Simple Features Collection with 1 multilinestrings
# $osm_multipolygons : NULL

#Plot the points:
ggplot() +
  geom_sf(data = osm_k$osm_points,
          inherit.aes = FALSE,
          color = "black",
          size = 0.2)

#Plot the lines:
ggplot() +
  geom_sf(data = osm_k$osm_lines,
          inherit.aes = FALSE,
          color = "black",
          size = 0.2)

#Similarly do the same for other classes:

#For buildings:
osm_k_building <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "building") %>%
  osmdata_sf()

osm_k_building

# Object of class 'osmdata' with:
# $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 88683 points
# $osm_lines : NULL
# $osm_polygons : 'sf' Simple Features Collection with 20330 polygons
# $osm_multilines : NULL
# $osm_multipolygons : 'sf' Simple Features Collection with 6 multipolygons

ggplot() +
  geom_sf(data = osm_k_building$osm_polygons,
          inherit.aes = FALSE,
          color = "blue",
          size = 0.2)

#For water:
osm_k_water <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "water") %>%
  osmdata_sf()

osm_k_water

# Object of class 'osmdata' with:
# $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 12135 points
# $osm_lines : 'sf' Simple Features Collection with 81 linestrings
# $osm_polygons : 'sf' Simple Features Collection with 144 polygons
# $osm_multilines : NULL
# $osm_multipolygons : 'sf' Simple Features Collection with 7 multipolygons

ggplot() +
  geom_sf(data = osm_k_water$osm_polygons,
          inherit.aes = FALSE,
          color = "lightblue",
          fill = "lightblue",
          size = 0.2)

#For landuse:
osm_k_landuse <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "landuse") %>%
  osmdata_sf()

osm_k_landuse

# Object of class 'osmdata' with:
# $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 16164 points
# $osm_lines : NULL
# $osm_polygons : 'sf' Simple Features Collection with 504 polygons
# $osm_multilines : NULL
# $osm_multipolygons : 'sf' Simple Features Collection with 5 multipolygons

ggplot() +
  geom_sf(data = osm_k_landuse$osm_polygons,
          inherit.aes = FALSE,
          color = "brown",
          #fill = "brown",
          size = 0.2)

#For boundary:
osm_k_boundary <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "boundary") %>%
  osmdata_sf()

osm_k_boundary

# Object of class 'osmdata' with:
#   $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 73048 points
# $osm_lines : 'sf' Simple Features Collection with 2150 linestrings
# $osm_polygons : 'sf' Simple Features Collection with 84 polygons
# $osm_multilines : NULL
# $osm_multipolygons : 'sf' Simple Features Collection with 123 multipolygons

ggplot() +
  geom_sf(data = osm_k_boundary$osm_points,
          inherit.aes = FALSE,
          color = "brown",
          #fill = "brown",
          size = 0.2)
#Gives Kerala + Ernakulam (?) + south India (?) boundaries - useless

#For waterway
osm_k_waterway <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "waterway") %>%
  osmdata_sf()

osm_k_waterway

# Object of class 'osmdata' with:
#   $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 8265 points
# $osm_lines : 'sf' Simple Features Collection with 382 linestrings
# $osm_polygons : 'sf' Simple Features Collection with 0 polygons
# $osm_multilines : 'sf' Simple Features Collection with 2 multilinestrings
# $osm_multipolygons : NULL

ggplot() +
  geom_sf(data = osm_k_waterway$osm_points,
          inherit.aes = FALSE,
          color = "darkblue",
          #fill = "brown",
          size = 0.2)
#Useless

# For tourism
osm_k_tourism <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "tourism") %>%
  osmdata_sf()

osm_k_tourism

# Object of class 'osmdata' with:
#   $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 215 points
# $osm_lines : NULL
# $osm_polygons : 'sf' Simple Features Collection with 34 polygons
# $osm_multilines : NULL
# $osm_multipolygons : NULL

ggplot() +
  geom_sf(data = osm_k_tourism$osm_polygons,
          inherit.aes = FALSE,
          color = "darkblue",
          #fill = "brown",
          size = 0.2)
#usless

# For route
osm_k_route <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "route") %>%
  osmdata_sf()

osm_k_route

# Object of class 'osmdata' with:
#   $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 76532 points
# $osm_lines : 'sf' Simple Features Collection with 5136 linestrings
# $osm_polygons : 'sf' Simple Features Collection with 44 polygons
# $osm_multilines : 'sf' Simple Features Collection with 613 multilinestrings
# $osm_multipolygons : NULL

ggplot() +
  geom_sf(data = osm_k_route$osm_lines,
          inherit.aes = FALSE,
          color = "grey20",
          #fill = "brown",
          size = 0.2)

#useless

#For place
osm_k_place <- osm_kadamakudy %>%
  opq() %>%
  add_osm_feature(key = "place") %>%
  osmdata_sf()

osm_k_place

# Object of class 'osmdata' with:
#   $bbox : 10,76.2,10.1,76.3
# $overpass_call : The call submitted to the overpass API
# $meta : metadata including timestamp and version numbers
# $osm_points : 'sf' Simple Features Collection with 74002 points
# $osm_lines : 'sf' Simple Features Collection with 722 linestrings
# $osm_polygons : 'sf' Simple Features Collection with 1407 polygons
# $osm_multilines : NULL
# $osm_multipolygons : 'sf' Simple Features Collection with 5 multipolygons

ggplot() +
  geom_sf(data = osm_k_place$osm_polygons,
          inherit.aes = FALSE,
          color = "grey20",
          fill = "brown",
          size = 0.2)

# All except "highway" is useless as their coverage is low for the area and not all
# areas are represented

remove(osm_k_boundary,osm_k_landuse,osm_k_place,osm_k_route,osm_k_tourism,
       osm_k_water,osm_k_waterway)

#3. Creating the Study Area Map####

#Plot the map using "ggplot2" package

library(ggplot2)
#install.packages(ggspatial)
library(ggspatial)

ggplot()+
  geom_sf(data = merged %>% st_geometry(), aes(fill = NULL), fill = "white",
          colour= "black")+
  #Add osm data for paths/roads
  geom_sf(data = osm_k_roads$osm_lines,
          inherit.aes = FALSE,
          color = "grey70",
          size = 0.2)+
  #Add all the checklists as darkgreen points;
  geom_sf(data = ebd_sf[in_poly[, 1], ], aes(fill = NULL), col = "darkgreen",
          pch = 19, cex = 0.5)+
  #Add annotation scale:
  ggspatial::annotation_scale(
    location = "tl",
    pad_x = unit(1.25, "cm"),
    text_pad = unit(-3, "cm"))
  #Add north arrow
  ggspatial::annotation_north_arrow(
    location = "bl", which_north = "true",
    pad_x = unit(0.1, "in"), pad_y = unit(0.1, "in"),
    style = ggspatial::north_arrow_nautical(
      fill = c("grey40", "white"),
      line_col = "grey20",
      text_family = "ArcherPro Book"
    )
  )+
    #Define the coordinate limits for the maps:
  coord_sf(ylim = c(10.02, 10.10), # Crop out southern part of map
           xlim = c(76.235,76.295), # Crop out western and eastern part of map
           expand = FALSE)


#4. Creating graphs from the data####
  
  str(sed_in_poly)
  class(sed_in_poly)
  attributes(sed_in_poly)
  
# To gain information about any specific variable from the SED:
#Checking out the effort distance:
  head(sed_in_poly$effort_distance_km,100)
  min(sed_in_poly$effort_distance_km)
  
  distance <- data.frame(sed_in_poly$effort_distance_km)
  distance <- na.omit(distance)
  nrow(distance)
  head(distance)
  max(distance)
  class(distance)
  write.csv(distance, "distance.csv")
  
  #count the number of values in between 0 and 1:
  table(cut(distance$sed_in_poly.effort_distance_km, breaks = c(0, 1),
            include.lowest = TRUE))
  #count the number of values in between 1 and 2:
  table(cut(distance$sed_in_poly.effort_distance_km, breaks = c(1, 2),
            include.lowest = TRUE))

#No. of checklists by distance traveled
  
ggplot(distance, aes(x = sed_in_poly.effort_distance_km)) +
    stat_bin(breaks = seq(from = 0, to = 42, by = 1)) +
    labs(x = "Distance traveled (in km)", y = "Number of checklists",
         title = "Number of checklists according to distance travelled") +
    scale_x_continuous(breaks = seq(from = 0, to = 42, by = 2)) +
    scale_y_continuous(breaks = seq(from = 0, to = 900, by = 50))+
    theme(axis.text = element_text(colour = "black", size = rel(0.8))) +
    theme(axis.title.y = element_text(size = rel(1), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1), angle = 00)) +
    theme(panel.grid.major = element_line(colour = "green", linewidth = rel(0.5)))+
    theme(panel.grid.minor = element_line(colour = "lightgreen", linewidth = rel(0.5)))
  
#No. of checklists by Protocol Type
  
  ggplot(sed_in_poly) +
    aes(x = protocol_type) +
    geom_bar(stat = "count", fill = "blue") +
    labs(x = "Protocol type", y = "Number of checklists",
         title = "Number of checklists according to protocol type") +
    scale_y_continuous(breaks = seq(from = 0, to = 1750, by = 250))+
    theme(axis.text = element_text(colour = "black", size = rel(1))) +
    theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1.2), angle = 00))
  
#count the numbers in each protocol types:
  table(sed_in_poly$protocol_type)
  
#No. of checklists by checklist duration
  
  time <- data.frame(sed_in_poly$duration_minutes)
  str(time)
  time <- na.omit(time)
  str(time)
  
#count the number of checklists with duration in between 0 and 60 minutes:
  table(cut(time$sed_in_poly.duration_minutes, breaks = c(0, 60),
            include.lowest = TRUE))
  
  #count the number of values in between 60 and 120 minutes:
  table(cut(time$sed_in_poly.duration_minutes, breaks = c(60, 120),
            include.lowest = TRUE))
  
  #count the number of values in between 120 and 180 minutes:
  table(cut(time$sed_in_poly.duration_minutes, breaks = c(120, 180),
            include.lowest = TRUE))
  
  #Full breakup
  table(time$sed_in_poly.duration_minutes)
  
#Plot

ggplot(sed_in_poly, aes(x = duration_minutes)) +
    stat_bin(breaks = seq(from = 0, to = 720, by = 30)) +
    labs(x = "Checklist duration (in minutes)", y = "Number of checklists",
         title = "Number of checklists according to duration of birding") +
    scale_x_continuous(breaks = seq(from = 0, to = 720, by = 30)) +
    scale_y_continuous(breaks = seq(from = 0, to = 1700, by = 100))+
    theme(axis.text = element_text(colour = "black", size = rel(0.8))) +
    theme(axis.title.y = element_text(size = rel(1), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1), angle = 00)) +
    theme(panel.grid.major = element_line(colour = "darkorange", linewidth = rel(0.5)))+
    theme(panel.grid.minor = element_line(colour = "orange", linewidth = rel(0.5)))
  
# The warning "Removed 88 rows containing non-finite outside the scale range (`stat_bin()`)."
# is from NAs
  
#Derive full month names from date
str(sed_in_poly)
#Date is given as "observation_date"
  month <- data.frame(as.factor(format(sed_in_poly$observation_date, "%B")))
  year <- data.frame(format(sed_in_poly$observation_date, "%Y"))
  head(month)
  head(year)
  str(year)
  #Combine both the month and year columns:
  my <- cbind(month,year)
  head(my)
  #Change the column names:
  colnames(my) <- c("month", "year")
  head(my)
  #Convert to data frame:
  my_table <- as.data.frame.matrix(table(my))
  my_table
  #For checking the maximum value in the table:
  max(table(my))
  
# Add 'Month' as label for the first column since flextable doesn't have the feature to show
# row names (using dplyr and tibble):
# install.library
  library(tibble)
  my_table <- my_table %>% rownames_to_column("Month")
  #Sort my_table by month
  library(lubridate)
  #Function for sorting dates by month (by Tyler Rinker
  #https://stackoverflow.com/questions/9769609/sorting-months-in-r
  sort.month <- function(x, dataframe = NULL){
    y <- data.frame(m1 = month.name, m2 = month.abb, n = 1:12)
    z <- if(max(nchar(x)) == 3) match(x, y[, 'm2']) else match(x, y[, 'm1'])
    x <- if(is.null(dataframe)) x else dataframe
    h <- data.frame(z, x)
    h[order(z), ][, -1]
  }
  my_table <- sort.month(my_table$Month, my_table)
  colnames(my_table) <- c("Month","2011","2012","2013","2014","2015","2016",
                          "2017","2018","2019","2020","2021","2022","2023","2024")
  str(my_table)
  
#Install flextable (if not installed) for creating a publication-ready tables:
#install.packages("flextable")
#sudo apt-get install libcairo2-dev  # Did this first in terminal (if installation
# didn't work)
  library(flextable)
  
#Set defaults (font and theme):
  get_flextable_defaults()
  set_flextable_defaults(
    font.family = "Times New Roman",
    theme_fun = theme_vanilla,
    table.layout = "autofit")
  
#Table of month and years
my_table <- flextable(my_table)
  
#To save as image (saving can be done directly from "export" option too):
save_as_image(my_table,"month and year wise data of checklists (before filtering).png")
#You can also do this in the Plots panel on the bottom right in RStudio
  
#Plot the distribution of checklists by month
  
#Arrange months chronologically and not alphabetically
  my$month = factor(my$month, levels = month.name)
  head(my$month)
  head(my)
  
ggplot(my) +
    aes(x = month) +
    geom_bar(stat = "count", fill = "purple") +
    geom_text(aes(label = after_stat(count)), stat = "count", vjust = 1.5,
              colour = "white")+
    labs(x = "Month", y = "Number of checklists",
         title = "Month-wise number of checklists (2011-2024)") +
    scale_y_continuous(breaks = seq(from = 0, to = 300, by = 25))+
    theme(axis.text = element_text(colour = "black", size = rel(1))) +
    theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1.2), angle = 00))
  
#Plot the distribution of checklists by year
  
table(my$year)
  
ggplot(my) +
    aes(x = year) +
    geom_bar(stat = "count", fill = "red") +
    geom_text(aes(label = after_stat(count)), stat = "count", vjust = -0.2,
              colour = "black")+
    labs(x = "Year", y = "Number of checklists",
         title = "Year-wise number of checklists") +
    scale_y_continuous(breaks = seq(from = 0, to = 450, by = 50))+
    theme(axis.text = element_text(colour = "black", size = rel(1))) +
    theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1.2), angle = 00))
  
#Distribution of checklists by species
str(ebd_in_poly)

#Create a table of species and number of times they were reported:
species <- data.frame(table(ebd_in_poly$common_name))
colnames(species) <- c("Common name", "No. of checklists in which the species appear")
is.data.frame(species)
str(species)
# $ Common name : Factor w/ 236 levels "Alpine Swift",..: 1 2 3 4 5 6 7 8 9 10 ...
# means that no. of species recorded in the area = 236
nrow(species)
  
#Cut it up into 10 parts (in this case) so that flextable docx can handle the table:
split_species <- split(species, factor(sort(rank(row.names(species))%%10)))
str(split_species)
  
  flextable(split_species$'0')
  flextable(split_species$'1')
  flextable(split_species$'2')
  flextable(split_species$'3')
  flextable(split_species$'4')
  flextable(split_species$'5')
  flextable(split_species$'6')
  flextable(split_species$'7')
  flextable(split_species$'8')
  flextable(split_species$'9')
  
#Manually screenshotted after zooming in Viewer for now. Find a code fix for this.

colnames(species) <- c("common_name","checklists")

#Add the scientific names to the 'species' dataframe:
#Perform a left join to add scientific names
species <- species %>%
  left_join(
    ebd_in_poly %>%
      select(common_name, scientific_name) %>%
      distinct(),  # Ensure no duplicates
    by = c("Common name" = "common_name")  # Match column names
  )

#Check if there were any mismatches which resulted in NAs
species %>% filter(is.na(scientific_name))

#Get IUCN, WPA, and CITES status for bird species:
#Import the latest version of Praveen and Jayapal''s checklist of India to R:
install.packages("readxl")
library(readxl)
india_cl <- read_excel("India-Checklist_v9_0.xlsx",
                       sheet = "India_Checklist_9_0",
                       col_types = "text")
str(india_cl)

#Add the IUCN, WPA etc stutuses
species <- species %>%
  left_join(
    india_cl %>%
      select(`Scientific Name`, `IUCN RedList`,`WPA Schedule`,SOIB,
             `CITES Appendix`, `CMS Appendix`) %>%
      distinct(),  # Ensure no duplicates
    by = c("scientific_name" = "Scientific Name")  # Match column names
  )

species <- rename(species, "Scientific Name" = scientific_name)

head(species)

write.csv(species, "species and their statuses.csv")

#Save as docx:
sp <- width(qflextable(species), j=5:ncol(species), width=0.6)
sp <- width(sp, j=1, width=1.5)
sp <- width(sp, j=2, width=0.8)
sp <- width(sp, j=3, width=1.3)
sp <- width(sp, j=4, width=0.9)
sp <- width(sp, j=5, width=0.8)
#sp <- width(sp, j=1:ncol(species), width=0.9)
sp <- height_all(sp, 0.25)
sp <- hrule(sp, rule = "exact")
sp <- italic(sp, i = 1:nrow(species), j = 3, italic = TRUE, part = "body")
#sp <- set_table_properties(sp, align = "left")
#sp <- valign(sp, valign = "top", part = "body")
#sp <- rotate(sp, j = 1:8, rotation = "tbrl", part = "header")
sp <- fontsize(sp, size = 5, part = "all")

doc <- read_docx() %>%
  body_add_flextable(value = sp, split = TRUE) %>%
  body_end_section_landscape() %>% # a landscape section is ending here
  print( target = "species_and_their_statuses.docx" )

# #Worked but this is for portrait style:
# save_as_docx(sp,
#              path = "Species and their statuses.docx",
#              align = "center")

rm(india_cl)
rm(species2)

glimpse(sed_in_poly)

####Filtering####

# remove observations without matching checklists (due to editing of shared checklists)
observations <- semi_join(ebd_in_poly, sed_in_poly, by = "checklist_id")

# Filter out only complete observations:

# filter the checklist data
checklists <- sed_in_poly |>
  filter(all_species_reported)

# filter the observation data (do this before previous step - ideally)
observations <- observations |>
  filter(all_species_reported)

# Zero-filling
zf <- auk_zerofill(observations, checklists, collapse = TRUE)

rm(observations)

# function to convert time observation to hours since midnight
time_to_decimal <- function(x) {
  x <- hms(x, quiet = TRUE)
  hour(x) + minute(x) / 60 + second(x) / 3600
}

str(zf)
# clean up and add more custom variables
zf <- zf |>
  mutate(
    # convert count to integer and X to NA
    # ignore the warning "NAs introduced by coercion"
    observation_count = as.integer(observation_count),
    # effort_distance_km to 0 for stationary counts
    effort_distance_km = if_else(protocol_type == "Stationary", 0,
                                 effort_distance_km),
    # convert duration to hours
    effort_hours = duration_minutes / 60,
    # speed km/h
    effort_speed_kmph = if_else(protocol_type == "Stationary", 0,
                                effort_distance_km / effort_hours),
    # convert time to decimal hours since midnight
    hours_of_day = time_to_decimal(time_observations_started),
    # split date into year and day of year
    year = year(observation_date),
    day_of_year = yday(observation_date)
  )

# Warning message:
#   There was 1 warning in `mutate()`.
# ℹ In argument: `observation_count = as.integer(observation_count)`.
# Caused by warning:
#   ! NAs introduced by coercion

#Accounting for variation in efforts

# additional filtering
zf_filtered <- zf |>
  filter(protocol_type %in% c("Stationary", "Traveling"),
         effort_hours <= 6,
         effort_distance_km <= 8, #Because anything more than 8 is likely longer
         #than the longest length of the study area
         effort_speed_kmph <= 50, #being generous here
         number_observers <= 10)

rm(zf)

#Max speed of birding
dataz <- as.data.frame(zf_filtered$effort_speed_kmph)
max(dataz)
#[1] 40.08 i.e. max speed of birding in the filtered checklists was 40.08 kmph
#which is not horrible (considering waterbirds can move quickly)
rm(dataz)

write.table(zf_filtered,"filtered_merged.txt",sep="\t",row.names=FALSE)
head(zf_filtered)
str(zf_filtered)
class(zf_filtered$effort_distance_km)

##Loading the packages again (after exiting R):

library("auk")
library("dplyr")
library("osmdata")
library("ggplot2")
library("ggspatial")
library("tibble")
library("lubridate")
library("flextable")

my_table

save_as_image(my_table,"my_table.png")

#Create tables of individual species and number of times they were reported month
#and yearwise:

#Derive full month names from date in EBD
month_ebd <- data.frame(as.factor(format(ebd_in_poly$observation_date, "%B")))
year_ebd <- data.frame(format(ebd_in_poly$observation_date, "%Y"))
head(month_ebd)
head(year_ebd)
my_ebd <- cbind(ebd_in_poly$common_name,month_ebd,year_ebd)
colnames(my_ebd) <- c("common_name", "month", "year")
head(my_ebd)
#Filter out the year 2025 as it has incomplete information:
my_ebd <- filter(my_ebd, !(year == 2025))

#Filter the species list to those species which appear in less than or equal to
#100 checklists

#sp_rare <- species %>% filter(checklists <= 100)

#remove(sp_rare)

#Single species test for month and year data

#Set defaults (font and theme):
get_flextable_defaults()
set_flextable_defaults(
  font.family = "Times New Roman",
  font.size = 8,
  line_spacing = 1,
  padding.top = 2,
  padding.bottom = 2,
  padding.left = 5,
  padding.right = 5,
  border.width = 0.75,
  theme_fun = theme_vanilla,
  table.layout = "fixed")

sect_properties <- prop_section(
  page_size = page_size(
    orient = "Landscape",
    width = 8, height = 7
  ),
  type = "continuous",
  page_margins = page_mar()
)

#The first takes every common name from the "species" data frame and plugs it in
# the arguments below.
  ind_cuck <- my_ebd %>%
    #Copy-pastes the common names from sp_rare and filters the my_ebd to only that species:
    filter(common_name %in% "Indian Cuckooshrike") %>%
    #Selects only the month and year column from the filtered my_ebd:
    select(month, year) %>%
    #Converts the output from last step to a summarised table:
    table () %>%
    #Then converts it to a data frame (necessary to convert it to a flextable):
    as.data.frame.matrix () %>%
    #Then add 'Month' as label for the first column since flextable doesn't have the
    #feature to show row names (using dplyr and tibble):
    rownames_to_column("Month")

  #Then sort the months chronologically (it is sorted alphabetically by default):
  ind_cuck <-  sort.month(ind_cuck$Month, ind_cuck)

  # remove the letter "X" from the column names (likely an artifact from the "sort.month"
  # function)
  ind_cuck <- ind_cuck %>%
    setNames(gsub("X", "", names(ind_cuck)))

  #Convert to flextable
  #class(rare) <- flextable(rare)
  #rare <- width(rare, width = 1)
  ind_cuck <- width(qflextable(ind_cuck), j=2:ncol(ind_cuck), width=0.39)
  ind_cuck <- height_all(ind_cuck, 0.2)
  ind_cuck <- hrule(ind_cuck, rule = "exact")

  #Add a table caption:
  #set_caption(ind_cuck , paste0("Month and year wise sighting of", i))

  #Save as docx files

  save_as_docx(ind_cuck,
               path = "new/yearwise_checklist_table_for_all_species/Indian Cuckooshrike.docx",
               #pr_section = sect_properties,
               align = "center")

  OR

  read_docx() %>%
  body_add_par("Month and year wise sighting of Oriental Darter") %>%
  body_add_flextable(rare) %>%
  body_end_section_landscape() %>%  # Shortcut for landscape
  print(target = "Oriental Darter.docx")

#####Put the following in 'for loop':

#First reset the defaults of flextable. Before that load the package 'officer' to
#save the file output as docx.

library(officer)

#Set flextable defaults (font and theme):
get_flextable_defaults()
set_flextable_defaults(
  font.family = "Times New Roman",
  font.size = 8,
  line_spacing = 1,
  padding.top = 2,
  padding.bottom = 2,
  padding.left = 5,
  padding.right = 5,
  border.width = 0.75,
  theme_fun = theme_vanilla,
  table.layout = "fixed")

#The first takes every common name from the species data frame and plugs it in
# the arguments below.
for (i in species$`Common name`) {
all <- my_ebd %>%
#Copy-pastes the common names from sp_rare and filters the my_ebd to only that species:
            filter(common_name %in% paste0(i)) %>%
#Selects only the month and year column from the filtered my_ebd:
            select(month, year) %>%
#Converts the output from last step to a summarised table:
            table () %>%
#Then converts it to a data frame (necessary to convert it to a flextable):
            as.data.frame.matrix %>%
#Then add 'Month' as label for the first column since flextable doesn't have the
#feature to shpw row names (using dplyr and tibble):
            rownames_to_column("Month")

#Then sort the months chronologically (it is sorted alphabetically by default):
all <-  sort.month(all$Month, all)

# remove the letter "X" from the column names (likely an artifact from the "sort.month"
# function)
class(all) <- all %>%
          setNames(gsub("X", "", names(all)))

all_ft <- all %>%
  #Convert to flextable and also change the column widths so it doesn't spill out
  #of the margins
  flextable() %>%  # Convert to flextable
  width(j = 2:ncol(all), width = 0.39) %>%
  #Adjust row heights to keep the table within one page
  height_all(height = 0.2) %>%
  #The following function is needed to make sure the row width is exact:
  hrule(rule = "exact") %>%
  #Add a table caption:
  set_caption(paste0("Month and year wise sighting of ", i))

#Save as docx files (you can change directory to a subfolder if you would like)
save_as_docx(all_ft,
             path = paste0("all_species/",i, ".docx"),
             align = "center")
}

####Another error-free method:

library(dplyr)
library(tibble)
library(flextable)

#Note that for converting to pdf using as save_as_image() function requires the
#dependencies webshot and magick packages

install.packages(c("webshot", "magick"))
webshot::install_phantomjs()  # Required for PDF rendering

for (i in species$`Common name`) {
  # Step 1: Create clean data frame
  freq_data <- my_ebd %>%
    filter(common_name == i) %>%  # Use exact matching
    select(month, year) %>%
    table() %>%
    as.data.frame.matrix() %>%
    rownames_to_column(var = "Month") %>%
    # Ensure we have a proper data frame
    as.data.frame()

  # Step 2: Check if we have any data
  if(nrow(freq_data) == 0) {
    message("No observations found for: ", i)
    next
  }

  # Step 3: #Then sort the months chronologically (it is sorted alphabetically by default):
  freq_data <-  sort.month(freq_data$Month, freq_data)

  # Step 4: Clean column names
  names(freq_data) <- gsub("X", "", names(freq_data))

  # Step 5: Verify we have a proper data frame
  if(!is.data.frame(freq_data)) {
    freq_data <- as.data.frame(freq_data)
  }

  #Step 6: Create flextable (with column width adjustment only if multiple columns exist)
  ft <- flextable(freq_data)

  # Only adjust widths if we have multiple columns
  if(ncol(freq_data) > 1) {
    ft <- ft %>% width(j = 2:ncol(freq_data), width = 0.39)
  }

  # Apply other formatting
  ft <- ft %>%
    height_all(height = 0.2) %>%
    hrule(rule = "exact") %>%
    set_caption(paste0("Month and year wise checklists of ", i))


  # Step 7: Save

  #as docx
  if(!dir.exists("all_species")) {
    dir.create("all_species")
  }
  save_as_docx(ft,
               path = paste0("all_species/",i, ".docx"),
               align = "center")

  print(paste("Processed:", i))
}

##While it can be combined into a single document here in R, I decided to use
#Bash terminal in Linux to do it faster with just two commands (after putting
#them in the same folder):
#libreoffice --headless --convert-to pdf *.docx
#pdftk *.pdf output "all-species.pdf"
#where "all-species" is the file name of the combined pdf

rm(all, all_ft)

#For plots of month and year in the same grid:
library(gridExtra)

plot(grid.arrange(p1, p2, ncol = 1))

#Useful
ggsave("test.png",width=6, height=4,dpi=300)


##Check whether there are any duplicates of group identifiers to see if shared
# checklists remain

#In the EBD, majority will be repeats since each row is a species, and there are.
# many species reported within a checklist
table(duplicated(ebd_in_poly$group_identifier))
# FALSE  TRUE
# 575 44807
head(ebd_in_poly$group_identifier)

#However, in SED, there should be zero (since the read_sampling function was used):
table(duplicated(sed_in_poly$group_identifier))
# FALSE  TRUE
# 577  1799
# Most likely due to all the NAs counting as duplicates

#Use this instead:
# identify shared checklists
checklists_shared <- sed_in_poly |>
  filter(!is.na(group_identifier)) |>
  arrange(group_identifier) |>
  select(sampling_event_identifier, group_identifier)

#check if there are duplicates in the group-identifier column:
table(duplicated(checklists_shared$group_identifier))
# FALSE
# 576
#this means that there are no duplicates

remove(dr, checklists_shared)

#Find rarities
#Defintion of rare considered here = Recorded in less than or equal to four years
glimpse(ebd_in_poly)
#The dataframe my_ebd already has month and year-wise data of all the species
#But recreate it since the year 2025 was removed:
my_ebd <- cbind(ebd_in_poly$common_name,month_ebd,year_ebd)
colnames(my_ebd) <- c("common_name", "month", "year")
head(my_ebd)
#Remove the month column
species_and_year <- my_ebd %>% select(-month)
head(species_and_year)
table(species_and_year)
class(species_and_year)
sp_yr <- as.data.frame.matrix(table(species_and_year))
class(sp_yr)
head(sp_yr)
nrow(table(species_and_year))
remove(species_and_year)

#Calculate the no. of years the species was observed during the 15 years:
# sp_yr$zero_count <- NULL
sp_yr$count <- (15 - rowSums(sp_yr == 0))
head(sp_yr)
ncol(sp_yr)
class(sp_yr)
#this means that there are only 16 columns in the dataframe even though it looks
# like 17 since one is just rownames and not columns yet
#Convert the rownames to a column and add name of the first column...
library(tibble)
sp_yr <- sp_yr %>% rownames_to_column("Common name")
#..and change the name of the last column
colnames(sp_yr)[17] <- "Observed no. of years"
head(sp_yr)

#Write this information the species table:
species <- species %>%
  left_join(
    sp_yr %>%
      select(`Common name`, `Observed no. of years`) %>%
      distinct(),  # Ensure no duplicates
      by = c("Common name" = "Common name")  # Match column names
  ) %>%
  relocate(`Observed no. of years`, .after = 2)

head(species)

write.csv(species, "species and their statuses.csv")

#species <- rename(species, "Scientific Name" = scientific_name)

#Select only those species observed only during 2 years or lesser
sp_yr2 <- sp_yr %>%
  filter(sp_yr$"Observed no. of years" <=2)
nrow(sp_yr2) #no. of species is 53
head(sp_yr2)

#One can count the number of rarities per year to understand if effort is related
#to number of rarities
no_rar <- colSums(sp_yr2 != 0)
no_rar
class(no_rar)

sp_yr2 <- rbind(sp_yr2,no_rar)
tail(sp_yr2)
class(sp_yr2)

library("stringr")

#replace the "53" the first row with the row name "no. of species...
sp_yr2$`Common name` <- str_replace(sp_yr2$`Common name`, "53", "No. of species")
#...and replace the "53" at the last column with an empty space
sp_yr2$`Observed no. of years` <- str_replace(sp_yr2$`Observed no. of years`, "53", "")
tail(sp_yr2)
class(sp_yr2)

# Convert Common name column to factor with levels in the order of species_fin$'Common name'
sp_yr2$`Common name` <- factor(sp_yr2$`Common name`, levels = species_fin$`Common name`)
# Sort the dataframe based on the factor levels
sp_yr2 <- sp_yr2[order(sp_yr2$`Common name`), ]
tail(sp_yr2)
str(sp_yr2)
# Convert Common name back to character (optional)
sp_yr2$`Common name` <- as.character(sp_yr2$`Common name`)
#replace the newly introduced NA in the last row of the first column with the row name
#"no. of species...
sp_yr2$`Common name`[is.na(sp_yr2$`Common name`)] <- "No. of species"

# Check the result
tail(sp_yr2)



get_flextable_defaults()

#Convert to flextable and also change the column widths so it doesn't spill out
#of the margins
sp_yr3 <- width(qflextable(sp_yr2), j=2:16, width=0.39)
# sp_yr3 <- width(sp_yr3, j=1, width=1.4)
# sp_yr3 <- width(sp_yr3, j=17, width=0.5)
#Adjust row heights to, to keep the table within one page
sp_yr3 <- height_all(sp_yr3, 0.2)
# #The following function is needed to make sure the row width is exact:
sp_yr3 <- hrule(sp_yr3, rule = "exact")
#Change font size:
#sp_yr3 <- fontsize(sp_yr3, size = 5, part = "all")

#Add a table caption:
sp_yr3 <- set_caption(sp_yr3, "Rare species and the years they were observed")

sect_properties <- prop_section(
  page_size = page_size(
    orient = "Landscape",
    width = 12, height = 7
  ),
  type = "continuous",
  page_margins = page_mar()
)

#Save as docx files (you can change directory to a subfolder if you would like)
save_as_docx(sp_yr3,
             path = "new/Rare_species_latest.docx",
             pr_section = sect_properties,
             align = "center")

rm(sp_yr3)

#Open and change the word file to landscape mode if the borders don't fit within
#the margins

##Loading the packages again (after exiting R):

library("auk")
library("dplyr")
library("osmdata")
library("ggplot2")
library("ggspatial")
library("tibble")
library("lubridate")
library("flextable")
library("officer")
library("gridExtra")
library("stringr")
library("data.table")

?case_when

#Classify species as winter migrants, passage migrants, vagrants,
#summer/monsoon migrants, and residents

#Definition of migratory status####

#> Define the different classes so that the logic can be applied to the code
#> Winter migrant = Observed in good amounts in at least three months,
#> over the range of October-March ~80% of the years (9/11 years, since there is
#> not much data from 2011-2013).
#> Passage migrant = Occasionally observed during one or two months at any time
#> of the year in less than 9 years but greater than 2 years
#> Vagrant = Observed in only one or two years
#> Summer/monsoon migrant = Observed in good amounts in at least three months,
#> over the range of April-September ~80% of the years (9/11 years)
#> Resident = Observed in at least 8 months across the years in good amounts
#> ~90% of the years (to account for any missing data) i.e. 10/11 years

glimpse(ebd_in_poly)
#The dataframe my_ebd already has month and year-wise data of all the species
#Remove the year column
species_and_month <- my_ebd %>% select(-year)
head(species_and_month)
class(species_and_month)
sp_mo <- as.data.frame.matrix(table(species_and_month))
class(sp_mo)
head(sp_mo)
remove(species_and_month)

sp_mo <- sp_mo %>% rownames_to_column("Month")

#Calculate the no. of months the species was observed during the 14 years:
sp_mo$zero_count <- (12 - rowSums(sp_mo == 0))
head(sp_mo)
ncol(sp_mo)
class(sp_mo)
#Change the name of the first and the last column
colnames(sp_mo)[1] <- "Common name"
colnames(sp_mo)[14] <- "Observed no. of months"
head(sp_mo)

#Write this information the species table:
species <- species %>%
  left_join(
    sp_mo %>%
      select(`Common name`, `Observed no. of months`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Common name" = "Common name")  # Match column names
  ) %>%
  relocate(`Observed no. of months`, .after = 4)

head(species)

#Transpose this dataframe since the sort.month function needs the first column as
#months.
#Use data table package for quick efficient transpose without class conversion issues
# (seen in base where integers turns to string, if done without some workaround).
library(data.table)
# transpose
sp_mon <- transpose(sp_mo, keep.names = "Month", make.names ="Month")
str(sp_mon)
class(sp_mon)
#sort by month:
sp_mon <- sort.month(sp_mon$Month, sp_mon)
head(sp_mon, 12)

#Transpose it back
sp_mont <- transpose(sp_mon, keep.names = "Month", make.names ="Month")
head(sp_mont)
remove(sp_mon)

#Find proportion of checklists for each month over the year
table(my$month)
mon_s <- as.data.frame(table(my$month))
colnames(mon_s) <- cbind("month", "checklist")
mon_s$checklist <- mon_s$checklist/sum(mon_s$checklist)
mon_s

#Multiply each no. of checklists of each month for every species in the sp_mont
#dataframe with the proportion of checklist calculated in the previous step to
#account for the effort

#Transpose
mon_s <- transpose(mon_s, keep.names = "month", make.names ="month")
mon_s
remove(mon_s2)
str(sp_mont)
colnames(sp_mont)[1] <- "Common name"
str(mon_s)

#Cross-multiply
?mapply
mult <- mapply("*", mon_s[-1], sp_mont[-1])
#The [-1] is to remove the first columns which are non-numeric/characters
#Add back the first column from a sp_mo:
mult <- as.data.frame(cbind(sp_mo$Month, mult))
class(mult)
colnames(mult)[1] <- "Common Name"
head(mult)
str(mult)
ncol(mult)
#The mapply function has turned the numeric columns to character. So, it has to
# converted back to numeric
mult <- mult %>% mutate_at(2:ncol(mult), as.numeric)

#The sapply() function is for selecting only numeric columns.

#z-standardise so that data in the dataframe is more easier to compare using math
#For this mean and standard deviation is to be found for the entire dataframe
#instead of column-wise as the month-wise data has been standardised already by
#multiplying the proportion of checklists per month. This will allow for inter-month
#comparisons.
#Calculate the mean of the mult dataframe (can be done only after converting to
# a matrix since functions for means of dataframes is defunct)
mult.mean <- mean(as.matrix(mult[-1]))
#Length of 'center' must equal the number of columns of the dataframe. So, repeat
# it twelve times
mult.mean <- rep(mult.mean,12)
mult.mean
# [1] 1.522564 1.522564 1.522564 1.522564 1.522564 1.522564 1.522564 1.522564 1.522564 1.522564 1.522564
# [12] 1.522564
#Calculate the standard deviation:
mult.sd <- sd(as.matrix(mult[-1]))
mult.sd <- rep (mult.sd,12)
mult.sd
# [1] 3.592953 3.592953 3.592953 3.592953 3.592953 3.592953 3.592953 3.592953 3.592953 3.592953 3.592953
# [12] 3.592953

multsca <- scale(mult[, sapply(mult, is.numeric)], center = mult.mean,
                 scale = mult.sd) #OR

# multsca <- scale(mult[, sapply(mult, is.numeric)], center = FALSE) #does not center at zero
View(multsca)
class(multsca)
mean(multsca)
# [1] 3.026004e-17
min(multsca)
# [1] -0.4467075
max(multsca)
# [1] 8.25511
median(multsca)
# [1] -0.4096626
sd(multsca)
# [1] 1

#Add back the first column from a sp_mo and name it:
multsca <- as.data.frame(cbind(sp_mo$Month, multsca))
colnames(multsca)[1] <- "Common name"
max(multsca$January)
min(multsca$January)

max(mult[-1]) - 0.98*max(mult[-1])

#The minimum here is 0.5101347 (?) Standard Deviation times lower than than mean (0)

#>Revisit the definition for winter migrant. Winter migrants are observed in good
#>amounts in at least three months, over the range of October-March ~80% of the
#>years (9/11 years, since there is not much data from 2011-2013). Here, "good
#> amount can be described as being

#Create tables for each day for normal years and leap years:

#For both types of years:
# ebd_in_poly$observation_date %>% [what was this for?]

doy <- cbind(ebd_in_poly$common_name, yday(ebd_in_poly$observation_date), month_ebd,
             year_ebd)
colnames(doy) <- cbind("common_names", "date_of_day", "month","year")
view(doy)
class(doy)
str(doy)
#See that year is character class and not numeric class as is required. Convert:
doy$year <- unlist(doy$year)
doy$year <- as.numeric(doy$year)
str(doy)

#Leap years are divisible by four while non-leap/normal years are not. For example,
#2008 is a leap year whereas 2010 is not. This can be used for filtering:

#Normal years:
normal <- doy[!(doy$year %% 4 == 0), ]
normal  <- normal[,1:2] %>%
            table () %>%
            as.data.frame.matrix()
normal

normal <- normal %>% rownames_to_column("common_name")

#This doesn't have the complete species list as some species were only sighted in the
#leap years. So, do this to add back the entire list from the "species" dataframe.
#First, change the name of the columns of "species" to match "normal"

# colnames(species) <- c("common_name", "checklists")
species <- species %>% rename("common_name" = "Common name",
                    "checklists" = "No. of checklists in which the species appear")
# Find the common columns between the dataframes
common_cols <- intersect(names(normal), names(species))

# Use the anti_join function from dplyr to find the rows that are present in one
#dataframe but not the other
missing_rows_normal <- anti_join(species, normal, by = common_cols)

# combine original dataframes with missing rows
normal <- bind_rows(normal, missing_rows_normal)
remove(common_cols, missing_rows_normal)

#Remove the column "checklists" (which came from "species"):
normal <- normal %>% select(-checklists)

#Rearrange alphabetically by common_name:
normal <- normal %>% arrange(normal$common_name)

# There should be a column for every day. Some days may be missing since eBirding
# was not done on those days. Add these columns.
#Create the column headings:
missing_cols <- paste0(seq(1, 366))
# Find names of missing columns:
missing <- setdiff(missing_cols, names(normal))
missing
# [1] "16"  "61"  "85"  "93"  "101" "108" "114" "115" "116" "118" "122" "126" "130" "131" "134" "136"
# [17] "140" "142" "146" "150" "160" "163" "164" "165" "166" "167" "169" "170" "171" "177" "178" "181"
# [33] "184" "188" "190" "191" "193" "198" "199" "205" "212" "222" "229" "251" "284" "295" "307" "327"
# [49] "366"
# Add those columns, filled with 'NA's
normal[missing] <- NA
class(normal)
#Rearrange columns chronologically:
normal <- normal[missing_cols]
remove(missing_cols,missing)
#Add back the common_name column:
normal <- cbind(species$common_name, normal)
class(normal)
colnames(normal)[1] <- "common_name"

#Shift the columns to the right at the column name 1+31+28+1 = 61st column
#or column titled "60" (to account for leap year when adding data of leaps years)

# Split the dataframe into the portion behind February 29th ("60") and after 29th
# Then take the empty the empty 367th column in "normal" and add them in between.
new_cols1 <- normal[, setdiff(names(normal), 60:367)]
new_cols2 <- normal[, setdiff(names(normal[2:366]), 1:59)]
normal <- cbind(new_cols1, normal[,367], new_cols2)
str(normal)
remove(new_cols1,new_cols2)

# normal2 <- data.table(normal)
# remove(normal2)
#remove(new_cols)

#Rename the column names:
# Create a new vector with the date numbers 1 to 366
new_names <- rbind(paste0(0:366))
normal <- setNames(normal, new_names)
#Add back the common_name column:
colnames(normal)[1] <- "common_name"
class(normal)

# remove(normal2,normal3)

#Leap years:
leap <- doy[(doy$year %% 4 == 0), ]
leap  <- leap[,1:2] %>%
  table () %>%
  as.data.frame.matrix()
leap

leap <- leap %>% rownames_to_column("common_name")

#This doesn't have the complete species list as several species were only sighted in the
#normal years. So, do this to add back the entire list:

# Find the common columns between the dataframes
common_cols <- intersect(names(leap), names(species))

# Use the anti_join function from dplyr to find the rows that are present in one
#dataframe but not the other
missing_rows_leap <- anti_join(species, leap, by = common_cols)

# combine original dataframes with missing rows
leap <- bind_rows(leap, missing_rows_leap)
remove(common_cols, missing_rows_leap)

#Remove the column "checklists" (which came from "species"):
leap <- leap %>% select(-checklists)

#Rearrange alphabetically by common_name:
leap <- leap %>% arrange(leap$common_name)

# There should be a column for every day. Some days may be missing since eBirding
# was not done on those days. Add these columns.
#Create the column headings:
missing_cols <- paste0(seq(1, 366))
# Find names of missing columns:
missing <- setdiff(missing_cols, names(leap))
# Add those columns, filled with 'NA's
leap[missing] <- NA
#Rearrange columns chronologically:
leap <- leap[missing_cols]
remove(missing_cols,missing)
#Add back the common_name column:
leap <- cbind(species$common_name, leap)
colnames(leap)[1] <- "common_name"
str(leap)
str(normal)

#Add the observations in leap and normal years

# Replace NAs of both normal and leap years with 0s
normal2 <- normal %>% mutate_all(~replace(., is.na(.), 0))
leap2 <- leap %>% mutate_all(~replace(., is.na(.), 0))
# #Ignore the warning which comes from the first column containing species names:
# Warning message:
#   There was 1 warning in `mutate()`.
# ℹ In argument: `common_name = (structure(function (..., .x = ..1, .y = ..2, . = ..1) ...`.
# Caused by warning in `[<-.factor`:
#   ! invalid factor level, NA generated
combined <- mapply("+", normal2[-1], leap2[-1])
#The [-1] is to remove the first columns which are non-numeric/characters
#Add back the first column from a sp_mo:
combined <- as.data.frame(cbind(sp_mo$Month, combined))
class(combined)
colnames(combined)[1] <- "Common Name"
view(combined)
remove(leap2,normal2)
str(combined)
#The mapply function has turned the numeric columns to character. So, it has to
# converted back to numeric
combined <- combined %>% mutate_at(2:ncol(combined), as.numeric)
str(combined)


##Worked by do not use - may be more memory intensive##

#Create a table for day of the year:
doy <- cbind(ebd_in_poly$common_name, yday(ebd_in_poly$observation_date), month_ebd)
class(doy)
colnames(doy) <- cbind("common_names", "date_of_day", "month")

for (i in month.name) {
                        placeholder  <-   doy %>%
                        filter(month %in% paste0(i)) %>%
                        as.data.frame()
                        assign(paste0(i), placeholder)
                        }
remove(i)

whole_yr <- as.data.frame.matrix(table(doy[-3]))
whole_yr

rm(whole_yr)

jan <- as.data.frame.matrix(table(January[-3]))
jan
view(jan)

remove(January, February, March, April, May, June, July, August, September,
       October, November, December, jan)

#####

# max(mult[-1])
# # 30.9443
# min(mult[-1])
# # 0

View(sp_mont)



#Greater than 2 in mult for the species to be appearing by something other than
#chance?

#Look at known migratory species to understand the patterns:
#"Common Sandpiper
combined[65, ]

ncol(combined)

#Let's first create a df with the dates from April to September removed ("dry seasons"):
dry <- combined[, -c(1,93:275)]
head(dry)
#...and a df with only April to September ("wet season"):
wet <- combined[, c(93:275)]
head(wet)

library(purrr)
#For dry season:
#Replicate and add the dry df to itself so that further steps can happen:
dry2 <- cbind(dry,dry)
#Rename the column names since the mutate fn can't transform a data frame with
#duplicate names in a later step:
colnames(dry2) <-cbind(1:ncol(dry2))

#Creates individual dataframes for 90 columns sums for each species:
for (i in 1:ncol(dry)) {placeholder <- data.frame(rowSums(dry2[,i:(i+89)]))
                        assign(paste0("sum",i), placeholder)}

#For removing the individual sum dataframes later:
for (i in 1:ncol(dry)){placeholder[i] <- cbind(paste0("sum",i,","))
                       assign("sums", placeholder)}

#For removing the individual sum dataframes later:
for (i in 1:ncol(dry)){placeholder[i] <- cbind(paste0(i,"sum",","))
                      assign("sums", placeholder)}

sums

# remove("1sum",  "2sum",  "3sum",  "4sum",  "5sum",  "6sum",  "7sum",  "8sum",  "9sum",  "10sum",
#        "11sum", "12sum", "13sum", "14sum", "15sum", "16sum", "17sum", "18sum", "19sum", "20sum",
#        "21sum", "22sum", "23sum", "24sum", "25sum", "26sum", "27sum", "28sum", "29sum", "30sum",
#        "31sum", "32sum", "33sum", "34sum", "35sum", "36sum", "37sum", "38sum", "39sum", "40sum",
#        "41sum", "42sum", "43sum", "44sum", "45sum", "46sum", "47sum", "48sum", "49sum", "50sum",
#        "51sum", "52sum", "53sum", "54sum", "55sum", "56sum", "57sum", "58sum", "59sum", "60sum",
#        "61sum", "62sum", "63sum", "64sum", "65sum", "66sum", "67sum", "68sum", "69sum", "70sum",
#        "71sum", "72sum", "73sum", "74sum", "75sum", "76sum", "77sum", "78sum", "79sum", "80sum",
#        "81sum", "82sum", "83sum", "84sum", "85sum", "86sum", "87sum", "88sum", "89sum", "90sum",
#        "91sum", "92sum", "93sum", "94sum", "95sum", "96sum", "97sum", "98sum", "99sum", "100sum",
#        "101sum","102sum","103sum","104sum","105sum","106sum","107sum","108sum","109sum","110sum",
#        "111sum","112sum","113sum","114sum","115sum","116sum","117sum","118sum","119sum","120sum",
#        "121sum","122sum","123sum","124sum","125sum","126sum","127sum","128sum","129sum","130sum",
#        "131sum","132sum","133sum","134sum","135sum","136sum","137sum","138sum","139sum","140sum",
#        "141sum","142sum","143sum","144sum","145sum","146sum","147sum","148sum","149sum","150sum",
#        "151sum","152sum","153sum","154sum","155sum","156sum","157sum","158sum","159sum","160sum",
#        "161sum","162sum","163sum","164sum","165sum","166sum","167sum","168sum","169sum","170sum",
#        "171sum","172sum","173sum","174sum","175sum","176sum","177sum","178sum","179sum","180sum",
#        "181sum","182sum","183sum")

# rm("sum001",  "sum002",  "sum003",  "sum004",  "sum005",  "sum006",  "sum007",  "sum008",  "sum009",  "sum0010",
#    "sum0011", "sum0012", "sum0013", "sum0014", "sum0015", "sum0016", "sum0017", "sum0018", "sum0019", "sum0020",
#    "sum0021", "sum0022", "sum0023", "sum0024", "sum0025", "sum0026", "sum0027", "sum0028", "sum0029", "sum0030",
#    "sum0031", "sum0032", "sum0033", "sum0034", "sum0035", "sum0036", "sum0037", "sum0038", "sum0039", "sum0040",
#    "sum0041", "sum0042", "sum0043", "sum0044", "sum0045", "sum0046", "sum0047", "sum0048", "sum0049", "sum0050",
#    "sum0051", "sum0052", "sum0053", "sum0054", "sum0055", "sum0056", "sum0057", "sum0058", "sum0059", "sum0060",
#    "sum0061", "sum0062", "sum0063", "sum0064", "sum0065", "sum0066", "sum0067", "sum0068", "sum0069", "sum0070",
#    "sum0071", "sum0072", "sum0073", "sum0074", "sum0075", "sum0076", "sum0077", "sum0078", "sum0079", "sum0080",
#    "sum0081", "sum0082", "sum0083", "sum0084", "sum0085", "sum0086", "sum0087", "sum0088", "sum0089", "sum0090",
#    "sum0091", "sum0092", "sum0093", "sum0094", "sum0095", "sum0096", "sum0097", "sum0098", "sum0099", "sum00100",
#    "sum00101","sum00102","sum00103","sum00104","sum00105","sum00106","sum00107","sum00108","sum00109","sum00110",
#    "sum00111","sum00112","sum00113","sum00114","sum00115","sum00116","sum00117","sum00118","sum00119","sum00120",
#    "sum00121","sum00122","sum00123","sum00124","sum00125","sum00126","sum00127","sum00128","sum00129","sum00130",
#    "sum00131","sum00132","sum00133","sum00134","sum00135","sum00136","sum00137","sum00138","sum00139","sum00140",
#    "sum00141","sum00142","sum00143","sum00144","sum00145","sum00146","sum00147","sum00148","sum00149","sum00150",
#    "sum00151","sum00152","sum00153","sum00154","sum00155","sum00156","sum00157","sum00158","sum00159","sum00160",
#    "sum00161","sum00162","sum00163","sum00164","sum00165","sum00166","sum00167","sum00168","sum00169","sum00170",
#    "sum00171","sum00172","sum00173","sum00174","sum00175","sum00176","sum00177","sum00178","sum00179","sum00180",
#    "sum00181","sum00182","sum00183")

#Convert the dataframe names to numeric values using as.numeric to avoid lexicographic
#sorting:
numeric_names <- sapply(paste0("sum", 1:183), function(x) as.numeric(gsub("sum", "", x)))
#Sort the numeric values:
sorted_indices <- order(numeric_names)
#Use the sorted indices to reorder the dataframes:
ordered_dataframes <- mget(paste0("sum", sorted_indices))
head(ordered_dataframes)
remove(numeric_names)

a <- data.frame(unlist(cbind(ordered_dataframes)))
colnames(a) <- "first"
remove(ordered_dataframes)

rm(a)

head(a$first)
df <- matrix(unlist(strsplit(as.character(a$first), " ")), ncol = 237, byrow = TRUE)
ncol(df)
#The columns are species
nrow(df)
#The rows are 90 day sums
#Transpose
df <-data.frame(t(df))

#Does the same thing, but with more memory requirement and time:
# for (i in 1:ncol(dry)){placeholder <- rbind(unlist(df_list))
#                         assign("sumsa", placeholder)}
# remove(sumsa)

# ...does the same thing, but with more amount of code:
# get all variable names
# all_nms <- unique(unlist(lapply(df_list, names)))
#
# # put em all together
# a <- do.call(rbind,
#         lapply(df_list,
#                function(x) data.frame(c(x, sapply(setdiff(all_nms, names(x)),
#                                                   function(y) NA)))))

remove(sums)

rm("sum1",  "sum2",  "sum3",  "sum4",  "sum5",  "sum6",  "sum7",  "sum8",  "sum9",  "sum10",
 "sum11", "sum12", "sum13", "sum14", "sum15", "sum16", "sum17", "sum18", "sum19", "sum20",
  "sum21", "sum22", "sum23", "sum24", "sum25", "sum26", "sum27", "sum28", "sum29", "sum30",
 "sum31", "sum32", "sum33", "sum34", "sum35", "sum36", "sum37", "sum38", "sum39", "sum40",
 "sum41", "sum42", "sum43", "sum44", "sum45", "sum46", "sum47", "sum48", "sum49", "sum50",
 "sum51", "sum52", "sum53", "sum54", "sum55", "sum56", "sum57", "sum58", "sum59", "sum60",
 "sum61", "sum62", "sum63", "sum64", "sum65", "sum66", "sum67", "sum68", "sum69", "sum70",
 "sum71", "sum72", "sum73", "sum74", "sum75", "sum76", "sum77", "sum78", "sum79", "sum80",
 "sum81", "sum82", "sum83", "sum84", "sum85", "sum86", "sum87", "sum88", "sum89", "sum90",
 "sum91", "sum92", "sum93", "sum94", "sum95", "sum96", "sum97", "sum98", "sum99", "sum100",
 "sum101","sum102","sum103","sum104","sum105","sum106","sum107","sum108","sum109","sum110",
 "sum111","sum112","sum113","sum114","sum115","sum116","sum117","sum118","sum119","sum120",
 "sum121","sum122","sum123","sum124","sum125","sum126","sum127","sum128","sum129","sum130",
 "sum131","sum132","sum133","sum134","sum135","sum136","sum137","sum138","sum139","sum140",
 "sum141","sum142","sum143","sum144","sum145","sum146","sum147","sum148","sum149","sum150",
 "sum151","sum152","sum153","sum154","sum155","sum156","sum157","sum158","sum159","sum160",
 "sum161","sum162","sum163","sum164","sum165","sum166","sum167","sum168","sum169","sum170",
 "sum171","sum172","sum173","sum174","sum175","sum176","sum177","sum178","sum179","sum180",
 "sum181","sum182","sum183")

#For wet season:
#Replicate and add the dry df to itself so that further steps can happen:
wet2 <- cbind(wet,wet)
#Rename the column names since the mutate fn can't transform a data frame with
#duplicate names in a later step:
colnames(wet2) <-cbind(1:ncol(wet2))

#Creates individual dataframes for 90 columns sums for each species:
for (i in 1:ncol(wet)) {placeholder <- data.frame(rowSums(wet2[,i:(i+89)]))
                        assign(paste0("sum",i), placeholder)}

rm(wet,wet2, placeholder)
rm(dry,dry2, new_names)

#Use the sorted indices to reorder the dataframes:
ordered_dataframes <- mget(paste0("sum", sorted_indices))
head(ordered_dataframes)
remove(numeric_names,sorted_indices)

b <- data.frame(unlist(cbind(ordered_dataframes)))
colnames(b) <- "first"
remove(ordered_dataframes)

rm(b)

rm("sum1",  "sum2",  "sum3",  "sum4",  "sum5",  "sum6",  "sum7",  "sum8",  "sum9",  "sum10",
   "sum11", "sum12", "sum13", "sum14", "sum15", "sum16", "sum17", "sum18", "sum19", "sum20",
   "sum21", "sum22", "sum23", "sum24", "sum25", "sum26", "sum27", "sum28", "sum29", "sum30",
   "sum31", "sum32", "sum33", "sum34", "sum35", "sum36", "sum37", "sum38", "sum39", "sum40",
   "sum41", "sum42", "sum43", "sum44", "sum45", "sum46", "sum47", "sum48", "sum49", "sum50",
   "sum51", "sum52", "sum53", "sum54", "sum55", "sum56", "sum57", "sum58", "sum59", "sum60",
   "sum61", "sum62", "sum63", "sum64", "sum65", "sum66", "sum67", "sum68", "sum69", "sum70",
   "sum71", "sum72", "sum73", "sum74", "sum75", "sum76", "sum77", "sum78", "sum79", "sum80",
   "sum81", "sum82", "sum83", "sum84", "sum85", "sum86", "sum87", "sum88", "sum89", "sum90",
   "sum91", "sum92", "sum93", "sum94", "sum95", "sum96", "sum97", "sum98", "sum99", "sum100",
   "sum101","sum102","sum103","sum104","sum105","sum106","sum107","sum108","sum109","sum110",
   "sum111","sum112","sum113","sum114","sum115","sum116","sum117","sum118","sum119","sum120",
   "sum121","sum122","sum123","sum124","sum125","sum126","sum127","sum128","sum129","sum130",
   "sum131","sum132","sum133","sum134","sum135","sum136","sum137","sum138","sum139","sum140",
   "sum141","sum142","sum143","sum144","sum145","sum146","sum147","sum148","sum149","sum150",
   "sum151","sum152","sum153","sum154","sum155","sum156","sum157","sum158","sum159","sum160",
   "sum161","sum162","sum163","sum164","sum165","sum166","sum167","sum168","sum169","sum170",
   "sum171","sum172","sum173","sum174","sum175","sum176","sum177","sum178","sum179","sum180",
   "sum181","sum182","sum183")

head(b$first)
df2 <- matrix(unlist(strsplit(as.character(b$first), " ")), ncol = 236, byrow = TRUE)
ncol(df2)
#The columns are species
nrow(df2)
#The rows are 90 day sums
#Transpose
df2 <-data.frame(t(df2))


combined2 <- combined %>%
  mutate(migr_stat = case_when(
    rowSums(select(combined[,2:92],combined[,276-367]) != 0) <8 ~ "Winter")
  )
,
col1 > 0 & col3 > 0 ~ "Col1 and Col3 positive",
col2 > 0 & col3 > 0 ~ "Both Col2 and Col3 positive",
TRUE ~ "None positive"
))

combined2 <- combined %>%
  mutate(migr_stat = case_when(
    rowSums(combined[,1:91] & combined[,275:366] != 0)  0 & col2 > 0 ~ "Both positive",
    col1 > 0 & col3 > 0 ~ "Col1 and Col3 positive",
    col2 > 0 & col3 > 0 ~ "Both Col2 and Col3 positive",
    TRUE ~ "None positive"
  ))

combined2 <- combined %>%
  mutate(migratory_status = case_when(
    rowSums(sp_yr[] != 0) > 0 & col2 > 0 ~ "Both positive",
    col1 > 0 & col3 > 0 ~ "Col1 and Col3 positive",
    col2 > 0 & col3 > 0 ~ "Both Col2 and Col3 positive",
    TRUE ~ "None positive"
  ))

#####Relative abundances of species####

database <- read.csv("filtered_merged.txt",sep="\t",quote="")
#OR
database <- read.table("filtered_merged.txt", sep="\t", fill = TRUE,
           quote = "", header=TRUE)
#read.csv() is a wrapper around the more general read.table() function
class(zf_filtered)
#It should say "data.frame" in both the cases
str(zf_filtered)

rm(database)

# Make sure to add 'quote=""' i.e you need to disable quoting. Otherwise it won't
#read the entire file and give the  following warning: "Warning message: In scan(file
#= file, what = what, sep = sep, quote = quote, dec = dec,  : EOF within quoted string"
#And also make sure that fill = TRUE is added when using read.table. Otherwise
#this error will be present: "Error in scan(file = file, what = what, sep = sep,
#quote = quote, dec = dec,  : line 301741 did not have 43 elements"

# remove the letter "X" from the column names:
database <- database %>%
  setNames(gsub("X", "", names(database)))

database <- database %>%
  setNames(gsub(".", "", names(database)))


###Ignore the above steps - they are time-consuming

#Instead, filter the zf_filtered to remove many unnecessary columns and filter out
#observations with observation_count as NA

#Load library tidyr for the function replace_na
library(tidyr)

database <- zf_filtered %>%
  dplyr::select(sampling_event_identifier, observation_date, time_observations_started,
                duration_minutes, effort_distance_km, group_identifier, scientific_name,
                observation_count, effort_hours, hours_of_day, year, day_of_year) %>%
  tidyr::replace_na(list(observation_count=0))

View(database)

#The common names are missing. So, we should add a column containing the common names
#to the database
database$common_name <-
  ebd_in_poly$common_name[match(database$scientific_name, ebd_in_poly$scientific_name)]

#Since 2011, 2012, and 2013 had too few checklists for any proper analyses
#(5, 10, 11 checklists respectively), we can remove them from the analyses:

database <- database %>%
            dplyr::filter(between(observation_date, as.Date('2013-12-31'), as.Date('2025-01-01')))

#Add the month of the year as a column:
database <- database %>%
  mutate(month=month(observation_date, label=TRUE)) %>%
  mutate(month=as.character(as.factor(month)))

#Create a dataframe containing the common names and scientific names of all the species
#in the eBird data:
species_list <- data.frame(cbind(unique(database$common_name)),unique(database$scientific_name))
colnames(species_list) <- c("common_name", "scientific_name")
is.data.frame(species_list)
str(species_list)

#Create RDS files for each species to feed to the glm models:

#First create directory:
if(!dir.exists("relative_abundance")) {
  dir.create("relative_abundance")
}

if(!dir.exists("relative_abundance/data")) {
  dir.create("relative_abundance/data")
}

#The following takes every common name from the species_list and plugs it in
# the arguments below.
for (i in species_list$common_name) {
  data_for_analyses <- database %>%
    #Copy-pastes the common names from species_list and filters the database to only that species:
    filter(common_name %in% paste0(i))

    #Then sort the months chronologically (it is sorted alphabetically by default):
    data_for_analyses <-  sort.month(data_for_analyses$month, data_for_analyses)

    # remove the letter "X" from the column names (likely an artifact from the "sort.month"
    # function)
    data_for_analyses <- data_for_analyses %>%
      setNames(gsub("X", "", names(data_for_analyses)))

    #save as RDS
    saveRDS(data_for_analyses, file=paste0("relative_abundance/data/",i,".RDS"))
}

rm(species_list)
###MONTHWISE RELATIVE ABUNDANCE####
#The following is the function that runs the model by each month and summarizes the data
#observations for that month

# Load required libraries
library(dplyr)
if (!require("broom")) install.packages("broom")
library(broom)

#Scenario 1: Effort duration - 60 minutes and 1 kilometer

# Function to process a single species' data
process_species <- function(species_file) {
  # Extract common name from filename
  common_name <- gsub("\\.RDS$", "", species_file)

  message(paste0("Processing species: ", common_name))

  # Read in bird data
  analyses_data <- readRDS(file.path("relative_abundance/data", species_file))

  # Function to run model for a specific month
  run_model_by_month_function <- function(month_of_year) {
    message(paste0("Analyzing ", common_name, " - month ", month_of_year))

    dat_for_model <- analyses_data %>%
      dplyr::filter(month == month_of_year) %>%
      tibble::rownames_to_column(var = "rowID") %>%
      mutate(group_identifier.2 = case_when(
        is.na(group_identifier) == TRUE ~ rowID,
        is.na(group_identifier) == FALSE ~ group_identifier
      )) %>%
      distinct(group_identifier.2, .keep_all = TRUE)

    glm_mod <- glm(observation_count ~ duration_minutes + effort_distance_km,
                   family = "poisson",
                   data = dat_for_model,
                   maxit = 100)

    pd <- data.frame(duration_minutes = 60, effort_distance_km = 1)

    # Calculate mean and its confidence intervals
    mean_abundance <- mean(dat_for_model$observation_count)
    n <- length(dat_for_model$observation_count)
    sd_abundance <- sd(dat_for_model$observation_count)
    se_mean <- sd_abundance / sqrt(n)

    # # For 95% confidence intervals of mean_of_abundance
    # ci_lower <- mean_abundance - 1.96 * se_mean
    # ci_upper <- mean_abundance + 1.96 * se_mean

    # Bootstrapping for CI calculations
    boot_ci <- function(x, n_boot = 1000) {
      boot_means <- replicate(n_boot, mean(sample(x, replace = TRUE)))
      quantile(boot_means, c(0.025, 0.975))
    }

    answer <- as.data.frame(broom::augment(x = glm_mod, newdata = pd,
                                           type.predict = "response", se_fit = TRUE)) %>%
      rename(model_fit = .fitted) %>%
      rename(model_se = .se.fit) %>%
      mutate(
        # Model-based CI (for predicted count under standardized effort)
        #For CIs to non-negative by by setting lower CI to 0 if negative
        model_fit_ci_lower = pmax((model_fit - 1.96 * model_se),0),
        model_fit_ci_upper = pmax((model_fit + 1.96 * model_se),0)) %>%
      mutate(common_name = common_name) %>%
      mutate(scientific_name = dat_for_model$scientific_name[1]) %>%
      mutate(month = month_of_year) %>%
      mutate(sum_of_abundance = sum(dat_for_model$observation_count)) %>%
      mutate(sd_of_abundance = sd(dat_for_model$observation_count)) %>%
      mutate(se_of_mean_abundance = se_mean) %>%
      mutate(min_of_abundance = min(dat_for_model$observation_count)) %>%
      mutate(mean_of_abundance = mean(dat_for_model$observation_count)) %>%
      mutate(
        ci = list(boot_ci(dat_for_model$observation_count)),
        mean_abundance_ci_lower = ci[[1]][1],
        mean_abundance_ci_upper = ci[[1]][2]
      ) %>%
      select(-ci) %>%
      mutate(max_of_abundance = max(dat_for_model$observation_count)) %>%
      mutate(median_of_abundance = median(dat_for_model$observation_count)) %>%
      mutate(total_effort_time = sum(dat_for_model$duration_minutes, na.rm = TRUE)) %>%
      mutate(total_effort_distance = sum(dat_for_model$effort_distance_km, na.rm = TRUE)) %>%
      mutate(mean_effort_time = mean(dat_for_model$duration_minutes, na.rm = TRUE)) %>%
      mutate(mean_effort_distance = mean(dat_for_model$effort_distance_km, na.rm = TRUE)) %>%
      mutate(number_obs_in_model = nrow(dat_for_model)) %>%
      mutate(model_converged = glm_mod$converged)

    return(answer)
  }

  # Get unique months for this species
  months_available <- unique(analyses_data$month)

  # Run model for each month
  results_list_by_month <- lapply(months_available, run_model_by_month_function)

  # Combine all months' results
  results <- bind_rows(results_list_by_month)

  return(results)
}

# Main processing loop
# Get list of all RDS files in input directory
input_dir <- "relative_abundance/data"
output_dir <- "relative_abundance/monthwise"

# Create output directory if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Get list of species files
species_files <- list.files(input_dir, pattern = "\\.RDS$", full.names = FALSE)

# Process each species file
for (species_file in species_files) {
  # Process the species
  species_results <- process_species(species_file)

  # Create output filename (replace spaces with underscores)
  output_file <- gsub(" ", "_", gsub("\\.RDS$", "", species_file))
  output_path <- file.path(output_dir, paste0(output_file, ".RDS"))

  # Save results
  saveRDS(species_results, file = output_path)
  message(paste0("Saved results for ", gsub("\\.RDS$", "", species_file), " to ", output_path))
}

message("All species processed successfully!")

rm(results)

#Scenario 2: Effort duration - 120 minutes and 3 kilometers

# Function to process a single species' data
process_species <- function(species_file) {
  # Extract common name from filename
  common_name <- gsub("\\.RDS$", "", species_file)

  message(paste0("Processing species: ", common_name))

  # Read in bird data
  analyses_data <- readRDS(file.path("relative_abundance/data", species_file))

  # Function to run model for a specific month
  run_model_by_month_function <- function(month_of_year) {
    message(paste0("Analyzing ", common_name, " - month ", month_of_year))

    dat_for_model <- analyses_data %>%
      dplyr::filter(month == month_of_year) %>%
      tibble::rownames_to_column(var = "rowID") %>%
      mutate(group_identifier.2 = case_when(
        is.na(group_identifier) == TRUE ~ rowID,
        is.na(group_identifier) == FALSE ~ group_identifier
      )) %>%
      distinct(group_identifier.2, .keep_all = TRUE)

    glm_mod <- glm(observation_count ~ duration_minutes + effort_distance_km,
                   family = "poisson",
                   data = dat_for_model,
                   maxit = 100)

    pd <- data.frame(duration_minutes = 120, effort_distance_km = 3)

    # Calculate mean and its confidence intervals
    mean_abundance <- mean(dat_for_model$observation_count)
    n <- length(dat_for_model$observation_count)
    sd_abundance <- sd(dat_for_model$observation_count)
    se_mean <- sd_abundance / sqrt(n)

    # # For 95% confidence intervals of mean_of_abundance
    # ci_lower <- mean_abundance - 1.96 * se_mean
    # ci_upper <- mean_abundance + 1.96 * se_mean

    # Bootstrapping for CI calculations
    boot_ci <- function(x, n_boot = 1000) {
      boot_means <- replicate(n_boot, mean(sample(x, replace = TRUE)))
      quantile(boot_means, c(0.025, 0.975))
    }

    answer <- as.data.frame(broom::augment(x = glm_mod, newdata = pd,
                                           type.predict = "response", se_fit = TRUE)) %>%
      rename(model_fit = .fitted) %>%
      rename(model_se = .se.fit) %>%
      mutate(
        # Model-based CI (for predicted count under standardized effort)
        #For CIs to non-negative by by setting lower CI to 0 if negative
        model_fit_ci_lower = pmax((model_fit - 1.96 * model_se),0),
        model_fit_ci_upper = pmax((model_fit + 1.96 * model_se),0)) %>%
      # mutate(
      #   # Replace normal approximation CIs with bootstrap CIs #Too slow
      #   model_fit_ci_lower = boot_cis[1],
      #   model_fit_ci_upper = boot_cis[2]) %>%
      mutate(common_name = common_name) %>%
      mutate(scientific_name = dat_for_model$scientific_name[1]) %>%
      mutate(month = month_of_year) %>%
      mutate(sum_of_abundance = sum(dat_for_model$observation_count)) %>%
      mutate(sd_of_abundance = sd(dat_for_model$observation_count)) %>%
      mutate(se_of_mean_abundance = se_mean) %>%
      mutate(min_of_abundance = min(dat_for_model$observation_count)) %>%
      mutate(mean_of_abundance = mean(dat_for_model$observation_count)) %>%
      # mutate(
      #   # Poisson-based 95% CI (exact) for avoiding negative CIs DID NOT WORK - 0.5 interval CIs
      #   mean_abundance_ci_lower = qpois(0.025, lambda = mean_of_abundance),
      #   mean_abundance_ci_upper = qpois(0.975, lambda = mean_of_abundance)) %>%
      mutate(
        ci = list(boot_ci(dat_for_model$observation_count)),
        mean_abundance_ci_lower = ci[[1]][1],
        mean_abundance_ci_upper = ci[[1]][2]
      ) %>%
      select(-ci) %>%
      mutate(max_of_abundance = max(dat_for_model$observation_count)) %>%
      mutate(median_of_abundance = median(dat_for_model$observation_count)) %>%
      mutate(total_effort_time = sum(dat_for_model$duration_minutes, na.rm = TRUE)) %>%
      mutate(total_effort_distance = sum(dat_for_model$effort_distance_km, na.rm = TRUE)) %>%
      mutate(mean_effort_time = mean(dat_for_model$duration_minutes, na.rm = TRUE)) %>%
      mutate(mean_effort_distance = mean(dat_for_model$effort_distance_km, na.rm = TRUE)) %>%
      mutate(number_obs_in_model = nrow(dat_for_model)) %>%
      mutate(model_converged = glm_mod$converged)

    return(answer)
  }

  # Get unique months for this species
  months_available <- unique(analyses_data$month)

  # Run model for each month
  results_list_by_month <- lapply(months_available, run_model_by_month_function)

  # Combine all months' results
  results <- bind_rows(results_list_by_month)

  return(results)
}

# Main processing loop
# Get list of all RDS files in input directory
input_dir <- "relative_abundance/data"
output_dir <- "relative_abundance/monthwise2"

# Create output directory if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Get list of species files
species_files <- list.files(input_dir, pattern = "\\.RDS$", full.names = FALSE)

# Process each species file
for (species_file in species_files) {
  # Process the species
  species_results <- process_species(species_file)

  # Create output filename (replace spaces with underscores)
  output_file <- gsub(" ", "_", gsub("\\.RDS$", "", species_file))
  output_path <- file.path(output_dir, paste0(output_file, ".RDS"))

  # Save results
  saveRDS(species_results, file = output_path)
  message(paste0("Saved results for ", gsub("\\.RDS$", "", species_file), " to ", output_path))
}

message("All species processed successfully!")

#Test example of Asian Green Bee-eater
agbe <- readRDS("relative_abundance/monthwise2/Black_Kite.RDS")

agbe_plot <- ggplot(agbe) +
  aes(x = factor(month, level = month.abb), y = model_fit) +
  geom_col(fill = "steelblue") +  # Use geom_col for pre-computed values
  geom_ribbon(aes(1:nrow(agbe),ymax=model_fit_ci_upper,ymin=model_fit_ci_lower),alpha=0.2) +
  geom_text(aes(label = round(model_fit, 3)),
            vjust = -0.5, colour = "black", size = 3) +
  labs(x = "Month", y = "Mean Relative Abundance",
       title = paste("Month-wise relative abundance for Asian Green-Bee-eater (2014-2024)")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + # Add space for labels
  theme_minimal() +
  theme(axis.text = element_text(colour = "black", size = rel(1))) +
  theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
  theme(axis.title.x = element_text(size = rel(1.2))) +
  theme(plot.title = element_text(size = rel(1.2), hjust = 0.5))

agbe_plot

pdf("agbe_plot.pdf", width = 20/2.5, height = 12/2.5,colormodel = "cmyk")
print(agbe_plot)
dev.off()

rm(agbe, agbe_plot)
rm(`Alpine_Swift`,`Ashy-crowned_Sparrow-Lark`,"Asian_Green_Bee-eater")

library(ggplot2)

rm(Results)
rm(`Oriental_Honey-buzzard`)

#Plotting monthwise abundance

#Scenario 1: When mean relative abundances are used directly:
# Function to create and save monthwise relative abundance plots for each species
plot_species_abundance <- function(species_results, species_name) {
  message(paste0("Preparing plot for ", species_name))
  # Create the plot
  p <- ggplot(species_results) +
    aes(x = factor(month, level = month.abb), y = mean_of_abundance) +
    geom_col(fill = "steelblue") +  # Use geom_col for pre-computed values
    # geom_ribbon(
    #   aes(x = factor(month, level = month.abb),  # Match your x-axis
    #       ymax = mean_abundance_ci_upper,
    #       ymin = mean_abundance_ci_lower),
    #   alpha = 0.2,
    #   fill = "steelblue") +  # Optional: match bar color
    geom_ribbon(aes(1:12,ymax=mean_abundance_ci_upper,
                          ymin=mean_abundance_ci_lower),alpha=0.2) +
    geom_text(aes(label = round(mean_of_abundance, 4)),
              vjust = -0.5, colour = "black", size = 3) +
    labs(x = "Month", y = "Mean relative abundance",
         title = paste("Month-wise relative abundance of", species_name, "(2014-2024)")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + # Add space for labels
    theme_minimal() +
      theme(axis.text = element_text(colour = "black", size = rel(1))) +
        theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
        theme(axis.title.x = element_text(size = rel(1.2))) +
        theme(plot.title = element_text(size = rel(1.2), hjust = 0.5))

      # Save the plot
      plot_filename <- paste0("relative_abundance/plots_monthwise/scenario_1/", gsub(" ", "_", species_name), ".pdf")
      # ggsave(plot_filename, plot = p, width = 10, height = 6, dpi = 300, colormodel = "cmyk")
      pdf(plot_filename, width = 20/2.5, height = 12/2.5, colormodel = "cmyk")
      print(p)
      dev.off()
}

message("All species plotted successfully!")

# Directory where your results are stored
results_dir <- "relative_abundance/monthwise"

# Create plots directory if it doesn't exist
if (!dir.exists("relative_abundance/plots_monthwise/scenario_1")) {
  dir.create("relative_abundance/plots_monthwise/scenario_1", recursive = TRUE)
}

# Get list of all result files
result_files <- list.files(results_dir, pattern = "\\.RDS$", full.names = TRUE)

# Create and save plots for each species
for (result_file in result_files) {
  # Read the results
  species_results <- readRDS(result_file)

  # Extract species name from filename
  species_name <- gsub("_", " ", gsub("\\.RDS$", "", basename(result_file)))

  # Create and save the plot
  plot_species_abundance(species_results, species_name)
}

#Ignore warning messages?:
# Warning messages:
# 1: glm.fit: fitted rates numerically 0 occurred
# 2: glm.fit: fitted rates numerically 0 occurred

# It occurs in the Poisson GLM when the model predicts zero counts
#(or extremely small values close to zero) for some observations. This is common
#in ecological count data with many zeros or when predictors perfectly separate outcomes.
# Why This Happens:
# 1. Perfect separation: Some combinations of predictors lead to only zero counts.
# 2. Overdispersion: Variance > mean (common in ecological data; consider Negative Binomial).
# 3. Extreme values: Predictors with very large/small values push predictions to zero.
# 4. Sparse data: Some months may have very few non-zero observations.

#May use this instead?
#
# if (require(MASS)) {
#   glm_mod <- tryCatch(
#     glm.nb(observation_count ~ duration_minutes + effort_distance_km,
#            data = dat_for_model),
#     error = function(e) {
#       message("Negative Binomial failed; falling back to Poisson.")
#       glm(observation_count ~ duration_minutes + effort_distance_km,
#           family = "poisson", data = dat_for_model, maxit = 100)
#     }
#   )
# } else {
#   glm_mod <- glm(observation_count ~ duration_minutes + effort_distance_km,
#                  family = "poisson", data = dat_for_model, maxit = 100)
# }

#Scenario 2: When model_fit relative abundances are used (for 60 min 1 km checklists):
# Function to create and save monthwise relative abundance plots for each species
plot_species_abundance <- function(species_results, species_name) {
  message(paste0("Preparing plot for ", species_name))
  # Create the plot
  p <- ggplot(species_results) +
    aes(x = factor(month, level = month.abb), y = model_fit) +
    geom_col(fill = "steelblue") +  # Use geom_col for pre-computed values
    geom_ribbon(aes(1:12,ymax=model_fit_ci_upper,
                    ymin=model_fit_ci_lower),alpha=0.2) +
    geom_text(aes(label = round(model_fit, 4)),
              vjust = -0.5, colour = "black", size = 3) +
    labs(x = "Month", y = "Mean relative abundance",
         title = paste("Month-wise relative abundance of", species_name, "(2014-2024)")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + # Add space for labels
    theme_minimal() +
    theme(axis.text = element_text(colour = "black", size = rel(1))) +
    theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1.2))) +
    theme(plot.title = element_text(size = rel(1.2), hjust = 0.5))

  # Save the plot
  plot_filename <- paste0("relative_abundance/plots/scenario_2/", gsub(" ", "_", species_name), ".pdf")
  # ggsave(plot_filename, plot = p, width = 10, height = 6, dpi = 300, colormodel = "cmyk")
  pdf(plot_filename, width = 20/2.5, height = 12/2.5, colormodel = "cmyk")
  print(p)
  dev.off()
}

message("All species plotted successfully!")

# Directory where your results are stored
results_dir <- "relative_abundance/monthwise"

# Create plots directory if it doesn't exist
if (!dir.exists("relative_abundance/plots/scenario_2")) {
  dir.create("relative_abundance/plots/scenario_2", recursive = TRUE)
}

# Get list of all result files
result_files <- list.files(results_dir, pattern = "\\.RDS$", full.names = TRUE)

# Create and save plots for each species
for (result_file in result_files) {
  # Read the results
  species_results <- readRDS(result_file)

  # Extract species name from filename
  species_name <- gsub("_", " ", gsub("\\.RDS$", "", basename(result_file)))

  # Create and save the plot
  plot_species_abundance(species_results, species_name)
}

#Scenario 3: When model_fit relative abundances are used (for 120 min 3 km checklists):
# Function to create and save monthwise relative abundance plots for each species
plot_species_abundance <- function(species_results, species_name) {
  message(paste0("Preparing plot for ", species_name))
  # Create the plot
  p <- ggplot(species_results) +
    aes(x = factor(month, level = month.abb), y = model_fit) +
    geom_col(fill = "steelblue") +  # Use geom_col for pre-computed values
    geom_ribbon(aes(1:12,ymax=model_fit_ci_upper,
                    ymin=model_fit_ci_lower),alpha=0.2) +
    geom_text(aes(label = round(model_fit, 4)),
              vjust = -0.5, colour = "black", size = 3) +
    labs(x = "Month", y = "Mean relative abundance",
         title = paste("Month-wise relative abundance of", species_name, "(2014-2024)")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + # Add space for labels
    theme_minimal() +
    theme(axis.text = element_text(colour = "black", size = rel(1))) +
    theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1.2))) +
    theme(plot.title = element_text(size = rel(1.2), hjust = 0.5))

  # Save the plot
  plot_filename <- paste0("relative_abundance/plots/scenario_3/", gsub(" ", "_", species_name), ".pdf")
  # ggsave(plot_filename, plot = p, width = 10, height = 6, dpi = 300, colormodel = "cmyk")
  pdf(plot_filename, width = 20/2.5, height = 12/2.5, colormodel = "cmyk")
  print(p)
  dev.off()
}

message("All species plotted successfully!")

# Directory where your results are stored
results_dir <- "relative_abundance/monthwise2"

# Create plots directory if it doesn't exist
if (!dir.exists("relative_abundance/plots/scenario_3")) {
  dir.create("relative_abundance/plots/scenario_3", recursive = TRUE)
}

# Get list of all result files
result_files <- list.files(results_dir, pattern = "\\.RDS$", full.names = TRUE)

# Create and save plots for each species
for (result_file in result_files) {
  # Read the results
  species_results <- readRDS(result_file)

  # Extract species name from filename
  species_name <- gsub("_", " ", gsub("\\.RDS$", "", basename(result_file)))

  # Create and save the plot
  plot_species_abundance(species_results, species_name)
}


###YEARWISE RELATIVE ABUNDANCE####
#The following is the function that runs the model by each year and summarizes the data
#observations for that year

#Scenario 1: Effort duration - 60 minutes and 1 kilometer

# Function to process a single species' data
process_species <- function(species_file) {
  # Extract common name from filename
  common_name <- gsub("\\.RDS$", "", species_file)

  message(paste0("Processing species: ", common_name))

  # Read in bird data
  analyses_data <- readRDS(file.path("relative_abundance/data", species_file))

  # Function to run model for a specific month
  run_model_by_year_function <- function(year_of_record) {
    message(paste0("Analyzing ", common_name, " - year ", year_of_record))

    dat_for_model <- analyses_data %>%
      dplyr::filter(year == year_of_record) %>%
      tibble::rownames_to_column(var = "rowID") %>%
      mutate(group_identifier.2 = case_when(
        is.na(group_identifier) == TRUE ~ rowID,
        is.na(group_identifier) == FALSE ~ group_identifier
      )) %>%
      distinct(group_identifier.2, .keep_all = TRUE)

    glm_mod <- glm(observation_count ~ duration_minutes + effort_distance_km,
                   family = "poisson",
                   data = dat_for_model,
                   maxit = 100)

    pd <- data.frame(duration_minutes = 60, effort_distance_km = 1)

    # Calculate mean and its confidence intervals
    mean_abundance <- mean(dat_for_model$observation_count)
    n <- length(dat_for_model$observation_count)
    sd_abundance <- sd(dat_for_model$observation_count)
    se_mean <- sd_abundance / sqrt(n)

    # Bootstrapping for CI calculations
    boot_ci <- function(x, n_boot = 1000) {
      boot_means <- replicate(n_boot, mean(sample(x, replace = TRUE)))
      quantile(boot_means, c(0.025, 0.975))
    }

    answer <- as.data.frame(broom::augment(x = glm_mod, newdata = pd,
                                           type.predict = "response", se_fit = TRUE)) %>%
      rename(model_fit = .fitted) %>%
      rename(model_se = .se.fit) %>%
      mutate(
        # Model-based CI (for predicted count under standardized effort)
        #For CIs to non-negative by by setting lower CI to 0 if negative
        model_fit_ci_lower = pmax((model_fit - 1.96 * model_se),0),
        model_fit_ci_upper = pmax((model_fit + 1.96 * model_se),0)) %>%
      mutate(common_name = common_name) %>%
      mutate(scientific_name = dat_for_model$scientific_name[1]) %>%
      mutate(year = year_of_record) %>%
      mutate(sum_of_abundance = sum(dat_for_model$observation_count)) %>%
      mutate(sd_of_abundance = sd(dat_for_model$observation_count)) %>%
      mutate(min_of_abundance = min(dat_for_model$observation_count)) %>%
      mutate(mean_of_abundance = mean(dat_for_model$observation_count)) %>%
      mutate(
        ci = list(boot_ci(dat_for_model$observation_count)),
        mean_abundance_ci_lower = ci[[1]][1],
        mean_abundance_ci_upper = ci[[1]][2]
      ) %>%
      select(-ci) %>%
      mutate(max_of_abundance = max(dat_for_model$observation_count)) %>%
      mutate(median_of_abundance = median(dat_for_model$observation_count)) %>%
      mutate(total_effort_time = sum(dat_for_model$duration_minutes, na.rm = TRUE)) %>%
      mutate(total_effort_distance = sum(dat_for_model$effort_distance_km, na.rm = TRUE)) %>%
      mutate(mean_effort_time = mean(dat_for_model$duration_minutes, na.rm = TRUE)) %>%
      mutate(mean_effort_distance = mean(dat_for_model$effort_distance_km, na.rm = TRUE)) %>%
      mutate(number_obs_in_model = nrow(dat_for_model)) %>%
      mutate(model_converged = glm_mod$converged)

    return(answer)
  }

  # Get unique months for this species
  years_available <- unique(analyses_data$year)

  # Run model for each month
  results_list_by_year <- lapply(years_available, run_model_by_year_function)

  # Combine all months' results
  results <- bind_rows(results_list_by_year)

  return(results)
}

# Main processing loop
# Get list of all RDS files in input directory
input_dir <- "relative_abundance/data"
output_dir <- "relative_abundance/yearwise"

# Create output directory if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Get list of species files
species_files <- list.files(input_dir, pattern = "\\.RDS$", full.names = FALSE)

# Process each species file
for (species_file in species_files) {
  # Process the species
  species_results <- process_species(species_file)

  # Create output filename (replace spaces with underscores)
  output_file <- gsub(" ", "_", gsub("\\.RDS$", "", species_file))
  output_path <- file.path(output_dir, paste0(output_file, ".RDS"))

  # Save results
  saveRDS(species_results, file = output_path)
  message(paste0("Saved results for ", gsub("\\.RDS$", "", species_file), " to ", output_path))
}

message("All species processed successfully!")

#Scenario 2: Effort duration - 120 minutes and 3 kilometers

# Function to process a single species' data
process_species <- function(species_file) {
  # Extract common name from filename
  common_name <- gsub("\\.RDS$", "", species_file)

  message(paste0("Processing species: ", common_name))

  # Read in bird data
  analyses_data <- readRDS(file.path("relative_abundance/data", species_file))

  # Function to run model for a specific month
  run_model_by_year_function <- function(year_of_record) {
    message(paste0("Analyzing ", common_name, " - year ", year_of_record))

    dat_for_model <- analyses_data %>%
      dplyr::filter(year == year_of_record) %>%
      tibble::rownames_to_column(var = "rowID") %>%
      mutate(group_identifier.2 = case_when(
        is.na(group_identifier) == TRUE ~ rowID,
        is.na(group_identifier) == FALSE ~ group_identifier
      )) %>%
      distinct(group_identifier.2, .keep_all = TRUE)

    glm_mod <- glm(observation_count ~ duration_minutes + effort_distance_km,
                   family = "poisson",
                   data = dat_for_model,
                   maxit = 100)

    pd <- data.frame(duration_minutes = 120, effort_distance_km = 3)

    # Calculate mean and its confidence intervals
    mean_abundance <- mean(dat_for_model$observation_count)
    n <- length(dat_for_model$observation_count)
    sd_abundance <- sd(dat_for_model$observation_count)
    se_mean <- sd_abundance / sqrt(n)

    # Bootstrapping for CI calculations
    boot_ci <- function(x, n_boot = 1000) {
      boot_means <- replicate(n_boot, mean(sample(x, replace = TRUE)))
      quantile(boot_means, c(0.025, 0.975))
    }

    answer <- as.data.frame(broom::augment(x = glm_mod, newdata = pd,
                                           type.predict = "response", se_fit = TRUE)) %>%
      rename(model_fit = .fitted) %>%
      rename(model_se = .se.fit) %>%
      mutate(
        # Model-based CI (for predicted count under standardized effort)
        #For CIs to non-negative by by setting lower CI to 0 if negative
        model_fit_ci_lower = pmax((model_fit - 1.96 * model_se),0),
        model_fit_ci_upper = pmax((model_fit + 1.96 * model_se),0)) %>%
      mutate(common_name = common_name) %>%
      mutate(scientific_name = dat_for_model$scientific_name[1]) %>%
      mutate(year = year_of_record) %>%
      mutate(sum_of_abundance = sum(dat_for_model$observation_count)) %>%
      mutate(sd_of_abundance = sd(dat_for_model$observation_count)) %>%
      mutate(min_of_abundance = min(dat_for_model$observation_count)) %>%
      mutate(mean_of_abundance = mean(dat_for_model$observation_count)) %>%
      mutate(
        ci = list(boot_ci(dat_for_model$observation_count)),
        mean_abundance_ci_lower = ci[[1]][1],
        mean_abundance_ci_upper = ci[[1]][2]
      ) %>%
      select(-ci) %>%
      mutate(max_of_abundance = max(dat_for_model$observation_count)) %>%
      mutate(median_of_abundance = median(dat_for_model$observation_count)) %>%
      mutate(total_effort_time = sum(dat_for_model$duration_minutes, na.rm = TRUE)) %>%
      mutate(total_effort_distance = sum(dat_for_model$effort_distance_km, na.rm = TRUE)) %>%
      mutate(mean_effort_time = mean(dat_for_model$duration_minutes, na.rm = TRUE)) %>%
      mutate(mean_effort_distance = mean(dat_for_model$effort_distance_km, na.rm = TRUE)) %>%
      mutate(number_obs_in_model = nrow(dat_for_model)) %>%
      mutate(model_converged = glm_mod$converged)

    return(answer)
  }

  # Get unique months for this species
  years_available <- unique(analyses_data$year)

  # Run model for each month
  results_list_by_year <- lapply(years_available, run_model_by_year_function)

  # Combine all months' results
  results <- bind_rows(results_list_by_year)

  return(results)
}

# Main processing loop
# Get list of all RDS files in input directory
input_dir <- "relative_abundance/data"
output_dir <- "relative_abundance/yearwise2"

# Create output directory if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Get list of species files
species_files <- list.files(input_dir, pattern = "\\.RDS$", full.names = FALSE)

# Process each species file
for (species_file in species_files) {
  # Process the species
  species_results <- process_species(species_file)

  # Create output filename (replace spaces with underscores)
  output_file <- gsub(" ", "_", gsub("\\.RDS$", "", species_file))
  output_path <- file.path(output_dir, paste0(output_file, ".RDS"))

  # Save results
  saveRDS(species_results, file = output_path)
  message(paste0("Saved results for ", gsub("\\.RDS$", "", species_file), " to ", output_path))
}

message("All species processed successfully!")

rm(`Eurasian_Coot`, `White_Wagtail`)
rm(glm_mod)
#Creating the plots for yearwise-relative abundance

# Function to create and save monthwise relative abundance plots for each species

#Scenario 1: mean_of_abundance

#Sort species_results first
plot_yearly_species_abundance <- function(species_results, species_name) {
  species_results <- species_results[order(species_results$year), ]
  # Create the plot
  p <- ggplot(species_results) +
    aes(x = as.factor(year), y = mean_of_abundance) +
    geom_col(fill = "lightgreen") +  # Use geom_col for pre-computed values
    geom_ribbon(aes(1:nrow(species_results),
                    ymax=mean_abundance_ci_upper,
                    ymin=mean_abundance_ci_lower),alpha=0.2) +
    geom_text(aes(label = round(mean_of_abundance, 4)),
              vjust = -0.5, colour = "black", size = 3) +
    labs(x = "Year", y = "Mean relative abundance",
         title = paste("Year-wise relative abundance of", species_name, "(2014-2024)")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + # Add space for labels
    theme_minimal() +
    theme(axis.text = element_text(colour = "black", size = rel(1))) +
    theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1.2))) +
    theme(plot.title = element_text(size = rel(1.2), hjust = 0.5))

  # Save the plot
  plot_filename <- paste0("relative_abundance/plots_yearwise/scenario_1/", gsub(" ", "_", species_name), ".pdf")
  pdf(plot_filename, width = 20/2.5, height = 12/2.5, colormodel = "cmyk")
  print(p)
  dev.off()
}

# Directory where your results are stored
results_dir <- "relative_abundance/yearwise"

# Create plots directory if it doesn't exist
if (!dir.exists("relative_abundance/plots_yearwise/scenario_1")) {
  dir.create("relative_abundance/plots_yearwise/scenario_1", recursive = TRUE)
}

# Get list of all result files
result_files <- list.files(results_dir, pattern = "\\.RDS$", full.names = TRUE)

# Create and save plots for each species
for (result_file in result_files) {
  # Read the results
  species_results <- readRDS(result_file)

  # Extract species name from filename
  species_name <- gsub("_", " ", gsub("\\.RDS$", "", basename(result_file)))

  # Create and save the plot
  plot_yearly_species_abundance(species_results, species_name)
}


#Scenario 2: model_fit effort: 60 min 1 km

#Sort species_results first
plot_yearly_species_abundance <- function(species_results, species_name) {
  species_results <- species_results[order(species_results$year), ]
  # Create the plot
  p <- ggplot(species_results) +
    aes(x = as.factor(year), y = model_fit) +
    geom_col(fill = "lightgreen") +  # Use geom_col for pre-computed values
    geom_ribbon(aes(1:nrow(species_results),
                    ymax=model_fit_ci_upper,
                    ymin=model_fit_ci_lower),alpha=0.2) +
    geom_text(aes(label = round(model_fit, 4)),
              vjust = -0.5, colour = "black", size = 3) +
    labs(x = "Year", y = "Mean relative abundance",
         title = paste("Year-wise relative abundance of", species_name, "(2014-2024)")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + # Add space for labels
    theme_minimal() +
    theme(axis.text = element_text(colour = "black", size = rel(1))) +
    theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1.2))) +
    theme(plot.title = element_text(size = rel(1.2), hjust = 0.5))

  # Save the plot
  plot_filename <- paste0("relative_abundance/plots_yearwise/scenario_2/", gsub(" ", "_", species_name), ".pdf")
  pdf(plot_filename, width = 20/2.5, height = 12/2.5, colormodel = "cmyk")
  print(p)
  dev.off()
}

# Directory where your results are stored
results_dir <- "relative_abundance/yearwise"

# Create plots directory if it doesn't exist
if (!dir.exists("relative_abundance/plots_yearwise/scenario_2")) {
  dir.create("relative_abundance/plots_yearwise/scenario_2", recursive = TRUE)
}

# Get list of all result files
result_files <- list.files(results_dir, pattern = "\\.RDS$", full.names = TRUE)

# Create and save plots for each species
for (result_file in result_files) {
  # Read the results
  species_results <- readRDS(result_file)

  # Extract species name from filename
  species_name <- gsub("_", " ", gsub("\\.RDS$", "", basename(result_file)))

  # Create and save the plot
  plot_yearly_species_abundance(species_results, species_name)
}

#Scenario 3: model_fit effort: 120 min 3 km

#Sort species_results first
plot_yearly_species_abundance <- function(species_results, species_name) {
  species_results <- species_results[order(species_results$year), ]
  # Create the plot
  p <- ggplot(species_results) +
    aes(x = as.factor(year), y = model_fit) +
    geom_col(fill = "lightgreen") +  # Use geom_col for pre-computed values
    geom_ribbon(aes(1:nrow(species_results),
                    ymax=model_fit_ci_upper,
                    ymin=model_fit_ci_lower),alpha=0.2) +
    geom_text(aes(label = round(model_fit, 4)),
              vjust = -0.5, colour = "black", size = 3) +
    labs(x = "Year", y = "Mean relative abundance",
         title = paste("Year-wise relative abundance of", species_name, "(2014-2024)")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + # Add space for labels
    theme_minimal() +
    theme(axis.text = element_text(colour = "black", size = rel(1))) +
    theme(axis.title.y = element_text(size = rel(1.2), angle = 90)) +
    theme(axis.title.x = element_text(size = rel(1.2))) +
    theme(plot.title = element_text(size = rel(1.2), hjust = 0.5))

  # Save the plot
  plot_filename <- paste0("relative_abundance/plots_yearwise/scenario_3/", gsub(" ", "_", species_name), ".pdf")
  pdf(plot_filename, width = 20/2.5, height = 12/2.5, colormodel = "cmyk")
  print(p)
  dev.off()
}

# Directory where your results are stored
results_dir <- "relative_abundance/yearwise2"

# Create plots directory if it doesn't exist
if (!dir.exists("relative_abundance/plots_yearwise/scenario_3")) {
  dir.create("relative_abundance/plots_yearwise/scenario_3", recursive = TRUE)
}

# Get list of all result files
result_files <- list.files(results_dir, pattern = "\\.RDS$", full.names = TRUE)

# Create and save plots for each species
for (result_file in result_files) {
  # Read the results
  species_results <- readRDS(result_file)

  # Extract species name from filename
  species_name <- gsub("_", " ", gsub("\\.RDS$", "", basename(result_file)))

  # Create and save the plot
  plot_yearly_species_abundance(species_results, species_name)
}


rm(species_results)

rm("Amur Falcon", `Asian_Green_Bee-eater`)

#Bind all the RDS files (monthwise):

files <- list.files(path = "relative_abundance/monthwise", pattern = "\\.RDS$", full.names = TRUE)
stacked <- do.call("rbind", lapply(files, readRDS))

files <- list.files(path = "relative_abundance/monthwise2", pattern = "\\.RDS$", full.names = TRUE)
stacked_ms3 <- do.call("rbind", lapply(files, readRDS))

#Find out the distribution of mean_of_abundance:
max(stacked$mean_of_abundance)
#[1] 41.70244
min(stacked$mean_of_abundance)
#[1] 0
mean(stacked$mean_of_abundance)
#[1] 0.5928058

#Divide into 4 and 3 quartiles:

library(data.table)
stacked2 <- setDT(stacked)
class(stacked)
stacked2[, quartile := ntile(mean_of_abundance, 4)]
stacked2[, tertile := ntile(mean_of_abundance, 3)]
table(stacked$quartile)
table(stacked$tertile)

#Compare the mean_of_abundance and quantiles:
comp <- as.data.frame(cbind(stacked2$common_name, stacked2$mean_of_abundance,
                            stacked2$quartile,stacked2$tertile))

#From earlier

#Classify species as winter migrants, passage migrants, vagrants,
#summer/monsoon migrants, and residents

#Definition of migratory status####

#> Define the different classes so that the logic can be applied to the code
#> Winter migrant = Observed in good amounts in at least three months,
#> over the range of October-March ~80% of the years (9/11 years, since there is
#> not much data from 2011-2013).
#> Passage migrant = Occasionally observed during one or two months at any time
#> of the year in less than 9 years but greater than 2 years
#> Vagrant = Observed in only one or two years
#> Summer/monsoon migrant = Observed in good amounts in at least three months,
#> over the range of April-September ~80% of the years (9/11 years)
#> Resident = Observed in at least 8 months across the years in good amounts
#> ~90% of the years (to account for any missing data) i.e. 10/11 years

species2 <- species %>%
  mutate(Rarity = case_when(
    `Observed no. of years` <= 4 ~ "Rare",
    `Observed no. of years` > 4 & `Observed no. of years` <= 9 ~ "Uncommon",
    `Observed no. of years` > 9 & `Observed no. of years` <= 15 ~ "Common"
  ))

head(species)


write.csv(species, "species and their statuses.csv")

head(stacked2, 30)

#Get the sum of mean_of_abundance for each species:

species_summary <- stacked2 %>%
  group_by(common_name, scientific_name) %>%
  summarise(
    total_mean_abundance = sum(mean_of_abundance, na.rm = TRUE)
  )
max(species_summary$total_mean_abundance)
min(species_summary$total_mean_abundance)
mean(species_summary$total_mean_abundance)
median(species_summary$total_mean_abundance)

#Create columns for sums of mid-year and border-year months:
species_summary <- stacked2 %>%
  group_by(common_name, scientific_name) %>%
  summarise(
    bod_year_abundance = sum(mean_of_abundance[month %in% c("Jan", "Feb", "Mar", "Oct", "Nov", "Dec")], na.rm = TRUE),
    mid_year_abundance = sum(mean_of_abundance[month %in% c("Apr", "May", "Jun", "Jul", "Aug", "Sep")], na.rm = TRUE),
    total_abundance = mid_year_abundance + bod_year_abundance
  ) %>%
  mutate(prop_bod = bod_year_abundance/total_abundance,
         prop_mid = mid_year_abundance/total_abundance)

class(species_summary)

#Write this information the species table:
species2 <- species2 %>%
  left_join(
    species_summary %>%
      select(`common_name`, `bod_year_abundance`,`mid_year_abundance`,
             `total_abundance`, `prop_bod`,`prop_mid`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Common name" = "common_name")  # Match column names
  )

head(species)

#Filter the ebd_in_poly without zero-filling:

#Add two column for dates and months from filtered dataset:

# Filter out only complete observations:
db2 <- ebd_in_poly |>
  filter(all_species_reported)

# function to convert time observation to hours since midnight
time_to_decimal <- function(x) {
  x <- hms(x, quiet = TRUE)
  hour(x) + minute(x) / 60 + second(x) / 3600
}

str(db2)
# clean up and add more custom variables
db2 <- db2 |>
  mutate(
    # convert count to integer and X to NA
    # ignore the warning "NAs introduced by coercion"
    observation_count = as.integer(observation_count),
    # effort_distance_km to 0 for stationary counts
    effort_distance_km = if_else(protocol_type == "Stationary", 0,
                                 effort_distance_km),
    # convert duration to hours
    effort_hours = duration_minutes / 60,
    # speed km/h
    effort_speed_kmph = if_else(protocol_type == "Stationary", 0,
                                effort_distance_km / effort_hours),
    # convert time to decimal hours since midnight
    hours_of_day = time_to_decimal(time_observations_started),
    # split date into year and day of year
    year = year(observation_date),
    day_of_year = yday(observation_date)
  )

# Warning message:
#   There were 4 warnings in `mutate()`.
# The first warning was:
#   ℹ In argument: `observation_count = as.integer(observation_count)`.
# Caused by warning:
#   ! NAs introduced by coercion
# ℹ Run dplyr::last_dplyr_warnings() to see the 3 remaining warnings.

#Accounting for variation in efforts

# additional filtering
db2 <- db2 |>
  filter(protocol_type %in% c("Stationary", "Traveling"),
         effort_hours <= 6,
         effort_distance_km <= 8, #Because anything more than 8 is likely longer
         #than the longest length of the study area
         effort_speed_kmph <= 50, #being generous here
         number_observers <= 10)

#Create tables of individual species and number of times they were reported month
#and yearwise:

#Derive full month names from date in EBD
month_ebd <- data.frame(as.factor(format(db2$observation_date, "%B")))
year_ebd <- data.frame(format(db2$observation_date, "%Y"))
head(month_ebd)
head(year_ebd)
my_ebd2 <- cbind(db2$common_name,month_ebd,year_ebd)
colnames(my_ebd2) <- c("common_name", "month", "year")
head(my_ebd2)


rm(year_ebd)
#Filter out years 2011, 2012, 2013, and 2025:
my_ebd2 <- my_ebd2 %>%
  dplyr::filter(between(year, 2014, 2024))

#Remove the month column
species_and_year <- my_ebd2 %>% select(-month)
head(species_and_year)
table(species_and_year)
class(species_and_year)
sp_yr2 <- as.data.frame.matrix(table(species_and_year))
class(sp_yr2)
head(sp_yr2)
nrow(table(species_and_year))
remove(species_and_year)

#Calculate the no. of years the species was observed during the 11 years:
sp_yr2$zero_count <- (11 - rowSums(sp_yr2 == 0))
head(sp_yr2)
ncol(sp_yr2)
class(sp_yr2)
#this means that there are only 12 columns in the dataframe even though it looks
# like 13 since one is just rownames and not columns yet
#Convert the rownames to a column and add name of the first column...
sp_yr2 <- sp_yr2 %>% rownames_to_column("Common name")
#..and change the name of the last column
colnames(sp_yr2)[13] <- "no_of_yrs"
head(sp_yr2)

#Write this information the species table:
species2 <- species2 %>%
  left_join(
    sp_yr2 %>%
      select(`Common name`, `no_of_yrs`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Common name" = "Common name")  # Match column names
  )

head(species2)

#Repeat the same for month

#Remove the month column
species_and_month <- my_ebd2 %>% select(-year)
head(species_and_month)
table(species_and_month)
class(species_and_month)
sp_mo2 <- as.data.frame.matrix(table(species_and_month))
class(sp_mo2)
head(sp_mo2)
nrow(table(species_and_month))
remove(species_and_month)

#Calculate the no. of months the species was observed during the 11 years:
sp_mo2$zero_count <- (12 - rowSums(sp_mo2 == 0))
head(sp_mo2)
ncol(sp_mo2)
class(sp_mo2)
#this means that there are only 12 columns in the dataframe even though it looks
# like 13 since one is just rownames and not columns yet
#Convert the rownames to a column and add name of the first column...
sp_mo2 <- sp_mo2 %>% rownames_to_column("Common name")
#..and change the name of the last column
colnames(sp_mo2)[14] <- "no_of_months"
head(sp_mo2)

#Write this information the species table:
species2 <- species2 %>%
  left_join(
    sp_mo2 %>%
      select(`Common name`, `no_of_months`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Common name" = "Common name")  # Match column names
  )

head(species2)

#Create a column in stacked2 to show in which months the species was present or
#absent:

stacked2 <- stacked2 %>%
              mutate("month_present" = case_when(
                mean_of_abundance > 0 ~ 1,
                mean_of_abundance == 0 ~ 0))

#Create a column in species_summary to show which months (border-year or mid-years)
#a species was seen:

species_summary2 <- stacked2 %>%
  group_by(common_name, scientific_name) %>%
  summarise(
    bod_year_months = sum(month_present[month %in% c("Jan", "Feb", "Mar", "Oct", "Nov", "Dec")], na.rm = TRUE),
    mid_year_months = sum(month_present[month %in% c("Apr", "May", "Jun", "Jul", "Aug", "Sep")], na.rm = TRUE)
  )

#Write this information the species table:
species2 <- species2 %>%
  left_join(
    species_summary2 %>%
      select(`common_name`, `bod_year_months`, `mid_year_months`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Common name" = "common_name")  # Match column names
  )

rm(species_summary2)
#Create a column where list of any 3 empty months for a given species are written:

head (stacked2)
head(species2)

library(dplyr)
library(data.table)

# First ensure months are ordered correctly
month_order <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
                 "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
stacked2$month <- factor(stacked2$month, levels = month_order)

# Identify species with 3+ consecutive absences
absence_info <- stacked2 %>%
  arrange(common_name, month) %>%
  group_by(common_name) %>%
  mutate(
    # Create run-length IDs for absence streaks
    absence_streak = data.table::rleid(month_present == 0),
    is_absent = (month_present == 0)
  ) %>%
  group_by(common_name, absence_streak) %>%
  filter(is_absent) %>%  # Only look at absence periods
  summarise(streak_length = n(), .groups = "drop") %>%
  group_by(common_name) %>%
  summarise(has_3_consec_absence = as.integer(any(streak_length >= 3)))

# Merge with species2
species2 <- species2 %>%
  left_join(absence_info, by = c("Common name" = "common_name")) %>%
  mutate(has_3_consec_absence = ifelse(is.na(has_3_consec_absence), 0, has_3_consec_absence))

#Create a column for migratory status:
species2 <- species2 %>%
  mutate("Migratory status" = case_when(
    no_of_yrs >=3 & no_of_yrs <=7 &
    prop_bod >= 0.62 &
    prop_mid <= 0.37415507 & #benchmark = Syke's Warbler (last digit increased by 1)
    mid_year_months == 1
    ~ "Irregular border-year migrant",

    no_of_yrs >=3 & no_of_yrs <=7 &
    prop_bod >= 0.739 &
    prop_mid <= 0.2605904 & #benchmark = Temminck's Stint (last digit increased by 1)
    mid_year_months != 1
    ~ "Irregular border-year migrant",

    no_of_yrs >7 &
    prop_bod >= 0.7 &
    prop_mid <= 0.29723457 #benchmark = Wood Sandpiper (last digit increased by 1)
    ~ "Regular border-year migrant",

    no_of_yrs <=2 ~ "Vagrant",

    total_abundance == 0 | is.na(total_abundance) ~ "Vagrant",
    #This is for those species filtered
    #out because they were found in 2011-2013 or 2025 (They were all sighted once)
    # | is the OR operator

    no_of_yrs >=3 & no_of_yrs <=7 &
    prop_bod <= 0.27351917 & #benchmark = Striated Heron (last digit increased by 1)
    prop_mid >= 0.726
    ~ "Irregular mid-year migrant",

    no_of_yrs >7 &
    prop_bod <= 0.33127787 & #benchmark = Broad-billed Sandpiper (last digit increased by 1)
    prop_mid >= 0.668
    ~ "Regular mid-year migrant",

    no_of_yrs >7 &
    no_of_months > 8 &
    prop_bod >= 0.4 &
      prop_bod <= 0.6 &
    prop_mid >= 0.4 &
      prop_mid <= 0.6 &
    has_3_consec_absence == 0
    ~ "Regular resident",

    no_of_yrs >7 &
    no_of_months > 8 &
    prop_bod >= 0.6 &
     prop_bod <= 0.7 &
    prop_mid >= 0.3 &
     prop_mid <= 0.4
    ~ "Regular resident/Regular border-year migrant",

    no_of_yrs >7 &
    no_of_months > 8 &
    prop_bod >= 0.3 &
      prop_bod <= 0.4 &
    prop_mid >= 0.6 &
      prop_mid <= 0.7
    ~ "Regular resident/Regular mid-year migrant",

    no_of_yrs >=3 & no_of_yrs <=7 &
    no_of_months > 8 &
    prop_bod >= 0.4 &
     prop_bod <= 0.6 &
    prop_mid >= 0.4 &
     prop_mid <= 0.6 &
    has_3_consec_absence == 0
    ~ "Irregular resident",

    no_of_yrs >=3 & no_of_yrs <=7 &
    prop_bod >= 0.2996553 & #benchmark = Oriental Honey-buzzard (last digit decreased by 1)
      prop_bod <= 0.6366709 &  #benchmark = Plum-headed Parakeet (last digit increased by 1)
    prop_mid >= 0.3633291 & #benchmark = Plum-headed Parakeet (last digit decreased by 1)
      prop_mid <= 0.7003447 & #benchmark = Oriental Honey-buzzard (last digit increased by 1)
    has_3_consec_absence == 1
    ~ "Irregular border-year/mid-year migrant",

    no_of_yrs >7 &
    prop_bod >= 0.5292800 & #benchmark = Greater Sand-Plover (last digit decreased by 1)
      prop_bod <= 0.6701984 &  #benchmark = Pied Cuckoo (last digit increased by 1)
    prop_mid >= 0.3298016 & #benchmark = Pied Cuckoo (last digit decreased by 1)
      prop_mid <= 0.4707200 #benchmark = Greater Sand-Plover (last digit increased by 1)
    ~ "Regular border-year/mid-year migrant",

    TRUE ~ "Regular but complicated migration/residency"  #Only for Spotted Dove
  ))

#Create a column for migratory status code:
species2 <- species2 %>%
  mutate("Migratory code" = case_when(
      `Migratory status` == "Irregular border-year migrant" ~ "I-BYM",
      `Migratory status` == "Regular border-year migrant" ~ "R-BYM",
      `Migratory status` == "Vagrant" ~ "V",
      `Migratory status` == "Irregular mid-year migrant" ~ "I-MYM",
      `Migratory status` == "Regular mid-year migrant" ~ "R-MYM",
      `Migratory status` == "Regular resident" ~ "R-R",
      `Migratory status` == "Regular resident/Regular border-year migra nt" ~ "R-R/R-BYM",
      `Migratory status` == "Regular resident/Regular mid-year migrant" ~ "R-R/R-MYM",
      `Migratory status` == "Irregular resident" ~ "I-R",
      `Migratory status` == "Irregular border-year/mid-year migrant" ~ "I-BYM/I-MYM",
      `Migratory status` == "Regular border-year/mid-year migrant" ~ "R-BYM/R-MYM",
      `Migratory status` == "Regular but complicated migration/residency" ~ "R-CM/CR"
      )) %>%
   relocate(`Migratory code`, .after = `Migratory status`)

#Create columns for understanding whether overstay is adjacent or overdispersed:
head(stacked2)
head(species2)

library(dplyr)
library(tidyr)

#   #Remove the temporary month columns
species2 <- species2 %>%  select(-c(Jan, Feb, Mar, Apr, May, Jun, Jul, Aug, Sep, Oct, Nov, Dec))
species2 <- species2 %>% select(-c(dispersed,adjacent))

library(dplyr)
library(tidyr)

# First summarize month_present data for each species from stacked2
month_presence <- stacked2 %>%
  group_by(common_name, month) %>%
  summarise(present = any(month_present == 1), .groups = "drop") %>%
  pivot_wider(names_from = month, values_from = present, values_fill = FALSE) %>%
  # Ensure all month columns exist (in case some months are missing for all species)
  mutate(across(all_of(month.abb), ~ ifelse(is.na(.), FALSE, .)))

species2 <- species2 %>%
  left_join(month_presence, by = c("Common name" = "common_name")) %>%
  mutate(
    # adj_mid: Only Apr and/or Sep present in the middle year
    adj_mid = as.integer(
      (`Apr` | `Sep`) & !(`May` | `Jun` | `Jul` | `Aug`)
    ),

    # adj_bod: Only Mar and/or Oct present in the border year
    adj_bod = as.integer(
      (`Mar` | `Oct`) & !(`Jan` | `Feb` | `Nov` | `Dec`)
    ),

    # dis_mid: Present in any middle-year months (Apr-Sep) and not adj_mid
    dis_mid = as.integer(
      (`Apr` | `May` | `Jun` | `Jul` | `Aug` | `Sep`) &
        adj_mid == 0
    ),

    # dis_bod: Present in any border-year months (Jan-Mar, Oct-Dec) and not adj_bod
    dis_bod = as.integer(
      (`Jan` | `Feb` | `Mar` | `Oct` | `Nov` | `Dec`) &
        adj_bod == 0
    )
  ) %>%
  # Remove the temporary month columns
  select(-any_of(month.abb))

species2 <- species2 %>% relocate(c(`adj_mid`,`dis_mid`,`adj_bod`,`dis_bod`),
                                  .after = `Common name`)
rm(species3)
#Create a column for migration tendencies/flavour:
species2 <- species2 %>%
  mutate("Flavour of migration" = case_when(
    `Migratory code` == "I-BYM" & no_of_months <=2 & prop_bod == 1
    ~ "Passage with no overstay",
    #No species which satisfies this criterion

    `Migratory code` == "R-BYM" & no_of_months <=2 & prop_bod == 1
    ~ "Passage with no overstay",
     #No species which satisfies this criterion

    `Migratory code` == "I-BYM" & no_of_months <=2 & adj_mid == 1
    ~ "Passage with adjacent overstay",
    #No species which satisfies this criterion

    `Migratory code` == "I-BYM" & no_of_months >2 & prop_bod == 1
    ~ "Site preference with no overstay",

    `Migratory code` == "I-BYM" & no_of_months >2 & adj_mid == 1
    ~ "Site preference with adjacent overstay",

    `Migratory code` == "I-BYM" & no_of_months >2 & dis_mid == 1
    ~ "Site preference with dispersed overstay",

    `Migratory code` == "R-BYM" & no_of_months >2 & prop_bod == 1
    ~ "Site preference with no overstay",

    `Migratory code` == "R-BYM" & no_of_months >2 & adj_mid == 1
    ~ "Site preference with adjacent overstay",

    `Migratory code` == "R-BYM" & no_of_months >2 & dis_mid == 1
    ~ "Site preference with dispersed overstay",

    `Migratory code` == "I-MYM" & no_of_months <=2 & prop_mid == 1
    ~ "Passage with no overstay",

    `Migratory code` == "R-MYM" & no_of_months <=2 & prop_mid == 1
    ~ "Passage with no overstay",

    `Migratory code` == "I-MYM" & no_of_months <=2 & adj_bod == 1
    ~ "Passage with adjacent overstay",

    `Migratory code` == "I-MYM" & no_of_months >2 & prop_mid == 1
    ~ "Site preference with no overstay",

    `Migratory code` == "I-MYM" & no_of_months >2 & adj_bod == 1
    ~ "Site preference with adjacent overstay",

    `Migratory code` == "I-MYM" & no_of_months >2 & dis_bod == 1
    ~ "Site preference with dispersed overstay",

    `Migratory code` == "R-MYM" & no_of_months >2 & prop_bod == 1
    ~ "Site preference with no overstay",

    `Migratory code` == "R-MYM" & no_of_months >2 & adj_bod == 1
    ~ "Site preference with adjacent overstay",

    `Migratory code` == "R-MYM" & no_of_months >2 & dis_bod == 1
    ~ "Site preference with dispersed overstay",

    #No. of months is greater than two for the classes R-R/R-BYM and R-R/R-MYM.
    #So, no "passage" class. And there is no prop_bod or prop_mid that is 1. So, no
    #"site preference" class either. dis_mid and dis_bod are 1 for all of them,
    #and 0 for adj classes. So, it's useless to class them

    #All of the species in the I-BYM/I-MYM category are found in more than 2 months.
    #So, no passage. And there is no prop_bod or prop_mid that is 1. So, no
    #"site preference" class either. Class their dispersion or adjacency:

    `Migratory code` == "I-BYM/I-MYM" & adj_mid == 1 & dis_bod == 1
    ~ "Adjacent overstay in mid-year and dispersed stay in border-year",

    `Migratory code` == "I-BYM/I-MYM" & adj_bod == 1 & dis_mid == 1 #No species in the list though
    ~ "Adjacent overstay in border-year and dispersed stay in mid-year",

    `Migratory code` == "I-BYM/I-MYM" & dis_bod == 1 & dis_mid == 1
    ~ "Dispersed stay in border-year and mid-year",

    `Migratory code` == "I-BYM/I-MYM" & adj_bod == 1 & adj_mid == 1 #No species in the list though
    ~ "Adjacent stay in border-year and in mid-year",

    #None for the class R-BYM/R-MYM for the same reasons as R-R/R-BYM and R-R/R-MYM.
    #Same for C-M/R,
    TRUE ~ "None detected"
  )) %>%
  relocate(`Flavour of migration`, .after = `Migratory code`)

#Add a column for the Migration flavour code
species2 <- species2 %>%
  mutate("Migration flavour code" = case_when(
    `Flavour of migration` == "Purely passage" ~ "P-P",
    `Flavour of migration` == "Passage with adjacent overstay" ~ "P-AO",
    `Flavour of migration` == "Passage with adjacent overstay" ~ "P-AO",
    `Flavour of migration` == "Site preference with no overstay" ~ "SP-NO",
    `Flavour of migration` == "Site preference with adjacent overstay" ~ "SP-AO",
    `Flavour of migration` == "Site preference with dispersed overstay" ~ "SP-DO",
    `Flavour of migration` == "Adjacent overstay in mid-year and dispersed stay in border-year"
    ~ "AO-MY-DS-BY",
    `Flavour of migration` == "Adjacent overstay in border-year and dispersed stay in mid-year"
    ~ "AO-BY-DS-MY",
    `Flavour of migration` == "Dispersed stay in border-year and mid-year"
    ~ "DS-BY&MY",
    `Flavour of migration` == "Adjacent stay in border-year and mid-year"
    ~ "AS-BY&MY",
    `Flavour of migration` == "None detected"  ~ "ND"
  )) %>%
  relocate(`Migration flavour code`, .after = `Flavour of migration`)


#Add the additional information to the species dataframe and print it out as docx:
#Add the columns Rarity, Migratory status, Flavour of migration
species <- species %>%
  left_join(
    species2 %>%
      select(`Scientific Name`, `Rarity`,`Migratory status`,`Flavour of migration`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Scientific Name" = "Scientific Name")  # Match column names
  )

head(species)

#Get the family names for the species from Indian checklist:
str(india_cl)

species <- species %>%
  left_join(
    india_cl %>%
      select(`Scientific Name`, `Family`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Scientific Name" = "Scientific Name")  # Match column names
  )

species <- species %>% select(-c(`Family.x`,`Family.y`))
species <- species %>% select(-c(`Gulls and terns`))

#Identify the waders (belonging to the order Charadriiformes) and add a column for them:
species <- species %>%
  mutate("Waders" = case_when(
    `Order` == "Charadriiformes" ~ "Yes",
    TRUE ~ "No"))

#56 species of waders are present in the species list

#Identify the gulls and terns (belonging to the family Laridae) and add a column for them:
species <- species %>%
  mutate("Gulls/Terns" = case_when(
    `Family` == "Laridae" ~ "Yes",
    TRUE ~ "No"))

#Out of the 56 waders, 15 are gulls/terns

#Rearrange the columns to be to printed as a csv file:
species <- species %>%
  relocate(`No. of checklists in which the species appear`, .after = `Gulls/Terns`) %>%
  relocate(`Family`, .after = `Scientific Name`) %>%
  relocate(`Order`, .after = `Family`) %>%
  relocate(c(`Waders`,`Gulls/Terns`), .after = `Order`)

#reorder species_fin based on a custom taxonomic order:
custom_taxonomy <- read.csv("order_of_taxonomy.csv")

head(species)
str(species)
head(custom_taxonomy)
str(custom_taxonomy)

#Make a copy of species for custom taxonomy reorder
species2 <- species
# Convert Family column to factor with levels in the order of custom_taxonomy$family
species2$Family <- factor(species$Family, levels = custom_taxonomy$family)

# Sort the dataframe based on the factor levels
species2 <- species2[order(species2$Family), ]

#Total number of species
length(species2$`Common name`)
#237
table(species2$`Migratory status`)

# # If you want to convert Family back to character (optional)
# species$Family <- as.character(species$Family)

write.csv(species2, "new/species information.csv")

#Instead, use the TAXONOMIC ORDER to sort:
#Get the taxonomic order information from the ebd_in_poly
library(tidyverse)

glimpse(ebd_in_poly)
# Split comma-separated observer_ids and count occurrences
tax_order <- ebd_in_poly %>%
  # Select the necessary columns:
  select(c(taxonomic_order,common_name)) %>%
  #Keep only unique combinations (no repetitions of species)
  distinct(common_name, .keep_all = TRUE) %>%  # Keeps first taxonomic_order for each common_name
  # Sort by count in ascending order
  arrange(taxonomic_order)

str(tax_order)
glimpse(species2)

# Now sort species2 according to this order
species2 <- species2 %>%
  mutate(`Common name` = factor(`Common name`, levels = tax_order$common_name)) %>%
  arrange(`Common name`)

#save
write.csv(species2, "new/species information - latest.csv")

#Remove several columns so that they can be printed in a docx format:
species_fin <- species2 %>% select(-c(`Family`,`Order`,`CITES Appendix`,`CMS Appendix`))#,
                                     #`No. of checklists in which the species appear`))

#Instead of the strings for Migratory status and Flavour of migration, use the
#Migratory code and Migration flavour code
species_fin <- species_fin %>%
  left_join(
    species2 %>%
      select(`Scientific Name`, `Migratory code`,`Migration flavour code`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Scientific Name" = "Scientific Name")  # Match column names
  )

#Remove the columns with migration text:
species_fin <- species_fin %>% select(-c(`Migratory status`,`Flavour of migration`))

#Select only the first 12 columns:
species_fin <- species_fin[, 1:12]

library(flextable)
library(officer)
#Set flextable defaults
get_flextable_defaults()
set_flextable_defaults(
  font.family = "Times New Roman",
  font.size = 8,
  line_spacing = 1,
  padding.top = 2,
  padding.bottom = 2,
  padding.left = 5,
  padding.right = 5,
  border.width = 0.75,
  hrule = "exact",
  height_all = 0.25,
  theme_fun = theme_vanilla,
  table.layout = "fixed")

#Save as docx:
#sp <- qflextable(species_fin)
sp <- width(qflextable(species_fin), j=1:2, width=1.5)
sp <- width(sp, j=3:6, width=0.6)
sp <- width(sp, j=7, width=0.9)
sp <- width(sp, j=8:12, width=0.7)
#sp <- width(sp, j=11:12, width=1.5)

# sp <- height_all(sp, 0.25)
# sp <- hrule(sp, rule = "exact")
sp <- italic(sp, i = 1:nrow(species_fin), j = 2, italic = TRUE, part = "body")
# sp <- fontsize(sp, size = 5, part = "all")

doc <- read_docx() %>%
  body_add_flextable(value = sp, split = TRUE) %>%
  body_end_section_landscape() %>% # a landscape section is ending here
  print( target = "new/abridged_species_information.docx" )

#For the latest change
doc <- read_docx() %>%
  body_add_flextable(value = sp, split = TRUE) %>%
  body_end_section_landscape() %>% # a landscape section is ending here
  print( target = "new/abridged_species_information_latest.docx" )

#Now add back the family and order columns to use it to sort the species_fin:

#Add the additional information to the species dataframe and print it out as docx:
#Add the columns Rarity, Migratory status, Flavour of migration
species_fin <- species_fin %>%
  left_join(
    species %>%
      select(`Scientific Name`, `Family`,`Order`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Scientific Name" = "Scientific Name")  # Match column names
  )
  species_fin <- species_fin[order(species_fin$Order, species_fin$Family), ] %>%
  select(-c(`Order`,`Family`))

  #Save as docx:
  #sp <- qflextable(species_fin)
  sp <- width(qflextable(species_fin), j=1:2, width=1.5)
  sp <- width(sp, j=3:6, width=0.6)
  sp <- width(sp, j=7, width=0.9)
  sp <- width(sp, j=8:12, width=0.7)
  #sp <- width(sp, j=11:12, width=1.5)

  # sp <- height_all(sp, 0.25)
  # sp <- hrule(sp, rule = "exact")
  sp <- italic(sp, i = 1:nrow(species_fin), j = 2, italic = TRUE, part = "body")
  # sp <- fontsize(sp, size = 5, part = "all")

  doc <- read_docx() %>%
    body_add_flextable(value = sp, split = TRUE) %>%
    body_end_section_landscape() %>% # a landscape section is ending here
    print( target = "new/ordered_abridged_species_information.docx" )


#Bind all the RDS files (yearwise):
files <- list.files(path = "relative_abundance/yearwise", pattern = "\\.RDS$", full.names = TRUE)
stacked3 <- do.call("rbind", lapply(files, readRDS))

files <- list.files(path = "relative_abundance/yearwise2", pattern = "\\.RDS$", full.names = TRUE)
stacked_ys3 <- do.call("rbind", lapply(files, readRDS))

class(stacked3)
str(stacked3)
str(stacked_ys3)

head(stacke3)
head(species3)

library(dplyr)
library(tidyr)

# Calculate year-wise relative abundance from stacked2
monthly_abundance <- stacked2 %>%
  group_by(common_name, month) %>%
  summarise(relative_abundance = sum(mean_of_abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = month,
    values_from = relative_abundance,
    names_prefix = "Abundance in ",
    values_fill = 0
  )

# Join with species
species <- species %>%
  left_join(monthly_abundance, by = c("Common name" = "common_name"))

#Remove these as the names need to changed in the previous step:
species <- species[ -c(16:27) ]
or
species <- species[, -c(16:27)]

#Add columns for #Migratory code and Migration flavour code

species <- species %>%
  left_join(
    species2 %>%
      select(`Scientific Name`, `Migratory code`,`Flavour of migration`,`Migration flavour code`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Scientific Name" = "Scientific Name")  # Match column names
  )

# Join monthwise abundance with species
species <- species %>%
  left_join(monthly_abundance, by = c("Common name" = "common_name"))

rm(monthly_abundance)
# View the result (just the required part)
head(select(species, `Common name`, starts_with("Abundance in")))

###Redo monthwise ####
###preparing the data for redoing the plots:
# Calculate month-wise relative abundance from stacked
monthly_abundance <- stacked %>%
  group_by(common_name, month) %>%
  summarise(relative_abundance = sum(mean_of_abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = month,
    values_from = relative_abundance,
    names_prefix = "MS1Abundance in ",
    values_fill = 0
  )

#Remove these as the names need to changed in the previous step:
class(species)
str(species)
species <- species[, -c(16:29)]
species <- species[, -c(19:87)]

#Add columns for #Migratory code and Migration flavour code

species <- species %>%
  left_join(
    species2 %>%
      select(`Scientific Name`, `Migratory code`,`Flavour of migration`,`Migration flavour code`) %>%
      distinct(),  # Ensure no duplicates
    by = c("Scientific Name" = "Scientific Name")  # Match column names
  )

# Join monthwise abundance with species
species <- species %>%
  left_join(monthly_abundance, by = c("Common name" = "common_name"))

rm(monthly_abundance)
# View the result (just the required part)
head(select(species, `Common name`, starts_with("MS1Abundance in")))


# Calculate month-wise relative abundance from stacked (scenario 2)
monthly_abundance <- stacked %>%
  group_by(common_name, month) %>%
  summarise(relative_abundance = sum(model_fit, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = month,
    values_from = relative_abundance,
    names_prefix = "MS2Abundance in ",
    values_fill = 0
  )

# Join monthwise abundance with species
species <- species %>%
  left_join(monthly_abundance, by = c("Common name" = "common_name"))

rm(monthly_abundance)
# View the result (just the required part)
head(select(species, `Common name`, starts_with("MS2Abundance in")))

# Calculate month-wise relative abundance from stacked2 (scenario 3)
monthly_abundance <- stacked_ms3 %>%
  group_by(common_name, month) %>%
  summarise(relative_abundance = sum(model_fit, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = month,
    values_from = relative_abundance,
    names_prefix = "MS3Abundance in ",
    values_fill = 0
  )

# Join monthwise abundance with species
species <- species %>%
  left_join(monthly_abundance, by = c("Common name" = "common_name"))


rm(monthly_abundance)
# View the result (just the required part)
head(select(species, `Common name`, starts_with("MS3Abundance in")))



###Earlier run
#Do the same for yearwise abundance:

# Calculate year-wise relative abundance from stacked2
yearly_abundance <- stacked3 %>%
  group_by(common_name, year) %>%
  summarise(relative_abundance = sum(mean_of_abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = year,
    values_from = relative_abundance,
    names_prefix = "Abundance in ",
    values_fill = 0
  )

# Join with species
species <- species %>%
  left_join(yearly_abundance, by = c("Common name" = "common_name"))

rm(yearly_abundance)
# View the result (just the required part)
tail(select(species, `Common name`, starts_with("Abundance in")))


####YEArwise REDO####

###preparing the data for redoing the plots:
# Calculate year-wise relative abundance from stacked
yearly_abundance <- stacked3 %>%
  group_by(common_name, year) %>%
  summarise(relative_abundance = sum(mean_of_abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = year,
    values_from = relative_abundance,
    names_prefix = "YS1Abundance in ",
    values_fill = 0
  )

# Join yearwise abundance with species
species <- species %>%
  left_join(yearly_abundance, by = c("Common name" = "common_name"))

# View the result (just the required part)
head(select(species, `Common name`, starts_with("YS1Abundance in")))


# Calculate year-wise relative abundance from stacked (scenario 2)
yearly_abundance <- stacked3 %>%
  group_by(common_name, year) %>%
  summarise(relative_abundance = sum(model_fit, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = year,
    values_from = relative_abundance,
    names_prefix = "YS2Abundance in ",
    values_fill = 0
  )

# Join monthwise abundance with species
species <- species %>%
  left_join(yearly_abundance, by = c("Common name" = "common_name"))

# View the result (just the required part)
head(select(species, `Common name`, starts_with("YS2Abundance in")))

# Calculate year-wise relative abundance from stacked_ys3 (scenario 3)
yearly_abundance <- stacked_ys3 %>%
  group_by(common_name, year) %>%
  summarise(relative_abundance = sum(model_fit, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = year,
    values_from = relative_abundance,
    names_prefix = "YS3Abundance in ",
    values_fill = 0
  )

yearly_abundance <- stacked_ys3 %>%
  group_by(common_name, year) %>%
  summarise(lower_ci = sum(model_fit_ci_lower, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = year,
    values_from = lower_ci,
    names_prefix = "YS3Lower CI in ",
    values_fill = 0
  )



# Join monthwise abundance with species
species <- species %>%
  left_join(yearly_abundance, by = c("Common name" = "common_name"))

# View the result (just the required part)
head(select(species, `Common name`, starts_with("S3Abundance in")))










#Sort the species table:
species <- species %>% arrange(`Order`,`Family`,`Scientific Name`)
#Write the species table:
write.csv(species, "new/species information.csv")

#Waders:
waders <- species2 %>%
  filter(Order == "Charadriiformes") %>%
  select(-c(Waders,Order)) %>%
  arrange(`Scientific Name`)

#No of wader species:
length(waders$`Common name`)
#56
#Rarity
table(waders$Rarity)
# Common     Rare Uncommon
# 26       18       12

#Write as csv table:
write.csv(waders, "new/waders - latest.csv")

#Gulls/Terns:
gulls_terns <- species2 %>%
  filter(Family == "Laridae") %>%
  select(-c(Waders,`Gulls/Terns`,Order,Family)) %>%
  arrange(`Scientific Name`)

#No of wader species:
length(gulls_terns$`Common name`)
#15
#Rarity
table(gulls_terns$Rarity)
# Common     Rare Uncommon
#    7        5        3

#Write as csv table:
write.csv(gulls_terns, "new/gulls and terns - latest.csv")


head(waders)

###Monthwise top 10 species - Scenario 1

# Get top 10 species by total monthly abundance (Scenario 1)
top_month_species <- waders %>%
  select(`Common name`, starts_with("MS1Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  group_by(`Common name`) %>%
  summarise(TotalAbundance = sum(Abundance)) %>%
  top_n(10, TotalAbundance) %>%
  pull(`Common name`)

# Prepare month data for top 10 species
month_data <- waders %>%
  filter(`Common name` %in% top_month_species) %>%
  select(`Common name`, starts_with("MS1Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  mutate(Month = gsub("MS1Abundance in ", "", Month),
         Month = factor(Month, levels = month.abb)) %>%
  filter(!is.na(Month))

#Get top 10 species by total monthly abundance (scenario 2)
top_month_species <- waders %>%
  select(`Common name`, starts_with("MS2Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  group_by(`Common name`) %>%
  summarise(TotalAbundance = sum(Abundance)) %>%
  top_n(10, TotalAbundance) %>%
  pull(`Common name`)

# Prepare month data for top 10 species (scenario 2)
month_data <- waders %>%
  filter(`Common name` %in% top_month_species) %>%
  select(`Common name`, starts_with("MS2Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  mutate(Month = gsub("MS2Abundance in ", "", Month),
         Month = factor(Month, levels = month.abb)) %>%
  filter(!is.na(Month))

#Get top 10 species by total monthly abundance (scenario 2) minus gulls and terns
top_month_species_minus <- waders %>%
  select(`Common name`, starts_with("MS2Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  group_by(`Common name`) %>%
  summarise(TotalAbundance = sum(Abundance)) %>%
  filter(!grepl("Tern|Gull", `Common name`)) %>%
  top_n(10, TotalAbundance) %>%
  pull(`Common name`)

# Prepare month data for top 10 species
month_data_minus <- waders %>%
  filter(`Common name` %in% top_month_species_minus) %>%
  select(`Common name`, starts_with("MS2Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  mutate(Month = gsub("MS2Abundance in ", "", Month),
         Month = factor(Month, levels = month.abb)) %>%
  filter(!is.na(Month))

library(RColorBrewer)  # For better color palettes

# Create a custom color palette with 12 distinct colors
species_colors <- colorRampPalette(brewer.pal(12, "Paired"))(length(top_month_species))
names(species_colors) <- top_month_species

# Create a custom color palette with 12 distinct colors minus gulls and terns
species_colors_minus <- colorRampPalette(brewer.pal(12, "Paired"))(length(top_month_species_minus))
names(species_colors_minus) <- top_month_species_minus

# Month plot
month_plot <- ggplot(month_data,
                     aes(x = Month, y = Abundance,
                         color = `Common name`,
                         group = `Common name`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 18) +
  scale_color_manual(values = species_colors) +  # Use our custom colors
  labs(title = "Monthly mean relative abundance trends of top 10 wader species (2014-2024)",
       x = "Month",
       y = "Mean relative abundance",
       color = "Species") +
  scale_y_continuous(breaks = seq(from = 0, to = 20, by = 1))+
  theme_minimal(base_size = 14) +  # Larger base font size
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11),  # Add ", face = "italic" for Italic species names
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))  # Larger legend symbols

print(month_plot)

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of 10 ten waders.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot)
dev.off()

# Create the custom transformation
log1p_trans <- trans_new(
  name = "log1p",
  transform = function(x) log10(x + 1),
  inverse = function(x) 10^x - 1
)

# Create the plot
month_plot2 <- ggplot(month_data,
                     aes(x = Month, y = Abundance,
                         color = `Common name`,
                         group = `Common name`)) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  geom_point(size = 3, shape = 18, na.rm = TRUE) +
  scale_color_manual(values = species_colors) +
  scale_y_continuous(
    trans = log1p_trans,
    breaks = c(0.01, 0.1, 1, 10, 16),
    labels = c("0.01", "0.1", "1", "10", "16")
  ) +
  labs(title = "Monthly mean relative abundance trends of top 10 wader species (2014-2024)",
       x = "Month",
       y = "Mean relative abundance (log(x+1) scale)",
       color = "Species") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(month_plot2)

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of top ten waders (log x+1 transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot2)
dev.off()

# Create the plot for minus gulls and terns
month_plot2 <- ggplot(month_data_minus,
                      aes(x = Month, y = Abundance,
                          color = `Common name`,
                          group = `Common name`)) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  geom_point(size = 3, shape = 18, na.rm = TRUE) +
  scale_color_manual(values = species_colors_minus) +
  scale_y_continuous(
    trans = log1p_trans,
    breaks = c(0.01, 0.1, 1, 10, 16),
    labels = c("0.01", "0.1", "1", "10", "16")
  ) +
  labs(title = "Monthly mean relative abundance trends of top 10 wader species (2014-2024)",
       x = "Month",
       y = "Mean relative abundance (log(x+1) scale)",
       color = "Species") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(month_plot2)

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of top ten waders minus gulls and terns (log x+1 transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot2)
dev.off()


#### Yearwise - waders

# Get top 10 species by total yearly abundance
top_year_species <- waders %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  group_by(`Common name`) %>%
  summarise(TotalAbundance = sum(Abundance)) %>%
  top_n(10, TotalAbundance) %>%
  pull(`Common name`)

#Get top 10 species by total yearly abundance minus gulls and terns
top_year_species_minus <- waders %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  group_by(`Common name`) %>%
  summarise(TotalAbundance = sum(Abundance)) %>%
  filter(!grepl("Tern|Gull", `Common name`)) %>%
  top_n(10, TotalAbundance) %>%
  pull(`Common name`)

# Prepare year data for top 10 species
year_data <- waders %>%
  filter(`Common name` %in% top_year_species) %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  mutate(Year = gsub("Abundance in ", "", Year))

# Prepare year data for top 10 species (updated)
year_data <- waders %>%
  filter(`Common name` %in% top_year_species) %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  mutate(Year = gsub("YS2Abundance in ", "", Year)) %>%
  filter(!grepl("YS", `Year`))

# Prepare year data for top 10 species (updated) minus gulls and terns
year_data_minus <- waders %>%
  filter(`Common name` %in% top_year_species_minus) %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  mutate(Year = gsub("YS2Abundance in ", "", Year)) %>%
  filter(!grepl("YS", `Year`))

# Year plot
year_plot <- ggplot(year_data,
                    aes(x = Year, y = Abundance,
                        color = `Common name`,
                        group = `Common name`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 18) +
  scale_color_manual(values = species_colors) +  # Same colors as month plot
  labs(title = "Annual mean relative abundance trends of top 10 wader species",
       x = "Year",
       y = "Mean relative abundance",
       color = "Species") +
  scale_y_continuous(breaks = seq(from = 0, to = 16, by = 1))+
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(year_plot)

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of 10 ten waders.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot)
dev.off()
----
#   #Logarithmic scaling:
#   year_plot2 <- year_plot +
#   scale_y_log10(
#     breaks = c(0.01, 0.1, 1, 10),  # Custom breaks
#     labels = scales::label_number(accuracy = 0.01)  # Formatting
#   ) +
#   labs(y = "Mean relative abundance (log scale)")
# #annotation_logticks(sides = "l")

#print(year_plot2)

#Problem a value close to zero creating huge space between 0 and 0.01

# year_data_clean <- year_data %>%
#   mutate(Abundance = ifelse(Abundance < 1e-10, NA, Abundance))

library(ggplot2)
library(scales)

# Create the custom transformation
log1p_trans <- trans_new(
  name = "log1p",
  transform = function(x) log10(x + 1),
  inverse = function(x) 10^x - 1
)

# Create the plot
year_plot2 <- ggplot(year_data,
                     aes(x = Year, y = Abundance,
                         color = `Common name`,
                         group = `Common name`)) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  geom_point(size = 3, shape = 18, na.rm = TRUE) +
  scale_color_manual(values = species_colors) +
  scale_y_continuous(
    trans = log1p_trans,
    breaks = c(0.01, 0.1, 1, 10, 16),
    labels = c("0.01", "0.1", "1", "10", "16")
  ) +
  labs(title = "Annual mean relative abundance trends of top 10 wader species",
       x = "Year",
       y = "Mean relative abundance (log(x+1) scale)",
       color = "Species") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(year_plot2)

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of top ten waders.pdf (log x+1 transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot2)
dev.off()

# Create the plot (for all species minus gulls and terns)
year_plot2 <- ggplot(year_data_minus,
                     aes(x = Year, y = Abundance,
                         color = `Common name`,
                         group = `Common name`)) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  geom_point(size = 3, shape = 18, na.rm = TRUE) +
  scale_color_manual(values = species_colors_minus) +
  scale_y_continuous(
    trans = log1p_trans,
    breaks = c(0.01, 0.1, 1, 10, 16),
    labels = c("0.01", "0.1", "1", "10", "16")
  ) +
  labs(title = "Annual mean relative abundance trends of top 10 wader species",
       x = "Year",
       y = "Mean relative abundance (log(x+1) scale)",
       color = "Species") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(year_plot2)

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of top ten waders.pdf (log x+1 transformed) minus gulls and terns.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot2)
dev.off()

----

#Gull-billed Tern is missing in the plot and legend. Find out what's happening:

# Check if Gull-billed Tern exists in your data
"Gull-billed Tern" %in% waders$`Common name`

#[1] TRUE

print(unique(year_data$`Common name`))  # Should show 10 species
# [1] "Common Sandpiper"      "Tibetan Sand-Plover"   "Whiskered Tern"        "Gull-billed Tern"      "Black-winged Stilt"
# [6] "Black-tailed Godwit"   "Pacific Golden-Plover" "Wood Sandpiper"        "Common Greenshank"     "Common Redshank"

# Verify Gull-billed Tern's data
waders %>%
  filter(`Common name` == "Gull-billed Tern") %>%
  select(starts_with("Abundance in 20"))

# Abundance in 2014 Abundance in 2015 Abundance in 2016 Abundance in 2017 Abundance in 2018 Abundance in 2019 Abundance in 2020
# 1          1.415584         0.8170732         0.4509804         0.5849057          1.089059         0.7991266         0.1666667
# Abundance in 2021 Abundance in 2022 Abundance in 2023 Abundance in 2024
# 1         0.8645833         0.4666667         0.5657143         0.7014925

#All non-zero values

#Gull-billed was actually present in the plot but not the legend

#Rectify the palette:

library(RColorBrewer)  # For better color palettes

# Create a custom color palette with 10 distinct colors
species_colors <- colorRampPalette(brewer.pal(11, "Paired"))(length(top_year_species))
names(species_colors) <- top_year_species

# Create a custom color palette with 10 distinct colors (minus gulls and terns)
species_colors_minus <- colorRampPalette(brewer.pal(11, "Paired"))(length(top_year_species_minus))
names(species_colors_minus) <- top_year_species_minus


#This solved the issue

#Now create the plots for gulls and terns:

unique(gulls_terns$`Common name`)
# [1] "Whiskered Tern"           "Brown-headed Gull"        "Slender-billed Gull"      "Black-headed Gull"
# [5] "Gull-billed Tern"         "Caspian Tern"             "Pallas's Gull"            "Lesser Black-backed Gull"
# [9] "Bridled Tern"             "River Tern"               "Common Tern"              "Little Tern"
# [13] "Lesser Crested Tern"      "Great Crested Tern"       "Sandwich Tern"

#So, there are 10 terns and 5 gulls
#Check the genera
unique(gulls_terns$`Scientific Name`)
# [1] "Chlidonias hybrida"             "Chroicocephalus brunnicephalus" "Chroicocephalus genei"
# [4] "Chroicocephalus ridibundus"     "Gelochelidon nilotica"          "Hydroprogne caspia"
# [7] "Ichthyaetus ichthyaetus"        "Larus fuscus"                   "Onychoprion anaethetus"
# [10] "Sterna aurantia"                "Sterna hirundo"                 "Sternula albifrons"
# [13] "Thalasseus bengalensis"         "Thalasseus bergii"              "Thalasseus sandvicensis"

#The gulls are in the genera Chroicocephalus, Ichthyaetus and Larus

head(gulls_terns)

# Get common names as character vector
gull_species <- gulls_terns %>%
  filter(grepl("Chroicocephalus|Ichthyaetus|Larus", `Scientific Name`)) %>%
  pull(`Common name`) %>%
  as.character()

# Print the result
gull_species

# Prepare month data for gull species
month_data <- gulls_terns %>%
  filter(`Common name` %in% gull_species) %>%
  select(`Common name`, starts_with("Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  mutate(Month = gsub("Abundance in ", "", Month),
         Month = factor(Month, levels = month.abb)) %>%
  filter(!is.na(Month))

# Create a custom color palette with 5 distinct colors
species_colors <- colorRampPalette(brewer.pal(12, "Paired"))(length(gull_species))
names(species_colors) <- gull_species

# Month plot
month_plot <- ggplot(month_data,
                     aes(x = Month, y = Abundance,
                         color = `Common name`,
                         group = `Common name`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 18) +
  scale_color_manual(values = species_colors) +  # Use our custom colors
  labs(title = "Monthly mean relative abundance trends of gull species (2014-2024)",
       x = "Month",
       y = "Mean relative abundance",
       color = "Species") +
  scale_y_continuous(breaks = seq(from = 0, to = 4, by = 0.5))+
  theme_minimal(base_size = 14) +  # Larger base font size
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),  # Italic species names
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))  # Larger legend symbols

print(month_plot)

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of gulls.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot)
dev.off()

#Logarithmic scaling:
month_plot2 <- month_plot +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10),  # Custom breaks
    labels = scales::label_number(accuracy = 0.01)  # Formatting
  ) +
  labs(y = "Mean relative abundance (log scale)")

print(month_plot2)

# Warning messages:
#   1: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.
# 2: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of gulls (log-transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot2)
dev.off()

# Prepare year data for gull species
year_data <- gulls_terns %>%
  filter(`Common name` %in% gull_species) %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  mutate(Year = gsub("Abundance in ", "", Year))

# Create a custom color palette with 5 distinct colors
species_colors <- colorRampPalette(brewer.pal(11, "Paired"))(length(gull_species))
names(species_colors) <- gull_species

# Year plot
year_plot <- ggplot(year_data,
                    aes(x = Year, y = Abundance,
                        color = `Common name`,
                        group = `Common name`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 18) +
  scale_color_manual(values = species_colors) +  # Same colors as month plot
  labs(title = "Annual mean relative abundance trends of gull species (2014-2024)",
       x = "Year",
       y = "Mean relative abundance",
       color = "Species") +
  scale_y_continuous(breaks = seq(from = 0, to = 2, by = 0.2))+
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(year_plot)

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of gulls.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot)
dev.off()

#Logarithmic scaling:
year_plot2 <- year_plot +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10),  # Custom breaks
    labels = scales::label_number(accuracy = 0.01)  # Formatting
  ) +
  labs(y = "Mean relative abundance (log scale)")
  #annotation_logticks(sides = "l")

print(year_plot2)

# Warning messages:
#   1: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.
# 2: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of gulls (log-transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot2)
dev.off()


#FOR TERNS

#The terns are NOT in the genera Chroicocephalus, Ichthyaetus and Larus

# Get common names as character vector
tern_species <- gulls_terns %>%
  filter(!grepl("Chroicocephalus|Ichthyaetus|Larus", `Scientific Name`)) %>%
  pull(`Common name`) %>%
  as.character()

# Print the result
tern_species

# [1] "Whiskered Tern"      "Gull-billed Tern"    "Caspian Tern"        "Bridled Tern"        "River Tern"
# [6] "Common Tern"         "Little Tern"         "Lesser Crested Tern" "Great Crested Tern"  "Sandwich Tern"

# Prepare month data for tern species
month_data <- gulls_terns %>%
  filter(`Common name` %in% tern_species) %>%
  select(`Common name`, starts_with("Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  mutate(Month = gsub("Abundance in ", "", Month),
         Month = factor(Month, levels = month.abb)) %>%
  filter(!is.na(Month))

# Create a custom color palette with 10 distinct colors
species_colors <- colorRampPalette(brewer.pal(12, "Paired"))(length(tern_species))
names(species_colors) <- tern_species

# Month plot
month_plot <- ggplot(month_data,
                     aes(x = Month, y = Abundance,
                         color = `Common name`,
                         group = `Common name`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 18) +
  scale_color_manual(values = species_colors) +  # Use our custom colors
  labs(title = "Monthly mean relative abundance trends of tern species (2014-2024)",
       x = "Month",
       y = "Mean relative abundance",
       color = "Species") +
  scale_y_continuous(breaks = seq(from = 0, to = 16, by = 1))+
  theme_minimal(base_size = 14) +  # Larger base font size
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),  # Italic species names
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))  # Larger legend symbols

print(month_plot)

#Logarithmic scaling:
month_plot2 <- month_plot +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10),  # Custom breaks
    labels = scales::label_number(accuracy = 0.01)  # Formatting
  ) +
  labs(y = "Mean relative abundance (log scale)")

print(month_plot2)

# Warning messages:
#   1: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.
# 2: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of terns.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot)
dev.off()

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of terns (log-transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot2)
dev.off()

# Prepare year data for tern species
year_data <- gulls_terns %>%
  filter(`Common name` %in% tern_species) %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  mutate(Year = gsub("Abundance in ", "", Year))

# Create a custom color palette with 10 distinct colors
species_colors <- colorRampPalette(brewer.pal(11, "Paired"))(length(tern_species))
names(species_colors) <- tern_species

# Year plot
year_plot <- ggplot(year_data,
                    aes(x = Year, y = Abundance,
                        color = `Common name`,
                        group = `Common name`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 18) +
  scale_color_manual(values = species_colors) +  # Same colors as month plot
  labs(title = "Annual mean relative abundance trends of tern species (2014-2024)",
       x = "Year",
       y = "Mean relative abundance",
       color = "Species") +
  scale_y_continuous(breaks = seq(from = 0, to = 11, by = 1))+
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(year_plot)

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of terns.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot)
dev.off()

#Logarithmic scaling:
year_plot2 <- year_plot +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10),  # Custom breaks
    labels = scales::label_number(accuracy = 0.01)  # Formatting
  ) +
  labs(y = "Mean relative abundance (log scale)")
#annotation_logticks(sides = "l")

print(year_plot2)

# Warning messages:
#   1: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.
# 2: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of terns (log-transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot2)
dev.off()



##FOR THE MOST ABUNDANT MIGRATORY SPECIES

#Migratory species dataframe
migratory <- subset(species2, `Migratory code` %in% c("I-BYM","I-MYM","I-BYM/I-MYM","R-MYM",
                                                "R-BYM","R-BYM/R-MYM","V"))
#Including vagrants as all of them are migrants
length(migratory$`Common name`)
#168 species are confirmed migratory species from the above table
table(migratory$Rarity)
# Common     Rare Uncommon
# 45       80       43
#Save this table:
write.csv(migratory, "new/migratory species - latest.csv")

#Do the same for resident birds:
unique(species$`Migratory code`)
# [1] "R-BYM"       "V"           "I-BYM"       "R-R"         "I-BYM/I-MYM" "I-MYM"       "R-R/R-MYM"   "R-R/R-BYM"
# [9] "R-MYM"       "R-BYM/R-MYM" "R-CM/CR"     "I-R"
#Only I-R and I-R fits for resident birds
resident <- subset(species2, `Migratory code` %in% c("R-R","I-R"))

length(resident$`Common name`)
#51 species are confirmed resident species from the above table
table(resident$Rarity)
# Common Uncommon
# 48        3
write.csv(resident, "new/resident species - latest.csv")

# Get top 10 species by total monthly abundance
top_month_species <- migratory %>%
  select(`Common name`, starts_with("Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  group_by(`Common name`) %>%
  summarise(TotalAbundance = sum(Abundance)) %>%
  top_n(10, TotalAbundance) %>%
  pull(`Common name`)

# Prepare month data for top 10 species
month_data <- migratory %>%
  filter(`Common name` %in% top_month_species) %>%
  select(`Common name`, starts_with("Abundance in ")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Month",
               values_to = "Abundance") %>%
  mutate(Month = gsub("Abundance in ", "", Month),
         Month = factor(Month, levels = month.abb)) %>%
  filter(!is.na(Month))

# Create a custom color palette with 10 distinct colors
species_colors <- colorRampPalette(brewer.pal(12, "Paired"))(length(top_month_species))
names(species_colors) <- top_month_species

# Month plot
month_plot <- ggplot(month_data,
                     aes(x = Month, y = Abundance,
                         color = `Common name`,
                         group = `Common name`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 18) +
  scale_color_manual(values = species_colors) +  # Use our custom colors
  labs(title = "Monthly mean relative abundance trends of the most abundant migratory species (2014-2024)",
       x = "Month",
       y = "Mean relative abundance",
       color = "Species") +
  scale_y_continuous(breaks = seq(from = 0, to = 42, by = 3))+
  theme_minimal(base_size = 14) +  # Larger base font size
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),  # Italic species names
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))  # Larger legend symbols

print(month_plot)

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of most abundant migratory species.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot)
dev.off()

#Logarithmic scaling:
month_plot2 <- month_plot +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10),  # Custom breaks
    labels = scales::label_number(accuracy = 0.01)  # Formatting
  ) +
  labs(y = "Mean relative abundance (log scale)")

print(month_plot2)

# Warning messages:
#   1: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.
# 2: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.

#save as pdf in cmyk format:
pdf("new/month-wise abundance plot of the most abundant migratory species (log-transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(month_plot2)
dev.off()

# Get top 10 species by total yearly abundance
top_year_species <- migratory %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  group_by(`Common name`) %>%
  summarise(TotalAbundance = sum(Abundance)) %>%
  top_n(10, TotalAbundance) %>%
  pull(`Common name`)

# Prepare year data for top 10 species
year_data <- migratory %>%
  filter(`Common name` %in% top_year_species) %>%
  select(`Common name`, matches("Abundance in 20[0-9]{2}")) %>%
  pivot_longer(cols = -`Common name`,
               names_to = "Year",
               values_to = "Abundance") %>%
  mutate(Year = gsub("Abundance in ", "", Year))

# Create a custom color palette with 10 distinct colors
species_colors <- colorRampPalette(brewer.pal(11, "Paired"))(length(top_year_species))
names(species_colors) <- top_year_species

# Year plot
year_plot <- ggplot(year_data,
                    aes(x = Year, y = Abundance,
                        color = `Common name`,
                        group = `Common name`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 18) +
  scale_color_manual(values = species_colors) +  # Same colors as month plot
  labs(title = "Annual mean relative abundance trends of the most abundant migratory species",
       x = "Year",
       y = "Mean relative abundance",
       color = "Species") +
  scale_y_continuous(breaks = seq(from = 0, to = 45, by = 3))+
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    legend.text = element_text(size = 11, face = "italic"),
    legend.title = element_text(size = 12),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(year_plot)

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of the most abundant migratory species.pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot)
dev.off()

#Logarithmic scaling:
year_plot2 <- year_plot +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10),  # Custom breaks
    labels = scales::label_number(accuracy = 0.01)  # Formatting
  ) +
  labs(y = "Mean relative abundance (log scale)")
#annotation_logticks(sides = "l")

print(year_plot2)

# Warning messages:
#   1: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.
# 2: In scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = scales::label_number(accuracy = 0.01)) :
#   log-10 transformation introduced infinite values.

#save as pdf in cmyk format:
pdf("new/year-wise abundance plot of the most abundant migratory species (log-transformed).pdf", width = 20/1.5, height = 12/1.5,colormodel = "cmyk")
print(year_plot2)
dev.off()

#See the number of species in each class of migratory status:
table(species$`Migratory status`)
  








