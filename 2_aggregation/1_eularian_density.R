#########################################################################
## Creates eularian analyses from the MINDZ outputs                    ##
## Determine at the last time step in a grid of a specific resolution  ##
## the number of particles for each pixel of the grid.                 ##
## Inputs : netcdf files, each presenting position of particles        ##
## for several time steps.                                             ##
## Outputs : R files, each presenting densities for several time steps.##
##                                                                     ##
#########################################################################


#### initialisation ####
setwd(".../2_aggregation")

library(tidyverse) # data manipulation  
library(terra)     # raster manipulation
library(tidync)    # netcdf (raster) manipulation

# Set the path where the ncdf MINDZ output data are located :
folder_path <- "./mindz_outputs"


# Get a list of files in the folder :
all_files <- list.files(folder_path)

# If it is young finmarchicus inputs, just look at the 150 first meters depth 
# (as they never go deeper) :
quid <- substr(all_files[1], 1, 2)
if (quid == "YF"){max_dep = 150}else{max_dep = 500}

# Loop for all files : 
current_file = all_files[1] #to debug

# NULL raster which will be the pattern of all density rasters :
raster_template <- rast(
  xmin       = -71.1,
  xmax       = -50.7,
  ymin       = 41,
  ymax       = 52.5,
  resolution = 0.03,
  crs        = "EPSG:4326"
)


#-- Loop for all input file :
for (current_file in all_files) { 
  
  # Print the actual file analysed :
  print( paste('||TIME : ', which(all_files == current_file), ' / ', length(all_files), ', : ', current_file))
  
  
  #-- extract data
  # file path :
  nc_file <-  paste0(folder_path, '/', current_file)
  
  # get the time steps :
  time_step <- tidync(nc_file) |> # open the file
    tidync::activate("D2")     |> # activate the "time" variable
    hyper_tibble()             |> # change into a tibble with 1 column
    pull()                        # select the first column -> change into a vector
  
  # If we want to get the real dates :
  # origin <- as.POSIXct("1950-01-01 00:00:00", tz = "UTC")
  # dates <- origin + as.numeric(time_step)
  
  t = time_step[length(time_step)] # just keep the last time step
  
  # open nc file and transform it into tibble :
  pts <- tidync(nc_file)                              |> # open the file
    tidync::activate("D2")                            |> # activate the "time" variable
    tidync::activate("D0,D1,D2")                      |> # activate the 3 dims (D0 is the particle, D1 is useless, D2 time)
    hyper_tibble(select_var = c("lon", "lat", "zpo", "bdep")) |> # select the desired variables
    filter(zpo <= max_dep)                               # remove depth data under 500m (or 150m)
  
  
  pts <- pts |>
    filter(time == t)                                     |>                                 
    mutate(depth_bin = ceiling(zpo / 50) * 50)            |> # assign the depth bin
    vect(geom = c("lon", "lat"), crs = "EPSG:4326")          # spatialise the tibble
  
  # Transform the tibble into a raster, counting nb a particles for each lon lat dpth_bin :
  the_r        <- rasterize(pts, raster_template, fun = "count", by = "depth_bin")
  names(the_r) <- seq(50, 500, by = 50)[1:length(names(the_r))]
  rm(pts)
  
  
  #-- change into density of the densest depth bin :
  # Function that takes the biggest density of all dpth bins :
  bloup <- function(x){ 
    if (length(x) == length(which(is.na(x)))){
      NA
    } else {
      max(x, na.rm = TRUE)
    }
  }
  
  # Aggregate the raster to find the maximum value across the 'nlayer' dimension :
  max_raster <- aggregate(the_r, fact=c(1, 1, max_dep/50), fun=bloup)
  rm(the_r)
    
  
  
  #-- Export the raster
  #filename <- paste0("test_LH0j15", ".tif")
  filename <- paste0("./density_outputs/fingrid_", substr(current_file, 1, 3),
                     "/fingrid_", tools::file_path_sans_ext(current_file), ".tif")
  writeRaster(max_raster, filename, overwrite = TRUE)
}
