# Note: This script uses pre-processed 15-day stacks (UTM 18) 
# generated from 2023 Barnegat Bay ROMS data.

#run this line to obtain the PositionR package:
devtools::install_github("jakebrownscombe/positionR", force = TRUE)

library(positionR)
library(raster)
library(sf)
library(dplyr)
library(ggplot2)
library(terra)
library(tidyterra)
library(viridis)
library(readxl)

# Load the depth mask
my_depth_masked <- terra::rast("data/Barnegat_Depth_Mask.tif")

# Load the 15-day stacks
temp_stack <- terra::rast("data/Barnegat_15Day_Temp.tif")
salt_stack <- terra::rast("data/Barnegat_15Day_Salt.tif")
vel_stack  <- terra::rast("data/Barnegat_15Day_Vel.tif")

# helper function: pulls the actual value out of terra::extract's table format (for simulation)
get_val <- function(x) {
  if (is.null(x)) return(NA)
  val <- as.numeric(unlist(x))
  if (length(val) == 0) return(NA)
  return(val[1])
}

#set simulation to UTM 18
UTM_CRS <- "EPSG:26918"


# create a lightweight version of the map just for placing stations
# converting to legacy format for positionR compatibility
my_depth_coarse <- terra::aggregate(my_depth_masked, fact = 2, fun = mean)
my_depth_legacy_coarse <- raster::raster(my_depth_coarse)
my_depth_legacy <- raster::raster(my_depth_masked)
my_depth_legacy <- raster::readAll(my_depth_legacy)


# load the hydrophone data
stations_regular <- read_excel("data/Hydrophones2.xlsx")

# add the time metadata (required for the simulation functions)
stations_regular <- stations_regular %>%
  mutate(
    start = as.POSIXct("2023-07-05", tz="UTC"),
    end = as.POSIXct("2023-07-20", tz="UTC")
  )


# this tells the DE model exactly how deep each of the 8 stations are
stations_regular$raster_value <- get_val(terra::extract(my_depth_masked, 
                                                        cbind(stations_regular$x, stations_regular$y)))




#Calc Distances
#determines how far a fish would have to swim to get from one receiver to another. 
#It takes depth raster and locations of receiver stations and makes a table listing the calculated distances
#for every possible pair of stations. Probability of a fish being detected by a receiver 50 km away
#is zero so this tells the function to stop calculating the cost distance between station pairs that 
#are 30km apart. Cost distance calculates the shortest path from point A to B through water avoiding land. 
#Moving through water has zero cost but moving through land has infinite cost so the algorithm is forced to 
#find a route around the land. 

station_distances <- calculate_station_distances(
  raster = my_depth_legacy,
  receiver_frame = stations_regular,  # Using regular array for analysis
  station_col = "station_id",
  max_distance = 30000  # 30 km maximum distance
)

#DE model
#Detection efficiency is the probability that a fish is successfully detected by a receiver. 
#It specifies detection ranges (50% and 5% probability) for both shallow (min_depth) and deep (max_depth) areas, 
#simulating how environmental factors affect signal strength.

logistic_DE <- create_logistic_curve_depth(
  min_depth = 1,           # Minimum depth (m)
  max_depth = 35,          # Maximum depth (m)
  d50_min_depth = 400,     # 50% detection range at min depth (m)
  d95_min_depth = 800,     # 5% detection range at min depth (m)
  d50_max_depth = 750,     # 50% detection range at max depth (m)
  d95_max_depth = 1500,    # 5% detection range at max depth (m)
  plot = TRUE,
  return_model = TRUE,
  return_object = TRUE
)

#predict
#Applies the DE model to the station_distances data. 
#It uses the calculated cost distance (dist_m) and the depth at the station (depth_m) to predict the 
#probability of detection (DE_pred) between any two stations.

station_distances$DE_pred <- stats::predict(
  logistic_DE$log_model,
  newdata = station_distances %>%
    rename(dist_m = cost_distance) %>%
    mutate(depth_m = abs(raster_value)),
  type = "response"
)

start_time <- as.POSIXct("2023-07-05 00:00:00", tz = "UTC")


# the biased random walk
# biological preferences
T_opt <- 24.5     # ideal temp
S_opt <- 30.0     # ideal salinity 
V_opt <- 0.2     # ideal velocity 

# sensitivity
# these turn the difference in units into meters
k_t <- 150   # adds 100m for every degree away from T_opt
k_s <- 50    # adds 50m for every PSU away from S_opt
k_v <- 500   # adds 500m for every m/s away from V_opt

# movement
base_step   <- 300  # base "cruise" speed per 10 mins
noise_range <- 100   # randomness (+/- 100m)
n_steps     <- 2166

#starting locations of sharks (release sites)
  
  start_locations <- data.frame(
    site_id = 1:5,
    x = c(578638.63, 576582.15, 570843.79, 566310.95, 559473.18), 
    y = c(4429137.75, 4417068.61, 4402501.20, 4386473.25, 4373137.79)
  )



#choose how many shark paths
n_sharks <- 1  
all_tracks <- list() # A container to hold each shark's data

for (i in 1:n_sharks) {
  
  # this logic picks Site 1 for Shark 1, Site 2 for Shark 2... 
  # and loops back to Site 1 for Shark 6.
  #site_idx <- 3 #uncomment this line if you want to release it at specific release site
  site_idx <- ((i - 1) %% nrow(start_locations)) + 1
  
  # reset storage for each shark
  tx <- rep(NA, n_steps); ty <- rep(NA, n_steps)
  t_val <- rep(NA, n_steps); s_val <- rep(NA, n_steps); v_val <- rep(NA, n_steps)
  
  # dynamic starting point
  tx[1] <- start_locations$x[site_idx]
  ty[1] <- start_locations$y[site_idx]
  
  # movement logic 
  for (t in 2:n_steps) {
    current_hour_idx <- min(ceiling(t / 6), 361)
    current_pt <- cbind(tx[t-1], ty[t-1])
    
    c_temp <- get_val(terra::extract(temp_stack[[current_hour_idx]], current_pt))
    c_salt <- get_val(terra::extract(salt_stack[[current_hour_idx]], current_pt))
    c_vel  <- get_val(terra::extract(vel_stack[[current_hour_idx]], current_pt))
    
    sumrate <- (abs(c_temp - T_opt) * k_t) + (abs(c_salt - S_opt) * k_s) + (abs(c_vel - V_opt) * k_v)
    
    random_angle <- runif(1, 0, 2*pi)
    total_jump   <- base_step + runif(1, -noise_range, noise_range) + sumrate
    
    # Ten-point land check to avoid jumping over land
    pcts <- seq(0.1, 1.0, by = 0.1)
    check_depths <- sapply(pcts, function(p) {
      get_val(terra::extract(my_depth_masked, cbind(tx[t-1] + cos(random_angle) * (total_jump * p), 
                                                    ty[t-1] + sin(random_angle) * (total_jump * p))))
    })
    
    if (all(!is.na(check_depths))) {
      tx[t] <- tx[t-1] + cos(random_angle) * total_jump
      ty[t] <- ty[t-1] + sin(random_angle) * total_jump
    } else {
      tx[t] <- tx[t-1]; ty[t] <- ty[t-1]
    }
    
    t_val[t] <- c_temp; s_val[t] <- c_salt; v_val[t] <- c_vel
  }
  
  # save this shark
  all_tracks[[i]] <- data.frame(
    path_id = i, # This labels Shark 1, Shark 2, etc.
    release_site = site_idx,
    step = 1:n_steps,
    x = tx, y = ty,
    temp = t_val, salt = s_val, vel = v_val,
    time = start_time + (1:n_steps * 600)
  )
  
  # progress line for long simulations 
  if(i %% 5 == 0) print(paste("Finished Shark:", i, "of", n_sharks))
  
}

# combine all sharks into one big table
track_data <- do.call(rbind, all_tracks)

#Creating the raster of bb and setting up the detection range
roms_full_bay_temp <- temp_stack[[200]]

# name the layer so the plot knows what to fill
names(roms_full_bay_temp) <- "temperature"


# convert track and stations to spatial objects for distance math
track_sf <- sf::st_as_sf(track_data, coords = c("x", "y"), crs = UTM_CRS)
stations_sf <- sf::st_as_sf(stations_regular, coords = c("x", "y"), crs = UTM_CRS)

# calculate distances between every fish step and every station
# This creates a matrix where rows = steps and columns = stations
dist_matrix <- sf::st_distance(track_sf, stations_sf)

# add detection column & metadata
track_data$detected <- apply(dist_matrix, 1, function(d) any(as.numeric(d) < 800))
track_data <- track_data %>% 
  mutate(true_time = as.POSIXct(time, tz = "UTC"), hour = as.numeric(format(true_time, "%H")))



# Create a detection dataframe
# the fish is detected if it's within 800 meters of ANY station
# You can change 800 to match the specific tag/receiver range
detection_range <- 800 

custom_detections <- data.frame(
  step = track_data$step,
  detected = apply(dist_matrix, 1, function(d) any(as.numeric(d) < detection_range))
)

# filter for only the steps where the fish was actually heard
detection_points_sf <- track_data %>%
  dplyr::mutate(detected = custom_detections$detected) %>%
  dplyr::filter(detected == 1) %>%
  sf::st_as_sf(coords = c("x", "y"), crs = UTM_CRS)


#plotting the map
#to mask the land in the plot
# align the depth mask with the temperature map
mask_resampled <- terra::resample(my_depth_masked, roms_full_bay_temp)

# apply the mask: keep temp where depth > 0, set everything else to NA (transparent)
roms_full_bay_temp <- terra::mask(roms_full_bay_temp, mask_resampled)



# create the plot
p <- ggplot() +
  # background: Temperature Map
  # Using 'magma' scale: Darker/Purple = Cold, Yellow/White = Hot
  geom_spatraster(data = roms_full_bay_temp, aes(fill = temperature)) +
  
  # the Tracks (colored by shark ID)
  geom_sf(data = track_data %>% 
            sf::st_as_sf(coords = c("x", "y"), crs = UTM_CRS) %>% 
            dplyr::group_by(path_id, release_site) %>% # Important for multiple sharks!
            dplyr::summarise(do_union = FALSE) %>% 
            sf::st_cast("LINESTRING"),
          color = "black", linewidth = 0.4) +
  
  # Detections (fixed color: cyan)
  geom_sf(data = detection_points_sf, color = "cyan", size = 2) +
  
  # Receivers (fixed color: green)
  geom_sf(data = stations_sf, color = "green", size = 2, shape = 17) +
  
  # color/fill scales
  scale_fill_viridis_c(name = "Temperature (°C)", option = "magma", na.value = "transparent") + 
  

  scale_color_brewer(name = "Shark ID", palette = "Set1") +
  
  # Spatial Settings
  coord_sf(crs = UTM_CRS) +
  labs(title = "Shark Biased Random Walk Analysis",
       subtitle = "Black Line: Single Shark Path | Cyan: Detections | Green: Receivers",
       #subtitle = paste0("Mean Temp: ", round(mean(track_data$temp, na.rm=T), 2), "°C | ",
                         #"Mean Salt: ", round(mean(track_data$salt, na.rm=T), 2), " PSU | ",
                         #"Mean Speed: ", round(mean(track_data$vel, na.rm=T), 2), " m/s"),
       x = "Longitude (°W)", y = "Latitude (°N)") +
  theme_minimal() 


# Display
print(p)


