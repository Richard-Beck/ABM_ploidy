# Load the library
library(anndata)

# Load your .h5ad file (replace with your actual file path)
adata <- read_h5ad("~/Downloads/XE1/XE1_xeCell_clustered.h5ad")

# Extract the spatial coordinates
spatial_coords <- as.data.frame(adata$obsm[['spatial']])
colnames(spatial_coords) <- c("x", "y")

# Extract the cell type information
celltype_info <- as.data.frame(adata$obs$celltype_broad)
colnames(celltype_info) <- "celltype_broad"

# Combine into a single data frame
plot_data <- cbind(spatial_coords, celltype_info)
plot_data$endothelial <- plot_data$celltype_broad=="Endothelial"

# Now you can use this data frame to plot with ggplot2 or any other R plotting library
# For example:
library(ggplot2)
p <- ggplot(plot_data, aes(x = x, y = y)) +
   geom_point(size = 0.1,aes(color = endothelial)) +
  geom_rect(xmin=4000,xmax=8000,ymin=2000,ymax=6000,color="green",fill=NA)+
   scale_color_manual(values=c("black","red"))+
   theme_classic()

region <- plot_data[plot_data$x>4000&plot_data$x<8000&plot_data$y>2000&plot_data$y<6000,]

ggsave("~/Downloads/XE1/vessels.tiff",plot=p,width=10,height=10,units="in") 

p <- ggplot(plot_data, aes(x = x, y = y, color = celltype_broad)) +
  geom_point(size = 0.1) +
  theme_classic()

ggsave("~/Downloads/XE1/celltypes.tiff",plot=p,width=10,height=10,units="in") 



# First, make sure you have the necessary packages
# install.packages("dplyr")
# install.packages("FNN")

library(dplyr)
library(FNN)
#install.packages("FNN")
# --- 1. Simulate your data ---
# Replace this with your actual data frame of 36k cells
# It should have columns 'x' and 'y'
set.seed(42)
cell_data <- region

# --- 2. Set up the grid ---
GRID_SIZE <- 200
grid_points <- expand.grid(grid_x = 0:(GRID_SIZE - 1), grid_y = 0:(GRID_SIZE - 1))
unoccupied_sites <- rep(TRUE, nrow(grid_points)) # A tracker for available sites

# --- 3. Scale and Snap cells to the grid ---
# This performs steps 1, 2, and 3 of the algorithm
snapped_cells <- cell_data %>%
  mutate(
    # Normalize to [0, 1]
    norm_x = (x - min(x)) / (max(x) - min(x)),
    norm_y = (y - min(y)) / (max(y) - min(y)),
    # Scale to grid and round
    grid_x = round(norm_x * (GRID_SIZE - 1)),
    grid_y = round(norm_y * (GRID_SIZE - 1))
  )

done <- FALSE

while(!done){
  # --- 4. Resolve Collisions ---
  # Identify unique and duplicate assignments
  snapped_cells <- snapped_cells %>%
    group_by(grid_x, grid_y) %>%
    mutate(collision_id = row_number()) %>%
    ungroup()
  
  # Separate the cells that landed on a unique spot from the ones that collided
  final_mapping <- snapped_cells %>% filter(collision_id == 1)
  collisions <- snapped_cells %>% filter(collision_id > 1)
  
  # Mark the occupied sites
  occupied_indices <- final_mapping$grid_y * GRID_SIZE + final_mapping$grid_x + 1
  unoccupied_sites[occupied_indices] <- FALSE
  
  # Find new homes for the collided cells
  if (nrow(collisions) > 0) {
    # Get coordinates of unoccupied grid points
    available_grid_points <- grid_points[unoccupied_sites, ]
    
    # Find the single nearest available grid point for each collided cell
    # knnx.index returns a matrix of indices of the nearest neighbors
    nearest_indices <- FNN::knnx.index(
      data = available_grid_points,
      query = collisions[, c("grid_x", "grid_y")],
      k = 1
    )
    
    # Assign the new coordinates
    new_positions <- available_grid_points[nearest_indices, ]
    collisions$grid_x <- new_positions$grid_x
    collisions$grid_y <- new_positions$grid_y
    
    # Append the re-mapped cells to the final list
    final_mapping <- bind_rows(final_mapping, collisions)
  }
  
  # 'final_mapping' now contains your 36k cells mapped to unique grid points
  print(head(final_mapping))
  cat("Total cells mapped:", nrow(final_mapping), "\n")
  cat("Unique locations:", nrow(distinct(final_mapping, grid_x, grid_y)), "\n")
  if(nrow(final_mapping)==nrow(distinct(final_mapping, grid_x, grid_y))) done <- TRUE
  snapped_cells <- final_mapping
}

plot(final_mapping$x,final_mapping$grid_x)
plot(final_mapping$y,final_mapping$grid_y)

p <- ggplot(final_mapping, aes(x = grid_x, y = grid_y, fill = endothelial)) +
  geom_raster() +
  theme_classic() +
  scale_fill_manual(values=c("black","red"))

ggsave("~/Downloads/XE1/vessels_grid.tiff",plot=p,width=10,height=10,units="in") 

abm_vessels <- final_mapping[final_mapping$endothelial,c("grid_x","grid_y")]
write.csv(abm_vessels,"~/Downloads/XE1/XE1_vessels.txt",sep="\t",row.names = F,col.names = F)
