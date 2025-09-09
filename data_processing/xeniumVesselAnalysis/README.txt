README: Cell Data Processing and Grid Mapping

Overview

This project processes spatial cell data from a Xenium experiment. The primary goal of this R script is to load pre-clustered cell data, isolate cells within a specific rectangular region, and then map these cells onto a 200x200 discrete grid. This process preserves the spatial arrangement of the cells and prepares the data for downstream applications, such as agent-based modeling (ABM).

Data Source 🔬

    File: XE1_xeCell_clustered.h5ad

    Origin: This file contains processed and clustered spatial transcriptomics data from a Xenium experiment (Sample XE1). The original processing was performed in Python using Scanpy and Squidpy, as detailed in the associated Jupyter Notebook (01_processing_Xenium_outputs.ipynb). The data was downloaded from the project's Zenodo repository.

Script Workflow ⚙️

    Data Loading: The script begins by loading the .h5ad file into R using the anndata package. It extracts the spatial coordinates (x, y) and the broad cell type annotations for each cell.

    Visualization (Full Dataset): Two initial plots of the entire tissue slice are generated and saved:

        vessels.tiff: Highlights Endothelial cells in red against all other cells in black. A green rectangle indicates the region of interest.

        celltypes.tiff: Shows all cells colored by their specific cell type.

    Region Subsetting: The script filters the data to include only the cells located within the rectangular region of interest (x: 4000-8000, y: 2000-6000).

    Grid Mapping: The filtered cells are mapped from their continuous spatial coordinates onto a 200x200 discrete grid using a "scale, snap, and resolve" algorithm:

        Scale & Snap: Each cell's coordinates are normalized and scaled to fit the grid, then rounded to the nearest integer grid point.

        Collision Resolution: Since multiple cells can be assigned to the same grid point, an iterative process finds the nearest unoccupied grid location for any "collided" cells, ensuring a unique position for every cell.

    Output Generation: The script produces the final outputs based on this grid mapping.

Outputs 📊

The script generates the following files in the ~/Downloads/XE1/ directory:

    vessels.tiff: A plot of the full dataset showing the location of endothelial cells.

    celltypes.tiff: A plot of the full dataset showing the location of all broad cell types.

    vessels_grid.tiff: A raster plot visualizing the final 200x200 grid, showing the location of endothelial cells (red) and all other cells (black) within the selected region.

    XE1_vessels.txt: A tab-separated text file containing the final grid coordinates (grid_x, grid_y) for only the endothelial cells. This file is formatted without headers for direct use as an input for an agent-based model.
