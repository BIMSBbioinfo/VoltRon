# VoltRon 0.5.0

-   `registerSpatialData` now adjusts affine/homography transformation matrices for prior rotations
    performed interactively in the Shiny application, and `interactive = FALSE` returns the computed 
    mapping in `mapping_parameters$mapping` (#320).
-   `vrNeighbourhoodEnrichment` now performs neighborhood enrichment in C++/Rcpp, and `combine.assays = TRUE` 
    conducts a single neighborhood enrichment test across all assays (#318).
-   Moved `saveVoltRon` and `loadVoltRon` functions to `VoltRonStore` v0.2.0 (#321).
-   Added `importCardinal` (experimental) for importing mass spectrometry imaging (metabolomics) data from 
    Cardinal `MSImagingExperiment` objects as pixel-based `tile` assays (#319).
-   Added `getEmbeddingImage` (experimental) to add a color-coded embedding, e.g. the first three principal 
    components as RGB, to the image of a `tile` assay (#319).
-   `anndata` R package is now fully deprecated, `anndataR` is used instead. `as.AnnData` now writes `.zarr` 
    files with `anndataR` (Zarr v3) instead of the Python `anndata` module. Python is only used if `create.ometiff = TRUE`. 
    Deprecated `as.Zarr` and `as.OmeZarr`, use `ome_write` of the [romeo](https://github.com/Huber-group-EMBL/romeo) 
    package instead. The Basilisk environment now uses Python 3.12, Zarr v3 and `ome-zarr` 0.19 (#327).
-   `getPCA` and `getUMAP` now use `scrapper` instead of `BiocSingular` and `uwot`, and `n.workers` sets the 
    number of threads (half of the cores by default) (#328).

# VoltRon 0.4.0

-   `registerSpatialData` now rasterizes the spatial points (cells, spots) of assays 
    with no images into images before alignment (#309).
-   The B-spline (SimpleITK) transformation in a registration mapping is now stored as
    plain Elastix transform parameters instead of `TransformixImageFilter` pointers. 
    Mapping for observations is defined using `SimpleITK::InvertDisplacementFieldImageFilter` (#311).
-   Added `importMERFISH` function for importing Vizgen MERSCOPE (MERFISH) data. Cell boundaries are 
    detected automatically as either a single parquet file or a folder of HDF5 files, and 
    both cell boundaries (`import_segments`) and transcripts (`import_molecules`) are optional (#313).
-   Added `"LDDMM (RSTalign)"` (experimental) as a non-rigid (fine) registration method in 
    `registerSpatialData` for aligning points only. It runs the LDDMM engine of 
    [STalign](https://github.com/JEFworks-Lab/STalign) as implemented in the 
    [RSTalign](https://github.com/BIMSBbioinfo/RSTalign) package (a suggested package) after the 
    coarse alignment (#316).
    
# VoltRon 0.3.3

-   Added info about alignment accuracy on the Shiny app (#306)
-   Multithreading for OpenCV and SimpleITK can be performed using, e.g. 
    ``options(`VoltRon.nthreads` = 4)`` (#307).

# VoltRon 0.3.2

-   Intersection and Bhattacharyya measures are deprecated where SSIM and
    Matte's MI are used only after registration.
-   add support for czi images.

# VoltRon 0.3.1

-   Both x and y coordinates of SIFT/ORB landmarks are now checked after 
    alignment with `registerSpatialData`.  
-   Intersection, Bhattacharyya, and newly added Structural Similarity index
    measure are now calculated for chunks/tiles of image pairs. The "local SSIM"
    per each tile are provided to report on the local alignment quality.
    Aggregate values of these three measures are also used to report on the 
    global alignment score.

# VoltRon 0.3.0

-   `registerSpatialData` now allows registering assays with no images. In case of either one of the assays, 
    do not have images, assays can be registered with only the manual approach. 
-   The Shiny interface for `registerSpatialData` now reports on the accuracy of the alignment using multiple
    metrics such as Intersection, Bhattacharyya and Matte's Mutual Information.
-   An image-free alignment tutorial has been added where DBIT-Seq and a QuPath processed mIF experiment are
    aligned using manually selected landmarks.
-   `transferData` now allows integrating single cell data object (`Seurat` or `SingleCellExperiment`)
    for transfering features (e.g. gene expression) or metadata features (e.g. cell types, annotations).
-   Now `importImageData` and `importQuPathIF` functions only work with segments already converted to a
    list by the user, or the `generateSegments` function whose argument is an **sf** object. 
-   The `formAssay` function now accepts only segments without the user manually generating coordinates 
    (or centroids).
-   The `name` argument in functions like `vrImages`, `vrCoordinates` and `vrSegments` is replaced
    with `spatial` which is the name of the spatial coordinate system of the assay, spatial object. 
-   The `formImage` function is replaced with `formSpatial` to avoid confusion. 
    
# VoltRon 0.2.6

-   Fix anndataR conversion by removing `var_names` and `obs_names` arguments and
    fix other faulty arguments

# VoltRon 0.2.5

-   Added instructions to install VoltRon from [R-universe](https://bimsbbioinfo.r-universe.dev/VoltRon).
-   Added instructions to install SimpleITK binaries from [BIMSBbioinfo/SimpleITKRInstaller](https://github.com/BIMSBbioinfo/SimpleITKRInstaller/releases).

# VoltRon 0.2.3

-   Non-rigid fine alignment with SimpleITK combined with landmark-based manual coarse alignment. Now, `registerSpatialData` function will let users to select **BSpline (SimpleITK)** method for non-rigid alignment when **Non-Rigid** methods selected.

# VoltRon 0.2.2

-   Non-rigid fine alignment (with OpenCV coarse alignment) using SimpleITK

    <https://bioinformatics.mdc-berlin.de/VoltRon/registration.html#Non-Rigid_Alignment>

-   Added 'channels' arguement to `ImportImageData` to parse only requested channels from OME-TIFF files.

    <https://bioinformatics.mdc-berlin.de/VoltRon/importingdata.html#OME-TIFF>

-   Multi-omic clustering with multiple feature sets and tutorials (Xenium + mIF) upon registration

    <https://bioinformatics.mdc-berlin.de/VoltRon/multiomic.html#Xenium_+_IF_Tonsil_Data>

-   Added `importQuPathIF` function to generate QuPath processed images and import spatial proteomics assays as a VoltRon objects

    [https://bioinformatics.mdc-berlin.de/VoltRon/importingdata.html#Multiplex_IF\_(QuPath)](https://bioinformatics.mdc-berlin.de/VoltRon/importingdata.html#Multiplex_IF_(QuPath)){.uri}

-   Building spatial neighborhood graphs and proximity analysis across multiple entities (e.g. molecules vs cells)

    <https://bioinformatics.mdc-berlin.de/VoltRon/multiomic.html#Hot_Spot_Analysis>
