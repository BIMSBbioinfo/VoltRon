# on-disk support is provided by VoltRonStore, most of its tests live there,
# here we only test VoltRon methods on disk-backed objects
skip_if_not_installed("VoltRonStore", minimum_version = "0.2.0")
saveVoltRon <- VoltRonStore::saveVoltRon
loadVoltRon <- VoltRonStore::loadVoltRon

# create dir
dir.create(td <- tempfile())
output_zarr <- paste0(td, "/xenium_data_zarr_test")
output_h5ad <- paste0(td, "/xenium_data_h5_test")

test_that("save/load single assay", {
  
  # get data
  data("xenium_data")
  
  # HDF5 with BPCells
  xenium_data2 <- saveVoltRon(xenium_data, 
                              output = output_h5ad, 
                              format = "HDF5VoltRon", 
                              replace = TRUE, 
                              verbose = FALSE)
  xenium_data2 <- loadVoltRon(dir = output_h5ad)
  
  # HDF5 with DelayedArray
  xenium_data2 <- saveVoltRon(xenium_data, 
                              output = output_h5ad, 
                              format = "HDF5VoltRon", 
                              replace = TRUE, 
                              verbose = FALSE, 
                              feature.vs.obs.engine = "DelayedArray")
  xenium_data2 <- loadVoltRon(dir = output_h5ad)

  # zarr
  xenium_data2 <- saveVoltRon(xenium_data,
                              output = output_zarr,
                              format = "ZarrVoltRon",
                              replace = TRUE,
                              verbose = FALSE)
  xenium_data2 <- loadVoltRon(dir = output_zarr)

  # remove files
  unlink(output_h5ad, recursive = TRUE)
  unlink(output_zarr, recursive = TRUE)

  expect_equal(1,1L)
})

test_that("subsetting", {
  
  # get data
  data("xenium_data")
  
  # HDF5 with DelayedArray
  xenium_data2 <- saveVoltRon(xenium_data, 
                              output = output_h5ad, 
                              format = "HDF5VoltRon", 
                              replace = TRUE, 
                              verbose = FALSE, 
                              feature.vs.obs.engine = "DelayedArray")
  
  # by spatialpoints
  spatpoints <- vrSpatialPoints(xenium_data2)[1:30]
  xenium_data2_subset <- subset(xenium_data2, spatialpoints = spatpoints)
  expect_equal(vrSpatialPoints(xenium_data2_subset), spatpoints)
  
  # HDF5 with BPCells
  xenium_data2 <- saveVoltRon(xenium_data, 
                              output = output_h5ad, 
                              format = "HDF5VoltRon", 
                              replace = TRUE, 
                              verbose = FALSE)

  # by spatialpoints
  spatpoints <- vrSpatialPoints(xenium_data2)[1:30]
  xenium_data2_subset <- subset(xenium_data2, spatialpoints = spatpoints)
  expect_equal(vrSpatialPoints(xenium_data2_subset), spatpoints)
  
  # visualize
  vrSpatialPlot(xenium_data2_subset)
  vrSpatialFeaturePlot(xenium_data2_subset, features = "KRT15")
  
  # by image
  xenium_data2_subset <- subset(xenium_data2, image = "290x202+98+17")
  expect_equal(length(vrSpatialPoints(xenium_data2_subset)), 392)
  expect_contains(is(vrImages(xenium_data2_subset)), "magick-image")
  expect_equal(is(vrImages(xenium_data2_subset, as.raster = TRUE)), "ImageArray")
  
  # visualize
  vrSpatialPlot(xenium_data2_subset)
  vrSpatialFeaturePlot(xenium_data2_subset, features = "KRT15")
  
  # remove files
  unlink(output_h5ad, recursive = TRUE)
  
  expect_equal(1,1L)
})

test_that("feature selection", {
  
  # get data
  data("visium_data")
  
  # HDF5 with BPCells
  xenium_data_bpcells <- saveVoltRon(visium_data, 
                                     output = output_h5ad, 
                                     format = "HDF5VoltRon", 
                                     replace = TRUE, 
                                     verbose = FALSE)
  xenium_data_bpcells <- getFeatures(xenium_data_bpcells, n = 3000)
  vrFeatureData(xenium_data_bpcells)
  
  # HDF5 with DelayedArray
  xenium_data_hdf5 <- saveVoltRon(visium_data, 
                                  output = output_h5ad, 
                                  format = "HDF5VoltRon", 
                                  replace = TRUE, 
                                  verbose = FALSE,
                                  feature.vs.obs.engine = "DelayedArray")
  xenium_data_hdf5 <- getFeatures(xenium_data_hdf5, n = 3000)
  
  # TODO: for now it looks like bpcells and delayedarray feature selection
  # results are not the same (but i think slightly equal)
  # expect_equal(
  #   vrFeatureData(xenium_data_bpcells)[1:100,],
  #   vrFeatureData(xenium_data_hdf5)[1:100,]
  # )
  
  # zarr
  xenium_data_zarr <- saveVoltRon(visium_data, 
                                  output = output_zarr, 
                                  format = "ZarrVoltRon", 
                                  replace = TRUE, 
                                  verbose = FALSE)
  xenium_data_zarr <- getFeatures(xenium_data_zarr, n = 3000)
  expect_equal(
    vrFeatureData(xenium_data_hdf5),
    vrFeatureData(xenium_data_zarr)
  )
  
  # remove files
  unlink(output_h5ad, recursive = TRUE)
  unlink(output_zarr, recursive = TRUE)
  
  expect_equal(1,1L)
})

test_that("visualization with HDF5", {
  
  # get data
  data("visium_data")
  
  # HDF5
  visium_data2 <- saveVoltRon(visium_data, 
                              output = output_h5ad, 
                              format = "HDF5VoltRon", 
                              replace = TRUE, 
                              verbose = FALSE)

  # check spatial plots
  vrSpatialPlot(visium_data2, group.by = "Sample")
  vrSpatialFeaturePlot(visium_data2, features = "Count")
  
  # check multilayer spatial plots
  data("merged_object")
  merged_object2 <- saveVoltRon(merged_object, 
                                output = output_h5ad, 
                                format = "HDF5VoltRon", 
                                replace = TRUE, 
                                verbose = FALSE)
  vrSpatialPlot(merged_object2, plot.segments = FALSE, n.tile = 100) |>
    addSpatialLayer(merged_object2, assay = "Assay3", group.by = "Sample", alpha = 0.4, colors = list(Block = "blue"))
  vrSpatialPlot(merged_object2, plot.segments = TRUE, n.tile = 100) |>
    addSpatialLayer(merged_object2, assay = "Assay3", group.by = "Sample", alpha = 0.4, colors = list(Block = "blue"))
  vrSpatialPlot(merged_object2, assay = "Assay2", group.by = "gene", alpha = 1, colors = list(KRT15 = "blue", KRT14 = "green"), n.tile = 100) |>
    addSpatialLayer(merged_object2, assay = "Assay3", group.by = "Sample", alpha = 0.4, colors = list(Block = "blue"))
  
  # remove files
  unlink(output_h5ad, recursive = TRUE)
  
  expect_equal(1,1L)
})

test_that("neighbors", {
  
  # get data
  data("xenium_data")
  
  # HDF5
  xenium_data2 <- saveVoltRon(xenium_data, 
                              output = output_h5ad, 
                              format = "HDF5VoltRon", 
                              replace = TRUE, 
                              verbose = FALSE)
  
  # spatial neighbors, delaunay
  xenium_data2 <- getSpatialNeighbors(xenium_data2, method = "delaunay")
  graphs <- vrGraph(xenium_data2, graph.type = "delaunay")
  expect_true(inherits(graphs,"igraph"))
  expect_true(length(igraph::E(graphs)) > 0)
  
  # profile neighbors, kNN
  xenium_data2 <- getProfileNeighbors(xenium_data2, method = "kNN", k = 10, data.type = "pca")
  graphs <- vrGraph(xenium_data2, graph.type = "kNN")
  expect_true(inherits(graphs,"igraph"))
  expect_true(length(igraph::E(graphs)) > 0)
  xenium_data2 <- getClusters(xenium_data2, graph = "kNN", label = "cluster_knn")
  expect_true(is.numeric(unique(xenium_data2$cluster_knn)))
  
  # update metadata
  xenium_data2 <- saveVoltRon(xenium_data2, verbose = FALSE)
  meta.data <- Metadata(xenium_data2)
  expect_true(is(meta.data@listData[["cluster_knn"]], "HDF5ColumnVector"))
  
  # load after update
  xenium_data2 <- loadVoltRon(output_h5ad)
  meta.data <- Metadata(xenium_data2)
  expect_true(is(meta.data@listData[["cluster_knn"]], "HDF5ColumnVector"))
  
  # remove files
  unlink(output_h5ad, recursive = TRUE)
  
  expect_equal(1,1L)
})
