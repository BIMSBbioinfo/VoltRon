# file
h5ad_file <- tempfile(fileext = ".h5ad")
zarr_file <- tempfile(fileext = ".zarr")
ometiff_file <- tempfile(fileext = ".ome.tiff")

test_that("as.AnnData", {
  skip_if_not_installed("anndataR")
  
  # get data
  data("visium_data")
  data("xenium_data")

  # xenium to anndata
  as.AnnData(xenium_data, file = h5ad_file)
  expect_r6_class(anndataR::read_h5ad(h5ad_file), "InMemoryAnnData")
  as.AnnData(xenium_data, file = h5ad_file, assay = "Assay1")
  expect_r6_class(anndataR::read_h5ad(h5ad_file), "InMemoryAnnData")
  as.AnnData(xenium_data, file = h5ad_file, flip_coordinates = TRUE)
  expect_r6_class(anndataR::read_h5ad(h5ad_file), "InMemoryAnnData")

  # visium to anndata
  as.AnnData(visium_data, file = h5ad_file)
  expect_r6_class(anndataR::read_h5ad(h5ad_file), "InMemoryAnnData")
  as.AnnData(visium_data, file = h5ad_file, assay = "Assay1")
  expect_r6_class(anndataR::read_h5ad(h5ad_file), "InMemoryAnnData")
  as.AnnData(visium_data, file = h5ad_file, flip_coordinates = TRUE)
  expect_r6_class(anndataR::read_h5ad(h5ad_file), "InMemoryAnnData")

  # xenium to anndata
  as.AnnData(xenium_data, file = zarr_file)
  expect_r6_class(anndataR::read_zarr(zarr_file), "InMemoryAnnData")
  as.AnnData(xenium_data, file = zarr_file, assay = "Assay1")
  expect_r6_class(anndataR::read_zarr(zarr_file), "InMemoryAnnData")
  as.AnnData(xenium_data, file = zarr_file, flip_coordinates = TRUE)
  expect_r6_class(anndataR::read_zarr(zarr_file), "InMemoryAnnData")

  # visium to anndata
  as.AnnData(visium_data, file = zarr_file)
  expect_r6_class(anndataR::read_zarr(zarr_file), "InMemoryAnnData")
  as.AnnData(visium_data, file = zarr_file, assay = "Assay1")
  expect_r6_class(anndataR::read_zarr(zarr_file), "InMemoryAnnData")
  as.AnnData(visium_data, file = zarr_file, flip_coordinates = TRUE)
  expect_r6_class(anndataR::read_zarr(zarr_file), "InMemoryAnnData")

  # clean file
  file.remove(h5ad_file)
  unlink(zarr_file, recursive = TRUE)
})

test_that("as.AnnData, python path", {
  skip_if_not_installed("anndataR")
  
  # get data
  data("visium_data")
  data("xenium_data")

  # python.path
  expect_error(as.AnnData(visium_data, file = zarr_file, python.path = ""))

  # TODO: doesnt give the expected error
  #       because the python path actually exists in some OS
  # python.path
  # python.path <- system("which python", intern = TRUE)
  # expect_error(as.AnnData(visium_data, file = zarr_file, python.path = python.path))
  # expect_error(as.AnnData(visium_data, file = zarr_file, python.path = ""))
  # options(voltron.python.path = python.path)
  # expect_error(as.AnnData(visium_data, file = zarr_file))
  
  # options path
  options(voltron.python.path = NULL)
  expect_true(as.AnnData(visium_data, file = zarr_file))
})

test_that("as.ometiff", {
  skip_if_not_installed("RBioFormats")
  
  # get image
  data.file <- system.file(file.path('extdata', 'DAPI.tif'), package='VoltRon')

  # save image
  as.OmeTiff(magick::image_read(data.file), out_path = ometiff_file)
  expect_s4_class(RBioFormats::read.metadata(ometiff_file), "ImageMetadata")
  
  # clean file
  file.remove(ometiff_file)
})

test_that("as.ometiff, python path", {
  skip_if_not_installed("RBioFormats")
  
  # get image
  data.file <- system.file(file.path('extdata', 'DAPI.tif'), package='VoltRon')

  # python.path
  expect_error(as.OmeTiff(magick::image_read(data.file), out_path = ometiff_file, python.path = ""))

  # python.path
  # TODO: this is not a good test
  # python.path <- system("which python", intern = TRUE)
  # expect_error(as.OmeTiff(magick::image_read(data.file), out_path = ometiff_file, python.path = python.path))

  # options path
  options(voltron.python.path = NULL)
  expect_true(as.OmeTiff(magick::image_read(data.file), out_path = ometiff_file))
  # TODO: not sure why this supposed to fail
  # python.path <- system("which python", intern = TRUE)
  # options(voltron.python.path = python.path)
  # expect_error(as.OmeTiff(magick::image_read(data.file), out_path = ometiff_file))

  # clean file
  file.remove(ometiff_file)
})

test_that("as.Seurat", {
  skip_if_not_installed("Seurat")

  # one sample
  xenium_data_seu <- VoltRon::as.Seurat(xenium_data, cell.assay = "Xenium", type = "image")
  expect_s4_class(xenium_data_seu, "Seurat")
  xenium_data_vr <- as.VoltRon(xenium_data_seu, assay_name = "Xenium")
  expect_s4_class(xenium_data_vr, "VoltRon")
  
  # multiple samples
  xenium_data2 <- xenium_data
  xenium_data2$Sample <- "sample1"
  xenium_data2 <- merge(xenium_data2, xenium_data, verbose = FALSE)
  xenium_data_seu <- VoltRon::as.Seurat(xenium_data2, cell.assay = "Xenium", type = "image")
  expect_s4_class(xenium_data_seu, "Seurat")
  xenium_data_vr <- as.VoltRon(xenium_data_seu, assay_name = "Xenium")
  expect_s4_class(xenium_data_vr, "VoltRon")
})

test_that("as.Giotto", {
  skip_if_not_installed("Giotto")
  
  # one sample
  xenium_data_gio <- VoltRon::as.Giotto(xenium_data, assay = "Xenium")
  expect_s4_class(xenium_data_gio, "giotto")
  # xenium_data_vr <- as.VoltRon(xenium_data_gio, assay_name = "Xenium")
  
  # multiple samples
  xenium_data2 <- xenium_data
  xenium_data2$Sample <- "sample1"
  xenium_data2 <- merge(xenium_data2, xenium_data, verbose = FALSE)
  xenium_data_gio <- VoltRon::as.Giotto(xenium_data2, assay = "Xenium")
  expect_s4_class(xenium_data_gio, "giotto")
  # xenium_data_vr <- as.VoltRon(xenium_data_gio, assay_name = "Xenium")
})

test_that("as.SpatialExperiment", {
  skip_if_not_installed("SpatialExperiment")

  # one sample
  xenium_data_spe <- VoltRon::as.SpatialExperiment(xenium_data)
  expect_s4_class(xenium_data_spe, "SpatialExperiment")
  visium_data_spe <- VoltRon::as.SpatialExperiment(visium_data)
  expect_s4_class(visium_data_spe, "SpatialExperiment")

  # multiple samples
  xenium_data2 <- xenium_data
  xenium_data2$Sample <- "sample1"
  xenium_data2 <- merge(xenium_data2, xenium_data, verbose = FALSE)
  xenium_data_spe <- VoltRon::as.SpatialExperiment(xenium_data2, assay = "Xenium")
  expect_s4_class(xenium_data_spe, "SpatialExperiment")
})

test_that("as.VoltRon, SpatialExperiment", {
  skip_if_not_installed("SpatialExperiment")

  # a small SpatialExperiment
  counts <- matrix(
    rpois(200, 5), nrow = 10,
    dimnames = list(paste0("gene", 1:10), paste0("spot", 1:20))
  )
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = counts),
    colData = S4Vectors::DataFrame(celltype = rep(c("a", "b"), 10), row.names = colnames(counts)),
    spatialCoords = matrix(runif(40), ncol = 2, dimnames = list(colnames(counts), c("x", "y"))),
    sample_id = "sample1"
  )
  spe_vr <- as.VoltRon(spe, assay_name = "Xenium", verbose = FALSE)
  expect_s4_class(spe_vr, "VoltRon")
})
