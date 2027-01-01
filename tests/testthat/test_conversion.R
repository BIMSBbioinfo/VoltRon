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
  expect_s4_class(xenium_data_gio, "Giotto")
  # xenium_data_vr <- as.VoltRon(xenium_data_gio, assay_name = "Xenium")
  
  # multiple samples
  xenium_data2 <- xenium_data
  xenium_data2$Sample <- "sample1"
  xenium_data2 <- merge(xenium_data2, xenium_data, verbose = FALSE)
  test1 <- VoltRon::as.Giotto(xenium_data2, assay = "Xenium")
  expect_s4_class(xenium_data_gio, "Giotto")
  # xenium_data_vr <- as.VoltRon(xenium_data_gio, assay_name = "Xenium")
})

test_that("as.SpatialExperiment", {
  skip_if_not_installed("SpatialExperiment")

  # get data
  data("visium_data")
  data("xenium_data")

  # xenium (cells) with embeddings and an image
  xenium_data_spe <- as.SpatialExperiment(xenium_data)
  expect_s4_class(xenium_data_spe, "SpatialExperiment")
  expect_equal(ncol(xenium_data_spe), ncol(vrData(xenium_data)))
  expect_equal(nrow(xenium_data_spe), nrow(vrData(xenium_data)))
  expect_equal(SummarizedExperiment::assayNames(xenium_data_spe), "counts")
  expect_setequal(
    SingleCellExperiment::reducedDimNames(xenium_data_spe),
    vrEmbeddingNames(xenium_data)
  )
  expect_equal(
    colnames(SpatialExperiment::spatialCoords(xenium_data_spe)),
    c("x_centroid", "y_centroid")
  )
  expect_equal(nrow(SpatialExperiment::imgData(xenium_data_spe)), 1)

  # visium (spots)
  visium_data_spe <- as.SpatialExperiment(visium_data)
  expect_s4_class(visium_data_spe, "SpatialExperiment")
  expect_equal(ncol(visium_data_spe), ncol(vrData(visium_data)))
  expect_equal(nrow(visium_data_spe), nrow(vrData(visium_data)))
  expect_equal(nrow(SpatialExperiment::imgData(visium_data_spe)), 1)

  # tile assays are not permitted
  data.file <- system.file(file.path("extdata", "DAPI.tif"), package = "VoltRon")
  tile_data <- importImageData(data.file)
  expect_error(as.SpatialExperiment(tile_data), "not yet permitted")
})

test_that("as.VoltRon, SpatialExperiment", {
  skip_if_not_installed("SpatialExperiment")

  # a synthetic SpatialExperiment, PCA and UMAP have different dimensions
  make_spe <- function(sample_id) {
    set.seed(1)
    n <- length(sample_id)
    spots <- paste0("spot", seq_len(n))
    counts <- matrix(
      rpois(20 * n, 5),
      nrow = 20,
      dimnames = list(paste0("gene", seq_len(20)), spots)
    )
    coords <- cbind(x = runif(n, 0, 100), y = runif(n, 0, 100))
    rownames(coords) <- spots
    SpatialExperiment::SpatialExperiment(
      assays = list(counts = counts),
      colData = S4Vectors::DataFrame(
        celltype = rep(c("a", "b"), length.out = n),
        row.names = spots
      ),
      reducedDims = list(
        PCA = matrix(rnorm(n * 3), nrow = n, dimnames = list(spots, NULL)),
        UMAP = matrix(rnorm(n * 2), nrow = n, dimnames = list(spots, NULL))
      ),
      spatialCoords = coords,
      sample_id = sample_id
    )
  }

  # one sample
  spe <- make_spe(rep("sample01", 30))
  vrobj <- as.VoltRon(spe, assay_name = "Xenium", verbose = FALSE)
  expect_s4_class(vrobj, "VoltRon")
  expect_equal(SampleMetadata(vrobj)$Sample, "sample01")
  expect_equal(vrAssayTypes(vrobj), c(Assay1 = "cell"))
  expect_equal(ncol(vrData(vrobj)), 30)
  expect_equal(nrow(vrData(vrobj)), 20)
  expect_setequal(vrEmbeddingNames(vrobj), c("PCA", "UMAP"))
  expect_equal(
    unname(as.matrix(vrCoordinates(vrobj))[, c("x", "y")]),
    unname(SpatialExperiment::spatialCoords(spe)),
    tolerance = 1e-8
  )
  expect_equal(as.vector(Metadata(vrobj)$celltype), spe$celltype)

  # multiple samples
  spe2 <- make_spe(rep(c("sample01", "sample02"), each = 30))
  vrobj2 <- as.VoltRon(spe2, assay_name = "Xenium", verbose = FALSE)
  expect_s4_class(vrobj2, "VoltRon")
  expect_equal(SampleMetadata(vrobj2)$Sample, c("sample01", "sample02"))
  expect_equal(ncol(vrData(vrobj2)), 60)

  # with an image
  data.file <- system.file(file.path("extdata", "DAPI.tif"), package = "VoltRon")
  spe_img <- SpatialExperiment::addImg(
    spe,
    sample_id = "sample01",
    image_id = "dapi",
    imageSource = data.file,
    scaleFactor = 1,
    load = TRUE
  )
  vrobj_img <- as.VoltRon(spe_img, assay_name = "Xenium", verbose = FALSE)
  expect_s4_class(vrobj_img, "VoltRon")
  expect_length(vrImageNames(vrobj_img), 1)
})
