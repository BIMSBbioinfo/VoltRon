# Testing importing MSI data from Cardinal ####
test_that("importCardinal", {
  skip_if_not_installed("Cardinal")

  # simulate a small MSI dataset (6x5 pixels)
  set.seed(1)
  msi <- suppressWarnings(Cardinal::simulateImage(
    preset = 1,
    npeaks = 5,
    dim = c(6, 5),
    centroided = TRUE
  ))
  mz_values <- Cardinal::mz(msi)

  # import
  vrobj <- importCardinal(msi, pixel.size = 10)
  expect_s4_class(vrobj, "VoltRon")
  expect_equal(unname(vrAssayTypes(vrobj)), "tile")
  expect_equal(vrMainAssay(vrobj), "MSI")
  expect_equal(unique(SampleMetadata(vrobj)$Sample), Cardinal::runNames(msi))
  expect_equal(vrAssayParams(vrobj[["Assay1"]], param = "tile.size"), 10)

  # data and features
  data <- vrData(vrobj)
  expect_equal(dim(data), c(length(mz_values), ncol(msi)))
  expect_equal(
    vrFeatures(vrobj)[1:2],
    sprintf("mz-%.4f", mz_values[1:2])
  )
  expect_equal(
    as.numeric(sub("mz-", "", vrFeatures(vrobj))),
    round(mz_values, 4)
  )
  expect_equal(
    unname(data[, "x1y1_Assay1"]),
    unname(Cardinal::spectra(msi)[, 1])
  )

  # coordinates are pixel centers in microns, with y axis flipped
  coords <- vrCoordinates(vrobj)
  expect_equal(unname(coords["x1y1_Assay1", c("x", "y")]), c(5, 45))
  expect_equal(unname(coords["x6y5_Assay1", c("x", "y")]), c(55, 5))

  # ion images of features can be requested
  expect_no_error(vrSpatialFeaturePlot(vrobj, features = vrFeatures(vrobj)[1]))

  # pixel size defaults to pixel units, custom names
  vrobj <- importCardinal(msi, assay_name = "Metabolites", sample_name = "S1")
  expect_equal(vrMainAssay(vrobj), "Metabolites")
  expect_equal(unique(SampleMetadata(vrobj)$Sample), "S1")
  expect_equal(unname(vrCoordinates(vrobj)["x1y1_Assay1", c("x", "y")]), c(0.5, 4.5))

  # peak picked (sparse) data
  set.seed(1)
  profile <- suppressWarnings(Cardinal::simulateImage(
    preset = 1,
    npeaks = 10,
    dim = c(10, 10),
    centroided = FALSE,
    sdnoise = 0.1
  ))
  peaks <- suppressWarnings(Cardinal::peakProcess(
    profile,
    SNR = 3,
    tolerance = 100,
    units = "ppm",
    verbose = FALSE
  ))
  vrobj <- importCardinal(peaks)
  expect_equal(dim(vrData(vrobj)), dim(peaks))
  expect_equal(
    unname(vrData(vrobj)),
    unname(as.matrix(Cardinal::spectra(peaks)))
  )

  # downstream analysis works right after import
  vrobj <- normalizeData(vrobj)
  expect_no_error(vrobj <- getPCA(vrobj, dims = 5))
  expect_true("pca" %in% vrEmbeddingNames(vrobj))

  # errors
  expect_error(importCardinal(matrix(1)), "MSImagingExperiment")
  expect_error(importCardinal(msi, pixel.size = 0), "pixel.size")
  Cardinal::runNames(msi) <- "run0"
  multirun <- msi
  Cardinal::run(multirun) <- factor(rep(c("run0", "run1"), length.out = ncol(msi)))
  expect_error(importCardinal(multirun), "runs")
})
