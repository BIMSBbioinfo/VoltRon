mapping_parameters_file <- system.file(package = "VoltRon", "extdata/xenium_mappingparameters.rds")
mapping_parameters <- readRDS(mapping_parameters_file)
mapping_parameters$nonrigid <- "OpenCV"
mapping_parameters_nonrigid_file <- system.file(package = "VoltRon", "extdata/xenium_mappingparameters_nonrigid.rds")
mapping_parameters_nonrigid <- readRDS(mapping_parameters_nonrigid_file)
mapping_parameters_nonrigid$nonrigid <- "OpenCV"

# mapping parameters with landmarks (coarse alignment) for rasterized points,
# i.e. spatial datasets without images
mapping_parameters_landmarks_file <- system.file(package = "VoltRon", "extdata/xenium_mappingparameters_landmarks.rds")
mapping_parameters_landmarks <- readRDS(mapping_parameters_landmarks_file)

# remove the image of a spatial dataset, spatial points are rasterized for registration
remove_image <- function(object) {
  assay <- vrAssayNames(object)
  spatial <- vrMainSpatial(object[[assay]])
  object[[assay]]@image[[spatial]]@image <- list()
  object[[assay]]@image[[spatial]]@main_channel <- ""
  object
}

test_that("registeration rigid + affine", {
  
  # get data
  data("xenium_data")
  
  # non-interactive
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters, 
                      interactive = FALSE)
  
  # check mapping parameters
  expect_error({
    registerSpatialData(reference_spatdata = xenium_data, 
                        query_spatdata = xenium_data, 
                        interactive = FALSE)
  })
  
  # change parameters
  mapping_parameters$Matcher <- "BRUTE-FORCE"
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters, 
                      interactive = FALSE)
  mapping_parameters$Method <- "Homography"
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters, 
                      interactive = FALSE)
  mapping_parameters$Method <- "Homography"
  mapping_parameters$Matcher <- "FLANN"
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters, 
                      interactive = FALSE)
  
  
  # return
  expect_equal(1,1L)
})

test_that("registeration non-rigid", {
  
  # get data
  data("xenium_data")
  
  # simpleitk 
  # mapping_parameters_nonrigid$nonrigid <- "TPS (OpenCV)"
  
  # non-interactive
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_nonrigid, 
                      interactive = FALSE)
  
  # change parameters
  mapping_parameters_nonrigid$Matcher <- "BRUTE-FORCE"
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_nonrigid, 
                      interactive = FALSE)
  mapping_parameters_nonrigid$Method <- "Homography"
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_nonrigid, 
                      interactive = FALSE)
  mapping_parameters_nonrigid$Method <- "Homography"
  mapping_parameters_nonrigid$Matcher <- "FLANN"
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_nonrigid, 
                      interactive = FALSE)
  
  # return
  expect_equal(1,1L)
})

test_that("registeration non-rigid simpleitk", {
  
  # get data
  data("xenium_data")
  
  # check simpleitk installed
  skip_if_not_installed("SimpleITK")
  
  # TODO: for now skip on windows, GHA does not work but works on local windows ?
  skip_on_os("windows")
  
  # simpleitk 
  mapping_parameters_nonrigid$nonrigid <- "SimpleITK"
  
  # non-interactive
  tmp <- registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_nonrigid, 
                      interactive = FALSE)
  
  # change parameters
  mapping_parameters_nonrigid$Matcher <- "BRUTE-FORCE"
  tmp <- registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_nonrigid, 
                      interactive = FALSE)
  mapping_parameters_nonrigid$Method <- "Homography"
  tmp <- registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_nonrigid, 
                      interactive = FALSE)
  mapping_parameters_nonrigid$Method <- "Homography"
  mapping_parameters_nonrigid$Matcher <- "FLANN"
  tmp <- registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_nonrigid, 
                      interactive = FALSE)
  
  # return
  expect_equal(1,1L)
})

test_that("registeration with rasterization (both imageless)", {
  
  # get data
  data("xenium_data")
  xenium_data_imageless <- remove_image(xenium_data)
  
  # automated, rasterized points
  mapping_parameters_landmarks$automatictag <- TRUE
  registerSpatialData(reference_spatdata = xenium_data_imageless, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  
  # landmarks, rasterized points
  mapping_parameters_landmarks$automatictag <- FALSE
  registerSpatialData(reference_spatdata = xenium_data_imageless, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  mapping_parameters_landmarks$Method <- "Affine"
  registerSpatialData(reference_spatdata = xenium_data_imageless, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  
  # non-rigid
  mapping_parameters_landmarks$Method <- "Homography + Non-Rigid"
  registerSpatialData(reference_spatdata = xenium_data_imageless, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  
  # return
  expect_equal(1,1L)
})

test_that("registeration with rasterization (one imageless)", {
  
  # get data
  data("xenium_data")
  xenium_data_imageless <- remove_image(xenium_data)
  
  # image as reference, rasterized points as query
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  mapping_parameters_landmarks$Method <- "Affine"
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  
  # rasterized points as reference, image as query
  mapping_parameters_landmarks$Method <- "Homography"
  registerSpatialData(reference_spatdata = xenium_data_imageless, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  mapping_parameters_landmarks$Method <- "Affine"
  registerSpatialData(reference_spatdata = xenium_data_imageless, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  
  # non-rigid
  mapping_parameters_landmarks$Method <- "Homography + Non-Rigid"
  registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  registerSpatialData(reference_spatdata = xenium_data_imageless, 
                      query_spatdata = xenium_data, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  
  # return
  expect_equal(1,1L)
})

test_that("registeration with rasterization non-rigid simpleitk", {
  
  # get data
  data("xenium_data")
  xenium_data_imageless <- remove_image(xenium_data)
  
  # check simpleitk installed
  skip_if_not_installed("SimpleITK")
  
  # TODO: for now skip on windows, GHA does not work but works on local windows ?
  skip_on_os("windows")
  
  # simpleitk 
  mapping_parameters_landmarks$Method <- "Homography + Non-Rigid"
  mapping_parameters_landmarks$nonrigid <- "SimpleITK"
  
  # image as reference, rasterized points as query
  tmp <- registerSpatialData(reference_spatdata = xenium_data, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  
  # both imageless
  tmp <- registerSpatialData(reference_spatdata = xenium_data_imageless, 
                      query_spatdata = xenium_data_imageless, 
                      mapping_parameters = mapping_parameters_landmarks, 
                      interactive = FALSE)
  
  # return
  expect_equal(1,1L)
})
