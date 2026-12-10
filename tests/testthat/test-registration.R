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
  
  # TPS 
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

test_that("simpleitk transformations are plain, serialisable and not modified", {
  
  # check simpleitk installed
  skip_if_not_installed("SimpleITK")
  skip_on_os("windows")
  
  # parsing elastix parameter files
  params <- VoltRon:::.sitk_parse_parameters(c(
    "// a comment", 
    "(Transform \"BSplineTransform\")", 
    "(GridSize 11 11)", 
    "(ResultImagePixelType \"unsigned char\")",
    ""))
  expect_equal(params, list(Transform = "BSplineTransform", 
                            GridSize = c("11", "11"), 
                            ResultImagePixelType = "unsigned char"))
  
  # a small registration, same parameters as the package but few resolutions
  map <- readLines(system.file("extdata", "bspline_map.txt", package = "VoltRon"),
                   warn = FALSE)
  map[grepl("^\\(NumberOfResolutions", map)] <- "(NumberOfResolutions 2)"
  map[grepl("^\\(GridSpacingSchedule", map)] <- "(GridSpacingSchedule 2 2 1 1)"
  map[grepl("^\\(MaximumStepLength", map)] <- "(MaximumStepLength 10 1)"
  map[grepl("^\\(MaximumNumberOfIterations", map)] <- "(MaximumNumberOfIterations 20)"
  map[grepl("^\\(NumberOfSpatialSamples", map)] <- "(NumberOfSpatialSamples 2000)"
  map[grepl("^\\(FinalGridSpacingInPhysicalUnits", map)] <- "(FinalGridSpacingInPhysicalUnits 16)"
  map_file <- tempfile(fileext = ".txt")
  writeLines(map, map_file)
  blob <- function(cx, cy) outer(1:64, 1:64, function(x, y) 200*exp(-((x-cx)^2 + (y-cy)^2)/100))
  as_sitk <- function(a) {
    dim(a) <- c(dim(a), 1)
    SimpleITK::Cast(SimpleITK::as.image(round(a), isVector = TRUE), "sitkUInt8")
  }
  outdir <- VoltRon:::.sitk_tempdir()
  outdir_inverse <- VoltRon:::.sitk_tempdir()
  on.exit(unlink(c(outdir, outdir_inverse), recursive = TRUE), add = TRUE)
  moving <- as_sitk(blob(28, 28) + blob(42, 43))
  elx <- SimpleITK::ElastixImageFilter()
  elx$SetOutputDirectory(outdir)
  elx$SetFixedImage(as_sitk(blob(25, 30) + blob(45, 40)))
  elx$SetMovingImage(moving)
  elx$SetParameterMap(elx$ReadParameterFile(map_file))
  elx$LogToConsoleOff()
  tmp <- elx$Execute()
  params <- VoltRon:::.sitk_read_parameters(outdir)
  expect_type(params, "list")
  expect_equal(params$Transform, "BSplineTransform")
  
  # the inverse for the points is fitted to the transformation, not registered
  # again, and undoes it: mapping points back and forth returns to the start
  inverse <- VoltRon:::.sitk_invert_parameters(
    params, file.path(outdir, "TransformParameters.0.txt"), moving, outdir_inverse
  )
  expect_equal(inverse$InitialTransformParameterFileName, "NoInitialTransform")
  expect_lt(as.numeric(inverse$GridSpacing[1]), as.numeric(params$GridSpacing[1]))
  inner <- cbind(x = rep(c(15, 25, 35, 45), 4), y = rep(c(15, 25, 35, 45), each = 4))
  back <- VoltRon:::applySimpleITKMapping(
    VoltRon:::applySimpleITKMapping(inner, inverse, nthreads = -1), params, nthreads = -1
  )
  expect_lt(max(sqrt(rowSums((back - inner)^2))), 0.5)
  
  # applying and serialising does not modify or break the transformation
  transformation <- structure(list(points = inverse, image = params),
                              class = "VoltRonSimpleITKTransform")
  expect_true(VoltRon:::.is_sitk_transform(transformation))
  coords <- cbind(x = c(10, 30, 50), y = c(12, 33, 55))
  original <- serialize(transformation, NULL)
  warped <- VoltRon:::applySimpleITKMapping(coords, transformation$points, nthreads = -1)
  expect_identical(serialize(transformation, NULL), original)
  rds_file <- tempfile(fileext = ".rds")
  saveRDS(transformation, rds_file)
  restored <- readRDS(rds_file)
  expect_equal(VoltRon:::applySimpleITKMapping(coords, restored$points, nthreads = -1), 
               warped)
  
  # no temp files are left behind, and the file system is not touched
  expect_false(file.exists("FALSE"))
  expect_error(warpSimpleITKImage(magick::image_blank(8, 8, "black"), "not parameters"))
})
