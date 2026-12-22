mapping_parameters_file <- system.file(package = "VoltRon", "extdata/xenium_mappingparameters.rds")
mapping_parameters <- readRDS(mapping_parameters_file)
mapping_parameters$nonrigid <- "TPS (OpenCV)"
mapping_parameters_nonrigid_file <- system.file(package = "VoltRon", "extdata/xenium_mappingparameters_nonrigid.rds")
mapping_parameters_nonrigid <- readRDS(mapping_parameters_nonrigid_file)
mapping_parameters_nonrigid$nonrigid <- "TPS (OpenCV)"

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
  
  # TPS, the exact name is required to run the non-rigid TPS (OpenCV) alignment
  mapping_parameters_nonrigid$nonrigid <- "TPS (OpenCV)"
  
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
  on.exit(unlink(outdir, recursive = TRUE), add = TRUE)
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
  
  # the inverse for the points is the transformation sampled as a displacement
  # field, which is inverted, and undoes it: mapping points back and forth
  # returns to the start
  inverse <- VoltRon:::.sitk_invert_field(params)
  expect_s3_class(inverse, "VoltRonDisplacementField")
  expect_equal(dim(inverse$field), c(64, 64, 2))
  expect_equal(inverse$spacing, c(1, 1))
  inner <- cbind(x = rep(c(15, 25, 35, 45), 4), y = rep(c(15, 25, 35, 45), each = 4))
  inner_mapped <- VoltRon:::applyDisplacementFieldMapping(inner, inverse)
  expect_gt(max(sqrt(rowSums((inner_mapped - inner)^2))), 0.1)
  back <- VoltRon:::applySimpleITKMapping(inner_mapped, params, nthreads = -1)
  expect_lt(max(sqrt(rowSums((back - inner)^2))), 0.05)
  
  # a coarser field, as used for large images, is still accurate
  coarse <- VoltRon:::.sitk_invert_field(params, max_samples = 32)
  expect_equal(dim(coarse$field), c(32, 32, 2))
  expect_gt(coarse$spacing[1], 1)
  back_coarse <- VoltRon:::applySimpleITKMapping(
    VoltRon:::applyDisplacementFieldMapping(inner, coarse), params, nthreads = -1
  )
  expect_lt(max(sqrt(rowSums((back_coarse - inner)^2))), 0.25)
  
  # points far outside of the domain are not moved, missing values stay missing,
  # and a data frame of points is the same as a matrix
  edge_pts <- cbind(x = c(-500, 5000, NA, 30), y = c(10, 10, 20, NA))
  edge_mapped <- VoltRon:::applyDisplacementFieldMapping(edge_pts, inverse)
  expect_equal(unname(edge_mapped[1:2, ]), unname(edge_pts[1:2, ]))
  expect_equal(is.na(edge_mapped), unname(is.na(edge_pts)))
  expect_equal(VoltRon:::applyDisplacementFieldMapping(as.data.frame(inner), inverse), 
               inner_mapped, ignore_attr = TRUE)
  expect_error(VoltRon:::applyDisplacementFieldMapping(cbind(inner, 1), inverse), 
               "two coordinates")
  
  # a transformation that folds cannot be inverted, which is warned about
  folded <- params
  folded$TransformParameters <- as.character(as.numeric(params$TransformParameters) * 50)
  expect_warning(VoltRon:::.sitk_invert_field(folded), "folds")
  expect_warning(VoltRon:::.sitk_invert_field(params), NA)
  
  # the mapping only stores the transformation of the image, which is small. The 
  # inverse is large, so it is built when points are mapped and not stored
  transformation <- structure(list(image = params), class = "VoltRonSimpleITKTransform")
  expect_true(VoltRon:::.is_sitk_transform(transformation))
  expect_null(transformation$points)
  expect_lt(as.numeric(object.size(transformation)), 1e6)
  
  # mapping points builds the inverse and applies it, the same as applying the 
  # inverse above. The homography of the mapping is the identity here
  mapping <- list(list(diag(3), transformation))
  expect_equal(unname(VoltRon:::applyMapping(inner, mapping)), unname(inner_mapped), 
               tolerance = 1e-4)
  
  # applying and serialising does not modify or break the transformation
  coords <- cbind(x = c(10, 30, 50), y = c(12, 33, 55))
  original <- serialize(transformation, NULL)
  warped <- VoltRon:::applyMapping(coords, mapping)
  expect_identical(serialize(transformation, NULL), original)
  rds_file <- tempfile(fileext = ".rds")
  saveRDS(transformation, rds_file)
  expect_lt(file.size(rds_file), 1e5)
  restored <- readRDS(rds_file)
  expect_equal(VoltRon:::applyMapping(coords, list(list(diag(3), restored))), warped)
  
  # mappings that store the Elastix parameters of an inverse transformation, made 
  # before the inverse was built when needed, still work. The forward 
  # parameters stand in for the inverse here
  legacy <- structure(list(points = params, image = params), 
                      class = "VoltRonSimpleITKTransform")
  expect_equal(VoltRon:::applyMapping(coords, list(list(diag(3), legacy))), 
               VoltRon:::applySimpleITKMapping(coords, params, nthreads = -1), 
               tolerance = 1e-4, ignore_attr = TRUE)
  
  # no temp files are left behind, and the file system is not touched
  expect_false(file.exists("FALSE"))
  expect_error(warpSimpleITKImage(magick::image_blank(8, 8, "black"), "not parameters"))
})

test_that("lddmm transformations move points, and images only get the coarse mapping", {

  # check RSTalign installed
  skip_if_not_installed("RSTalign")

  # two blobs, both moved, on a grid of 30 units per pixel (as the working grid
  # of the registration), the pixel centres are at 0, 30, 60, ...
  unit <- 30
  y <- (0:59) * unit
  x <- (0:79) * unit
  blob <- function(cy, cx, w) outer(y, x, function(Y, X) exp(-((Y - cy)^2 + (X - cx)^2) / (2 * w^2)))
  I <- blob(800, 1000, 250) + 0.6 * blob(1100, 1700, 150)
  J <- blob(900, 900, 250) + 0.6 * blob(1050, 1800, 150)
  fit <- RSTalign::lddmm(list(y, x), I, list(y, x), J, niter = 200)
  transformation <- structure(list(A = fit$A, v = fit$v, xv = fit$xv, unit = unit),
                              class = "VoltRonLDDMMTransform")
  expect_true(VoltRon:::.is_lddmm_transform(transformation))
  expect_lt(as.numeric(object.size(transformation)), 1e6)

  # points are moved as the engine moves them, in units of pixels of the working grid
  pts <- cbind(x = c(10, 30, 60, 45), y = c(15, 30, 40, 5))
  moved <- VoltRon:::applyLDDMMMapping(pts, transformation)
  expect_equal(moved, unname(RSTalign::transform_points(pts * unit, fit) / unit))
  expect_gt(max(abs(moved - pts)), 0.1)

  # the centre of the first blob of the source moves towards that of the target
  centre_source <- cbind(x = 1000 / unit, y = 800 / unit)
  centre_target <- cbind(x = 900 / unit, y = 900 / unit)
  centre_moved <- VoltRon:::applyLDDMMMapping(centre_source, transformation)
  expect_lt(sqrt(sum((centre_moved - centre_target)^2)),
            sqrt(sum((centre_source - centre_target)^2)))

  # in a mapping, after the homography (the identity here), missing values stay missing
  expect_equal(VoltRon:::applyMapping(pts, list(list(diag(3), transformation))),
               moved, ignore_attr = TRUE)
  expect_equal(is.na(VoltRon:::applyLDDMMMapping(cbind(c(NA, 10), c(5, 20)), transformation)),
               cbind(c(TRUE, FALSE), c(FALSE, FALSE)))

  # images are not warped by LDDMM, they only get the coarse mapping
  set.seed(1)
  img <- magick::image_read(array(as.raw(sample(0:255, 3 * 80 * 60, replace = TRUE)),
                                  c(3, 80, 60)))
  coarse <- VoltRon::warpImage(img, img, list(list(diag(3), NULL)))
  fine <- VoltRon::warpImage(img, img, list(list(diag(3), transformation)))
  expect_equal(as.integer(magick::image_data(fine)), as.integer(magick::image_data(coarse)))
})

test_that("registeration non-rigid lddmm", {

  # get data
  data("xenium_data")

  # check RSTalign installed
  skip_if_not_installed("RSTalign")

  # lddmm, few iterations on a small working grid
  mapping_parameters_nonrigid$nonrigid <- "LDDMM (RSTalign)"
  mapping_parameters_nonrigid$lddmm <- list(niter = 50, max_size = 100)
  tmp <- registerSpatialData(reference_spatdata = xenium_data,
                             query_spatdata = xenium_data,
                             mapping_parameters = mapping_parameters_nonrigid,
                             interactive = FALSE)

  # return
  expect_equal(1,1L)
})

test_that("registeration with rasterization non-rigid lddmm", {

  # get data
  data("xenium_data")
  xenium_data_imageless <- remove_image(xenium_data)

  # check RSTalign installed
  skip_if_not_installed("RSTalign")

  # the query is the reference with its cells moved by a smooth deformation
  coords <- vrCoordinates(xenium_data_imageless)[, c("x", "y")]
  len <- max(apply(coords, 2, function(z) diff(range(z))))
  deformed <- vrCoordinates(xenium_data_imageless)
  deformed[, "x"] <- coords[, "x"] + 0.04 * len * sin(2 * pi * (coords[, "y"] - min(coords[, "y"])) / len)
  deformed[, "y"] <- coords[, "y"] + 0.04 * len * sin(2 * pi * (coords[, "x"] - min(coords[, "x"])) / len)
  query <- xenium_data_imageless
  vrCoordinates(query) <- deformed

  # the landmarks are of the same dataset, so the coarse alignment is about the
  # identity and the deformation is recovered by lddmm
  mapping_parameters_landmarks$Method <- "Homography + Non-Rigid"
  mapping_parameters_landmarks$nonrigid <- "LDDMM (RSTalign)"
  mapping_parameters_landmarks$lddmm <- list(niter = 1000, max_size = 150)
  reg <- registerSpatialData(reference_spatdata = xenium_data_imageless,
                             query_spatdata = query,
                             mapping_parameters = mapping_parameters_landmarks,
                             interactive = FALSE)
  registered <- vrCoordinates(reg$registered_spat[[2]])[rownames(coords), c("x", "y")]
  error_before <- median(sqrt(rowSums((deformed[, c("x", "y")] - coords)^2)))
  error_after <- median(sqrt(rowSums((registered - coords)^2)))
  expect_lt(error_after, error_before / 5)

  # image as reference, rasterized points as query
  tmp <- registerSpatialData(reference_spatdata = xenium_data,
                             query_spatdata = query,
                             mapping_parameters = mapping_parameters_landmarks,
                             interactive = FALSE)
})

test_that("rotations and flips/flops of images are folded into the mapping", {

  # the matrices do what the rotations and flips/flops of images do, a
  # grayscale image as warpImage returns the channels in reverse order
  set.seed(1)
  w <- 37
  h <- 23
  img <- magick::image_read(array(rep(as.raw(sample(0:255, w * h, replace = TRUE)), each = 3),
                                  c(3, w, h)))
  for (r in c(0, 90, 180, 270)) {
    for (f in c("None", "Flip", "Flop")) {
      expected <- magick::image_rotate(img, r)
      if (f == "Flip") expected <- magick::image_flip(expected)
      if (f == "Flop") expected <- magick::image_flop(expected)
      mat <- VoltRon:::getTransformationMatrix(w, h, r, f)
      for (m in list(mat[1:2, ], mat)) {
        warped <- warpImage(expected, img, list(m))
        expect_equal(as.integer(magick::image_data(warped)),
                     as.integer(magick::image_data(expected)))
      }
    }
  }

  # consecutive transformation matrices are multiplied in the order they are
  # applied, affine ones stay affine, those around non-rigid transformations
  # (and matrices of failed registrations) stay apart
  a1 <- rbind(c(1, 0, 5), c(0, 1, 0))
  a2 <- rbind(c(0, -1, 10), c(1, 0, 0))
  h1 <- rbind(c(1, 0.1, 3), c(0, 1, -2), c(1e-4, 0, 1))
  a21 <- (rbind(a2, c(0, 0, 1)) %*% rbind(a1, c(0, 0, 1)))[1:2, ]
  tps <- list(cbind(1:4, 4:1), cbind(2:5, 5:2))
  empty <- matrix(numeric(0), 0, 0)
  expect_equal(VoltRon:::manageMapping(list(a1, a2)), list(a21))
  expect_equal(VoltRon:::manageMapping(list(a1, h1, a2)),
               list(rbind(a2, c(0, 0, 1)) %*% h1 %*% rbind(a1, c(0, 0, 1))))
  expect_equal(VoltRon:::manageMapping(list(a1, a2, tps, a1, a2)), list(a21, tps, a21))
  expect_equal(VoltRon:::manageMapping(list(a1, tps, a2)), list(a1, tps, a2))
  expect_equal(VoltRon:::manageMapping(list(empty, a1, a2)), list(empty, a21))
  expect_equal(VoltRon:::manageMapping(list()), list())

  # mappings of the older format, pairs of a transformation matrix and a
  # non-rigid transformation, are flattened; other mappings are left as they are
  expect_equal(VoltRon:::.flattenMapping(list(list(a1, NULL), list(a2, tps))),
               list(a1, a2, tps))
  expect_equal(VoltRon:::.flattenMapping(list(list(empty, NULL))), list(empty))
  expect_equal(VoltRon:::.flattenMapping(list(list(empty, tps))), list(tps))
  for (mapping in list(list(a1, tps, a2), list(tps), list(h1), list())) {
    expect_identical(VoltRon:::.flattenMapping(mapping), mapping)
  }

  # the orientation of the query image is folded into the transformation
  # matrix, non-rigid transformations (here TPS) stay on the oriented reference
  # image, which is oriented back by an additional matrix at the end. Points
  # and images are moved as by the mapping of the oriented images (the result
  # of registration, a transformation matrix and TPS keypoints or NULL)
  hom <- function(p, M) {
    p <- cbind(p, 1) %*% t(M)
    p[, 1:2] / p[, 3]
  }
  options(VoltRon.nthreads = 1)
  mat_query <- VoltRon:::getTransformationMatrix(60, 40, 90, "Flop")
  mat_ref <- VoltRon:::getTransformationMatrix(50, 70, 270, "Flip")
  expect_null(VoltRon:::getReferenceOrientationMapping(diag(3)))
  ref_pts <- cbind(runif(15, 0, 69), runif(15, 0, 49))
  query_pts <- ref_pts + matrix(rnorm(30, 0, 1.5), ncol = 2)
  pts <- cbind(runif(50, 0, 59), runif(50, 0, 39))
  query_img <- magick::image_read(array(rep(as.raw(sample(0:255, 60 * 40, replace = TRUE)), each = 3),
                                        c(3, 60, 40)))
  ref_img <- magick::image_blank(50, 70, "black")
  for (mapping in list(list(rbind(c(1.05, 0.05, 3), c(-0.04, 0.95, -2)), NULL),
                       list(rbind(c(1, 0.1, 3), c(0, 1, -2), c(1e-4, 0, 1)), NULL),
                       list(rbind(c(1.05, 0.05, 3), c(-0.04, 0.95, -2)),
                            list(ref_pts, query_pts)))) {
    folded <- c(
      VoltRon:::.flattenRegistration(VoltRon:::foldImageTransformations(mapping, mat_query)),
      list(VoltRon:::getReferenceOrientationMapping(mat_ref, affine = nrow(mapping[[1]]) == 2))
    )
    expect_equal(dim(folded[[1]]), dim(mapping[[1]]))
    if (!is.null(mapping[[2]])) expect_identical(folded[[2]], mapping[[2]])
    folded <- VoltRon:::manageMapping(folded)
    expect_length(folded, if (is.null(mapping[[2]])) 1 else 3)
    expected <- hom(VoltRon:::applyRcppMapping(hom(pts, mat_query), list(mapping), 1),
                    solve(mat_ref))
    expect_equal(suppressMessages(VoltRon:::applyMapping(pts, folded)), expected,
                 tolerance = 1e-4, ignore_attr = TRUE)
    oriented <- warpImage(VoltRon:::orientImage(ref_img, 270, "Flip"),
                          VoltRon:::orientImage(query_img, 90, "Flop"),
                          VoltRon:::.flattenRegistration(mapping))
    expected_img <- as.integer(magick::image_data(magick::image_rotate(magick::image_flip(oriented), 90)))
    warped_img <- as.integer(magick::image_data(warpImage(ref_img, query_img, folded)))
    expect_equal(dim(warped_img), dim(expected_img))
    expect_lt(mean(warped_img != expected_img), 0.05)
  }

  # registering a dataset onto itself gives the identity, whatever the
  # rotations and flips/flops of the images (the image is not a square)
  data("xenium_data")
  coords <- vrCoordinates(xenium_data)[, c("x", "y")]
  original <- as.integer(magick::image_data(vrImages(xenium_data), "gray"))
  mapping_parameters$Method <- "Affine"
  for (trans in list(c("90", "None", "0", "None"), c("270", "Flop", "90", "Flip"))) {
    mapping_parameters$rotate_query_image2 <- trans[1]
    mapping_parameters$flipflop_query_image2 <- trans[2]
    mapping_parameters$rotate_ref_image1 <- trans[3]
    mapping_parameters$flipflop_ref_image1 <- trans[4]
    reg <- registerSpatialData(reference_spatdata = xenium_data,
                               query_spatdata = xenium_data,
                               mapping_parameters = mapping_parameters,
                               interactive = FALSE)
    registered <- vrCoordinates(reg$registered_spat[[2]])[rownames(coords), c("x", "y")]
    expect_lt(max(sqrt(rowSums((registered - coords)^2))), 1)
    expect_length(reg$mapping_parameters$mapping[["2"]], 1)
    registered_image <- as.integer(magick::image_data(vrImages(reg$registered_spat[[2]]), "gray"))
    expect_lt(mean(abs(registered_image - original)), 2)
  }
})

test_that("the scaling and the orientations of images are folded into the mapping", {

  # get data
  data("xenium_data")
  images <- VoltRon:::getRegistrationImages(xenium_data)$images
  coords <- as.matrix(vrCoordinates(xenium_data)[, c("x", "y")])

  # registration of a dataset onto itself: the exact mapping between the
  # scaled and oriented images, which is shifted with TPS keypoints (in the
  # scaled oriented reference image) that shift it back. The mapping of the
  # images as they are is the identity
  local_mocked_bindings(
    getRcppAutomatedRegistration = function(ref_image, query_image, rotate_query,
                                            rotate_ref, flipflop_query,
                                            flipflop_ref, method, ...) {
      q <- VoltRon:::getImageInfo(query_image)
      r <- VoltRon:::getImageInfo(ref_image)
      h <- VoltRon:::getTransformationMatrix(r$width, r$height, rotate_ref, flipflop_ref) %*%
        solve(VoltRon:::getTransformationMatrix(q$width, q$height, rotate_query, flipflop_query))
      keypoints <- NULL
      if (tps) {
        h[1:2, 3] <- h[1:2, 3] + c(2, -3)
        pts <- cbind(c(5, 40, 60, 20, 50), c(10, 50, 15, 60, 35))
        keypoints <- list(pts, sweep(pts, 2, c(2, -3), "+"))
      }
      if (method == "Affine") h <- h[1:2, ]
      list(list(h, keypoints))
    },
    .package = "VoltRon"
  )
  for (trans in list(c("90", "None", "0", "None", "0.1"),
                     c("270", "Flop", "90", "Flip", "0.25"),
                     c("0", "None", "180", "Flop", "0.3"))) {
    mapping_parameters$rotate_query_image2 <- trans[1]
    mapping_parameters$flipflop_query_image2 <- trans[2]
    mapping_parameters$rotate_ref_image1 <- trans[3]
    mapping_parameters$flipflop_ref_image1 <- trans[4]
    mapping_parameters$scale_query_image2 <- as.numeric(trans[5])
    mapping_parameters$scale_ref_image1 <- as.numeric(trans[5])
    for (method in c("Affine", "Homography")) {
      for (tps in c(FALSE, TRUE)) {
        mapping_parameters$Method <- method
        res <- suppressMessages(VoltRon:::computeAutomatedPairwiseTransform(
          list(images, images), NULL, query_ind = 2, ref_ind = 1,
          input = mapping_parameters, compute_accuracy = FALSE
        ))
        if (!tps) {
          expect_equal(VoltRon:::manageMapping(res$mapping)[[1]],
                       diag(3)[seq_len(if (method == "Affine") 2 else 3), ],
                       tolerance = 1e-8)
        }
        expect_equal(suppressMessages(VoltRon:::applyMapping(coords, res$mapping)),
                     coords, tolerance = 1e-4, ignore_attr = TRUE)
      }
    }
  }
})

test_that("the scales of images are those of the sizes of the resized images", {

  # resizing maps the centres of pixels, with the scales of the sizes of the
  # resized images: a blob is moved as by the scale matrix (not to scale * x)
  w <- 489
  h <- 345
  x0 <- 400.3
  y0 <- 57.8
  blob <- outer(0:(h - 1), 0:(w - 1), function(y, x) exp(-((x - x0)^2 + (y - y0)^2) / (2 * 15^2)))
  img <- magick::image_read(as.raster(blob))
  centre <- function(image) {
    a <- as.integer(magick::image_data(image, "gray"))[, , 1]
    c(sum(a * (col(a) - 1)), sum(a * (row(a) - 1))) / sum(a)
  }
  images <- list(img)
  if (suppressWarnings(requireNamespace("ImageArray", quietly = TRUE))) {
    images <- c(images, ImageArray::ImageArray(img, n.levels = 3))
  }
  for (image in images) {
    for (s in c(0.1, 0.25, 0.4)) {
      scaled <- VoltRon:::resize_Image(image, geometry = magick::geometry_size_percent(100 * s))
      mat <- VoltRon:::getScaleMatrix(VoltRon:::getImageInfo(image), VoltRon:::getImageInfo(scaled))
      expect_lt(max(abs(centre(scaled) - (mat %*% c(x0, y0, 1))[1:2])), 0.02)
    }
  }

  # registration of images of different sizes, with different scales and
  # orientations: the mapping between the scaled oriented images is exact, the
  # mapping of the images as they are is the true one, G (up to the precision
  # of OpenCV, which maps points as floats)
  data("xenium_data")
  ref_images <- VoltRon:::getRegistrationImages(xenium_data)$images
  query_images <- lapply(ref_images, function(x) magick::image_blank(430, 410, "black"))
  ref_full <- VoltRon:::getImageInfo(ref_images[[1]])
  query_full <- VoltRon:::getImageInfo(query_images[[1]])
  G <- rbind(c(1.4, 0.1, 20), c(-0.05, 1.3, 10), c(0, 0, 1))
  local_mocked_bindings(
    getRcppAutomatedRegistration = function(ref_image, query_image, rotate_query,
                                            rotate_ref, flipflop_query,
                                            flipflop_ref, method, ...) {
      q <- VoltRon:::getImageInfo(query_image)
      r <- VoltRon:::getImageInfo(ref_image)
      h <- VoltRon:::getTransformationMatrix(r$width, r$height, rotate_ref, flipflop_ref) %*%
        VoltRon:::getScaleMatrix(ref_full, r) %*% G %*%
        solve(VoltRon:::getScaleMatrix(query_full, q)) %*%
        solve(VoltRon:::getTransformationMatrix(q$width, q$height, rotate_query, flipflop_query))
      if (method == "Affine") h <- h[1:2, ]
      list(list(h, NULL))
    },
    .package = "VoltRon"
  )
  set.seed(1)
  pts <- cbind(runif(200, 0, query_full$width - 1), runif(200, 0, query_full$height - 1))
  expected <- cbind(pts, 1) %*% t(G[1:2, ])
  for (trans in list(c("0", "None", "0", "None", "0.3", "0.1"),
                     c("270", "Flop", "90", "Flip", "0.15", "0.35"))) {
    mapping_parameters$rotate_query_image2 <- trans[1]
    mapping_parameters$flipflop_query_image2 <- trans[2]
    mapping_parameters$rotate_ref_image1 <- trans[3]
    mapping_parameters$flipflop_ref_image1 <- trans[4]
    mapping_parameters$scale_query_image2 <- as.numeric(trans[5])
    mapping_parameters$scale_ref_image1 <- as.numeric(trans[6])
    for (method in c("Affine", "Homography")) {
      mapping_parameters$Method <- method
      res <- suppressMessages(VoltRon:::computeAutomatedPairwiseTransform(
        list(ref_images, query_images), NULL, query_ind = 2, ref_ind = 1,
        input = mapping_parameters, compute_accuracy = FALSE
      ))
      expect_length(res$mapping, 1)
      expect_lt(max(abs(suppressMessages(VoltRon:::applyMapping(pts, res$mapping)) - expected)), 1e-3)
    }
  }
})

test_that("automated registration warns if no transformation matrix is found", {

  # get data
  data("xenium_data")
  images <- VoltRon:::getRegistrationImages(xenium_data)$images

  # OpenCV finds no transformation matrix, the reference image is oriented
  local_mocked_bindings(
    getRcppAutomatedRegistration = function(...) list(list(matrix(numeric(0), 0, 0), NULL)),
    .package = "VoltRon"
  )
  mapping_parameters$Method <- "Affine"
  mapping_parameters$rotate_ref_image1 <- "90"
  expect_warning(
    res <- suppressMessages(VoltRon:::computeAutomatedPairwiseTransform(
      list(images, images), NULL, query_ind = 2, ref_ind = 1,
      input = mapping_parameters, compute_accuracy = FALSE
    )),
    "No transformation matrix was found when registering image 2 to image 1"
  )
  expect_length(res$mapping, 1)
  expect_equal(dim(res$mapping[[1]]), c(0, 0))
})

test_that("non-rigid registration on an oriented reference image ends with its orientation", {

  # check RSTalign installed
  skip_if_not_installed("RSTalign")

  # get data
  data("xenium_data")

  # lddmm, few iterations on a small working grid, both images are oriented
  mapping_parameters$Method <- "Affine + Non-Rigid"
  mapping_parameters$nonrigid <- "LDDMM (RSTalign)"
  mapping_parameters$lddmm <- list(niter = 50, max_size = 100)
  mapping_parameters$rotate_query_image2 <- "270"
  mapping_parameters$flipflop_query_image2 <- "Flop"
  mapping_parameters$rotate_ref_image1 <- "90"
  mapping_parameters$flipflop_ref_image1 <- "Flip"

  # the mapping is the coarse transformation matrix, the non-rigid
  # transformation, of the oriented reference image, and the matrix that orients
  # the reference image back
  images <- VoltRon:::getRegistrationImages(xenium_data)$images
  res <- suppressMessages(VoltRon:::computeAutomatedPairwiseTransform(
    list(images, images), NULL, query_ind = 2, ref_ind = 1,
    input = mapping_parameters, compute_accuracy = FALSE
  ))
  expect_length(res$mapping, 3)
  expect_equal(dim(res$mapping[[1]]), c(2, 3))
  expect_true(VoltRon:::.is_lddmm_transform(res$mapping[[2]]))
  info <- VoltRon:::getImageInfo(images[[1]])
  expect_equal(res$mapping[[3]],
               solve(VoltRon:::getTransformationMatrix(info$width, info$height, 90, "Flip"))[1:2, ])

  # registering a dataset onto itself gives the identity, and the mapping is
  # returned in the mapping parameters (none for the reference)
  reg <- registerSpatialData(reference_spatdata = xenium_data,
                             query_spatdata = xenium_data,
                             mapping_parameters = mapping_parameters,
                             interactive = FALSE)
  coords <- vrCoordinates(xenium_data)[, c("x", "y")]
  registered <- vrCoordinates(reg$registered_spat[[2]])[rownames(coords), c("x", "y")]
  expect_lt(max(sqrt(rowSums((registered - coords)^2))), 1)
  expect_named(reg$mapping_parameters$mapping, c("1", "2"))
  expect_null(reg$mapping_parameters$mapping[["1"]])
  expect_equal(reg$mapping_parameters$mapping[["2"]], res$mapping, tolerance = 1e-6)
})

test_that("points of an assay are mapped in the image space of its own image", {

  # get data
  data("xenium_data")
  assay <- vrAssayNames(xenium_data)
  ref_image <- vrImages(xenium_data)
  height <- VoltRon:::getImageInfo(ref_image)$height

  # a shift of (10, 20) in the image space (y going down), the registration
  # image of the query (here shorter) is not the image of the assay
  mapping <- list(rbind(c(1, 0, 10), c(0, 1, 20)))
  query_image <- magick::image_blank(689, 300, "black")
  reg <- suppressMessages(VoltRon:::applyPerspectiveTransform(
    xenium_data, assay = assay, mapping = mapping,
    reference_image = ref_image, query_image = query_image
  ))
  coords <- vrCoordinates(xenium_data)[, c("x", "y")]
  registered <- vrCoordinates(reg[[assay]])[rownames(coords), c("x", "y")]
  expect_equal(unname(colMeans(registered - coords)), c(10, -20), tolerance = 1e-6)
})

test_that("manual registration moves points as the landmarks", {

  # get data
  data("xenium_data")

  # the landmarks of the query are those of the reference moved by (30, 50)
  mapping_parameters$automatictag <- FALSE
  mapping_parameters$Method <- "Affine"
  ref <- dplyr::tibble(KeyPoint = 1:4, x = c(100, 500, 120, 480), y = c(100, 120, 400, 420))
  query <- ref
  query$x <- query$x + 30
  query$y <- query$y + 50
  mapping_parameters$keypoints <- list(`1-2` = list(ref = ref, query = query))
  reg <- registerSpatialData(reference_spatdata = xenium_data,
                             query_spatdata = xenium_data,
                             mapping_parameters = mapping_parameters,
                             interactive = FALSE)
  coords <- vrCoordinates(xenium_data)[, c("x", "y")]
  registered <- vrCoordinates(reg$registered_spat[[2]])[rownames(coords), c("x", "y")]
  expect_equal(unname(colMeans(registered - coords)), c(-30, -50), tolerance = 1e-4)

  # the mapping of the landmarks, in the image space (y going down), is returned
  # in the mapping parameters
  expect_null(reg$mapping_parameters$mapping[["1"]])
  expect_equal(reg$mapping_parameters$mapping[["2"]][[1]],
               rbind(c(1, 0, -30), c(0, 1, 50)), tolerance = 1e-6)
})
