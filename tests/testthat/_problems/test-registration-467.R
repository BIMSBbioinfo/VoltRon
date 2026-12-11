# Extracted from test-registration.R:467

# prequel ----------------------------------------------------------------------
mapping_parameters_file <- system.file(package = "VoltRon", "extdata/xenium_mappingparameters.rds")
mapping_parameters <- readRDS(mapping_parameters_file)
mapping_parameters$nonrigid <- "TPS (OpenCV)"
mapping_parameters_nonrigid_file <- system.file(package = "VoltRon", "extdata/xenium_mappingparameters_nonrigid.rds")
mapping_parameters_nonrigid <- readRDS(mapping_parameters_nonrigid_file)
mapping_parameters_nonrigid$nonrigid <- "TPS (OpenCV)"
mapping_parameters_landmarks_file <- system.file(package = "VoltRon", "extdata/xenium_mappingparameters_landmarks.rds")
mapping_parameters_landmarks <- readRDS(mapping_parameters_landmarks_file)
remove_image <- function(object) {
  assay <- vrAssayNames(object)
  spatial <- vrMainSpatial(object[[assay]])
  object[[assay]]@image[[spatial]]@image <- list()
  object[[assay]]@image[[spatial]]@main_channel <- ""
  object
}

# test -------------------------------------------------------------------------
data("xenium_data")
xenium_data_imageless <- remove_image(xenium_data)
skip_if_not_installed("RSTalign")
coords <- vrCoordinates(xenium_data_imageless)[, c("x", "y")]
len <- max(apply(coords, 2, function(z) diff(range(z))))
deformed <- vrCoordinates(xenium_data_imageless)
deformed[, "x"] <- coords[, "x"] + 0.04 * len * sin(2 * pi * (coords[, "y"] - min(coords[, "y"])) / len)
deformed[, "y"] <- coords[, "y"] + 0.04 * len * sin(2 * pi * (coords[, "x"] - min(coords[, "x"])) / len)
query <- xenium_data_imageless
vrCoordinates(query) <- deformed
mapping_parameters_landmarks$Method <- "Homography + Non-Rigid"
mapping_parameters_landmarks$nonrigid <- "LDDMM (RSTalign)"
mapping_parameters_landmarks$lddmm <- list(niter = 300, max_size = 150)
reg <- registerSpatialData(reference_spatdata = xenium_data_imageless,
                             query_spatdata = query,
                             mapping_parameters = mapping_parameters_landmarks,
                             interactive = FALSE)
registered <- vrCoordinates(reg$registered_spat[[2]])[rownames(coords), c("x", "y")]
error_before <- median(sqrt(rowSums((deformed[, c("x", "y")] - coords)^2)))
error_after <- median(sqrt(rowSums((registered - coords)^2)))
expect_lt(error_after, error_before / 5)
