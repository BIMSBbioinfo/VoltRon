# Testing embedding images of tile (pixel-based) assays ####

# a grid of pixels (columns from the left, rows from the bottom) with features
make_pixel_grid <- function(nx = 6, ny = 5, tile.size = 10, nfeat = 8, seed = 1,
                            assay.type = "tile") {
  set.seed(seed)
  coords <- as.matrix(expand.grid(
    x = (seq_len(nx) - 0.5) * tile.size,
    y = (seq_len(ny) - 0.5) * tile.size
  ))
  rownames(coords) <- paste0("pixel", seq_len(nrow(coords)))
  data <- matrix(
    rpois(nfeat * nrow(coords), 5),
    nrow = nfeat,
    dimnames = list(paste0("feature", seq_len(nfeat)), rownames(coords))
  )
  params <- if (assay.type == "tile") list(tile.size = tile.size) else list()
  formVoltRon(
    data,
    coords = coords,
    assay.type = assay.type,
    params = params,
    sample_name = paste0("section", seed)
  )
}

test_that("getEmbeddingImage", {
  nx <- 6
  ny <- 5
  tile.size <- 10
  vrobj <- make_pixel_grid(nx, ny, tile.size)
  vrobj <- getPCA(vrobj, dims = 3)
  vrobj <- getEmbeddingImage(vrobj, embedding = "pca", dims = 1:3, probs = c(0, 1))

  # the image is the main image of the assay and fits the coordinates of tiles
  assay <- vrobj[["Assay1"]]
  expect_equal(vrImageChannelNames(assay@image[[vrMainSpatial(assay)]]), "pca")
  expect_equal(vrMainChannel(assay), "pca")
  img <- vrImages(vrobj)
  expect_s3_class(img, "magick-image")
  info <- magick::image_info(img)
  expect_equal(c(info$width, info$height), c(nx, ny) * tile.size)

  # each tile is a block with the scaled embedding as RGB, the largest y is the top row
  pixels <- magick::image_data(img, channels = "rgb")
  pcs <- vrEmbeddings(vrobj, type = "pca")
  coords <- vrCoordinates(vrobj)
  col <- round((coords[, "x"] - min(coords[, "x"])) / tile.size) + 1
  row <- round((max(coords[, "y"]) - coords[, "y"]) / tile.size) + 1
  for (pixel in rownames(coords)) {
    xs <- (col[pixel] - 1) * tile.size + seq_len(tile.size)
    ys <- (row[pixel] - 1) * tile.size + seq_len(tile.size)
    for (k in 1:3) {
      expected <- 255 * (pcs[pixel, k] - min(pcs[, k])) / diff(range(pcs[, k]))
      block <- as.integer(pixels[k, xs, ys])
      expect_true(all(block == block[1]))
      expect_lte(abs(block[1] - expected), 1)
    }
  }
  # the first pixel is at the bottom left of the grid
  expect_equal(unname(col[1]), 1)
  expect_equal(unname(row[1]), ny)

  # default quantile clipping uses the full range of values
  vrobj2 <- getEmbeddingImage(vrobj, embedding = "pca", dims = 1:3, channel = "clipped")
  pixels2 <- magick::image_data(vrImages(vrobj2, channel = "clipped"), channels = "rgb")
  for (k in 1:3) {
    expect_equal(min(as.integer(pixels2[k, , ])), 0)
    expect_equal(max(as.integer(pixels2[k, , ])), 255)
  }

  # another channel is added without replacing the main channel
  expect_equal(vrMainChannel(vrobj2[["Assay1"]]), "pca")
  expect_equal(
    sort(vrImageChannelNames(vrobj2[["Assay1"]]@image[[vrMainSpatial(assay)]])),
    c("clipped", "pca")
  )

  # gray scale image of a single dimension
  vrobj3 <- getEmbeddingImage(vrobj, embedding = "pca", dims = 2, channel = "gray")
  pixels3 <- magick::image_data(vrImages(vrobj3, channel = "gray"), channels = "rgb")
  expect_equal(pixels3[1, , ], pixels3[2, , ])
  expect_equal(pixels3[1, , ], pixels3[3, , ])
})

test_that("getEmbeddingImage with missing pixels and background", {
  vrobj <- make_pixel_grid(6, 5, 10)
  vrobj <- getPCA(vrobj, dims = 3)

  # remove the first pixel at the bottom left (still on a grid with 6 x 5 pixels)
  vrsub <- subsetVoltRon(vrobj, spatialpoints = vrSpatialPoints(vrobj)[-1])
  expect_equal(length(vrSpatialPoints(vrsub)), 29)
  vrsub <- getEmbeddingImage(vrsub, background = "white")
  pixels <- magick::image_data(vrImages(vrsub), channels = "rgb")
  expect_equal(as.integer(pixels[, 5, 45]), c(255, 255, 255))
  vrsub <- getEmbeddingImage(vrsub, background = "black", channel = "black")
  pixels <- magick::image_data(vrImages(vrsub, channel = "black"), channels = "rgb")
  expect_equal(as.integer(pixels[, 5, 45]), c(0, 0, 0))
})

test_that("getEmbeddingImage with multiple sections", {
  vrobj <- merge(
    make_pixel_grid(6, 5, 10, seed = 1),
    make_pixel_grid(6, 5, 10, seed = 2),
    verbose = FALSE
  )
  vrobj <- getPCA(vrobj, dims = 3)
  vrobj <- getEmbeddingImage(vrobj, assay = "all")
  assays <- vrAssayNames(vrobj, assay = "all")
  expect_equal(length(assays), 2)
  for (assy in assays) {
    expect_equal(vrMainChannel(vrobj[[assy]]), "pca")
    info <- magick::image_info(vrImages(vrobj[[assy]]))
    expect_equal(c(info$width, info$height), c(60, 50))
  }
})

test_that("getEmbeddingImage errors", {
  vrobj <- make_pixel_grid()
  expect_error(getEmbeddingImage(vrobj), "not among the embeddings")
  vrobj <- getPCA(vrobj, dims = 3)
  expect_error(getEmbeddingImage(vrobj, dims = 1:2), "three dimensions")
  expect_error(getEmbeddingImage(vrobj, dims = 1:4), "three dimensions")
  expect_error(getEmbeddingImage(vrobj, dims = c(1, 2, 4)), "only 3 dimensions")
  expect_error(getEmbeddingImage(vrobj, probs = c(0.9, 0.1)), "probs")
  expect_error(getEmbeddingImage(vrobj, probs = 0.5), "probs")

  # only tile assays
  vrcells <- make_pixel_grid(assay.type = "cell")
  vrcells <- getPCA(vrcells, dims = 3)
  expect_error(getEmbeddingImage(vrcells), "tile")
})
