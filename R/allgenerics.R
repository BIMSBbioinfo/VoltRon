#' @include zzz.R
#'
NULL

####
# General ####
####

#' vrFeatures
#'
#' Get names of the features.
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrFeatures
#' @export vrFeatures
#' @order 1
setGeneric("vrFeatures", function(object, ...) standardGeneric("vrFeatures"))

#' Feature Data
#'
#' Get and set feature data from the main.assay
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrFeatureData
#' @export vrFeatureData
#' @order 1
setGeneric("vrFeatureData", function(object, ...) {
  standardGeneric("vrFeatureData")
})

#' @rdname vrFeatureData
#' @export vrFeatureData<-
setGeneric("vrFeatureData<-", function(object, ..., value) {
  standardGeneric("vrFeatureData<-")
})

#' getFeatures
#'
#' Get variable features of assays
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname getFeatures
#' @export getFeatures
setGeneric("getFeatures", function(object, ...) standardGeneric("getFeatures"))

#' vrData
#'
#' Get data of assays
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrData
#' @export vrData
#' @order 1
setGeneric("vrData", function(object, ...) standardGeneric("vrData"))

#' generateTileData
#'
#' Generating data matrices for tile-based VoltRon objects from images
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname generateTileData
#' @export generateTileData
#' @order 1
setGeneric("generateTileData", function(object, ...) {
  standardGeneric("generateTileData")
})

#' changeSampleNames
#'
#' change sample names of VoltRon or other objects
#'
#' @param object a VoltRon or vrMetadata object.
#' @param ... arguments passed to other methods.
#'
#' @rdname changeSampleNames
#'
#' @noRd
setGeneric("changeSampleNames", function(object, ...) {
  standardGeneric("changeSampleNames")
})

#' changeAssayNames
#'
#' change assay names of VoltRon or other objects
#'
#' @param object a VoltRon, vrSample or vrLayer object.
#' @param ... arguments passed to other methods.
#'
#' @rdname changeAssayNames
#'
#' @noRd
setGeneric("changeAssayNames", function(object, ...) {
  standardGeneric("changeAssayNames")
})

####
# Assay ####
####

#' Main Assay
#'
#' Get and set the main assay of a VoltRon object
#'
#' @param object a VoltRon object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrMainAssay
#' @export vrMainAssay
setGeneric("vrMainAssay", function(object, ...) standardGeneric("vrMainAssay"))

#' @param value new assay name
#'
#' @rdname vrMainAssay
#' @export vrMainAssay<-
setGeneric("vrMainAssay<-", function(object, ..., value) {
  standardGeneric("vrMainAssay<-")
})

#' Update Assay
#'
#' update assays from vrAssay to vrAssayV2
#'
#' @param object a VoltRon object.
#' @param ... arguments passed to other methods.
#'
#' @rdname updateAssay
#' @export updateAssay
setGeneric("updateAssay", function(object, ...) standardGeneric("updateAssay"))

#' Add Assay
#'
#' add a new assay (vrAssay object) to a VoltRon object
#'
#' @param object a VoltRon object.
#' @param ... arguments passed to other methods.
#'
#' @rdname addAssay
#' @export addAssay
setGeneric("addAssay", function(object, ...) standardGeneric("addAssay"))

#' Get Assay names
#'
#' Given a VoltRon, vrMetadata or vrAssay object, get/set names of assays.
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrAssayNames
#' @export vrAssayNames
#' @order 1
setGeneric("vrAssayNames", function(object, ...) {
  standardGeneric("vrAssayNames")
})

#' @rdname vrAssayNames
#' @noRd
setGeneric("vrAssayNames<-", function(object, ..., value) {
  standardGeneric("vrAssayNames<-")
})

#' Get assay types
#'
#' Given a VoltRon or vrAssay object, get types of assays.
#' Here, an assay type is of either tile, molecule, cell, spot or ROI.
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrAssayTypes
#' @export vrAssayTypes
#' @order 1
setGeneric("vrAssayTypes", function(object, ...) {
  standardGeneric("vrAssayTypes")
})

####
# Sample ####
####

#' Get Sample names
#'
#' Given a vrMetadata object, give names of samples
#'
#' @param object a vrMetadata object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrSampleNames
#' @export vrSampleNames
setGeneric("vrSampleNames", function(object, ...) {
  standardGeneric("vrSampleNames")
})

####
# Metadata ####
####

#' Metadata
#'
#' Get the metadata of a VoltRon object.
#'
#' @param object a VoltRon object.
#' @param ... arguments passed to other methods.
#'
#' @rdname Metadata
#' @export Metadata
setGeneric("Metadata", function(object, ...) standardGeneric("Metadata"))

#' @param value new metadata
#'
#' @rdname Metadata
setGeneric("Metadata<-", function(object, ..., value) {
  standardGeneric("Metadata<-")
})

####
# Processing ####
####

#' Normalize Data
#'
#' Given a VoltRon or vrAssay object, normalize the raw count data.
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname normalizeData
#' @export normalizeData
setGeneric("normalizeData", function(object, ...) {
  standardGeneric("normalizeData")
})

#' LogNorm
#'
#' Log normalization of a count matrix, i.e. divide each column
#' by its depth, multiply by a size factor and take \code{log(x + 1)}.
#'
#' @param rawdata a count matrix (features x spatial points). On-disk matrices
#' (BPCells or DelayedArray) are handled by methods in the \pkg{VoltRonStore}
#' package.
#' @param ... arguments passed to other methods.
#'
#' @return a normalized matrix of the same type as \code{rawdata}.
#'
#' @rdname LogNorm
#' @export LogNorm
setGeneric("LogNorm", function(rawdata, ...) standardGeneric("LogNorm"))

#' getDivideSweep
#'
#' Divide each column of a count matrix by a column-specific divisor.
#'
#' @param rawdata a count matrix (features x spatial points). On-disk matrices
#' (BPCells or DelayedArray) are handled by methods in the \pkg{VoltRonStore}
#' package.
#' @param ... arguments passed to other methods.
#'
#' @return a matrix of the same type as \code{rawdata}.
#'
#' @rdname getDivideSweep
#' @export getDivideSweep
setGeneric("getDivideSweep", function(rawdata, ...) {
  standardGeneric("getDivideSweep")
})

#' getVstData
#'
#' Mean and variance of each feature, used for variance stabilizing
#' feature selection, see \link{getFeatures}.
#'
#' @param rawdata a count matrix (features x spatial points). On-disk matrices
#' (BPCells or DelayedArray) are handled by methods in the \pkg{VoltRonStore}
#' package.
#' @param ... arguments passed to other methods.
#'
#' @return a data.frame with columns \code{mean} and \code{var}, one row
#' per feature.
#'
#' @rdname getVstData
#' @export getVstData
setGeneric("getVstData", function(rawdata, ...) standardGeneric("getVstData"))

#' getMaxCount
#'
#' Indices of the features with at least one count above \code{max.count}
#' across spatial points, used for low count filtering in
#' \link{getFeatures}.
#'
#' @param rawdata a count matrix (features x spatial points). On-disk matrices
#' (BPCells or DelayedArray) are handled by methods in the \pkg{VoltRonStore}
#' package.
#' @param ... arguments passed to other methods.
#'
#' @return an integer vector of row indices.
#'
#' @rdname getMaxCount
#' @export getMaxCount
setGeneric("getMaxCount", function(rawdata, ...) standardGeneric("getMaxCount"))

####
# Analysis ####
####

#' transferData
#'
#' Transfering features across spatial omics assays and single cell assays (Seurat or SingleCellExperiment). 
#' This functions facilitates the transfer of features between both (i) VoltRon assays in a common 
#' coordinate system and tissue block, and also (ii) features between a VoltRon assay and a single cell assay 
#' with Seurat or SingleCellExperiment object.  
#'
#' @param object a VoltRon object
#' @param from if a character, the name of the assay whose data transfered to the second assay, 
#' otherwise a single cell object of class Seurat or SingleCellExperiment whose data is 
#' transfered to the VoltRon assay provided in \code{to}.
#' @param to the name or class of target assay where data is transfered to
#' @param features the set of features from \link{vrFeatures} or metadata columns from \link{Metadata} 
#' that are transferred. Only one metadata feature can be transferred at a time.
#' @param expand if TRUE, metadata features will be transformed into
#' dummy features where each category in the feature will be a new feature.
#' If FALSE, metadata features will not be transformed and transfered as
#' metadata columns, else the decision will be made automatically.
#' @param new_feature_name the name of the new feature set created
#' from the source assay defined in \code{from} argument.
#' Only used when a new assay in created. If a \code{features} is a metadata 
#' column and \code{from} is a single cell object of Seurat or 
#' SingleCellExperiment, then \code{new_feature_name} is the name of the new 
#' metadata column in the VoltRon object.
#' @param sc.assay When \code{from} is a single cell object (Seurat or 
#' SingleCellExperiment), sc.assay can be provided to choose a specific assay
#' from the single cell object. 
#' @param pc.dims the number of dimensions extracted from PCA. Only used 
#' when \code{sc.object} is a Seurat or SingleCellExperiment object.
#' @param seed seed
#' @param ... arguments passed to other methods.
#'
#' @rdname transferData
#' @export transferData
#' @order 1
setGeneric("transferData", function(object, from, ...) {
  standardGeneric("transferData")
})

#' getPCA
#'
#' calculate PCA of the VoltRon objects
#'
#' @param object a VoltRon object
#' @param assay assay name (exp: Assay1) or assay class
#' (exp: Visium, Xenium), see \link{SampleMetadata}.
#' if NULL, the default assay will be used, see \link{vrMainAssay}.
#' @param features the selected features for PCA reduction
#' @param feat_type the feature set type
#' @param data.type the type of data used to calculate PCA from:
#' "norm" (default), "raw" or an existing embeddings \link{vrEmbeddingNames}.
#' @param dims the number of dimensions extracted from PCA
#' @param pca.key the key name for the embedding, default: pca
#' @param n.workers the number of cores/workers use for parallelization.
#' @param overwrite Whether the existing embedding with name 'type'
#' should be overwritten in \link{vrEmbeddings}
#' @param seed seed
#' @param ... arguments passed to other methods.
#'
#' @importFrom BiocSingular runPCA FastAutoParam
#'
#' @rdname getPCA
#' @export getPCA
#' @order 1
setGeneric("getPCA", function(object, ...) {
  standardGeneric("getPCA")
})

####
# Embedding ####
####

#' Get Embedding names
#'
#' Given a VoltRon or vrAssay object, give names of embeddings
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrEmbeddingNames
#' @export vrEmbeddingNames
#' @order 1
setGeneric("vrEmbeddingNames", function(object, ...) {
  standardGeneric("vrEmbeddingNames")
})

#' vrEmbeddings
#'
#' Given a VoltRon or vrAssay object, get embeddings of spatial points
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrEmbeddings
#' @export vrEmbeddings
#' @order 1
setGeneric("vrEmbeddings", function(object, ...) {
  standardGeneric("vrEmbeddings")
})

#' @param value new embedding data
#'
#' @rdname vrEmbeddings
#' @export vrEmbeddings<-
setGeneric("vrEmbeddings<-", function(object, ..., value) {
  standardGeneric("vrEmbeddings<-")
})

####
# Feature ####
####

#' addFeature
#'
#' add a new feature set to a vrAssay (or VoltRon) object
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname addFeature
#' @export addFeature
#' @order 1
setGeneric("addFeature", function(object, ...) standardGeneric("addFeature"))

#' vrMainFeatureType
#'
#' Get the main feature type
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrMainFeatureType
#' @export vrMainFeatureType
#' @order 1
setGeneric("vrMainFeatureType", function(object, ...) {
  standardGeneric("vrMainFeatureType")
})

#' vrMainFeatureType
#'
#' Set the main image
#'
#' @param value the name of main feature set.
#'
#' @rdname vrMainFeatureType
#' @export vrMainFeatureType<-
setGeneric("vrMainFeatureType<-", function(object, ..., value) {
  standardGeneric("vrMainFeatureType<-")
})

#' vrFeatureTypeNames
#'
#' Get the names of the feature types
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrFeatureTypeNames
#' @export vrFeatureTypeNames
#' @order 1
setGeneric("vrFeatureTypeNames", function(object, ...) {
  standardGeneric("vrFeatureTypeNames")
})

####
# Spatial ####
####

#' vrSpatialPoints
#'
#' Get and set spatial entities.
#'
#' @param object a VoltRon, vrSample, vrLayer, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrSpatialPoints
#' @export vrSpatialPoints
#' @order 1
#'
#' @examples
#' vrSpatialPoints(visium_data)
#' vrSpatialPoints(visium_data, assay = "Visium")
#' vrSpatialPoints(visium_data, assay = "Assay1")
setGeneric("vrSpatialPoints", function(object, ...) {
  standardGeneric("vrSpatialPoints")
})

#' @param value names for spatial points
#'
#' @rdname vrSpatialPoints
#' @export vrSpatialPoints<-
setGeneric("vrSpatialPoints<-", function(object, ..., value) {
  standardGeneric("vrSpatialPoints<-")
})

#' vrCoordinates
#'
#' Given a VoltRon, vrAssay or vrSpatial object, get and set the coordinates of assays and coordinate systems
#'
#' @param object a VoltRon, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrCoordinates
#' @export vrCoordinates
#' @order 1
setGeneric("vrCoordinates", function(object, ...) {
  standardGeneric("vrCoordinates")
})

#' @param value coordinates
#'
#' @rdname vrCoordinates
#' @export vrCoordinates<-
setGeneric("vrCoordinates<-", function(object, ..., value) {
  standardGeneric("vrCoordinates<-")
})

#' vrSegments
#'
#' Given a VoltRon, vrAssay or vrSpatial object, get and set the segment coordinates of assays and coordinate systems
#'
#' @param object a VoltRon, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrSegments
#' @export vrSegments
#' @order 1
setGeneric("vrSegments", function(object, ...) standardGeneric("vrSegments"))

#' @param value segments
#'
#' @rdname vrSegments
#' @export vrSegments<-
setGeneric("vrSegments<-", function(object, ..., value) {
  standardGeneric("vrSegments<-")
})

#' flipCoordinates
#'
#' Flip the coordinates of spatial points in the y axis direction.
#'
#' @param object a VoltRon, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname flipCoordinates
#' @export flipCoordinates
#' @order 1
setGeneric("flipCoordinates", function(object, ...) {
  standardGeneric("flipCoordinates")
})

####
# Image ####
####

#' vrImages
#'
#' Get images of VoltRon objects
#'
#' @param object a VoltRon, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrImages
#' @export vrImages
#' @order 1
setGeneric("vrImages", function(object, ...) standardGeneric("vrImages"))

#' @param value a raster image or an image of \code{magick-image} object
#'
#' @rdname vrImages
#' @export vrImages<-
setGeneric("vrImages<-", function(object, ..., value) {
  standardGeneric("vrImages<-")
})

#' vrImageNames
#'
#' Get names of all images
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrImageNames
#' @export vrImageNames
setGeneric("vrImageNames", function(object, ...) {
  standardGeneric("vrImageNames")
})

#' vrSpatialNames
#'
#' Get names of all spatial systems
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrSpatialNames
#' @export vrSpatialNames
setGeneric("vrSpatialNames", function(object, ...) {
  standardGeneric("vrSpatialNames")
})

#' vrImageChannelNames
#'
#' Get names of all image channels
#'
#' @param object a VoltRon, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrImageChannelNames
#' @export vrImageChannelNames
#'
setGeneric("vrImageChannelNames", function(object, ...) {
  standardGeneric("vrImageChannelNames")
})

#' vrMainImage
#'
#' Get the main image
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrMainImage
#' @export vrMainImage
#' @order 1
setGeneric("vrMainImage", function(object, ...) standardGeneric("vrMainImage"))

#' vrMainSpatial
#'
#' Get the main spatial system name
#'
#' @param object a VoltRon or vrAssay object.
#' @param ... arguments passed to other methods.
#'
#' @rdname vrMainSpatial
#' @export vrMainSpatial
#' @order 1
setGeneric("vrMainSpatial", function(object, ...) {
  standardGeneric("vrMainSpatial")
})

#' vrMainImage
#'
#' Set the main image
#'
#' @param value the name of main spatial coordinate system.
#'
#' @rdname vrMainImage
#' @export vrMainImage<-
setGeneric("vrMainImage<-", function(object, ..., value) {
  standardGeneric("vrMainImage<-")
})

#' vrMainSpatial
#'
#' Set the main image
#'
#' @param value the name of main spatial coordinate system
#'
#' @rdname vrMainSpatial
#' @export vrMainSpatial<-
setGeneric("vrMainSpatial<-", function(object, ..., value) {
  standardGeneric("vrMainSpatial<-")
})

#' vrMainChannel
#'
#' Get and set the main channel name of the spatial system.
#' @param ... arguments passed to other methods.
#'
#' @param object a vrAssay or vrSpatial object
#'
#' @rdname vrMainChannel
#' @export vrMainChannel
#' @order 1
setGeneric("vrMainChannel", function(object, ...) {
  standardGeneric("vrMainChannel")
})

#' @param value the name of main channel of the spatial system
#'
#' @rdname vrMainChannel
#' @export vrMainChannel<-
setGeneric("vrMainChannel<-", function(object, ..., value) {
  standardGeneric("vrMainChannel<-")
})

#' resizeImage
#'
#' Resizing Magick images
#'
#' @param object a VoltRon, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname resizeImage
#' @export resizeImage
#'
setGeneric("resizeImage", function(object, ...) standardGeneric("resizeImage"))

#' modulateImage
#'
#' Modulating Magick images
#'
#' @param object a VoltRon, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname modulateImage
#' @export modulateImage
#'
setGeneric("modulateImage", function(object, ...) {
  standardGeneric("modulateImage")
})

#' combineChannels
#'
#' Combining channels into novel channels of the same image
#'
#' @param object a VoltRon, vrAssay or vrSpatial object.
#' @param ... arguments passed to other methods.
#'
#' @rdname combineChannels
#' @export combineChannels
#'
setGeneric("combineChannels", function(object, ...) {
  standardGeneric("combineChannels")
})

####
# Conversion ####
####

#' as.VoltRon
#'
#' Generic methods for conversion into a VoltRon object
#'
#' @param object a Seurat or SpatialExperiment object
#' @param ... Arguments passed to other methods
#'
#' @rdname as.VoltRon
#' @export as.VoltRon
as.VoltRon <- function(object, ...) {
  UseMethod(generic = 'as.VoltRon', object = object)
}

#' as.Zarr
#'
#' (Deprecated) Generic methods to save VoltRon or magick-image objects as zarr files
#'
#' @param object a VoltRon or magick-image object
#' @param out_path output path to zarr file
#' @param image_id image name
#'
#' @section Deprecated:
#' \code{as.Zarr} and \code{as.OmeZarr} are deprecated and will be removed in a future release.
#' Please use \code{ome_write} of the \href{https://github.com/Huber-group-EMBL/romeo}{romeo} package
#' to write OME-Zarr images. \code{romeo} can be installed from R-universe:
#'
#' \preformatted{install.packages("romeo",
#'   repos = c("https://huber-group-embl.r-universe.dev", BiocManager::repositories()))}
#'
#' @rdname as.Zarr
#' @export as.Zarr
#'
as.Zarr <- function(object, out_path, image_id) {
  UseMethod(generic = 'as.Zarr', object = object)
}
