[![R-CMD-CHECK](https://github.com/BIMSBbioinfo/VoltRon/actions/workflows/r-universe.yml/badge.svg)](https://github.com/BIMSBbioinfo/VoltRon/actions/workflows/r-universe.yml)
[![DOI:10.1101/2023.12.15.571667](https://zenodo.org/badge/DOI/10.1101/2023.12.15.571667-x.svg)](https://doi.org/10.1101/2023.12.15.571667)
[![Publish Docker image](https://github.com/BIMSBbioinfo/VoltRon/actions/workflows/docker.yml/badge.svg)](https://github.com/BIMSBbioinfo/VoltRon/actions/workflows/docker.yml)

# VoltRon <a href="https://github.com/BIMSBbioinfo/VoltRon"><img src="man/figures/logo.png" alt="voltron website" align="right" height="180"/></a>

### Spatial omic analysis toolbox for multi-resolution and multi-omic integration using image registration

### [Website](https://bioinformatics.mdc-berlin.de/VoltRon/) | [Tutorials](https://bioinformatics.mdc-berlin.de/VoltRon/tutorials.html) | [Preprint](https://www.biorxiv.org/content/10.1101/2023.12.15.571667v1)

<br>

![](https://bimsbstatic.mdc-berlin.de/landthaler/VoltRon/Package/images/voltron_framework_box_io.png)

<br>

**VoltRon**  is a spatial omic analysis toolbox for multi-omics integration using spatial image registration. VoltRon is also capable of analyzing multiple types of spatially-aware data modalities.
   
   <ul class="maintext2">
    <li style="padding-bottom: 10px">
    <p style="padding-bottom: 3px"> 
      <strong> Coarse-to-fine Image Alignment </strong> incorporates <a href="https://opencv.org/">OpenCV</a> (<strong>Coarse</strong>) and <a href="https://simpleitk.org/">SimpleITK</a> (<strong>Fine</strong>) tools to align images and spatial omics datasets across same or adjacent tissue sections. Users may interact with built-in mini shiny apps to change alignment parameters and validate alignment accuracy.
    </p>
    <ul class="maintext3">
      <li style="padding-bottom: 10px">
        <strong> Automated Image Registration </strong> uses SIFT and ORB methods (OpenCV) to detect common features across images automatically whereas B-Spline interpolation is used to improve alignment accuracy of local structures.   
      </li>
      <li style="padding-bottom: 10px">
        <strong> Manual Image Registration </strong> helps users to select common features across spatial datasets using reference images stored in VoltRon objects. In case automated image registration doesn't work, you can still align images by manually picking landmark points. Users can also employ B-Spline interpolation after manual coarse alignment.
      </li>
      <li style="padding-bottom: 10px">
        <strong> Non-rigid Image Registration </strong> is performed using both B-Spline (SimpleITK) and Thin-plate-spline (TPS, OpenCV) interpolation methods.
      </li>
      <li style="padding-bottom: 10px">
        <strong> Image-free Alignment </strong> is performed for spatial datasets that are missing their images, i.e. when either or both datasets only have points (cells, spots etc). VoltRon rasterizes observations into images, and follows a semi-automated coarse-to-fine alignment approach: a manual landmark-guided coarse alignment followed by a fine alignment with B-spline (SimpleITK) or thin plate spline (TPS, OpenCV) interpolation, or with LDDMM (RSTalign, experimental).
      </li>
    </ul>  
    </li>
    <li style="padding-bottom: 10px">
    <p style="padding-bottom: 3px"> <strong> Spatially Aware Analysis </strong> allows detecting spatial patterns across cells, spots, molecules and other entities. </p>
    <ul class="maintext3">
      <li style="padding-bottom: 10px padding-top: 10px">
      <strong>(Niche Clustering: Spots)</strong> VoltRon allows integration to single cell RNA datasets using <a href="https://satijalab.org/seurat/">Seurat</a>, <a href="https://www.bioconductor.org/packages/release/bioc/vignettes/SingleCellExperiment/inst/doc/intro.html">SingleCellExperiment</a> and <a href="https://github.com/dmcable/spacexr">spacexr</a> for spot deconvolution. Estimated cell type abundances are then used to cluster spots into groups of cell type niches which are defined as spots with distinct composition of cell types.
      </li>
      <li style="padding-bottom: 2px">
      <strong>(Niche Clustering: Cells)</strong> VoltRon creates spatial neighborhoods around cells to cluster local cellular compositions around all cells which in turn informs users on cell types that are likely within proximity to each other.
      </li>
      <li style="padding-bottom: 1px">
      <strong>(Hot Spot Detection)</strong> VoltRon detects region of locally spatial patterns of cells/molecules/spots that are abundant in biological events and/or features.
      </li>
    </ul>  
    </li>
    <li>
    <p> <strong> Support for Larger-than-memory data </strong> enables storing large feature data matrices and large microscopic images of tissues on disk without overloading memory, thus allowing analysis on large datasets with ease. VoltRon stores large images as pyramid structures to speed up visualization and data retrieval. </p>
    </li>
  </ul>

## Installation

You can install for Linux, Windows and MacOS setups via [r-universe](https://bimsbbioinfo.r-universe.dev/builds) which you may require 
R version >= 4.5.0:

``` r
install.packages('VoltRon', repos = c('https://bimsbbioinfo.r-universe.dev', 
                                      'https://bioc.r-universe.dev',
                                      'https://cloud.r-project.org'))
```

The development version can also be installed from GitHub repository using devtools:

``` r
if (!require("devtools", quietly = TRUE))
    install.packages("devtools")
devtools::install_github("BIMSBbioinfo/VoltRon")
```

Depending on the number of required dependencies, installation may be completed under a minute or may take a few minutes. 

On **Windows** and **MacOS**, OpenCV will be downloaded automatically upon installation. However, [Rtools](https://cran.r-project.org/bin/windows/Rtools/rtools43/rtools.html) may be required to be downloaded too, hence this may take some time!

On **Ubuntu** you may need [`libopencv-dev`](https://packages.debian.org/sid/libopencv-dev):

```sh
sudo apt-get install libopencv-dev
```

## Dependencies

### VoltRonStore

On-disk support of VoltRon objects for large images and data matrices, i.e. `saveVoltRon()` and `loadVoltRon()`, is provided by the `VoltRonStore` package, 
which also installs the dependencies necessary to run VoltRon objects on disk.
The script below will install `VoltRonStore` and dependencies such `BPCells`, `ImageArray`, `HDF5DataFrame` etc.

``` r
if (!require("devtools", quietly = TRUE))
    install.packages("devtools")
devtools::install_github("BIMSBbioinfo/VoltRonStore")
```

or from R-universe:

``` r
install.packages('VoltRonStore', repos = c('https://bimsbbioinfo.r-universe.dev', 
                                           'https://bioc.r-universe.dev',
                                           'https://bnprks.r-universe.dev',
                                           'https://cloud.r-project.org'))
```

See [https://bimsbbioinfo.r-universe.dev/builds](https://bimsbbioinfo.r-universe.dev/builds) for more information.

### SimpleITK

VoltRon incorporates the `SimpleITK` package to execute non-rigid alignment across assays. You can install `SimpleITK` using the light-weight `SimpleITK.foyer` package. 

```r
install.packages("SimpleITK.foyer",
  repos = "https://simpleitk.r-universe.dev",
  type = "source")
```

After installation, you can install a version that `SimpleElastix` was enabled. Beginning from version `2.5.7` all R binaries include Elastix. 

```r
library(SimpleITK.foyer)
install_simpleitk(version = "2.5.7")
```

For more information, plase visit the [SimpleITK.foyer](https://simpleitk.r-universe.dev/SimpleITK.foyer) at R-universe or [SimpleITK](https://simpleitk.readthedocs.io/en/v2.5.7/about.html) website.

### RBioformats

VoltRon incorporates `RBioformats` package to import images from `ome.tiff` files, which requires [Java JDK](https://www.oracle.com/java/technologies/downloads/?er=221886) to be available in your system:

See [https://cran.r-project.org/web/packages/rJava](https://cran.r-project.org/web/packages/rJava) below for more information.

### RCDT

`RCDT` package has been archived as of 15.01.2026. Please install as below: 

``` r
devtools::install_github('stla/RCDT')
```

or 

``` r
install.packages('RCDT', repos = c('https://bimsbbioinfo.r-universe.dev', 
                                   'https://cloud.r-project.org'))
```

## Staying up-to-date

To ask questions please use VoltRon discussion forum on google groups.

- https://groups.google.com/forum/#!forum/voltron_discussion

## Docker Hub

You can also run VoltRon from a container already available in [Docker Hub](https://hub.docker.com/repository/docker/amanukyan1385/rstudio-voltron/general). The docker image is based on the [Rocker Project](https://rocker-project.org/) and can be run from the terminal like below: 

```
docker run --rm -ti -e PASSWORD=<yourpassword> -p 8787:8787 amanukyan1385/rstudio-voltron:main
```

Then, start the RStudio session from the browser at `http://localhost:8787/` and enter `rstudio` as username and `<yourpassword>` as password. 

See [here](https://github.com/BIMSBbioinfo/VoltRon/blob/main/inst/extdata/docker_desktop_instructions.md) for more instructions on how to run the container using [Docker Desktop](https://www.docker.com/products/docker-desktop/).

## References

Manukyan, A., Bahry, E., Wyler, E., Becher, E., Pascual-Reguant, A., Plumbom, I., ... & Akalin, A. (2023). [VoltRon: A Spatial Omics Analysis Platform for Multi-Resolution and Multi-omics Integration using Image Registration](https://www.biorxiv.org/content/10.1101/2023.12.15.571667v1). bioRxiv, 2023-12.

