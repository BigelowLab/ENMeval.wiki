ENMeval-with-sf-stars
================

## Preamble

To what extent can the ENMeval vignette be replicated using the
[sf](https://r-spatial.github.io/sf/)/[stars](https://r-spatial.github.io/stars/)
packages? Below the [original
vignette](https://jamiemkass.github.io/ENMeval/) is adapted for use with
the [`stars` branch](https://github.com/BigelowLab/ENMeval).

### Install `stars` branch

``` r
# not run automatically, please run manually
remotes::install_github("BigelowLab/ENMeval", ref = "stars")
```

### Note use of `NROW` instead of `nrow`

Note that `NROW()` is used in place of `nrow()` to accommodate the use
of `sfc` objects. These are not data-bearing objects, they just have
feature definitions. If a `sfc` object such as `foo` has 1000 features
then `nrow(foo)` will yield `NULL` (meaning no rows), while `NROW(foo)`
will yield 1000. See `?NROW` for more information.

-   [Introduction](#intro)
-   [Data Acquisition & Pre-processing](#data)
-   [Partitioning Occurrences for Evaluation](#partition)
-   [Running ENMeval](#eval)
-   [Model Selection](#select)
-   [Plotting results](#plot)
-   [Null Models](#null)
-   [Metadata](#metadata)
-   [References and Resources](#resources)

## Introduction

[`ENMeval`](https://cran.r-project.org/package=ENMeval) is an R package
that performs automated tuning and evaluations of ecological niche
models (ENMs, a.k.a. species distribution models or SDMs), which can
estimate species’ ranges and niche characteristics using data on species
occurrences and environmental variables (Franklin 2010, Peterson et
al. 2011, Guisan et al. 2017).

Some of the most frequently used ENMs are machine learning algorithms
with settings that can be “tuned” to determine optimal levels of model
complexity (Hastie et al. 2009, Radosavljevic & Anderson 2014, Hallgren
et al. 2019). In implementation, this means building models of varying
settings, then evaluating them and comparing their performance to select
the optimal settings. Such tuning exercises can result in models that
balance goodness-of-fit (i.e., avoiding overfitting) and predictive
ability. Model evaluation is often done with cross-validation, which
consists of partitioning the data into groups, building a model with all
the groups but one, evaluating this model on the left-out group, then
repeating the process until all groups have been left out once (Hastie
et al. 2009, Roberts et al. 2017).

`ENMeval` has one primary function, `ENMevaluate()`, which runs the
tuning analysis and evaluations, returning an `ENMevaluation` object
that contains the results. These results include a table of evaluation
statistics, fitted model objects, and prediction rasters for each
combination of model settings. The older versions of `ENMeval` (0.3.0
and earlier; Muscarella et al. 2014) implemented only the ENM
presence-background algorithm Maxent through the Java software
[maxent.jar](http://biodiversityinformatics.amnh.org/open_source/maxent/)
and the R package [`maxnet`](https://cran.r-project.org/package=maxnet),
but `ENMeval` 2.0 offers functionality for adding and customizing the
implementations of ENM algorithms and their evaluations. This new
version also features automatic generation of metadata, a null model for
calculating effect size and significance of performance metrics, various
plotting tools, options for parallel computing, and more.  
In this updated vignette, we detail a full ENM analysis: acquisition and
processing of input data, sampling background data, deciding on
partitioning methods, tuning models, examining results and selecting
optimal model settings, building null models to test for significance of
performance metrics, and more using `ENMeval` 2.0 and other relevant R
packages. In addition to this vignette, there are other excellent
tutorials on ENMs, some of which can be found in the [References and
Resources](#resources) section.

## Data Acquisition & Pre-processing

We’ll start by downloading an occurrence dataset for [*Bradypus
variegatus*](https://en.wikipedia.org/wiki/Brown-throated_sloth), the
brown-throated sloth. Along the way, if you notice you cannot load a
particular package, simply install it with `install.packages()`, then
try `library()` again.

``` r
# Load packages -- the order here is important because some pkg functions overwrite others.
suppressPackageStartupMessages({
  library(ENMeval)
  library(raster)
  library(stars)
  library(viridisLite)
  library(dplyr)
  library(sf)
})

# Set a random seed in order to be able to reproduce this analysis.
set.seed(48)

# You can search online databases like GBIF using the spocc package (commented below),
# but here we will load in some pre-downloaded data.
# bv <- spocc::occ('Bradypus variegatus', 'gbif', limit=300, has_coords=TRUE)
# occs <- as.data.frame(bv$gbif$data$Bradypus_variegatus[,2:3])
occs <- readRDS("bvariegatus.rds")

# Removing occurrences that have the same coordinates is good practice to
# avoid pseudoreplication.
occs <- occs[!duplicated(occs),] |>
  sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326)
```

We are going to model the climatic niche suitability for our focal
species using climate data from [WorldClim](http://www.worldclim.org/).
WorldClim has a range of variables available at various resolutions; for
simplicity, here we’ll use the 9 bioclimatic variables at 10 arcmin
resolution (about 20 km across at the equator) included in the `dismo`
package from WorldClim 1.4. These climatic data are based on 50-year
averages from 1950-2000.

``` r
# Locate the predictor raster files from the dismo folder.
envs.files <- list.files(path=paste(system.file(package='dismo'), '/ex', sep=''), 
                         pattern='grd', full.names=TRUE)

# Read the raster files into a RasterStack.
# These variables represent 8 bioclimatic variables and one categorical variable "biome".
# Find the descriptions of the bioclimatic variables here: 
# https://www.worldclim.org/data/bioclim.html
envs <- raster::stack(envs.files) |> 
  stars::st_as_stars() |>
  split()
# The biome raster has some NAs for cells that have values in the other rasters.
# Let's mask all rasters to biome to change the value of these cells to NA for all rasters.
# ENMeval will do this automatically, but let's do it here to avoid the warning message later.
# We change back from a RasterBrick to RasterStack because of issues with assigning 
# factor rasters for RasterBricks.
envs[is.na(envs['biome'])] <- NA
# Make sure to declare the categorical variable as a factor
envs <- dplyr::mutate(envs, biome = as.factor(biome))
# Let's now remove occurrences that are cell duplicates -- these are
# occurrences that share a grid cell in the predictor variable rasters.
# Although Maxent does this by default, keep in mind that for other algorithms you may
# or may not want to do this based on the aims of your study.
# Another way to space occurrence records a defined distance from each other to avoid
# spatial autocorrelation is with spatial thinning (Aiello-Lammens et al. 2015).
occs.cells <- stars::st_cells(envs, occs)
occs.cellDups <- duplicated(occs.cells)
occs <- dplyr::filter(occs, occs.cellDups)

# Plot first raster in the stack, the mean annual temperature.
plot(envs[1], main="Mean annual temperature", axes = TRUE, reset = F)

# Add points for all the occurrence points onto the raster.
plot(sf::st_geometry(occs), add = TRUE, pch = 16)

# There are some points east of the Amazon River.
# Suppose we know this is a population that we don't want to include in the model.
# We can remove these points from the analysis by subsetting the occurrences by 
# latitude and longitude.
bb <- sf::st_bbox(c(xmin = -180, ymin = -20, xmax = -45, ymax = 90), 
                  crs = st_crs(occs))
occs <- sf::st_crop(occs, bb)

# Plot the subsetted occurrences to make sure we filtered correctly.
plot(occs, add = TRUE, col = 'orange')
```

![](ENMeval-with-sf-stars_files/figure-gfm/envDownload-1.png)<!-- -->

Now let’s take a look at which areas of this extent are climatically
different with respect to the areas associated with the occurrence
points. To do this, we’ll use the Multivariate Environmental Similarity
surface, or MESS (Elith et al. 2010). Higher positive values indicate
increasing similarity, while higher negative values indicate
dissimilarity. Other methods besides MESS have also been proposed and
warrant exploration (e.g., Owens et al. 2013, Mesgaran et al. 2014).
This is important to investigate when considering model transfer to
other times or places, as environments that are extremely dissimilar to
those used to train the model in the present can result in projections
with high uncertainty (Wenger & Olden 2012, Wright et al. 2015,
Soley-Guardia 2019).

Although the `mess()` function from the dismo package is frequently
used, here we will use tools from the package
[`rmaxent`](https://github.com/johnbaums/rmaxent) (Baumgartner & Wilson
2021) because it also plots maps of the most similar and dissimilar
variables – this functionality is currently included in `ENMeval` in the
`similarity()` function. We will demonstrate the `ENMeval` plotting
functions for environmental similarity later.

``` r
# First we extract the climatic variable values at the occurrence points -- these values are 
# our "reference".
# We remove the categorical variable for these operations because the math only makes sense 
# for continuous variables -- the function will not work with categorical variables.
occs.z <- stars::st_extract(envs[-9], at = occs)
# Now we use the similarity() function (borrowed from the rmaxent package) to calculate 
# environmental similarity metrics of our predictor variable extent compared to the reference
# points.
occs.sim <- similarity(envs[-9], sf::st_drop_geometry(occs.z)) |>
  sapply(stars::st_as_stars, simplify = FALSE) 
occs.sim <- Reduce(c, occs.sim) |>
  stats::setNames(c("mess", "mod", "mos"))

# This is the MESS plot -- increasingly negative values represent increasingly different 
# climatic conditions from the reference (our occurrences), while increasingly positive 
# values are more similar. 
plot(occs.sim['mess'], reset = FALSE, 
     main = "mess - Environmental similarity",
     col = viridisLite::magma(10))
plot(occs, add = TRUE, col = "black")
```

![](ENMeval-with-sf-stars_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

``` r
plot(occs.sim['mod'], reset = FALSE, 
     main = "mod - most different variable",
     col = RColorBrewer::brewer.pal(8, "Set1"))
plot(occs, add = TRUE, col = "black")
```

![](ENMeval-with-sf-stars_files/figure-gfm/unnamed-chunk-2-2.png)<!-- -->

``` r
plot(occs.sim['mos'], reset = FALSE, 
     main = "mos - Most similar variable",
     col = RColorBrewer::brewer.pal(8, "Set1"))
plot(occs, add = TRUE, col = "black")
```

![](ENMeval-with-sf-stars_files/figure-gfm/unnamed-chunk-2-3.png)<!-- -->

Since our models will compare the environment at occurrence localities
to the environment at background localities, we need to sample random
points from a background extent. Now we will specify the study extent
that defines where we sample background data by cropping our global
predictor variable rasters to a smaller region. To help ensure we do not
include areas that are suitable for our species but are unoccupied due
to limitations like dispersal constraints, we will conservatively define
the background extent as an area surrounding our occurrence localities
(VanDerWal et al. 2009, Merow et al. 2013). We will do this by buffering
a bounding box that includes all occurrence localities. Some other
methods of background extent delineation (e.g., minimum convex hulls)
are more conservative because they better characterize the geographic
space holding the points. In any case, this is one of the many things
that you will need to carefully consider for your own study.

``` r
# Now, we project our point data to an equal-area projection, which converts our 
# degrees to meters, which is ideal for buffering (the next step). 
# We use the typical Eckert IV projection.
eckertIV <- "+proj=eck4 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
occs.sf <- sf::st_transform(occs, crs = eckertIV)

# Buffer all occurrences by 500 km, union the polygons together 
# (for visualization), and convert back to a form that the raster package 
# can use. Finally, we reproject the buffers back to WGS84 (lat/lon).
# We choose 500 km here to avoid sampling the Caribbean islands.

occs.buf <- sf::st_buffer(occs.sf, dist = 500000) |>
  sf::st_union() |> 
  sf::st_sf(crs = eckertIV) |>
  sf::st_transform(crs = sf::st_crs(envs))

plot(envs[1], main = names(envs)[1], reset = FALSE)
# To add sf objects to a plot, use add = TRUE
plot(occs, add = TRUE, col = 'orange')
plot(occs.buf, border = "blue", lwd = 3, add = TRUE)
```

![](ENMeval-with-sf-stars_files/figure-gfm/backgExt-1.png)<!-- -->

``` r
# Crop environmental rasters to match the study extent
envs.bg <- sf::st_crop(envs, occs.buf)
# Next, mask the rasters to the shape of the buffers
envs.bg <- envs.bg[occs.buf]
plot(envs.bg[1], main = names(envs)[1], reset = FALSE)
plot(occs, col = 'orange', add = TRUE)
plot(occs.buf, border = "blue", lwd = 3, add = TRUE)
```

![](ENMeval-with-sf-stars_files/figure-gfm/backgExt-2.png)<!-- -->

In the next step, we’ll sample 10,000 random points from the background
(note that the number of background points is also a consideration you
should make with respect to your own study).

``` r
# Randomly sample 10,000 background points from one background extent raster 
# (only one per cell without replacement). Note: Since the raster has <10,000 pixels, 
# you'll get a warning and all pixels will be used for background. We will be sampling 
# from the biome variable because it is missing some grid cells, and we are trying to 
# avoid getting background points with NA. If one raster in the stack has NAs where the
# other rasters have data, ENMeval internally converts these cells to NA.
N <- 10000
bg <- sf::st_sample(occs.buf, N) |>
  sf::st_as_sf() |>
  sf::st_set_geometry("geometry")

# Notice how we have pretty good coverage (every cell).
plot(envs.bg[1], reset = FALSE)
plot(bg, add = TRUE, pch = ".", col = 'orange')
```

![](ENMeval-with-sf-stars_files/figure-gfm/backgPts-1.png)<!-- -->

## Partitioning Occurrences for Evaluation

A run of `ENMevaluate()` begins by using one of seven methods to
partition occurrence localities into validation and training bins
(folds) for *k*-fold cross-validation (Fielding & Bell 1997, Hastie et
al. 2009, Peterson et al. 2011). Data partitioning is done internally by
`ENMevaluate()` based on what the user inputs for the `partitions`
argument, but this can also be done externally using the partitioning
functions. In this section, we explain and illustrate these different
functions. We also demonstrate how to make informative plots of
partitions and the environmental similarity of partitions to the
background or study extent.

1.  [Spatial Block](#block)
2.  [Spatial Checkerboard](#cb1)
3.  [Spatial Hierarchical Checkerboard](#cb2)
4.  [Jackknife (leave-one-out)](#jack)
5.  [Random *k*-fold](#rand)
6.  [Fully Withheld Testing Data](#testing)
7.  [User](#user)

The first three partitioning methods are variations of what
Radosavljevic and Anderson (2014) referred to as ‘masked geographically
structured’ data partitioning. Basically, these methods partition both
occurrence and background records into evaluation bins based on spatial
rules. The intention is to reduce spatial-autocorrelation between points
that are included in the validation and training bins, which can
overinflate model performance, at least for data sets that result from
biased sampling (Veloz 2009, Wenger & Olden 2012, Roberts et al. 2017).
Other spatial partitioning methods for ENMs can be found in the R
package `blockCV` (Valavi et al. 2019), which we demonstrate below for
use with `ENMeval`.

#### 1. Block

First, the ‘block’ method partitions data according to the latitude and
longitude lines that divide the occurrence localities into four spatial
groups of equal numbers (or as close as possible). Both occurrence and
background localities are assigned to each of the four bins based on
their position with respect to these lines – the first direction bisects
the points into two groups, and the second direction bisects each of
these further into two groups each, resulting in four groups. The
resulting object is a list of two vectors that supply the bin
designation for each occurrence and background point. In `ENMeval` 2.0,
users can additionally specify different orientations for the blocking
with the `orientation` argument.

``` r
block <- get.block(occs, bg, orientation = "lat_lon")
# Let's make sure that we have an even number of occurrences in each partition.
table(block$occs.grp)
```

    ## 
    ##  1  2  3  4 
    ## 94 93 94 93

``` r
# We can plot our partitions on one of our predictor variable rasters to visualize 
# where they fall in space.
# The ENMeval 2.0 plotting functions use ggplot2 (Wickham 2016), a popular plotting 
# package for R with many online resources.
# We can add to the ggplots with other ggplot functions in an additive way, making 
# these plots easily customizable.
evalplot.grps(pts = occs, pts.grp = block$occs.grp, envs = envs) + 
  ggplot2::ggtitle("Spatial block partitions: occurrences")
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.block-1.png)<!-- -->

``` r
# PLotting the background shows that the background extent is partitioned in a way 
# that maximizes evenness of points across the four bins, not to maximize evenness of area.
evalplot.grps(pts = bg, pts.grp = block$bg.grp, envs = envs.bg) + 
  ggplot2::ggtitle("Spatial block partitions: background")
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.block-2.png)<!-- -->

``` r
# If we are curious how different the environment associated with each partition is from 
# that of all the others, we can use this function to plot histograms or rasters of MESS 
# predictions with each partition as the reference.
# First we need to extract the predictor variable values at our occurrence and 
# background localities.
occs.z <- stars::st_extract(envs, occs)
bg.z <- stars::st_extract(envs, bg)
evalplot.envSim.hist(sim.type = "mess", ref.data = "occs", occs.z = occs.z, bg.z = bg.z, 
                     occs.grp = block$occs.grp, bg.grp = block$bg.grp, categoricals = "biome")
```

    ## * Ignoring categorical variable biome...

    ## Warning: Removed 6600 rows containing non-finite values (stat_bin).

![](ENMeval-with-sf-stars_files/figure-gfm/part.block-3.png)<!-- -->

``` r
evalplot.envSim.hist(sim.type = "most_diff", ref.data = "occs", occs.z = occs.z, bg.z = bg.z, 
                     occs.grp = block$occs.grp, bg.grp = block$bg.grp, categoricals = "biome")
```

    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.block-4.png)<!-- -->

``` r
evalplot.envSim.hist(sim.type = "most_sim", ref.data = "occs", occs.z = occs.z, bg.z = bg.z, 
                     occs.grp = block$occs.grp, bg.grp = block$bg.grp, categoricals = "biome")
```

    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.block-5.png)<!-- -->

``` r
# Here we plot environmental similarity values for the entire extent with respect 
# to each validation group.
# We use the bb.buf (bounding box buffer) argument to zoom in to our study extent.
evalplot.envSim.map(sim.type = "mess", ref.data = "occs", envs = envs, occs.z = occs.z, 
                    bg.z = bg.z, occs.grp = block$occs.grp, bg.grp = block$bg.grp, 
                    categoricals = "biome", bb.buf = 7)
```

    ## * Similarity values calculated by contrasting occurrences with all cell values in raster extent.

    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.block-6.png)<!-- -->

``` r
evalplot.envSim.map(sim.type = "most_diff", ref.data = "occs", envs = envs, occs.z = occs.z, 
                    bg.z = bg.z, occs.grp = block$occs.grp, bg.grp = block$bg.grp, 
                    categoricals = "biome", bb.buf = 7)
```

    ## * Similarity values calculated by contrasting occurrences with all cell values in raster extent.
    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.block-7.png)<!-- -->

``` r
evalplot.envSim.map(sim.type = "most_sim", ref.data = "occs", envs = envs, occs.z = occs.z, 
                    bg.z = bg.z, occs.grp = block$occs.grp, bg.grp = block$bg.grp, 
                    categoricals = "biome", bb.buf = 7)
```

    ## * Similarity values calculated by contrasting occurrences with all cell values in raster extent.
    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.block-8.png)<!-- -->

#### 2. Checkerboard1

The next two partitioning methods are variants of a ‘checkerboard’
approach to partition occurrence localities (Radosavljevic & Anderson
2014). These generate checkerboard grids across the study extent and
partition the localities into groups based on where they fall on the
checkerboard. In contrast to the block method, both checkerboard methods
subdivide geographic space equally but do not ensure a balanced number
of occurrence localities in each bin. For these methods, the user needs
to provide a raster layer on which to base the underlying checkerboard
pattern. Here we simply use the predictor variable RasterStack.
Additionally, the user needs to define an *aggregation.factor*. This
value specifies the number of grids cells to aggregate when making the
underlying checkerboard pattern.

The checkerboard1 method partitions the points into *k* = 2 spatial
groups using a simple checkerboard pattern.

``` r
cb1 <- get.checkerboard1(occs, envs.bg, bg, aggregation.factor=5)
evalplot.grps(pts = occs, pts.grp = cb1$occs.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck1-1.png)<!-- -->

``` r
# Plotting the background points shows the checkerboard pattern clearly.
evalplot.grps(pts = bg, pts.grp = cb1$bg.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck1-2.png)<!-- -->

``` r
# We can see from the MESS maps that this method results in similar environmental 
# representation between the partitions.
evalplot.envSim.hist(sim.type = "mess", ref.data = "occs", occs.z = occs.z, bg.z = bg.z, 
                     occs.grp = cb1$occs.grp, bg.grp = cb1$bg.grp, categoricals = "biome")
```

    ## * Ignoring categorical variable biome...

    ## Warning in RColorBrewer::brewer.pal(nk, "Set1"): minimal value for n is 3, returning requested palette with 3 different levels

    ## Warning: Removed 2200 rows containing non-finite values (stat_bin).

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck1-3.png)<!-- -->

``` r
evalplot.envSim.map(sim.type = "mess", ref.data = "occs", envs = envs, occs.z = occs.z, 
                    bg.z = bg.z, occs.grp = cb1$occs.grp, bg.grp = cb1$bg.grp, 
                    categoricals = "biome", bb.buf = 7)
```

    ## * Similarity values calculated by contrasting occurrences with all cell values in raster extent.

    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck1-4.png)<!-- -->

``` r
# We can increase the aggregation factor to give the groups bigger boxes.
# This can result in groups that are more environmentally different from each other.
cb1.large <- get.checkerboard1(occs, envs.bg, bg, aggregation.factor=30)
evalplot.grps(pts = occs, pts.grp = cb1.large$occs.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck1-5.png)<!-- -->

``` r
evalplot.grps(pts = bg, pts.grp = cb1.large$bg.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck1-6.png)<!-- -->

``` r
evalplot.envSim.hist(sim.type = "mess", ref.data = "occs", occs.z = occs.z, 
                     bg.z = bg.z, occs.grp = cb1.large$occs.grp, bg.grp = cb1$bg.grp, 
                     categoricals = "biome")
```

    ## * Ignoring categorical variable biome...

    ## Warning in RColorBrewer::brewer.pal(nk, "Set1"): minimal value for n is 3, returning requested palette with 3 different levels

    ## Warning in RColorBrewer::brewer.pal(nk, "Set1"): Removed 2200 rows containing non-finite values (stat_bin).

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck1-7.png)<!-- -->

``` r
evalplot.envSim.map(sim.type = "mess", ref.data = "occs", envs = envs, occs.z = occs.z, 
                    bg.z = bg.z, occs.grp = cb1.large$occs.grp, bg.grp = cb1$bg.grp, 
                    categoricals = "biome", bb.buf = 7)
```

    ## * Similarity values calculated by contrasting occurrences with all cell values in raster extent.
    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck1-8.png)<!-- -->

#### 3. Checkerboard2

The Checkerboard2 method partitions the data into *k* = 4 spatial
groups. This is done by hierarchically aggregating the input raster at
two scales. Presence and background groups are assigned based on which
box they fall into on the hierarchical checkerboard.

``` r
cb2 <- get.checkerboard2(occs, envs.bg, bg, aggregation.factor=c(5,5))
evalplot.grps(pts = occs, pts.grp = cb2$occs.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck2-1.png)<!-- -->

``` r
# Plotting the background points shows the checkerboard pattern very clearly.
evalplot.grps(pts = bg, pts.grp = cb2$bg.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck2-2.png)<!-- -->

``` r
# Different from checkerboard1, some partitions here do show some difference
# in environmental representation, but not as consistently different as with block.
evalplot.envSim.hist(sim.type = "mess", ref.data = "occs", occs.z = occs.z, 
                     bg.z = bg.z, occs.grp = cb2$occs.grp, bg.grp = cb2$bg.grp, 
                     categoricals = "biome")
```

    ## * Ignoring categorical variable biome...

    ## Warning: Removed 6600 rows containing non-finite values (stat_bin).

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck2-3.png)<!-- -->

``` r
evalplot.envSim.map(sim.type = "mess", ref.data = "occs", envs = envs, occs.z = occs.z, 
                    bg.z = bg.z, occs.grp = cb2$occs.grp, bg.grp = cb2$bg.grp, 
                    categoricals = "biome", bb.buf = 7)
```

    ## * Similarity values calculated by contrasting occurrences with all cell values in raster extent.

    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ck2-4.png)<!-- -->

#### 4. Jackknife (leave-one-out)

The next two methods differ from the first three in that (a) they do not
partition the background points into different groups (meaning that the
full background is used to evaluate each partition), and (b) they do not
account for spatial autocorrelation between validation and training
localities. Primarily when working with relatively small data sets
(e.g. \< ca. 25 presence localities), users may choose a special case of
*k*-fold cross-validation where the number of bins (*k*) is equal to the
number of occurrence localities (*n*) in the data set (Pearson et
al. 2007; Shcheglovitova & Anderson 2013). This is referred to as
jackknife, or leave-one-out, partitioning (Hastie et al. 2009). As *n*
models are processed with this partitioning method, the computation time
could be long for large occurrence datasets.

``` r
jack <- get.jackknife(occs, bg)
# If the number of input points is larger than 10, the legend for the groups 
# is suppressed.
evalplot.grps(pts = occs, pts.grp = jack$occs.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.jk-1.png)<!-- -->

#### 5. Random k-fold

The ‘random k-fold’ method partitions occurrence localities randomly
into a user-specified number of (*k*) bins (Hastie et al. 2009). This
method is equivalent to the ‘cross-validate’ partitioning scheme
available in the current version of the Maxent software GUI. Especially
with larger occurrence datasets, this partitioning method could randomly
result in some spatial clustering of groups, which is why spatial
partitioning methods are preferable for addressing spatial
autocorrelation (Roberts et al. 2017). Below, we partition the data into
five random groups.

``` r
rand <- get.randomkfold(occs, bg, k = 5)
evalplot.grps(pts = occs, pts.grp = rand$occs.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.rand-1.png)<!-- -->

``` r
# As the partitions are random, there is no large environmental difference between them.
evalplot.envSim.hist(sim.type = "mess", ref.data = "occs", occs.z = occs.z, 
                     bg.z = bg.z, occs.grp = rand$occs.grp, bg.grp = rand$bg.grp, 
                     categoricals = "biome")
```

    ## * Ignoring categorical variable biome...

    ## Warning: Removed 11000 rows containing non-finite values (stat_bin).

![](ENMeval-with-sf-stars_files/figure-gfm/part.rand-2.png)<!-- -->

``` r
evalplot.envSim.map(sim.type = "mess", ref.data = "occs", envs = envs, occs.z = occs.z, 
                    bg.z = bg.z, occs.grp = rand$occs.grp, bg.grp = rand$bg.grp, 
                    categoricals = "biome", bb.buf = 7)
```

    ## * Similarity values calculated by contrasting occurrences with all cell values in raster extent.

    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.rand-3.png)<!-- -->

#### 6. Fully Withheld Testing Data

The ‘testing’ method evaluates the model on a fully withheld testing
dataset that is not used to create the full model (i.e., not included in
the training data), meaning that cross validation statistics are not
calculated. Evaluations with fully withheld testing data have been shown
to result in models with better transferability (Soley-Guardia et
al. 2019).

To illustrate this, we will make a table containing occurrences
representing both training data and fully withheld testing data (which
we simulate) and plot the partitions in the same way as above. However,
the testing data (group 2) will not become training data for a new
model. Instead, the training data (group 1) is used to make the model,
and the testing data (group 2) are used only to evaluate it. Thus, the
background extent does not include the testing data (a few points fall
inside this extent because of the buffer we applied, but they are not
used as training data).

``` r
# First, let's specify a fake testing occurrence dataset and plot the testing points with 
# the rest of our data
occs.testing <- data.frame(longitude = -runif(10, 55, 65), latitude = runif(10, -10, 0)) |>
  sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326)
# not use of NROW instead of nrow
evalplot.grps(pts = rbind(occs, occs.testing), 
              pts.grp = c(rep(1, NROW(occs)), rep(2, NROW(occs.testing))), envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ind-1.png)<!-- -->

``` r
# Next, let's extract the predictor variable values for our testing points.
occs.testing.z <- stars::st_extract(envs, occs.testing)
# We use the same background groups as random partitions here because the background used 
# for testing data is also from the full study extent. We use here the occs.testing.z 
# parameter to add information for our testing localities, and we set the partitions 
# for occurrences all to zero (as no partitioning is done).
evalplot.envSim.hist(sim.type = "mess", ref.data = "occs", occs.z = occs.z, 
                     bg.z = bg.z, occs.grp = rep(0, NROW(occs)), bg.grp = rand$bg.grp, 
                     categoricals = "biome", occs.testing.z = occs.testing.z)
```

    ## * Ignoring categorical variable biome...

    ## Warning in RColorBrewer::brewer.pal(nk, "Set1"): minimal value for n is 3, returning requested palette with 3 different levels

    ## Warning: Removed 4400 rows containing non-finite values (stat_bin).

![](ENMeval-with-sf-stars_files/figure-gfm/part.ind-2.png)<!-- -->

``` r
evalplot.envSim.map(sim.type = "mess", ref.data = "occs", envs = envs, occs.z = occs.z, 
                    bg.z = bg.z, occs.grp = rep(0, NROW(occs)), bg.grp = rand$bg.grp, 
                    categoricals = "biome", bb.buf = 7, occs.testing.z = occs.testing.z)
```

    ## * Similarity values calculated by contrasting occurrences with all cell values in raster extent.

    ## * Ignoring categorical variable biome...

![](ENMeval-with-sf-stars_files/figure-gfm/part.ind-3.png)<!-- -->

``` r
# We can see what is to be expected -- the testing dataset is much more restricted 
# environmentally than the training data, and thus is much more difference with the 
# study extent.
```

#### 7. User-defined

For maximum flexibility, the last partitioning method is designed so
that users can define *a priori* partitions. This provides a flexible
way to conduct spatially-independent cross-validation with background
masking. For example, we demonstrate partitioning the occurrence data
based on *k*-means groups. The user-defined partition option can also be
used to input partition groups derived from other sources.

``` r
# Here we run a k-means clustering algorithm to group our occurrences into discrete spatial 
# groups based on their coordinates.
grp.n <- 6
kmeans <- kmeans(as_dataframe(occs), grp.n)
occs.grp <- kmeans$cluster
evalplot.grps(pts = occs, pts.grp = occs.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.user1-1.png)<!-- -->

When using the user-defined partitioning method, we need to supply
`ENMevaluate()` with group identifiers for both occurrence AND
background records If we want to use all background records for each
group, we can set the background to zero.

``` r
# Assign all background records
bg.grp <- rep(0, NROW(bg))  # note NROW() not nrow() the former handles sfc like it does
                            # sf - so less surprising
evalplot.grps(pts = bg, pts.grp = bg.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.user2-1.png)<!-- -->

Alternatively, we may think of various ways to partition background
data. This depends on the goals of the study but we might, for example,
find it reasonable to partition background records by assigning groups
based on distance to the centroids of the occurrence clusters.

``` r
# Here we find the centers of the occurrence k-means clusters and calculate the spatial 
# distance of each background point to them. We then find which center had the minimum 
# distance for each record and assign that record to this centroid group.
centers <- sf::st_as_sf(as.data.frame(kmeans$center), coords = c(1,2), crs = 4326)
d <- sf::st_distance(bg, centers)
bg.grp <- apply(d, 1, function(x) which(x == min(x)))
evalplot.grps(pts = bg, pts.grp = bg.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/part.user3-1.png)<!-- -->

We can also use other packages to partition our data. As an example, we
next show how to use the R package
[`blockCV`](https://CRAN.R-project.org/package=blockCV) (Valavi et
al. 2019) to generate spatial partitions to input into `ENMevaluate()`.
We use the `spatialBlock()` function to generate blocks similar to the
checkerboard partition in `ENMeval`, except that we choose here to
select partitions randomly over these blocks. This package offers other
kinds of block partitioning methods as well. Using other packages in
this way expands the variety of partitions you can use to evaluate
models in `ENMeval`, and we highly encourage experimenting with a
plurality of tools.

``` r
library(blockCV)
library(sf)

occsBg.sf <- dplyr::bind_rows(occs, bg)

# Here, we implement the spatialBlock function from the blockCV package.
# The required inputs are similar to ENMeval partitioning functions, but here you assign
# the size of blocks in meters with the argument theRange (here set at 1000 km), and the 
# partition selection method can be assigned as either "checkerboard" or "random"
# In addition, the spatialBlock function returns a map showing the different 
# spatial partitions.
 sb <- blockCV::spatialBlock(speciesData = occsBg.sf, rasterLayer = as(envs.bg, "Raster"), 
                             theRange = 1000000, k = 5, selection = "random",
                             showBlocks = TRUE)
```

    ## The best folds was in iteration 49:
    ##   train test
    ## 1  8501 1873
    ## 2  8319 2055
    ## 3  8207 2167
    ## 4  8130 2244
    ## 5  8339 2035

    ## Warning: `guides(<scale> = FALSE)` is deprecated. Please use `guides(<scale> =
    ## "none")` instead.

    ## Warning in st_point_on_surface.sfc(sf::st_zm(x)): st_point_on_surface may not
    ## give correct results for longitude/latitude data

    ## Warning: Raster pixels are placed at uneven horizontal intervals and will be
    ## shifted. Consider using geom_tile() instead.

![](ENMeval-with-sf-stars_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
# We can pull out the partition information from the SpatialBlock object to assemble
# occs.grp and bg.grp, which can be used for plotting or as user.grp inputs for ENMevaluate.
occs.grp <- sb$foldID[seq_len(NROW(occs))]
bg.grp <- sb$foldID[(NROW(occs)+1):length(sb$foldID)]
evalplot.grps(pts = bg, pts.grp = bg.grp, envs = envs.bg)
```

    ## Plotting first attribute in stars...

![](ENMeval-with-sf-stars_files/figure-gfm/unnamed-chunk-3-2.png)<!-- -->

Selecting which of these data partitioning methods to use should be
based on the research objectives and the characteristics of the study
system. Refer to the [References and Resources](#resources) section for
studies and resources to consult for more information concerning
partitioning for model evaluation.

## Running ENMeval

Once we decide which method of data partitioning we would like to use,
we are ready to start building models. We now move on to the main
function in `ENMeval`: `ENMevaluate()`.

#### Initial considerations

Although any algorithm can potentially be specified in ENMeval 2.0 (see
below), and `ENMeval` 2.0 has built-in implementations for Maxent and
BIOCLIM, we will explain here the tuning procedure for Maxent models
(either `maxent.jar` or `maxnet`). For Maxent models (Phillips et
al. 2006, Phillips et al. 2008, Phillips et al. 2017), the two main
parameters to tune when calling `ENMevaluate` are (1) the range of
regularization multiplier values and (2) the combinations of feature
classes (Elith et al. 2011, Merow et al. 2013). The ***regularization
multiplier*** (RM) determines the penalty associated with including
variables or their transformations in the model. Higher RM values impose
a stronger penalty on model complexity and thus result in simpler
(*flatter*) model predictions. The ***feature classes*** determine the
potential shape of the marginal response curves. A model that is only
allowed to include linear feature classes will most likely be simpler
than a model that is allowed to include all possible feature classes. A
more detailed description of these parameters is available in the
[References and Resources](#resources) section. For the purposes of this
vignette, we demonstrate simply how to adjust these parameters. The
following section deals with comparing the outputs of each model.

Unless you supply the function with background points (which is
recommended in many cases), you will need to define how many background
points should be used with the `n.bg` argument. If any of your predictor
variables are categorical (e.g., biomes in this dataset), you should
define which layer(s) these are using the ‘categoricals’ argument or
assign them as factors in the RasterStack or input table (like we did
here).

`ENMevaluate()` builds a separate model for each unique combination of
RM values and feature class combinations. For example, the following
call will build and evaluate 2 models. One with RM=1 and another with
RM=2, both allowing only linear features.

``` r
e.mx.l <- ENMevaluate(occs = occs, envs = envs, bg = bg, 
                      algorithm = 'maxnet', partitions = 'block', 
                      tune.args = list(fc = "L", rm = 1:2))
```

    ## Package ecospat is not installed, so Continuous Boyce Index (CBI) cannot be calculated.

    ## *** Running initial checks... ***

    ## * Removed 322 occurrence localities that shared the same grid cell.

    ## * Removed 2200 background points with NA predictor variable values.

    ## * Clamping predictor variable rasters...

    ## * Model evaluations with spatial block (4-fold) cross validation and lat_lon orientation...

    ## 
    ## *** Running ENMeval v2.0.4 with maxnet from maxnet package v0.1.4 ***

    ## ENMevaluate completed in 0 minutes 12.7 seconds.

``` r
e.mx.l
```

    ## An object of class:  ENMevaluation 
    ##  occurrence/background points:  52 / 7800 
    ##  partition method:  block 
    ##  partition settings:  orientation = lat_lon 
    ##  clamp:  left: bio1, bio12, bio16, bio17, bio5, bio6, bio7, bio8, biome
    ##          right: bio1, bio12, bio16, bio17, bio5, bio6, bio7, bio8, biome 
    ##  categoricals:   
    ##  algorithm:  maxnet 
    ##  tune settings:  fc: L
    ##                  rm: 1,2 
    ##  overlap:  TRUE 
    ## Refer to ?ENMevaluation for information on slots.

We may, however, want to compare a wider range of models that can use a
wider variety of feature classes and regularization multipliers:

``` r
e.mx <- ENMevaluate(occs = occs, envs = envs, bg = bg, 
                    algorithm = 'maxnet', partitions = 'block', 
                    tune.args = list(fc = c("L","LQ","LQH","H"), rm = 1:5))
```

    ## Package ecospat is not installed, so Continuous Boyce Index (CBI) cannot be calculated.

    ## *** Running initial checks... ***

    ## * Removed 322 occurrence localities that shared the same grid cell.

    ## * Removed 2200 background points with NA predictor variable values.

    ## * Clamping predictor variable rasters...

    ## * Model evaluations with spatial block (4-fold) cross validation and lat_lon orientation...

    ## 
    ## *** Running ENMeval v2.0.4 with maxnet from maxnet package v0.1.4 ***

    ## ENMevaluate completed in 4 minutes 8.9 seconds.

``` r
e.mx
```

    ## An object of class:  ENMevaluation 
    ##  occurrence/background points:  52 / 7800 
    ##  partition method:  block 
    ##  partition settings:  orientation = lat_lon 
    ##  clamp:  left: bio1, bio12, bio16, bio17, bio5, bio6, bio7, bio8, biome
    ##          right: bio1, bio12, bio16, bio17, bio5, bio6, bio7, bio8, biome 
    ##  categoricals:   
    ##  algorithm:  maxnet 
    ##  tune settings:  fc: L,LQ,LQH,H
    ##                  rm: 1,2,3,4,5 
    ##  overlap:  TRUE 
    ## Refer to ?ENMevaluation for information on slots.

When building many models, the function may take a long time to run. Of
course this depends on the size of your dataset and the computer you are
using. When working on big projects, running the command in parallel
(`parallel=TRUE`) can be considerably faster. Note that running parallel
can also be slower when working on small datasets.

We can also calculate one of two niche overlap statistics while running
`ENMevaluate` by setting the arguments `overlap=TRUE` and `overlapStat`,
which support Moran’s I or Schoener’s D (Warren et al. 2008). Note that
you can also calculate this value at a later stage using the separate
`calc.niche.overlap()` function.

``` r
overlap <- calc.niche.overlap(e.mx@predictions, overlapStat = "D")
```

``` r
overlap[1:5,]
```

    ##             fc.L_rm.1 fc.LQ_rm.1 fc.LQH_rm.1 fc.H_rm.1 fc.L_rm.2 fc.LQ_rm.2
    ## fc.L_rm.1          NA         NA          NA        NA        NA         NA
    ## fc.LQ_rm.1  0.8739550         NA          NA        NA        NA         NA
    ## fc.LQH_rm.1 0.8251705  0.8790598          NA        NA        NA         NA
    ## fc.H_rm.1   0.8225406  0.8499437   0.9267959        NA        NA         NA
    ## fc.L_rm.2   0.9744851  0.8602700   0.8128873 0.8154546        NA         NA
    ##             fc.LQH_rm.2 fc.H_rm.2 fc.L_rm.3 fc.LQ_rm.3 fc.LQH_rm.3 fc.H_rm.3
    ## fc.L_rm.1            NA        NA        NA         NA          NA        NA
    ## fc.LQ_rm.1           NA        NA        NA         NA          NA        NA
    ## fc.LQH_rm.1          NA        NA        NA         NA          NA        NA
    ## fc.H_rm.1            NA        NA        NA         NA          NA        NA
    ## fc.L_rm.2            NA        NA        NA         NA          NA        NA
    ##             fc.L_rm.4 fc.LQ_rm.4 fc.LQH_rm.4 fc.H_rm.4 fc.L_rm.5 fc.LQ_rm.5
    ## fc.L_rm.1          NA         NA          NA        NA        NA         NA
    ## fc.LQ_rm.1         NA         NA          NA        NA        NA         NA
    ## fc.LQH_rm.1        NA         NA          NA        NA        NA         NA
    ## fc.H_rm.1          NA         NA          NA        NA        NA         NA
    ## fc.L_rm.2          NA         NA          NA        NA        NA         NA
    ##             fc.LQH_rm.5 fc.H_rm.5
    ## fc.L_rm.1            NA        NA
    ## fc.LQ_rm.1           NA        NA
    ## fc.LQH_rm.1          NA        NA
    ## fc.H_rm.1            NA        NA
    ## fc.L_rm.2            NA        NA

#### Different parameterizations

There are multiple ways to run the function `ENMevaluate()`, and we will
go over how to specify each parameterization and what the effects are on
the results.

``` r
# If maxent.jar is installed and rJava loads properly, you can also run Maxent with 
# the original Java software.
tune.args <- list(fc = c("L", "LQ"), rm = 1:2)
e.mxjar <- ENMevaluate(occs, envs, bg, algorithm = "maxent.jar", 
                       tune.args = tune.args, partitions = "block")

# 2. Testing partition: no cross validation statistics calculated; instead, model will be 
# evaluated on a testing dataset that is not used to create the full model.
e.test <- ENMevaluate(occs, envs, bg, algorithm = "maxnet", 
                      tune.args = tune.args, partitions = "testing", 
                      occs.testing = occs.testing)

# 3. User partitions.
user.grp <- list(occs.grp = round(runif(nrow(occs), 1, 2)), 
                 bg.grp = round(runif(nrow(bg), 1, 2)))
e.user <- ENMevaluate(occs, envs, bg, algorithm = "maxnet", 
                      tune.args = tune.args, partitions = "user", user.grp = user.grp)

# 4. No partitions: no cross validation statistics calculated, nor any model 
# evaluation on test data.
e.noCV <- ENMevaluate(occs, envs, bg, algorithm = "maxnet", 
                      tune.args = tune.args, partitions = "none")

# 5. No raster data (a.k.a, samples with data, or SWD): no full model raster predictions 
# created, so will run faster; also, both cbi.train and cbi.val will be calculated on the 
# point data (training and validation background) instead of on the "envs" rasters (default).
# For this implementation, assigning the categorical variable to factor with the argument 
# "categoricals" is easier, as ENMevaluate() internally assigns the levels based on both 
# occs and bg, avoiding any errors associated with different factor levels when combining data.
occs.z <- cbind(occs, raster::extract(envs, occs))
bg.z <- cbind(bg, raster::extract(envs, bg))
e.swd <- ENMevaluate(occs.z, bg = bg.z, algorithm = "maxnet", tune.args = tune.args, 
                     partitions = "block")
```

You can also specify your own custom validation statistics for
`ENMevaluate()` to calculate and report in the results tables. This is
done by defining a custom function that has the arguments shown below,
which are used by the internal function `tune.validate()`. Here, we add
functionality to calculate the AUC ratio and associated p-value for the
partial ROC perfomance metric, defined in (Peterson et al. 2008) and
implemented by the R package `kuenm` (Cobos et al. 2019), which is
currently only available on Github.

``` r
# First, make sure you install kuenm from Github.
devtools::install_github("marlonecobos/kuenm")
# Define a custom function that implements a performance metric not included in ENMeval.
# The function should have a single argument "vars", which is a list that includes the 
# data most performance metrics should require -- the total list of these data can be found 
# here: ?ENMevaluate. Make sure you return a data frame that specifies the names you want to 
# see in the results tables.
proc <- function(vars) {
  proc <- kuenm::kuenm_proc(vars$occs.val.pred, c(vars$bg.train.pred, vars$bg.val.pred))
  out <- data.frame(proc_auc_ratio = proc$pROC_summary[1], 
                    proc_pval = proc$pROC_summary[2], row.names = NULL)
  return(out)
}

# Now we can run ENMevaluate() with the argument "user.eval", and simply give it the 
# custom function.
e.mx.proc <- ENMevaluate(occs, envs, bg, algorithm = "maxnet", 
                         tune.args = list(fc = "L", rm = 1:2), 
                         partitions = "block", user.eval = proc)
```

``` r
# We can see the new performance statistic averages in the results and 
# results.partitions tables.
e.mx.proc@results
```

    ##   fc rm tune.args auc.train cbi.train auc.diff.avg auc.diff.sd auc.val.avg
    ## 1  L  1 fc.L_rm.1 0.8745683     0.926   0.07986244  0.04406351   0.8591106
    ## 2  L  2 fc.L_rm.2 0.8744404     0.934   0.08009704  0.04090725   0.8603552
    ##   auc.val.sd cbi.val.avg cbi.val.sd or.10p.avg or.10p.sd or.mtp.avg or.mtp.sd
    ## 1 0.07327265      0.7775  0.1260410  0.1517210 0.1611428 0.10869565 0.1304348
    ## 2 0.07288020      0.7510  0.1711568  0.1734601 0.1980550 0.09782609 0.1143459
    ##   proc_auc_ratio.avg proc_auc_ratio.sd proc_pval.avg proc_pval.sd     AICc
    ## 1           2.213807         0.1497749             0            0 1579.307
    ## 2           2.192230         0.1330264             0            0 1571.192
    ##   delta.AICc     w.AIC ncoef
    ## 1    8.11448 0.0170026     6
    ## 2    0.00000 0.9829974     6

``` r
e.mx.proc@results.partitions
```

    ##   tune.args fold   auc.val   auc.diff cbi.val    or.mtp     or.10p
    ## 1 fc.L_rm.1    1 0.8888176 0.02294783   0.786 0.0000000 0.04166667
    ## 2 fc.L_rm.1    2 0.8178372 0.06896667   0.672 0.1739130 0.21739130
    ## 3 fc.L_rm.1    3 0.9469114 0.10461157   0.952 0.0000000 0.00000000
    ## 4 fc.L_rm.1    4 0.7828763 0.12292367   0.700 0.2608696 0.34782609
    ## 5 fc.L_rm.2    1 0.8910421 0.02809108   0.788 0.0000000 0.04166667
    ## 6 fc.L_rm.2    2 0.8182386 0.06850754   0.648 0.1739130 0.21739130
    ## 7 fc.L_rm.2    3 0.9471680 0.10297619   0.976 0.0000000 0.00000000
    ## 8 fc.L_rm.2    4 0.7849721 0.12081335   0.592 0.2173913 0.43478261
    ##   proc_auc_ratio proc_pval
    ## 1       2.256309         0
    ## 2       2.310808         0
    ## 3       1.991820         0
    ## 4       2.296292         0
    ## 5       2.214087         0
    ## 6       2.278199         0
    ## 7       1.997949         0
    ## 8       2.278685         0

Yet another way to run `ENMevaluate()` is by specifying a new algorithm
using the `ENMdetails` object. Built-in algorithms (maxent.jar, maxnet,
BIOCLIM) are implemented as `ENMdetails` objects—they can be found in
the /R folder of the package with the file name “enm.name”, where “name”
is the algorithm. The `ENMdetails` object specifies the way
`ENMevaluate()` should run the algorithm. It has some simple functions
that output 1) the algorithm’s name, 2) the function that runs the
algorithm, 3) particular messages or errors, 4) the arguments for the
model’s function, 5) a specific parameterization of the `predict()`
function, 6) the number of non-zero model coefficients, and 7) the
variable importance table (if one is available from the model object).

Users can construct their own `ENMdetails` object using the built-in
ones as guides. For example, a user can copy the “enm.maxnet.R” script,
modify the code to specify a different model, save it as a new script in
the /R folder with the name “enm.myAlgorithm”, and use it to run
`ENMevaluate()`. To be able to specify the model with the `algorithm`
argument in `ENMevaluate()`, a small modification needs to be made to
add it to list in the `lookup.enm()` internal function found in
“R/utilities.R”. We plan to work with other research groups to identify
best practices for tuning other algorithms with
presence-background/pseudoabsence data and implement new algorithms in
ENMeval in the future.

#### Exploring the results

Now let’s take a look at the output from `ENMevaluate()`, which is an
`ENMevaluation` object, in more detail (also see `?ENMevaluation`). It
contains the following slots:

-   `algorithm` A character vector showing which algorithm was used
-   `tune.settings` A data.frame of settings that were tuned
-   `partition.method` A character of partitioning method used
-   `partition.settings` A list of partition settings used (i.e., value
    of *k* or aggregation factor)
-   `other.settings` A list of other modeling settings used (i.e.,
    decisions about clamping, AUC diff calculation)
-   `doClamp` A logical indicating whether or not clamping was used
-   `clamp.directions` A list of the clamping directions specified
-   `results` A data.frame of evaluation summary statistics
-   `results.partitions` A data.frame of evaluation k-fold statistics
-   `models` A list of model objects
-   `varimp` A list of data frames with variable importance for each
    model (when applicable)
-   `predictions` A RasterStack of model predictions
-   `taxon.name` A character for taxon name (when specified)
-   `occs` A data frame of the occurrence record coordinates used for
    model training
-   `occs.testing` A data frame of the coordinates of the fully withheld
    testing records (when specified)
-   `occs.grp` A vector of partition groups for occurrence records
-   `bg` A data frame of background record coordinates used for model
    training
-   `bg.grp` A vector of partition groups for background records
-   `overlap` A list of matrices of pairwise niche overlap statistics
-   `rmm` A list of rangeModelMetadata objects for each model

Let’s first examine the structure of the object.

``` r
e.mx
```

    ## An object of class:  ENMevaluation 
    ##  occurrence/background points:  52 / 7800 
    ##  partition method:  block 
    ##  partition settings:  orientation = lat_lon 
    ##  clamp:  left: bio1, bio12, bio16, bio17, bio5, bio6, bio7, bio8, biome
    ##          right: bio1, bio12, bio16, bio17, bio5, bio6, bio7, bio8, biome 
    ##  categoricals:   
    ##  algorithm:  maxnet 
    ##  tune settings:  fc: L,LQ,LQH,H
    ##                  rm: 1,2,3,4,5 
    ##  overlap:  TRUE 
    ## Refer to ?ENMevaluation for information on slots.

``` r
# Simplify the summary to look at higher level items.
str(e.mx, max.level=2)
```

    ## Formal class 'ENMevaluation' [package "ENMeval"] with 20 slots
    ##   ..@ algorithm         : chr "maxnet"
    ##   ..@ tune.settings     :'data.frame':   20 obs. of  3 variables:
    ##   .. ..- attr(*, "out.attrs")=List of 2
    ##   ..@ partition.method  : chr "block"
    ##   ..@ partition.settings:List of 1
    ##   ..@ other.settings    :List of 6
    ##   ..@ doClamp           : logi TRUE
    ##   ..@ clamp.directions  :List of 2
    ##   ..@ results           :'data.frame':   20 obs. of  19 variables:
    ##   .. ..- attr(*, "out.attrs")=List of 2
    ##   ..@ results.partitions:'data.frame':   80 obs. of  7 variables:
    ##   ..@ models            :List of 20
    ##   ..@ varimp            :List of 20
    ##   ..@ predictions       :Formal class 'RasterStack' [package "raster"] with 11 slots
    ##   ..@ taxon.name        : chr ""
    ##   ..@ occs              :'data.frame':   52 obs. of  11 variables:
    ##   ..@ occs.testing      :'data.frame':   0 obs. of  0 variables
    ##   ..@ occs.grp          : Factor w/ 4 levels "1","2","3","4": 3 1 4 3 1 3 1 3 4 4 ...
    ##   ..@ bg                :'data.frame':   7800 obs. of  11 variables:
    ##   ..@ bg.grp            : Factor w/ 4 levels "1","2","3","4": 2 1 2 2 2 2 2 2 2 2 ...
    ##   ..@ overlap           : list()
    ##   ..@ rmm               :List of 8
    ##   .. ..- attr(*, "class")= chr [1:2] "list" "RMM"

We can use helper functions to access the slots in the `ENMevaluation`
object.

``` r
# Access algorithm, tuning settings, and partition method information.
eval.algorithm(e.mx)
```

    ## [1] "maxnet"

``` r
eval.tune.settings(e.mx) %>% head()
```

    ##    fc rm   tune.args
    ## 1   L  1   fc.L_rm.1
    ## 2  LQ  1  fc.LQ_rm.1
    ## 3 LQH  1 fc.LQH_rm.1
    ## 4   H  1   fc.H_rm.1
    ## 5   L  2   fc.L_rm.2
    ## 6  LQ  2  fc.LQ_rm.2

``` r
eval.partition.method(e.mx)
```

    ## [1] "block"

``` r
# Results table with summary statistics for cross validation on test data.
eval.results(e.mx) %>% head()
```

    ##    fc rm   tune.args auc.train cbi.train auc.diff.avg auc.diff.sd auc.val.avg
    ## 1   L  1   fc.L_rm.1 0.7405153        NA    0.2315970   0.1244200   0.5489018
    ## 2  LQ  1  fc.LQ_rm.1 0.7511711        NA    0.2180331   0.1590694   0.5735385
    ## 3 LQH  1 fc.LQH_rm.1 0.7967604        NA    0.1996560   0.1858785   0.5926828
    ## 4   H  1   fc.H_rm.1 0.8117012        NA    0.1986937   0.1727788   0.6115407
    ## 5   L  2   fc.L_rm.2 0.7393861        NA    0.2359212   0.1264186   0.5385863
    ## 6  LQ  2  fc.LQ_rm.2 0.7434369        NA    0.2118303   0.1500820   0.5712393
    ##   auc.val.sd cbi.val.avg cbi.val.sd or.10p.avg or.10p.sd or.mtp.avg or.mtp.sd
    ## 1  0.1786106          NA         NA  0.3269231 0.1923077  0.1346154 0.2209447
    ## 2  0.1847140          NA         NA  0.3076923 0.2432521  0.1730769 0.2541568
    ## 3  0.1872624          NA         NA  0.3461538 0.2843727  0.2307692 0.3140371
    ## 4  0.1862225          NA         NA  0.3269231 0.2764597  0.2500000 0.2970931
    ## 5  0.1801394          NA         NA  0.3461538 0.2220578  0.1346154 0.2209447
    ## 6  0.1775218          NA         NA  0.2500000 0.2541568  0.1346154 0.2209447
    ##       AICc delta.AICc        w.AIC ncoef
    ## 1 859.6037  16.040203 3.022534e-04     6
    ## 2 843.5635   0.000000 9.192993e-01     7
    ## 3 911.4539  67.890421 1.664329e-15    25
    ## 4 885.5578  41.994325 6.990449e-10    21
    ## 5 860.3377  16.774216 2.094027e-04     5
    ## 6 848.9292   5.365768 6.284854e-02     6

``` r
# Results table with cross validation statistics for each test partition.
eval.results.partitions(e.mx) %>% head()
```

    ##    tune.args fold   auc.val   auc.diff cbi.val     or.mtp     or.10p
    ## 1  fc.L_rm.1    1 0.8013751 0.08468420      NA 0.00000000 0.07692308
    ## 2  fc.L_rm.1    2 0.4938754 0.25196498      NA 0.07692308 0.38461538
    ## 3  fc.L_rm.1    3 0.5188875 0.20421610      NA 0.00000000 0.30769231
    ## 4  fc.L_rm.1    4 0.3814691 0.38552255      NA 0.46153846 0.53846154
    ## 5 fc.LQ_rm.1    1 0.7947664 0.07030455      NA 0.00000000 0.07692308
    ## 6 fc.LQ_rm.1    2 0.5245873 0.24005822      NA 0.15384615 0.38461538

``` r
# List of models with names corresponding to tune.args column label.
eval.models(e.mx) %>% str(max.level = 1)
```

    ## List of 20
    ##  $ fc.L_rm.1  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQ_rm.1 :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQH_rm.1:List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.H_rm.1  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.L_rm.2  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQ_rm.2 :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQH_rm.2:List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.H_rm.2  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.L_rm.3  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQ_rm.3 :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQH_rm.3:List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.H_rm.3  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.L_rm.4  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQ_rm.4 :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQH_rm.4:List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.H_rm.4  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.L_rm.5  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQ_rm.5 :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.LQH_rm.5:List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"
    ##  $ fc.H_rm.5  :List of 23
    ##   ..- attr(*, "class")= chr [1:3] "maxnet" "lognet" "glmnet"

``` r
# The "betas" slot in a maxnet model is a named vector of the variable 
# coefficients and what kind they are (in R formula notation).
# Note that the html file that is created when maxent.jar is run is **not** kept.
m1.mx <- eval.models(e.mx)[["fc.LQH_rm.1"]]
m1.mx$betas
```

    ##                              bio12                               bio6 
    ##                       8.897195e-04                       1.242075e-02 
    ##                         I(bio16^2)                         I(bio17^2) 
    ##                       8.635238e-08                      -3.742293e-06 
    ##                          I(bio7^2)                         I(biome^2) 
    ##                      -1.913268e-05                       1.103031e-02 
    ## hinge(bio12):5101.71428571429:7142    hinge(bio12):1:1021.14285714286 
    ##                      -5.314982e-01                       1.434166e+00 
    ##    hinge(bio12):1:3207.16326530612 hinge(bio16):953.714285714286:2458 
    ##                       1.314571e-01                       8.426868e-02 
    ##    hinge(bio16):1:502.428571428571              hinge(bio17):616:1372 
    ##                       1.460138e+00                      -5.424644e-01 
    ##                  hinge(bio17):0:28   hinge(bio5):303.183673469388:362 
    ##                      -7.212038e-01                      -2.206514e+00 
    ##   hinge(bio5):340.612244897959:362   hinge(bio6):178.244897959184:238 
    ##                      -5.906265e-01                      -1.018943e+00 
    ##    hinge(bio7):64:107.897959183673   hinge(bio8):232.755102040816:290 
    ##                      -1.238933e-01                      -4.495881e-01 
    ##   hinge(bio8):263.979591836735:290   hinge(biome):12.0204081632653:13 
    ##                       3.105041e+00                      -8.845744e-01 
    ##   hinge(biome):12.7551020408163:13    hinge(biome):1:1.24489795918367 
    ##                      -4.281932e-01                      -1.722072e-01 
    ##    hinge(biome):1:1.48979591836735    hinge(biome):1:1.73469387755102 
    ##                      -3.664183e-17                      -1.538957e-15 
    ##    hinge(biome):1:1.97959183673469 
    ##                      -2.381719e-16

``` r
# the enframe function from the tibble package makes this named vector into a 
# more readable table.
library(tibble)
enframe(m1.mx$betas)
```

    ## # A tibble: 25 × 2
    ##    name                                       value
    ##    <chr>                                      <dbl>
    ##  1 bio12                               0.000890    
    ##  2 bio6                                0.0124      
    ##  3 I(bio16^2)                          0.0000000864
    ##  4 I(bio17^2)                         -0.00000374  
    ##  5 I(bio7^2)                          -0.0000191   
    ##  6 I(biome^2)                          0.0110      
    ##  7 hinge(bio12):5101.71428571429:7142 -0.531       
    ##  8 hinge(bio12):1:1021.14285714286     1.43        
    ##  9 hinge(bio12):1:3207.16326530612     0.131       
    ## 10 hinge(bio16):953.714285714286:2458  0.0843      
    ## # … with 15 more rows

``` r
# RasterStack of model predictions (for extent of "envs") with names corresponding 
# to tune.args column label.
eval.predictions(e.mx)
```

    ## class      : RasterStack 
    ## dimensions : 192, 186, 35712, 20  (nrow, ncol, ncell, nlayers)
    ## resolution : 0.5, 0.5  (x, y)
    ## extent     : -125, -32, -56, 40  (xmin, xmax, ymin, ymax)
    ## crs        : +proj=longlat +datum=WGS84 +no_defs 
    ## names      :    fc.L_rm.1,   fc.LQ_rm.1,  fc.LQH_rm.1,    fc.H_rm.1,    fc.L_rm.2,   fc.LQ_rm.2,  fc.LQH_rm.2,    fc.H_rm.2,    fc.L_rm.3,   fc.LQ_rm.3,  fc.LQH_rm.3,    fc.H_rm.3,    fc.L_rm.4,   fc.LQ_rm.4,  fc.LQH_rm.4, ... 
    ## min values : 7.947657e-03, 5.512628e-06, 6.704964e-05, 1.529343e-04, 2.214008e-02, 1.508254e-03, 2.335655e-03, 3.000512e-02, 2.741483e-02, 6.182669e-03, 5.861007e-03, 1.751802e-01, 3.304982e-02, 8.948223e-03, 8.742283e-03, ... 
    ## max values :    0.9999617,    0.9999993,    0.9998660,    0.9998409,    0.9999085,    0.9999208,    0.9999602,    0.9989157,    0.9998138,    0.9988751,    0.9994871,    0.9885861,    0.9996502,    0.9966661,    0.9967763, ...

``` r
# Original occurrence data coordinates with associated predictor variable values.
eval.occs(e.mx) %>% head()
```

    ##   longitude  latitude bio1 bio12 bio16 bio17 bio5 bio6 bio7 bio8 biome
    ## 1 -84.62746 10.484519  235  2779  1191   154  305  175  129  231     1
    ## 3 -76.43791 -0.518952  251  3060   932   589  308  196  112  247     1
    ## 4 -82.68808  9.639092  259  2574   812   495  316  206  110  252     1
    ## 5 -83.77851 10.202053  242  3800  1220   547  301  189  112  238     1
    ## 7 -80.07278  8.647857  259  2876  1119   163  315  214  101  253     1
    ## 8 -84.13721  9.390452  264  3548  1552   138  337  198  138  260     1

``` r
# Background data coordinates with associated predictor variable values.
eval.bg(e.mx) %>% head()
```

    ##     longitude   latitude bio1 bio12 bio16 bio17 bio5 bio6 bio7 bio8 biome
    ## 2   -72.57280   5.045715  200  2912  1254   144  267  143  124  194     1
    ## 319 -74.37878   3.206295  226  2637   906   303  283  172  111  223     1
    ## 49  -66.08741  -3.815638  262  2892   981   440  317  209  108  261     1
    ## 52  -66.41564 -15.162540  251  2053   886   194  326  154  172  264     1
    ## 6   -72.25694  -2.445518  262  2843   879   628  315  208  107  263     1
    ## 72  -67.38920 -13.363648  261  1654   736   141  336  179  157  267     1

``` r
# Partition group assignments for occurrence data.
eval.occs.grp(e.mx) %>% str()
```

    ##  Factor w/ 4 levels "1","2","3","4": 3 1 4 3 1 3 1 3 4 4 ...

``` r
# Partition group assignments for background data.
eval.bg.grp(e.mx) %>% str()
```

    ##  Factor w/ 4 levels "1","2","3","4": 2 1 2 2 2 2 2 2 2 2 ...

Maxent models run with `maxent.jar` have a different structure from
models run with `maxnet`, so below is a demonstration of how to extract
the “betas” information for `maxent.jar` models. In the case that the
user can run `maxent.jar`, please run these lines independently. As many
users have issues running the Java version of Maxent, this portion is
not automatically evaluated for the vignette to avoid R Markdown
knitting errors.

``` r
# NOTE -- This code is not evaluated and so will display no output in this vignette.
# Please run independently.

# For maxent.jar models, we can access this information in the lambdas slot.
m1.mxjar <- eval.models(e.mxjar)[["fc.LQH_rm.1"]]
m1.mxjar@lambdas

# The notation used here is difficult to decipher, so check out the 
# [`rmaxent`](https://github.com/johnbaums/rmaxent/blob/master/) package.
# available on Github for the `parse_lambdas()` function that makes it easier to read.
devtools::install_github("johnbaums/rmaxent")
rmaxent::parse_lambdas(m1.mxjar)

# We can also get a long list of results statistics from the results slot.
m1.mxjar@results
```

## Visualizing tuning results

`ENMeval` 2.0 has a built-in plotting function (`eval.plot`) to
visualize the results of the different models you tuned in a ggplot.
Here, we will plot average validation AUC and omission rates for the
models we tuned. The x-axis is the regularization multiplier, and the
color of the points and lines represents the feature class.

``` r
evalplot.stats(e = e.mx, stats = "or.mtp", color = "fc", x.var = "rm")
```

![](ENMeval-with-sf-stars_files/figure-gfm/plot.res-1.png)<!-- -->

``` r
# We can plot more than one statistic at once with ggplot facetting.
evalplot.stats(e = e.mx, stats = c("or.mtp", "auc.val"), color = "fc", x.var = "rm")
```

![](ENMeval-with-sf-stars_files/figure-gfm/plot.res-2.png)<!-- -->

``` r
# Sometimes the error bars make it hard to visualize the plot, so we can try turning them off.
evalplot.stats(e = e.mx, stats = c("or.mtp", "auc.val"), color = "fc", x.var = "rm", 
               error.bars = FALSE)
```

![](ENMeval-with-sf-stars_files/figure-gfm/plot.res-3.png)<!-- -->

``` r
# We can also fiddle with the dodge argument to jitter the positions of overlapping points.
evalplot.stats(e = e.mx, stats = c("or.mtp", "auc.val"), color = "fc", x.var = "rm", 
               dodge = 0.5)
```

![](ENMeval-with-sf-stars_files/figure-gfm/plot.res-4.png)<!-- -->

``` r
# Finally, we can switch which variables are on the x-axis and which symbolized by color.
# ENMeval currently only accepts two variables for plotting at a time.
evalplot.stats(e = e.mx, stats = c("or.mtp", "auc.val"), color = "rm", x.var = "fc", 
               error.bars = FALSE)
```

![](ENMeval-with-sf-stars_files/figure-gfm/plot.res-5.png)<!-- -->

## Model selection

Once we have our results, we will want to select one or more models that
we think are optimal across all the models we ran. For this example, we
will demonstrate how to select models without considering
cross-validation results using AICc (Warren & Seifert 2011; but see
Velasco & González-Salazar 2019) and a sequential method that uses
cross-validation results by selecting models with the lowest average
test omission rate, and to break ties, with the highest average
validation AUC (Radosavljevic & Anderson 2014, Kass et al. 2020). Lobo
et al. (2008) and others have pointed out that validation AUC is
inappropriate as an absolute performance measure of presence-background
ENMs, but it is valid to use for relative comparisons of models
constructed with the same data. It is important to note that `ENMeval`
2.0 also returns the continuous Boyce Index (Hirzel et al. 2006) for
training, validation, and fully withheld testing data by default using
the R package `ecospat` (Di Cola et al. 2017), so this metric can be
used to select optimal models as well.

``` r
# Overall results
res <- eval.results(e.mx)
# Select the model with delta AICc equal to 0, or the one with the lowest AICc score.
# In practice, models with delta AICc scores less than 2 are usually considered 
# statistically equivalent.
opt.aicc <- res %>% filter(delta.AICc == 0)
opt.aicc
```

    ##   fc rm  tune.args auc.train cbi.train auc.diff.avg auc.diff.sd auc.val.avg
    ## 1 LQ  1 fc.LQ_rm.1 0.7511711        NA    0.2180331   0.1590694   0.5735385
    ##   auc.val.sd cbi.val.avg cbi.val.sd or.10p.avg or.10p.sd or.mtp.avg or.mtp.sd
    ## 1   0.184714          NA         NA  0.3076923 0.2432521  0.1730769 0.2541568
    ##       AICc delta.AICc     w.AIC ncoef
    ## 1 843.5635          0 0.9192993     7

``` r
# This dplyr operation executes the sequential criteria explained above.
opt.seq <- res %>% 
  filter(or.10p.avg == min(or.10p.avg)) %>% 
  filter(auc.val.avg == max(auc.val.avg))
opt.seq
```

    ##   fc rm tune.args auc.train cbi.train auc.diff.avg auc.diff.sd auc.val.avg
    ## 1  H  4 fc.H_rm.4 0.7174519        NA    0.1949094   0.1244051   0.5788185
    ##   auc.val.sd cbi.val.avg cbi.val.sd or.10p.avg or.10p.sd or.mtp.avg or.mtp.sd
    ## 1  0.1785807          NA         NA  0.2307692 0.3076923  0.1153846 0.2307692
    ##       AICc delta.AICc        w.AIC ncoef
    ## 1 897.2167   53.65328 2.054924e-12     5

Let’s now choose the optimal model settings based on the sequential
criteria and examine it.

``` r
# We can select a single model from the ENMevaluation object using the tune.args of our
# optimal model.
mod.seq <- eval.models(e.mx)[[opt.seq$tune.args]]
# Here are the non-zero coefficients in our model.
mod.seq$betas
```

    ##    hinge(bio12):1:3352.89795918367    hinge(bio12):1:3498.63265306122 
    ##                        0.009729466                        1.108777171 
    ##    hinge(bio12):1:3644.36734693878 hinge(bio16):903.571428571429:2458 
    ##                        0.114070803                        0.410553288 
    ##    hinge(bio7):64:205.448979591837 
    ##                       -0.971104199

``` r
# And these are the marginal response curves for the predictor variables wit non-zero 
# coefficients in our model. We define the y-axis to be the cloglog transformation, which
# is an approximation of occurrence probability (with assumptions) bounded by 0 and 1
# (Phillips et al. 2017).
plot(mod.seq, type = "cloglog")
```

![](ENMeval-with-sf-stars_files/figure-gfm/mod.obj1-1.png)<!-- -->

``` r
# The above function plots with graphical customizations to include multiple plots on 
# the same page. 
# Clear the graphics device to avoid plotting sequential plots with these settings.
dev.off()
```

    ## null device 
    ##           1

This is how to view the marginal response curves for `maxent.jar`
models.

``` r
# NOTE -- This code is not evaluated and so will display no output in this vignette.
# Please run independently.

# maxent.jar models use the dismo::response() function for this
dismo::response(eval.models(e.mxjar)[[opt.seq$tune.args]])
```

Now we plot and inspect the prediction raster for our optimal model.
Note that by default for `maxent.jar` (versions \>3.3.3k) or `maxnet`
models, these predictions are in the ‘cloglog’ output format that is
bounded between 0 and 1 (Phillips et al. 2017). This can be changed with
the `pred.type` argument in `ENMevaluate()`.

These predictions are for the entire extent of the input predictor
variable rasters, and thus include areas outside of the background
extent used for model training. Thus, we should interpret areas far
outside this extent with caution.

``` r
# We can select the model predictions for our optimal model the same way we did for the 
# model object above.
pred.seq <- eval.predictions(e.mx)[[opt.seq$tune.args]]
plot(pred.seq)

# We can also plot the binned background points with the occurrence points on top to 
# visualize where the training data is located.
points(eval.bg(e.mx), pch = 3, col = eval.bg.grp(e.mx), cex = 0.5)
points(eval.occs(e.mx), pch = 21, bg = eval.occs.grp(e.mx))
```

![](ENMeval-with-sf-stars_files/figure-gfm/plotPred-1.png)<!-- -->

Let us now explore how model complexity changes the predictions in our
example. We will compare the simple model built with only linear feature
classes and the highest regularization multiplier value we used (fc=‘L’,
rm=5) with the complex model built with linear, quadratic, and hinge
feature classes and the lowest regularization multiplier value we used
(i.e., fc=‘LQH’, rm=1). We will first examine the marginal response
curves, and then the mapped model model predictions. Notice how the
simpler models tend to have more smooth predictions of suitability,
while the complex ones tend to show more patchiness. Deciding on whether
a model that is more simple or complex is appropriate for your study is
not straightforward, but guides exist in the literature (e.g., Merow et
al. 2014).

``` r
# First, let's examine the non-zero model coefficients in the betas slot.
# The simpler model has fewer model coefficients.
mod.simple <- eval.models(e.mx)[['fc.L_rm.5']]
mod.complex <- eval.models(e.mx)[['fc.LQH_rm.1']]
mod.simple$betas
```

    ##         bio16         bio17          bio7 
    ##  1.061370e-03 -4.620597e-05 -1.227800e-02

``` r
length(mod.simple$betas)
```

    ## [1] 3

``` r
mod.complex$betas
```

    ##                              bio12                               bio6 
    ##                       8.897195e-04                       1.242075e-02 
    ##                         I(bio16^2)                         I(bio17^2) 
    ##                       8.635238e-08                      -3.742293e-06 
    ##                          I(bio7^2)                         I(biome^2) 
    ##                      -1.913268e-05                       1.103031e-02 
    ## hinge(bio12):5101.71428571429:7142    hinge(bio12):1:1021.14285714286 
    ##                      -5.314982e-01                       1.434166e+00 
    ##    hinge(bio12):1:3207.16326530612 hinge(bio16):953.714285714286:2458 
    ##                       1.314571e-01                       8.426868e-02 
    ##    hinge(bio16):1:502.428571428571              hinge(bio17):616:1372 
    ##                       1.460138e+00                      -5.424644e-01 
    ##                  hinge(bio17):0:28   hinge(bio5):303.183673469388:362 
    ##                      -7.212038e-01                      -2.206514e+00 
    ##   hinge(bio5):340.612244897959:362   hinge(bio6):178.244897959184:238 
    ##                      -5.906265e-01                      -1.018943e+00 
    ##    hinge(bio7):64:107.897959183673   hinge(bio8):232.755102040816:290 
    ##                      -1.238933e-01                      -4.495881e-01 
    ##   hinge(bio8):263.979591836735:290   hinge(biome):12.0204081632653:13 
    ##                       3.105041e+00                      -8.845744e-01 
    ##   hinge(biome):12.7551020408163:13    hinge(biome):1:1.24489795918367 
    ##                      -4.281932e-01                      -1.722072e-01 
    ##    hinge(biome):1:1.48979591836735    hinge(biome):1:1.73469387755102 
    ##                      -3.664183e-17                      -1.538957e-15 
    ##    hinge(biome):1:1.97959183673469 
    ##                      -2.381719e-16

``` r
length(mod.complex$betas)
```

    ## [1] 25

``` r
# Next, let's take a look at the marginal response curves.
# The complex model has marginal responses with more curves (from quadratic terms) and 
# spikes (from hinge terms).
plot(mod.simple, type = "cloglog")
```

![](ENMeval-with-sf-stars_files/figure-gfm/plot.pred2-1.png)<!-- -->

``` r
plot(mod.complex, type = "cloglog")
```

![](ENMeval-with-sf-stars_files/figure-gfm/plot.pred2-2.png)<!-- -->

``` r
# Finally, let's cut the plotting area into two rows to visualize the predictions 
# side-by-side.
par(mfrow=c(2,1), mar=c(2,1,2,0))
# The simplest model: linear features only and high regularization.
plot(eval.predictions(e.mx)[['fc.L_rm.5']], ylim = c(-30,20), xlim = c(-90,-30), 
     legend = FALSE, main = 'L_5 prediction')
# The most complex model: linear, quadratic, and hinge features with low regularization
plot(eval.predictions(e.mx)[['fc.LQH_rm.1']], ylim = c(-30,20), xlim = c(-90,-30), 
     legend = FALSE, main = 'LQH_1 prediction')
```

![](ENMeval-with-sf-stars_files/figure-gfm/plot.pred2-3.png)<!-- -->

## Null models

We were able to calculate performance metrics for our model, such as
omission rates and AUC, but we do not know how they compare to the same
metrics calculated on null models built with random data. This
information would allow us to determine the significance and effect
sizes of these metrics. If the metrics we calculated for our empirical
model were not significantly different from those calculated for a
series of null models, we would have not have high confidence that they
meaningfully represent how well our empirical model performed. Raes &
ter Steege (2007) first introduced the concept of a null ENM and
demonstrated how it can be applied. This approach sampled random
occurrence records from the study extent and evaluated null models with
random cross-validation. Since then some enhancements have been made to
this original approach. One such modification was implemented by Bohl et
al. (2019), who proposed evaluating models on the same withheld
occurrence data as the empirical model. This approach allows for direct
comparisons between null performance metrics and those of the emprical
models. Kass et al. (2020) further extended this method by configuring
it to calculate null performance metrics using spatial partitions.

`ENMeval` 2.0 has the functionality to run null ENMs using the Bohl et
al. method with the Kass et al. extension and visualize the performance
of the empirical model against the null model averages.

``` r
# We first run the null simulations with 100 iterations to get a reasonable null distribution 
# for comparisons with the empirical values
mod.null <- ENMnulls(e.mx, mod.settings = list(fc = "LQ", rm = 5), no.iter = 100)
```

``` r
# We can inspect the results of each null simulation.
null.results(mod.null) %>% head()
```

    ##   fc rm  tune.args auc.train cbi.train auc.diff.avg auc.diff.sd auc.val.avg
    ## 1 LQ  5 fc.LQ_rm.5 0.6142152     0.829    0.1207634  0.11625125   0.4881144
    ## 2 LQ  5 fc.LQ_rm.5 0.6912721     0.862    0.2515661  0.15744594   0.4821132
    ## 3 LQ  5 fc.LQ_rm.5 0.6523017     0.926    0.1432577  0.14194152   0.5564820
    ## 4 LQ  5 fc.LQ_rm.5 0.6456697     0.612    0.1210827  0.09182284   0.5186886
    ## 5 LQ  5 fc.LQ_rm.5 0.6561682     0.876    0.1526467  0.07700910   0.4754649
    ## 6 LQ  5 fc.LQ_rm.5 0.6339097     0.879    0.1741656  0.08798945   0.6067067
    ##   auc.val.sd cbi.val.avg cbi.val.sd or.10p.avg  or.10p.sd or.mtp.avg  or.mtp.sd
    ## 1 0.08150622          NA         NA 0.11363636 0.13636364 0.03409091 0.04351941
    ## 2 0.22848940     0.03650  0.6981549 0.34577922 0.28558512 0.05735931 0.04334412
    ## 3 0.14452994     0.21275  0.5132766 0.10227273 0.11954344 0.05681818 0.06818182
    ## 4 0.05639411     0.10625  0.5958833 0.11417749 0.10775330 0.04599567 0.06429154
    ## 5 0.07919749     0.00300  0.4616586 0.17532468 0.18442778 0.02326840 0.02688256
    ## 6 0.18127970     0.09500  0.5239962 0.07954545 0.09370695 0.03409091 0.06818182
    ##   ncoef
    ## 1     8
    ## 2     6
    ## 3     8
    ## 4     8
    ## 5     9
    ## 6     5

``` r
# And even inspect the results of each partition of each null simulation.
null.results.partitions(mod.null) %>% head()
```

    ##   iter  tune.args fold   auc.val   auc.diff cbi.val     or.mtp    or.10p
    ## 1    1 fc.LQ_rm.5    1 0.5276822 0.12992868  -0.011 0.04545455 0.1818182
    ## 2    1 fc.LQ_rm.5    2 0.4735277 0.04928758  -0.543 0.00000000 0.0000000
    ## 3    1 fc.LQ_rm.5    3 0.3811798 0.28116456  -0.568 0.09090909 0.2727273
    ## 4    1 fc.LQ_rm.5    4 0.5700680 0.02267295      NA 0.00000000 0.0000000
    ## 5    2 fc.LQ_rm.5    1 0.5724811 0.12409453   0.049 0.09090909 0.2727273
    ## 6    2 fc.LQ_rm.5    2 0.3219760 0.33117520   0.031 0.04761905 0.4285714

``` r
# For a summary, we can look at a comparison between the empirical and simulated results.
null.emp.results(mod.null)
```

    ##   statistic    auc.train  cbi.train    auc.diff    auc.val     cbi.val
    ## 1  emp.mean 0.7534669788 0.97100000  0.15401576 0.63839771  0.35350000
    ## 2    emp.sd           NA         NA  0.06391321 0.11524778  0.33818585
    ## 3 null.mean 0.6501834164 0.83854000  0.17560369 0.49596295 -0.03396970
    ## 4   null.sd 0.0278775577 0.10071586  0.05898199 0.07383716  0.26084162
    ## 5    zscore 3.7048999554 1.31518506 -0.36600887 1.92903902  1.48545963
    ## 6    pvalue 0.0001057371 0.09422386  0.35717923 0.02686301  0.06871106
    ##        or.10p     or.mtp
    ## 1  0.20021645 0.09523810
    ## 2  0.12770563 0.16030960
    ## 3  0.21027597 0.05372835
    ## 4  0.10252266 0.04620968
    ## 5 -0.09812001 0.89829099
    ## 6  0.46091850 0.81548478

``` r
# Finally, we can make plots of the null model results as a histogram.
evalplot.nulls(mod.null, stats = c("or.10p", "auc.val"), plot.type = "histogram")
```

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](ENMeval-with-sf-stars_files/figure-gfm/unnamed-chunk-14-1.png)<!-- -->

``` r
# Or we can visualize the results with a violin plot.
evalplot.nulls(mod.null, stats = c("or.10p", "auc.val"), plot.type = "violin")
```

![](ENMeval-with-sf-stars_files/figure-gfm/unnamed-chunk-14-2.png)<!-- -->

## Metadata

The last point this vignette will discuss is extremely important for all
scientific research: reproducibility. `ENMeval` 2.0 now catalogs details
of the analysis essential for reproducibility in a `rangeModelMetadata`
object, accessible from the output ENMevaluation object. The framework
and philosophy behind `rangeModelMetadata` is described by Merow et
al. (2019), and other related efforts to define crucial metadata
standards and rating systems for ENMs have come out since (e.g., Araújo
et al. 2019, Feng et al. 2019, Zurell et al. 2020). Metadata generated
by `ENMeval` can be saved to a CSV file for sharing with collaborators
or for use in supplemental information for a manuscript, etc.

``` r
# Generate a rangeModelMetadata object based on the information stored in the 
# ENMevaluate object.
rmm <- eval.rmm(e.mx)
# We can fill in the model selection rules based on the sequential criteria we chose.
rmm$model$selectionRules <- "lowest 10 percentile omission rate, 
break ties with average validation AUC"
# We can also enter our optimal model settings and the details of our optimal 
# model's prediction.
rmm$model$finalModelSettings <- "LQ4"
rmm$prediction$continuous$minVal <- cellStats(pred.seq, min)
rmm$prediction$continuous$maxVal <- cellStats(pred.seq, max)
rmm$prediction$continuous$units <- "suitability (cloglog transformation)"
# This is just an example -- there may be more fields relevant to fill in for your study.
```

``` r
# Finally, we can save the metadata to a CSV file.
rangeModelMetadata::rmmToCSV(rmm, "rmm_mx1.csv")
```

## References and Resources

This list of references and resources is not exhaustive by any means,
and mainly includes those sources we referenced in the vignette text.
The field is expanding further every year, and there are many other
papers and packages that one learning about ENMs should explore.

###### Web Resources

-   [Hijmans, R. & Elith, J. (2021) Species distribution
    modeling.](https://rspatial.org/raster/sdm/)

-   [Maxent Google
    Group](https://groups.google.com/forum/embed/#!forum/maxent)

-   [Phillips, S. J. (2021) A brief tutorial on Maxent. AT&T Research.
    Available at:
    https://biodiversityinformatics.amnh.org/open_source/maxent/Maxent_tutorial_2021.pdf](https://biodiversityinformatics.amnh.org/open_source/maxent/Maxent_tutorial_2021.pdf)

-   [Yoder, J. (2013). Species distribution models in R. The Molecular
    Ecologist.](https://www.molecularecologist.com/2013/04/species-distribution-models-in-r/)

###### General Guides

-   [Araújo, M. B., Anderson, R. P., Barbosa, A. M., Beale, C. M.,
    Dormann, C. F., Early, R., Garcia, R. A., Guisan, A., Maiorano, L.,
    Naimi, B., & O’Hara, R. B. (2019). Standards for distribution models
    in biodiversity assessments. Science Advances, 5:
    eaat4858.](https://doi.org/10.1126/sciadv.aat4858)

-   [Franklin, J. (2010). Mapping species distributions: spatial
    inference and prediction. Cambridge University
    Press.](https://doi.org/10.1017/CBO9780511810602)

-   [Guisan A., Thuiller W., & Zimmermann N. E. (2017). Habitat
    Suitability and Distribution Models with Applications in R.
    Cambridge University Press, Cambridge,
    UK.](https://doi.org/10.1017/9781139028271)

-   [Merow, C., Smith, M. J., Edwards Jr, T. C., Guisan, A., McMahon, S.
    M., Normand, S., Thuiller, W., Wüest, R. O., Zimmermann, N. E., &
    Elith, J. (2014). What do we gain from simplicity versus complexity
    in species distribution models? Ecography, 37:
    1267–1281.](https://doi.org/10.1111/ecog.00845)

-   [Peterson, A.T., Soberón, J., Pearson, R.G., Anderson, R.P.,
    Martínez-Meyer, E., Nakamura, M., & Araújo, M.B. (2011) Ecological
    Niches and Geographic Distributions. Monographs in Population
    Biology, 49. Princeton University
    Press.](https://press.princeton.edu/titles/9641.html)

\-[VanDerWal, J., Shoo, L. P., Graham, C., & Williams, S. E. (2009).
Selecting pseudo-absence data for presence-only distribution modeling:
how far should you stray from what you know?. Ecological Modelling, 220:
589-594.](https://doi.org/10.1016/j.ecolmodel.2008.11.010)

###### Maxent

-   [Elith, J., Phillips, S. J., Hastie, T., Dudík, M., Chee, Y. E., &
    Yates, C. J. (2011). A statistical explanation of MaxEnt for
    ecologists. Diversity and Distributions, 17(1),
    43-57.](https://doi.org/10.1111/j.1472-4642.2010.00725.x)

-   [Merow, C., Smith, M., & Silander, J.A. (2013). A practical guide to
    Maxent: what it does, and why inputs and settings matter. Ecography,
    36,
    1-12.](https://onlinelibrary.wiley.com/doi/abs/10.1111/j.1600-0587.2013.07872.x)

-   [Phillips, S. J., Anderson, R. P., & Schapire, R. E. (2006). Maximum
    entropy modeling of species geographic distributions. Ecological
    Modelling, 190:
    231–259.](https://doi.org/10.1016/j.ecolmodel.2005.03.026)

-   [Phillips, S. J., & Dudík, M. (2008). Modeling of species
    distributions with Maxent: new extensions and a comprehensive
    evaluation. Ecography, 31:
    161-175.](https://doi.org/10.1111/j.0906-7590.2008.5203.x)

-   [Phillips, S. J., Anderson, R. P., Dudík, M., Schapire, R. E., &
    Blair, M. E. (2017). Opening the black box: an open-source release
    of Maxent. Ecography, 40:
    887–893.](https://doi.org/10.1111/ecog.03049)

###### Environmental and Niche Similarity

-   [Elith, J., Kearney, M., & Phillips, S. (2010). The art of modelling
    range‐shifting species. Methods in Ecology and Evolution, 1(4),
    330-342.](https://doi.org/10.1111/j.2041-210X.2010.00036.x)

-   [Fitzpatrick, M. C., & Hargrove, W. W. (2009). The projection of
    species distribution models and the problem of non-analog climate.
    Biodiversity and Conservation, 18(8),
    2255-2261.](https://doi.org/10.1007/s10531-009-9584-8)

-   [Mesgaran, M. B., Cousens, R. D., & Webber, B. L. (2014). Here be
    dragons: a tool for quantifying novelty due to covariate range and
    correlation change when projecting species distribution models.
    Diversity and Distributions, 20:
    1147-1159.](https://doi.org/10.1111/ddi.12209)

-   [Owens, H. L., Campbell, L. P., Dornak, L. L., Saupe, E. E., Barve,
    N., Soberón, J., … & Peterson, A. T. (2013). Constraints on
    interpretation of ecological niche models by limited environmental
    ranges on calibration areas. Ecological Modelling, 263,
    10-18.](https://doi.org/10.1016/j.ecolmodel.2013.04.011)

-   [Warren, D. L., Glor, R. E., & Turelli, M. (2008). Environmental
    niche equivalency versus conservatism: quantitative approaches to
    niche evolution. Evolution: International Journal of Organic
    Evolution, 62:
    2868-2883.](https://dx.doi.org/10.1111/j.1558-5646.2008.00482.x)

###### Model Evaluation

-   [Aiello-Lammens, M.E., Boria, R.A., Radosavljevic, A., Vilela, B., &
    Anderson, R.P. (2015) spThin: an R package for spatial thinning of
    species occurrence records for use in ecological niche models.
    Ecography, 38,
    541-545.](https://onlinelibrary.wiley.com/doi/abs/10.1111/ecog.01132)

-   [Fielding, A.H. & Bell, J.F. (1997). A review of methods for the
    assessment of prediction errors in conservation presence-absence
    models. Environmental Conservation 24,
    38-49.](https://citeseerx.ist.psu.edu/viewdoc/download?doi=10.1.1.463.359&rep=rep1&type=pdf)

-   [Hallgren, W., Santana, F., Low-Choy, S., Zhao, Y., & Mackey, B.
    (2019). Species distribution models can be highly sensitive to
    algorithm configuration. Ecological Modelling, 408:
    108719.](https://doi.org/10.1016/j.ecolmodel.2019.108719)

-   [Hastie, T., Tibshirani, R., & Friedman, J. (2009). The Elements of
    Statistical Learning: Data Mining, Inference, and Prediction.
    Springer, New York,
    NY.](https://web.stanford.edu/~hastie/ElemStatLearn/)

-   [Hirzel, A. H., Le Lay, G., Helfer, V., Randin, C., & Guisan, A.
    (2006). Evaluating the ability of habitat suitability models to
    predict species presences. Ecological Modelling, 199:
    142-152.](https://doi.org/10.1016/j.ecolmodel.2006.05.017)

-   [Kass, J. M., Anderson, R. P., Espinosa‐Lucas, A., Juárez‐Jaimes,
    V., Martínez‐Salas, E., Botello, F., Tavera, G., Flores‐Martínez, J.
    J., & Sánchez‐Cordero, V. (2020). Biotic predictors with
    phenological information improve range estimates for migrating
    monarch butterflies in Mexico. Ecography, 43(3),
    341-352.](https://doi.org/10.1111/ecog.04886)

-   [Lobo, J. M., Jiménez‐Valverde, A., & Real, R. (2008). AUC: a
    misleading measure of the performance of predictive distribution
    models. Global ecology and Biogeography, 17:
    145-151.](https://doi.org/10.1111/j.1466-8238.2007.00358.x)

-   [Pearson, R.G., Raxworthy, C.J., Nakamura, M., & Peterson,
    A.T. (2007) Predicting species distributions from small numbers of
    occurrence records: a test case using cryptic geckos in Madagascar.
    Journal of Biogeography 34,
    102-117.](https://doi.org/10.1111/j.1365-2699.2006.01594.x)

-   [Peterson, A. T., Papeş, M., & Soberón, J. (2008). Rethinking
    receiver operating characteristic analysis applications in
    ecological niche modeling. Ecological Modelling, 213:
    63-72.](http://dx.doi.org/10.1016/j.ecolmodel.2007.11.008)

-   [Radosavljevic, A. & Anderson, R.P. (2014). Making better Maxent
    models of species distributions: complexity, overfitting and
    evaluation. Journal of Biogeography 41,
    629-643.](https://onlinelibrary.wiley.com/doi/abs/10.1111/jbi.12227)

-   [Roberts, D. R., Bahn, V., Ciuti, S., Boyce, M. S., Elith, J.,
    Guillera‐Arroita, G., Hauenstein, S., Lahoz‐Monfort, J. J.,
    Schröder, B., Thuiller, W., & Warton, D. I. (2017). Cross-validation
    strategies for data with temporal, spatial, hierarchical, or
    phylogenetic structure. Ecography, 40:
    913–929.](https://doi.org/10.1111/ecog.02881)

-   [Shcheglovitova, M. & Anderson, R.P. (2013). Estimating optimal
    complexity for ecological niche models: A jackknife approach for
    species with small sample sizes. Ecological Modelling 269:
    9-17.](https://www.sciencedirect.com/science/article/pii/S0304380013004043)

-   [Velasco, J. A. & González-Salazar, C. (2019). Akaike information
    criterion should not be a “test” of geographical prediction accuracy
    in ecological niche modelling. Ecological Informatics, 51:
    25–32.](https://doi.org/10.1016/j.ecoinf.2019.02.005)

-   [Veloz, S.D. (2009) Spatially autocorrelated sampling falsely
    inflates measures of accuracy for presence-only niche models.
    Journal of Biogeography 36:
    2290-2299.](https://onlinelibrary.wiley.com/doi/abs/10.1111/j.1365-2699.2009.02174.x)

-   [Warren, D. L. & Seifert, S. N. (2011). Ecological niche modeling in
    Maxent: the importance of model complexity and the performance of
    model selection criteria. Ecological Applications, 21:
    335–342.](https://doi.org/10.1890/10-1171.1)

###### Null ENMs

-   [Bohl, C. L., Kass, J. M., & Anderson, R. P. (2019). A new null
    model approach to quantify performance and significance for
    ecological niche models of species distributions. Journal of
    Biogeography, 46: 1101-1111.](https://doi.org/10.1111/jbi.13573)

-   [Raes, N., & ter Steege, H. (2007). A null-model for significance
    testing of presence-only species distribution models. Ecography,
    30(5), 727-736.](https://www.jstor.org/stable/30244521)

###### Model Transfer

-   [Soley-Guardia, M., Carnaval, A. C., & Anderson, R. P. (2019).
    Sufficient versus optimal climatic stability during the Late
    Quaternary: using environmental quality to guide phylogeographic
    inferences in a Neotropical montane system. Journal of Mammalogy,
    100: 1783–1807.](https://doi.org/10.1093/jmammal/gyz162)

-   [Wenger, S.J. & Olden, J.D. (2012) Assessing transferability of
    ecological models: an underappreciated aspect of statistical
    validation. Methods in Ecology and Evolution, 3:
    260-267.](https://besjournals.onlinelibrary.wiley.com/doi/abs/10.1111/j.2041-210X.2011.00170.x)

-   [Wright, A. N., Hijmans, R. J., Schwartz, M. W., & Shaffer, H. B.
    (2015). Multiple sources of uncertainty affect metrics for ranking
    conservation risk under climate change. Diversity and Distributions,
    21(1), 111-122.](https://doi.org/10.1111/ddi.12257)

###### Metadata

-   [Feng, X., Park, D. S., Walker, C., Peterson, A. T., Merow, C., &
    Papeş, M. (2019). A checklist for maximizing reproducibility of
    ecological niche models. Nature Ecology and Evolution, 3:
    1382–1395.](https://doi.org/10.1038/s41559-019-0972-5)

-   [Merow, C., Maitner, B. S., Owens, H. L., Kass, J. M., Enquist, B.
    J., Jetz, W., & Guralnick, R. (2019). Species’ range model metadata
    standards: RMMS. Global Ecology and Biogeography, 28:
    1912–1924.](https://doi.org/10.1111/geb.12993)

-   [Zurell, D., Franklin, J., König, C., Bouchet, P. J., Dormann, C.
    F., Elith, J., Fandos, G., Feng, X., Guillera‐Arroita, G.,
    Guisan, A. & Lahoz‐Monfort, J. J. (2020). A standard protocol for
    reporting species distribution models. Ecography, 43:
    1261–1277.](https://doi.org/10.1111/ecog.04960)

###### R Packages for ENMs

-   Baumgartner, J., & Wilson, P. (2021). *rmaxent: Tools for working
    with Maxent in R*. R package version 0.8.5.9000, URL:
    <https://github.com/johnbaums/rmaxent>.

-   [Cobos, M. E., Peterson, A. T., Barve, N., & Osorio-Olvera, L.
    (2019). kuenm: an R package for detailed development of ecological
    niche models using Maxent. PeerJ, 7:
    e6281](http://dx.doi.org/10.7717/peerj.6281)

-   [Di Cola, V., Broennimann, O., Petitpierre, B., Breiner, F. T.,
    d’Amen, M., Randin, C., … & Guisan, A. (2017). ecospat: an R package
    to support spatial analyses and modeling of species niches and
    distributions. Ecography, 40(6),
    774-787.](https://doi.org/10.1111/ecog.02671)

-   Lamigueiro, O. P., & Hijmans, R. (2021). rasterVis. R package
    version 0.50.2. URL: <https://oscarperpinan.github.io/rastervis/>.

-   [Muscarella, R., Galante, P. J., Soley-Guardia, M., Boria, R. A.,
    Kass, J. M., Uriarte, M. & Anderson, R. P. (2014). ENMeval: An R
    package for conducting spatially independent evaluations and
    estimating optimal model complexity for Maxent ecological niche
    models. Methods in Ecology and Evolution, 5:
    1198–1205.](https://doi.org/10.1111/2041-210X.12261)

-   [Valavi, R., Elith, J., Lahoz-Monfort, J. J., &
    Guillera-Arroita G. (2019) blockCV: An R package for generating
    spatially or environmentally separated folds for k-fold
    cross-validation of species distribution models. Methods in Ecology
    and Evolution, 10:225–232.](https://doi.org/10.1111/2041-210X.13107)

-   Wickham H. (2016). ggplot2: Elegant Graphics for Data Analysis.
    Springer-Verlag New York. <https://ggplot2.tidyverse.org>.
