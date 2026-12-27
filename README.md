# Single cell quantification
Module for single-cell data extraction given a segmentation mask and multi-channel image. The CSV structure is aligned with histoCAT output.

## Installation
1. Download this repository and `cd` into the directory.
2. `pip install .`

## Run script
`mcquant --masks ./segmentation/cellMask.tif ./segmentation/membraneMask.tif --image ./registration/Exemplar_001.h5  --output ./feature_extraction --channel_names ./my_channels.csv`

**mcquant** options:

* `--masks` Paths to segmentation masks (e.g. ./segmentation/cellMask.tif). Each mask produces its own CSV with cell geometry and intensity measurements.

* `--image` Path to image(s) for quantification.  (Ex: ./registration/*.h5) -> works with .h(df)5 or .tif(f)

* `--output` Path to output directory. (Ex: ./feature_extraction)

* `--channel_names` csv file containing the channel names for the z-stack (Ex: ./my_channels.csv)

* `--round-intensity` Round each per-cell marker mean to the nearest integer before CSV export. Exact ties go to the even integer (e.g. 2.5 becomes 2 and 3.5 becomes 4). The default preserves fractional means. This option is lossy and can obscure weak signals, especially on normalized images. Cell IDs, centroids, morphology, and additional intensity statistics are unchanged. Non-finite means and values outside the signed 64-bit range raise an error when rounding is enabled.

* `--mask_props` Space separated list of additional metrics to be calculated for every mask.
    This is intended for metrics that depend only on the cell mask. If the metric depends
    on signal intensity, use `--intensity-props` instead.
    See list at https://scikit-image.org/docs/dev/api/skimage.measure.html#regionprops

* `--intensity_props` Space separated list of additional metrics to be calculated for every marker separately.
    By default only mean intensity is calculated.
    If the metric doesn't depend on signal intensity, use `--mask-props` instead.
    See list at https://scikit-image.org/docs/dev/api/skimage.measure.html#regionprops

    Currently, the following additional properties can be specified:

    * `--intensity_props gini_index` : The Gini index calculates a single number
    between 0 and 1, representing how unequal the signal is distributed in each region.
    See https://en.wikipedia.org/wiki/Gini_coefficient for more information.
    * `--intensity_props intensity_median` : Will calculate the median of intensity values per labeled object in the mask.
    * `--intensity_props intensity_sum` : Will calculate the sum of intensity values per labelled object in the mask. This can be useful if you want to count RNA molecules from FISH based images for example.

## Memory and performance

For 8- and 16-bit integer images with the default mean intensity measurement, MCQuant reads TIFF tiles or strips, memory-mapped rows, or HDF5 row blocks. It combines all pixels with the same positive label **before** dividing by the cell area, including cells that span multiple blocks. All masks share each channel read. Adding `--round-intensity` stores rounded means at the input integer width for these images.

Contiguous TIFF masks can be memory-mapped. Other masks, cell measurements, and the largest decoded tile or strip still require memory. Floating-point images, wider integer images, and additional intensity statistics use the full-plane scikit-image calculation.

For example, to write a smaller CSV for a raw 16-bit image:

```sh
mcquant --image slide.ome.tif --masks cellMask.tif \
  --channel_names markers.csv --output . --round-intensity
```

Run the regression tests from the repository root with `python -m unittest discover -s tests -v`.

## Main developers
* Denis Schapiro (https://github.com/DenisSch)
* Joshua Hess (https://github.com/JoshuaHess12)
* Jeremy Muhlich (https://github.com/jmuhlich)
