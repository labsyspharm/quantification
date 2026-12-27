#Functions for reading in single cell imaging data
#Joshua Hess

#Import necessary modules
from contextlib import contextmanager
import h5py
import pandas as pd
import numpy as np
import os
import skimage.measure
import skimage.measure._regionprops
import tifffile

from pathlib import Path

from ._means import block_means, compact_mask, round_means

#### Additional functions that can be specified by the user via intensity_props

## Function to calculate median intensity values per mask 
def intensity_median(mask, intensity):
    return np.median(intensity[mask])

## Function to sum intensity values (or in this case transcript counts)
def intensity_sum(mask, intensity):
    return np.sum(intensity[mask])

## Function to calculate the gini index: https://en.wikipedia.org/wiki/Gini_coefficient
def gini_index(mask, intensity):
    x = intensity[mask]
    sorted_x = np.sort(x)
    n = len(x)
    cumx = np.cumsum(sorted_x, dtype=float)
    return (n + 1 - 2 * np.sum(cumx) / cumx[-1]) / n

def MaskChannel(mask_loaded, image_loaded_z, intensity_props=["intensity_mean"]):
    """Function for quantifying a single channel image

    Returns a table with CellID according to the mask and the mean pixel intensity
    for the given channel for each cell"""
    standard_props = set(skimage.measure._regionprops.COL_DTYPES)
    # Look for regionprops in skimage
    builtin_props = set(intensity_props).intersection(standard_props)
    # Otherwise look for them in this module
    extra_props = set(intensity_props).difference(standard_props)
    dat = skimage.measure.regionprops_table(
        mask_loaded, image_loaded_z,
        properties = tuple(builtin_props),
        extra_properties = [globals()[n] for n in extra_props]
    )
    return dat


def _default_geometry(mask):
    """Measure one cell at a time so cached region images can be released."""
    regions = skimage.measure.regionprops(mask)
    columns = ("centroid-0", "centroid-1", "area", "major_axis_length",
               "minor_axis_length", "eccentricity", "solidity", "extent", "orientation")
    values = np.empty((len(columns), len(regions)), dtype=float)
    labels = np.empty(len(regions), dtype=np.intp)
    # Pop in reverse label order to avoid retaining every region's cached
    # moments, binary images and convex hulls until the table is complete.
    while regions:
        region = regions.pop()
        i = len(regions)
        labels[i] = region.label
        values[:, i] = (*region.centroid, region.area, region.axis_major_length,
                        region.axis_minor_length, region.eccentricity, region.solidity,
                        region.extent, region.orientation)
    return dict(zip(columns, values), label=labels)


def MaskIDs(mask, mask_props=None):
    """This function will extract the CellIDs and the XY positions for each
    cell based on that cells centroid

    Returns a dictionary object"""

    if not mask_props and mask.ndim == 2:
        dat = _default_geometry(mask)
    else:
        props = {"label", "centroid", "area", "major_axis_length", "minor_axis_length",
                 "eccentricity", "solidity", "extent", "orientation"}
        dat = skimage.measure.regionprops_table(mask, properties=props.union(mask_props or ()))

    name_map = {
        "CellID": "label",
        "X_centroid": "centroid-1",
        "Y_centroid": "centroid-0",
        "Area": "area",
        "MajorAxisLength": "major_axis_length",
        "MinorAxisLength": "minor_axis_length",
        "Eccentricity": "eccentricity",
        "Solidity": "solidity",
        "Extent": "extent",
        "Orientation": "orientation",
    }
    for new_name, old_name in name_map.items():
        dat[new_name] = dat[old_name]
    for old_name in set(name_map.values()):
        del dat[old_name]

    return dat


@contextmanager
def _open_image(image):
    suffix = Path(image).suffix
    if suffix in ('.tiff', '.tif', '.btf'):
        with tifffile.TiffFile(image) as tif:
            yield tif
    elif suffix in ('.h5', '.hdf5'):
        with h5py.File(image, 'r') as f:
            yield f[next(iter(f))]
    else:
        raise ValueError('mcquant currently supports [OME]TIFF and HDF5 formats only')


def n_channels(image):
    """Return the number of channels in a TIFF or HDF5 image."""
    with _open_image(image) as source:
        if isinstance(source, tifffile.TiffFile):
            shape = source.series[0].shape
            if len(shape) == 2:
                return 1
            if len(shape) == 3:
                return min(shape)
            raise ValueError('mcquant supports only 2D/3D images.')
        return source.shape[3]


def _read_plane(source, z):
    if isinstance(source, tifffile.TiffFile):
        return source.pages[z].asarray()
    return source[0, :, :, z]


def PrepareData(image, z):
    """Read one channel for callers that need an entire plane."""
    with _open_image(image) as source:
        return _read_plane(source, z)


def _measure_channel(source, z, masks, geometry, intensity_props, round_intensity):
    if isinstance(source, tifffile.TiffFile):
        page = source.pages[z]
        shape, dtype = page.shape, page.dtype
    else:
        shape, dtype = source.shape[1:3], source.dtype
    if any(mask.shape != shape for mask in masks.values()):
        raise ValueError("Image and segmentation masks must have matching dimensions")

    # Keep the original reduction order for floating-point images and use
    # regionprops for additional statistics requiring individual pixel values.
    if (set(intensity_props) == {"intensity_mean"} and len(shape) == 2
            and dtype.kind in "iu" and dtype.itemsize <= 2):
        result = block_means(source, z, masks, geometry)
    else:
        plane = _read_plane(source, z)
        result = {name: MaskChannel(mask, plane, intensity_props)
                  for name, mask in masks.items()}
    if round_intensity:
        for data in result.values():
            data["intensity_mean"] = round_means(data["intensity_mean"], dtype)
    return result


def MaskZstack(masks_loaded, image, channel_names_loaded, mask_props=None,
               intensity_props=("intensity_mean",), round_intensity=False):
    """Measure each channel once for all masks, reusing each mask's geometry."""
    masks = {}
    geometry = {}
    original_ids = {}
    for name, mask in masks_loaded.items():
        masks[name], original_ids[name] = compact_mask(mask)
        geometry[name] = MaskIDs(masks[name], mask_props)
    dict_of_chan = {name: [] for name in masks_loaded}
    with _open_image(image) as source:
        for z in range(len(channel_names_loaded)):
            results = _measure_channel(source, z, masks, geometry,
                                       intensity_props, round_intensity)
            for name, data in results.items():
                dict_of_chan[name].append(data)
            print("Finished "+str(z))

    # Column order according to histoCAT convention (Move xy position to end with spatial information)
    last_cols = (
        "X_centroid",
        "Y_centroid",
        "column_centroid",
        "row_centroid",
        "Area",
        "MajorAxisLength",
        "MinorAxisLength",
        "Eccentricity",
        "Solidity",
        "Extent",
        "Orientation",
    )
    def col_sort(x):
        if x == "CellID":
            return -2
        try:
            return last_cols.index(x)
        except ValueError:
            return -1

    #Iterate through the masks and format quantifications for each mask and property
    for nm in masks_loaded:
        mask_dict = {}
        # Mean intensity is default property, stored without suffix
        mask_dict.update(
            zip(channel_names_loaded, [x["intensity_mean"] for x in dict_of_chan[nm]])
        )
        # All other properties are suffixed with their names
        for prop_n in set(dict_of_chan[nm][0].keys()).difference(["intensity_mean"]):
            mask_dict.update(
                zip([f"{n}_{prop_n}" for n in channel_names_loaded], [x[prop_n] for x in dict_of_chan[nm]])
            )
        # Get the cell IDs and mask properties
        if original_ids[nm] is not None:
            geometry[nm]["CellID"] = original_ids[nm]
        mask_dict.update(geometry[nm])
        dict_of_chan[nm] = pd.DataFrame(
            mask_dict, columns=sorted(mask_dict, key=col_sort), copy=False
        )

    # Return the dict of dataframes for each mask
    return dict_of_chan

def ExtractSingleCells(masks, image, channel_names, output, mask_props=None,
                       intensity_props=("intensity_mean",), round_intensity=False):
    """Function for extracting single cell information from input
    path containing single-cell masks, z_stack path, and channel_names path."""

    #Create pathlib object for output
    output = Path(output)

    #Read csv channel names
    channel_names_loaded = pd.read_csv(channel_names)
    #Check for the presence of `marker_name` column
    if 'marker_name' in channel_names_loaded:
        #Get the marker_name column if more than one column (CyCIF structure)
        channel_names_loaded_list = list(channel_names_loaded.marker_name)
    #Consider the old one-marker-per-line plain text format
    elif channel_names_loaded.shape[1] == 1:
        #re-read the csv file and add column name
        channel_names_loaded = pd.read_csv(channel_names, header = None)
        channel_names_loaded_list = list(channel_names_loaded.iloc[:,0])
    else:
        raise Exception('%s must contain the marker_name column'%channel_names)

    #Contrast against the number of markers in the image
    if len(channel_names_loaded_list) != n_channels(image):
        raise Exception("The number of channels in %s doesn't match the image"%channel_names)
    
    #Check for unique marker names -- create new list to store new names
    channel_names_loaded_checked = []
    for idx,val in enumerate(channel_names_loaded_list):
        #Check for unique value
        if channel_names_loaded_list.count(val) > 1:
            #If unique count greater than one, add suffix
            channel_names_loaded_checked.append(val + "_"+ str(channel_names_loaded_list[:idx].count(val) + 1))
        else:
            #Otherwise, leave channel name
            channel_names_loaded_checked.append(val)

    #Read the masks
    masks_loaded = {}
    #iterate through mask paths and read images to add to dictionary object
    for m in masks:
        m_full_name = os.path.basename(m)
        m_name = m_full_name.split('.')[0]
        with tifffile.TiffFile(m) as tif:
            # Map contiguous masks directly without a second in-memory copy.
            out = "memmap" if tif.pages[0].is_memmappable else None
            masks_loaded[m_name] = np.asarray(tif.asarray(out=out))

    scdata_z = MaskZstack(masks_loaded, image, channel_names_loaded_checked,
                          mask_props, intensity_props, round_intensity)
    del masks_loaded
    #Write the singe cell data to a csv file using the image name

    # Determine the image name by cutting off its extension
    im_full_name = os.path.basename(image)
    im_tokens = im_full_name.split(os.extsep)
    if len(im_tokens) < 2: im_name = im_tokens[0]
    elif im_tokens[-2] == "ome": im_name = os.extsep.join(im_tokens[0:-2])
    else: im_name = os.extsep.join(im_tokens[0:-1])

    # iterate through each mask and export csv with mask name as suffix
    for k,v in scdata_z.items():
        # export the csv for this mask name
        scdata_z[k].to_csv(
                            str(Path(os.path.join(str(output),
                            str(im_name+"_{}"+".csv").format(k)))),
                            index=False
                            )


def MultiExtractSingleCells(masks, image, channel_names, output, mask_props=None,
                            intensity_props=("intensity_mean",), round_intensity=False):
    """Function for iterating over a list of z_stacks and output locations to
    export single-cell data from image masks"""

    print("Extracting single-cell data for "+str(image)+'...')

    #Run the ExtractSingleCells function for this image
    ExtractSingleCells(masks, image, channel_names, output, mask_props,
                       intensity_props, round_intensity)

    #Print update
    im_full_name = os.path.basename(image)
    im_name = im_full_name.split('.')[0]
    print("Finished "+str(im_name))
