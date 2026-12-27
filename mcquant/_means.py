"""Blockwise measurements for integer intensity images."""

from inspect import signature

import numpy as np
import tifffile


# Bound temporary arrays independently of the number of cells in the slide.
_BLOCK_PIXELS = 1024 * 1024


def _rows(shape):
    height, width = shape
    step = max(1, _BLOCK_PIXELS // width)
    for row in range(0, height, step):
        yield slice(row, min(row + step, height))


def compact_mask(mask):
    """Avoid allocating a region list or sum vector indexed by a huge sparse ID."""
    if (mask.ndim != 2 or mask.dtype.kind not in "iu"
            or mask.max(initial=0) <= max(65536, mask.size // 8)):
        return mask, None

    # Collect labels a block at a time, avoiding a full-size int64 inverse map.
    ids = np.unique(np.concatenate([np.unique(mask[rows]) for rows in _rows(mask.shape)]))
    ids = ids[ids > 0]
    lookup = np.insert(ids, 0, 0)
    compact = np.empty(mask.shape, dtype=np.min_scalar_type(len(ids)))
    for rows in _rows(mask.shape):
        compact[rows] = np.searchsorted(lookup, mask[rows])
    return compact, ids


def _blocks(source, z):
    """Yield (row slice, column slice, pixels) for one grayscale plane."""
    if not isinstance(source, tifffile.TiffFile):
        for rows in _rows(source.shape[1:3]):
            yield rows, slice(None), source[0, rows, :, z]
        return

    page = source.pages[z]
    if page.is_memmappable:
        pixels = page.asarray(out="memmap")
        for rows in _rows(page.shape):
            yield rows, slice(None), pixels[rows]
        return

    # Decode each TIFF tile/strip once, clipping padding at right/bottom.
    height, width = page.shape
    options = {"maxworkers": 1}
    if "buffersize" in signature(page.segments).parameters:
        # Bound the number of concurrently decoded tiles, even for very
        # compressible data. Older tifffile versions lack this buffer control.
        options["buffersize"] = 4 * 1024**2
        if page.keyframe.is_tiled and page.keyframe.tilewidth * page.keyframe.tilelength <= _BLOCK_PIXELS:
            smallest = min(page.databytecounts)
            if smallest > 0:
                options.update(maxworkers=4, buffersize=min(4 * 1024**2, 8 * smallest))
    for segment, (_, _, y, x, _), shape in page.segments(**options):
        h, w = min(shape[1], height - y), min(shape[2], width - x)
        if segment is None:
            # Sparse TIFF segments contain the page's fill value.
            block = np.full((h, w), page.keyframe.nodata, dtype=page.dtype)
        else:
            block = segment[0, :h, :w, 0]
        for rows in _rows(block.shape):
            yield slice(y + rows.start, y + rows.stop), slice(x, x + w), block[rows]


def block_means(source, z, masks, geometry):
    """Combine partial sums by label across tiles and reuse the mask areas."""
    sums = {
        name: np.zeros(int(props["CellID"].max(initial=0)) + 1, dtype=np.float64)
        for name, props in geometry.items()
    }
    for rows, cols, block in _blocks(source, z):
        weights = None
        for name, mask in masks.items():
            labels = mask[rows, cols]
            if not labels.any():
                continue
            if weights is None:
                weights = np.asarray(block, dtype=np.float64).ravel()
            labels = np.asarray(labels, dtype=np.intp).ravel()
            if mask.dtype.kind == "i":
                # skimage ignores nonpositive labels. Negative NumPy indices
                # would otherwise add background to real cells.
                labels = np.maximum(labels, 0)
            # add.at handles repeated labels without allocating a full-length
            # histogram per tile. Label zero collects background and is discarded.
            np.add.at(sums[name], labels, weights)

    return {
        name: {"intensity_mean": sums[name][props["CellID"]] / props["Area"]}
        for name, props in geometry.items()
    }


def round_means(values, dtype):
    """Keep the input integer width when safe, including signed images."""
    rounded = np.rint(values)
    if dtype.kind in "iu" and dtype.itemsize <= 4:
        return rounded.astype(dtype)
    if not np.isfinite(rounded).all() or (rounded < -(2**63)).any() or (rounded >= 2**63).any():
        raise ValueError("--round-intensity requires finite means in the int64 range")
    return rounded.astype(np.int64)
