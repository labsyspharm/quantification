"""Process complete 2-D regions in batches, sharing one read-only mask."""

from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import ndimage
from skimage.measure import regionprops


_COLUMNS = ("centroid-0", "centroid-1", "area", "major_axis_length",
            "minor_axis_length", "eccentricity", "solidity", "extent", "orientation")
_BATCH_SIZE = 256


@contextmanager
def _mapped_mask(mask):
    # The CLI can map a contiguous TIFF directly. For compressed TIFFs and
    # Python arrays, make one temporary backing file, not a copy per process.
    if (isinstance(mask, np.memmap) and mask.filename and mask.mode == "r"
            and mask.flags.c_contiguous and mask.base is not None
            and not isinstance(mask.base, np.ndarray)):
        yield mask.filename, mask.dtype, mask.shape, mask.offset
    else:
        with TemporaryDirectory(prefix="mcquant-") as directory:
            path = Path(directory) / "labels.bin"
            mask.tofile(path)
            yield path, mask.dtype, mask.shape, 0


def _init_worker(path, dtype, shape, offset):
    global _mask
    _mask = np.memmap(path, dtype=dtype, shape=shape, offset=offset, mode="r")


def _measure_batch(batch, mask=None):
    if mask is None:
        mask = _mask
    values = np.empty((len(_COLUMNS), len(batch)), dtype=float)
    for i, (label, box) in enumerate(batch):
        # One bounding box includes all fragments of a label. Keep coordinates
        # in the original image frame and exclude all neighbouring labels.
        local = (mask[box] == label).view(np.uint8)
        region, = regionprops(local, offset=(box[0].start, box[1].start))
        values[:, i] = (*region.centroid, region.area, region.axis_major_length,
                        region.axis_minor_length, region.eccentricity,
                        region.solidity, region.extent, region.orientation)
    return values


def parallel_geometry(mask, workers):
    """Return default properties in ascending label order, ignoring background."""
    cells = [(label, box) for label, box in enumerate(ndimage.find_objects(mask), 1)
             if box is not None]
    count = len(cells)
    result = dict(label=np.fromiter((label for label, _ in cells), dtype=np.intp, count=count))
    if count <= _BATCH_SIZE:
        values = _measure_batch(cells, mask)
    else:
        values = np.empty((len(_COLUMNS), count), dtype=float)
        batches = (cells[i:i + _BATCH_SIZE] for i in range(0, count, _BATCH_SIZE))
        processes = min(workers, (count + _BATCH_SIZE - 1) // _BATCH_SIZE)
        with _mapped_mask(mask) as mapping, ProcessPoolExecutor(
            max_workers=processes, mp_context=get_context("spawn"),
            initializer=_init_worker, initargs=mapping,
        ) as executor:
            for i, batch in enumerate(executor.map(_measure_batch, batches)):
                start = i * _BATCH_SIZE
                values[:, start:start + batch.shape[1]] = batch
    result.update(zip(_COLUMNS, values))
    return result
