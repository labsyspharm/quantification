"""Area and centroid measurements without per-cell shape calculations."""

import numpy as np


_BLOCK_PIXELS = 1024 * 1024


def _rows(mask):
    step = max(1, _BLOCK_PIXELS // max(1, mask.shape[1]))
    for start in range(0, len(mask), step):
        yield start, mask[start:start + step]


def basic_geometry(mask):
    """Return a mask for regionprops and measurements in original label order."""
    if mask.ndim != 2 or mask.dtype.kind not in "iu":
        raise ValueError("Basic morphology requires a 2D integer label mask")

    # Both the accumulators and skimage's per-channel regionprops otherwise
    # allocate by maximum label, which can be huge for sparse cell IDs.
    maximum = int(mask.max(initial=0))
    original_ids = None
    if maximum > max(65536, mask.size // 8):
        ids = np.unique(np.concatenate([np.unique(block) for _, block in _rows(mask)]))
        original_ids = ids[ids > 0]
        maximum = len(original_ids)
        lookup = np.insert(original_ids, 0, 0)
        compact = np.empty(mask.shape, dtype=np.min_scalar_type(maximum))
        for start, block in _rows(mask):
            compact[start:start + len(block)] = np.searchsorted(lookup, block)
        mask = compact

    # Use global coordinates so cells can span blocks or be disconnected.
    counts, sum_x, sum_y = np.zeros((3, maximum + 1), dtype=np.float64)
    for start, block in _rows(mask):
        y, x = np.nonzero(block > 0)
        labels = block[y, x]
        np.add.at(counts, labels, 1)
        np.add.at(sum_x, labels, x)
        np.add.at(sum_y, labels, y + start)

    ids = np.flatnonzero(counts)
    area = counts[ids]
    return mask, {
        "label": ids if original_ids is None else original_ids,
        "centroid-1": sum_x[ids] / area,
        "centroid-0": sum_y[ids] / area,
        "area": area,
    }
