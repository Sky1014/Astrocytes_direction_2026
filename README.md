# Astroglial calcium and fictive swimming data

The MATLAB examples use the `fish_4` recording from the released dataset. In each figure script, set `release_dir` to the local root of the downloaded dataset and run the script from MATLAB. The scripts save their PNG outputs in `figures/` and add a suffix if a file already exists.

## Figure examples

### Figure 4 overview

Run [Figure4_overview.m](Figure4_overview.m) to plot the aligned left and right fictive-swim traces across multiple stimulus cycles.

![Figure 4 overview showing bilateral fictive swimming](figures/figure4.png)

### Figure 5

Run [Figure5_overview.m](Figure5_overview.m) to plot the direction-grouped astroglial calcium traces alongside the stimulus timing and bilateral fictive-swim signals. The script can reuse a trace cache if the optional `mode1_trace_cache_dir` exists.

The Figure 5 script uses the `gist_rainbow` colormap from [slanCM (200 colormaps)](https://www.mathworks.com/matlabcentral/fileexchange/120088-200-colormaps) by Zhaoxu Liu (slandarer). See the [upstream license](astro_functions/LICENSE-slanCM.txt).

![Figure 5 showing astroglial calcium traces and bilateral fictive swimming](figures/figure5.png)

## Preprocessing examples

These scripts require the corresponding registered imaging inputs and MATLAB toolboxes. Set the input paths in each script before running it. The bundled MEX binaries are for 64-bit Windows MATLAB. The TIFF links below show example outputs from `fish_4`. Open multipage TIFFs in ImageJ to browse the planes. The segmentation TIFF is tracked with Git LFS.

| Step | MATLAB script | Example output from fish_4 |
| --- | --- | --- |
| 1. ROI segmentation | [preprocessing_step1.m](preprocessing_step1.m) | [Segmentation](figures/preprocessing_1.tif) |
| 2. Motion quality control | [preprocessing_step2.m](preprocessing_step2.m) | [Residual displacement by imaging plane](figures/preprocessing_2_1.tif), [residual motion maps](figures/preprocessing_2_2.tif) |
| 3. ROI fluorescence extraction and normalization | [preprocessing_step3.m](preprocessing_step3.m) | Processed fluorescence traces and metadata |

The residual displacement graph shows tile-level XY and Z displacement after registration. Red markers and error bars show the mean ± SD across tiles in each imaging plane. Axial displacement is converted to micrometers using the 8 µm spacing between acquired planes.

Scripts load bundled MATLAB helpers, MEX binaries, and their source files from `astro_functions/`.

## Reading the released `.stackf` files

Each `cell_resp_processed.stackf` is a headerless binary file containing
little-endian IEEE 754 float32 values. The accompanying
`cell_resp_dim_processed.mat` provides `cell_resp_dim = [n_roi, n_frames]`.
The matrix is serialized in MATLAB column-major order: all ROI values for the
first imaging volume come first, followed by all ROI values for the second
volume, and so on. The expected file size is `4 * n_roi * n_frames` bytes.
The stored values are baseline-offset normalized fluorescence. Subtract 1 to
obtain the corresponding delta F/F0 values.

The bundled Windows MATLAB reader calls
`astro_functions/read_LSstack_fast_float_mex64_astrodir2026.mexw64`. Its C++
source is
[`astro_functions/read_LSstack_fast_float_mex64_astrodir2026.cpp`](astro_functions/read_LSstack_fast_float_mex64_astrodir2026.cpp).
The format can also be read directly without MATLAB. For example, from the
directory containing the two files:

```python
from pathlib import Path

import numpy as np
from scipy.io import loadmat

path = Path("cell_resp_processed.stackf")
n_roi, n_frames = map(int, loadmat("cell_resp_dim_processed.mat")["cell_resp_dim"].ravel())
if path.stat().st_size != 4 * n_roi * n_frames:
    raise ValueError("The stackf file size does not match cell_resp_dim.")

fluorescence = np.memmap(
    path, dtype="<f4", mode="r", shape=(n_roi, n_frames), order="F"
)
```
