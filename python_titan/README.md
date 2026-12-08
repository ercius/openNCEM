# python_titan

Open-source Python automation scripts for Thermo Fisher (FEI) Titan transmission electron microscopes. These scripts connect directly to the microscope (TEMScripting) and TIA via Windows COM (`comtypes`) to control acquisition and stage movement, and are separate from the installable `ncempy` package.

## Scripts

### `STEM_minimal.py`
A minimal test script demonstrating how to connect to the microscope and TIA in STEM mode, acquire a single image into a NumPy array, and read basic metadata (pixel size and convergence angle). Images are not saved.

### `STEM_experiments_tk.py`
A `tkinter` GUI application for acquiring STEM experiment series, including focal series, scan rotation series, time series, and single images. All acquired data and metadata are saved as Berkeley EMD files, which can be read with `ncempy.read` or the TemDataBrowser GUI application.

### `STEMTomo_tk.py`
A `tkinter` GUI application for manually acquiring STEM tomography tilt series, saving all images and metadata to a Berkeley EMD file (readable with `ncempy.read` or the TemDataBrowser GUI application). Supports acquiring multiple images per tilt angle or a STEM scan rotation series for dose fractionation and drift correction. Works with both the NCEM TEAM Stage and the FEI Compustage (selectable via command-line arguments).

### `KStilter.py`
A `wxPython` GUI script for determining the stage tilt required to bring a crystal on axis by clicking a position in a CBED pattern acquired from the FEI Flucam via TIA. Currently supports the NCEM TEAM Stage and FEI Flucam.

## Requirements

All scripts run on Windows with Thermo Fisher (FEI) TEMScripting and TIA installed:

- **Core (all scripts):** `comtypes`, `numpy`
- **`STEM_experiments_tk.py` & `STEMTomo_tk.py`:** `h5py`, `Pillow`, `tkinter` (bundled with standard Windows Python)
- **`STEM_experiments_tk.py` (4D-STEM tab):** `pyzmq`
- **`KStilter.py`:** `wxPython`, `matplotlib`, `h5py`
