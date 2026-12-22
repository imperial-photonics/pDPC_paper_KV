## Overview

This folder contains scripts for parallel processing of multi-well plate fluorescence and phase (_pDPC_) timelapse data acquired from multiple FOVs on a (slurm-based) HPC cluster.

For each FOV, the raw data is a single multi-dimensional (TCYX) TIFF file, which is processed as follows:

1. **Split** each channel into a separate folder, for record-keeping, easy inspection, and convenience in subsequent processing steps.
   
2. **Reconstruct** _pDPC_ phase images from raw polarisation camera images using parameters stored in a local JSON file.   
   
   - The _pDPC_ reconstruction parameters are predetermined based on the imaging system setup (e.g., illumination wavelength and objective lens). See the [_pDPC_ documentation](https://imperialcollegelondon.github.io/openpDPC_condenser/) for details. 
  
3. **Coregister** fluorescence channel images to the reconstructed phase images using affine transforms stored in local JSON file(s).
   
   - The affine transforms are determined using brightfield images of a negative USAF test chart acquired by all channel cameras before the timelapse experiment, using a customised Python-based GUI.
  
4. **Combine** co-registerred fluorescence and reconstructed phase images into a single multi-dimensional (TCYX) TIFF file, for convenience of downstream analysis.

## Script Descriptions

- Prerequisite scripts

    - [`ImgReg_pythonGUI-clean.zip`](ImgReg_pythonGUI-clean.zip)

        Customized Python scripts for launching a GUI to determine affine transforms between channels.  
        Run to generate and store the affine transforms before the **Coregister** step.

- Main process script

    - [`process.slurm`](process.slurm)  
        
        Shell script for specifying the processing pipeline.  
        Called by the `sbatch` command to submit job(s) to the slurm-based HPC cluster.

- Processing step scripts  

    1. **Split**: [`call_split_MDA_raw.py`](call_split_MDA_raw.py)  
    2. **Reconstruct**: [`call_pDPC_recon.py`](call_pDPC_recon.py)   
    3. **Coregister**: [`call_coreg.py`](call_coreg.py)
    4. **Combine**: [`call_combine.py`](call_combine.py)

    Called by `process.slurm` flexibly depending on the specific pipeline.

- Utility scripts

    - [`timelapse_pipeline.py`](timelapse_pipeline.py)  
    
        Utilities for performing each processing step.  
        Called by `call_*.py` scripts.

    - [`collect_posLabels.py`](collect_posLabels.py)
    
        Utilities for identifying FOVs to process and regulating their naming.  
        Called by `process.slurm` and `timelapse_pipeline.py`.

    - [`pDPC_20250331.py`](pDPC_20250331.py)  
    
        Utilities for _pDPC_ phase reconstruction.  
        Copied from [Release v1.0.0](https://github.com/ImperialCollegeLondon/openpDPC_condenser/tree/v1.0.0) of the `openpDPC_condenser` GitHub repository.  
        Called by `timelapse_pipeline.py`.
