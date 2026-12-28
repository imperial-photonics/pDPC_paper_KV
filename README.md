# pDPC_paper_KV
Collection of data analysis scripts used on imaging data generated from combined pDPC and multichannel fluorescence biosensor imaging. 

These scripts are related to the publication:

**Using combined single-cell resolved fluorescence and quantitative phase imaging techniques to uncover heterogeneous responses to cancer therapies.**
K. Valand, H. Liu, S. Kumar, A. Le Marois, Y. Alexandrov, W. Flanagan, M. De Vries, C. Bakal, C. Dunsby, E. Sahai, P.M.W. French
< manuscript in preparation, 2026 >

Datasets reported in this manuscript are available from:

## Image acquisition system:
The microscope used was a motorised epi-fluorescence inverted microscope (Olympus IX83) for live-cell time-lapse FRET imaging with quantitative phase imaging implemented using polarisation-resolved differential phase contrast (pDPC) microscopy, as described by [[Kalita, R., et al]](https://doi.org/10.1002/jbio.202100144). Live-cell imaging was facilitated by a microscope incubator (Solent Scientific) providing environmental control of 37°C and 5% CO2. An LED (pE-300white, CoolLED) light source was used for epi-fluorescence excitation. Spectral ratiometric FRET imaging of the ECFP and YPetFP containing FRET-based biosensor, EKAREV, was facilitated by a Chroma 59017 filter cube with the emission filter removed, and a dual-channel image splitter (OptoSPLIT, Cairn Research Ltd) which relayed the ECFP and YPetFP images to different spatial regions of the same Retiga R1 CCD camera (Photometrics) mounted at the right-side camera port. The OptoSPLIT contained a Chroma T505lxpr_UF2 dichroic mirror with a Chroma ET480/40m emission filter for ECFP and Chroma ET545/40m emission filter for YPetFP. A second camera port with a Retiga R1 CCD camera (Photometrics) was used for a third fluorescent channel, mRuby2FP, capturing the translocation-based FoxO1-mRuby2FP biosensor, with a Chroma 49008x cube containing ET560/40x excitation and ET630/75m emission filters, and a T585lpxr dichroic beamsplitter. For pDPC imaging, a quadrant polarisation mask consisting of four quadrant polarisers whose polarisation axes were oriented at 0, 45, 135, and 90 degrees, respectively, was constructed using low-cost linear polarisers cut from polymer polarising film (XP42-40, Edmund Optics) and 3D printed mounting components, as described in [[Kalita, R., et al]](https://doi.org/10.1002/jbio.202100144) and [[Liu, H., et al]](https://doi.org/10.1016/j.ohx.2024.e00622). The polarisation mask was placed in the transmitted light filter holder of the condenser turret. The left-side camera port was used for pDPC where a steering mirror directed light through a band-pass filter Chroma ET632/60m to a polarisation resolving camera (PolarsensTM Image sensor, Sony, and Blackfly BFS-U3-51S5P-C, Polarization Monochrome Camera, Teledyne FLIR) that incorporated a mosaic mask of polarisation filters orientated at 0, 45, 90, and 135 degrees, as described in [[Liu, H., et al]](https://doi.org/10.1016/j.ohx.2024.e00622). The final configuration of the Olympus IX83 microscope with three epi-fluorescence channels and the transillumination light path used for pDPC is represented in Fig.1a.
The CAD files for the custom quadrant polarisation mask are publicly shared via Onshape open CAD platform - https://cad.onshape.com/documents/dfd0e9bf1807efdcdd97c64c/w/8498712ace4021b40579edb8/e/1a9356de5ab94ecea0759048?bomType=flattened&renderMode=0&rightPanel=BOMPanel&uiState=6b2a7e2811dddcc506fb49d2.

## Image reconstruction and camera co-registration
Polarisation image reconstruction and camera co-registration was performed using the scripts in [/phaseRecon_fluorCoreg](phaseRecon_fluorCoreg).

Briefly, raw polarisation images captured by the polarisation resolving camera were reconstructed into quantitative phase images.
Before each time-lapse experiment, brightfield images of a negative 1951 USAF Resolution Test Chart (Thorlabs) were acquired as a single snapshot per channel and used for channel co-registration. The pDPC channel captured on the polarisation resolving camera was used as the reference frame to which all other channels were spatially registered, as it had the smallest FOV. As the ECFP and YPetFP channels were captured onto the same camera sensor using the OptoSPLIT, the resulting raw image was split into separate ECFP and YPetFP images. Within this script, ECFP, YPetFP, and mRuby2FP channel images were cropped and transformed to match the pDPC channel image using affine transforms. After co-registration, the image channel data were combined into a single multi-dimensional (TCYX) TIFF file containing ECFP, YPetFP, mRuby2FP, and pDPC channels.

## Non-uniform illumination correction
Multi-channel time-lapse fluorescent images were corrected for non-uniform illumination using MicroscopyImageFormatter within the [[ALYtools]](https://github.com/yalexand/ALYtools) software in MATLAB, developed by Yuriy Alexandrov and available to use on github. This tool normalised image intensities according to a reference well in the same imaging plate as the cell samples containing only imaging medium (no cells), which was also imaged using the same channels, time-lapse interval, and number of frames, allowing for time-dependent correction throughout the experiment. Camera offset (dark background) images were acquired as a single snapshot per channel with all illumination shutters closed to capture baseline signal from the detector, and these were subtracted from raw images to correct for sensor offset.

## Single cell segmentation
Batch processing of several image files through Cellpose was performed using the scripts in [/cellpose_batch](cellpose_batch).

For nuclear segmentation, as the EKAREV biosensor localised in cell nuclei, ECFP and YPetFP image pairs were summed to create total nuclear intensity images which were then segmented using a pre-trained [[Cellpose]](10.1038/s41592-020-01018-x) model with customised model type, cell diameter, and threshold parameters depending on the cell type and variation between experiments. 
For whole-cell segmentation, reconstructed pDPC images were segmented using a pre-trained Cellpose model with customised model type, cell diameter, and threshold parameters depending on the cell type and variation between experiments. 

For segmentation comparison, we used a dataset of 32 FOVs across four channels (ECFP, YPetFP, mRuby2FP, and pDPC), and three NSCLC cell lines (PC9, H1975, and H23). Reconstructed pDPC images were merged with ECFP, YPetFP, and mRuby2FP images with brightness and contrast appropriately adjusted, and used to generate a manually segmented ground truth dataset in [[Labkit]](https://doi.org/10.3389/fcomp.2022.777728) in Fiji. The ECFP and YPetFP image pairs from each FOV were summed to create total nuclear intensity images, referred to as Nuc. mRuby2FP channel images were referred to as Cyto. pDPC channel images were referred to as pDPC. Nuc, Cyto, and pDPC images were batch segmented using a pre-trained Cellpose model, with parameters customised to nuclear segmentation for Nuc images and whole-cell segmentation for Cyto and pDPC images for each cell type.

Segmentation comparison was performed using the scripts in [/seg_comparison][seg_comparison].

Within this script Nuc, Cyto, and pDPC channel segmented cell objects were matched to their corresponding ground truth objects and relabelled with a unique cell ID. We then calculated several segmentation comparison metrics: segmentation ratio (detected cells divided by ground truth cells), number of missed cells (cells only found in the ground truth), additional cells (cells not found in ground truth), merged cells (multiple ground truth cells merged into one), and split cells (single ground truth cell split into multiple cells), pixel-based cell overlap metrics (the Intersection over Union score and the Dice coefficient), and object-based cell precision, recall, and F1 scores [[Caicedo, J.C., et al]](https://doi.org/10.1002/cyto.a.23863), [[Everingham, M., et al]](https://doi.org/10.1007/s11263-009-0275-4), [[Van Valen, D.A., et al]](https://doi.org/10.1371/journal.pcbi.1005177), [[Dice, L.R.]](https://doi.org/10.2307/1932409).

## Biosensor quantification
Biosensors were quantified in MATLAB using the scripts in [/biosensor_calc](biosensor_calc). 

For FRET calculations, pixel intensities from background corrected ECFP and YPetFP channels were extracted for each nuclear segmented cell and averaged across the cell, and then the YPetFP signal was divided by the ECFP signal. A pixel threshold was used to remove low intensity background pixels from the calculation. A minimum cell area threshold was applied to remove debris and non-cell segmented objects.

FRET ratio = average YPetFP intensity / average ECFP intensity

For cytoplasmic-to-nucleus (CN) ratio calculation, both nuclear and whole-cell (pDPC-derived) segmentation masks were used. Each nucleus was matched to its corresponding whole-cell mask by comparing centroid positions using Euclidean distance, accepting matches up to 30 pixels apart in distance. In cases where a whole-cell segmented cell matched multiple nuclear segmented cells (as multinucleated cells) then the average value for each variable was taken. Background corrected mRuby2FP nuclear pixel intensities were extracted using the nuclear segmentation mask, and the cytoplasmic intensities were extracted using a nucleus-subtracted whole-cell segmentation mask. A pixel threshold was used to remove low intensity background pixels from the calculation. The CN ratio was calculated as the average cytoplasmic intensity divided by the total sum of the average cytoplasmic and average nuclear intensity, per segmented cell. Mean values were used instead of the sum to minimise the impact of background pixels from cells with inaccuracies in segmentation or slight mismatch in nuclear and whole-cell segmentation. CN ratios were only calculated if the total sum of mRuby2FP pixel intensities from both nuclear and cytoplasmic regions exceeded a defined region threshold, thus excluding cells with spurious ratios due to noise or hot pixels.

CN ratio = average cytoplasmic mRuby2FP intensity / (average cytoplasmic + average nuclear mRuby2FP intensity)

In addition to the biosensor values, several other metrics relating to nuclear morphology and signal intensity were calculated, using the ‘regionprops’ function in MATLAB. These included: nuclear area, perimeter, aspect ratio, eccentricity, major axis length, minor axis length, equivalent diameter, std and mean fluorescent intensity per channel measured, and cell centroid co-ordinates. All metrics were combined into a single data frame and extracted as CSV files to allow flexible use in other analysis software.

## Dry mass quantification
For quantification of average cellular dry mass per cell, we used pDPC images and pDPC-derived segmentation in a Python-based script in [/drymass_tracking](drymass_tracking). 

Segmentation masks were used to define single cells and background subtracted phase values were summed per cell. The volume to mass coefficient alpha (0.19 μm³/pg) derived from literature [[Aknoun, S., et al]](https://doi.org/10.1117/1.JBO.20.12.126009) was required for the conversion of the phase shift to dry mass (pg). First, a dry mass ratio was established using the pixel-size and the volume-to-mass coefficient. 

Dry mass ratio (pg / (px^2  .μm)) = (0.69μm/px)^2 / 0.19μm^3/pg

Then the pixel intensities (Pij) from the pDPC image within each segmented cell were scaled by the wavelength factor (λ0/2π) to generate the optical path difference (OPD). 

OPD_ij = (λ_0/2π) × P_ij

Finally, the sum of the OPD values across all non-zero pixels within the segmented cell was multiplied by the dry mass ratio, generating total dry mass values p.er cell.

Dry mass per cell (pg) = ∑_(i,j where OPD_ij≠0) OPD_ij × dry mass ratio 

## Single cell tracking
Single-cell tracking was performing using the [[TrackMate]](https://doi.org/10.1101/2021.09.03.458852) plugin in Fiji on pDPC-derived segmentation using the scripts in [/trackmate_scripts](trackmate_scripts). 

Segmented cells were detected using the ‘Label Image Detector’ and linked across frames using the ‘Sparse Linear Assignment Problem (LAP) Tracker’ with a maximum linking distance of 20 pixels and a maximum frame gap of 1. For long time-lapse data, tracks were filtered using a defined minimum object area and minimum track duration filter to exclude spurious detections and short-lived artefacts. Cell morphology metrics were extracted using the object morphology toolbox. These included: whole cell area, perimeter, radius, circularity, solidity, ellipse long and short axis, ellipse aspect ratio, shape index, mean, minimum, maximum, and std fluorescence intensity per channel measured, and cell centroid co-ordinates. Resulting track data were exported as both XML and CSV files.

## Data integration
As pDPC-derived whole-cell segmentation was used to generate both the dry mass CSV files and TrackMate tracking CSV files per FOV, dry mass results were matched frame-by-frame to the tracked cell centroids by using the shared segmentation labels, within the drymass_tracking script. 

Data integration and segmentation matching was performed using the script in [/data_integration](data_integration).

Within this script, CSV files from individual FOVs were concatenated into a single dataset (‘drymALL’). Similarly, individual biosensor quantification CSV files were concatenated into a single dataset (‘nucpropALL’). Dry mass and biosensor data frames were linked by matching each cells centroid co-ordinates within the same experiment, FOV, and frame using a distance threshold of 10 pixels. If multiple nuclei matched to one whole-cell object, all metrics were averaged to accounted for multinuclear cells. The final merged data frame contained integrated nuclear FRET ratios, CN ratios, dry mass levels, nuclear and whole-cell morphology metrics, and track details for each cell. These dataframes were then used to plot graphs generated for the figures in the manuscript.

## Further analysis and plotting
Further analysis and plotting of graphs presented in the the manuscript was performed using the scripts in [/furtheranalysis_plotting](furtheranalysis_plotting).
