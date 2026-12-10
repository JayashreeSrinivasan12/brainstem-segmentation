# Brainstem segmentation scripts

Research scripts for brainstem white-matter estimation and a single-subject, Lambert-inspired custom tissue-probability workflow.

## General principles

- Image paths are supplied at runtime; subject-specific scan names and personal storage paths are not embedded.
- Outputs are written to the directory supplied with `--out-dir`.
- Participant images, masks, atlas files, model weights, and software binaries are not included.
- Brainstem Navigator, SPM, FreeSurfer, FSL, and ANTs are external dependencies. Obtain and configure them separately according to their licences and installation instructions.
- These are research workflows, not clinically validated software. Perform visual QC and anatomical validation before interpreting results.

## T1-only brainstem white-matter pipeline

Script: `scripts/white_matter/brainstem_WM_T1_only_final_corrected.sh`

```bash
bash scripts/white_matter/brainstem_WM_T1_only_final_corrected.sh \
  --t1 /path/to/first_T1_echo.nii.gz \
  --navigator-dir /path/to/BrainstemNavigator \
  --out-dir /path/to/output
```

Requires FSL, ANTs N4, FreeSurfer SynthSeg/SynthStrip, and the Brainstem Navigator bounding-box resource. For multi-echo data, explicitly pass the intended T1 echo; the script does not select one automatically.

Optional cluster module loading: set `LOAD_MODULES=1`. Module versions can be configured using `FSL_VERSION`, `FREESURFER_VERSION`, and `ANTS_VERSION`.

## Gaussian mixture and custom TPM workflows

- `scripts/gaussian_tpm/brainstem_lambert_customTPM_SPM12.sh`: MATLAB/SPM12-based workflow.
- `scripts/gaussian_tpm/brainstem_lambert_neurodesk_final_v2.sh`: Neurodesk standalone SPM12 workflow with configurable launcher and MATLAB Runtime paths.

Both require T1, MTsat, PD, R1, and R2* images plus an output directory. The launcher-specific variant also requires the SPM12 launcher and MATLAB Runtime.

These scripts implement a **single-subject, Lambert-inspired adaptation**, not the original population-shared mmMoG/TPM method. GMM component-to-anatomy mapping is manual and requires independent review; component numbers do not intrinsically identify PAG, reticular grey matter, or white matter.

## Archived scripts

An earlier IIT-labelled fast script is preserved under `archive/legacy/` for traceability. It is disabled by default because its crop-to-full-volume restoration uses an identity FLIRT transform and is not reliable. Do not use it for analysis; use the corrected T1-only pipeline instead.

## Dependencies

Typical dependencies include:

- FSL (FLIRT, FAST, FSL maths utilities)
- ANTs (N4BiasFieldCorrection)
- FreeSurfer (SynthSeg and SynthStrip)
- Python 3 with nibabel, numpy, scipy, and scikit-learn
- SPM12 and MATLAB, or a compatible Neurodesk SPM12 standalone image and MATLAB Runtime

Use the Python environment configured for the neuroimaging workflow; application and system Python environments may differ.

## Validation status

These are collected research workflows, not turnkey or clinically validated software. Validate image geometry, registration, masks, tissue maps, and output alignment for each dataset and software environment.