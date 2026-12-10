#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# FAST T1-ONLY BRAINSTEM WHITE MATTER SEGMENTATION
#
# Target:
#   Complete brainstem WM
#
# Input:
#   7T T1
#
# Atlas:
#   Brainstem Navigator v1.0
#
# Registration:
#   FSL FLIRT 12-DOF affine
#   Subject T1 -> MNI152 1mm
#
# Brainstem localization:
#   Brainstem Navigator MNI bounding box
#
# Brainstem segmentation:
#   SynthSeg on brainstem crop only
#
# WM:
#   FSL FAST pve_2
#
# NO:
#   FreeSurfer recon-all
#   ANTs SyN
#   IIT FA/T2 registration
#   IC segmentation
#   nuclei segmentation
#
# ============================================================


# ============================================================
# USER PATHS
# ============================================================

T1=""
NAV=""
OUT=""
usage(){ echo "Usage: $0 --t1 <T1.nii[.gz]> --navigator-dir <BrainstemNavigator_dir> --out-dir <output_dir>"; }
while [[ $# -gt 0 ]]; do
  case "$1" in
    --t1) T1="${2:?Missing --t1 value}"; shift 2 ;;
    --navigator-dir) NAV="${2:?Missing --navigator-dir value}"; shift 2 ;;
    --out-dir) OUT="${2:?Missing --out-dir value}"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done
[[ -n "$T1" && -n "$NAV" && -n "$OUT" ]] || { usage >&2; exit 2; }
[[ -f "$T1" ]] || { echo "T1 image not found: $T1" >&2; exit 1; }
[[ -d "$NAV" ]] || { echo "Brainstem Navigator directory not found: $NAV" >&2; exit 1; }
mkdir -p "$OUT"
T1="$(realpath "$T1")"; NAV="$(realpath "$NAV")"; OUT="$(realpath "$OUT")"


# ============================================================
# SOFTWARE
# ============================================================

# Optional cluster module loading: set LOAD_MODULES=1 in an environment with Lmod/Environment Modules.
if [[ "${LOAD_MODULES:-0}" == "1" ]]; then
  command -v module >/dev/null 2>&1 || { echo "module command unavailable" >&2; exit 1; }
  module load "fsl/${FSL_VERSION:-6.0.7.22}"
  module load "freesurfer/${FREESURFER_VERSION:-8.2.0}"
  module load "ants/${ANTS_VERSION:-2.6.5}"
fi

export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=2


# ============================================================
# CHECK SOFTWARE
# ============================================================

echo ""
echo "============================================================"
echo "SOFTWARE"
echo "============================================================"

echo "FSL:"
which flirt
which fslmaths
which fslstats
which fast

echo ""
echo "FreeSurfer:"
which mri_synthseg

echo ""
echo "ANTs:"
which N4BiasFieldCorrection


# ============================================================
# CHECK INPUT
# ============================================================

echo ""
echo "============================================================"
echo "INPUT CHECK"
echo "============================================================"

if [ ! -f "$T1" ]; then
    echo "ERROR: T1 not found:"
    echo "$T1"
    exit 1
fi

if [ ! -d "$NAV" ]; then
    echo "ERROR: Brainstem Navigator not found:"
    echo "$NAV"
    exit 1
fi


# ============================================================
# MNI TEMPLATE
# ============================================================

MNI="$FSLDIR/data/standard/MNI152_T1_1mm.nii.gz"

if [ ! -f "$MNI" ]; then
    echo "ERROR: MNI template not found:"
    echo "$MNI"
    exit 1
fi

echo ""
echo "MNI template:"
echo "$MNI"


# ============================================================
# BRAINSTEM NAVIGATOR BOUNDING BOX
# ============================================================

BOX="$NAV/Documentation/Tutorial/box_aroundbrainstem_inMNIspace.nii.gz"

if [ ! -f "$BOX" ]; then
    echo "ERROR: Navigator brainstem bounding box not found:"
    echo "$BOX"
    exit 1
fi

echo ""
echo "Navigator brainstem box:"
echo "$BOX"


# ============================================================
# OUTPUT DIRECTORIES
# ============================================================

PREP="$OUT/01_preprocessing"
REG="$OUT/02_registration"
BS="$OUT/03_brainstem"
TISSUE="$OUT/04_tissue"
FINAL="$OUT/05_final"
QC="$OUT/06_QC"

mkdir -p "$PREP"
mkdir -p "$REG"
mkdir -p "$BS"
mkdir -p "$TISSUE"
mkdir -p "$FINAL"
mkdir -p "$QC"


# ============================================================
# STEP 1
# REORIENT
# ============================================================

echo ""
echo "============================================================"
echo "STEP 1: Reorient T1"
echo "============================================================"

T1_R="$PREP/T1_reoriented.nii.gz"

fslreorient2std \
    "$T1" \
    "$T1_R"


# ============================================================
# STEP 2
# N4 BIAS CORRECTION
# ============================================================

echo ""
echo "============================================================"
echo "STEP 2: N4 bias correction"
echo "============================================================"

T1_N4="$PREP/T1_N4.nii.gz"

N4BiasFieldCorrection \
    -d 3 \
    -i "$T1_R" \
    -o "$T1_N4"


# ============================================================
# STEP 3
# RESAMPLE TO 1 MM
# ============================================================

echo ""
echo "============================================================"
echo "STEP 3: Resample T1 to 1 mm"
echo "============================================================"

T1_1MM="$PREP/T1_1mm.nii.gz"

flirt \
    -in "$T1_N4" \
    -ref "$T1_N4" \
    -applyisoxfm 1 \
    -interp spline \
    -out "$T1_1MM"


# ============================================================
# STEP 4
# AFFINE T1 -> MNI
#
# 12 DOF
# Fast and sufficient for positioning the brainstem box.
# ============================================================

echo ""
echo "============================================================"
echo "STEP 4: T1 -> MNI affine registration"
echo "============================================================"

T1_MNI="$REG/T1_in_MNI.nii.gz"
T1_TO_MNI="$REG/T1_to_MNI.mat"

flirt \
    -in "$T1_1MM" \
    -ref "$MNI" \
    -omat "$T1_TO_MNI" \
    -out "$T1_MNI" \
    -dof 12 \
    -cost corratio \
    -searchrx -90 90 \
    -searchry -90 90 \
    -searchrz -90 90 \
    -interp trilinear


# ============================================================
# STEP 5
# INVERT TRANSFORM
#
# MNI -> native T1
# ============================================================

echo ""
echo "============================================================"
echo "STEP 5: Invert registration"
echo "============================================================"

MNI_TO_T1="$REG/MNI_to_T1.mat"

convert_xfm \
    -omat "$MNI_TO_T1" \
    -inverse "$T1_TO_MNI"


# ============================================================
# STEP 6
# TRANSFORM NAVIGATOR BRAINSTEM BOX
# MNI -> NATIVE
# ============================================================

echo ""
echo "============================================================"
echo "STEP 6: Navigator brainstem box -> native T1"
echo "============================================================"

BOX_NATIVE="$BS/brainstem_box_native.nii.gz"

flirt \
    -in "$BOX" \
    -ref "$T1_1MM" \
    -applyxfm \
    -init "$MNI_TO_T1" \
    -interp nearestneighbour \
    -out "$BOX_NATIVE"

fslmaths \
    "$BOX_NATIVE" \
    -bin \
    "$BOX_NATIVE"


# ============================================================
# STEP 7
# GET NATIVE BRAINSTEM BOUNDING BOX
# ============================================================

echo ""
echo "============================================================"
echo "STEP 7: Find brainstem crop"
echo "============================================================"

read -r X0 XS Y0 YS Z0 ZS <<< "$(fslstats "$BOX_NATIVE" -w)"
if [[ -z "${X0:-}" || "$XS" -le 0 || "$YS" -le 0 || "$ZS" -le 0 ]]; then
    echo "ERROR: Brainstem Navigator box is empty after transformation." >&2
    exit 1
fi

echo ""
echo "Native brainstem bounding box:"
echo "X: $X0 $XS"
echo "Y: $Y0 $YS"
echo "Z: $Z0 $ZS"

# ============================================================
# ADD PADDING AND CLIP TO IMAGE BOUNDS
# ============================================================

PAD="${BRAINSTEM_CROP_PADDING_VOXELS:-10}"
[[ "$PAD" =~ ^[0-9]+$ ]] || { echo "Padding must be a non-negative integer." >&2; exit 2; }

NX=$(fslval "$T1_1MM" dim1)
NY=$(fslval "$T1_1MM" dim2)
NZ=$(fslval "$T1_1MM" dim3)

X1=$((X0 + XS)); Y1=$((Y0 + YS)); Z1=$((Z0 + ZS))
X0=$((X0 - PAD)); Y0=$((Y0 - PAD)); Z0=$((Z0 - PAD))
X1=$((X1 + PAD)); Y1=$((Y1 + PAD)); Z1=$((Z1 + PAD))

(( X0 < 0 )) && X0=0
(( Y0 < 0 )) && Y0=0
(( Z0 < 0 )) && Z0=0
(( X1 > NX )) && X1=$NX
(( Y1 > NY )) && Y1=$NY
(( Z1 > NZ )) && Z1=$NZ

XS=$((X1 - X0)); YS=$((Y1 - Y0)); ZS=$((Z1 - Z0))
(( XS > 0 && YS > 0 && ZS > 0 )) || { echo "ERROR: Clipped brainstem crop has zero size." >&2; exit 1; }

echo "Clipped crop: start=($X0,$Y0,$Z0), size=($XS,$YS,$ZS)"


# ============================================================
# STEP 8
# CROP T1
# ============================================================

echo ""
echo "============================================================"
echo "STEP 8: Crop T1 around brainstem"
echo "============================================================"

T1_BS="$BS/T1_brainstem_crop.nii.gz"

fslroi \
    "$T1_1MM" \
    "$T1_BS" \
    "$X0" "$XS" \
    "$Y0" "$YS" \
    "$Z0" "$ZS"


# ============================================================
# STEP 9
# SYNTHSEG ONLY ON BRAINSTEM CROP
# ============================================================

echo ""
echo "============================================================"
echo "STEP 9: SynthSeg brainstem crop"
echo "============================================================"

SYNTHSEG="$BS/brainstem_synthseg.nii.gz"

mri_synthseg \
    --i "$T1_BS" \
    --o "$SYNTHSEG" \
    --cpu \
    --threads 2


# ============================================================
# STEP 10
# EXTRACT FREE SURFER BRAIN-STEM LABEL
#
# FreeSurfer LUT:
#
# 16 = Brain-Stem
#
# ============================================================

echo ""
echo "============================================================"
echo "STEP 10: Extract whole brainstem"
echo "============================================================"

BS_CROP="$BS/brainstem_mask_crop.nii.gz"

fslmaths \
    "$SYNTHSEG" \
    -thr 16 \
    -uthr 16 \
    -bin \
    "$BS_CROP"


# ============================================================
# STEP 11
# RESTORE BRAINSTEM MASK TO FULL 1-MM T1
#
# IMPORTANT:
# The SynthSeg result is generated in the cropped image.
# fslroi uses:
#     start_index + size
#
# Therefore the crop mask must be EMBEDDED back into the
# original 172 x 218 x 255 T1 grid at X0/Y0/Z0.
#
# Do NOT use an identity FLIRT transform here: that loses the
# crop offset and produces a correctly shaped but misplaced mask.
# ============================================================

echo ""
echo "============================================================"
echo "STEP 11: Restore brainstem mask with exact crop coordinates"
echo "============================================================"

BS_MASK="$FINAL/brainstem_mask_corrected.nii.gz"

# Save the crop coordinates used by fslroi.
cat > "$BS/crop_coordinates.txt" <<EOF
X0=$X0
XS=$XS
Y0=$Y0
YS=$YS
Z0=$Z0
ZS=$ZS
EOF

echo "Crop coordinates:"
cat "$BS/crop_coordinates.txt"

python - <<PY
import nibabel as nib
import numpy as np

full_file = "$T1_1MM"
crop_file = "$BS_CROP"
out_file = "$BS_MASK"

x0, xs = $X0, $XS
y0, ys = $Y0, $YS
z0, zs = $Z0, $ZS

full = nib.load(full_file)
crop = nib.load(crop_file)

full_data = np.zeros(full.shape, dtype=np.uint8)
crop_data = crop.get_fdata()

print("Full T1 shape:", full.shape)
print("Crop shape:", crop_data.shape)
print("Expected crop:", (xs, ys, zs))

if crop_data.shape != (xs, ys, zs):
    raise RuntimeError(
        "Crop dimension mismatch: "
        f"actual {crop_data.shape}, expected {(xs, ys, zs)}"
    )

# Place the SynthSeg brainstem mask back at the exact voxel
# coordinates used by fslroi.
full_data[
    x0:x0+xs,
    y0:y0+ys,
    z0:z0+zs
] = (crop_data > 0).astype(np.uint8)

img = nib.Nifti1Image(
    full_data,
    full.affine,
    full.header
)
img.set_data_dtype(np.uint8)
nib.save(img, out_file)

print("Saved:", out_file)
print("Brainstem voxels:", int(full_data.sum()))
PY

# Sanity checks
echo ""
echo "Corrected brainstem mask:"
fslstats "$BS_MASK" -V
fslstats "$BS_MASK" -C


# ============================================================
# STEP 12

# FAST TISSUE SEGMENTATION
# ============================================================

echo ""
echo "============================================================"
echo "STEP 12: FAST tissue segmentation"
echo "============================================================"

T1_BRAIN="$TISSUE/T1_brain.nii.gz"
BRAIN_MASK="$TISSUE/brain_mask.nii.gz"

mri_synthstrip \
    -i "$T1_1MM" \
    -o "$T1_BRAIN" \
    -m "$BRAIN_MASK" \
    -t 1


FASTPREFIX="$TISSUE/T1_fast"

fast \
    -t 1 \
    -n 3 \
    -B \
    -o "$FASTPREFIX" \
    "$T1_BRAIN"


# ============================================================
# STEP 13
# WM PVE
# ============================================================

echo ""
echo "============================================================"
echo "STEP 13: Brainstem WM probability"
echo "============================================================"

WM_PVE="${FASTPREFIX}_pve_2.nii.gz"

BS_WM="$FINAL/brainstem_WM_probability_corrected.nii.gz"

fslmaths \
    "$WM_PVE" \
    -mas "$BS_MASK" \
    "$BS_WM"


# ============================================================
# STEP 14
# BINARY MASKS
# ============================================================

echo ""
echo "============================================================"
echo "STEP 14: WM masks"
echo "============================================================"

fslmaths \
    "$BS_WM" \
    -thr 0.30 \
    -bin \
    "$FINAL/brainstem_WM_30_corrected.nii.gz"

fslmaths \
    "$BS_WM" \
    -thr 0.50 \
    -bin \
    "$FINAL/brainstem_WM_50_corrected.nii.gz"

fslmaths \
    "$BS_WM" \
    -thr 0.70 \
    -bin \
    "$FINAL/brainstem_WM_70_corrected.nii.gz"


# ============================================================
# STEP 15
# VOLUMES
# ============================================================

echo ""
echo "============================================================"
echo "STEP 15: Volumes"
echo "============================================================"

{

echo "Whole brainstem:"
fslstats "$BS_MASK" -V

echo ""
echo "Brainstem WM >= 30%:"
fslstats "$FINAL/brainstem_WM_30_corrected.nii.gz" -V

echo ""
echo "Brainstem WM >= 50%:"
fslstats "$FINAL/brainstem_WM_50_corrected.nii.gz" -V

echo ""
echo "Brainstem WM >= 70%:"
fslstats "$FINAL/brainstem_WM_70_corrected.nii.gz" -V

} | tee "$QC/volumes.txt"


# ============================================================
# STEP 16
# OVERLAP QC
# ============================================================

echo ""
echo "============================================================"
echo "STEP 16: Brainstem/WM overlap QC"
echo "============================================================"

echo "Nonzero WM probability inside brainstem:"
fslstats "$WM_PVE" -k "$BS_MASK" -V

echo ""
echo "Mean WM probability inside brainstem:"
fslstats "$WM_PVE" -k "$BS_MASK" -M


# ============================================================
# STEP 17
# QC
# ============================================================

cat > "$QC/view_QC.sh" <<EOF
#!/usr/bin/env bash

fsleyes \
"$T1_1MM" \
"$BS_MASK" \
"$BS_WM" \
"$FINAL/brainstem_WM_50_corrected.nii.gz"
EOF

chmod +x "$QC/view_QC.sh"


# ============================================================
# OPTIONAL FINAL STEP: RETURN MASKS TO NATIVE T1 GRID
#
# The segmentation is performed at 1 mm for speed.
# These outputs are resampled onto the original reoriented/N4
# T1 grid using nearest-neighbour interpolation.
#
# They are NOT additional registration steps.
# ============================================================

echo ""
echo "============================================================"
echo "STEP 18: Return masks to native T1 grid"
echo "============================================================"

NATIVE_T1="$T1_N4"

NATIVE_BS="$FINAL/brainstem_mask_native.nii.gz"
NATIVE_WM_PROB="$FINAL/brainstem_WM_probability_native.nii.gz"
NATIVE_WM50="$FINAL/brainstem_WM_50_native.nii.gz"

# Use the 1-mm image as the source and the native T1 as the reference.
# FLIRT uses the NIfTI physical geometry (qform/sform) for this identity
# resampling; nearest-neighbour is used for masks.
flirt \
    -in "$BS_MASK" \
    -ref "$NATIVE_T1" \
    -applyxfm \
    -usesqform \
    -interp nearestneighbour \
    -out "$NATIVE_BS"

flirt \
    -in "$BS_WM" \
    -ref "$NATIVE_T1" \
    -applyxfm \
    -usesqform \
    -interp trilinear \
    -out "$NATIVE_WM_PROB"

flirt \
    -in "$FINAL/brainstem_WM_50_corrected.nii.gz" \
    -ref "$NATIVE_T1" \
    -applyxfm \
    -usesqform \
    -interp nearestneighbour \
    -out "$NATIVE_WM50"

fslmaths "$NATIVE_BS" -bin "$NATIVE_BS"
fslmaths "$NATIVE_WM50" -bin "$NATIVE_WM50"

echo ""
echo "Native brainstem:"
echo "$NATIVE_BS"

echo ""
echo "Native WM probability:"
echo "$NATIVE_WM_PROB"

echo ""
echo "Native WM 50%:"
echo "$NATIVE_WM50"


# ============================================================
# COMPLETE
# ============================================================

echo ""
echo "============================================================"
echo "PIPELINE COMPLETE"
echo "============================================================"

echo ""
echo "Whole brainstem (coordinate-corrected):"
echo "$BS_MASK"

echo ""
echo "Brainstem WM probability (coordinate-corrected):"
echo "$BS_WM"

echo ""
echo "WM 30%:"
echo "$FINAL/brainstem_WM_30_corrected.nii.gz"

echo ""
echo "WM 50%:"
echo "$FINAL/brainstem_WM_50_corrected.nii.gz"

echo ""
echo "WM 70%:"
echo "$FINAL/brainstem_WM_70_corrected.nii.gz"

echo ""
echo "QC:"
echo "$QC/view_QC.sh"

echo ""
echo "============================================================"