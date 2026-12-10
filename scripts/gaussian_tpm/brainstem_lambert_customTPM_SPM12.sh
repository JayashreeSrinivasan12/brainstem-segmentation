#!/usr/bin/env bash
set -Eeuo pipefail

# =====================================================================
# SINGLE-SUBJECT BRAINSTEM PIPELINE
#
# PASS 1: SPM12 standard TPM segmentation of T1 (baseline GM/WM/CSF)
# PASS 2: SynthStrip + SynthSeg brainstem label 16
# PASS 3: Brainstem + surrounding shell MTsat/PD Gaussian mixture
# PASS 4: Manually map four Gaussian components to four brainstem
#         tissue classes; merge the remaining two into non-brainstem
# PASS 5: Build a five-volume custom TPM and run SPM12 New Segment
#         using MTsat + PD as two channels.
#
# Scientific scope:
# Single-subject, Lambert-inspired implementation. It is NOT the
# original population-shared mmMoG/TPM estimation.
# Component-to-anatomy mapping is deliberately manual; a GMM does not
# know which component is PAG, reticular GM, GM or WM.
# =====================================================================

BASE="/data/MyDrive/brainstem_Harvard"
INPUT="${BASE}/input"
SUBJECTS="${BASE}/freesurfer_subjects/brainstem01"
MRI="${SUBJECTS}/mri"
STATS="${SUBJECTS}/stats"
OUT="${BASE}/Lambert_SPM_pipeline"

T1="${INPUT}/MppcaDenoised_sM701013-095926-00001-00288-1_RFSC_T1w_WLS1fit_TEzero.nii"
MT="${INPUT}/MppcaDenoised_sM701013-095926-00001-00288-1_RFSC_MTsat.nii"
PD="${INPUT}/MppcaDenoised_sM701013-095926-00001-00288-1_RFSC_PD.nii"
R1="${INPUT}/MppcaDenoised_sM701013-095926-00001-00288-1_RFSC_R1.nii"
R2S="${INPUT}/MppcaDenoised_sM701013-095926-00001-00288-1_RFSC_R2s_WLS1.nii"

# Set SPM_DIR to your actual SPM12 installation, e.g.:
# export SPM_DIR=/path/to/spm12
SPM_DIR="${SPM_DIR:-}"

# Set MATLAB_CMD if MATLAB is not on PATH.
MATLAB_CMD="${MATLAB_CMD:-matlab}"

mkdir -p "$MRI" "$STATS" "$OUT"/{01_baseline_spm,02_brainstem,03_gaussian,04_custom_tpm,05_custom_spm,logs}

LOG="${OUT}/logs/pipeline.log"
exec > >(tee -a "$LOG") 2>&1

die() { echo "ERROR: $*" >&2; exit 1; }
need_file() { [[ -f "$1" ]] || die "File not found: $1"; }
need_cmd() { command -v "$1" >/dev/null 2>&1 || die "Command not found: $1"; }

echo "================================================================="
echo "BRAINSTEM GAUSSIAN CUSTOM TPM + SPM12 PIPELINE"
date
echo "================================================================="

for f in "$T1" "$MT" "$PD" "$R1" "$R2S"; do need_file "$f"; done
for c in python mri_synthstrip mri_synthseg mri_binarize; do need_cmd "$c"; done

[[ -n "$SPM_DIR" ]] || die "Set SPM_DIR to your SPM12 installation before running."
[[ -d "$SPM_DIR" ]] || die "SPM_DIR does not exist: $SPM_DIR"
need_cmd "$MATLAB_CMD"

# Python dependencies.
python - <<'PY'
import nibabel, numpy, scipy, sklearn
print("Python dependencies available:",
      "nibabel", nibabel.__version__,
      "numpy", numpy.__version__,
      "scipy", scipy.__version__,
      "scikit-learn", sklearn.__version__)
PY

# ---------------------------------------------------------------------
# Create MATLAB batch: PASS 1 baseline SPM segmentation of T1 using
# standard SPM TPMs. This is a whole-head/brain tissue baseline, not a
# brainstem-specific anatomical classification.
# ---------------------------------------------------------------------

cat > "${OUT}/run_spm_baseline.m" <<'MAT'
function run_spm_baseline(T1, OUTDIR, SPMDIR)
addpath(genpath(SPMDIR));
spm('defaults','fmri');
spm_jobman('initcfg');
spm('Dir', SPMDIR);

% SPM writes tissue outputs beside the input image. Work on a copy
% inside OUTDIR so original MRI files remain untouched.
[~,bn,ex] = fileparts(T1);
localT1 = fullfile(OUTDIR,[bn ex]);
if ~exist(localT1,'file'), copyfile(T1,localT1); end

tpm = fullfile(SPMDIR,'tpm','TPM.nii');
if ~exist(tpm,'file'), error('Standard SPM TPM not found: %s',tpm); end

matlabbatch = {};
matlabbatch{1}.spm.spatial.preproc.channel.vols = {[localT1 ',1']};
matlabbatch{1}.spm.spatial.preproc.channel.biasreg = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm = 60;
matlabbatch{1}.spm.spatial.preproc.channel.write = [0 1];

ngaus = [1 1 2 3 4 2];
for k = 1:6
    matlabbatch{1}.spm.spatial.preproc.tissue(k).tpm = ...
        {sprintf('%s,%d',tpm,k)};
    matlabbatch{1}.spm.spatial.preproc.tissue(k).ngaus = ngaus(k);
    matlabbatch{1}.spm.spatial.preproc.tissue(k).native = [1 0];
    matlabbatch{1}.spm.spatial.preproc.tissue(k).warped = [0 0];
end

matlabbatch{1}.spm.spatial.preproc.warp.mrf = 1;
matlabbatch{1}.spm.spatial.preproc.warp.cleanup = 1;
matlabbatch{1}.spm.spatial.preproc.warp.reg = [0 0.001 0.5 0.05 0.2];
matlabbatch{1}.spm.spatial.preproc.warp.affreg = 'mni';
matlabbatch{1}.spm.spatial.preproc.warp.fwhm = 0;
matlabbatch{1}.spm.spatial.preproc.warp.samp = 3;
matlabbatch{1}.spm.spatial.preproc.warp.write = [1 1];

old = pwd;
cleanup = onCleanup(@() cd(old));
cd(OUTDIR);
spm_jobman('run',matlabbatch);
fprintf('Baseline SPM segmentation complete.\n');
end
MAT

# ---------------------------------------------------------------------
# Create MATLAB batch: PASS 5 custom TPM segmentation.
# Custom TPM is subject-space; use same-space MTsat/PD inputs. The
# deformation regularisation is made strong and warped outputs disabled.
# Native tissue outputs are requested.
# ---------------------------------------------------------------------

cat > "${OUT}/run_spm_custom.m" <<'MAT'
function run_spm_custom(MT, PD, TPM, OUTDIR, SPMDIR)
addpath(genpath(SPMDIR));
spm('defaults','fmri');
spm_jobman('initcfg');
spm('Dir', SPMDIR);

if ~exist(TPM,'file'), error('Custom TPM not found: %s',TPM); end

% Copy quantitative channels into OUTDIR so SPM outputs are contained
% in the custom segmentation results folder.
[~,mtbn,mtex] = fileparts(MT);
[~,pdbn,pdex] = fileparts(PD);
localMT = fullfile(OUTDIR,[mtbn mtex]);
localPD = fullfile(OUTDIR,[pdbn pdex]);
if ~exist(localMT,'file'), copyfile(MT,localMT); end
if ~exist(localPD,'file'), copyfile(PD,localPD); end

matlabbatch = {};
% Two quantitative MRI channels, matching the Lambert MT/PD strategy.
matlabbatch{1}.spm.spatial.preproc.channel(1).vols = {[localMT ',1']};
matlabbatch{1}.spm.spatial.preproc.channel(1).biasreg = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel(1).biasfwhm = 60;
matlabbatch{1}.spm.spatial.preproc.channel(1).write = [0 0];

matlabbatch{1}.spm.spatial.preproc.channel(2).vols = {[localPD ',1']};
matlabbatch{1}.spm.spatial.preproc.channel(2).biasreg = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel(2).biasfwhm = 60;
matlabbatch{1}.spm.spatial.preproc.channel(2).write = [0 0];

% Five classes: brainstem GM, reticulated GM, PAG, brainstem WM,
% and non-brainstem. Gaussian counts follow the paper's SPM step:
% 2, 2, 1, 2, 8.
ngaus = [2 2 1 2 8];
for k = 1:5
    matlabbatch{1}.spm.spatial.preproc.tissue(k).tpm = ...
        {sprintf('%s,%d',TPM,k)};
    matlabbatch{1}.spm.spatial.preproc.tissue(k).ngaus = ngaus(k);
    matlabbatch{1}.spm.spatial.preproc.tissue(k).native = [1 0];
    matlabbatch{1}.spm.spatial.preproc.tissue(k).warped = [0 0];
end

matlabbatch{1}.spm.spatial.preproc.warp.mrf = 1;
matlabbatch{1}.spm.spatial.preproc.warp.cleanup = 0;
% Priors are already in this subject's image space. Keep deformation
% regularisation strong and do not request normalised tissue outputs.
matlabbatch{1}.spm.spatial.preproc.warp.reg = [4 2 1 0.5 0.2];
matlabbatch{1}.spm.spatial.preproc.warp.affreg = 'none';
matlabbatch{1}.spm.spatial.preproc.warp.fwhm = 0;
matlabbatch{1}.spm.spatial.preproc.warp.samp = 3;
matlabbatch{1}.spm.spatial.preproc.warp.write = [0 0];

old = pwd;
cleanup = onCleanup(@() cd(OUTDIR));
cd(OUTDIR);
spm_jobman('run',matlabbatch);
fprintf('Custom brainstem TPM SPM segmentation complete.\n');
end
MAT

# ---------------------------------------------------------------------
# PASS 1: baseline SPM segmentation on T1.
# ---------------------------------------------------------------------

echo
echo "[PASS 1] Baseline tissue estimation with standard SPM TPMs"
BASELINE_DIR="${OUT}/01_baseline_spm"
MATLAB_LOG="${OUT}/logs/spm_baseline.log"

"$MATLAB_CMD" -batch "addpath('${OUT}'); run_spm_baseline('${T1}','${BASELINE_DIR}','${SPM_DIR}')" \
    2>&1 | tee "$MATLAB_LOG"

# SPM native tissue outputs are c1/c2/c3 + T1 basename in output dir.
# Locate them and pass to Python for component overlap diagnostics.
export BASELINE_DIR T1 MT PD R1 R2S OUT MRI STATS

# ---------------------------------------------------------------------
# PASS 2: SynthStrip + SynthSeg label 16.
# ---------------------------------------------------------------------

echo
echo "[PASS 2] SynthStrip and SynthSeg brainstem extraction"

mri_synthstrip -i "$T1" \
    -o "${MRI}/T1w_stripped.mgz" \
    -m "${MRI}/brain_mask.mgz"

mri_synthseg \
    --i "$T1" \
    --o "${MRI}/aseg.mgz" \
    --vol "${STATS}/synthseg.vol.csv" \
    --threads 1 \
    --cpu \
    --fast

mri_binarize \
    --i "${MRI}/aseg.mgz" \
    --match 16 \
    --o "${MRI}/whole_brainstem.nii.gz"

# Convert mask to T1 NIfTI geometry and validate all input geometries.
export BRAINSTEM_MASK="${MRI}/whole_brainstem.nii.gz"

# ---------------------------------------------------------------------
# PASS 3: Gaussian mixture over brainstem plus a 4-mm surrounding shell.
# The shell gives the model a chance to represent edge/non-brainstem
# intensity distributions. The class-to-anatomy mapping remains manual.
# ---------------------------------------------------------------------

echo
echo "[PASS 3] Brainstem-restricted Gaussian modelling"

python - <<'PY'
import os, json, csv
from pathlib import Path
import nibabel as nib
import numpy as np
from scipy.ndimage import binary_dilation, distance_transform_edt
from sklearn.mixture import GaussianMixture
from sklearn.preprocessing import StandardScaler

out = Path(os.environ["OUT"])
gdir = out / "03_gaussian"
gdir.mkdir(parents=True, exist_ok=True)

paths = {
    "T1": os.environ["T1"],
    "MTsat": os.environ["MT"],
    "PD": os.environ["PD"],
    "R1": os.environ["R1"],
    "R2star": os.environ["R2S"],
    "mask": os.environ["BRAINSTEM_MASK"]
}
imgs = {k: nib.load(v) for k,v in paths.items()}
ref = imgs["T1"]
shape = ref.shape[:3]
aff = ref.affine
zooms = ref.header.get_zooms()[:3]

for name, im in imgs.items():
    if im.shape[:3] != shape:
        raise RuntimeError(f"{name}: shape {im.shape[:3]} != T1 {shape}")
    if not np.allclose(im.affine, aff, atol=1e-4):
        raise RuntimeError(f"{name}: affine does not match T1")

mask = np.asarray(imgs["mask"].dataobj) > 0
if mask.sum() < 100:
    raise RuntimeError("SynthSeg brainstem mask is empty or implausibly small.")

# 4-mm physical shell around the brainstem, to model boundary/
# non-brainstem signal as well as the internal brainstem.
sampling = tuple(float(x) for x in zooms)
dist_out = distance_transform_edt(~mask, sampling=sampling)
shell = (dist_out > 0) & (dist_out <= 4.0)
roi = mask | shell

data = {}
for name in ("MTsat","PD","R1","R2star"):
    data[name] = np.asarray(imgs[name].dataobj, dtype=np.float32)

# Primary Lambert-inspired feature set: MTsat + PD.
features = ["MTsat","PD"]
valid = roi.copy()
for name in features:
    valid &= np.isfinite(data[name])
    # Exclude exact-zero background only; do not apply tissue cutoffs.
    valid &= data[name] != 0

if valid.sum() < 200:
    raise RuntimeError(f"Only {valid.sum()} valid voxels in brainstem+shell ROI.")

X = np.column_stack([data[n][valid] for n in features])
scaler = StandardScaler()
Xz = scaler.fit_transform(X)

gmm = GaussianMixture(
    n_components=6, covariance_type="full",
    max_iter=1000, tol=1e-5, reg_covar=1e-5,
    n_init=40, init_params="kmeans", random_state=42
)
gmm.fit(Xz)
post = gmm.predict_proba(Xz)
hard = post.argmax(axis=1) + 1

# Save posterior maps in full T1 geometry. These maps cover the
# brainstem plus the 4-mm shell; custom TPM construction later
# restricts brainstem classes to the SynthSeg brainstem mask.
for k in range(6):
    vol = np.zeros(shape, np.float32)
    vol[valid] = post[:,k]
    nib.save(nib.Nifti1Image(vol,aff), gdir/f"component_{k+1}_posterior.nii.gz")

lab = np.zeros(shape,np.uint8)
lab[valid] = hard.astype(np.uint8)
nib.save(nib.Nifti1Image(lab,aff),gdir/"six_component_labels.nii.gz")

means = scaler.inverse_transform(gmm.means_)
cov_raw = []
D = np.diag(scaler.scale_)
for c in gmm.covariances_:
    cov_raw.append(D @ c @ D)

with open(gdir/"component_summary.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["component","weight","hard_voxels","mean_MTsat","mean_PD",
                "variance_MTsat","variance_PD","fraction_hard_labels_inside_brainstem"])
    for k in range(6):
        vox = (hard == k+1)
        inside = mask[valid]
        n_inside = int(np.sum(vox & inside))
        w.writerow([k+1,float(gmm.weights_[k]),int(vox.sum()),
                    float(means[k,0]),float(means[k,1]),
                    float(cov_raw[k][0,0]),float(cov_raw[k][1,1]),
                    n_inside/max(int(vox.sum()),1)])

# Baseline SPM tissue overlap, if c1/c2/c3 exist.
base_dir = Path(os.environ["BASELINE_DIR"])
t1stem = Path(paths["T1"]).name
stem = t1stem
# SPM strips the extension from the input basename.
for ext in (".nii.gz",".nii"):
    if stem.endswith(ext):
        stem = stem[:-len(ext)]
        break
base_files = [base_dir/f"c{i}{stem}.nii" for i in (1,2,3)]
if all(p.exists() for p in base_files):
    base = [np.asarray(nib.load(str(p)).dataobj,dtype=np.float32) for p in base_files]
    if all(x.shape == shape for x in base):
        with open(gdir/"baseline_spm_overlap.csv","w",newline="") as f:
            w=csv.writer(f)
            w.writerow(["component","SPM_GM_mean","SPM_WM_mean","SPM_CSF_mean"])
            for k in range(6):
                idx = valid & (lab == k+1) & mask
                vals = [float(np.nanmean(b[idx])) if idx.any() else float("nan") for b in base]
                w.writerow([k+1]+vals)
    else:
        print("WARNING: baseline SPM tissue maps have a different shape; overlap skipped.")
else:
    print("WARNING: baseline c1/c2/c3 maps not found at expected names; overlap skipped.")
    print("Inspect baseline output directory:",base_dir)

diagnostics = {
    "model":"single-subject six-component full-covariance GMM",
    "features":features,
    "n_brainstem_voxels":int(mask.sum()),
    "n_shell_voxels":int(shell.sum()),
    "n_fit_voxels":int(valid.sum()),
    "shell_width_mm":4.0,
    "converged":bool(gmm.converged_),
    "iterations":int(gmm.n_iter_),
    "average_log_likelihood":float(gmm.lower_bound_),
    "bic":float(gmm.bic(Xz)),
    "aic":float(gmm.aic(Xz)),
    "weights":gmm.weights_.tolist(),
    "standard_scaler_mean":scaler.mean_.tolist(),
    "standard_scaler_scale":scaler.scale_.tolist(),
    "note":"Component identities are not anatomical labels; inspect and assign manually."
}
(gdir/"diagnostics.json").write_text(json.dumps(diagnostics,indent=2))
(gdir/"gaussian_parameters.json").write_text(json.dumps({
    f"component_{k+1}":{"mean":means[k].tolist(),"covariance":cov_raw[k].tolist()}
    for k in range(6)},indent=2))

# Also report R1/R2* descriptive statistics in the brainstem mask.
with open(gdir/"extended_qmri_summary.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["map","valid_brainstem_voxels","mean","std","median","p02","p98"])
    for name in ("MTsat","PD","R1","R2star"):
        a=data[name][mask]
        a=a[np.isfinite(a) & (a!=0)]
        w.writerow([name,len(a),float(np.mean(a)),float(np.std(a)),
                    float(np.median(a)),float(np.percentile(a,2)),
                    float(np.percentile(a,98))])

print("Gaussian model converged:",gmm.converged_)
print("Iterations:",gmm.n_iter_)
print("BIC:",gmm.bic(Xz))
print("Component summary:",gdir/"component_summary.csv")
print("Inspect component maps and component_summary.csv before assigning tissue identities.")
PY

# ---------------------------------------------------------------------
# PASS 4: Ask user to map components to four brainstem tissue classes.
# The remaining two components are merged into non-brainstem.
# ---------------------------------------------------------------------

echo
echo "================================================================="
echo "MANUAL COMPONENT-TO-TISSUE MAPPING REQUIRED"
echo "================================================================="
echo "Inspect:"
echo "  ${OUT}/03_gaussian/component_summary.csv"
echo "  ${OUT}/03_gaussian/component_1_posterior.nii.gz ... component_6"
echo "  ${OUT}/03_gaussian/baseline_spm_overlap.csv (if generated)"
echo
echo "Choose four DISTINCT components (1-6) after reviewing their maps."
echo "The two unselected components will be merged into non-brainstem."
echo "Do NOT assume a component is PAG/GM/WM from its number."
echo

read -r -p "Component for brainstem grey matter: " C_GM
read -r -p "Component for reticulated grey matter: " C_RET
read -r -p "Component for PAG: " C_PAG
read -r -p "Component for brainstem white matter: " C_WM

python - "$C_GM" "$C_RET" "$C_PAG" "$C_WM" <<'PY'
import sys
v=[int(x) for x in sys.argv[1:]]
if any(x<1 or x>6 for x in v) or len(set(v)) != 4:
    raise SystemExit("ERROR: choose four distinct component numbers from 1 to 6.")
print("Selected component mapping:",v)
PY

# ---------------------------------------------------------------------
# Build five-volume TPM:
# 1 brainstem GM, 2 reticulated GM, 3 PAG, 4 brainstem WM,
# 5 non-brainstem.
#
# Class priors are restricted to the SynthSeg brainstem mask.
# Unselected components and all voxels outside the brainstem become
# non-brainstem. Priors are normalised voxelwise.
# ---------------------------------------------------------------------

python - "$C_GM" "$C_RET" "$C_PAG" "$C_WM" <<'PY'
import os, sys, json
from pathlib import Path
import nibabel as nib
import numpy as np

out=Path(os.environ["OUT"])
gdir=out/"03_gaussian"
tdir=out/"04_custom_tpm"
tdir.mkdir(parents=True,exist_ok=True)

mapping=[int(x)-1 for x in sys.argv[1:]]
if len(set(mapping))!=4:
    raise RuntimeError("Four unique component IDs are required.")

ref=nib.load(os.environ["T1"])
shape=ref.shape[:3]
aff=ref.affine
mask_img=nib.load(os.environ["BRAINSTEM_MASK"])
mask=np.asarray(mask_img.dataobj)>0

components=[]
for k in range(6):
    im=nib.load(str(gdir/f"component_{k+1}_posterior.nii.gz"))
    if im.shape[:3]!=shape or not np.allclose(im.affine,aff,atol=1e-4):
        raise RuntimeError(f"Component {k+1} geometry mismatch.")
    components.append(np.asarray(im.dataobj,dtype=np.float32))

# Four selected posterior maps, clipped to anatomical brainstem.
brain_classes=[]
for k in mapping:
    p=np.clip(components[k],0,1)
    p[~mask]=0
    brain_classes.append(p)

# The non-brainstem class is the residual probability everywhere.
# This includes unselected GMM components and all outside-mask voxels.
sum_brain=np.sum(brain_classes,axis=0)
nonbrain=np.clip(1.0-sum_brain,0,1)

tpm=np.stack(brain_classes+[nonbrain],axis=3).astype(np.float32)
den=tpm.sum(axis=3,keepdims=True)
tpm=np.divide(tpm,den,out=np.zeros_like(tpm),where=den>0)

# If any voxel is unexpectedly zero, assign it to non-brainstem.
zero=tpm.sum(axis=3)==0
tpm[zero,4]=1.0

# Check probabilities.
if np.nanmin(tpm)<-1e-6 or np.nanmax(tpm)>1.00001:
    raise RuntimeError("TPM probabilities outside [0,1].")
if not np.allclose(tpm.sum(axis=3),1,atol=1e-4):
    raise RuntimeError("TPM maps do not sum to one.")

# Save as 4D NIfTI; SPM references volumes as custom_TPM.nii,1..5.
hdr=ref.header.copy()
hdr.set_data_dtype(np.float32)
hdr.set_data_shape(tpm.shape)
nib.save(nib.Nifti1Image(tpm,aff,hdr),tdir/"brainstem_custom_TPM.nii")

# Save individual TPMs too, for Freeview inspection.
labels=["brainstem_GM","reticulated_GM","PAG","brainstem_WM","nonbrainstem"]
for k,name in enumerate(labels):
    nib.save(nib.Nifti1Image(tpm[...,k],aff),tdir/f"TPM_{k+1}_{name}.nii.gz")

(tdir/"component_mapping.json").write_text(json.dumps({
    "brainstem_GM_component":mapping[0]+1,
    "reticulated_GM_component":mapping[1]+1,
    "PAG_component":mapping[2]+1,
    "brainstem_WM_component":mapping[3]+1,
    "merged_into_nonbrainstem":[k+1 for k in range(6) if k not in mapping],
    "note":"Single-subject provisional mapping; anatomically validate before interpretation."
},indent=2))

print("Custom five-class TPM created:",tdir/"brainstem_custom_TPM.nii")
print("TPM order:",labels)
print("Probability sum range:",
      float(tpm.sum(axis=3).min()),float(tpm.sum(axis=3).max()))
PY

# ---------------------------------------------------------------------
# PASS 5: SPM12 custom New Segment on MTsat + PD using custom TPM.
# ---------------------------------------------------------------------

echo
echo "[PASS 5] SPM12 New Segment using custom five-class TPM"

CUSTOM_TPM="${OUT}/04_custom_tpm/brainstem_custom_TPM.nii"
CUSTOM_SPM_DIR="${OUT}/05_custom_spm"

"$MATLAB_CMD" -batch "addpath('${OUT}'); run_spm_custom('${MT}','${PD}','${CUSTOM_TPM}','${CUSTOM_SPM_DIR}','${SPM_DIR}')" \
    2>&1 | tee "${OUT}/logs/spm_custom.log"

echo
echo "================================================================="
echo "PIPELINE FINISHED"
echo "================================================================="
echo "Baseline SPM tissue estimates: ${OUT}/01_baseline_spm"
echo "SynthSeg brainstem mask:       ${MRI}/whole_brainstem.nii.gz"
echo "Gaussian components:           ${OUT}/03_gaussian"
echo "Custom five-class TPM:         ${CUSTOM_TPM}"
echo "Final SPM segmentation:        ${CUSTOM_SPM_DIR}"
echo
echo "Review all outputs in Freeview/SPM before biological interpretation."
echo "This is a single-subject Lambert-inspired adaptation, not population mmMoG."