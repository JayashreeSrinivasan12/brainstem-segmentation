#!/usr/bin/env bash
set -Eeuo pipefail

# ================================================================
# NEURODESK SPM12 r7771: SINGLE-SUBJECT BRAINSTEM CUSTOM TPM
# Pass 1: standard SPM T1 baseline
# Pass 2: SynthStrip/SynthSeg brainstem label 16
# Pass 3: six-component MTsat/PD GMM in brainstem + 4-mm shell
# Pass 4: manually map four components; create five-class custom TPM
# Pass 5: SPM New Segment using MTsat + PD and custom TPM
#
# This is a single-subject Lambert-inspired adaptation, not the
# original population-shared mmMoG algorithm.
# ================================================================

# Supply image paths and installation locations at runtime.
usage() { echo "Usage: $0 --t1 <T1> --mt <MTsat> --pd <PD> --r1 <R1> --r2star <R2star> --out-dir <output> --spm-launcher <launcher> --mcr-root <MCR>"; }
T1=""; MT=""; PD=""; R1=""; R2S=""; OUT=""; SPM_LAUNCHER="${SPM_LAUNCHER:-}"; MCR_ROOT="${MCR_ROOT:-}"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --t1) T1="${2:?Missing --t1}"; shift 2 ;;
    --mt) MT="${2:?Missing --mt}"; shift 2 ;;
    --pd) PD="${2:?Missing --pd}"; shift 2 ;;
    --r1) R1="${2:?Missing --r1}"; shift 2 ;;
    --r2star) R2S="${2:?Missing --r2star}"; shift 2 ;;
    --out-dir) OUT="${2:?Missing --out-dir}"; shift 2 ;;
    --spm-launcher) SPM_LAUNCHER="${2:?Missing --spm-launcher}"; shift 2 ;;
    --mcr-root) MCR_ROOT="${2:?Missing --mcr-root}"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done
[[ -n "$T1" && -n "$MT" && -n "$PD" && -n "$R1" && -n "$R2S" && -n "$OUT" && -n "$SPM_LAUNCHER" && -n "$MCR_ROOT" ]] || { usage >&2; exit 2; }
for f in "$T1" "$MT" "$PD" "$R1" "$R2S"; do [[ -f "$f" ]] || { echo "Missing input: $f" >&2; exit 1; }; done
[[ -x "$SPM_LAUNCHER" ]] || { echo "SPM launcher is not executable: $SPM_LAUNCHER" >&2; exit 1; }
[[ -d "$MCR_ROOT" ]] || { echo "MCR directory not found: $MCR_ROOT" >&2; exit 1; }
T1="$(realpath "$T1")"; MT="$(realpath "$MT")"; PD="$(realpath "$PD")"; R1="$(realpath "$R1")"; R2S="$(realpath "$R2S")"
OUT="$(mkdir -p "$OUT" && realpath "$OUT")"
BASE="$OUT"; INPUT="$OUT/input"; SUBJECT="$OUT/freesurfer_subjects"; MRI="$SUBJECT/mri"; STATS="$SUBJECT/stats"

mkdir -p "$MRI" "$STATS" "$OUT"/{01_baseline_spm,03_gaussian,04_custom_tpm,05_custom_spm,logs}
LOG="$OUT/logs/pipeline.log"
exec > >(tee -a "$LOG") 2>&1

die(){ echo "ERROR: $*" >&2; exit 1; }
for f in "$T1" "$MT" "$PD" "$R1" "$R2S"; do [[ -f "$f" ]] || die "Missing input: $f"; done
for c in python mri_synthstrip mri_synthseg mri_binarize; do command -v "$c" >/dev/null 2>&1 || die "Missing command: $c"; done
[[ -x "$SPM_LAUNCHER" ]] || die "SPM launcher not executable: $SPM_LAUNCHER"

# Neurodesk SPM12 standalone uses MCR. "script" mode executes an
# ordinary MATLAB .m script; it does not require matlab -batch.
run_spm_script(){
  local script="$1"
  [[ -f "$script" ]] || die "SPM MATLAB script not found: $script"
  "$SPM_LAUNCHER" "$MCR_ROOT" script "$script"
}

export BASE INPUT SUBJECT MRI STATS OUT T1 MT PD R1 R2S

echo "[1/5] Baseline standard SPM12 tissue segmentation (T1)"

cat > "$OUT/01_baseline_spm/run_baseline.m" <<'MAT'
spm('defaults','fmri');
spm_jobman('initcfg');
T1=getenv('T1'); OUT=getenv('OUT');
OD=fullfile(OUT,'01_baseline_spm');
[~,bn,ex]=fileparts(T1);
localT1=fullfile(OD,[bn ex]);
if ~exist(localT1,'file'), copyfile(T1,localT1); end
spmdir=spm('Dir');
stdTPM=fullfile(spmdir,'tpm','TPM.nii');
if ~exist(stdTPM,'file'), error('SPM standard TPM not found: %s',stdTPM); end

matlabbatch={};
matlabbatch{1}.spm.spatial.preproc.channel.vols={[localT1 ',1']};
matlabbatch{1}.spm.spatial.preproc.channel.biasreg=0.001;
matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm=60;
matlabbatch{1}.spm.spatial.preproc.channel.write=[0 1];
ngaus=[1 1 2 3 4 2];
for k=1:6
  matlabbatch{1}.spm.spatial.preproc.tissue(k).tpm={sprintf('%s,%d',stdTPM,k)};
  matlabbatch{1}.spm.spatial.preproc.tissue(k).ngaus=ngaus(k);
  matlabbatch{1}.spm.spatial.preproc.tissue(k).native=[1 0];
  matlabbatch{1}.spm.spatial.preproc.tissue(k).warped=[0 0];
end
matlabbatch{1}.spm.spatial.preproc.warp.mrf=1;
matlabbatch{1}.spm.spatial.preproc.warp.cleanup=1;
matlabbatch{1}.spm.spatial.preproc.warp.reg=[0 0.001 0.5 0.05 0.2];
matlabbatch{1}.spm.spatial.preproc.warp.affreg='mni';
matlabbatch{1}.spm.spatial.preproc.warp.fwhm=0;
matlabbatch{1}.spm.spatial.preproc.warp.samp=3;
matlabbatch{1}.spm.spatial.preproc.warp.write=[1 1];
spm_jobman('run',matlabbatch);
fprintf('BASELINE SPM SEGMENTATION COMPLETE\n');
exit;
MAT

run_spm_script "$OUT/01_baseline_spm/run_baseline.m" 2>&1 | tee "$OUT/logs/spm_baseline.log"

echo "[2/5] SynthStrip + SynthSeg brainstem extraction"
mri_synthstrip -i "$T1" -o "$MRI/T1w_stripped.mgz" -m "$MRI/brain_mask.mgz"
mri_synthseg --i "$T1" --o "$MRI/aseg.mgz" \
  --vol "$STATS/synthseg.vol.csv" --threads 1 --cpu --fast
mri_binarize --i "$MRI/aseg.mgz" --match 16 --o "$MRI/whole_brainstem.nii.gz"
export BRAINSTEM_MASK="$MRI/whole_brainstem.nii.gz"

echo "[3/5] Geometry validation + six-component brainstem GMM"
python - <<'PY'
import os,json,csv
from pathlib import Path
import nibabel as nib
import numpy as np
from scipy.ndimage import distance_transform_edt
from sklearn.mixture import GaussianMixture
from sklearn.preprocessing import StandardScaler

out=Path(os.environ["OUT"]); gd=out/"03_gaussian"; gd.mkdir(exist_ok=True)
paths={"T1":os.environ["T1"],"MTsat":os.environ["MT"],"PD":os.environ["PD"],
       "R1":os.environ["R1"],"R2star":os.environ["R2S"],"mask":os.environ["BRAINSTEM_MASK"]}
imgs={k:nib.load(v) for k,v in paths.items()}
ref=imgs["T1"]; shape=ref.shape[:3]; aff=ref.affine; zooms=ref.header.get_zooms()[:3]
for n,im in imgs.items():
    if im.shape[:3]!=shape: raise RuntimeError(f"{n}: dimensions differ from T1")
    if not np.allclose(im.affine,aff,atol=1e-4): raise RuntimeError(f"{n}: affine differs from T1")
mask=np.asarray(imgs["mask"].dataobj)>0
if mask.sum()<100: raise RuntimeError("Brainstem mask is empty or too small")
dist=distance_transform_edt(~mask,sampling=tuple(float(z) for z in zooms))
shell=(dist>0)&(dist<=4.0); roi=mask|shell
maps={n:np.asarray(imgs[n].dataobj,dtype=np.float32) for n in ("MTsat","PD","R1","R2star")}
valid=roi.copy()
for n in ("MTsat","PD"): valid &= np.isfinite(maps[n])&(maps[n]!=0)
if valid.sum()<200: raise RuntimeError(f"Only {valid.sum()} valid ROI voxels")
X=np.column_stack([maps[n][valid] for n in ("MTsat","PD")])
sc=StandardScaler(); Xz=sc.fit_transform(X)
g=GaussianMixture(n_components=6,covariance_type="full",max_iter=1000,
                  tol=1e-5,reg_covar=1e-5,n_init=40,random_state=42)
g.fit(Xz); post=g.predict_proba(Xz); labels=post.argmax(axis=1)+1
for k in range(6):
    v=np.zeros(shape,np.float32); v[valid]=post[:,k]
    nib.save(nib.Nifti1Image(v,aff),gd/f"component_{k+1}_posterior.nii.gz")
lab=np.zeros(shape,np.uint8); lab[valid]=labels.astype(np.uint8)
nib.save(nib.Nifti1Image(lab,aff),gd/"six_component_labels.nii.gz")
means=sc.inverse_transform(g.means_); D=np.diag(sc.scale_)
covs=[D@c@D for c in g.covariances_]
with open(gd/"component_summary.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["component","weight","hard_voxels","mean_MTsat","mean_PD","var_MTsat","var_PD","hard_voxels_inside_mask"])
    inside=mask[valid]
    for k in range(6):
        h=labels==k+1
        w.writerow([k+1,float(g.weights_[k]),int(h.sum()),float(means[k,0]),float(means[k,1]),
                    float(covs[k][0,0]),float(covs[k][1,1]),int((h&inside).sum())])
(gd/"diagnostics.json").write_text(json.dumps({
 "brainstem_voxels":int(mask.sum()),"shell_voxels":int(shell.sum()),"fit_voxels":int(valid.sum()),
 "features":["MTsat","PD"],"components":6,"converged":bool(g.converged_),
 "iterations":int(g.n_iter_),"average_log_likelihood":float(g.lower_bound_),
 "BIC":float(g.bic(Xz)),"AIC":float(g.aic(Xz)),
 "weights":g.weights_.tolist(),
 "warning":"Single-subject GMM; component identity requires anatomical review."
},indent=2))
with open(gd/"brainstem_qmri_summary.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["map","n","mean","std","median","p02","p98"])
    for n,a3 in maps.items():
        a=a3[mask]; a=a[np.isfinite(a)&(a!=0)]
        w.writerow([n,len(a),float(a.mean()),float(a.std()),float(np.median(a)),
                    float(np.percentile(a,2)),float(np.percentile(a,98))])
print("Geometry OK. Brainstem voxels:",int(mask.sum()))
print("GMM converged:",g.converged_,"iterations:",g.n_iter_,"BIC:",g.bic(Xz))
print("Inspect",gd/"component_summary.csv","and all six posterior maps.")
PY

echo
echo "MANUAL COMPONENT MAPPING REQUIRED"
echo "Review $OUT/03_gaussian/component_summary.csv and component maps."
echo "Select four DISTINCT components based on anatomical review."
read -r -p "Component for brainstem GM (1-6): " C_GM
read -r -p "Component for reticulated GM (1-6): " C_RET
read -r -p "Component for PAG (1-6): " C_PAG
read -r -p "Component for brainstem WM (1-6): " C_WM

python - "$C_GM" "$C_RET" "$C_PAG" "$C_WM" <<'PY'
import sys
v=[int(x) for x in sys.argv[1:]]
if any(x<1 or x>6 for x in v) or len(set(v))!=4:
    raise SystemExit("Choose four distinct component numbers from 1 to 6.")
PY

echo "[4/5] Construct five-volume custom TPM"
python - "$C_GM" "$C_RET" "$C_PAG" "$C_WM" <<'PY'
import os,sys,json
from pathlib import Path
import nibabel as nib
import numpy as np
out=Path(os.environ["OUT"]); gd=out/"03_gaussian"; td=out/"04_custom_tpm"; td.mkdir(exist_ok=True)
selected=[int(x)-1 for x in sys.argv[1:]]
ref=nib.load(os.environ["T1"]); shape=ref.shape[:3]; aff=ref.affine
mask=np.asarray(nib.load(os.environ["BRAINSTEM_MASK"]).dataobj)>0
classes=[]
for k in selected:
    p=np.asarray(nib.load(gd/f"component_{k+1}_posterior.nii.gz").dataobj,dtype=np.float32)
    p=np.clip(p,0,1); p[~mask]=0; classes.append(p)
nonbrain=np.clip(1-np.sum(classes,axis=0),0,1)
tpm=np.stack(classes+[nonbrain],axis=3).astype(np.float32)
s=tpm.sum(axis=3,keepdims=True)
tpm=np.divide(tpm,s,out=np.zeros_like(tpm),where=s>0)
z=tpm.sum(axis=3)==0; tpm[z,4]=1
if not np.allclose(tpm.sum(axis=3),1,atol=1e-4): raise RuntimeError("TPM sum check failed")
hdr=ref.header.copy(); hdr.set_data_dtype(np.float32); hdr.set_data_shape(tpm.shape)
nib.save(nib.Nifti1Image(tpm,aff,hdr),td/"brainstem_custom_TPM.nii")
names=["brainstem_GM","reticulated_GM","PAG","brainstem_WM","nonbrainstem"]
for k,n in enumerate(names): nib.save(nib.Nifti1Image(tpm[...,k],aff),td/f"TPM_{k+1}_{n}.nii.gz")
(td/"component_mapping.json").write_text(json.dumps({
 "brainstem_GM_component":selected[0]+1,"reticulated_GM_component":selected[1]+1,
 "PAG_component":selected[2]+1,"brainstem_WM_component":selected[3]+1,
 "merged_into_nonbrainstem":[k+1 for k in range(6) if k not in selected],
 "warning":"Provisional single-subject class assignment; independent anatomical validation required."
},indent=2))
print("Custom TPM created:",td/"brainstem_custom_TPM.nii")
PY

echo "[5/5] SPM12 New Segment with custom five-class TPM and MTsat+PD"

cat > "$OUT/05_custom_spm/run_custom_spm.m" <<'MAT'
spm('defaults','fmri');
spm_jobman('initcfg');
MT=getenv('MT'); PD=getenv('PD'); OUT=getenv('OUT');
TPM=fullfile(OUT,'04_custom_tpm','brainstem_custom_TPM.nii');
OD=fullfile(OUT,'05_custom_spm');
if ~exist(TPM,'file'), error('Custom TPM missing: %s',TPM); end
[~,b1,e1]=fileparts(MT); [~,b2,e2]=fileparts(PD);
localMT=fullfile(OD,[b1 e1]); localPD=fullfile(OD,[b2 e2]);
if ~exist(localMT,'file'), copyfile(MT,localMT); end
if ~exist(localPD,'file'), copyfile(PD,localPD); end

matlabbatch={};
matlabbatch{1}.spm.spatial.preproc.channel(1).vols={[localMT ',1']};
matlabbatch{1}.spm.spatial.preproc.channel(1).biasreg=0.001;
matlabbatch{1}.spm.spatial.preproc.channel(1).biasfwhm=60;
matlabbatch{1}.spm.spatial.preproc.channel(1).write=[0 0];
matlabbatch{1}.spm.spatial.preproc.channel(2).vols={[localPD ',1']};
matlabbatch{1}.spm.spatial.preproc.channel(2).biasreg=0.001;
matlabbatch{1}.spm.spatial.preproc.channel(2).biasfwhm=60;
matlabbatch{1}.spm.spatial.preproc.channel(2).write=[0 0];

% Five classes; Gaussian counts used in the Lambert SPM stage.
ngaus=[2 2 1 2 8];
for k=1:5
  matlabbatch{1}.spm.spatial.preproc.tissue(k).tpm={sprintf('%s,%d',TPM,k)};
  matlabbatch{1}.spm.spatial.preproc.tissue(k).ngaus=ngaus(k);
  matlabbatch{1}.spm.spatial.preproc.tissue(k).native=[1 0];
  matlabbatch{1}.spm.spatial.preproc.tissue(k).warped=[0 0];
end
matlabbatch{1}.spm.spatial.preproc.warp.mrf=1;
matlabbatch{1}.spm.spatial.preproc.warp.cleanup=0;
matlabbatch{1}.spm.spatial.preproc.warp.reg=[4 2 1 0.5 0.2];
matlabbatch{1}.spm.spatial.preproc.warp.affreg='none';
matlabbatch{1}.spm.spatial.preproc.warp.fwhm=0;
matlabbatch{1}.spm.spatial.preproc.warp.samp=3;
matlabbatch{1}.spm.spatial.preproc.warp.write=[0 0];
spm_jobman('run',matlabbatch);
fprintf('CUSTOM TPM SEGMENTATION COMPLETE\n');
exit;
MAT

run_spm_script "$OUT/05_custom_spm/run_custom_spm.m" 2>&1 | tee "$OUT/logs/spm_custom.log"

echo
echo "PIPELINE COMPLETE"
echo "Baseline SPM: $OUT/01_baseline_spm"
echo "Brainstem mask: $MRI/whole_brainstem.nii.gz"
echo "Gaussian maps: $OUT/03_gaussian"
echo "Custom TPM: $OUT/04_custom_tpm/brainstem_custom_TPM.nii"
echo "Final SPM: $OUT/05_custom_spm"
echo "Logs: $OUT/logs"