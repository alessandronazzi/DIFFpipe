<figure style="margin-left: 0; text-align: left;">
  <img src="logo.png" style="width: 80%;" alt="">
</figure>

# **DIFFpipe - Documentation & Tutorial**

**QSIPrep diffusion preprocessing pipeline with Virtual Brain Grafting (VBG), lesion-aware MRtrix3 tensor fitting, and MNI registration of DTI metrics with lesion NaN-masking**
Version 0.1 · October 2026

---

## **Table of Contents**

1. [Overview](#1-overview)
2. [How the pipeline works](#2-how-the-pipeline-works)
3. [Prerequisites](#3-prerequisites)
4. [Installation](#4-installation)
5. [Configuration reference](#5-configuration-reference)
6. [Usage](#6-usage)
7. [Tutorial: first run step by step](#7-tutorial-first-run-step-by-step)
8. [Running as a Singularity container](#8-running-as-a-singularity-container)
9. [Output structure](#9-output-structure)
10. [Lesion mask handling & NaN-masking](#10-lesion-mask-handling--nan-masking)
11. [Tensor fitting & MNI registration](#11-tensor-fitting--mni-registration)
12. [Frequently asked questions](#12-frequently-asked-questions)
13. [Design notes](#13-design-notes)

---

## **1. Overview**

`DIFFpipe.sh` is a Bash orchestration script that runs **QSIPrep** (diffusion preprocessing) on one or more BIDS subjects, followed by an optional **MRtrix3 tensor-fitting stage**, with one optional add-on:

- **Virtual Brain Grafting (VBG)** lesion inpainting for patients with focal damage (gliomas, stroke, etc.), via `KUL_VBG.sh`. The grafted T1w replaces the original in a temporary BIDS tree before QSIPrep runs.

After QSIPrep, if `COMPUTE_TENSORS=1`, the script:

- fits a diffusion tensor on the low-b shells (b < 1200) and derives **FA, MD, AD and RD** maps in ACPC space;
- excludes the lesion from the derived metrics, when a lesion mask is available;
- registers the ACPC T1w to **MNI152NLin6Asym** and warps the metric maps (and the lesion mask) to MNI;
- sets the lesion voxels of the MNI-space metric maps to **NaN**.

DIFFpipe is the diffusion counterpart of ANATpipe (anatomical/fMRIPrep) and shares its conventions: config file + inline overrides, targeted/batch mode, VBG fallback logic, `LESION_TYPE` handling and the `features/` folder.

**Why lesion inpainting?** QSIPrep's anatomical processing (brain extraction, registration of the T1w to the DWI) is sensitive to large lesions. VBG "heals" the T1w before QSIPrep runs. The original T1w in the BIDS directory is never modified - a copy with the grafted image substituted in is built in a separate, temporary BIDS tree instead.

The usage of QSIPrep, KUL_VBG and MRtrix3 **does not imply that the respective authors endorse or support this code**.

**What the script does, in order:**

1. Loads settings from a config file (overridable via environment variables).
2. Validates all required tools and paths.
3. Builds the list of subjects to process (all `sub-*` folders, or the ones you specify).
4. For each subject:
   - Selects the lesion mask type (with the `edemacore` → `core` fallback, see §5).
   - Writes a `.bidsfilter_<user>_<sub>.json` in the BIDS root so QSIPrep picks up the correct T1w and lesion ROI.
   - Optionally runs VBG to produce a grafted T1w, and builds a patched BIDS tree with the grafted image in place of the original.
   - Runs QSIPrep (Singularity) against the patched tree (or the original tree if VBG wasn't used), unless a QSIPrep report already exists and `SKIP_EXISTING=1`.
   - If `COMPUTE_TENSORS=1`: resamples the lesion mask to the DWI grid, fits the tensor, computes FA/MD/AD/RD, registers the ACPC T1w to MNI, warps the metrics and lesion mask, and NaN-masks the lesion in the MNI metrics.
   - Cleans up temporary/work files.
5. Prints a run summary.

---

## **2. How the pipeline works**

```
BIDS directory
    └── sub-XX/
            ├── anat/
            │     ├── sub-XX_T1w.nii.gz                          ← original, never touched
            │     └── sub-XX_space-T1w_lesion_<type>roi.nii.gz   (optional)
            └── dwi/  (DWI + bval/bvec, [fmap/])

          ▼  Lesion type selection

If LESION_TYPE=edemacore and no *edemacore*roi mask exists for the subject
but a *core*roi mask does, LESION_TYPE falls back to "core" for that subject.

          ▼  (if VBG_ENABLED=1 and lesion mask found)*

KUL_VBG.sh
    └── <out>/vbg/XX/output_VBG/sub-XX/
            └── *T1_nat_filled.nii.gz      ← grafted T1w

          ▼

build_patched_bids()
    └── <out>/vbg/XX_patched_bids/
            ├── sub-XX/anat/
            │       ├── sub-XX_T1w.nii.gz  ← grafted image (replaces original)
            │       └── (all other anat files copied; files with "roi" in the
            │            name are excluded from the patched tree)
            └── sub-XX/{dwi,fmap,func}/    ← copied as-is

          ▼

QSIPrep (Singularity)
    ├── input  : patched BIDS (or original if VBG skipped/unavailable)
    └── output : <out>/sub-XX.html + <out>/sub-XX/{anat,dwi}/

          ▼  (if COMPUTE_TENSORS=1)

Lesion mask (anat) ──antsApplyTransforms (QSIPrep anat→ACPC)──► DWI grid
healthy mask = brain mask × (1 − lesion)
dwiextract (shells b<1200) → dwi2tensor (full brain mask)
tensor2metric (healthy mask) → FA, MD, AD, RD  [ACPC, features/]

          ▼

antsRegistrationSyNQuick.sh (ACPC T1w → MNI152NLin6Asym)
metrics  ──Linear──────────► MNI   → features/*space-MNI152NLin6Asym*_{FA,MD,AD,RD}.nii.gz
lesion   ──NearestNeighbor─► MNI   → features/*space-MNI152NLin6Asym*_label-lesion_<type>roi.nii.gz
metrics with NaN inside the MNI lesion mask (overwrites the file)
```

\* Applies only to lesion cohorts running with `VBG_ENABLED=1`, and only to subjects where a matching lesion mask is found.

### **VBG fallback behaviour**

| Situation | `VBG_FALLBACK=1` | `VBG_FALLBACK=0` |
|---|---|---|
| No lesion mask found | Run standard QSIPrep | Skip subject (listed under *Skipped*) |
| VBG exits with error | Run standard QSIPrep | Mark as failed, skip |
| Grafted file not found after VBG | Run standard QSIPrep | Run standard QSIPrep (not affected by `VBG_FALLBACK`) |
| Patched BIDS tree fails to build | Run standard QSIPrep | Run standard QSIPrep (not affected by `VBG_FALLBACK`) |

---

## **3. Prerequisites**

### **Required on the host**

| Tool | Purpose | Always required? |
|---|---|---|
| `singularity` | Run QSIPrep container | Yes |
| QSIPrep Singularity image (`CONTAINER_IMAGE`) | Diffusion preprocessing | Yes |
| TemplateFlow directory (`TEMPLATEFLOW_DIR`) | QSIPrep templates; also the MNI152NLin6Asym T1w reference used for tensor-metric registration | Yes (the script exits if it is not set) |
| FreeSurfer license (`FS_LICENSE`) | Required by QSIPrep | Yes |
| MRtrix3: `dwiextract`, `dwi2tensor`, `tensor2metric`, `mrcalc` | Tensor fitting, metric computation, lesion NaN-masking | Only if `COMPUTE_TENSORS=1` (checked at start-up) |
| ANTs: `antsApplyTransforms`, `antsRegistrationSyNQuick.sh` | Lesion mask resampling, ACPC→MNI registration, warping of metrics | Only if `COMPUTE_TENSORS=1` (**not** checked at start-up - make sure they are on `PATH`) |
| `KUL_VBG.sh` | Virtual Brain Grafting | Only if `VBG_ENABLED=1` |
| `awk`, `bc` | Shell selection from the bval file; run-time report | Yes (standard on most systems) |

### **BIDS layout expected**

```
bids_dir/
├── dataset_description.json
├── participants.tsv
└── sub-<label>/
    ├── anat/
    │   ├── sub-<label>_T1w.nii.gz
    │   └── sub-<label>_space-T1w_lesion_<type>roi.nii.gz              ← optional
    └── dwi/
        ├── sub-<label>_dwi.nii.gz / .bval / .bvec / .json
        └── ...
```

**Sessions are not supported.** DIFFpipe looks for `sub-<label>/anat` and `sub-<label>/dwi` directly; `ses-*` subfolders are not discovered. (ANATpipe does support sessions.)

Lesion masks follow the pattern `*<type>roi.nii.gz` (e.g. `*edemacoreroi.nii.gz`). Only the one matching the configured `LESION_TYPE` is used. If `LESION_TYPE` is empty, the first `*roi.nii.gz` found in the subject's anat folder is used.

---

## **4. Installation**

```bash
# 1. Clone or copy the two files to a directory on your system
mkdir -p /opt/pipeline
cp DIFFpipe.sh      /opt/pipeline/
cp DIFFpipe_cfg.txt /opt/pipeline/
chmod +x /opt/pipeline/DIFFpipe.sh

# 2. Verify Singularity is available
singularity --version

# 3. If COMPUTE_TENSORS=1, verify MRtrix3 and ANTs are in PATH
dwi2tensor -version
tensor2metric -version
antsApplyTransforms --version
which antsRegistrationSyNQuick.sh
```

The config file is loaded automatically when it sits **next to the script**. You can also place it anywhere and point to it with `--config`.

---

## **5. Configuration reference**

All settings live in `DIFFpipe_cfg.txt`. Every setting can be overridden at call-time by exporting an environment variable with the same name before calling the script.

**Priority order (highest → lowest):** inline env var → config file → built-in default.

```bash
OUTPUT_RES=1 ./DIFFpipe.sh /bids /out    # inline override wins
```

### **QSIPrep**

| Key | Default | Description |
|---|---|---|
| `CONTAINER_IMAGE` | `/data/corbetta/Clinical_connectome/sif/qsiprep.sif` | Path to the QSIPrep Singularity image. Update this when upgrading QSIPrep versions |
| `FS_LICENSE` | `$FREESURFER_HOME/license.txt` | Path to the FreeSurfer license file. **Always required**: the script exits at start-up if the file is not found |
| `OUTPUT_RES` | `2` | Output resolution in mm, passed to QSIPrep `--output-resolution`. It is also used in the output file names (`res-<OUTPUT_RES>`) and, zero-padded to two digits, to select the MNI template (`res-02` for `2`) |

### **TemplateFlow**

| Key | Default | Description |
|---|---|---|
| `TEMPLATEFLOW_DIR` | `$TEMPLATEFLOW_HOME` | Path to the TemplateFlow folder. **Required**: the script exits if it is empty. It is bind-mounted into QSIPrep and also used for the MNI reference image (`tpl-MNI152NLin6Asym/tpl-MNI152NLin6Asym_res-<RR>_T1w.nii.gz`) |

### **Lesion**

| Key | Default | Description |
|---|---|---|
| `LESION_TYPE` | *(empty)* | Lesion mask type suffix used for VBG, the QSIPrep BIDS filter, the tensor healthy-mask and the MNI NaN-masking. Available for glioma: `core`, `edema`, `edemacore`, `necrosis`. Leave empty for stroke patients or healthy controls (the first `*roi.nii.gz` found, if any, is then used); `edemacore` is recommended. If `LESION_TYPE=edemacore` but a subject has no `*edemacore*roi` mask while a `*core*roi` mask exists, the script falls back to `core` for that subject only and logs a warning |

### **Pipeline behaviour**

| Key | Default | Description |
|---|---|---|
| `DRY_RUN` | `0` | Set to `1` to print the VBG and QSIPrep commands without executing them (the subject is then reported as `(dry-run)` and the tensor stage is not run) |
| `SKIP_EXISTING` | `1` | `1` = skip QSIPrep for subjects whose `sub-<label>.html` report already exists in the output directory. The tensor stage still runs (see §12). Set to `0` to re-run QSIPrep |
| `CLEAN_WORK` | `0` | Set to `1` to delete the per-subject QSIPrep work directory and the VBG `proc_VBG` directory after each subject, saving disk space |
| `COMPUTE_TENSORS` | `1` | Set to `0` to run QSIPrep only and skip the whole MRtrix3/ANTs stage |

### **Virtual Brain Grafting**

| Key | Default | Description |
|---|---|---|
| `VBG_BIN` | *(empty)* | Path to the `KUL_VBG.sh` binary. If left empty, the script auto-discovers it from `PATH` |
| `VBG_ENABLED` | `0` | Set to `1` to enable VBG. Only applies to subjects that have a matching lesion mask; those without one are handled according to `VBG_FALLBACK` |
| `VBG_FALLBACK` | `1` | `1` = run standard (un-grafted) QSIPrep when VBG cannot be applied (no mask, VBG failure, grafted file not found, or patch-build failure); `0` = skip (no mask) or fail (VBG error) the subject. See the table in §2 |
| `GRAFTED_T1W` | *(empty)* | Optional. Reuse an existing grafted T1w instead of re-running VBG (only evaluated when `VBG_ENABLED=1`). Either a directory (the script then looks in `<dir>/<label>/output_VBG/sub-<label>`) or a file path/glob |

> **Note:** `VBG_ENABLED` defaults to `0` - VBG is opt-in, not opt-out. For healthy controls or cohorts with no lesions, leave it unset.

---

## **6. Usage**

### **Basic syntax**

```bash
./DIFFpipe.sh [--config <cfg>] <bids_dir> <out_dir> [subjects...]
```

### **Batch mode - process all subjects in the BIDS directory**

```bash
./DIFFpipe.sh /data/bids /data/derivatives
```

### **Targeted mode - one or more specific subjects**

Pass subject labels as additional arguments. The `sub-` prefix is optional.

```bash
# Without prefix
./DIFFpipe.sh /data/bids /data/derivatives 01 02 03

# With prefix (both forms accepted)
./DIFFpipe.sh /data/bids /data/derivatives sub-01 sub-02
```

### **Targeted mode - from a text file**

Create a plain text file with one label per line (the `sub-` prefix is optional):

```
sub-01
sub-02
sub-05
```

Then pass the file as the only subject argument:

```bash
./DIFFpipe.sh /data/bids /data/derivatives /path/to/subject_list.txt
```

### **Custom config file**

```bash
./DIFFpipe.sh --config /path/to/my_cfg.txt /data/bids /data/derivatives
```

### **Inline overrides**

```bash
# Dry run to check what would execute
DRY_RUN=1 ./DIFFpipe.sh /data/bids /data/derivatives

# Enable VBG for a lesion cohort
VBG_ENABLED=1 ./DIFFpipe.sh /data/bids /data/derivatives sub-01

# QSIPrep only, no tensors
COMPUTE_TENSORS=0 ./DIFFpipe.sh /data/bids /data/derivatives

# 1 mm output resolution
OUTPUT_RES=1 ./DIFFpipe.sh /data/bids /data/derivatives sub-01
```

### **SLURM integration**

The script reads `$SLURM_CPUS_PER_TASK` automatically and passes it to QSIPrep `--nthreads`/`--omp-nthreads` and to VBG `-n`. A minimal SLURM job script:

```bash
#!/bin/bash
#SBATCH --job-name=diff_vbg
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out

/opt/pipeline/DIFFpipe.sh \
    /data/bids \
    /data/derivatives \
    sub-01 sub-02
```

> The directory used in `--output` (here `logs/`) must exist **before** you submit the job. If it doesn't, SLURM silently discards the job output.

### **Logs**

DIFFpipe produces three kinds of logs:

| Stream | Where | What it contains |
|---|---|---|
| **Script messages** | Terminal (stdout/stderr) only - **not saved by the script** | Progress, warnings, errors and the final summary. `log`, `log_ok` and `log_warn` print to stdout; `log_err` and `die` print to stderr |
| **Per-subject log** | `<out_dir>/logs/<label>_qsiprep_YYYYMMDD_HHMMSS.log` | Merged stdout+stderr of VBG, QSIPrep and the whole MRtrix3/ANTs tensor stage for that subject (appended with `tee -a`). The timestamp means reruns never overwrite earlier logs |
| **VBG's own logs** | `<out_dir>/vbg/<label>/proc_VBG/KUL_VBG_prep_log_*.txt` | Written by VBG itself. **Not copied anywhere by DIFFpipe**: with `CLEAN_WORK=1` they are deleted together with `proc_VBG` |

**Capturing the script messages.** Because they are not written to a file, save them yourself:

- **SLURM job:** the SLURM output file (`--output`, plus `--error` if you set it separately) contains them.
- **Terminal run:** redirect both streams, otherwise errors (stderr) are missing from the file:

```bash
./DIFFpipe.sh /data/bids /data/derivatives > output_log.txt 2>&1
# or, to watch it live as well:
./DIFFpipe.sh /data/bids /data/derivatives 2>&1 | tee output_log.txt
```

Colours are only used when stdout is a terminal, so redirected output is plain text (apart from a few escape codes in the ASCII banner at the top).

**When asking for help with a failed run**, you will usually need the terminal/SLURM output plus the per-subject log.

---

## **7. Tutorial: first run step by step**

This tutorial walks through processing a single glioma patient (`sub-XX`) with VBG and tensor fitting enabled.

### **Step 1 - Verify your BIDS layout**

```bash
ls /data/bids/sub-XX/anat/
# Expected:
# sub-XX_T1w.nii.gz
# sub-XX_space-T1w_lesion_edemacoreroi.nii.gz

ls /data/bids/sub-XX/dwi/
# Expected: DWI NIfTI + .bval + .bvec (+ .json)
```

### **Step 2 - Edit the config file**

Open `DIFFpipe_cfg.txt` and set:

```ini
CONTAINER_IMAGE="/path/to/qsiprep.sif"
FS_LICENSE="/path/to/freesurfer/license.txt"
TEMPLATEFLOW_DIR="/path/to/templateflow"
OUTPUT_RES=2
LESION_TYPE="edemacore"
VBG_ENABLED=1
VBG_FALLBACK=0
COMPUTE_TENSORS=1
SKIP_EXISTING=1
CLEAN_WORK=1
```

### **Step 3 - Do a dry run**

```bash
DRY_RUN=1 ./DIFFpipe.sh /data/bids /data/derivatives sub-XX
```

You will see the VBG and QSIPrep commands the script would execute, prefixed with `[DRY RUN]`. Check that the paths look correct before committing to the real run. (The tensor stage is not simulated.)

### **Step 4 - Run for real**

```bash
./DIFFpipe.sh /data/bids /data/derivatives sub-XX > output_log.txt 2>&1
```

### **Step 5 - Check the summary**

At the end of the run the script prints a colour-coded summary:

```
-----------------------------------------------------------
 Summary
-----------------------------------------------------------
  Succeeded   (1):   XX
  VBG grafted (1): XX
  Logs: /data/derivatives/logs/
-----------------------------------------------------------
```

A subject in both **Succeeded** and **VBG grafted** means VBG ran cleanly and QSIPrep used the grafted image. A subject in **VBG no-mask** ran the standard pipeline (no lesion mask, or VBG/patch-building failed with fallback enabled). **MRtrix Failed** lists subjects whose tensor stage reported failure (see §13: failures inside that stage do not always change the exit status, so also check the log).

### **Step 6 - Inspect outputs**

```bash
# QSIPrep HTML report
open /data/derivatives/sub-XX.html

# Tensor, metrics, lesion masks
ls /data/derivatives/sub-XX/features/
# sub-XX_tensor.mif
# sub-XX_space-ACPC_res-2_FA.nii.gz  (and MD, AD, RD)
# sub-XX_space-ACPC_res-2_label-lesion_edemacoreroi.nii.gz
# sub-XX_space-MNI152NLin6Asym_res-2_FA.nii.gz  (and MD, AD, RD) ← NaN inside the lesion
# sub-XX_space-MNI152NLin6Asym_res-2_label-lesion_edemacoreroi.nii.gz

# Per-subject log
cat /data/derivatives/logs/XX_qsiprep_*.log
```

---

## **8. Running as a Singularity container**

**Status: not yet implemented.** `DIFFpipe.sh` currently runs as a plain Bash script on the host and calls out to `singularity` itself for QSIPrep - it is not packaged as a container. MRtrix3, ANTs and `KUL_VBG.sh` must be available on the host `PATH`. The planned container interface is the same as for ANATpipe (see the ANATpipe documentation, §8); do not attempt to run it until that section confirms the image exists.

---

## **9. Output structure**

```
<out_dir>/
├── sub-<label>.html                         ← QSIPrep QC report
├── sub-<label>/
│   ├── anat/
│   │   ├── *space-ACPC_desc-preproc_T1w.nii.gz
│   │   ├── *from-anat_to-ACPC_mode-image_xfm.mat
│   │   └── sub-<label>_from-ACPC_to-MNI152NLin6Asym_{0GenericAffine.mat,1Warp.nii.gz,...}
│   │                                         ← ANTs SyN transforms (created by DIFFpipe)
│   ├── dwi/
│   │   ├── *space-ACPC_desc-preproc_dwi.{nii.gz,bval,bvec}
│   │   └── *space-ACPC_desc-brain_mask.nii.gz
│   └── features/                            ← only if COMPUTE_TENSORS=1
│       ├── sub-<label>_tensor.mif
│       ├── sub-<label>_space-ACPC_res-<R>_{FA,MD,AD,RD}.nii.gz
│       │                                     ← zero outside the healthy mask (lesion excluded)
│       ├── sub-<label>_space-ACPC_res-<R>_label-lesion_<type>roi.nii.gz
│       ├── sub-<label>_space-MNI152NLin6Asym_res-<R>_{FA,MD,AD,RD}.nii.gz
│       │                                     ← NaN inside the lesion (if a lesion mask exists)
│       └── sub-<label>_space-MNI152NLin6Asym_res-<R>_label-lesion_<type>roi.nii.gz
├── logs/
│   └── <label>_qsiprep_YYYYMMDD_HHMMSS.log  ← VBG / QSIPrep / tensor-stage output
├── vbg/
│   ├── <label>/                             ← VBG proc and output (only if VBG ran)
│   │   ├── proc_VBG/
│   │   └── output_VBG/
│   └── <label>_patched_bids/                ← temporary (deleted after each subject)
└── work/                                    ← QSIPrep working directory + intermediate MRtrix files
                                               (healthy mask, low-b DWI)
```

> The lesion-related files in `features/` only exist if a lesion mask was found and the QSIPrep anat→ACPC transform was available. Without a lesion mask, the MNI metrics are warped as-is, without NaN.

---

## **10. Lesion mask handling & NaN-masking**

The lesion mask selected by `LESION_TYPE` is used in four places:

1. **VBG** (if enabled): input for the lesion inpainting.
2. **QSIPrep BIDS filter:** `.bidsfilter_<user>_<label>.json` tells QSIPrep which T1w and which `*<type>roi` to use. The patched BIDS tree excludes the `*roi*` files from `anat/`.
3. **Tensor stage, healthy mask:** the mask is warped to the DWI grid and used to exclude the lesion from the derived metrics.
4. **MNI NaN-masking:** the mask is warped to MNI and the lesion voxels of the MNI metrics are set to NaN.

**Step by step (tensor stage):**

1. Look for `*<LESION_TYPE>*roi.nii.gz` in the subject's original anat directory.
2. Find QSIPrep's `*sub-<label>_from-anat_to-ACPC_mode-image_xfm.mat` in `sub-<label>/anat/` of the output.
3. Warp the lesion mask to the DWI grid (`antsApplyTransforms`, NearestNeighbor, reference = QSIPrep brain mask) and save it as `features/sub-<label>_space-ACPC_res-<R>_label-lesion_<type>roi.nii.gz`.
4. Build the healthy mask: `brain_mask × (1 − lesion)` (`mrcalc`), saved in `work/`.
5. `tensor2metric` computes FA/MD/AD/RD inside the healthy mask only (the tensor itself is fitted on the full brain mask).
6. After the ACPC→MNI registration, the lesion mask is warped to MNI (NearestNeighbor, with the SyN warp + affine) and each warped metric is rewritten as `mrcalc <lesion_MNI> nan <metric> -if` - i.e. NaN wherever the lesion mask is non-zero, original value elsewhere. The output is float32 and **replaces** the unmasked warped file (there is no separate unmasked MNI copy).

**If the transform is not found:** the script warns and uses the full brain mask for the metrics; no lesion mask is written, so no NaN-masking happens in MNI.

**If no lesion mask exists at all:** the script warns ("computing tensors on full brain mask") and the metrics are warped to MNI without NaN-masking.

The original files in the BIDS directory are never modified.

---

## **11. Tensor fitting & MNI registration**

### **Shell selection**

Only low-b data is used for the tensor (the b < 1200 range is where a single-tensor model is reasonable). The script:

1. reads the preprocessed `.bval`;
2. takes every non-zero b-value below 1200, rounds it to the nearest 50, and merges values that fall within 50 of each other;
3. always includes `0`;
4. extracts those shells with `dwiextract -shells` (using the preprocessed `.bvec`/`.bval`) into `work/sub-<label>_lowb_dwi.mif`.

### **Tensor and metrics**

- `dwi2tensor` fits the tensor with the QSIPrep brain mask → `features/sub-<label>_tensor.mif`.
- `tensor2metric` writes FA, MD (`-adc`), AD and RD in ACPC space, restricted to the healthy mask (or the full brain mask if no lesion/transform is available). Voxels outside the mask are 0.

### **ACPC → MNI registration**

- Reference: `${TEMPLATEFLOW_DIR}/tpl-MNI152NLin6Asym/tpl-MNI152NLin6Asym_res-<RR>_T1w.nii.gz` (`RR` = `OUTPUT_RES` zero-padded to two digits).
- Moving image: `sub-<label>/anat/sub-<label>_space-ACPC_desc-preproc_T1w.nii.gz`.
- `antsRegistrationSyNQuick.sh -t s` (rigid + affine + SyN). Outputs are written with the prefix `sub-<label>/anat/sub-<label>_from-ACPC_to-MNI152NLin6Asym_`. If a `...1Warp.nii.gz` already exists, registration is skipped and the existing transform is reused.
- FA/MD/AD/RD are warped with **Linear** interpolation, then NaN-masked as described in §10. The lesion mask is warped with NearestNeighbor.

If the MNI template or the ACPC T1w cannot be found, the script logs a warning (see §13 for how that interacts with the rest of the stage).

---

## **12. Frequently asked questions**

**Can I run this without VBG (healthy subjects)?**
Yes - this is the default. `VBG_ENABLED` defaults to `0`, so unless you explicitly set `VBG_ENABLED=1`, the script runs standard QSIPrep with no grafting. Leave `LESION_TYPE` empty. The tensor stage still runs; the MNI metrics are simply not NaN-masked.

**Will the original T1w be modified?**
Never. The grafted image is written to `<out_dir>/vbg/<label>/` and placed into a temporary patched BIDS tree (built with copies, not symlinks) that also contains copies of `dwi/`, `fmap/` and `func/`. The original BIDS directory is only written to once: when `.bidsfilter_<user>_<label>.json` is created at its root.

**What if only some of my subjects have lesion masks?**
Leave `VBG_FALLBACK=1` if you want subjects without a mask to fall back to the standard pipeline automatically. Set it to `0` if you want them skipped instead.

**Are sessions supported?**
No. Use ANATpipe for longitudinal anatomical data; DIFFpipe expects `sub-<label>/anat` and `sub-<label>/dwi`.

**Can I run multiple subjects in parallel?**
The script itself is serial. For parallelism, submit one SLURM job per subject (or a SLURM array), each calling the script in targeted mode with a single subject label.

**How do I update the QSIPrep version?**
Change the `CONTAINER_IMAGE` path (config or inline override) to point to the new `.sif` file. Nothing else needs to change.

**A grafted T1w from a previous run already exists. Will VBG run again?**
Only if you tell the script where it is. Unlike ANATpipe, DIFFpipe does not auto-detect an earlier result in `<out_dir>/vbg/<label>/`: set `GRAFTED_T1W` (a directory or a file/glob) to reuse an existing graft. Otherwise VBG is re-run whenever `VBG_ENABLED=1` and a lesion mask is found - even if `SKIP_EXISTING=1` skips QSIPrep for that subject.

**Can I compute tensors on an existing QSIPrep output?**
Yes. With `SKIP_EXISTING=1` (default) and an existing `sub-<label>.html`, QSIPrep is skipped and the tensor stage runs on the existing derivatives. Note that the tensor stage always recomputes the metrics (files are overwritten); only the ANTs registration is skipped if its transforms already exist. To skip the tensor stage, use `COMPUTE_TENSORS=0`.

**What does `CLEAN_WORK=1` delete exactly?**
`<out_dir>/work/qsiprep_*_wf/sub_<label>_wf` and `<out_dir>/vbg/<label>/proc_VBG`. VBG's own prep logs are inside `proc_VBG` and are **not** rescued first. The top-level work directories, the intermediate files in `work/` (healthy mask, low-b DWI) and `output_VBG` are left intact.

**Why is there no MNI-space metric for a subject?**
Check, in the per-subject log: the MNI template path (`TEMPLATEFLOW_DIR` + `OUTPUT_RES`), the existence of `sub-<label>_space-ACPC_desc-preproc_T1w.nii.gz` in the output `anat/`, and whether the ANTs registration completed.

---

## **13. Design notes**

**Lesion excluded from the metrics, not from the fit.** The tensor is fitted on the full brain mask; the healthy mask is only applied when computing the scalar metrics. The lesion therefore contributes to the fit but not to the saved ACPC maps.

**Zeros in ACPC, NaN in MNI.** In ACPC the lesion voxels of the metrics are 0 (outside the mask). Only after the Linear warp to MNI are they replaced by NaN, using the NearestNeighbor-warped lesion mask. Voxels at the lesion border can therefore be slightly biased towards 0 by the interpolation before the NaN step.

**NaN-masking with `mrcalc`.** `mrcalc <mask> nan <metric> -if` treats any non-zero mask value as true. Since the lesion masks are binary this is equivalent to a `mask == 1` test. MRtrix3 is already a hard dependency of the tensor stage, so no extra tool is needed. (ANATpipe uses a small Python helper for the same operation because it has no MRtrix3 dependency.)

**The tensor stage runs with `set +e`.** The whole MRtrix3/ANTs block runs in a subshell with error-exit disabled and is piped into the per-subject log. A failing command is logged but does not abort the block, and the block's exit status is that of its last command. In practice **MRtrix Failed** in the summary is therefore not a reliable indicator: also check the log and verify that the expected files exist in `features/`. Likewise, the "MNI template not found" and "ACPC T1w not found" messages say *skipping* but do not stop the later steps from being attempted.

**Standalone design choices that differ from ANATpipe.** No session support; no `SURFACE_RECON` / FastSurfer branch; VBG prep logs are not preserved on `CLEAN_WORK`; an existing grafted T1w is reused only via `GRAFTED_T1W`; "grafted file not found" and "patch build failed" always fall back to standard QSIPrep.
