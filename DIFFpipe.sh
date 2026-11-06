#!/bin/bash
set -euo pipefail

# DIFFpipe.sh - QSIPrep pipeline with optional MRtrix3 tensor fitting
# Usage:
#   Batch:    ./DIFFpipe.sh <bids_dir> <out_dir>
#   Targeted: ./DIFFpipe.sh <bids_dir> <out_dir> [sub-01 sub-02 ...]
#
# Sessions: every sub-*/ses-* folder is processed as a separate run (QSIPrep is
# restricted to that session through a per-session BIDS filter).
# Restrict sessions with SESSIONS_FILTER (e.g. SESSIONS_FILTER="ses-01 ses-02").

if [ -t 1 ]; then
    RED='\033[0;31m'; YEL='\033[0;33m'; GRN='\033[0;32m'
    BLU='\033[0;34m'; NC='\033[0m'; BOLD='\033[1m'
else
    RED=''; YEL=''; GRN=''; BLU=''; NC=''; BOLD=''
fi

log()      { echo -e "${BLU}[$(date '+%H:%M:%S')]${NC} $*"; }
log_ok()   { echo -e "${GRN}[$(date '+%H:%M:%S')]${NC} $*"; }
log_warn() { echo -e "${YEL}[$(date '+%H:%M:%S')]${NC} $*"; }
log_err()  { echo -e "${RED}[$(date '+%H:%M:%S')]${NC} $*" >&2; }
die()      { log_err "$*"; exit 1; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${USER:=$(id -un)}"

USER_CONTAINER_IMAGE="${CONTAINER_IMAGE:-}"
USER_FS_LICENSE="${FS_LICENSE:-}"
USER_OUTPUT_RES="${OUTPUT_RES:-}"
USER_DRY_RUN="${DRY_RUN:-}"
USER_SKIP_EXISTING="${SKIP_EXISTING:-}"
USER_CLEAN_WORK="${CLEAN_WORK:-}"
USER_COMPUTE_TENSORS="${COMPUTE_TENSORS:-}"
USER_LESION_TYPE="${LESION_TYPE:-}"
USER_VBG_ENABLED="${VBG_ENABLED:-}"
USER_VBG_FALLBACK="${VBG_FALLBACK:-}"
USER_VBG_BIN="${VBG_BIN:-}"
USER_GRAFTED_T1W="${GRAFTED_T1W:-}"
USER_TEMPLATEFLOW_DIR="${TEMPLATEFLOW_DIR:-}"
USER_SESSIONS_FILTER="${SESSIONS_FILTER:-}"

VBG_OUTPUT_PATTERN="*T1_nat_filled.nii*"

CONFIG_FILE="${SCRIPT_DIR}/DIFFpipe_cfg.txt"
if [ "${1:-}" = "--config" ]; then
    [ -n "${2:-}" ] || die "--config requires a path argument"
    CONFIG_FILE="$2"
    shift 2
fi

if [ -f "${CONFIG_FILE}" ]; then
    log "Loading config: ${CONFIG_FILE}"
    source "${CONFIG_FILE}"
else
    log_warn "No config file found at ${CONFIG_FILE} - using built-in defaults"
fi

[ -n "${USER_CONTAINER_IMAGE}" ]   && CONTAINER_IMAGE="${USER_CONTAINER_IMAGE}"
[ -n "${USER_FS_LICENSE}" ]        && FS_LICENSE="${USER_FS_LICENSE}"
[ -n "${USER_OUTPUT_RES}" ]        && OUTPUT_RES="${USER_OUTPUT_RES}"
[ -n "${USER_DRY_RUN}" ]           && DRY_RUN="${USER_DRY_RUN}"
[ -n "${USER_SKIP_EXISTING}" ]     && SKIP_EXISTING="${USER_SKIP_EXISTING}"
[ -n "${USER_CLEAN_WORK}" ]        && CLEAN_WORK="${USER_CLEAN_WORK}"
[ -n "${USER_COMPUTE_TENSORS}" ]   && COMPUTE_TENSORS="${USER_COMPUTE_TENSORS}"
[ -n "${USER_LESION_TYPE}" ]       && LESION_TYPE="${USER_LESION_TYPE}"
[ -n "${USER_VBG_ENABLED}" ]       && VBG_ENABLED="${USER_VBG_ENABLED}"
[ -n "${USER_VBG_FALLBACK}" ]      && VBG_FALLBACK="${USER_VBG_FALLBACK}"
[ -n "${USER_VBG_BIN}" ]           && VBG_BIN="${USER_VBG_BIN}"
[ -n "${USER_GRAFTED_T1W}" ]       && GRAFTED_T1W="${USER_GRAFTED_T1W}"
[ -n "${USER_TEMPLATEFLOW_DIR}" ]  && TEMPLATEFLOW_DIR="${USER_TEMPLATEFLOW_DIR}"
[ -n "${USER_SESSIONS_FILTER}" ]   && SESSIONS_FILTER="${USER_SESSIONS_FILTER}"

: "${CONTAINER_IMAGE:=/data/corbetta/Clinical_connectome/sif/qsiprep.sif}"
: "${FS_LICENSE:=${FREESURFER_HOME:-}/license.txt}"
: "${OUTPUT_RES:=2}"
: "${DRY_RUN:=0}"
: "${SKIP_EXISTING:=1}"
: "${CLEAN_WORK:=0}"
: "${COMPUTE_TENSORS:=1}"
: "${LESION_TYPE:=}"
: "${VBG_ENABLED:=0}"
: "${VBG_FALLBACK:=1}"
: "${VBG_BIN:=$(command -v KUL_VBG.sh 2>/dev/null || true)}"
: "${GRAFTED_T1W:=}"
: "${TEMPLATEFLOW_DIR:=${TEMPLATEFLOW_HOME:-}}"
: "${SESSIONS_FILTER:=}"

if [ "$#" -lt 2 ]; then
    echo -e "${BOLD}Usage:${NC} $0 [--config <cfg>] <bids_dir> <out_dir> [sub-01 sub-02 ...]"
    echo
    echo "Settings are read from DIFFpipe_cfg.txt (next to this script) or --config <file>"
    exit 1
fi

BIDS_DIR="$1"
OUT_DIR="$2"
VBG_LESION_DIR="$BIDS_DIR"

shift 2

if [ $# -eq 1 ] && [ -f "$1" ]; then
    log "Mode: Targeted - Reading subjects from file: $1"
    mapfile -t ONLY_THESE_SUBS < <(sed 's/^sub-//; s/[[:space:]]*//g; /^$/d' "$1")
else
    ONLY_THESE_SUBS=("${@#sub-}")
fi

[ -d "${BIDS_DIR}" ]                || die "BIDS directory not found: ${BIDS_DIR}"
[ -f "${FS_LICENSE}" ]              || die "FreeSurfer license not found: ${FS_LICENSE}"
[ -f "${CONTAINER_IMAGE}" ]         || die "QSIPrep SIF image not found: ${CONTAINER_IMAGE}"
command -v singularity &>/dev/null  || die "singularity not found in PATH"
[ -n "${TEMPLATEFLOW_DIR}" ] || die "TEMPLATEFLOW_DIR is not set (define it in the config, or set \$TEMPLATEFLOW_HOME)"

if [ "${COMPUTE_TENSORS}" = "1" ]; then
    for cmd in dwiextract dwi2tensor tensor2metric mrcalc; do
        command -v "$cmd" &>/dev/null || die "MRtrix3 command not found in PATH: $cmd"
    done
fi

if [ "${VBG_ENABLED}" = "1" ]; then
    [ -n "${VBG_LESION_DIR}" ]  || die "VBG_ENABLED=1 but VBG_LESION_DIR is not set"
    [ -d "${VBG_LESION_DIR}" ]  || die "VBG lesion directory not found: ${VBG_LESION_DIR}"
    command -v "${VBG_BIN}" &>/dev/null || die "VBG binary not found in PATH: ${VBG_BIN}"
fi

mkdir -p "${OUT_DIR}/logs" "${OUT_DIR}/work"

if [ ${#ONLY_THESE_SUBS[@]} -eq 0 ]; then
    mapfile -t SUBJECTS < <(
    find "${BIDS_DIR}" -maxdepth 1 -mindepth 1 -type d -name 'sub-*' | sed 's|.*/sub-||' | sort
    )
    log "Mode: Batch - found ${#SUBJECTS[@]} subject(s)"
else
    SUBJECTS=("${ONLY_THESE_SUBS[@]}")
    log "Mode: Targeted - ${#SUBJECTS[@]} subject(s) specified"
fi

[ ${#SUBJECTS[@]} -gt 0 ] || die "No subjects found in ${BIDS_DIR}"

for sub in "${SUBJECTS[@]}"; do
    [ -d "${BIDS_DIR}/sub-${sub}" ] || log_warn "Subject folder missing: ${BIDS_DIR}/sub-${sub}"
done

read -ra SESSIONS_FILTER_ARR <<< "${SESSIONS_FILTER}"

declare -a SUBJECT_SESSIONS=()
for sub in "${SUBJECTS[@]}"; do
    mapfile -t sub_sessions < <(
        find "${BIDS_DIR}/sub-${sub}" -maxdepth 1 -mindepth 1 -type d -name 'ses-*' 2>/dev/null \
            | sed 's|.*/ses-||' | sort
    )

    if [ ${#sub_sessions[@]} -eq 0 ]; then
        SUBJECT_SESSIONS+=("${sub}:")
        continue
    fi

    for ses in "${sub_sessions[@]}"; do
        if [ ${#SESSIONS_FILTER_ARR[@]} -gt 0 ]; then
            keep=0
            for want in "${SESSIONS_FILTER_ARR[@]}"; do
                [ "${ses}" = "${want#ses-}" ] && keep=1 && break
            done
            [ "${keep}" -eq 1 ] || continue
        fi
        SUBJECT_SESSIONS+=("${sub}:${ses}")
    done
done

[ ${#SUBJECT_SESSIONS[@]} -gt 0 ] || die "No subject/session combinations to process (check SESSIONS_FILTER)"
log "Session discovery: ${#SUBJECT_SESSIONS[@]} subject/session run(s) queued"

echo 
cat << 'EOF'
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀  ⠀⠀⠀⠀⠀⠀⠀⠀⣠⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀  ⠀⠄⢀⠀⠀⢀⣄⣷⣄⣀⠀⠀⠀⠀⠀⠲⡶⠂⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀  ⠀⠀⠀⠀⠀⠰⣖⣶⣷⣗⡲⠀⠀⠀⠀⠀⢀⡀⣀⣾⣄⣠⠀⠀⠀⠰⣖⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀  ⠀⠀⠀⠁⢀⡀⠀⣿⣿⣿⣟⠀⠀⠀⡀⠀⠀⠀⠀⠈⢻⣿⣿⠀⠀⠀⠀⢐⢐⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀  ⠀⠀⠀⠀⠀⠈⡃⣒⡛⣛⣿⣳⣒⡂⠀⠀⠀⠀⠀⡂⠀⣸⣿⣟⡂⢐⣒⣞⡋⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀  ⠀⠀⠀⠀⠀⢀⡃⠛⣗⣛⣛⣛⣿⣧⣖⠀⠀⠀⠘⣗⣚⣻⣟⣛⡇⢸⣿⠚⠓⠒⠊⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀  ⠀⠀⠀⠀⠀⠀⡀⠛⡃⡛⣗⣻⡟⠛⣻⣿⣿⣷⣾⣶⣿⣿⣿⣛⣛⣻⣗⢚⣗⣙⠁⠀⠀⠀⢀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀  ⠀⠈⠀⠂⣖⡗⣟⠇⠀⠁⢺⣿⣿⡇⠀⠛⠛⢿⣿⣿⣿⠿⡟⠋⠉⣿⣿⣷⢺⣟⣻⣿⣿⣖⣚⡘⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀  ⠀⠀⠀⠀⠂⢶⡆⣯⡆⣒⠀⢰⡷⣿⠁⠀⠀⠀⠐⠆⠐⠂⠀⠀⠀⠀⢈⣿⡏⢸⣷⣾⡾⠾⠖⠂⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀  ⠀⠀⡀⠀⠀⠀⣀⡄⣢⣆⡆⠀⡀⣖⣾⣄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⣷⣿⠀⢸⣿⣷⡄⠀⠀⠀⣀⣀⢠⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀  ⠀⠀⠀⠃⢤⣀⡀⣤⡄⠄⠂⢀⡇⠤⣶⣿⣷⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣾⣿⣿⡀⢸⣿⣿⣤⣤⣴⣴⣴⡶⠄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
  ⠀⠀⠀⠀⡀⣀⡇⠤⡀⠀⠀⠀⢀⡃⠀⣤⡮⣿⣧⠀⠀⠀⣄⣀⠀⠀⢠⣤⣿⣤⢴⠄⢸⡿⠨⠀⠀⠼⠀⠠⠤⢀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
  ____   ______   ____   ____          __                      
/\  _`\ /\__  _\ /\  _`\/\  _`\  ____ /\_\  _____      __                       
\ \ \/\ \/_/\ \/ \ \ \_/\ \ \_//\ '__`\/\ \/\ '__`\  /'__`\   
 \ \ \ \ \ \ \ \  \ \  _\\ \  _\ \ \L\ \ \ \ \ \L\ \/\  __/  
  \ \ \_\ \ \_\ \__\ \ \/ \ \ \/\ \ ,__/\ \_\ \ ,__/\ \____\ 
   \ \____/ /\_____\\ \_\  \ \_\ \ \ \/  \/_/\ \ \/  \/____/
    \/___/  \/_____/ \/_/   \/_/  \ \_\       \ \_\                                      
                                   \/_/        \/_/ 

⠀⠀⠀⠀⠀⠀⠒⠒⠓⠓⠀⠀⠀⠀⠀⠀⡏⢹⡇⠉⠀⠀⠐⣷⣿⣷⣾⣾⡒⠀⠀⠀⠉⠑⡇⠐⠂⠀⠀⠀⠀⠀⠰⠛⠘⠂⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠙⠀⠉⠅⢩⡯⠿⠁⠀⢀⢴⣿⣿⣿⣿⣿⣿⡿⣷⡄⠀⠀⠀⠙⢿⡅⠀⠲⠛⠛⠛⠛⠛⠐⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠋⠁⠙⠛⡆⡄⡄⠞⢛⣾⠏⠀⠀⢠⣾⣿⣿⣿⠿⠟⠻⠿⣿⣿⣿⣷⡤⣀⠀⢸⡇⢀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠁⠁⠀⠈⣿⠀⣠⣾⣿⡿⠗⠋⡁⠀⠀⠀⢄⣨⡍⠙⢿⣿⣿⡤⢸⡇⠈⠃⠠⣤⣠⣠⠃⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣴⣿⣼⣿⣿⡿⠁⠀⢤⠇⠀⠀⠀⡄⠉⠀⠀⠀⢿⣿⣯⣼⡃⢀⡤⢀⠀⠈⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠭⣿⣿⣿⡟⠁⠄⠀⠀⠅⠀⠀⢀⠀⠀⠀⠀⠀⣤⣿⣿⠭⢤⣸⠄⠀⠨⠤⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠠⠤⠀⡀⢹⣿⣿⣧⠀⠀⠀⠀⠀⠀⠀⠨⣯⢤⣄⣤⣴⣽⢿⡇⠀⢨⢹⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠄⠄⠁⠈⠭⣿⣿⣯⡥⠔⠭⠁⠀⠀⠀⠁⠈⠁⠽⠏⠀⠀⠀⠀⠨⢹⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠆⢀⡁⠠⠉⠯⠍⠀⠭⠁⠀⠀⠀⠀⠀⠀⠀⠀⠀⠠⠀⠀⠀⠈⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠁⠈⠋⠉⠀⠈⡅⠉⠁⠁⠀
EOF
echo -e "${BOLD}-------------------------------------------------------------${NC}"
echo -e "${BOLD} QSIPrep & MRtrix diffusion pipeline${NC}"
echo -e "${BOLD}-------------------------------------------------------------${NC}"
echo -e "  Config          : ${CONFIG_FILE}"
echo -e "  BIDS dir        : ${BIDS_DIR}"
echo -e "  Output          : ${OUT_DIR}"
echo -e "  Subjects        : ${SUBJECTS[*]}"
echo -e "  Sessions filter : ${SESSIONS_FILTER:-(all discovered sessions)}"
echo -e "  Sub/ses runs    : ${#SUBJECT_SESSIONS[@]}"
echo -e "  Output res      : ${OUTPUT_RES}mm"
echo -e "  Dry run         : ${DRY_RUN}"
echo -e "  Skip existing   : ${SKIP_EXISTING}"
echo -e "  Clean work      : ${CLEAN_WORK}"
echo -e "  Compute tensors : ${COMPUTE_TENSORS}"
echo -e "  TemplateFlow dir: ${TEMPLATEFLOW_DIR}"
echo -e "  Lesion type     : ${LESION_TYPE}"
echo -e "  VBG enabled     : ${VBG_ENABLED}"
if [ "${VBG_ENABLED}" = "1" ]; then
echo -e "  VBG lesion dir  : ${VBG_LESION_DIR}"
echo -e "  VBG fallback    : ${VBG_FALLBACK}"
fi
echo -e "${BOLD}-------------------------------------------------------------${NC}"
echo

declare -a SUCCEEDED=()
declare -a FAILED=()
declare -a SKIPPED=()
declare -a TENSORS_FAILED=()
declare -a VBG_GRAFTED=()
declare -a VBG_NO_MASK=()

# ------------------------------------------------------------------------------
# Helper: build_patched_bids
#   Creates a subject BIDS tree in which the T1w is replaced with
#   the VBG-grafted image and everything else is copied from the original
#   BIDS directory.
#
#   Arguments:
#     $1  ORIG_BIDS_DIR   - original BIDS root
#     $2  SUBJECT_LABEL   - e.g. sub-01
#     $3  GRAFTED_T1W     - path to the grafted NIfTI produced by VBG
#     $4  PATCHED_BIDS    - where to create the patched tree
# ------------------------------------------------------------------------------

build_patched_bids() {
    local ORIG_BIDS="$1" SUB="$2" GRAFTED="$3" DEST="$4" SES_SUBPATH="${5:-}"

    rm -rf "${DEST:?}/${SUB:?}"
    mkdir -p "${DEST}/${SUB}${SES_SUBPATH}/anat"

    for f in "${ORIG_BIDS}"/{dataset_description.json,README,CHANGES,participants.tsv,participants.json,.bidsignore}; do
        [ -e "$f" ] && cp -p "$f" "${DEST}/$(basename "$f")"
    done

    [ -n "${BIDS_FILTER_FILE:-}" ] && [ -e "${BIDS_FILTER_FILE}" ] && cp -p "${BIDS_FILTER_FILE}" "${DEST}/$(basename "${BIDS_FILTER_FILE}")"

    local ORIG_ANAT="${ORIG_BIDS}/${SUB}${SES_SUBPATH}/anat"
    
    local T1W_BASENAME
    T1W_BASENAME=$(find "${ORIG_ANAT}" -maxdepth 1 -name "*${SUB}*T1w.nii*" 2>/dev/null | head -n 1 | xargs basename 2>/dev/null || true)
    
    if [ -z "${T1W_BASENAME}" ]; then
        log_warn "build_patched_bids: no *_T1w.nii* found in ${ORIG_ANAT}"
        return 1
    fi

    for f in "${ORIG_ANAT}"/*; do
        [ -e "$f" ] || continue
        
        local FNAME
        FNAME=$(basename "$f")

        if [ "${FNAME}" = "${T1W_BASENAME}" ]; then
            continue
        fi
        
        if [[ "${FNAME}" == *"roi"* ]]; then
            continue
        fi
        
        cp -p "$f" "${DEST}/${SUB}${SES_SUBPATH}/anat/${FNAME}"
    done

    for subdir in dwi fmap; do
        local ORIG_SUBDIR="${ORIG_BIDS}/${SUB}${SES_SUBPATH}/${subdir}"
        [ -d "${ORIG_SUBDIR}" ] || continue
        mkdir -p "${DEST}/${SUB}${SES_SUBPATH}/${subdir}"
        for f in "${ORIG_SUBDIR}"/*; do
            [ -e "$f" ] && cp -p "$f" "${DEST}/${SUB}${SES_SUBPATH}/${subdir}/$(basename "$f")"
        done
    done

    cp -p "${GRAFTED}" "${DEST}/${SUB}${SES_SUBPATH}/anat/${T1W_BASENAME}"

}
echo
LESION_TYPE_REQUESTED="${LESION_TYPE}"

for PAIR in "${SUBJECT_SESSIONS[@]}"; do

    start_t=$(date +%s)

    SUBJECT_LABEL="${PAIR%%:*}"
    SUBJECT_LABEL="${SUBJECT_LABEL#sub-}"
    SESSION_LABEL="${PAIR#*:}"
    SESSION_LABEL="${SESSION_LABEL#ses-}"

    if [ -n "${SESSION_LABEL}" ]; then
        HAS_SESSION=1
        SES_PATH="/ses-${SESSION_LABEL}"
        SES_TAG="_ses-${SESSION_LABEL}"
        SUBSES_LABEL="${SUBJECT_LABEL}/ses-${SESSION_LABEL}"
        SUBSES_FLAT="${SUBJECT_LABEL}_ses-${SESSION_LABEL}"
    else
        HAS_SESSION=0
        SES_PATH=""
        SES_TAG=""
        SUBSES_LABEL="${SUBJECT_LABEL}"
        SUBSES_FLAT="${SUBJECT_LABEL}"
    fi

    SUB_LOG="${OUT_DIR}/logs/${SUBSES_FLAT}_qsiprep_$(date '+%Y%m%d_%H%M%S').log"
    PARTICIPANT_LABEL="${SUBJECT_LABEL}"

    log "Subject: ${SUBSES_LABEL}"

    LESION_TYPE="${LESION_TYPE_REQUESTED}"
    if [ "${LESION_TYPE_REQUESTED}" = "edemacore" ]; then
        LESION_ANAT_DIR="${BIDS_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/anat"
        if ! compgen -G "${LESION_ANAT_DIR}/*edemacore*roi.nii.gz" > /dev/null; then
            if compgen -G "${LESION_ANAT_DIR}/*core*roi.nii.gz" > /dev/null; then
                log_warn "edemacoreroi lesion mask not found for ${SUBSES_LABEL} - falling back to coreroi"
                LESION_TYPE="core"
            fi
        fi
    fi

    DO_QSIPREP=1
    VBG_OUT_DIR=""
    PATCHED_BIDS=""

    log "Generating .bidsfilter.json for ${SUBSES_LABEL}..."
    BIDS_FILTER_FILE="${BIDS_DIR}/.bidsfilter_${USER}_${SUBSES_FLAT}.json"
    if [ "${HAS_SESSION}" = "1" ]; then
        cat << EOF > "${BIDS_FILTER_FILE}"
{
    "t1w": {
    "datatype": "anat",
    "session": "${SESSION_LABEL}",
    "ceagent": null,
    "suffix": "T1w"
  },
    "dwi": {
    "datatype": "dwi",
    "session": "${SESSION_LABEL}",
    "suffix": "dwi"
  },
    "roi": {
    "datatype": "anat",
    "session": "${SESSION_LABEL}",
    "suffix": "${LESION_TYPE}roi"
  }
}
EOF
    else
        cat << EOF > "${BIDS_FILTER_FILE}"
{
    "t1w": {
    "datatype": "anat",
    "ceagent": null,
    "suffix": "T1w"
  },
    "roi": {
    "datatype": "anat",
    "suffix": "${LESION_TYPE}roi"
  }
}
EOF
    fi

    if [ -f "${BIDS_FILTER_FILE}" ]; then
        log_ok "Created .bidsfilter.json at ${BIDS_FILTER_FILE}"
    else
        log_err "Failed to create .bidsfilter.json at ${BIDS_FILTER_FILE}"
        FAILED+=("${SUBSES_LABEL}")
        continue
    fi
    BIDS_FILTER_BASENAME="$(basename "${BIDS_FILTER_FILE}")"

    QSI_DONE=0
    if [ "${HAS_SESSION}" = "1" ]; then
        if [ -f "${OUT_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/sub-${PARTICIPANT_LABEL}${SES_TAG}.html" ] || \
           [ -f "${OUT_DIR}/sub-${PARTICIPANT_LABEL}${SES_TAG}.html" ] || \
           [ -f "${OUT_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/dwi/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_desc-preproc_dwi.nii.gz" ]; then
            QSI_DONE=1
        fi
    elif [ -f "${OUT_DIR}/sub-${PARTICIPANT_LABEL}.html" ]; then
        QSI_DONE=1
    fi

    if [ "${SKIP_EXISTING}" = "1" ] && [ "${QSI_DONE}" = "1" ]; then
        log_warn "QSIprep output exists - skipping (set SKIP_EXISTING=0 to rerun)"
        SKIPPED+=("${SUBSES_LABEL}")
        DO_QSIPREP=0
    fi

    EFFECTIVE_BIDS_DIR="${BIDS_DIR}"
    VBG_OUT_DIR="${OUT_DIR}/vbg/${SUBSES_FLAT}"

    CURRENT_GRAFTED_T1W=""
    
    if [ -n "${GRAFTED_T1W}" ]; then
        if [ -d "${GRAFTED_T1W}" ]; then
            CURRENT_GRAFTED_T1W=$(find "${GRAFTED_T1W}/${SUBSES_FLAT}/output_VBG/sub-${SUBJECT_LABEL}" -maxdepth 3 -name "${VBG_OUTPUT_PATTERN}" 2>/dev/null | head -n 1 || true)
        else
            CURRENT_GRAFTED_T1W=$(ls ${GRAFTED_T1W} 2>/dev/null | head -n 1 || true)
        fi
    fi

    if [ "${VBG_ENABLED}" = "1" ] && [ "${DO_QSIPREP}" = "1" ] && { [ -z "${CURRENT_GRAFTED_T1W}" ] || [ ! -f "${CURRENT_GRAFTED_T1W}" ]; }; then
        PREV_VBG_T1W=$(find "${VBG_OUT_DIR}" -maxdepth 3 -name "${VBG_OUTPUT_PATTERN}" 2>/dev/null | head -n 1 || true)
        if [ -n "${PREV_VBG_T1W}" ] && [ -f "${PREV_VBG_T1W}" ]; then
            log "No grafted T1w from GRAFTED_T1W for ${SUBSES_LABEL}; found a completed VBG run in ${VBG_OUT_DIR}"
            CURRENT_GRAFTED_T1W="${PREV_VBG_T1W}"
        fi
    fi

    if [ "${VBG_ENABLED}" = "1" ] && [ "${DO_QSIPREP}" = "0" ]; then
        log "QSIPrep already completed for ${SUBSES_LABEL} - skipping VBG"
    elif [ "${VBG_ENABLED}" = "1" ]; then

        if [ -n "${CURRENT_GRAFTED_T1W}" ] && [ -f "${CURRENT_GRAFTED_T1W}" ]; then
            log "Grafted T1w already exists for ${SUBSES_LABEL} at ${CURRENT_GRAFTED_T1W} - skipping VBG"

            PATCHED_BIDS="${OUT_DIR}/vbg/${SUBSES_FLAT}_patched_bids"
            if build_patched_bids "${BIDS_DIR}" "sub-${SUBJECT_LABEL}" "${CURRENT_GRAFTED_T1W}" "${PATCHED_BIDS}" "${SES_PATH}"; then
                EFFECTIVE_BIDS_DIR="${PATCHED_BIDS}"
                log "QSIPrep will use patched BIDS: ${PATCHED_BIDS}"
                VBG_GRAFTED+=("${SUBSES_LABEL}")
            else
                log_warn "build_patched_bids failed - falling back to standard pipeline"
                VBG_NO_MASK+=("${SUBSES_LABEL} (patch-failed)")
            fi
        else

            LESION_MASK=$(ls "${EFFECTIVE_BIDS_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/anat/"*${LESION_TYPE}*roi.nii.gz 2>/dev/null | head -n 1 || true)

            if [ ! -f "${LESION_MASK}" ]; then
                if [ "${VBG_FALLBACK}" = "1" ]; then
                    log_warn "VBG: no lesion mask for ${SUBSES_LABEL} - running standard pipeline"
                    VBG_NO_MASK+=("${SUBSES_LABEL}")
                else
                    log_warn "VBG: no lesion mask for ${SUBSES_LABEL} and VBG_FALLBACK=0 - skipping"
                    SKIPPED+=("${SUBSES_LABEL}")
                    continue
                fi
            else
                log "VBG: lesion mask found - ${LESION_MASK}"

                VBG_OUT_DIR="${OUT_DIR}/vbg/${SUBSES_FLAT}"
                mkdir -p "${VBG_OUT_DIR}"
                
                VBG_RUN_CMD=(
                    "${VBG_BIN}"
                        -S "${PARTICIPANT_LABEL}"
                        -a "${BIDS_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/anat/sub-${SUBJECT_LABEL}${SES_TAG}_T1w.nii.gz"
                        -l "${LESION_MASK}"
                        -z "T1"
                        -o "${VBG_OUT_DIR}"
                        -m "${VBG_OUT_DIR}"
                        -n "${SLURM_CPUS_PER_TASK:-1}"
                )

                if [ "${DRY_RUN}" = "1" ]; then
                    log "[DRY RUN] Would run VBG:"
                    printf '  %s \\\n' "${VBG_RUN_CMD[@]}"
                else
                    log "Running VBG for ${SUBSES_LABEL}..."
                    rm -rf "${VBG_OUT_DIR}/proc_VBG/sub-${SUBJECT_LABEL}"
                    
                    set +e
                    "${VBG_RUN_CMD[@]}" 2>&1 | tee -a "${SUB_LOG}"
                    VBG_EXIT="${PIPESTATUS[0]}"
                    set -e

                    if [ "${VBG_EXIT}" -ne 0 ]; then
                        log_err "VBG exited ${VBG_EXIT} for ${SUBSES_LABEL}"
                        if [ "${VBG_FALLBACK}" = "1" ]; then
                            log_warn "VBG failed - falling back to standard (un-grafted) pipeline"
                            VBG_NO_MASK+=("${SUBSES_LABEL} (VBG-failed)")
                        else
                            log_err "VBG_FALLBACK=0 - marking ${SUBSES_LABEL} as failed"
                            FAILED+=("${SUBSES_LABEL}")
                            continue
                        fi
                    else

                        CURRENT_GRAFTED_T1W=$(find "${VBG_OUT_DIR}" -maxdepth 3 -name "${VBG_OUTPUT_PATTERN}" 2>/dev/null | head -n 1 || true)

                        if [ -z "${CURRENT_GRAFTED_T1W}" ]; then
                            log_warn "VBG succeeded but no file matching '${VBG_OUTPUT_PATTERN}' found in ${VBG_OUT_DIR}"
                            log_warn "Check VBG_OUTPUT_PATTERN. Falling back to standard pipeline."
                            VBG_NO_MASK+=("${SUBSES_LABEL} (grafted-not-found)")
                        else
                            log_ok "VBG complete! grafted image: ${CURRENT_GRAFTED_T1W}"
                            PATCHED_BIDS="${OUT_DIR}/vbg/${SUBSES_FLAT}_patched_bids"
                            if build_patched_bids "${BIDS_DIR}" "sub-${SUBJECT_LABEL}" "${CURRENT_GRAFTED_T1W}" "${PATCHED_BIDS}" "${SES_PATH}"; then
                                EFFECTIVE_BIDS_DIR="${PATCHED_BIDS}"
                                log "QSIPrep will use newly patched BIDS: ${PATCHED_BIDS}"
                                VBG_GRAFTED+=("${SUBSES_LABEL}")
                            else
                                log_warn "build_patched_bids failed after VBG - falling back to standard pipeline"
                                VBG_NO_MASK+=("${SUBSES_LABEL} (patch-failed)")
                            fi
                        fi
                    fi
                fi 
            fi
        fi
    else
        log "VBG not enabled - skipping VBG"  
    fi

    if [ "${DO_QSIPREP}" = "1" ]; then

        QSIPREP_CMD=(
            singularity run
            --env TEMPLATEFLOW_HOME=/templateflow
            --env PYTHONNOUSERSITE=1
            -B "${TEMPLATEFLOW_DIR}":/templateflow
            -B "${EFFECTIVE_BIDS_DIR}":/bids
            -B "${OUT_DIR}":/out
            -B "${OUT_DIR}/work":/work
            -B "$(dirname "${FS_LICENSE}")":/license
            "${CONTAINER_IMAGE}"
            /bids
            /out
            participant
            --participant-label "${PARTICIPANT_LABEL}"
            --fs-license-file /license/"$(basename "${FS_LICENSE}")"
            --bids-filter-file /bids/"${BIDS_FILTER_BASENAME}"
            --output-resolution "${OUTPUT_RES}"
            --unringing-method mrdegibbs
            --work-dir /work
            --nthreads "${SLURM_CPUS_PER_TASK:-1}"
            --omp-nthreads "${SLURM_CPUS_PER_TASK:-1}"
            --subject-anatomical-reference sessionwise
            --skip-bids-validation
        )

        if [ "${DRY_RUN}" = "1" ]; then
            log "[DRY RUN] Would run QSIPrep:"
            printf '  %s \\\n' "${QSIPREP_CMD[@]}"
            SUCCEEDED+=("${SUBSES_LABEL} (dry-run)")
            continue
        fi

        log "QSIPrep Log: ${SUB_LOG}"
        set +e
        "${QSIPREP_CMD[@]}" 2>&1 | tee -a "${SUB_LOG}"
        EXIT_CODE="${PIPESTATUS[0]}"
        set -e

        if [ "${EXIT_CODE}" -ne 0 ]; then
            log_err "QSIPrep exited ${EXIT_CODE} for ${SUBSES_LABEL} - see ${SUB_LOG}"
            FAILED+=("${SUBSES_LABEL}")
            continue 
        fi
        
        log_ok "QSIPrep finished: ${SUBSES_LABEL}"
    fi
    
    if [ "${COMPUTE_TENSORS}" = "1" ]; then
        log "Starting MRtrix3 Tensor Processing for ${SUBSES_LABEL}..."
        
        QSI_SUB_DIR="${OUT_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/dwi"
        _first() { compgen -G "$1" | sort | head -n 1 || true; }

        PREPROC_DWI=$(_first  "${QSI_SUB_DIR}/sub-${SUBJECT_LABEL}${SES_TAG}*_space-ACPC_desc-preproc_dwi.nii.gz")
        PREPROC_BVAL=$(_first "${QSI_SUB_DIR}/sub-${SUBJECT_LABEL}${SES_TAG}*_space-ACPC_desc-preproc_dwi.bval")
        PREPROC_BVEC=$(_first "${QSI_SUB_DIR}/sub-${SUBJECT_LABEL}${SES_TAG}*_space-ACPC_desc-preproc_dwi.bvec")
        BRAIN_MASK=$(_first   "${QSI_SUB_DIR}/sub-${SUBJECT_LABEL}${SES_TAG}*_space-ACPC_desc-brain_mask.nii.gz")

        MRTRIX_OUT="${OUT_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/features"
        MNI_RES_PAD=$(printf '%02d' "${OUTPUT_RES}")
        mkdir -p "${MRTRIX_OUT}"

        ORIG_LESION_MASK=$(ls "${BIDS_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/anat/"*${LESION_TYPE}*roi.nii.gz 2>/dev/null | head -n 1 || true)
        QSI_ANAT_DIR="${OUT_DIR}/sub-${SUBJECT_LABEL}/anat"
        ANAT_TAG=""
        if [ -n "${SES_PATH}" ] && compgen -G "${OUT_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/anat/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_desc-preproc_T1w.nii.gz" > /dev/null; then
            QSI_ANAT_DIR="${OUT_DIR}/sub-${SUBJECT_LABEL}${SES_PATH}/anat"
            ANAT_TAG="${SES_TAG}"
        fi
        
        set +e 
        (
            set -e   
            for v in PREPROC_DWI PREPROC_BVAL PREPROC_BVEC BRAIN_MASK; do
                [ -f "${!v}" ] || { log_err "${v} not found in ${QSI_SUB_DIR}"; exit 1; }
            done

            if [ -n "${ORIG_LESION_MASK}" ] && [ -f "${ORIG_LESION_MASK}" ]; then

                log "Found lesion mask: $(basename "${ORIG_LESION_MASK}"). Resampling to DWI grid..."
                if [ -n "${SES_TAG}" ] && [ -z "${ANAT_TAG}" ]; then
                    log_warn "QSIPrep anatomical space is subject-level (not sessionwise): the ses-${SESSION_LABEL} lesion mask is only aligned if this session's T1w is the anatomical reference"
                fi
                LESION_MASK_DWI="${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_res-${OUTPUT_RES}_label-lesion_${LESION_TYPE}roi.nii.gz"
                HEALTHY_MASK="${OUT_DIR}/work/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_desc-healthy_mask.mif"
                
                XFM_FILE=$(ls "${QSI_ANAT_DIR}"/*sub-${SUBJECT_LABEL}${ANAT_TAG}_from-anat_to-ACPC_mode-image_xfm.mat 2>/dev/null | head -n 1 || true)

                if [ -n "${XFM_FILE}" ] && [ -f "${XFM_FILE}" ]; then
                    log "Applying QSIPrep transform to lesion mask: $(basename "${XFM_FILE}")"
                    
                    antsApplyTransforms -d 3 \
                        -i "${ORIG_LESION_MASK}" \
                        -r "${BRAIN_MASK}" \
                        -n NearestNeighbor \
                        -t "${XFM_FILE}" \
                        -o "${LESION_MASK_DWI}"

                mrcalc 1 "${LESION_MASK_DWI}" -sub "${BRAIN_MASK}" -mult "${HEALTHY_MASK}" -force
                
                USE_MASK="${HEALTHY_MASK}"
                else
                    log_warn "Could not find QSIPrep orig-to-ACPC transform in ${QSI_ANAT_DIR}, using full brain mask"
                    USE_MASK="${BRAIN_MASK}"
                fi

            else
                log_warn "No lesion mask found, computing tensors on full brain mask"
                USE_MASK="${BRAIN_MASK}"
            fi
            
            TARGET_SHELLS=$(echo "0,$(awk -v RS='[[:space:]]+' \
                'NF && $1+0 > 0 && $1+0 < 1200 {printf "%d\n", int(($1+25)/50)*50}' \
                "${PREPROC_BVAL}" | sort -un | \
                awk 'prev=="" || $1-prev>50 {print; prev=$1}' | \
                paste -sd,)")
            TARGET_SHELLS=$(echo "$TARGET_SHELLS" | tr ',' '\n' | sort -un | paste -sd,)

            LOW_B_DWI="${OUT_DIR}/work/sub-${PARTICIPANT_LABEL}${SES_TAG}_lowb_dwi.mif"
        
            log "Extracting target shells (<1200) from bval file: ${TARGET_SHELLS}..."
            dwiextract "${PREPROC_DWI}" -fslgrad "${PREPROC_BVEC}" "${PREPROC_BVAL}" -shells "${TARGET_SHELLS}" "${LOW_B_DWI}" -force
            
            TENSOR="${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_tensor.mif"
            log "Fitting tensors..."
            dwi2tensor "${LOW_B_DWI}" -mask "${BRAIN_MASK}" "${TENSOR}" -force

            log "Calculating FA, MD, AD, RD maps..."
            tensor2metric "${TENSOR}" \
                -fa "${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_res-${OUTPUT_RES}_FA.nii.gz" \
                -adc "${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_res-${OUTPUT_RES}_MD.nii.gz" \
                -ad "${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_res-${OUTPUT_RES}_AD.nii.gz" \
                -rd "${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_res-${OUTPUT_RES}_RD.nii.gz" \
                -mask "${USE_MASK}" -force

            log "Registering ACPC T1w to MNI152NLin6Asym..."

            MNI_REF="${TEMPLATEFLOW_DIR}/tpl-MNI152NLin6Asym/tpl-MNI152NLin6Asym_res-${MNI_RES_PAD}_T1w.nii.gz"
            ACPC_T1W=$(ls "${QSI_ANAT_DIR}/sub-${SUBJECT_LABEL}${ANAT_TAG}"_space-ACPC_desc-preproc_T1w.nii.gz \
                2>/dev/null | head -n 1 || true)

            [ -f "${MNI_REF}" ]  || { log_err "MNI template not found at ${MNI_REF}"; exit 1; }
            [ -f "${ACPC_T1W}" ] || { log_err "ACPC T1w not found in ${QSI_ANAT_DIR}"; exit 1; }

            XFM_PREFIX="${QSI_ANAT_DIR}/sub-${SUBJECT_LABEL}${ANAT_TAG}_from-ACPC_to-MNI152NLin6Asym_"

            if [ ! -f "${XFM_PREFIX}1Warp.nii.gz" ]; then
                log "Running ANTs SyN registration..."
                antsRegistrationSyNQuick.sh \
                    -d 3 \
                    -f "${MNI_REF}" \
                    -m "${ACPC_T1W}" \
                    -o "${XFM_PREFIX}" \
                    -t s     
            else
                log "Found existing transform - skipping registration"
            fi

            LESION_MASK_MNI=""
            if [ -n "${LESION_MASK_DWI:-}" ] && [ -f "${LESION_MASK_DWI}" ] && [ -f "${XFM_PREFIX}1Warp.nii.gz" ]; then
                log "Warping lesion mask to MNI152NLin6Asym..."
                LESION_MASK_MNI="${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_space-MNI152NLin6Asym_res-${OUTPUT_RES}_label-lesion_${LESION_TYPE}roi.nii.gz"
                antsApplyTransforms -d 3 \
                    -i "${LESION_MASK_DWI}" \
                    -r "${MNI_REF}" \
                    -n NearestNeighbor \
                    -t "${XFM_PREFIX}1Warp.nii.gz" \
                    -t "${XFM_PREFIX}0GenericAffine.mat" \
                    -o "${LESION_MASK_MNI}"
            fi

            for METRIC in FA MD AD RD; do
                METRIC_IN="${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_space-ACPC_res-${OUTPUT_RES}_${METRIC}.nii.gz"
                [ -f "${METRIC_IN}" ] || { log_warn "  ${METRIC}: not found, skipping"; continue; }

                METRIC_OUT="${MRTRIX_OUT}/sub-${SUBJECT_LABEL}${SES_TAG}_space-MNI152NLin6Asym_res-${OUTPUT_RES}_${METRIC}.nii.gz"
                log "  Warping ${METRIC}..."

                antsApplyTransforms -d 3 \
                    -i "${METRIC_IN}" \
                    -r "${MNI_REF}" \
                    -n "Linear" \
                    -t "${XFM_PREFIX}1Warp.nii.gz" \
                    -t "${XFM_PREFIX}0GenericAffine.mat" \
                    -o "${METRIC_OUT}"

                if [ -n "${LESION_MASK_MNI}" ] && [ -f "${LESION_MASK_MNI}" ]; then
                    METRIC_OUT_TMP="${METRIC_OUT%.nii.gz}_nantmp.nii.gz"
                    mrcalc "${LESION_MASK_MNI}" nan "${METRIC_OUT}" -if -datatype float32 "${METRIC_OUT_TMP}" -force
                    mv -f "${METRIC_OUT_TMP}" "${METRIC_OUT}"
                fi
            done

            log_ok "MNI registration complete for ${SUBSES_LABEL}"

        ) 2>&1 | tee -a "${SUB_LOG}"
        MRTRIX_EXIT="${PIPESTATUS[0]}"
        set -e
        
        if [ "${MRTRIX_EXIT}" -eq 0 ]; then
            log_ok "MRtrix3 processing successful for ${SUBSES_LABEL}"
            SUCCEEDED+=("${SUBSES_LABEL}")
        else
            log_err "MRtrix3 processing failed for ${SUBSES_LABEL}"
            TENSORS_FAILED+=("${SUBSES_LABEL}")
        fi
    else
        SUCCEEDED+=("${SUBSES_LABEL}")
    fi

    if [ "${CLEAN_WORK}" = "1" ]; then
        log "Cleaning work directory for ${SUBSES_LABEL}..."
        rm -rf "${OUT_DIR}/work/qsiprep_"*"_wf/sub_${PARTICIPANT_LABEL}_wf"
        rm -rf "${OUT_DIR}/vbg/${SUBSES_FLAT}/proc_VBG"
    fi

    if [ -d "${PATCHED_BIDS}" ]; then
        log "Cleaning up temporary patched BIDS directory for ${SUBSES_LABEL}..."
        rm -rf "${PATCHED_BIDS}"
    fi

    end_t=$(date +%s)
    run_time_m=$(( (end_t - start_t) / 60 ))
    run_time_h=($(echo "scale=4; (${run_time_m}/60)" | bc ))
    echo
    echo -e "${BOLD}-----------------------------------------------------------${NC}"
    echo -e "${BOLD} ${SUBSES_LABEL} completed in ${run_time_h} hours ${NC}"
    echo -e "${BOLD}-----------------------------------------------------------${NC}"
    echo
done

echo
echo -e "${BOLD}-----------------------------------------------------------${NC}"
echo -e "${BOLD} Summary${NC}"
echo -e "${BOLD}-----------------------------------------------------------${NC}"

if [ ${#SUCCEEDED[@]} -gt 0 ]; then
    echo -e "${GRN}  Succeeded   (${#SUCCEEDED[@]}):   ${SUCCEEDED[*]}${NC}"
fi

if [ ${#SKIPPED[@]} -gt 0 ]; then
    echo -e "${YEL}  Skipped     (${#SKIPPED[@]}):    ${SKIPPED[*]}${NC}"
fi

if [ ${#FAILED[@]} -gt 0 ]; then
    echo -e "${RED}  Failed      (${#FAILED[@]}):     ${FAILED[*]}${NC}"
fi

if [ ${#TENSORS_FAILED[@]} -gt 0 ]; then
    echo -e "${RED}  MRtrix Failed    (${#TENSORS_FAILED[@]}):     ${TENSORS_FAILED[*]}${NC}"
fi

if [ "${VBG_ENABLED}" = "1" ]; then
    if [ ${#VBG_GRAFTED[@]} -gt 0 ]; then
        echo -e "${GRN}  VBG grafted (${#VBG_GRAFTED[@]}): ${VBG_GRAFTED[*]}${NC}"
    fi
    if [ ${#VBG_NO_MASK[@]} -gt 0 ]; then
        echo -e "${YEL}  VBG no-mask (${#VBG_NO_MASK[@]}): ${VBG_NO_MASK[*]}${NC}"
    fi
fi

echo -e "  Logs: ${OUT_DIR}/logs/"
echo -e "${BOLD}-----------------------------------------------------------${NC}"

[ ${#FAILED[@]} -eq 0 ] && [ ${#TENSORS_FAILED[@]} -eq 0 ]